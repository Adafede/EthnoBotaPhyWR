#' @title Calculate branches values
#'
#' @description
#' Calculates values for each branch (node) in a phylogenetic tree. Assigns tip
#' values from a data frame and computes internal node states via both weighted
#' descendant means (`count`) and two-pass Felsenstein pruning / belief
#' propagation ancestral state reconstruction (`phylo_asr`) on Grafen-calibrated
#' branch lengths. Also computes Empirical Bayes Beta-Binomial shrunk rates
#' (`eb_rate`), clade-level hypergeometric "hot node" enrichment p/q-values
#' (`hot_node_pval`, `hot_node_qval`, `is_hot_node`), and Blomberg's K
#' phylogenetic signal (`attr(result, "phylo_signal")`).
#'
#' @include normalize_ott_ids.R
#'
#' @param tree A `phylo` object (from the `ape` package).
#' @param df A `data.frame` containing at least a `taxon_name` column and a
#' column for the variable of interest.
#' @param variable Character. Name of the column in `df` to use for tip values.
#' @param name Character. Name for the output column in the result.
#' @param method Character. Source of the branch value: `"mean"` (default,
#' `tip_weight`-weighted mean of descendant tip values) or `"phylo"`
#' (Brownian-motion ML ancestral states by two-pass Felsenstein pruning on the
#' tree's branch lengths, or Grafen branch lengths with `power = 1` when the
#' tree has none). Terminal branches of tips with `tip_weight` `w` have length
#' `b / w`.
#'
#' @return A `data.frame` with `parent`, `node`, `label`, `count`, `phylo_asr`,
#' `eb_rate`, `hot_node_pval`, `hot_node_qval`, `is_hot_node`, `is_tip`,
#' `parent_count`, and the branch value (named by `name`): the node value for
#' tips and the mean of node and parent values for internal nodes. Attribute
#' `phylo_signal` holds Blomberg et al. (2003, \doi{10.1111/j.0014-3820.2003.tb00285.x})
#' `K` of `log1p(variable)` on the finite tips (polytomies resolved with
#' zero-length branches), `p_val` (one-sided permutation p-value of the
#' contrast mean square from 199 tip shuffles with seed 42; the caller's RNG
#' state is restored), and `n_contrasts`. `eb_rate` is the
#' `eb_beta_binomial_rate()` posterior with `variable` as successes and
#' `species_count` as trials, propagated to internal nodes with the `"phylo"`
#' reconstruction. `hot_node_pval` is the hypergeometric upper tail of
#' successes within each clade (species pool when any `species_count > 1`,
#' otherwise tips with `variable > 0`); `hot_node_qval` is its
#' Benjamini-Hochberg adjustment over internal nodes, and `is_hot_node` is
#' `hot_node_qval < 0.05`.
#'
#' @section EDAM:
#' - Topic: `http://edamontology.org/topic_3293` (Phylogenetics)
#' - Operation: `http://edamontology.org/operation_0324`
#'   (Phylogenetic analysis)
#' - Data: `http://edamontology.org/data_0872` (Phylogenetic tree),
#'   `http://edamontology.org/data_3272` (Species tree)
#'
#' @keywords internal
#'
#' @examples
#' NULL
calculate_branches_values <- function(
  tree,
  df,
  variable,
  name,
  method = c("mean", "phylo")
) {
  if (!inherits(tree, "phylo")) {
    stop("tree must be a phylo object")
  }
  if (!all(c("taxon_name", variable) %in% names(df))) {
    stop("df must contain 'taxon_name' and the specified variable column")
  }
  method <- match.arg(method)

  values <- suppressWarnings(as.numeric(df[[variable]]))
  values[!is.finite(values)] <- NA_real_
  weights <- if ("tip_weight" %in% names(df)) {
    w <- suppressWarnings(as.numeric(df$tip_weight))
    w[!is.finite(w) | w <= 0] <- 1
    w
  } else {
    rep(1, nrow(df))
  }
  # species_count = 0 means no species is known, not one non-medicinal species
  sp_counts <- if ("species_count" %in% names(df)) {
    s <- suppressWarnings(as.numeric(df$species_count))
    s[!is.finite(s) | s < 0] <- 0
    s
  } else {
    weights
  }

  matched_nodes <- match(df$taxon_name, tree$tip.label)
  if (!is.null(tree$tip_id_ott) && "taxon_id_ott" %in% names(df)) {
    df_ids <- normalize_ott_ids(df$taxon_id_ott)
    if (!all(is.na(df_ids))) {
      matched_nodes <- match(df_ids, normalize_ott_ids(tree$tip_id_ott))
      missing_idx <- is.na(matched_nodes)
      if (any(missing_idx)) {
        matched_nodes[missing_idx] <- match(
          df$taxon_name[missing_idx],
          tree$tip.label
        )
      }
    }
  }
  node_values <- data.frame(
    node = matched_nodes,
    count = values,
    weight = weights,
    sp_count = sp_counts
  )
  node_values <- node_values[!is.na(node_values$node), , drop = FALSE]
  dup_node <- duplicated(node_values$node)
  if (any(dup_node)) {
    warning(
      sprintf(
        "%d rows map to %d tip(s); the first row per tip is used",
        sum(dup_node) + length(unique(node_values$node[dup_node])),
        length(unique(node_values$node[dup_node]))
      ),
      call. = FALSE
    )
  }
  node_values <- node_values[!dup_node, , drop = FALSE]

  n_tips <- ape::Ntip(tree)
  n_nodes <- ape::Nnode(tree)
  total_nodes <- n_tips + n_nodes

  tip_val_vec <- rep(NA_real_, n_tips)
  tip_w_vec <- rep(1, n_tips)
  tip_sp_vec <- rep(0, n_tips)
  tip_val_vec[node_values$node] <- node_values$count
  tip_w_vec[node_values$node] <- node_values$weight
  tip_sp_vec[node_values$node] <- pmax(
    node_values$sp_count,
    ifelse(is.finite(node_values$count), node_values$count, 0)
  )

  valid_tips <- is.finite(tip_val_vec) & tip_val_vec >= 0
  tip_eb_vec <- rep(NA_real_, n_tips)
  tip_eb_vec[valid_tips] <- eb_beta_binomial_rate(
    k = tip_val_vec[valid_tips],
    n = tip_sp_vec[valid_tips]
  )

  partitions <- if (n_nodes > 0L) ape::prop.part(tree) else list()
  internal_counts <- vapply(
    partitions,
    function(descendants) {
      desc_vals <- tip_val_vec[descendants]
      desc_w <- tip_w_vec[descendants]
      valid <- is.finite(desc_vals)
      if (!any(valid)) {
        NA_real_
      } else {
        sum(desc_vals[valid] * desc_w[valid]) / sum(desc_w[valid])
      }
    },
    numeric(1L)
  )

  # Hot nodes: clade enrichment as in Saslis-Lagoudakis et al. (2012),
  # doi:10.1073/pnas.1202242109, with an exact hypergeometric tail in place of
  # Phylocom nodesig randomization
  use_species_pool <- any(tip_sp_vec > 1, na.rm = TRUE)
  total_active <- if (use_species_pool) {
    sum(pmax(0, round(tip_val_vec[valid_tips])), na.rm = TRUE)
  } else {
    sum(is.finite(tip_val_vec) & tip_val_vec > 0)
  }
  total_pool <- if (use_species_pool) {
    sum(
      pmax(round(tip_sp_vec[valid_tips]), round(tip_val_vec[valid_tips])),
      na.rm = TRUE
    )
  } else {
    sum(is.finite(tip_val_vec))
  }
  internal_hot_p <- vapply(
    partitions,
    function(descendants) {
      if (length(descendants) < 2L || total_active <= 0L) {
        return(NA_real_)
      }
      d_ok <- descendants[is.finite(tip_val_vec[descendants])]
      if (length(d_ok) < 2L) {
        return(NA_real_)
      }
      if (use_species_pool) {
        k_clade <- sum(pmax(0, round(tip_val_vec[d_ok])), na.rm = TRUE)
        n_clade <- sum(
          pmax(round(tip_sp_vec[d_ok]), round(tip_val_vec[d_ok])),
          na.rm = TRUE
        )
      } else {
        k_clade <- sum(tip_val_vec[d_ok] > 0)
        n_clade <- length(d_ok)
      }
      if (n_clade < 2L || k_clade <= 0L) {
        return(1)
      }
      stats::phyper(
        q = k_clade - 1L,
        m = total_active,
        n = max(0L, total_pool - total_active),
        k = n_clade,
        lower.tail = FALSE
      )
    },
    numeric(1L)
  )
  internal_hot_q <- if (length(internal_hot_p) > 0L) {
    stats::p.adjust(internal_hot_p, method = "BH")
  } else {
    numeric(0L)
  }

  felsenstein_asr <- function(tr, tip_x, tip_w) {
    out <- rep(NA_real_, total_nodes)
    out[seq_len(n_tips)] <- tip_x
    if (n_nodes == 0L || sum(is.finite(tip_x)) == 0L) {
      return(out)
    }
    tr_cal <- tr
    if (is.null(tr_cal$edge.length) && n_tips >= 2L) {
      tr_cal <- ape::compute.brlen(tr_cal, method = "Grafen", power = 1)
    }
    tr_post <- ape::reorder.phylo(tr_cal, "postorder")
    edges <- tr_post$edge
    elen <- if (!is.null(tr_post$edge.length)) {
      pmax(1e-4, as.numeric(tr_post$edge.length))
    } else {
      rep(1, nrow(edges))
    }
    elen[!is.finite(elen) | elen <= 0] <- 1

    mu_down <- rep(NA_real_, total_nodes)
    var_down <- rep(0, total_nodes)
    mu_down[seq_len(n_tips)] <- tip_x

    # Upward postorder pass; fromLast = TRUE guarantees child internal nodes precede parent u
    p_seq <- unique(edges[, 1L], fromLast = TRUE)
    for (u in p_seq) {
      e_idx <- which(edges[, 1L] == u)
      ch <- edges[e_idx, 2L]
      b_ch <- elen[e_idx]
      b_eff <- ifelse(ch <= n_tips, b_ch / pmax(1, tip_w[ch]), b_ch)
      ok <- is.finite(mu_down[ch])
      if (any(ok)) {
        prec <- 1 / pmax(1e-8, b_eff[ok] + var_down[ch[ok]])
        sum_prec <- sum(prec)
        mu_down[u] <- sum(prec * mu_down[ch[ok]]) / sum_prec
        var_down[u] <- 1 / sum_prec
      }
    }

    # Downward preorder pass (exact global ML rerooting at internal nodes)
    mu_full <- mu_down
    prec_full <- ifelse(
      is.finite(mu_down) & var_down > 0,
      1 / var_down,
      NA_real_
    )
    for (i in rev(seq_len(nrow(edges)))) {
      p <- edges[i, 1L]
      u <- edges[i, 2L]
      if (
        u > n_tips &&
          is.finite(mu_full[p]) &&
          is.finite(prec_full[p]) &&
          is.finite(mu_down[u])
      ) {
        b_pu <- elen[i]
        prec_u_to_p <- 1 / pmax(1e-8, b_pu + var_down[u])
        prec_comp <- prec_full[p] - prec_u_to_p
        if (is.finite(prec_comp) && prec_comp > 1e-8) {
          mu_comp <- (prec_full[p] * mu_full[p] - prec_u_to_p * mu_down[u]) /
            prec_comp
          prec_p_to_u <- 1 / (b_pu + (1 / prec_comp))
          prec_u_down <- 1 / max(1e-8, var_down[u])
          prec_full[u] <- prec_u_down + prec_p_to_u
          mu_full[u] <- (prec_u_down *
            mu_down[u] +
            prec_p_to_u * mu_comp) /
            prec_full[u]
        }
      }
    }
    mu_full
  }

  asr_vals <- felsenstein_asr(tree, tip_val_vec, tip_w_vec)
  eb_asr_vals <- felsenstein_asr(tree, tip_eb_vec, tip_w_vec)

  phylo_signal <- list(K = NA_real_, p_val = NA_real_, n_contrasts = 0L)
  fin_idx <- which(is.finite(tip_val_vec))
  if (
    n_tips >= 4L &&
      length(fin_idx) >= 4L &&
      stats::sd(log1p(pmax(0, tip_val_vec[fin_idx]))) > 0
  ) {
    phylo_signal <- local({
      tr_sig <- tree
      if (is.null(tr_sig$edge.length)) {
        tr_sig <- ape::compute.brlen(tr_sig, method = "Grafen", power = 1)
      }
      if (length(fin_idx) < n_tips) {
        tr_sig <- ape::keep.tip(tr_sig, fin_idx)
      }
      tr_sig$edge.length <- pmax(1e-8, as.numeric(tr_sig$edge.length))
      # Clamp existing branch lengths before multi2di so resolved polytomy edges stay 0
      tr_bin <- ape::multi2di(tr_sig, random = FALSE)
      tip_idx_orig <- match(tr_bin$tip.label, tree$tip.label)
      x_sig <- stats::setNames(
        log1p(pmax(0, tip_val_vec[tip_idx_orig])),
        tr_bin$tip.label
      )
      n_s <- length(x_sig)
      pic_obs <- ape::pic(x_sig, tr_bin)
      mse_obs <- mean(pic_obs^2)

      tr_p <- ape::reorder.phylo(tr_bin, "postorder")
      e_mat <- tr_p$edge
      mu_d <- c(unname(x_sig), rep(NA_real_, tr_p$Nnode))
      var_d <- numeric(length(mu_d))
      for (u in unique(e_mat[, 1L], fromLast = TRUE)) {
        e_idx <- which(e_mat[, 1L] == u)
        ch <- e_mat[e_idx, 2L]
        v_ch <- tr_p$edge.length[e_idx] + var_d[ch]
        z <- v_ch <= 1e-12
        if (any(z)) {
          mu_d[u] <- mean(mu_d[ch[z]])
          var_d[u] <- 0
        } else {
          w_ch <- 1 / v_ch
          mu_d[u] <- sum(w_ch * mu_d[ch]) / sum(w_ch)
          var_d[u] <- 1 / sum(w_ch)
        }
      }
      root_id <- n_s + 1L
      a_hat <- mu_d[root_id]
      one_cinv_one <- 1 / var_d[root_id]
      tr_c <- sum(ape::node.depth.edgelength(tr_bin)[seq_len(n_s)])
      mse0 <- sum((x_sig - a_hat)^2) / (n_s - 1L)
      s_factor <- (tr_c - n_s / one_cinv_one) / (n_s - 1L)
      k_stat <- if (
        is.finite(mse_obs) &&
          mse_obs > 0 &&
          is.finite(s_factor) &&
          s_factor > 0
      ) {
        (mse0 / mse_obs) / s_factor
      } else {
        NA_real_
      }

      has_seed <- exists(
        ".Random.seed",
        envir = globalenv(),
        inherits = FALSE
      )
      old_seed <- if (has_seed) {
        get(".Random.seed", envir = globalenv(), inherits = FALSE)
      } else {
        NULL
      }
      on.exit(
        {
          if (has_seed) {
            assign(".Random.seed", old_seed, envir = globalenv())
          } else if (
            exists(".Random.seed", envir = globalenv(), inherits = FALSE)
          ) {
            rm(".Random.seed", envir = globalenv())
          }
        },
        add = TRUE
      )
      set.seed(42L)
      n_perm <- 199L
      mse_perm <- replicate(n_perm, {
        x_p <- sample(x_sig)
        names(x_p) <- tr_bin$tip.label
        mean(ape::pic(x_p, tr_bin)^2, na.rm = TRUE)
      })
      p_sig <- (sum(mse_perm <= mse_obs, na.rm = TRUE) + 1) / (n_perm + 1)
      list(
        K = as.numeric(k_stat),
        p_val = as.numeric(p_sig),
        n_contrasts = length(pic_obs)
      )
    })
  }

  all_nodes <- seq_len(total_nodes)
  all_counts <- c(tip_val_vec, internal_counts)
  all_hot_p <- c(rep(NA_real_, n_tips), internal_hot_p)
  all_hot_q <- c(rep(NA_real_, n_tips), internal_hot_q)

  edge_idx <- match(all_nodes, tree$edge[, 2L])
  parent <- tree$edge[edge_idx, 1L]
  parent[is.na(parent)] <- all_nodes[is.na(parent)]

  node_labels <- if (!is.null(tree$node.label)) {
    as.character(tree$node.label)
  } else {
    rep(NA_character_, n_nodes)
  }
  labels <- c(as.character(tree$tip.label), node_labels)

  tree_data <- data.frame(
    parent = as.integer(parent),
    node = as.integer(all_nodes),
    stringsAsFactors = FALSE
  )
  if (!is.null(tree$edge.length)) {
    branch_length <- tree$edge.length[edge_idx]
    if (!is.null(tree$root.edge)) {
      branch_length[parent == all_nodes] <- tree$root.edge
    }
    tree_data$branch.length <- as.numeric(branch_length)
  }
  tree_data$label <- labels

  tree_data$count <- ifelse(is.finite(all_counts), all_counts, NA_real_)
  tree_data$phylo_asr <- ifelse(is.finite(asr_vals), asr_vals, NA_real_)
  tree_data$eb_rate <- ifelse(is.finite(eb_asr_vals), eb_asr_vals, NA_real_)
  tree_data$hot_node_pval <- ifelse(is.finite(all_hot_p), all_hot_p, NA_real_)
  tree_data$hot_node_qval <- ifelse(is.finite(all_hot_q), all_hot_q, NA_real_)
  tree_data$is_hot_node <- !is.na(tree_data$hot_node_qval) &
    tree_data$hot_node_qval < 0.05

  tree_data$is_tip <- tree_data$node <= n_tips
  p_idx <- match(tree_data$parent, tree_data$node)
  tree_data$parent_count <- tree_data$count[p_idx]
  parent_asr <- tree_data$phylo_asr[p_idx]

  branch_val <- if (identical(method, "phylo")) {
    ifelse(
      test = tree_data$is_tip,
      yes = tree_data$phylo_asr,
      no = (tree_data$phylo_asr + parent_asr) / 2
    )
  } else {
    ifelse(
      test = tree_data$is_tip,
      yes = tree_data$count,
      no = (tree_data$count + tree_data$parent_count) / 2
    )
  }
  tree_data[[name]] <- ifelse(is.finite(branch_val), branch_val, NA_real_)
  attr(tree_data, "phylo_signal") <- phylo_signal

  tree_data
}

#' Beta-Binomial Empirical Bayes rates
#'
#' Posterior mean `(k + alpha) / (n + alpha + beta)` of a Beta(`alpha`, `beta`)
#' prior fitted by the method of moments to the proportions `k / n` of taxa
#' with `n > 0` (Kleinman 1973, \doi{10.1080/01621459.1973.10481332}): prior
#' mean `m = sum(k) / sum(n)`; intra-class correlation
#' `rho = (var(k / n) / (m (1 - m)) - h) / (1 - h)` with `h = mean(1 / n)`,
#' which removes binomial sampling noise from `var(k / n)`; concentration
#' `alpha + beta = 1 / rho - 1` clamped to `[1, 200]` (200 when `rho <= 0`,
#' 1 when all `n = 1`, where `rho` is not identified). When `m` is 0 or 1 or
#' the variance is 0, `alpha + beta = 2` and `alpha`, `beta` are floored at
#' `1e-3` so the prior stays proper. Taxa with `n = 0` have no observation and
#' receive the prior mean.
#'
#' @param k Numeric. Taxa with ethnobotanical use (successes), `0 <= k <= n`.
#' @param n Numeric. Known species (trials).
#'
#' @return Numeric vector of posterior mean rates in `(0, 1)`; `NA` where `k`
#' or `n` is missing.
#' @noRd
eb_beta_binomial_rate <- function(k, n) {
  k <- as.numeric(k)
  n <- as.numeric(n)
  stopifnot(length(k) == length(n))
  ok <- is.finite(k) & is.finite(n)
  if (any(ok & (k < 0 | k > n))) {
    stop("eb_beta_binomial_rate requires 0 <= k <= n")
  }
  rate <- rep(NA_real_, length(k))
  obs <- ok & n > 0
  if (!any(obs)) {
    return(rate)
  }
  m <- sum(k[obs]) / sum(n[obs])
  v <- stats::var(k[obs] / n[obs])
  if (m > 0 && m < 1 && is.finite(v) && v > 0) {
    h <- mean(1 / n[obs])
    rho <- if (h < 1) (v / (m * (1 - m)) - h) / (1 - h) else 1
    conc <- if (rho <= 0) 200 else max(1, min(200, 1 / rho - 1))
    alpha <- m * conc
    beta <- (1 - m) * conc
  } else {
    alpha <- max(1e-3, 2 * m)
    beta <- max(1e-3, 2 * (1 - m))
  }
  rate[ok] <- (k[ok] + alpha) / (n[ok] + alpha + beta)
  rate
}
