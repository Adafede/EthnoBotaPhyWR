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

#' Two-pass Felsenstein pruning ML ancestral state reconstruction
#'
#' Computes Brownian-motion ML ancestral states across all nodes. Collapsed
#' tips with `tip_w > 1` enter with effective terminal branch length `b / tip_w`,
#' equivalent to `tip_w` independent observations at distance `b`.
#'
#' @param tr `phylo` object.
#' @param tip_x Numeric vector of tip trait values.
#' @param tip_w Numeric vector of tip weights (`>= 1`).
#' @return Numeric vector of reconstructed node values (`n_tips + n_nodes`).
#' @noRd
felsenstein_asr <- function(tr, tip_x, tip_w) {
  n_tips <- ape::Ntip(tr)
  n_nodes <- ape::Nnode(tr)
  total_nodes <- n_tips + n_nodes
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

  # Pre-index child edges per parent; fromLast = TRUE ensures child clades precede parent u
  children_by_parent <- split(seq_len(nrow(edges)), edges[, 1L])
  p_seq <- unique(edges[, 1L], fromLast = TRUE)
  for (u in p_seq) {
    e_idx <- children_by_parent[[as.character(u)]]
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

#' Clade-level hypergeometric hot-node enrichment
#'
#' @param partitions List of tip-index vectors from `ape::prop.part(tree)`.
#' @param tip_val_vec Numeric vector of tip success counts.
#' @param tip_sp_vec Numeric vector of tip trial/species counts.
#' @param valid_tips Logical vector marking finite non-negative tips.
#' @return List with `pval` and BH-adjusted `qval` over internal nodes.
#' @noRd
compute_hot_nodes <- function(partitions, tip_val_vec, tip_sp_vec, valid_tips) {
  if (length(partitions) == 0L) {
    return(list(pval = numeric(0L), qval = numeric(0L)))
  }
  # Clade enrichment as in Saslis-Lagoudakis et al. (2012),
  # doi:10.1073/pnas.1202242109, with an exact hypergeometric tail in place of
  # Phylocom nodesig randomization.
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
  internal_hot_q <- stats::p.adjust(internal_hot_p, method = "BH")
  list(pval = internal_hot_p, qval = internal_hot_q)
}

#' Analytical Blomberg's K and permutation test on log1p tip values
#'
#' @param tree `phylo` object.
#' @param tip_val_vec Numeric vector of tip values.
#' @param n_perm Integer number of tip-shuffle permutations.
#' @param seed Integer RNG seed (caller `.Random.seed` is restored on exit).
#' @return List with `K`, `p_val`, and `n_contrasts`.
#' @noRd
compute_blombergs_k <- function(tree, tip_val_vec, n_perm = 199L, seed = 42L) {
  n_tips <- ape::Ntip(tree)
  fin_idx <- which(is.finite(tip_val_vec))
  if (
    n_tips < 4L ||
      length(fin_idx) < 4L ||
      stats::sd(log1p(pmax(0, tip_val_vec[fin_idx]))) == 0
  ) {
    return(list(K = NA_real_, p_val = NA_real_, n_contrasts = 0L))
  }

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
  children_by_parent <- split(seq_len(nrow(e_mat)), e_mat[, 1L])
  for (u in unique(e_mat[, 1L], fromLast = TRUE)) {
    e_idx <- children_by_parent[[as.character(u)]]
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

  has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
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
  set.seed(seed)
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
}
