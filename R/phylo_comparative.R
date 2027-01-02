#' Beta prior of the Empirical Bayes rates
#'
#' Beta(`alpha`, `beta`) prior fitted by the method of moments to the
#' proportions `k / n` of taxa with `n > 0`, weighted by `n` (Kleinman 1973,
#' \doi{10.1080/01621459.1973.10481332}): prior mean `m = sum(k) / sum(n)`;
#' intra-class correlation `rho = (s / (m (1 - m)) - a) / (b - a)` with
#' `s = sum(n (k / n - m)^2)`, `a = N - 1` for `N` taxa and
#' `b = sum(n) - sum(n^2) / sum(n)`, which removes binomial sampling noise from
#' `s`; concentration `alpha + beta = 1 / rho - 1` clamped to `[1, 200]` (200
#' when `rho <= 0`, 1 when all `n = 1`, where `rho` is not identified). When `m`
#' is 0 or 1 or all proportions are equal, `alpha + beta = 2` and `alpha`,
#' `beta` are floored at `1e-3` so the prior stays proper.
#'
#' @param k Numeric. Taxa with ethnobotanical use (successes), `0 <= k <= n`.
#' @param n Numeric. Known species (trials).
#'
#' @return Numeric vector `c(alpha, beta)`; `NA` when no taxon has `n > 0`.
#' @noRd
eb_beta_prior <- function(k, n) {
  obs <- is.finite(k) & is.finite(n) & n > 0
  if (!any(obs)) {
    return(c(NA_real_, NA_real_))
  }
  k <- k[obs]
  n <- n[obs]
  m <- sum(k) / sum(n)
  if (m > 0 && m < 1 && any(k / n != k[1L] / n[1L])) {
    s <- sum(n * (k / n - m)^2)
    a <- length(n) - 1
    b <- sum(n) - sum(n^2) / sum(n)
    rho <- if (any(n > 1)) (s / (m * (1 - m)) - a) / (b - a) else 1
    conc <- if (rho <= 0) 200 else max(1, min(200, 1 / rho - 1))
    c(m, 1 - m) * conc
  } else {
    pmax(1e-3, 2 * c(m, 1 - m))
  }
}

#' Beta-Binomial Empirical Bayes rates
#'
#' Posterior mean `(k + alpha) / (n + alpha + beta)`. Taxa with `n = 0` have no
#' observation and receive the prior mean.
#'
#' @inheritParams eb_beta_prior
#' @param prior Numeric. `c(alpha, beta)`.
#'
#' @return Numeric vector of posterior mean rates in `(0, 1)`; `NA` where `k`
#' or `n` is missing.
#' @noRd
eb_beta_binomial_rate <- function(k, n, prior = eb_beta_prior(k, n)) {
  k <- as.numeric(k)
  n <- as.numeric(n)
  stopifnot(length(k) == length(n))
  ok <- is.finite(k) & is.finite(n)
  if (any(ok & (k < 0 | k > n))) {
    stop("eb_beta_binomial_rate requires 0 <= k <= n")
  }
  rate <- rep(NA_real_, length(k))
  rate[ok] <- (k[ok] + prior[1L]) / (n[ok] + sum(prior))
  rate
}

#' Sanitize phylogenetic branch lengths
#'
#' Replaces non-finite values (`NA`, `NaN`, `-Inf`, `+Inf`) with `1` and clamps
#' non-positive or sub-floor finite values to `zero_floor`.
#'
#' @param edge_length Numeric vector of branch lengths.
#' @param zero_floor Positive numeric lower bound for finite branch lengths.
#' @return Sanitized finite numeric vector strictly `>= zero_floor` (or `1`).
#' @noRd
sanitize_branch_lengths <- function(edge_length, zero_floor) {
  v <- as.numeric(edge_length)
  v[!is.finite(v)] <- 1
  v[v < zero_floor] <- zero_floor
  v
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
  if (n_nodes == 0L || !any(is.finite(tip_x))) {
    return(out)
  }
  tr_cal <- tr
  if (is.null(tr_cal$edge.length) && n_tips >= 2L) {
    tr_cal <- ape::compute.brlen(tr_cal, method = "Grafen", power = 1)
  }
  tr_post <- ape::reorder.phylo(tr_cal, "postorder")
  edges <- tr_post$edge
  elen <- if (!is.null(tr_post$edge.length)) {
    sanitize_branch_lengths(tr_post$edge.length, zero_floor = 1e-4)
  } else {
    rep(1, nrow(edges))
  }

  mu_down <- rep(NA_real_, total_nodes)
  var_down <- rep(0, total_nodes)
  mu_down[seq_len(n_tips)] <- tip_x

  tip_w_eff <- as.numeric(tip_w)
  tip_w_eff[!is.finite(tip_w_eff) | tip_w_eff < 1] <- 1

  # Flat postorder accumulation: child clades precede parent u in ape postorder
  sum_prec <- numeric(total_nodes)
  sum_prec_mu <- numeric(total_nodes)
  ch_all <- edges[, 2L]
  b_eff <- elen
  is_t <- ch_all <= n_tips
  if (any(is_t)) {
    b_eff[is_t] <- b_eff[is_t] / tip_w_eff[ch_all[is_t]]
  }
  for (i in seq_len(nrow(edges))) {
    p <- edges[i, 1L]
    c_node <- ch_all[i]
    mu_c <- mu_down[c_node]
    if (is.finite(mu_c)) {
      d <- b_eff[i] + var_down[c_node]
      if (d < 1e-8) {
        d <- 1e-8
      }
      prec <- 1 / d
      sp <- sum_prec[p] + prec
      spm <- sum_prec_mu[p] + prec * mu_c
      sum_prec[p] <- sp
      sum_prec_mu[p] <- spm
      mu_down[p] <- spm / sp
      var_down[p] <- 1 / sp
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
    if (u > n_tips && is.finite(mu_full[p])) {
      if (!is.finite(mu_down[u])) {
        mu_full[u] <- mu_full[p]
      } else if (is.finite(prec_full[p])) {
        b_pu <- elen[i]
        d_pu <- b_pu + var_down[u]
        prec_u_to_p <- 1 / if (d_pu < 1e-8) 1e-8 else d_pu
        prec_comp <- prec_full[p] - prec_u_to_p
        if (is.finite(prec_comp) && prec_comp > 1e-8) {
          mu_comp <- (prec_full[p] * mu_full[p] - prec_u_to_p * mu_down[u]) /
            prec_comp
          prec_p_to_u <- 1 / (b_pu + (1 / prec_comp))
          vd_u <- var_down[u]
          prec_u_down <- 1 / if (vd_u < 1e-8) 1e-8 else vd_u
          prec_full[u] <- prec_u_down + prec_p_to_u
          mu_full[u] <- (prec_u_down *
            mu_down[u] +
            prec_p_to_u * mu_comp) /
            prec_full[u]
        }
      }
    }
  }
  mu_full
}

#' Clade-level hypergeometric hot-node enrichment
#'
#' Computes exact one-sided hypergeometric upper-tail enrichment p-values and
#' Benjamini-Hochberg FDR q-values over all internal nodes. Accepts either
#' pre-accumulated O(N) postorder `clade_stats` or a legacy `partitions` list
#' from `ape::prop.part(tree)`.
#'
#' @param partitions Optional list of tip-index vectors from
#'   `ape::prop.part(tree)`. Ignored when `clade_stats` is supplied.
#' @param tip_val_vec Numeric vector of tip success counts.
#' @param tip_sp_vec Numeric vector of tip trial/species counts.
#' @param valid_tips Logical vector marking finite non-negative tips.
#' @param clade_stats Optional list with `n_desc`, `n_valid`, `clade_k`,
#'   `clade_n`, `total_active`, and `pool_neg` for internal nodes.
#' @return List with `pval` and BH-adjusted `qval` over internal nodes.
#' @noRd
compute_hot_nodes <- function(
  partitions = NULL,
  tip_val_vec,
  tip_sp_vec,
  valid_tips,
  clade_stats = NULL
) {
  # Clade enrichment as in Saslis-Lagoudakis et al. (2012),
  # doi:10.1073/pnas.1202242109, with an exact hypergeometric tail in place of
  # Phylocom nodesig randomization.
  if (!is.null(clade_stats)) {
    n_int <- length(clade_stats$n_desc)
    if (n_int == 0L) {
      return(list(pval = numeric(0L), qval = numeric(0L)))
    }
    internal_hot_p <- rep(NA_real_, n_int)
    total_active <- clade_stats$total_active
    if (total_active > 0L) {
      eligible <- clade_stats$n_desc >= 2L & clade_stats$n_valid >= 2L
      zero_or_small <- eligible &
        (clade_stats$clade_n < 2L | clade_stats$clade_k <= 0L)
      internal_hot_p[zero_or_small] <- 1
      test_mask <- eligible & !zero_or_small
      if (any(test_mask)) {
        internal_hot_p[test_mask] <- stats::phyper(
          q = clade_stats$clade_k[test_mask] - 1L,
          m = total_active,
          n = clade_stats$pool_neg,
          k = clade_stats$clade_n[test_mask],
          lower.tail = FALSE
        )
      }
    }
    internal_hot_q <- stats::p.adjust(internal_hot_p, method = "BH")
    return(list(pval = internal_hot_p, qval = internal_hot_q))
  }

  if (length(partitions) == 0L) {
    return(list(pval = numeric(0L), qval = numeric(0L)))
  }
  use_species_pool <- any(tip_sp_vec > 1, na.rm = TRUE) ||
    any(is.finite(tip_sp_vec) & tip_sp_vec == 0)
  if (use_species_pool) {
    tip_k <- ifelse(valid_tips & tip_val_vec > 0, round(tip_val_vec), 0)
    tip_n <- pmax(round(tip_sp_vec), tip_k, na.rm = TRUE)
    total_active <- sum(tip_k[valid_tips], na.rm = TRUE)
    total_pool <- sum(tip_n[valid_tips], na.rm = TRUE)
  } else {
    tip_k <- as.numeric(valid_tips & tip_val_vec > 0)
    tip_n <- as.numeric(valid_tips)
    total_active <- sum(tip_k)
    total_pool <- sum(tip_n)
  }
  pool_neg <- max(0L, total_pool - total_active)
  internal_hot_p <- vapply(
    partitions,
    function(descendants) {
      if (length(descendants) < 2L || total_active <= 0L) {
        return(NA_real_)
      }
      d_ok <- descendants[valid_tips[descendants]]
      if (length(d_ok) < 2L) {
        return(NA_real_)
      }
      if (use_species_pool) {
        k_clade <- sum(tip_k[d_ok], na.rm = TRUE)
        n_clade <- sum(tip_n[d_ok], na.rm = TRUE)
      } else {
        k_clade <- sum(tip_k[d_ok])
        n_clade <- length(d_ok)
      }
      if (n_clade < 2L || k_clade <= 0L) {
        return(1)
      }
      stats::phyper(
        q = k_clade - 1L,
        m = total_active,
        n = pool_neg,
        k = n_clade,
        lower.tail = FALSE
      )
    },
    numeric(1L)
  )
  internal_hot_q <- stats::p.adjust(internal_hot_p, method = "BH")
  list(pval = internal_hot_p, qval = internal_hot_q)
}

#' Precompute postorder binary PIC contrast topology and weights
#'
#' @param tr_bin Dichotomous `phylo` object with `edge.length`.
#' @return List with node indices, contrast weights, inverse variance sums, and
#'   root variance.
#' @noRd
prepare_binary_pic <- function(tr_bin) {
  n_s <- ape::Ntip(tr_bin)
  tr_p <- ape::reorder.phylo(tr_bin, "postorder")
  e_mat <- tr_p$edge
  elen <- tr_p$edge.length
  n_int <- tr_p$Nnode
  p_order <- unique(e_mat[, 1L], fromLast = TRUE)
  p_pos <- match(e_mat[, 1L], p_order)

  e1 <- integer(n_int)
  e2 <- integer(n_int)
  for (idx in seq_len(nrow(e_mat))) {
    pos <- p_pos[idx]
    if (e1[pos] == 0L) {
      e1[pos] <- idx
    } else {
      e2[pos] <- idx
    }
  }
  stopifnot(all(e1 > 0L & e2 > 0L))

  c1 <- e_mat[e1, 2L]
  c2 <- e_mat[e2, 2L]
  l1 <- elen[e1]
  l2 <- elen[e2]
  w1 <- numeric(n_int)
  w2 <- numeric(n_int)
  inv_s <- numeric(n_int)
  var_d <- numeric(n_s + n_int)

  for (k in seq_len(n_int)) {
    s1 <- l1[k] + var_d[c1[k]]
    s2 <- l2[k] + var_d[c2[k]]
    s_tot <- s1 + s2
    if (s_tot <= 1e-12) {
      inv_s[k] <- 0
      w1[k] <- 0.5
      w2[k] <- 0.5
      var_d[p_order[k]] <- 0
    } else {
      inv_s[k] <- 1 / s_tot
      w1[k] <- s2 * inv_s[k]
      w2[k] <- s1 * inv_s[k]
      var_d[p_order[k]] <- (s1 * s2) * inv_s[k]
    }
  }

  list(
    n_s = n_s,
    n_int = n_int,
    p_order = p_order,
    c1 = c1,
    c2 = c2,
    w1 = w1,
    w2 = w2,
    inv_s = inv_s,
    root_var = var_d[n_s + 1L]
  )
}

#' Evaluate vectorized postorder PIC MSE across a matrix of tip vectors
#'
#' @param pic_spec Output of `prepare_binary_pic()`.
#' @param x_mat Numeric matrix (`n_s x n_eval`), one tip trait vector per column.
#' @return List with `mse` (length `n_eval`) and `root_state` (length `n_eval`).
#' @noRd
eval_pic_mse_matrix <- function(pic_spec, x_mat) {
  n_s <- pic_spec$n_s
  n_int <- pic_spec$n_int
  n_eval <- ncol(x_mat)
  p_order <- pic_spec$p_order
  c1 <- pic_spec$c1
  c2 <- pic_spec$c2
  w1 <- pic_spec$w1
  w2 <- pic_spec$w2
  inv_s <- pic_spec$inv_s

  vals <- matrix(0, nrow = n_eval, ncol = n_s + n_int)
  vals[, seq_len(n_s)] <- t(x_mat)
  sum_sq <- numeric(n_eval)

  for (k in seq_len(n_int)) {
    v1 <- vals[, c1[k]]
    v2 <- vals[, c2[k]]
    d <- v1 - v2
    sum_sq <- sum_sq + (d * d) * inv_s[k]
    vals[, p_order[k]] <- w1[k] * v1 + w2[k] * v2
  }

  list(
    mse = sum_sq / n_int,
    root_state = vals[, n_s + 1L]
  )
}

#' Analytical Blomberg's K and randomization test on tip values
#'
#' `p_val` is the share of null data sets with a `K` at least as large as the
#' observed one. Fills the contrast buffer directly as `n_eval x (n_s + n_int)`
#' and computes `MSE_0` via the mean-centered sum-of-squares identity
#' \eqn{\sum (x_i - \bar{x})^2 + n (\bar{x} - \hat{a})^2} to avoid
#' transposing or duplicating large `(n_s x n_eval)` matrices.
#'
#' @param tree `phylo` object.
#' @param tip_val_vec Numeric vector of tip values on the scale analyzed; tips
#' with a non-finite value are left out.
#' @param n_perm Integer number of null data sets.
#' @param seed Integer RNG seed (caller `.Random.seed` is restored on exit).
#' @param null_draw Function without arguments returning one null vector of tip
#' values; the finite tip values are shuffled when `NULL`.
#' @return List with `K`, `p_val`, and `n_contrasts`.
#' @noRd
compute_blombergs_k <- function(
  tree,
  tip_val_vec,
  n_perm = 999L,
  seed = 42L,
  null_draw = NULL
) {
  n_tips <- ape::Ntip(tree)
  fin_idx <- which(is.finite(tip_val_vec))
  if (
    n_tips < 4L ||
      length(fin_idx) < 4L ||
      stats::sd(tip_val_vec[fin_idx]) == 0
  ) {
    return(list(K = NA_real_, p_val = NA_real_, n_contrasts = 0L))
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

  tr_sig <- tree
  tr_sig$tip.label <- as.character(seq_len(n_tips))
  if (is.null(tr_sig$edge.length)) {
    tr_sig <- ape::compute.brlen(tr_sig, method = "Grafen", power = 1)
  }
  if (length(fin_idx) < n_tips) {
    tr_sig <- ape::keep.tip(tr_sig, fin_idx)
  }
  tr_sig$edge.length <- sanitize_branch_lengths(
    tr_sig$edge.length,
    zero_floor = 1e-8
  )
  # Collapse unary nodes and clamp branch lengths before multi2di so resolved
  # polytomy edges stay 0
  tr_sig <- ape::collapse.singles(tr_sig)
  tr_bin <- ape::multi2di(tr_sig, random = FALSE)
  tip_idx_orig <- as.integer(tr_bin$tip.label)
  x_sig <- tip_val_vec[tip_idx_orig]
  n_s <- length(x_sig)
  pic_spec <- prepare_binary_pic(tr_bin)
  n_int <- pic_spec$n_int
  n_eval <- n_perm + 1L

  set.seed(seed)
  # Fill directly as (n_eval x (n_s + n_int)) without t(x_mat) or diff matrices
  vals <- matrix(0, nrow = n_eval, ncol = n_s + n_int)
  tip_cols <- seq_len(n_s)
  vals[1L, tip_cols] <- x_sig

  mean_obs <- sum(x_sig) / n_s
  dx_obs <- x_sig - mean_obs
  ss_obs <- sum(dx_obs * dx_obs)

  if (is.null(null_draw)) {
    x_bar <- rep(mean_obs, n_eval)
    ss_centered <- rep(ss_obs, n_eval)
    for (j in seq_len(n_perm)) {
      vals[j + 1L, tip_cols] <- sample(x_sig)
    }
  } else {
    x_bar <- numeric(n_eval)
    ss_centered <- numeric(n_eval)
    x_bar[1L] <- mean_obs
    ss_centered[1L] <- ss_obs
    for (j in seq_len(n_perm)) {
      row_j <- null_draw()[tip_idx_orig]
      vals[j + 1L, tip_cols] <- row_j
      mu_j <- sum(row_j) / n_s
      dx_j <- row_j - mu_j
      x_bar[j + 1L] <- mu_j
      ss_centered[j + 1L] <- sum(dx_j * dx_j)
    }
  }

  p_order <- pic_spec$p_order
  c1 <- pic_spec$c1
  c2 <- pic_spec$c2
  w1 <- pic_spec$w1
  w2 <- pic_spec$w2
  inv_s <- pic_spec$inv_s
  sum_sq <- numeric(n_eval)
  for (k in seq_len(n_int)) {
    v1 <- vals[, c1[k]]
    v2 <- vals[, c2[k]]
    d <- v1 - v2
    sum_sq <- sum_sq + (d * d) * inv_s[k]
    vals[, p_order[k]] <- w1[k] * v1 + w2[k] * v2
  }
  root_state <- vals[, n_s + 1L]
  mse <- sum_sq / n_int
  mse0 <- (ss_centered + n_s * (x_bar - root_state)^2) / (n_s - 1L)
  mse_ratio <- mse0 / mse

  one_cinv_one <- 1 / pic_spec$root_var
  tr_c <- sum(ape::node.depth.edgelength(tr_bin)[tip_cols])
  s_factor <- (tr_c - n_s / one_cinv_one) / (n_s - 1L)
  k_stat <- if (is.finite(mse_ratio[1L]) && s_factor > 0) {
    mse_ratio[1L] / s_factor
  } else {
    NA_real_
  }

  # Shuffles can only tie with the observed value up to rounding
  p_sig <- (sum(mse_ratio[-1L] >= mse_ratio[1L] * (1 - 1e-12), na.rm = TRUE) +
    1) /
    (n_perm + 1)
  list(
    K = as.numeric(k_stat),
    p_val = as.numeric(p_sig),
    n_contrasts = n_int
  )
}
