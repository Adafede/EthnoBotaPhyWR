test_that("calculate_branches_values computes tip and internal node values", {
  calc <- pkg_internal("calculate_branches_values")
  tree <- ape::read.tree(text = "(A,(B,C));")
  df <- data.frame(
    taxon_name = c("A", "B", "C"),
    value = c(1, 2, 4),
    stringsAsFactors = FALSE
  )

  result <- calc(tree, df, "value", "score")

  tip_values <- result$score[result$is_tip]
  expect_equal(sort(tip_values), c(1, 2, 4))
  expect_equal(result$count[result$node == 4], mean(c(1, 2, 4)))
  expect_equal(result$count[result$node == 5], mean(c(2, 4)))
  expect_equal(
    result$score[result$node == 5],
    mean(c(mean(c(2, 4)), mean(c(1, 2, 4))))
  )
})

test_that("calculate_branches_values rejects invalid inputs", {
  calc <- pkg_internal("calculate_branches_values")
  tree <- ape::read.tree(text = "(A,(B,C));")
  df <- data.frame(
    taxon_name = c("A", "B", "C"),
    value = c(1, 2, 4),
    stringsAsFactors = FALSE
  )

  expect_error(calc("not a tree", df, "value", "score"), "phylo")
  expect_error(calc(tree, df, "missing_column", "score"), "variable")
})

test_that("calculate_branches_values phylo method and EB shrinkage respect topology", {
  calc <- pkg_internal("calculate_branches_values")
  # Asymmetric tree: A is sister to clade (B, C, D)
  tree <- ape::read.tree(text = "(A:1,((B:1,C:1):1,D:1):1);")
  df <- data.frame(
    taxon_name = c("A", "B", "C", "D"),
    value = c(10, 0, 0, 0),
    species_count = c(10, 10, 10, 10),
    stringsAsFactors = FALSE
  )
  res_mean <- calc(tree, df, "value", "score", method = "mean")
  res_phylo <- calc(tree, df, "value", "score", method = "phylo")

  # Root (node 5): flat tip mean is 10/4 = 2.5, whereas phylogenetic pruning
  # weights sister lineage A more strongly than 1/4 because (B,C,D) share ancestry
  expect_equal(res_mean$count[res_mean$node == 5], 2.5)
  expect_gt(
    res_phylo$phylo_asr[res_phylo$node == 5],
    res_mean$count[res_mean$node == 5]
  )
  # Tips carry a rate; clades carry their observed totals instead
  expect_true(all(is.finite(res_phylo$eb_rate[res_phylo$node <= 4])))
  expect_true(all(is.na(res_phylo$eb_rate[res_phylo$node > 4])))
  bcd <- res_phylo[res_phylo$node == ape::getMRCA(tree, c("B", "D")), ]
  expect_identical(c(bcd$clade_count, bcd$clade_species), c(0, 30))
  root <- res_phylo[res_phylo$node == 5, ]
  expect_identical(c(root$clade_count, root$clade_species), c(10, 40))
})

test_that("felsenstein_asr respects postorder leaf-before-clade order and tip weights", {
  calc <- pkg_internal("calculate_branches_values")

  # ape::reorder.phylo(tr, "postorder") emits root's leaf edge first here
  tr_leaf_first <- ape::read.tree(text = "(A:1,(B:1,C:1):1);")
  df_vals <- data.frame(
    taxon_name = c("A", "B", "C"),
    value = c(0, 10, 10),
    stringsAsFactors = FALSE
  )
  res1 <- calc(tr_leaf_first, df_vals, "value", "score", method = "phylo")
  root_node <- ape::Ntip(tr_leaf_first) + 1L
  # Var(child clade root) = 1 + 1/(1+1) = 1.5; weights proportional to 1/1 and 1/1.5
  # => root ASR = (1 * 0 + (1/1.5) * 10) / (1 + 1/1.5) = 4.0
  expect_equal(res1$phylo_asr[res1$node == root_node], 4.0, tolerance = 1e-6)

  # Positive terminal branch scaling when tip_weight > 1
  tr_star <- ape::read.tree(text = "(A:1,B:1,C:1);")
  df_w <- data.frame(
    taxon_name = c("A", "B", "C"),
    value = c(100, 0, 0),
    tip_weight = c(10, 1, 1),
    stringsAsFactors = FALSE
  )
  res2 <- calc(tr_star, df_w, "value", "score", method = "phylo")
  expect_equal(
    res2$phylo_asr[res2$node == 4L],
    (10 * 100 + 0 + 0) / 12,
    tolerance = 1e-5
  )
})

test_that("Blomberg K matches exact vcv GLS formula, ignores NAs, and preserves RNG", {
  calc <- pkg_internal("calculate_branches_values")

  ref_blomberg_k <- function(tr, x_raw) {
    keep <- which(is.finite(x_raw))
    tr_k <- if (length(keep) < length(tr$tip.label)) {
      kept_names <- tr$tip.label[keep]
      x_raw <- x_raw[keep]
      tr_sub <- ape::keep.tip(tr, keep)
      x_raw <- x_raw[match(tr_sub$tip.label, kept_names)]
      tr_sub
    } else {
      tr
    }
    x <- log1p(pmax(0, x_raw))
    cov_mat <- ape::vcv.phylo(tr_k)
    cov_inv <- solve(cov_mat)
    n <- length(x)
    one <- rep(1, n)
    a_hat <- as.numeric(
      (t(one) %*% cov_inv %*% x) / (t(one) %*% cov_inv %*% one)
    )
    dx <- x - a_hat
    mse0 <- as.numeric(t(dx) %*% dx) / (n - 1)
    mse <- as.numeric(t(dx) %*% cov_inv %*% dx) / (n - 1)
    expected_ratio <- (sum(diag(cov_mat)) - n / sum(cov_inv)) / (n - 1)
    (mse0 / mse) / expected_ratio
  }

  # Bifurcating tree with an NA tip
  set.seed(11)
  tr_bin <- ape::rcoal(16)
  vals_bin <- seq_len(16) * 2
  vals_bin[5L] <- NA_real_
  df_bin <- data.frame(
    taxon_name = tr_bin$tip.label,
    value = vals_bin,
    stringsAsFactors = FALSE
  )

  set.seed(777)
  seed_before <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  r1 <- calc(tr_bin, df_bin, "value", "score", method = "phylo")
  seed_after <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  r2 <- calc(tr_bin, df_bin, "value", "score", method = "phylo")

  expect_identical(seed_before, seed_after)
  expect_identical(attr(r1, "phylo_signal"), attr(r2, "phylo_signal"))

  x_ref_bin <- df_bin$value[match(tr_bin$tip.label, df_bin$taxon_name)]
  k_ref_bin <- ref_blomberg_k(tr_bin, x_ref_bin)
  expect_equal(attr(r1, "phylo_signal")$K, k_ref_bin, tolerance = 1e-10)
  expect_equal(attr(r1, "phylo_signal")$n_contrasts, 14L)

  # Polytomous tree without edge lengths (Grafen-calibrated internally)
  tr_poly <- ape::read.tree(
    text = "((T1,T2,T3,T4),(T5,T6,(T7,T8,T9)),T10);"
  )
  df_poly <- data.frame(
    taxon_name = tr_poly$tip.label,
    value = c(100, 90, 95, 88, 1, 2, 0, 1, 0, 5),
    stringsAsFactors = FALSE
  )
  r_poly <- calc(tr_poly, df_poly, "value", "score", method = "phylo")
  tr_graf <- ape::compute.brlen(tr_poly, method = "Grafen", power = 1)
  tr_graf$edge.length <- pmax(1e-8, tr_graf$edge.length)
  k_ref_poly <- ref_blomberg_k(
    tr_graf,
    df_poly$value[match(tr_poly$tip.label, df_poly$taxon_name)]
  )
  expect_equal(attr(r_poly, "phylo_signal")$K, k_ref_poly, tolerance = 1e-10)
})

test_that("Beta-Binomial EB gives the prior mean to taxa without known species", {
  eb <- pkg_internal("eb_beta_binomial_rate")
  k <- c(0, 0, 5, 0, 6)
  n <- c(0, 10, 10, 10, 10)

  # Moments over n > 0: Var(k / n) = m (1 - m) (rho + (1 - rho) mean(1 / n)),
  # rho = 1 / (alpha + beta + 1) (Kleinman 1973)
  m <- 11 / 40
  v <- stats::var(c(0, 0.5, 0, 0.6))
  rho <- (v / (m * (1 - m)) - 0.1) / (1 - 0.1)
  expect_equal(m * (1 - m) * (rho + (1 - rho) * 0.1), v)
  conc <- 1 / rho - 1
  alpha <- m * conc
  beta <- (1 - m) * conc
  expected <- c(m, (k[-1L] + alpha) / (n[-1L] + alpha + beta))

  expect_equal(eb(k, n), expected, tolerance = 1e-12)
  expect_identical(eb(c(1, NA), c(2, 3))[2L], NA_real_)
})

test_that("Beta-Binomial EB weights mean and dispersion alike when richness varies", {
  eb <- pkg_internal("eb_beta_binomial_rate")
  # A few monotypic taxa in use among many species-rich taxa without use
  k <- c(rep(1, 4), rep(0, 16), rep(2, 10))
  n <- c(rep(1, 10), rep(5, 10), rep(100, 10))

  # Kleinman (1973) with weights n: the expected weighted sum of squares is
  # m (1 - m) (rho B + (1 - rho) A)
  m <- sum(k) / sum(n)
  s <- sum(n * (k / n - m)^2)
  a <- length(n) - 1
  b <- sum(n) - sum(n^2) / sum(n)
  rho <- (s / (m * (1 - m)) - a) / (b - a)
  conc <- 1 / rho - 1
  expect_gt(conc, 1)
  expect_lt(conc, 200)
  expect_equal(eb(k, n), (k + m * conc) / (n + conc), tolerance = 1e-12)
})

test_that("Beta-Binomial EB clamps the concentration when there is no overdispersion", {
  eb <- pkg_internal("eb_beta_binomial_rate")
  # Var(k / n) below binomial noise -> rho <= 0 -> alpha + beta = 200
  k <- c(1, 2, 0)
  n <- c(2, 4, 1)
  m <- 3 / 7
  expect_equal(eb(k, n), (k + 200 * m) / (n + 200), tolerance = 1e-12)
  # Bernoulli trials only (all n = 1): rho not identified -> alpha + beta = 1
  expect_equal(eb(c(1, 0, 0), c(1, 1, 1)), (c(1, 0, 0) + 1 / 3) / 2)
})

test_that("Beta-Binomial EB keeps a proper prior when no taxon has a use", {
  eb <- pkg_internal("eb_beta_binomial_rate")
  rate <- eb(c(0, 0, 0), c(3, 5, 0))
  # alpha floored at 1e-3, alpha + beta = 2
  expect_equal(rate, c(1e-3 / 5.001, 1e-3 / 7.001, 1e-3 / 2.001))
  expect_true(all(rate > 0))
})

test_that("zero-species tips are not counted as observed non-medicinal species", {
  calc <- pkg_internal("calculate_branches_values")
  eb <- pkg_internal("eb_beta_binomial_rate")
  tree <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
  df <- data.frame(
    taxon_name = c("A", "B", "C", "D"),
    value = c(3, 0, 1, 0),
    species_count = c(5, 0, 4, 2),
    stringsAsFactors = FALSE
  )
  res <- calc(tree, df, "value", "score", method = "phylo")
  tips <- res[res$is_tip, ]
  expect_warning(
    calc(tree, rbind(df, df[1L, ]), "value", "score"),
    "2 rows map to 1 tip"
  )
  expect_equal(
    tips$eb_rate[match(df$taxon_name, tips$label)],
    eb(df$value, df$species_count),
    tolerance = 1e-12
  )

  # Clade (A, B): 3 of 5 species against 4 of 11 overall (Beta-Binomial test)
  node_ab <- ape::getMRCA(tree, c("A", "B"))
  p_ab <- res$hot_node_pval[res$node == node_ab]
  expect_true(is.finite(p_ab) && p_ab > 0 && p_ab <= 1)
  expect_lt(
    p_ab,
    res$hot_node_pval[res$node == ape::getMRCA(tree, c("C", "D"))]
  )
})

test_that("calculate_branches_values handles empty clades, small trees, non-finite inputs, and midpoint rule", {
  calc <- pkg_internal("calculate_branches_values")

  # Empty/all-zero clade (total_active == 0) and small tree (< 4 tips)
  tr_small <- ape::read.tree(text = "(A:1,(B:1,C:1):1);")
  df_zero <- data.frame(
    taxon_name = c("A", "B", "C"),
    value = c(0, 0, 0),
    species_count = c(2, 3, 4),
    stringsAsFactors = FALSE
  )
  res_zero <- calc(tr_small, df_zero, "value", "score", method = "phylo")
  expect_true(all(is.na(res_zero$hot_node_pval)))
  expect_false(any(res_zero$is_hot_node))
  expect_true(is.na(attr(res_zero, "phylo_signal")$K))
  expect_identical(attr(res_zero, "phylo_signal")$n_contrasts, 0L)

  # NaN/Inf and structured warning on non-numeric variable string
  tr4 <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
  df_bad <- data.frame(
    taxon_name = c("A", "B", "C", "D"),
    value = c("4", "NaN", "Inf", "bad"),
    species_count = c(10, Inf, NaN, 2),
    stringsAsFactors = FALSE
  )
  expect_warning(
    res_bad <- calc(tr4, df_bad, "value", "score", method = "mean"),
    "calculate_branches_values\\(value\\)"
  )
  expect_equal(res_bad$score[which(res_bad$label == "A")], 4)
  expect_true(is.na(res_bad$score[which(res_bad$label == "B")]))

  # Midpoint display rule: tips unsmoothed, internal nodes = (node + parent) / 2
  df_mid <- data.frame(
    taxon_name = c("A", "B", "C", "D"),
    value = c(10, 2, 0, 4),
    species_count = c(10, 5, 5, 8),
    stringsAsFactors = FALSE
  )
  for (m in c("mean", "phylo")) {
    res_m <- calc(tr4, df_mid, "value", "score", method = m)
    col_src <- if (m == "phylo") "phylo_asr" else "count"
    tips_m <- res_m[res_m$is_tip, ]
    int_m <- res_m[!res_m$is_tip, ]
    expect_equal(tips_m$score, tips_m[[col_src]])
    p_vals <- res_m[[col_src]][match(int_m$parent, res_m$node)]
    expect_equal(int_m$score, (int_m[[col_src]] + p_vals) / 2)
  }
})

test_that("vectorized Blomberg K matches ape::pic to 1e-12 on bifurcating and polytomous trees", {
  k_fn <- pkg_internal("compute_blombergs_k")
  prep_fn <- pkg_internal("prepare_binary_pic")
  eb_fn <- pkg_internal("eb_beta_binomial_rate")
  asr_fn <- pkg_internal("felsenstein_asr")
  hot_fn <- pkg_internal("compute_hot_nodes")

  verify_against_ape_pic <- function(tr_in, vals, seed = 42L, n_perm = 49L) {
    res_k <- k_fn(tr_in, vals, n_perm = n_perm, seed = seed)
    tr_sig <- tr_in
    if (is.null(tr_sig$edge.length)) {
      tr_sig <- ape::compute.brlen(tr_sig, method = "Grafen", power = 1)
    }
    tr_sig$edge.length <- pmax(1e-8, as.numeric(tr_sig$edge.length))
    tr_bin <- ape::multi2di(tr_sig, random = FALSE)
    x_sig <- stats::setNames(
      vals[match(tr_bin$tip.label, tr_in$tip.label)],
      tr_bin$tip.label
    )
    mse_obs <- mean(ape::pic(x_sig, tr_bin)^2)
    set.seed(seed)
    mse_perm <- replicate(n_perm, {
      xp <- sample(x_sig)
      names(xp) <- tr_bin$tip.label
      mean(ape::pic(xp, tr_bin)^2, na.rm = TRUE)
    })
    p_ref <- (sum(mse_perm <= mse_obs, na.rm = TRUE) + 1) / (n_perm + 1)

    expect_equal(res_k$p_val, p_ref, tolerance = 1e-12)
    expect_identical(res_k$n_contrasts, length(x_sig) - 1L)
  }

  set.seed(7)
  verify_against_ape_pic(
    ape::rcoal(20L),
    sample(0:50, 20L, replace = TRUE)
  )
  tr_poly <- ape::read.tree(
    text = "((T1,T2,T3,T4),(T5,T6,(T7,T8,T9)),T10);"
  )
  verify_against_ape_pic(
    tr_poly,
    c(100, 90, 95, 88, 1, 2, 0, 1, 0, 5)
  )

  # Boundary guards in comparative helpers
  expect_error(eb_fn(c(5), c(2)), "0 <= k <= n")
  expect_true(all(is.na(eb_fn(c(0, 0), c(0, 0)))))
  tr1 <- ape::read.tree(text = "(A);")
  tr1$Nnode <- 0L
  expect_identical(asr_fn(tr1, 1, 1), 1)
  tr1_node <- ape::read.tree(text = "(A);")
  expect_identical(asr_fn(tr1_node, 2, 1), c(2, 2))

  # prepare_binary_pic zero branch-length guard (s_tot <= 1e-12)
  tr_z <- ape::read.tree(text = "((A:0,B:0):1,C:1);")
  pic_z <- prep_fn(tr_z)
  expect_identical(pic_z$inv_s[1L], 0)
  expect_identical(pic_z$w1[1L], 0.5)
  expect_identical(pic_z$w2[1L], 0.5)

  # compute_blombergs_k restores absence of .Random.seed when initially unset
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  } else {
    NULL
  }
  withr_restore <- function() {
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }
  on.exit(withr_restore(), add = TRUE)
  if (had_seed) {
    rm(".Random.seed", envir = globalenv())
  }
  tr4 <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
  k_res <- k_fn(tr4, c(1, 2, 3, 4), n_perm = 9L, seed = 11L)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  expect_true(is.finite(k_res$K))

  # calculate_branches_values preserves node.label and root.edge
  calc <- pkg_internal("calculate_branches_values")
  tr4$node.label <- c("Root", "N1", "N2")
  tr4$root.edge <- 0.5
  df_nl <- data.frame(
    taxon_name = c("A", "B", "C", "D"),
    value = c(1, 2, 3, 4),
    species_count = c(1, 1, 1, 1),
    stringsAsFactors = FALSE
  )
  bv_nl <- calc(tr4, df_nl, "value", "score", method = "phylo")
  expect_identical(bv_nl$label[!bv_nl$is_tip], c("Root", "N1", "N2"))
  expect_identical(
    bv_nl$branch.length[bv_nl$parent == bv_nl$node],
    0.5
  )

  expect_identical(
    hot_fn(clade_stats = list(n_desc = integer(0L))),
    list(pval = numeric(0L), qval = numeric(0L))
  )
  expect_true(all(is.na(
    hot_fn(
      clade_stats = list(
        n_desc = 1L,
        n_valid = 1L,
        clade_k = 1,
        clade_n = 2,
        total_active = 1,
        pool_neg = 1
      )
    )$pval
  )))

  # Two-pass Felsenstein ML upward pass vs exact analytical & ape::ace ML on asymmetric tree
  tr_asym <- ape::read.tree(text = "(((A:1,B:2):1,C:1.5):2,D:1);")
  x_asym <- c(A = 0, B = 0, C = 10, D = 100)
  asr_asym <- asr_fn(tr_asym, unname(x_asym), rep(1, 4))
  expect_equal(asr_asym[5:7], c(75, 25, 10), tolerance = 1e-12)
  ace_ml <- unname(
    ape::ace(x_asym, tr_asym, type = "continuous", method = "ML")$ace
  )
  expect_equal(asr_asym[5:7], ace_ml, tolerance = 1e-3)

  # OTT ID tip matching with missing-OTT fallback, 1-tip Nnode == 0, and hot_node_qval < 0.05
  tr_ott <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
  tr_ott$tip_id_ott <- c("101", "102", "103", "104")
  df_ott <- data.frame(
    taxon_name = c("WrongA", "WrongB", "C", "WrongD"),
    taxon_id_ott = c("101", "102", NA_character_, "104"),
    value = c(8, 0, 2, 1),
    species_count = c(10, 2, 5, 4),
    stringsAsFactors = FALSE
  )
  bv_ott <- calc(tr_ott, df_ott, "value", "score", method = "phylo")
  expect_equal(bv_ott$count[bv_ott$is_tip & bv_ott$label == "A"], 8)
  expect_equal(bv_ott$count[bv_ott$is_tip & bv_ott$label == "C"], 2)

  tr1_zero <- ape::read.tree(text = "(Solo);")
  tr1_zero$Nnode <- 0L
  bv_solo <- calc(
    tr1_zero,
    data.frame(
      taxon_name = "Solo",
      value = 3,
      species_count = 5,
      stringsAsFactors = FALSE
    ),
    "value",
    "score"
  )
  expect_identical(nrow(bv_solo), 1L)
  expect_identical(bv_solo$count, 3)

  # compute_hot_nodes handles eb_prior = NULL, degenerate prior fallback, and
  # preserves caller .Random.seed
  tr_mc <- ape::reorder.phylo(
    ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);"),
    "postorder"
  )
  cs_mc <- list(
    n_desc = c(4L, 2L, 2L),
    n_valid = c(4L, 2L, 2L),
    clade_k = c(8, 7, 1),
    clade_n = c(20, 10, 10),
    total_active = 8,
    pool_neg = 12
  )
  set.seed(55L)
  seed_pre <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  hot_fit <- hot_fn(
    clade_stats = cs_mc,
    use_species_pool = TRUE,
    edges = tr_mc$edge,
    n_tips = 4L,
    valid_tips = rep(TRUE, 4L),
    tip_k = c(4, 3, 1, 0),
    tip_n = c(5, 5, 5, 5),
    eb_prior = NULL,
    n_perm = 99L,
    seed = 42L
  )
  seed_post <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  expect_identical(seed_pre, seed_post)
  expect_equal(hot_fit$pval[1L], 1, tolerance = 1e-12)
  expect_lt(hot_fit$pval[2L], hot_fit$pval[3L])

  hot_deg <- hot_fn(
    clade_stats = cs_mc,
    use_species_pool = TRUE,
    edges = tr_mc$edge,
    n_tips = 4L,
    valid_tips = rep(TRUE, 4L),
    tip_k = c(4, 3, 1, 0),
    tip_n = c(5, 5, 5, 5),
    eb_prior = c(NA_real_, -1),
    n_perm = 99L,
    seed = 42L
  )
  hot_half <- hot_fn(
    clade_stats = cs_mc,
    use_species_pool = TRUE,
    edges = tr_mc$edge,
    n_tips = 4L,
    valid_tips = rep(TRUE, 4L),
    tip_k = c(4, 3, 1, 0),
    tip_n = c(5, 5, 5, 5),
    eb_prior = c(0.5, 0.5),
    n_perm = 99L,
    seed = 42L
  )
  expect_identical(hot_deg, hot_half)

  # prepare_binary_pic exact boundary at s_tot == 1e-12 vs > 1e-12
  tr_b1 <- ape::read.tree(text = "((A:5e-13,B:5e-13):1,C:1);")
  expect_identical(prep_fn(tr_b1)$inv_s[1L], 0)
  tr_b2 <- ape::read.tree(text = "((A:1e-12,B:1e-12):1,C:1);")
  expect_gt(prep_fn(tr_b2)$inv_s[1L], 0)

  # Exact hot_node_qval == 0.05 boundary (is_hot_node uses strict < 0.05)
  tr_q <- ape::read.tree(text = "((A:1,B:1):1,C:1);")
  df_q <- data.frame(
    taxon_name = c("A", "B", "C"),
    value = c(1, 0, 0),
    species_count = c(1, 1, 78),
    stringsAsFactors = FALSE
  )
  testthat::local_mocked_bindings(
    compute_hot_nodes = function(...) {
      list(pval = c(0.05, 1), qval = c(0.05, 1))
    },
    .package = "EthnoBotaPhyWR"
  )
  bv_exact <- calc(tr_q, df_q, "value", "score", method = "phylo")
  expect_false(any(bv_exact$is_hot_node))
})

test_that("calculate_branches_values matches NA tip_id_ott via taxon_name fallback", {
  calc <- pkg_internal("calculate_branches_values")
  tr_na_ott <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
  tr_na_ott$tip_id_ott <- c("101", NA_character_, NA_character_, "104")
  df_na_ott <- data.frame(
    taxon_name = c("A", "C", "B", "D"),
    taxon_id_ott = c("101", NA_character_, NA_character_, "104"),
    value = c(10, 99, 5, 20),
    score = c(1, 1, 1, 1),
    stringsAsFactors = FALSE
  )
  bv_na_ott <- expect_no_warning(
    calc(tr_na_ott, df_na_ott, "value", "score", method = "mean")
  )
  tip_rows <- bv_na_ott[bv_na_ott$node <= 4L, ]
  expect_identical(
    tip_rows$count[match(c("A", "B", "C", "D"), tr_na_ott$tip.label)],
    c(10, 5, 99, 20)
  )
})

test_that("calculate_branches_values prefers exact taxon_name on OTT collision and supports compute_signal=FALSE", {
  calc <- pkg_internal("calculate_branches_values")
  tr <- ape::read.tree(
    text = "((Bulbophyllum:1,Vanda:1):1,(Oncidium:1,Other:1):1);"
  )
  tr$tip_id_ott <- c("10", "20", "30", "40")
  df_syn_first <- data.frame(
    taxon_name = c(
      "Saccoglossum",
      "Bulbophyllum",
      "Eparmatostigma",
      "Vanda",
      "Mexicoa",
      "Oncidium",
      "AliasOther"
    ),
    taxon_id_ott = c("10", "10", "20", "20", "30", "30", "40"),
    value = c(0, 43, 0, 7, 0, 3, 5),
    species_count = c(0, 2046, 0, 84, 0, 372, 12),
    stringsAsFactors = FALSE
  )
  expect_warning(
    res <- calc(tr, df_syn_first, "value", "score", method = "phylo"),
    "6 rows map to 3 tip\\(s\\)"
  )
  tips <- res[res$is_tip, ]
  expect_identical(
    tips$count[match(
      c("Bulbophyllum", "Vanda", "Oncidium", "Other"),
      tips$label
    )],
    c(43, 7, 3, 5)
  )
  res_nosig <- suppressWarnings(
    calc(
      tr,
      df_syn_first,
      "value",
      "score",
      method = "phylo",
      compute_signal = FALSE
    )
  )
  expect_null(attr(res_nosig, "phylo_signal"))
})

test_that("sanitize_branch_lengths, felsenstein_asr, compute_blombergs_k, and compute_hot_nodes guard edge cases", {
  san_fn <- pkg_internal("sanitize_branch_lengths")
  asr_fn <- pkg_internal("felsenstein_asr")
  k_fn <- pkg_internal("compute_blombergs_k")
  hot_fn <- pkg_internal("compute_hot_nodes")

  expect_identical(
    san_fn(c(NA, NaN, -Inf, Inf, -2, 0, 1e-6, 0.5), zero_floor = 1e-4),
    c(1, 1, 1, 1, 1e-4, 1e-4, 1e-4, 0.5)
  )
  expect_identical(
    san_fn(c(-Inf, Inf, -1, 0, 1e-10, 2), zero_floor = 1e-8),
    c(1, 1, 1e-8, 1e-8, 1e-8, 2)
  )

  # felsenstein_asr handles -Inf, +Inf, NA, and negative finite branch lengths
  tr_bad <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
  tr_bad$edge.length <- c(-Inf, Inf, NA_real_, -3, 0, 2)
  asr_out <- asr_fn(tr_bad, c(0, 10, 20, 30), rep(1, 4))
  expect_true(all(is.finite(asr_out)))

  # compute_blombergs_k handles NA/Inf/negative edges and duplicate tip labels
  tr_dup <- ape::read.tree(text = "((Dup:1,Dup:1):1,(C:1,D:1):1);")
  tr_dup$edge.length <- c(NA_real_, Inf, -1, 1, 1, 1)
  k_dup <- k_fn(tr_dup, c(100, 0, 1, 5), n_perm = 19L, seed = 7L)
  expect_true(is.finite(k_dup$K))
  expect_identical(k_dup$n_contrasts, 3L)

  tr_dup_distinct <- tr_dup
  tr_dup_distinct$tip.label <- c("T1", "T2", "T3", "T4")
  k_ref <- k_fn(tr_dup_distinct, c(100, 0, 1, 5), n_perm = 19L, seed = 7L)
  expect_identical(k_dup, k_ref)

  # compute_hot_nodes handles exact hypergeometric branch and zero-species clades
  hot_bin <- hot_fn(
    clade_stats = list(
      n_desc = c(4L, 2L, 2L),
      n_valid = c(4L, 2L, 2L),
      clade_k = c(1, 1, 0),
      clade_n = c(2, 2, 0),
      total_active = 1,
      pool_neg = 1
    ),
    use_species_pool = FALSE
  )
  expect_equal(
    hot_bin$pval[2L],
    stats::phyper(0, m = 1, n = 1, k = 2, lower.tail = FALSE),
    tolerance = 1e-12
  )
  expect_identical(hot_bin$pval[3L], 1)

  # calculate_branches_values on disconnected Nnode > 0 tree with no edges
  tr_disc <- structure(
    list(
      edge = matrix(integer(0L), nrow = 0L, ncol = 2L),
      tip.label = "Solo",
      Nnode = 1L
    ),
    class = "phylo"
  )
  bv_disc <- pkg_internal("calculate_branches_values")(
    tr_disc,
    data.frame(taxon_name = "Solo", value = 1, stringsAsFactors = FALSE),
    "value",
    "score"
  )
  expect_true(all(is.na(bv_disc$hot_node_pval)))
})

test_that("felsenstein_asr matches exact weighted Laplacian including unobserved internal clades", {
  asr_fn <- pkg_internal("felsenstein_asr")

  solve_bm_laplacian <- function(tr, tip_x, tip_w) {
    n_t <- ape::Ntip(tr)
    n_n <- ape::Nnode(tr)
    total <- n_t + n_n
    edges <- tr$edge
    elen <- pmax(1e-4, as.numeric(tr$edge.length))
    is_t <- edges[, 2L] <= n_t
    elen[is_t] <- elen[is_t] / tip_w[edges[is_t, 2L]]
    lap <- matrix(0, nrow = total, ncol = total)
    for (k in seq_len(nrow(edges))) {
      p <- edges[k, 1L]
      c_node <- edges[k, 2L]
      w <- 1 / elen[k]
      lap[p, p] <- lap[p, p] + w
      lap[c_node, c_node] <- lap[c_node, c_node] + w
      lap[p, c_node] <- lap[p, c_node] - w
      lap[c_node, p] <- lap[c_node, p] - w
    }
    obs <- which(is.finite(tip_x))
    unobs_tips <- which(!is.finite(tip_x))
    int_nodes <- seq.int(n_t + 1L, total)
    unk <- c(unobs_tips, int_nodes)
    mu <- rep(NA_real_, total)
    mu[obs] <- tip_x[obs]
    mu_unk <- as.numeric(solve(
      lap[unk, unk, drop = FALSE],
      -lap[unk, obs, drop = FALSE] %*% tip_x[obs]
    ))
    mu[int_nodes] <- mu_unk[seq.int(length(unobs_tips) + 1L, length(unk))]
    mu
  }

  # Nested unobserved clade attached to an internal non-root node
  tr_u1 <- ape::read.tree(
    text = "(((A:1.2,B:0.8):0.5,((U1:1.0,U2:0.6):0.7,(U3:1.4,U4:0.9):0.3):0.4):0.9,(C:1.5,D:0.7):0.6);"
  )
  tx1 <- c(12, 3, NA_real_, NA_real_, NA_real_, NA_real_, 25, 1)
  tw1 <- c(2, 1, 1, 1, 1, 1, 3, 1)
  got1 <- asr_fn(tr_u1, tx1, tw1)
  ref1 <- solve_bm_laplacian(tr_u1, tx1, tw1)
  expect_true(all(is.finite(got1[seq.int(
    ape::Ntip(tr_u1) + 1L,
    ape::Ntip(tr_u1) + ape::Nnode(tr_u1)
  )])))
  expect_equal(got1, ref1, tolerance = 1e-10)

  # Unobserved clade attached directly to root
  tr_u2 <- ape::read.tree(
    text = "((A:1,B:2):0.5,((U1:1,U2:1):0.7,(U3:2,U4:1):0.3):0.4);"
  )
  tx2 <- c(10, 4, NA_real_, NA_real_, NA_real_, NA_real_)
  tw2 <- rep(1, 6L)
  got2 <- asr_fn(tr_u2, tx2, tw2)
  ref2 <- solve_bm_laplacian(tr_u2, tx2, tw2)
  expect_equal(got2, ref2, tolerance = 1e-10)
})

test_that("comparative helpers guard unary nodes and non-finite tip weights", {
  k_fn <- pkg_internal("compute_blombergs_k")
  prep_fn <- pkg_internal("prepare_binary_pic")
  asr_fn <- pkg_internal("felsenstein_asr")

  tr_unary <- ape::read.tree(text = "(((A:1,B:1):1):0.5,(C:1,D:1):1);")
  expect_gt(tr_unary$Nnode, 3L)
  k_res <- k_fn(tr_unary, c(10, 8, 1, 2), n_perm = 19L, seed = 5L)
  expect_true(is.finite(k_res$K))
  expect_identical(k_res$n_contrasts, 3L)
  expect_error(prep_fn(tr_unary))

  tr_star <- ape::read.tree(text = "(A:1,B:1,C:1);")
  asr_inf <- asr_fn(tr_star, c(9, 0, 0), c(Inf, -Inf, NaN))
  expect_true(all(is.finite(asr_inf)))
  expect_equal(asr_inf[4L], 3, tolerance = 1e-12)
})

test_that("phylogenetic signal of use is measured on the rate, not the count", {
  calc <- pkg_internal("calculate_branches_values")
  k_fn <- pkg_internal("compute_blombergs_k")
  set.seed(3)
  tr <- ape::rcoal(12)
  df <- data.frame(
    taxon_name = tr$tip.label,
    species_count = c(0, 400, 300, 200, 100, 50, 40, 30, 20, 10, 5, 2),
    ethnobotanical_count = c(0, 40, 3, 20, 1, 5, 0, 3, 0, 1, 0, 1),
    stringsAsFactors = FALSE
  )
  res <- calc(tr, df, "ethnobotanical_count", "score", method = "phylo")
  sig <- attr(res, "phylo_signal")
  # The tip without known species has no rate and is left out
  expect_identical(sig$n_contrasts, 10L)
  rate <- res$eb_rate[match(tr$tip.label, res$label)]
  rate[df$species_count[match(tr$tip.label, df$taxon_name)] == 0] <- NA
  expect_equal(sig$K, k_fn(tr, stats::qlogis(rate))$K)
})

test_that("richness clustered on the tree is not taken for a signal of use", {
  calc <- pkg_internal("calculate_branches_values")
  k_fn <- pkg_internal("compute_blombergs_k")
  tree <- ape::compute.brlen(ape::stree(64, "balanced"), "Grafen")
  # Clades of 16 tips differ in richness; use is drawn independently of the tree
  n <- rep(c(1, 10, 100, 1000), each = 16)
  set.seed(1)
  df <- data.frame(
    taxon_name = tree$tip.label,
    species_count = n,
    ethnobotanical_count = stats::rbinom(64, n, stats::rbeta(64, 0.2, 10))
  )
  res <- calc(tree, df, "ethnobotanical_count", "score", method = "phylo")
  shuffled <- k_fn(tree, stats::qlogis(res$eb_rate[seq_len(64)]))
  expect_lt(shuffled$p_val, 0.05)
  expect_gt(attr(res, "phylo_signal")$p_val, 0.05)
  expect_equal(attr(res, "phylo_signal")$K, shuffled$K)
  expect_identical(sum(res$is_hot_node, na.rm = TRUE), 0L)
})

test_that("for a presence trait, hot clades are tested on taxa with a use", {
  calc <- pkg_internal("calculate_branches_values")
  tree <- ape::read.tree(text = "((A,B),(C,D),(E,F));")
  df <- data.frame(
    taxon_name = LETTERS[1:6],
    value = c(1, 1, 0, 0, 0, 0),
    stringsAsFactors = FALSE
  )
  res <- calc(tree, df, "value", "score", method = "phylo")
  # Both taxa of (A, B) have a use, against 2 of 6 in the tree
  expect_equal(
    res$hot_node_pval[res$node == ape::getMRCA(tree, c("A", "B"))],
    1 / choose(6, 2)
  )
  expect_equal(
    res$hot_node_pval[res$node == ape::getMRCA(tree, c("C", "D"))],
    1
  )
})
