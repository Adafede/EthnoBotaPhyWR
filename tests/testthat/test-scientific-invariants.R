test_that("Blomberg's K satisfies star-tree identity, exact quartet values, and affine invariance", {
  k_fn <- pkg_internal("compute_blombergs_k")

  # Exact star-tree identity: C = lambda * I => K === 1 for any non-constant x
  tr_star <- ape::read.tree(text = "(A:2,B:2,C:2,D:2,E:2,F:2);")
  for (x in list(
    c(1, 2, 3, 4, 5, 6),
    c(-10, 0, 0, 3, 7, 100),
    c(1e-4, 2e-4, 5e-4, 1e-3, 1.1e-3, 9e-3)
  )) {
    res <- k_fn(tr_star, x, n_perm = 9L, seed = 1L)
    expect_equal(res$K, 1, tolerance = 1e-12)
  }

  # Exact closed-form symmetric quartet ((A:1,B:1):1,(C:1,D:1):1):
  # tr(C) = 8, 1' C^-1 1 = 4/3 => expected ratio = (8 - 3) / 3 = 5/3
  # clade-segregated (1,1,0,0): MSE_0 / MSE = 3 => K = 9/5 = 1.8
  # sister-antipodal (1,0,1,0): MSE_0 / MSE = 1 => K = 3/5 = 0.6
  tr_q <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
  k_clade <- k_fn(tr_q, c(1, 1, 0, 0), n_perm = 9L, seed = 1L)$K
  k_anti <- k_fn(tr_q, c(1, 0, 1, 0), n_perm = 9L, seed = 1L)$K
  expect_equal(k_clade, 9 / 5, tolerance = 1e-12)
  expect_equal(k_anti, 3 / 5, tolerance = 1e-12)

  # Affine invariance K(a * x + b) == K(x) for any a != 0, b in R
  for (params in list(c(3.5, 100), c(-7.2, 42.1), c(0.01, -50))) {
    a <- params[1L]
    b <- params[2L]
    expect_equal(
      k_fn(tr_q, a * c(1, 1, 0, 0) + b, n_perm = 9L, seed = 1L)$K,
      k_clade,
      tolerance = 1e-11
    )
    expect_equal(
      k_fn(tr_q, a * c(1, 0, 1, 0) + b, n_perm = 9L, seed = 1L)$K,
      k_anti,
      tolerance = 1e-11
    )
  }

  # Rate-signal parametric null preserves exact RNG sequence and seed restoration
  calc <- pkg_internal("calculate_branches_values")
  df_rate <- data.frame(
    taxon_name = c("A", "B", "C", "D"),
    species_count = c(10, 20, 15, 25),
    ethnobotanical_count = c(5, 8, 1, 2),
    stringsAsFactors = FALSE
  )
  set.seed(123L)
  seed_pre <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  r1 <- calc(tr_q, df_rate, "ethnobotanical_count", "score", method = "phylo")
  seed_post <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  r2 <- calc(tr_q, df_rate, "ethnobotanical_count", "score", method = "phylo")
  expect_identical(seed_pre, seed_post)
  expect_identical(attr(r1, "phylo_signal"), attr(r2, "phylo_signal"))
})

test_that("tree comparative outputs are invariant to tip relabeling, df row order, and edge row order", {
  calc <- pkg_internal("calculate_branches_values")
  set.seed(21L)
  tr_base <- ape::rcoal(12L)
  df_base <- data.frame(
    taxon_name = tr_base$tip.label,
    species_count = c(10, 20, 30, 5, 12, 8, 40, 15, 6, 9, 25, 14),
    ethnobotanical_count = c(4, 2, 9, 0, 1, 0, 10, 3, 0, 1, 5, 2),
    stringsAsFactors = FALSE
  )
  res_base <- calc(
    tr_base,
    df_base,
    "ethnobotanical_count",
    "score",
    method = "phylo"
  )

  # 1. df row permutation
  df_perm <- df_base[sample(nrow(df_base)), , drop = FALSE]
  res_df_perm <- calc(
    tr_base,
    df_perm,
    "ethnobotanical_count",
    "score",
    method = "phylo"
  )
  expect_equal(res_df_perm$count, res_base$count, tolerance = 1e-12)
  expect_equal(res_df_perm$phylo_asr, res_base$phylo_asr, tolerance = 1e-12)
  expect_equal(
    res_df_perm$hot_node_pval,
    res_base$hot_node_pval,
    tolerance = 1e-12
  )
  expect_equal(
    attr(res_df_perm, "phylo_signal")$K,
    attr(res_base, "phylo_signal")$K,
    tolerance = 1e-12
  )

  # 2. Tip relabeling
  tr_relab <- tr_base
  new_lbls <- paste0("Taxon_", seq_along(tr_base$tip.label))
  tr_relab$tip.label <- new_lbls
  df_relab <- df_base
  df_relab$taxon_name <- new_lbls
  res_relab <- calc(
    tr_relab,
    df_relab,
    "ethnobotanical_count",
    "score",
    method = "phylo"
  )
  expect_equal(res_relab$count, res_base$count, tolerance = 1e-12)
  expect_equal(res_relab$phylo_asr, res_base$phylo_asr, tolerance = 1e-12)
  expect_equal(
    res_relab$hot_node_pval,
    res_base$hot_node_pval,
    tolerance = 1e-12
  )
  expect_equal(
    attr(res_relab, "phylo_signal")$K,
    attr(res_base, "phylo_signal")$K,
    tolerance = 1e-12
  )

  # 3. tree$edge row-order permutation
  tr_edge_perm <- tr_base
  e_ord <- sample(nrow(tr_base$edge))
  tr_edge_perm$edge <- tr_base$edge[e_ord, , drop = FALSE]
  tr_edge_perm$edge.length <- tr_base$edge.length[e_ord]
  res_edge_perm <- calc(
    tr_edge_perm,
    df_base,
    "ethnobotanical_count",
    "score",
    method = "phylo"
  )
  expect_equal(res_edge_perm$count, res_base$count, tolerance = 1e-12)
  expect_equal(res_edge_perm$phylo_asr, res_base$phylo_asr, tolerance = 1e-12)
  expect_equal(
    res_edge_perm$hot_node_pval,
    res_base$hot_node_pval,
    tolerance = 1e-12
  )
  expect_equal(
    attr(res_edge_perm, "phylo_signal")$K,
    attr(res_base, "phylo_signal")$K,
    tolerance = 1e-12
  )
})

test_that("O(N) postorder DP and Euler-tour RMQ LCA match prop.part + getMRCA across tree shapes", {
  calc <- pkg_internal("calculate_branches_values")
  hot_fn <- pkg_internal("compute_hot_nodes")
  xfer_fn <- pkg_internal("transfer_clade_tests")
  drop_fam_fn <- pkg_internal("drop_tips_outside_family")
  collapse_fn <- pkg_internal("collapse_unstudied_clades")

  ref_transfer <- function(tree_df, tree, reference, tip_members = NULL) {
    members <- tip_members %||% as.list(tree$tip.label)
    parts <- unclass(ape::prop.part(tree))
    ref_node <- vapply(
      parts,
      function(idx) {
        ref_tips <- match(unlist(members[idx]), reference$tree$tip.label)
        ref_tips <- ref_tips[!is.na(ref_tips)]
        if (length(ref_tips) < 2L) {
          NA_integer_
        } else {
          as.integer(ape::getMRCA(reference$tree, ref_tips))
        }
      },
      integer(1L)
    )
    rows <- match(ape::Ntip(tree) + seq_along(ref_node), tree_df$node)
    ref_rows <- match(ref_node, reference$data$node)
    for (col in c(
      "clade_count",
      "clade_species",
      "hot_node_pval",
      "hot_node_qval"
    )) {
      tree_df[[col]][rows] <- reference$data[[col]][ref_rows]
    }
    tree_df
  }

  set.seed(99L)
  trees <- list(
    bifurcating = ape::rcoal(24L),
    polytomous = ape::read.tree(
      text = "((T1,T2,T3,T4),(T5,T6,(T7,T8,T9)),(T10,T11,T12),T13);"
    ),
    pectinate = ape::compute.brlen(ape::stree(40L, "left"), "Grafen"),
    na_tips = ape::rcoal(18L)
  )

  for (nm in names(trees)) {
    tr <- trees[[nm]]
    n_t <- ape::Ntip(tr)
    vals <- sample(0:8, n_t, replace = TRUE)
    sps <- vals + sample(0:20, n_t, replace = TRUE)
    if (nm == "na_tips") {
      vals[c(2L, 5L, 11L)] <- NA_real_
      sps[c(5L, 14L)] <- NA_real_
    }
    df <- data.frame(
      taxon_name = tr$tip.label,
      species_count = sps,
      ethnobotanical_count = vals,
      stringsAsFactors = FALSE
    )

    bv <- calc(
      tr,
      df,
      "ethnobotanical_count",
      "score",
      method = "phylo",
      compute_signal = FALSE
    )

    # Reference via ape::prop.part
    parts <- ape::prop.part(tr)
    tip_vals <- bv$count[seq_len(n_t)]
    tip_sps <- pmax(
      ifelse(is.finite(df$species_count), df$species_count, 0),
      ifelse(is.finite(tip_vals), tip_vals, 0)
    )
    valid_t <- is.finite(tip_vals) & tip_vals >= 0
    hot_ref <- hot_fn(parts, tip_vals, tip_sps, valid_t)
    int_rows <- seq.int(n_t + 1L, n_t + ape::Nnode(tr))
    expect_equal(bv$hot_node_pval[int_rows], hot_ref$pval, tolerance = 1e-12)
    expect_equal(bv$hot_node_qval[int_rows], hot_ref$qval, tolerance = 1e-12)

    ref_cnt <- vapply(
      parts,
      function(idx) {
        dv <- tip_vals[idx]
        if (any(is.finite(dv))) mean(dv[is.finite(dv)]) else NA_real_
      },
      numeric(1L)
    )
    expect_equal(bv$count[int_rows], ref_cnt, tolerance = 1e-12)

    # transfer_clade_tests equivalence on subset tree
    keep_idx <- sort(sample(n_t, max(4L, n_t %/% 2L)))
    sub_tr <- ape::keep.tip(tr, keep_idx)
    sub_bv <- calc(
      sub_tr,
      df,
      "ethnobotanical_count",
      "score",
      method = "phylo",
      compute_signal = FALSE
    )
    ref_obj <- list(tree = tr, data = bv)
    got_xfer <- xfer_fn(sub_bv, sub_tr, ref_obj)
    exp_xfer <- ref_transfer(sub_bv, sub_tr, ref_obj)
    for (col in c(
      "clade_count",
      "clade_species",
      "hot_node_pval",
      "hot_node_qval"
    )) {
      expect_equal(got_xfer[[col]], exp_xfer[[col]], tolerance = 1e-12)
    }
  }

  # Deep pectinate tree: transfer_clade_tests must not overflow R C-stack
  tr_deep <- ape::compute.brlen(ape::stree(512L, "left"), "Grafen")
  df_deep <- data.frame(
    taxon_name = tr_deep$tip.label,
    species_count = rep(5, 512L),
    ethnobotanical_count = rep(c(1, 0), 256L),
    stringsAsFactors = FALSE
  )
  bv_deep <- calc(
    tr_deep,
    df_deep,
    "ethnobotanical_count",
    "score",
    method = "phylo",
    compute_signal = FALSE
  )
  sub_deep <- ape::keep.tip(tr_deep, seq(1L, 512L, by = 4L))
  bv_sub_deep <- calc(
    sub_deep,
    df_deep,
    "ethnobotanical_count",
    "score",
    method = "phylo",
    compute_signal = FALSE
  )
  got_deep <- xfer_fn(
    bv_sub_deep,
    sub_deep,
    list(tree = tr_deep, data = bv_deep)
  )
  expect_true(all(is.finite(got_deep$clade_species[!got_deep$is_tip])))

  # drop_tips_outside_family short-circuit (!any(cut)) and cut propagation
  tr_in <- ape::read.tree(text = "((A_ott1,B_ott2)F_ott10,C_ott3)F_ott20;")
  expect_identical(
    drop_fam_fn(tr_in, c("1", "2", "3", "10", "20"))$tip.label,
    c("A_ott1", "B_ott2", "C_ott3")
  )
  tr_cut <- ape::read.tree(
    text = "(((A_ott1,B_ott2)In_ott10,C_ott3)Out_ott99,D_ott4)Top_ott98;"
  )
  expect_setequal(
    drop_fam_fn(tr_cut, c("1", "2", "3", "4", "10"))$tip.label,
    c("A_ott1", "B_ott2")
  )

  # collapse_unstudied_clades on >60-tip tree preserves active tips & total tip_weight
  tr_big <- ape::compute.brlen(ape::stree(64L, "balanced"), "Grafen")
  active_idx <- c(1L, 10L, 33L, 63L)
  df_big <- data.frame(
    taxon_name = tr_big$tip.label,
    species_count = seq_len(64L),
    ethnobotanical_count = ifelse(seq_len(64L) %in% active_idx, 1L, 0L),
    compounds_count = 0L,
    stringsAsFactors = FALSE
  )
  empty_cls <- data.frame(
    taxon_name = character(0),
    ids = character(0),
    values = numeric(0),
    stringsAsFactors = FALSE
  )
  col_res <- collapse_fn(tr_big, df_big, empty_cls)
  expect_equal(sum(col_res$df_counted$tip_weight), 64)
  expect_equal(sum(col_res$df_counted$species_count), sum(seq_len(64L)))
  expect_true(all(tr_big$tip.label[active_idx] %in% col_res$tree$tip.label))
  expect_lt(ape::Ntip(col_res$tree), 64L)

  # transfer_clade_tests with collapsed tip_members
  bv_big <- calc(
    tr_big,
    df_big,
    "ethnobotanical_count",
    "score",
    method = "phylo",
    compute_signal = FALSE
  )
  bv_col <- calc(
    col_res$tree,
    col_res$df_counted,
    "ethnobotanical_count",
    "score",
    method = "phylo",
    compute_signal = FALSE
  )
  got_col_x <- xfer_fn(
    bv_col,
    col_res$tree,
    list(tree = tr_big, data = bv_big),
    tip_members = col_res$tip_members
  )
  exp_col_x <- ref_transfer(
    bv_col,
    col_res$tree,
    list(tree = tr_big, data = bv_big),
    tip_members = col_res$tip_members
  )
  for (col in c(
    "clade_count",
    "clade_species",
    "hot_node_pval",
    "hot_node_qval"
  )) {
    expect_equal(got_col_x[[col]], exp_col_x[[col]], tolerance = 1e-12)
  }
})

test_that("internal domain validators enforce phylo, OTT ID, and count-table contracts", {
  v_phylo <- pkg_internal("validate_phylo_edge_matrix")
  v_ott <- pkg_internal("validate_ott_ids")
  v_cnt <- pkg_internal("validate_count_table_contract")

  tr <- ape::reorder.phylo(ape::read.tree(text = "(A,(B,C));"), "postorder")
  expect_true(v_phylo(tr, require_postorder = TRUE))
  tr_pre <- ape::reorder.phylo(ape::read.tree(text = "(A,(B,C));"), "cladewise")
  expect_true(v_phylo(tr_pre, require_postorder = FALSE))
  expect_error(v_phylo(tr_pre, require_postorder = TRUE), "postorder")

  tr1 <- ape::read.tree(text = "(A);")
  expect_true(v_phylo(tr1))
  expect_error(v_phylo(list()), "phylo")
  tr_bad <- tr
  tr_bad$edge <- tr$edge[, 1L, drop = FALSE]
  expect_error(v_phylo(tr_bad), "two-column")
  tr_loop <- tr
  tr_loop$edge[1L, 2L] <- tr_loop$edge[1L, 1L]
  expect_error(v_phylo(tr_loop), "self-loops")
  tr_oob <- tr
  tr_oob$edge[1L, 2L] <- 99L
  expect_error(v_phylo(tr_oob), "1:\\(Ntip")
  tr_frac <- tr
  tr_frac$edge[1L, 2L] <- 1.5
  expect_error(v_phylo(tr_frac), "integer")
  tr_inf <- tr
  tr_inf$edge[1L, 2L] <- Inf
  expect_error(v_phylo(tr_inf), "finite")

  expect_true(v_ott(c("10", "205", NA_character_)))
  expect_error(v_ott(c("10", NA_character_), allow_na = FALSE), "missing")
  expect_error(v_ott(c("10", "ott20")), "digit-only")
  expect_error(v_ott(c(10L, 20L)), "character")

  df_gen <- data.frame(
    species_count = c(10, 0, 5),
    ethnobotanical_count = c(3, 0, 5),
    compounds_count = c(2, 1, 0)
  )
  expect_true(v_cnt(df_gen, "genus"))
  df_gen_bad <- df_gen
  df_gen_bad$ethnobotanical_count[1L] <- 11
  expect_error(
    v_cnt(df_gen_bad, "genus"),
    "ethnobotanical_count <= species_count"
  )

  df_sp <- data.frame(
    species_count = c(1, 1, 1),
    ethnobotanical_count = c(0, 1, 0)
  )
  expect_true(v_cnt(df_sp, "species"))
  df_sp_bad1 <- df_sp
  df_sp_bad1$species_count[2L] <- 2
  expect_error(v_cnt(df_sp_bad1, "species"), "species_count == 1")
  df_sp_bad2 <- df_sp
  df_sp_bad2$ethnobotanical_count[2L] <- 2
  expect_error(v_cnt(df_sp_bad2, "species"), "in c\\(0, 1\\)")

  expect_error(v_cnt(list(), "genus"), "data.frame")
  expect_error(v_cnt(data.frame(species_count = 1), "genus"), "missing")
  expect_error(
    v_cnt(data.frame(species_count = "1", ethnobotanical_count = 0), "genus"),
    "numeric"
  )
  expect_error(
    v_cnt(data.frame(species_count = -1, ethnobotanical_count = 0), "genus"),
    "finite non-negative"
  )
})

test_that("edge cases cover 1-tip trees, zero-length branches, empty stats, and clade cut propagation", {
  # 1-tip, 0-edge phylo across validate_phylo_edge_matrix, build_lca_index, transfer_clade_tests
  tr1 <- structure(
    list(
      edge = matrix(integer(0L), nrow = 0L, ncol = 2L),
      tip.label = "A",
      Nnode = 0L
    ),
    class = "phylo"
  )
  expect_true(validate_phylo_edge_matrix(tr1))
  lca1 <- build_lca_index(tr1)
  expect_identical(
    lca1,
    list(
      tour = 1L,
      depth = 0L,
      first = 1L,
      st = matrix(1L, nrow = 1L, ncol = 1L)
    )
  )
  df1 <- data.frame(label = "A", isTip = TRUE, stringsAsFactors = FALSE)
  expect_identical(
    transfer_clade_tests(
      df1,
      tr1,
      reference = list(tree = tr1, data = df1)
    ),
    df1
  )

  # felsenstein_asr clamps zero-length terminal branches cleanly (d < 1e-8)
  tr_z <- ape::read.tree(text = "((A:0,B:1):1,C:1);")
  asr_z <- felsenstein_asr(
    tr_z,
    tip_x = c(10, 2, 0),
    tip_w = c(1e12, 1, 1)
  )
  expect_true(all(is.finite(asr_z)))
  expect_equal(asr_z[5L], 10, tolerance = 1e-3)

  # compute_hot_nodes returns empty vectors when n_int == 0L
  hn_empty <- compute_hot_nodes(
    tip_val_vec = 1,
    tip_sp_vec = 2,
    valid_tips = TRUE,
    clade_stats = list(n_desc = integer(0L))
  )
  expect_identical(hn_empty, list(pval = numeric(0L), qval = numeric(0L)))

  # map_compounds_to_genera returns genus chunk alone when subrank tables are NULL
  mc_out <- map_compounds_to_genera(
    df = data.frame(taxon = "Q1", compound = "C1", stringsAsFactors = FALSE),
    taxa_gen = data.frame(
      taxon = "Q1",
      taxon_name = "Orchis",
      stringsAsFactors = FALSE
    ),
    taxa_spe = NULL,
    taxa_var = NULL,
    taxa_subsp = NULL,
    taxa_form = NULL
  )
  expect_identical(mc_out$generic_epithet, "Orchis")

  # drop_tips_outside_family propagates cut flag top-down through internal subclade
  tr_cut <- ape::read.tree(
    text = "((fam1_ott10:1,fam2_ott11:1)fam_ott1:1,(out1_ott12:1,out2_ott13:1):1)root_ott99:1;"
  )
  pruned <- drop_tips_outside_family(
    tr_cut,
    family_ott_ids = c("1", "10", "11", "12", "13")
  )
  expect_setequal(pruned$tip.label, c("fam1_ott10", "fam2_ott11"))
})
