test_that("prepare_hierarchy conserves mass across all 3 levels and maps Other", {
  prep_h <- pkg_internal("prepare_hierarchy")

  df <- data.frame(
    organism = c("SpA", "SpA", "SpA", "SpB", "SpB", "SpC"),
    species = c("SpA", "SpA", "SpA", "SpB", "SpB", "SpC"),
    sample = c("SpA", "SpA", "SpA", "SpB", "SpB", "SpC"),
    best_candidate_1 = c(
      "Terpenoids",
      "Terpenoids",
      "Terpenoids",
      NA_character_,
      "notAnnotated",
      "Alkaloids"
    ),
    best_candidate_2 = c(
      "Monoterpenoids",
      "Sesquiterpenoids",
      NA_character_,
      NA_character_,
      "notClassified",
      "Indole alkaloids"
    ),
    best_candidate_3 = c(
      "Iridoids",
      "Eudesmane sesquiterpenoids",
      NA_character_,
      NA_character_,
      NA_character_,
      "Simple indole"
    ),
    weight = c(1, 2, 1, 1, 1, 3),
    stringsAsFactors = FALSE
  )

  res <- prep_h(df)
  total_weight <- sum(df$weight)

  lvl1 <- res[res$parents == "", ]
  lvl2 <- res[res$parents %in% lvl1$ids, ]
  lvl3 <- res[res$parents %in% lvl2$ids, ]

  expect_equal(sum(lvl1$values), total_weight)
  expect_equal(sum(lvl2$values), total_weight)
  expect_equal(sum(lvl3$values), total_weight)

  expect_true("Other" %in% lvl1$ids)
  expect_equal(sum(lvl1$values[lvl1$ids == "Other"]), 2)
  expect_true("Iridoids" %in% lvl3$labels)
  expect_true("Other Other Other" %in% lvl3$labels)

  # cl == sc_label falls back to "<sc_label> Other"
  df_same_cl <- data.frame(
    sample = "SpD",
    species = "SpD",
    best_candidate_1 = "Terpenoids",
    best_candidate_2 = "Monoterpenoids",
    best_candidate_3 = "Monoterpenoids",
    stringsAsFactors = FALSE
  )
  h_same <- prep_h(df_same_cl)
  expect_true("Monoterpenoids Other" %in% h_same$labels)
  expect_false("Monoterpenoids-Monoterpenoids" %in% h_same$ids)
})

test_that("prepare_hierarchy folds superclasses beyond top 4 per pathway and handles empty df", {
  prep_h <- pkg_internal("prepare_hierarchy")

  empty_df <- data.frame(
    organism = character(0),
    species = character(0),
    sample = character(0),
    best_candidate_1 = character(0),
    best_candidate_2 = character(0),
    best_candidate_3 = character(0),
    stringsAsFactors = FALSE
  )
  empty_res <- prep_h(empty_df)
  expect_equal(nrow(empty_res), 0L)
  expect_true(all(
    c("parents", "ids", "labels", "values") %in% names(empty_res)
  ))

  df6 <- data.frame(
    organism = rep("SpA", 6),
    species = rep("SpA", 6),
    sample = rep("SpA", 6),
    best_candidate_1 = rep("Terpenoids", 6),
    best_candidate_2 = paste0("Super", seq_len(6)),
    best_candidate_3 = paste0("Cls", seq_len(6)),
    weight = c(10, 9, 8, 7, 2, 1),
    stringsAsFactors = FALSE
  )
  res6 <- prep_h(df6)
  lvl2 <- res6[res6$parents == "Terpenoids", ]
  expect_true("Terpenoids Other" %in% lvl2$labels)
  expect_equal(lvl2$values[lvl2$labels == "Terpenoids Other"], 3)
})

test_that("prepare_plot assigns valid hex colors and expected ordering", {
  prep_h <- pkg_internal("prepare_hierarchy")
  prep_p <- pkg_internal("prepare_plot")

  df <- data.frame(
    organism = c("SpA", "SpA", "SpB", "SpC"),
    species = c("SpA", "SpA", "SpB", "SpC"),
    sample = c("SpA", "SpA", "SpB", "SpC"),
    best_candidate_1 = c("Terpenoids", "Alkaloids", "Terpenoids", "Other"),
    best_candidate_2 = c("Monoterpenoids", "Indoles", "Diterpenoids", NA),
    best_candidate_3 = c("Iridoids", "Simple", "Abietanes", NA),
    stringsAsFactors = FALSE
  )

  plotted <- prep_h(df) |>
    prep_p()

  expect_true(all(
    c("species", "ids", "labels", "parents", "values", "color") %in%
      names(plotted)
  ))
  expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", as.character(plotted$color))))
  expect_equal(
    as.integer(tail(plotted$group[plotted$parents == "Other"], 1)),
    666L
  )
})

test_that("prepare_hierarchy and prepare_plot handle column fallbacks, empty rows, single group, and NA values", {
  prep_h <- pkg_internal("prepare_hierarchy")
  prep_p <- pkg_internal("prepare_plot")

  # Fallback to organism (no sample) and no species column
  df_org <- data.frame(
    organism = c("SpA", "SpA"),
    best_candidate_1 = c("Terpenoids", "Terpenoids"),
    best_candidate_2 = c("Monoterpenoids", "Monoterpenoids"),
    best_candidate_3 = c("Iridoids", "Iridoids"),
    stringsAsFactors = FALSE
  )
  h_org <- prep_h(df_org)
  expect_true(all(h_org$sample == "SpA"))
  expect_true(all(h_org$species == "SpA"))

  # Fallback to species when neither sample nor organism is present
  df_sp <- data.frame(
    species = c("SpB"),
    best_candidate_1 = c("Alkaloids"),
    best_candidate_2 = c("Indoles"),
    best_candidate_3 = c("Simple"),
    stringsAsFactors = FALSE
  )
  h_sp <- prep_h(df_sp)
  expect_true(all(h_sp$sample == "SpB"))
  expect_true(all(h_sp$species == "SpB"))

  # Empty / all-NA sample-species returns 0-row tidytable with expected columns
  df_empty <- data.frame(
    sample = NA_character_,
    species = NA_character_,
    best_candidate_1 = "Terpenoids",
    best_candidate_2 = "Monoterpenoids",
    best_candidate_3 = "Iridoids",
    stringsAsFactors = FALSE
  )
  h_empty <- prep_h(df_empty)
  expect_identical(nrow(h_empty), 0L)
  expect_identical(
    names(h_empty),
    c("parents", "ids", "labels", "sample", "species", "values")
  )

  # Single group (nlevels <= 1) and NA values in prepare_plot
  p_single <- prep_p(h_org)
  expect_identical(nlevels(p_single$parents), 0L)
  expect_identical(nlevels(p_single$ids), 1L)
  expect_identical(nlevels(p_single$sample), 1L)

  h_na <- rbind(
    h_org,
    prep_h(data.frame(
      sample = "SpC",
      species = "SpC",
      weight = 1,
      best_candidate_1 = "Alkaloids",
      best_candidate_2 = "Indoles",
      best_candidate_3 = "Simple",
      stringsAsFactors = FALSE
    ))
  )
  h_na$values[h_na$sample == "SpA"] <- NA_real_
  p_na <- prep_p(h_na)
  expect_true(all(c("SpA", "SpC") %in% as.character(p_na$sample)))
})

test_that("prepare_hierarchy enforces sample/organism/species precedence, strict_min weight, mixed-case bad tokens, and >4 superclass rollup", {
  prep_h <- pkg_internal("prepare_hierarchy")

  # sample takes precedence over organism, species stays distinct from sample,
  # weight = 0 defaults to 1 (strict_min = TRUE), mixed-case NotAnnotated -> Other
  df_prec <- data.frame(
    sample = c("Samp1", "Samp2"),
    organism = c("Org1", "Org2"),
    species = c("Spec1", "Spec2"),
    weight = c(0, 2),
    best_candidate_1 = c("NotAnnotated", "Terpenoids"),
    best_candidate_2 = c("notClassified", "Monoterpenoids"),
    best_candidate_3 = c("Other", "Iridoids"),
    stringsAsFactors = FALSE
  )
  h_prec <- prep_h(df_prec)
  expect_true(all(h_prec$sample %in% c("Samp1", "Samp2")))
  expect_false(any(h_prec$sample %in% c("Org1", "Org2")))
  expect_true(all(h_prec$species %in% c("Spec1", "Spec2")))
  expect_identical(h_prec$values[h_prec$sample == "Samp1"][1L], 1)
  expect_true("Other" %in% h_prec$ids[h_prec$sample == "Samp1"])

  # Explicit "Other" pathway with non-NA superclass alongside >12 pathways and >4 superclasses
  pws <- c(paste0("Pw", seq_len(13L)), "Other")
  df_roll <- data.frame(
    sample = rep("SpX", 19L),
    species = rep("SpX", 19L),
    weight = c(rep(10, 12L), 1, 5, rep(1, 5L)),
    best_candidate_1 = c(pws, rep("Pw1", 5L)),
    best_candidate_2 = c(
      paste0("Sc", seq_len(13L)),
      "ExplicitOtherSc",
      paste0("Pw1Sc", seq_len(5L))
    ),
    best_candidate_3 = paste0("Cl", seq_len(19L)),
    stringsAsFactors = FALSE
  )
  h_roll <- prep_h(df_roll)
  expect_true("Other-Other Pw13" %in% h_roll$ids)
  expect_true("Other-ExplicitOtherSc" %in% h_roll$ids)
  expect_true("Pw1-Pw1 Other" %in% h_roll$ids)
})

test_that("prepare_hierarchy avoids outer pw recycling with NA rows and >=16 pathways", {
  prep_h <- pkg_internal("prepare_hierarchy")
  prep_p <- pkg_internal("prepare_plot")

  n_pw <- 16L
  n_sc <- 6L
  grid <- expand.grid(sc_i = seq_len(n_sc), pw_i = seq_len(n_pw))
  valid_df <- data.frame(
    sample = rep("SpX", nrow(grid)),
    species = rep("SpX", nrow(grid)),
    best_candidate_1 = sprintf("Pw%02d", grid$pw_i),
    best_candidate_2 = sprintf("Pw%02dSc%02d", grid$pw_i, grid$sc_i),
    best_candidate_3 = sprintf("Cl%02d_%02d", grid$pw_i, grid$sc_i),
    weight = (n_pw + 1L - grid$pw_i) * 10 + (n_sc + 1L - grid$sc_i),
    stringsAsFactors = FALSE
  )
  na_rows <- data.frame(
    sample = c(NA_character_, "SpY", NA_character_),
    species = c("SpY", NA_character_, NA_character_),
    best_candidate_1 = c("Pw99", "Pw98", "Pw97"),
    best_candidate_2 = c("Sc99", "Sc98", "Sc97"),
    best_candidate_3 = c("Cl99", "Cl98", "Cl97"),
    weight = c(5, 5, 5),
    stringsAsFactors = FALSE
  )
  df_all <- rbind(na_rows, valid_df)
  h <- expect_no_warning(prep_h(df_all))

  total_w <- sum(valid_df$weight)
  lvl1 <- h[h$parents == "", ]
  lvl2 <- h[h$parents %in% lvl1$ids, ]
  lvl3 <- h[h$parents %in% lvl2$ids, ]
  expect_equal(sum(lvl1$values), total_w)
  expect_equal(sum(lvl2$values), total_w)
  expect_equal(sum(lvl3$values), total_w)

  other_lvl2 <- lvl2[lvl2$parents == "Other", ]
  expect_true("Other Other" %in% other_lvl2$labels)
  expect_false(any(grepl("^Pw[0-9]+ Other$", other_lvl2$labels)))
  expect_lte(nrow(other_lvl2), 5L)

  plotted <- prep_p(h)
  grey_hex <- pkg_internal("microshades_grey")[[1L]]
  other_plotted <- plotted[plotted$parents == "Other", ]
  expect_lte(nrow(other_plotted), length(grey_hex))
  expect_true(all(as.character(other_plotted$color) %in% grey_hex))
})

test_that("prepare_plot keeps hyphenated pathways, uses exact Other matching, deterministic ties, and tot>0 guard", {
  prep_h <- pkg_internal("prepare_hierarchy")
  prep_p <- pkg_internal("prepare_plot")

  df_hyph <- data.frame(
    organism = c("SpA", "SpB", "SpC"),
    species = c("SpA", "SpB", "SpC"),
    sample = c("SpA", "SpB", "SpC"),
    best_candidate_1 = c("Non-ribosomal peptides", "Other-like", "Other"),
    best_candidate_2 = c("Cyclic peptides", "RareSub", NA_character_),
    best_candidate_3 = c("PeptideA", "SubA", NA_character_),
    weight = c(2, 2, 1),
    stringsAsFactors = FALSE
  )
  h_hyph <- prep_h(df_hyph)
  p_hyph <- prep_p(h_hyph)
  expect_true("Non-ribosomal peptides" %in% as.character(p_hyph$parents))
  expect_false(any(grepl("^Cyclic peptides-", as.character(p_hyph$parents))))
  # Exact parents == "Other" only: "Other-like" must NOT receive grey palette
  grey_hex <- pkg_internal("microshades_grey")[[1L]]
  expect_false(
    as.character(p_hyph$color[p_hyph$parents == "Other-like"])[1L] %in% grey_hex
  )
  expect_true(
    as.character(p_hyph$color[p_hyph$parents == "Other"])[1L] %in% grey_hex
  )
  # Deterministic tie-breaking independent of input row order
  p_hyph_rev <- prep_p(h_hyph[rev(seq_len(nrow(h_hyph))), ])
  expect_identical(
    as.character(p_hyph$parents),
    as.character(p_hyph_rev$parents)
  )
  expect_identical(as.character(p_hyph$ids), as.character(p_hyph_rev$ids))

  # Fallback when no level-1 rows are supplied + tot == 0 guard
  lvl2_only <- data.frame(
    parents = c("Terpenoids", "Alkaloids"),
    ids = c("Terpenoids-Mono", "Alkaloids-Indoles"),
    labels = c("Mono", "Indoles"),
    sample = c("SpZ", "SpZ"),
    species = c("SpZ", "SpZ"),
    values = c(0, 0),
    stringsAsFactors = FALSE
  )
  p_zero <- prep_p(lvl2_only)
  expect_identical(p_zero$relative, c(0, 0))
  expect_false(any(is.nan(p_zero$relative)))

  # 10+ pathways must format idz with zero-padding so group 10 sorts after group 2
  pws <- paste0("Pw", sprintf("%02d", 1:11))
  df_11 <- data.frame(
    organism = rep("SpA", 11L),
    species = rep("SpA", 11L),
    sample = rep("SpA", 11L),
    best_candidate_1 = pws,
    best_candidate_2 = paste0("Sc", sprintf("%02d", 1:11)),
    best_candidate_3 = paste0("Cl", sprintf("%02d", 1:11)),
    weight = 11:1,
    stringsAsFactors = FALSE
  )
  p_11 <- prep_p(prep_h(df_11))
  expect_true("0010 0001" %in% p_11$idz)
  expect_lt(
    match("0002 0001", p_11$idz),
    match("0010 0001", p_11$idz)
  )
  expect_lt(
    which(levels(p_11$ids) == "Pw02-Sc02"),
    which(levels(p_11$ids) == "Pw10-Sc10")
  )
})
