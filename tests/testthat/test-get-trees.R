test_that("get_trees_cache_key normalizes integer/character OTT IDs and ignores row order", {
  key_fn <- pkg_internal("get_trees_cache_key")

  df1 <- data.frame(
    taxon_name = c("GenusB", "GenusA"),
    taxon_id_ott = c("200", "100"),
    compounds_count = c(2L, 5L),
    ethnobotanical_count = c(1L, 0L),
    exemplar_ott_id = c("201", "101"),
    stringsAsFactors = FALSE
  )
  df2 <- df1[2:1, , drop = FALSE]
  df2$taxon_id_ott <- c(100L, 200L)
  df2$exemplar_ott_id <- c(101L, 201L)

  k1 <- key_fn(c("200", "100"), df1, "Orchidaceae")
  k2 <- key_fn(c(100L, 200L), df2, "Orchidaceae")
  k3 <- key_fn(c(100L, 200L), df2, "Fabaceae")

  expect_identical(k1, k2)
  expect_false(identical(k1, k3))
  expect_false(identical(k1, key_fn(c("200", "100"), df1, "Orchidaceae", "5")))

  # Changing any keyed column or ott_ids must alter key; NAs & optional cols handled cleanly
  df_cpd <- df1
  df_cpd$compounds_count[1L] <- 99L
  expect_false(identical(k1, key_fn(c("200", "100"), df_cpd, "Orchidaceae")))

  df_eth <- df1
  df_eth$ethnobotanical_count[1L] <- 99L
  expect_false(identical(k1, key_fn(c("200", "100"), df_eth, "Orchidaceae")))

  df_ex <- df1
  df_ex$exemplar_ott_id[1L] <- "999"
  expect_false(identical(k1, key_fn(c("200", "100"), df_ex, "Orchidaceae")))

  df_nm <- df1
  df_nm$taxon_name[1L] <- "GenusZ"
  expect_false(identical(k1, key_fn(c("200", "100"), df_nm, "Orchidaceae")))

  expect_identical(
    k1,
    key_fn(c("200", NA_character_, "100"), df1, "Orchidaceae")
  )
  df_with_na <- rbind(
    df1,
    data.frame(
      taxon_name = "MissingOtt",
      taxon_id_ott = NA_character_,
      compounds_count = 1L,
      ethnobotanical_count = 1L,
      exemplar_ott_id = NA_character_,
      stringsAsFactors = FALSE
    )
  )
  expect_identical(k1, key_fn(c("200", "100"), df_with_na, "Orchidaceae"))

  df_min_cols <- df1[,
    c("taxon_id_ott", "compounds_count", "ethnobotanical_count"),
    drop = FALSE
  ]
  k_min <- key_fn(c("200", "100"), df_min_cols, "Orchidaceae")
  expect_false(identical(k1, k_min))
  expect_type(
    key_fn(character(0), df_min_cols[0, , drop = FALSE], "Orchidaceae"),
    "character"
  )

  # Different ott_ids with identical df_counted must alter key
  expect_false(identical(
    key_fn(c("100", "200"), df1, "Orchidaceae"),
    key_fn(c("100", "300"), df1, "Orchidaceae")
  ))
  # Leading-zero/prefixed OTT IDs and factor taxon_name normalize to same key
  df_norm <- df1
  df_norm$taxon_name <- factor(df_norm$taxon_name)
  df_norm$taxon_id_ott <- c("0200", " 100 ")
  expect_identical(k1, key_fn(c("200", "100"), df_norm, "Orchidaceae"))
  # Tie-break ordering on taxon_name when taxon_id_ott duplicates
  df_tie1 <- data.frame(
    taxon_name = c("Zeta", "Alpha"),
    taxon_id_ott = c("100", "100"),
    compounds_count = c(1L, 2L),
    ethnobotanical_count = c(0L, 1L),
    stringsAsFactors = FALSE
  )
  df_tie2 <- df_tie1[2:1, , drop = FALSE]
  expect_identical(
    key_fn("100", df_tie1, "Fam"),
    key_fn("100", df_tie2, "Fam")
  )
  # exemplar_ott_id missing column vs all-NA column must differ
  df_na_ex <- df1
  df_na_ex$exemplar_ott_id <- NA_character_
  df_no_ex <- df1[, setdiff(names(df1), "exemplar_ott_id"), drop = FALSE]
  expect_false(identical(
    key_fn(c("100", "200"), df_na_ex, "Orchidaceae"),
    key_fn(c("100", "200"), df_no_ex, "Orchidaceae")
  ))
  expect_type(
    key_fn(
      "100",
      data.frame(taxon_id_ott = "100", stringsAsFactors = FALSE),
      "Fam"
    ),
    "character"
  )
})

test_that("get_trees_cached uses cache hit and writes missing cache offline", {
  cached_fn <- pkg_internal("get_trees_cached")

  cache_dir <- tempfile("tree_cache_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)

  df <- data.frame(
    taxon_name = c("GenusA", "GenusB"),
    taxon_id_ott = c("10", "20"),
    compounds_count = c(3L, 0L),
    ethnobotanical_count = c(0L, 2L),
    stringsAsFactors = FALSE
  )

  fake_res <- list(
    taxa_not_in_tree = df[0, , drop = FALSE],
    tree_taxa_full = ape::read.tree(text = "(GenusA:1,GenusB:1);"),
    tree_taxa_phyto = ape::read.tree(text = "(GenusA:1,GenusB:1);")
  )

  state <- new.env(parent = emptyenv())
  state$call_count <- 0L
  testthat::local_mocked_bindings(
    get_trees = function(ott_ids, df_counted, taxon_name, ...) {
      state$call_count <- state$call_count + 1L
      fake_res
    },
    .package = "EthnoBotaPhyWR"
  )

  res1 <- cached_fn(c(10L, 20L), df, "TestFamily", cache_dir)
  expect_identical(state$call_count, 1L)
  expect_length(list.files(cache_dir, pattern = "\\.rda$"), 1L)

  res2 <- cached_fn(c(10L, 20L), df, "TestFamily", cache_dir)
  expect_identical(state$call_count, 1L)
  expect_identical(res2$tree_taxa_full$tip.label, res1$tree_taxa_full$tip.label)
})

test_that("taxa not in a cached tree carry the counts of the current run", {
  cached_fn <- pkg_internal("get_trees_cached")
  cache_dir <- tempfile("tree_cache_")
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  testthat::local_mocked_bindings(
    query_otl_induced = function(ids_int) {
      list(
        tree = ape::read.tree(text = "(GenusA_ott10,GenusB_ott20);"),
        broken = character(),
        error = NULL
      )
    },
    .package = "EthnoBotaPhyWR"
  )
  df <- data.frame(
    taxon_name = c("GenusA", "GenusB", "GenusC"),
    taxon_id_ott = c("10", "20", "30"),
    compounds_count = c(3L, 0L, 0L),
    species_count = c(5L, 6L, 7L),
    ethnobotanical_count = c(0L, 2L, 1L),
    stringsAsFactors = FALSE
  )
  first <- cached_fn(df$taxon_id_ott, df, "TestFamily", cache_dir)
  expect_identical(first$taxa_not_in_tree$species_count, 7L)

  df$species_count <- c(5L, 6L, 9L)
  second <- cached_fn(df$taxon_id_ott, df, "TestFamily", cache_dir)
  expect_length(list.files(cache_dir), 1L)
  expect_identical(second$taxa_not_in_tree, df[3L, ])
})

test_that("get_trees validates inputs and maps mocked OTL subtrees with exemplar swaps", {
  get_tr <- pkg_internal("get_trees")

  df <- data.frame(
    taxon_name = c("GenusA", "GenusB", "GenusC"),
    taxon_id_ott = c("101", "102", "103"),
    exemplar_ott_id = c("201", "202", "203"),
    compounds_count = c(4L, 1L, 0L),
    ethnobotanical_count = c(1L, 0L, 0L),
    species_count = c(10L, 5L, 2L),
    stringsAsFactors = FALSE
  )

  expect_error(get_tr("101", list(), "Fam"), "data.frame")
  expect_error(get_tr("101", df[, 1:2, drop = FALSE], "Fam"), "must contain")

  state <- new.env(parent = emptyenv())
  state$call_idx <- 0L
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      state$call_idx <- state$call_idx + 1L
      if (state$call_idx == 1L) {
        # First pass marks ott101 as broken and returns ott103
        payload <- list(
          newick = "(GenusA_ott201:1,GenusC_ott103:1);",
          broken = list(ott101 = "broken_monophyly")
        )
      } else {
        payload <- list(
          newick = "(GenusA_ott201:1,GenusC_ott103:1);"
        )
      }
      list(
        status_code = 200L,
        content = charToRaw(jsonlite::toJSON(payload, auto_unbox = TRUE))
      )
    },
    .package = "curl"
  )

  res <- get_tr(c("101", "102", "103"), df, "Fam")
  expect_s3_class(res$tree_taxa_full, "phylo")
  expect_true("GenusA" %in% res$tree_taxa_full$tip.label)
  # GenusB had phyto signal (compounds_count == 1) and was missing from Newick
  expect_identical(res$taxa_not_in_tree$taxon_name, "GenusB")
  expect_identical(res$taxa_not_in_tree$ethnobotanical_count, 0L)
})

test_that("get_trees_cached does not persist star-tree fallbacks", {
  cached_fn <- pkg_internal("get_trees_cached")
  get_tr <- pkg_internal("get_trees")
  cache_dir <- tempfile("tree_cache_")
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)

  df <- data.frame(
    taxon_name = c("GenusA", "GenusB", "GenusC"),
    taxon_id_ott = c("10", "20", "30"),
    compounds_count = c(3L, 1L, 0L),
    ethnobotanical_count = c(0L, 2L, 1L),
    stringsAsFactors = FALSE
  )
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) stop("network down"),
    .package = "curl"
  )
  testthat::local_mocked_bindings(
    tol_induced_subtree = function(...) stop("network down"),
    .package = "rotl"
  )

  res <- NULL
  warns_tr <- testthat::capture_warnings({
    res <- get_tr(c(10L, 20L, 30L), df, "Fam")
  })
  expect_length(warns_tr, 2L)
  expect_true(all(grepl("Fam.*network down", warns_tr)))
  expect_true(isTRUE(attr(res, "otl_failed")))
  expect_identical(ape::Nnode(res$tree_taxa_full), 1L)

  warns_cache <- testthat::capture_warnings(
    cached_fn(c(10L, 20L, 30L), df, "Fam", cache_dir)
  )
  expect_length(warns_cache, 2L)
  expect_true(all(grepl("Fam.*network down", warns_cache)))
  expect_length(list.files(cache_dir, pattern = "\\.rda$"), 0L)
})

test_that("get_trees emits structured warning on malformed OTL JSON and handles all-NA OTT IDs", {
  get_tr <- pkg_internal("get_trees")

  df <- data.frame(
    taxon_name = c("GenusA", "GenusB"),
    taxon_id_ott = c("10", "20"),
    compounds_count = c(2L, 0L),
    ethnobotanical_count = c(0L, 1L),
    stringsAsFactors = FALSE
  )

  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      list(status_code = 502L, content = charToRaw("<html>502</html>"))
    },
    .package = "curl"
  )
  testthat::local_mocked_bindings(
    tol_induced_subtree = function(...) stop("rotl offline"),
    .package = "rotl"
  )

  res_fail <- NULL
  warns <- testthat::capture_warnings({
    res_fail <- get_tr(c("10", "20"), df, "Testaceae")
  })
  expect_length(warns, 2L)
  expect_true(all(grepl("Testaceae.*invalid JSON", warns)))
  expect_true(isTRUE(attr(res_fail, "otl_failed")))
  expect_s3_class(res_fail$tree_taxa_full, "phylo")

  res_na <- expect_no_warning(
    get_tr(c(NA_character_, NA_character_), df, "Testaceae")
  )
  expect_s3_class(res_na$tree_taxa_full, "phylo")
  expect_s3_class(res_na$tree_taxa_phyto, "phylo")
  expect_identical(nrow(res_na$taxa_not_in_tree), 2L)
})

test_that("fetch_otl_induced_subtree prunes unknown OTT IDs and query_otl_induced uses rotl fallback", {
  fetch_fn <- pkg_internal("fetch_otl_induced_subtree")
  q_otl <- pkg_internal("query_otl_induced")
  ph_fn <- pkg_internal("build_placeholder_tree")
  get_tr <- pkg_internal("get_trees")

  # Input guards in get_trees
  df_min <- data.frame(
    taxon_name = c("GenA", "GenB"),
    taxon_id_ott = c("10", "20"),
    compounds_count = c(1L, 0L),
    ethnobotanical_count = c(0L, 1L),
    stringsAsFactors = FALSE
  )
  expect_error(get_tr(list(1), df_min, "Fam"), "ott_ids")
  expect_error(get_tr(c(10, 20), df_min, ""), "taxon_name")

  # 1-tip placeholder tree preserves spaces and parentheses in tip_labels
  ph1 <- ph_fn("10", df_min)
  expect_identical(ape::Ntip(ph1), 1L)
  expect_identical(ph1$tip.label, "GenA")
  expect_identical(ph1$tip_id_ott, "10")

  df_sp_lbl <- data.frame(
    taxon_name = c("Dendrobium nobile", "Genus (subg) sp"),
    taxon_id_ott = c("10", "20"),
    stringsAsFactors = FALSE
  )
  expect_identical(ph_fn("10", df_sp_lbl)$tip.label, "Dendrobium nobile")
  expect_identical(ph_fn("20", df_sp_lbl)$tip.label, "Genus (subg) sp")

  # <2 valid IDs guard in query_otl_induced
  res_short <- q_otl(c(10L))
  expect_null(res_short$tree)
  expect_true(grepl("fewer than 2", res_short$error))

  # HTTP 400 with unknown IDs leaving >=2 valid IDs retries and succeeds
  state <- new.env(parent = emptyenv())
  state$calls <- 0L
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      state$calls <- state$calls + 1L
      if (state$calls == 1L) {
        payload <- list(unknown = list(ott999 = "not_found"))
        return(list(
          status_code = 400L,
          content = charToRaw(jsonlite::toJSON(payload, auto_unbox = TRUE))
        ))
      }
      payload <- list(newick = "(GenA_ott10:1,GenB_ott20:1);")
      list(
        status_code = 200L,
        content = charToRaw(jsonlite::toJSON(payload, auto_unbox = TRUE))
      )
    },
    .package = "curl"
  )
  res_pruned <- q_otl(c(10L, 20L, 999L))
  expect_identical(state$calls, 2L)
  expect_s3_class(res_pruned$tree, "phylo")
  expect_null(res_pruned$error)

  # HTTP 400 leaving <2 valid IDs stops without second request
  state$calls2 <- 0L
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      state$calls2 <- state$calls2 + 1L
      payload <- list(
        unknown = list(ott999 = "not_found", ott888 = "not_found")
      )
      list(
        status_code = 400L,
        content = charToRaw(jsonlite::toJSON(payload, auto_unbox = TRUE))
      )
    },
    .package = "curl"
  )
  res_too_few <- q_otl(c(10L, 888L, 999L))
  expect_identical(state$calls2, 1L)
  expect_null(res_too_few$tree)
  expect_true(grepl("after pruning unknown", res_too_few$error))

  # HTTP 500 JSON without newick
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      list(status_code = 500L, content = charToRaw('{"error":"down"}'))
    },
    .package = "curl"
  )
  res_no_nwk <- q_otl(c(10L, 20L))
  expect_null(res_no_nwk$tree)
  expect_true(grepl("without a Newick tree", res_no_nwk$error))

  # Non-list JSON payload error in fetch_otl_induced_subtree
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      list(status_code = 200L, content = charToRaw('"just a string"'))
    },
    .package = "curl"
  )
  expect_error(fetch_fn(c(10L, 20L)), "invalid JSON payload")

  # rotl::tol_induced_subtree fallback success when OTL v3 errors
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) stop("otl v3 down"),
    .package = "curl"
  )
  testthat::local_mocked_bindings(
    tol_induced_subtree = function(...) {
      ape::read.tree(text = "(GenA_ott10:1,GenB_ott20:1);")
    },
    .package = "rotl"
  )
  res_rotl <- q_otl(c(10L, 20L))
  expect_s3_class(res_rotl$tree, "phylo")
  expect_null(res_rotl$error)

  # Unresolved tip labels without _ott suffix match cleaned taxon_name or keep label
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      payload <- list(newick = "(GenA:1,Mystery_sp:1);")
      list(
        status_code = 200L,
        content = charToRaw(jsonlite::toJSON(payload, auto_unbox = TRUE))
      )
    },
    .package = "curl"
  )
  res_unres <- get_tr(c("10", "20"), df_min, "Fam")
  expect_true(all(
    c("GenA", "Mystery sp") %in% res_unres$tree_taxa_full$tip.label
  ))
})

test_that("get_trees_cached rejects a cache file without its tree object", {
  cached_fn <- pkg_internal("get_trees_cached")
  key_fn <- pkg_internal("get_trees_cache_key")

  cache_dir <- tempfile("tree_cache_corrupt_")
  dir.create(cache_dir, recursive = TRUE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)

  df <- data.frame(
    taxon_name = c("GenusA", "GenusB"),
    taxon_id_ott = c("10", "20"),
    compounds_count = c(1L, 0L),
    ethnobotanical_count = c(0L, 1L),
    stringsAsFactors = FALSE
  )
  cache_hash <- unname(tools::md5sum(
    bytes = charToRaw(key_fn(c("10", "20"), df, "Fam"))
  ))
  bogus <- 123L
  save(bogus, file = file.path(cache_dir, paste0("trees_", cache_hash, ".rda")))
  expect_error(cached_fn(c("10", "20"), df, "Fam", cache_dir), "not found")
})

test_that("query_otl_induced and resolve_otl_subtree cover invalid Newick, non-phylo rotl, empty subsets, and failed swap", {
  q_otl <- pkg_internal("query_otl_induced")
  res_sub <- pkg_internal("resolve_otl_subtree")
  lookup_fn <- pkg_internal("build_taxon_lookup")

  # Unparseable Newick from OTL v3 API
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      list(
        status_code = 200L,
        content = charToRaw('{"newick":"bad_newick"}')
      )
    },
    .package = "curl"
  )
  expect_warning(
    res_bad_nwk <- q_otl(c(10L, 20L)),
    "no semicolon"
  )
  expect_null(res_bad_nwk$tree)
  expect_true(grepl("unparseable Newick", res_bad_nwk$error))

  # rotl::tol_induced_subtree returns non-phylo without throwing
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) stop("v3 down"),
    .package = "curl"
  )
  testthat::local_mocked_bindings(
    tol_induced_subtree = function(...) list(not = "phylo"),
    .package = "rotl"
  )
  res_non_phylo <- q_otl(c(10L, 20L))
  expect_null(res_non_phylo$tree)
  expect_true(grepl("did not return a phylo object", res_non_phylo$error))

  df_cnt <- data.frame(
    taxon_name = c("GenA", "GenB", "GenC"),
    taxon_id_ott = c("101", "102", "103"),
    exemplar_ott_id = c("201", "202", "203"),
    compounds_count = c(2L, 1L, 0L),
    ethnobotanical_count = c(0L, 0L, 1L),
    stringsAsFactors = FALSE
  )
  df_lkp <- lookup_fn(df_cnt)
  otl_state <- new.env(parent = emptyenv())
  otl_state$failed <- FALSE

  # Empty ott_ids_subset and empty fallback_labels -> placeholder "(A);"
  ph_empty <- res_sub(
    character(0),
    character(0),
    df_lkp,
    df_cnt,
    "Fam",
    otl_state
  )
  expect_identical(ph_empty$tip.label, "A")

  # Unmatched subset (nrow(sub_map) == 0) + failed swap (res2$tree is NULL -> break)
  state <- new.env(parent = emptyenv())
  state$calls <- 0L
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      state$calls <- state$calls + 1L
      if (state$calls == 1L) {
        payload <- list(newick = "(UnknownA_ott888:1,UnknownB_ott999:1);")
        return(list(
          status_code = 200L,
          content = charToRaw(jsonlite::toJSON(payload, auto_unbox = TRUE))
        ))
      }
      stop("swap failed")
    },
    .package = "curl"
  )
  testthat::local_mocked_bindings(
    tol_induced_subtree = function(...) stop("rotl failed"),
    .package = "rotl"
  )
  tr_unmatched <- res_sub(
    c("888", "999"),
    character(0),
    df_lkp,
    df_cnt,
    "Fam",
    otl_state
  )
  expect_setequal(tr_unmatched$tip.label, c("888", "999"))

  # Matched subset where GenA is missing from initial tree, triggers swap, and swap fails -> keeps res1
  state$calls <- 0L
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      state$calls <- state$calls + 1L
      if (state$calls == 1L) {
        payload <- list(newick = "(GenB_ott102:1,GenC_ott103:1);")
        return(list(
          status_code = 200L,
          content = charToRaw(jsonlite::toJSON(payload, auto_unbox = TRUE))
        ))
      }
      stop("swap failed")
    },
    .package = "curl"
  )
  tr_swap_fail <- res_sub(
    c("101", "102", "103"),
    character(0),
    df_lkp,
    df_cnt,
    "Fam",
    otl_state
  )
  expect_identical(state$calls, 2L)
  expect_setequal(tr_swap_fail$tip.label, c("GenB", "GenC"))

  # NA query_ott must not match un-suffixed tips; quoted _ott labels strip quotes & suffix
  get_tr <- pkg_internal("get_trees")
  df_no_ott <- data.frame(
    taxon_name = c("GenA", "GenB", "NoOttTaxon"),
    taxon_id_ott = c("101", "102", NA_character_),
    exemplar_ott_id = c(NA_character_, NA_character_, NA_character_),
    compounds_count = c(2L, 1L, 1L),
    ethnobotanical_count = c(0L, 0L, 0L),
    stringsAsFactors = FALSE
  )
  state$calls <- 0L
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      payload <- list(
        newick = "(GenA_ott101:1,GenB_ott102:1,Mystery_sp:1,'Other_sp_ott999':1);"
      )
      list(
        status_code = 200L,
        content = charToRaw(jsonlite::toJSON(payload, auto_unbox = TRUE))
      )
    },
    .package = "curl"
  )
  tr_no_na_match <- res_sub(
    c("101", "102", NA_character_),
    character(0),
    lookup_fn(df_no_ott),
    df_no_ott,
    "Fam",
    otl_state
  )
  expect_false("NoOttTaxon" %in% tr_no_na_match$tip.label)
  expect_true(all(
    c("GenA", "GenB", "Mystery sp", "Other sp") %in% tr_no_na_match$tip.label
  ))

  # NA counts in df_counted must not emit all-NA phantom rows in taxa_not_in_tree
  df_na_cnt <- data.frame(
    taxon_name = c("TaxA", "TaxB", "TaxC"),
    taxon_id_ott = c("10", "20", "30"),
    compounds_count = c(NA_integer_, 2L, 0L),
    ethnobotanical_count = c(0L, NA_integer_, NA_integer_),
    stringsAsFactors = FALSE
  )
  res_all_na <- get_tr(
    c(NA_character_, NA_character_, NA_character_),
    df_na_cnt,
    "Fam"
  )
  expect_identical(res_all_na$taxa_not_in_tree$taxon_name, "TaxB")

  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      payload <- list(newick = "(TaxA_ott10:1,TaxC_ott30:1);")
      list(
        status_code = 200L,
        content = charToRaw(jsonlite::toJSON(payload, auto_unbox = TRUE))
      )
    },
    .package = "curl"
  )
  res_na_cnt_otl <- suppressWarnings(
    get_tr(c("10", "20", "30"), df_na_cnt, "Fam")
  )
  expect_identical(res_na_cnt_otl$taxa_not_in_tree$taxon_name, "TaxB")
})

test_that("get_trees_cache_key includes exemplar-only rows and sorts across all keyed columns", {
  key_fn <- pkg_internal("get_trees_cache_key")

  df_ex_only <- data.frame(
    taxon_name = c("GenA", "GenB"),
    taxon_id_ott = c("10", NA_character_),
    compounds_count = c(1L, 0L),
    ethnobotanical_count = c(0L, 1L),
    exemplar_ott_id = c(NA_character_, "999"),
    stringsAsFactors = FALSE
  )
  df_no_ex_row <- df_ex_only[1L, , drop = FALSE]
  expect_false(identical(
    key_fn("10", df_ex_only, "Fam"),
    key_fn("10", df_no_ex_row, "Fam")
  ))

  # Ties on taxon_id_ott and taxon_name must sort deterministically on counts/exemplar
  df_t1 <- data.frame(
    taxon_name = c("Same", "Same"),
    taxon_id_ott = c("10", "10"),
    compounds_count = c(5L, 1L),
    ethnobotanical_count = c(0L, 2L),
    exemplar_ott_id = c("100", "200"),
    stringsAsFactors = FALSE
  )
  df_t2 <- df_t1[2:1, , drop = FALSE]
  expect_identical(key_fn("10", df_t1, "Fam"), key_fn("10", df_t2, "Fam"))
})

test_that("get_trees collapses unary rotl fallbacks, anchors OTT regex, coalesces lookup counts, and short-circuits duplicate queries", {
  q_otl <- pkg_internal("query_otl_induced")
  ext_ott <- pkg_internal("extract_tip_ott")
  lkp_fn <- pkg_internal("build_taxon_lookup")
  get_tr <- pkg_internal("get_trees")

  expect_identical(
    ext_ott(c("Genus_ott123", "ott456", "Genus_scott789", "'Sp_ott1'")),
    c("123", "456", NA_character_, "1")
  )

  # rotl fallback returns a tree with a unary internal node
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) stop("otl down"),
    .package = "curl"
  )
  testthat::local_mocked_bindings(
    tol_induced_subtree = function(...) {
      ape::read.tree(text = "(((A_ott1:1,B_ott2:1):1):0.5,C_ott3:1);")
    },
    .package = "rotl"
  )
  res_fb <- q_otl(c(1L, 2L, 3L))
  expect_identical(ape::Nnode(res_fb$tree), 2L)

  # build_taxon_lookup coalesces non-finite counts to 0
  df_nf <- data.frame(
    taxon_name = c("Zero", "Finite", "NaRow"),
    taxon_id_ott = c("1", "2", "3"),
    compounds_count = c(0, 5, NA_real_),
    ethnobotanical_count = c(0, 0, Inf),
    species_count = c(1, 2, NA_real_),
    stringsAsFactors = FALSE
  )
  lkp <- lkp_fn(df_nf)
  expect_identical(lkp$taxon_name[1L], "Finite")

  # get_trees short-circuits duplicate OTL call when phyto subset == full set
  state <- new.env(parent = emptyenv())
  state$calls <- 0L
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      state$calls <- state$calls + 1L
      payload <- list(newick = "(GenA_ott10:1,GenB_ott20:1);")
      list(
        status_code = 200L,
        content = charToRaw(jsonlite::toJSON(payload, auto_unbox = TRUE))
      )
    },
    .package = "curl"
  )
  df_all_active <- data.frame(
    taxon_name = c("GenA", "GenB"),
    taxon_id_ott = c("10", "20"),
    compounds_count = c(2L, 1L),
    ethnobotanical_count = c(0L, 1L),
    stringsAsFactors = FALSE
  )
  res_sc <- get_tr(c("10", "20"), df_all_active, "Fam")
  expect_identical(state$calls, 1L)
  expect_identical(res_sc$tree_taxa_phyto, res_sc$tree_taxa_full)
})

test_that("get_trees keeps only taxa of the family's Open Tree taxonomy", {
  get_tr <- pkg_internal("get_trees")
  df <- data.frame(
    taxon_name = paste0("Gen", LETTERS[1:8]),
    taxon_id_ott = as.character(1:8),
    exemplar_ott_id = c(rep(NA, 6L), "31", NA),
    compounds_count = 1L,
    ethnobotanical_count = 0L,
    stringsAsFactors = FALSE
  )
  # Shape of the Open Tree answers for a family that is broken in the synthetic
  # tree. GenE hangs off a taxon above the family. The OTT IDs of GenF and GenG
  # are homonyms outside the family taxonomy; GenG has a species within it.
  # GenH carries a disambiguated label. GenD is unplaced within the family.
  crown <- function(genc) {
    paste0(
      "(((GenA_ott1,GenB_ott2)Subtribus_ott50,",
      genc,
      ")mrcaott1ott3,GenD_ott4,'GenH (genus in kingdom X) ott8')mrcaott1ott4"
    )
  }
  outside <- ",GenE_ott5)'Aboveia (clade in kingdom X) ott90',(GenF_ott6)Fungi_ott70)Eukaryota_ott99;"
  state <- new.env(parent = emptyenv())
  state$induced <- 0L
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      newick <- if (grepl("taxonomy/subtree", url, fixed = TRUE)) {
        "((ott1,ott2)ott50,ott3,ott4,ott5,ott8,ott31)ott60;"
      } else {
        state$induced <- state$induced + 1L
        if (state$induced == 1L) {
          paste0("(((GenG_ott7,", crown("GenC_ott3"), ")mrcaott7ott1", outside)
        } else {
          paste0(
            "((",
            crown("(GenC_ott3,GenG_one_ott31)mrcaott3ott31"),
            outside
          )
        }
      }
      list(
        status_code = 200L,
        content = charToRaw(jsonlite::toJSON(
          list(newick = newick),
          auto_unbox = TRUE
        ))
      )
    },
    .package = "curl"
  )
  res <- get_tr(df$taxon_id_ott, df, "Fam", family_ott_id = "60")
  tree <- res$tree_taxa_full
  expect_setequal(
    tree$tip.label,
    paste0("Gen", c("A", "B", "C", "D", "G", "H"))
  )
  expect_identical(tree$tip_id_ott[tree$tip.label == "GenH"], "8")
  expect_identical(
    ape::getMRCA(tree, c("GenC", "GenG")),
    tree$edge[tree$edge[, 2L] == which(tree$tip.label == "GenG"), 1L]
  )
  expect_identical(res$taxa_not_in_tree$taxon_name, c("GenE", "GenF"))

  # Without the family taxonomy nothing can be told apart: the result keeps
  # every tip and is flagged so that it is not cached
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      if (grepl("taxonomy/subtree", url, fixed = TRUE)) {
        return(list(status_code = 500L, content = charToRaw("{}")))
      }
      list(
        status_code = 200L,
        content = charToRaw(jsonlite::toJSON(
          list(
            newick = paste0(
              "(((GenG_ott7,",
              crown("GenC_ott3"),
              ")mrcaott7ott1",
              outside
            )
          ),
          auto_unbox = TRUE
        ))
      )
    },
    .package = "curl"
  )
  expect_warning(
    res_all <- get_tr(df$taxon_id_ott, df, "Fam", family_ott_id = "60"),
    "taxonomy"
  )
  expect_setequal(res_all$tree_taxa_full$tip.label, df$taxon_name)
  expect_true(attr(res_all, "otl_failed"))
})

test_that("of two names sharing an OTT ID, the one with more records labels the tip", {
  lookup <- pkg_internal("build_taxon_lookup")(data.frame(
    taxon_name = c("Synonym", "Accepted", "Other"),
    taxon_id_ott = c("5", "5", "6"),
    compounds_count = c(1L, 0L, 0L),
    ethnobotanical_count = c(0L, 5L, 0L),
    stringsAsFactors = FALSE
  ))
  expect_identical(lookup$taxon_name, c("Accepted", "Other"))
})

test_that("taxa_missing_from_tree checks tip_id_ott and resolve_otl_subtree prefers tip label match", {
  missing_fn <- pkg_internal("taxa_missing_from_tree")
  tr <- ape::read.tree(text = "(Accepted_ott5:1,Other_ott6:1);")
  tr$tip_id_ott <- c("5", "6")
  df <- data.frame(
    taxon_name = c("Synonym", "Other", "Absent"),
    taxon_id_ott = c("5", "6", "7"),
    compounds_count = c(1L, 0L, 1L),
    ethnobotanical_count = c(0L, 1L, 0L),
    stringsAsFactors = FALSE
  )
  miss <- missing_fn(df, tr)
  expect_identical(miss$taxon_name, "Absent")

  res_sub <- pkg_internal("resolve_otl_subtree")
  df_dup <- data.frame(
    taxon_name = c("Alpha_syn", "Zeta_pref", "Other"),
    taxon_id_ott = c("5", "5", "6"),
    exemplar_ott_id = NA_character_,
    compounds_count = c(1L, 1L, 0L),
    ethnobotanical_count = c(0L, 0L, 1L),
    stringsAsFactors = FALSE
  )
  lkp <- data.frame(
    taxon_name = c("Alpha_syn", "Zeta_pref", "Other"),
    taxon_id_ott = c("5", "5", "6"),
    exemplar_ott_id = NA_character_,
    stringsAsFactors = FALSE
  )
  otl_state <- new.env(parent = emptyenv())
  otl_state$failed <- FALSE
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      payload <- list(newick = "(Zeta_pref_ott5:1,Other_ott6:1);")
      list(
        status_code = 200L,
        content = charToRaw(jsonlite::toJSON(payload, auto_unbox = TRUE))
      )
    },
    .package = "curl"
  )
  tr_out <- res_sub(c("5", "6"), character(0), lkp, df_dup, "Fam", otl_state)
  expect_true("Zeta_pref" %in% tr_out$tip.label)
  expect_false("Alpha_syn" %in% tr_out$tip.label)
})

test_that("a failed tree cache rename leaves no temporary file", {
  cache <- tempfile()
  on.exit(unlink(cache, recursive = TRUE), add = TRUE)
  df <- data.frame(taxon_id_ott = c("1", "2"), taxon_name = c("A", "B"))
  key <- pkg_internal("get_trees_cache_key")(1:2, df, "Family")
  target <- paste0("trees_", tools::md5sum(bytes = charToRaw(key)), ".rda")
  testthat::local_mocked_bindings(
    get_trees = function(...) {
      dir.create(file.path(cache, target))
      list(tree_taxa_full = ape::read.tree(text = "(A:1,B:1);"))
    },
    .package = "EthnoBotaPhyWR"
  )
  cached <- pkg_internal("get_trees_cached")
  expect_error(
    suppressWarnings(cached(1:2, df, "Family", cache)),
    "Failed to atomically move"
  )
  expect_identical(list.files(cache, all.files = TRUE, no.. = TRUE), target)
})
