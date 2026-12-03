test_that("prepare_hierarchy, prepare_plot, and plot_trees work offline", {
  plot_tr <- pkg_internal("plot_trees")
  get_tr <- pkg_internal("get_trees")

  df_counted <- data.frame(
    taxon = c("Q1", "Q2", "Q3"),
    taxon_name = c("GenusA", "GenusB", "GenusC"),
    taxon_id_ott = c(NA_character_, NA_character_, NA_character_),
    compounds_count = c(2L, 1L, 0L),
    species_count = c(5L, 2L, 1L),
    ethnobotanical_count = c(1L, 0L, 2L),
    stringsAsFactors = FALSE
  )

  trees <- get_tr(
    ott_ids = df_counted$taxon_id_ott,
    df_counted = df_counted,
    taxon_name = "Orchidaceae"
  )
  expect_s3_class(trees$tree_taxa_full, "phylo")
  expect_s3_class(trees$tree_taxa_phyto, "phylo")

  df_compounds <- data.frame(
    smiles_2D = c("CCO", "CCC", "CCN"),
    organism = c("GenusA", "GenusA", "GenusB"),
    best_candidate_1 = c("Terpenoids", "Alkaloids", "Other"),
    best_candidate_2 = c("Monoterpenoids", "Indole alkaloids", NA_character_),
    best_candidate_3 = c("Iridoids", "Simple indole", NA_character_),
    sample = c("GenusA", "GenusA", "GenusB"),
    species = c("GenusA", "GenusA", "GenusB"),
    stringsAsFactors = FALSE
  )

  plotted_classes <- make_plotted_classes(df_compounds)

  expect_true(all(
    c("taxon_name", "ids", "values", "color") %in% names(plotted_classes)
  ))

  tree_multi <- ape::read.tree(text = "(GenusA:1,(GenusB:1,GenusC:1):1);")
  plots <- plot_tr(
    taxa_not_in_tree = trees$taxa_not_in_tree,
    tree_taxa_full = tree_multi,
    tree_taxa_phyto = tree_multi,
    df_counted = df_counted,
    df_classes = plotted_classes
  )

  expect_s3_class(plots$plot_tree_taxa_bars, "gg")
  expect_s3_class(plots$plot_tree_taxa_phyto_bars, "gg")
  expect_s3_class(plots$plot_orphan_taxa, "gg")
})

test_that("Wikidata and NPClassifier helpers validate inputs", {
  q_wd <- pkg_internal("query_wikidata")
  t_qid <- pkg_internal("taxon_name_to_qid")
  sub_wd <- pkg_internal("get_subtaxa_wd")
  npc <- pkg_internal("get_npclassifier_taxonomy")

  expect_error(q_wd(123), "sparql_query")
  expect_error(q_wd("SELECT *", timeout = -1), "timeout")
  expect_error(t_qid(""), "taxon_name")
  expect_error(sub_wd(c("Q1", "Q2")), "taxon_qid")
  expect_error(npc(123), "smiles")
})

test_that("connectivity enrichment equals one-sided Fisher test over all family taxa", {
  enrich <- pkg_internal("connectivity_enrichment")
  family <- data.frame(
    taxon = c("F1", "F2", "F3", "F4", "F1", "F5"),
    connectivity_layer = c("AAA", "AAA", "AAA", "BBB", "BBB", "CCC")
  )
  outside <- data.frame(
    taxon = c("O1", "O2", "O3", "O4", "O5", "O6"),
    connectivity_layer = c("AAA", "BBB", "BBB", "BBB", "DDD", "EEE")
  )
  res <- enrich(family, outside)
  res <- res[order(res$connectivity_layer), ]

  expect_identical(res$connectivity_layer, c("AAA", "BBB", "CCC"))
  expect_identical(res$a_taxa, c(3L, 2L, 1L))
  expect_identical(res$b_taxa, c(1L, 3L, 0L))
  fisher_p <- vapply(
    seq_len(nrow(res)),
    function(i) {
      stats::fisher.test(
        matrix(
          c(
            res$a_taxa[i],
            5L - res$a_taxa[i],
            res$b_taxa[i],
            6L - res$b_taxa[i]
          ),
          nrow = 2L
        ),
        alternative = "greater"
      )$p.value
    },
    numeric(1L)
  )
  expect_equal(res$p_val, fisher_p, tolerance = 1e-12)
  expect_equal(
    res$log2_or[1L],
    log2(((3 + 0.5) * (5 + 0.5)) / ((1 + 0.5) * (2 + 0.5)))
  )
  expect_equal(res$q_val, stats::p.adjust(res$p_val, method = "BH"))
})

test_that("connectivity collapsing and exemplar candidates ignore row order", {
  collapse <- pkg_internal("collapse_to_connectivity")
  candidates <- pkg_internal("exemplar_candidates")
  cpd <- data.frame(
    compound = c("Q3", "Q1", "Q2", "Q4"),
    compound_smiles_canonical = c("C[C@H]O", "C[C@@H]O", "CC=O", "CCN"),
    compound_inchikey = c(
      "AAAA-ZZZ-N",
      "AAAA-BBB-N",
      "CCCC-AAA-N",
      "DDDD-AAA-N"
    ),
    taxon = c("T1", "T1", "T1", "T2")
  )
  ref <- collapse(cpd)
  for (i in 1:5) {
    perm <- collapse(cpd[sample(nrow(cpd)), ])
    expect_identical(perm, ref)
  }
  expect_identical(
    ref$compound_inchikey[ref$connectivity_layer == "AAAA"],
    "AAAA-BBB-N"
  )

  spe <- data.frame(
    generic_epithet = c("G", "G", "G", "H", "H"),
    taxon = c("S1", "S2", "S3", "S4", "S5"),
    taxon_id_ott = c("30", "10", "20", NA, "5")
  )
  ref_c <- candidates(spe, n = 2L)
  expect_identical(ref_c$taxon_id_ott, c("10", "20", "5"))
  expect_identical(candidates(spe[5:1, ], n = 2L), ref_c)
})

test_that("compound residuals exclude genera without known species", {
  resid <- pkg_internal("compounds_residual")
  cc <- c(10, 100, 3, 50, 0)
  sp <- c(5, 40, 2, 10, 0)
  fit <- stats::lm(log10(cc[1:4] + 1) ~ log10(sp[1:4] + 1))
  expect_equal(
    resid(cc, sp),
    c(round(unname(stats::residuals(fit)), 4L), NA_real_)
  )
  expect_identical(resid(c(1, 2), c(0, 3)), c(NA_real_, NA_real_))
})

test_that("Wikidata retries only transient HTTP errors", {
  retry <- pkg_internal("query_wikidata_with_retry")
  state <- new.env(parent = emptyenv())
  fail_with <- function(msg) {
    state$calls <- 0L
    testthat::local_mocked_bindings(
      query_wikidata = function(...) {
        state$calls <- state$calls + 1L
        stop(msg)
      },
      .package = "EthnoBotaPhyWR"
    )
    warns <- testthat::capture_warnings(
      expect_error(
        retry(max_retries = 3L, base_delay = 0),
        msg,
        fixed = TRUE
      )
    )
    expect_length(warns, 0L)
    state$calls
  }
  expect_identical(fail_with("HTTP error 400."), 1L)
  expect_identical(fail_with("HTTP 404 from https://x"), 1L)
  expect_identical(fail_with("HTTP error 503."), 3L)
  expect_identical(fail_with("HTTP error 429."), 3L)
  expect_identical(fail_with("Timeout was reached: Operation timed out"), 3L)
})

test_that("pipeline input validation, file resolution, QID resolution, and SMILES cache work offline", {
  val_args <- pkg_internal("validate_pipeline_args")
  res_tbl <- pkg_internal("resolve_input_table")
  res_qid <- pkg_internal("resolve_single_taxon_qid")
  merge_wd <- pkg_internal("merge_local_with_wd")
  cls_cache <- pkg_internal("classify_smiles_cached")
  res_ex <- pkg_internal("resolve_exemplar_otts")

  base_args <- list(
    taxon_name = "Orchidaceae",
    n_multiple_genera = 2,
    n_ethnobotanical_count_min = 1,
    n_compounds_count_min = 1,
    example_family_names = c("Fabaceae"),
    export_tree_full = "a.svg",
    export_tree_phyto = "b.svg",
    export_tree_phyto_sub = "c.svg",
    export_table_classified = "d.tsv",
    export_table_counts = "e.tsv",
    export_table_counts_sub = "f.tsv",
    local_cache = NULL,
    log_dir = "logs"
  )
  fams <- do.call(val_args, base_args)
  expect_identical(names(fams), "Fabaceae")

  bad_fams <- base_args
  bad_fams$example_family_names <- 123
  expect_error(do.call(val_args, bad_fams), "example_family_names")

  bad_path <- base_args
  bad_path$export_tree_full <- ""
  expect_error(do.call(val_args, bad_path), "export_tree_full")

  bad_cache <- base_args
  bad_cache$local_cache <- ""
  expect_error(do.call(val_args, bad_cache), "local_cache")

  # resolve_input_table: NULL, data.frame, temp TSV, missing path
  expect_null(res_tbl(NULL, "lbl"))
  df_in <- data.frame(a = 1:2, b = c("x", "y"), stringsAsFactors = FALSE)
  expect_identical(res_tbl(df_in, "lbl"), df_in)
  tmp_tsv <- tempfile(fileext = ".tsv")
  on.exit(unlink(tmp_tsv), add = TRUE)
  data.table::fwrite(df_in, tmp_tsv, sep = "\t")
  expect_identical(res_tbl(tmp_tsv, "lbl"), df_in)
  expect_error(
    res_tbl(file.path(tempdir(), "does_not_exist.tsv"), "lbl"),
    "lbl must"
  )

  # resolve_single_taxon_qid: 0 QIDs error, >1 QIDs first returned
  testthat::local_mocked_bindings(
    taxon_name_to_qid = function(name) character(0),
    .package = "EthnoBotaPhyWR"
  )
  expect_error(res_qid("UnknownTaxon"), "Could not resolve Wikidata QID")

  testthat::local_mocked_bindings(
    taxon_name_to_qid = function(name) c("Q10", "Q20"),
    .package = "EthnoBotaPhyWR"
  )
  expect_identical(res_qid("AmbigTaxon"), "Q10")

  # merge_local_with_wd: NULL local and overlapping + local-only rows
  wd_df <- data.frame(
    taxon = c("Q1", "Q2"),
    val = c(1L, 2L),
    stringsAsFactors = FALSE
  )
  expect_identical(merge_wd(NULL, wd_df, "Fam", "loc", "tot"), wd_df)
  loc_df <- data.frame(
    taxon = c("Q2", "Q3"),
    val = c(2L, 3L),
    stringsAsFactors = FALSE
  )
  merged <- merge_wd(loc_df, wd_df, "Fam", "loc", "tot")
  expect_setequal(merged$taxon, c("Q1", "Q2", "Q3"))

  # classify_smiles_cached: partial cache hit + TSV writeback + NULL cache
  cache_tsv <- tempfile(fileext = ".tsv")
  on.exit(unlink(cache_tsv), add = TRUE)
  seed_df <- data.frame(
    query = c("CCO", "BAD"),
    pathway = c("Terpenoids", NA_character_),
    superclass = c("Mono", NA_character_),
    class = c("Iridoid", NA_character_),
    glycoside = c(FALSE, NA),
    stringsAsFactors = FALSE
  )
  data.table::fwrite(seed_df, cache_tsv, sep = "\t")

  seen_smiles <- new.env(parent = emptyenv())
  seen_smiles$queries <- character(0)
  testthat::local_mocked_bindings(
    get_npclassifier_taxonomy = function(smiles) {
      seen_smiles$queries <- c(seen_smiles$queries, smiles)
      lapply(smiles, function(s) {
        data.frame(
          query = s,
          pathway = "Alkaloids",
          superclass = "Indoles",
          class = "Simple",
          glycoside = FALSE,
          stringsAsFactors = FALSE
        )
      })
    },
    .package = "EthnoBotaPhyWR"
  )
  cls_res <- cls_cache(c("CCO", "CCN", "BAD", ""), cache_tsv)
  expect_setequal(seen_smiles$queries, c("CCN", "BAD"))
  expect_true(all(c("CCO", "CCN", "BAD") %in% cls_res$query))
  written_back <- data.table::fread(cache_tsv)
  expect_true("CCN" %in% written_back$query)

  cls_null <- cls_cache(c("CCC"), NULL)
  expect_identical(cls_null$query, "CCC")

  # resolve_exemplar_otts: empty input, malformed response, error fallback
  expect_identical(
    nrow(res_ex(data.frame(
      generic_epithet = character(0),
      taxon_id_ott = character(0)
    ))),
    0L
  )
  spe_df <- data.frame(
    generic_epithet = c("GenA", "GenA"),
    taxon_id_ott = c("10", "20"),
    stringsAsFactors = FALSE
  )
  testthat::local_mocked_bindings(
    fetch_otl_induced_subtree = function(...) list(broken = character()),
    .package = "EthnoBotaPhyWR"
  )
  ex_mal <- res_ex(spe_df)
  expect_identical(ex_mal$exemplar_ott_id, "10")

  testthat::local_mocked_bindings(
    fetch_otl_induced_subtree = function(...) stop("otl timeout"),
    .package = "EthnoBotaPhyWR"
  )
  ex_err <- res_ex(spe_df)
  expect_identical(ex_err$exemplar_ott_id, "10")
})
