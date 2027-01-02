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

  # Logged counts: Q2 is on Wikidata but has an extra local record; Q3 is
  # local-only. One taxon is absent from Wikidata; three records from two
  # taxa are not on Wikidata.
  log_env <- new.env(parent = emptyenv())
  log_env$msgs <- character(0)
  loc_extra <- data.frame(
    taxon = c("Q2", "Q2", "Q3", "Q3"),
    val = c(2L, 5L, 3L, 4L),
    stringsAsFactors = FALSE
  )
  merged_extra <- with_test_log_appender(
    function(lines) {
      log_env$msgs <- c(log_env$msgs, lines)
    },
    merge_wd(loc_extra, wd_df, "Fam", "loc", "tot")
  )
  expect_identical(nrow(merged_extra), 5L)
  expect_true(any(grepl(
    "... of which 1 are absent from Wikidata",
    log_env$msgs,
    fixed = TRUE
  )))
  expect_true(any(grepl(
    "... 3 local records (from 2 subtaxa) are not on Wikidata",
    log_env$msgs,
    fixed = TRUE
  )))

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

  # Valid fetch_otl_induced_subtree pruning broken ID "10" picks "20"
  testthat::local_mocked_bindings(
    fetch_otl_induced_subtree = function(ids_int, timeout = 25L) {
      list(ids_clean = c(10L, 20L), broken = c("10"))
    },
    .package = "EthnoBotaPhyWR"
  )
  ex_ok <- res_ex(spe_df)
  expect_identical(ex_ok$exemplar_ott_id, "20")
})

test_that("pipeline aggregation, hill diversity, and blank_to_na helpers handle boundaries", {
  bna <- pkg_internal("blank_to_na")

  # blank_to_na
  expect_identical(
    bna(c(" a ", "  ", "", NA)),
    c("a", NA_character_, NA_character_, NA_character_)
  )

  # compute_hill_diversity excludes NA/blank/Other/^not and computes exact Shannon/Hill q1
  hill_fn <- pkg_internal("compute_hill_diversity")
  df_hill <- data.frame(
    organism = c("OrgA", "OrgA", "OrgA", "OrgA", "OrgA", "OrgB", "OrgB"),
    best_candidate_2 = c(
      "Mono",
      "Mono",
      "Sesqui",
      "Other",
      "notClassified",
      "",
      NA_character_
    ),
    stringsAsFactors = FALSE
  )
  h_res <- hill_fn(df_hill)
  expect_identical(h_res$organism, "OrgA")
  p <- c(2 / 3, 1 / 3)
  expect_equal(
    h_res$shannon_diversity,
    round(-sum(p * log(p)), 4L),
    tolerance = 1e-12
  )
  expect_equal(
    h_res$hill_q1,
    round(exp(-sum(p * log(p))), 4L),
    tolerance = 1e-12
  )

  # aggregate_species_subset threshold boundaries (>= n_ethno_min | >= n_cpd_min)
  agg_sub <- pkg_internal("aggregate_species_subset")
  eth_cnt <- data.frame(
    taxon = c("Q1", "Q2", "Q3"),
    taxon_name = c("Gen1", "Gen2", "Gen3"),
    taxon_id_ott = c("1", "2", "3"),
    compounds_count = c(2L, 1L, 0L),
    species_count = c(1L, 1L, 1L),
    ethnobotanical_count = c(0L, 1L, 0L),
    stringsAsFactors = FALSE
  )
  spe_cpd <- data.frame(
    taxon = c("Q11", "Q21", "Q22", "Q31"),
    generic_epithet = c("Gen1", "Gen2", "Gen2", "Gen3"),
    taxon_id_ott = c("11", "21", "22", "31"),
    compound = c("C1", "C2", NA_character_, NA_character_),
    compound_inchikey = c("IK1-A", "IK2-A", NA_character_, NA_character_),
    connectivity_layer = c("IK1", "IK2", NA_character_, NA_character_),
    stringsAsFactors = FALSE
  )
  tbl_eth <- data.frame(
    taxon = c("Q21", "Q22"),
    taxon_id_ott = c("21", "22"),
    ethnobotanical = c(TRUE, TRUE),
    stringsAsFactors = FALSE
  )
  wd_tbl <- data.frame(
    taxon = c("Q11", "Q21", "Q22", "Q31"),
    taxon_name = c("Gen1 a", "Gen2 a", "Gen2 b", "Gen3 a"),
    stringsAsFactors = FALSE
  )
  sub_res <- agg_sub(
    eth_cnt,
    spe_cpd,
    tbl_eth,
    wd_tbl,
    n_ethnobotanical_count_min = 1L,
    n_compounds_count_min = 2L
  )
  expect_setequal(
    sub_res$taxa_known_sub$taxon_name,
    c("Gen1 a", "Gen2 a", "Gen2 b")
  )
  expect_identical(
    sub_res$taxa_known_sub$compounds_count[
      sub_res$taxa_known_sub$taxon == "Q22"
    ],
    0L
  )
  expect_identical(
    sub_res$taxa_known_sub$compounds_count[
      sub_res$taxa_known_sub$taxon == "Q11"
    ],
    1L
  )
  expect_identical(
    sub_res$taxa_known_sub$ethnobotanical_count[
      sub_res$taxa_known_sub$taxon == "Q11"
    ],
    0L
  )
  expect_identical(
    sub_res$taxa_known_sub$ethnobotanical_count[
      sub_res$taxa_known_sub$taxon == "Q21"
    ],
    1L
  )

  # aggregate_genus_counts ignores NA connectivity_layer and replaces NA ethnobotanical_count with 0L
  agg_gen <- pkg_internal("aggregate_genus_counts")
  gen_ott <- data.frame(
    taxon = c("Q1", "Q2"),
    taxon_name = c("Gen1", "Gen2"),
    taxon_id_ott = c("1", "2"),
    stringsAsFactors = FALSE
  )
  spe_ott <- data.frame(
    taxon = c("Q11", "Q21"),
    generic_epithet = c("Gen1", "Gen2"),
    taxon_id_ott = c("11", "21"),
    stringsAsFactors = FALSE
  )
  gen_cpd <- data.frame(
    generic_epithet = c("Gen1", "Gen2"),
    connectivity_layer = c("IK1", NA_character_),
    stringsAsFactors = FALSE
  )
  g_res <- agg_gen(gen_ott, spe_ott, gen_cpd, tbl_eth)
  expect_identical(g_res$compounds_count[g_res$taxon_name == "Gen1"], 1L)
  expect_identical(g_res$compounds_count[g_res$taxon_name == "Gen2"], 0L)
  expect_identical(g_res$ethnobotanical_count[g_res$taxon_name == "Gen1"], 0L)
  expect_identical(g_res$ethnobotanical_count[g_res$taxon_name == "Gen2"], 1L)

  # summarize_family_enrichment: widespread (> 1 genus), enriched markers, and sorting
  sum_enr <- pkg_internal("summarize_family_enrichment")
  t_gen <- data.frame(
    taxon = c("G1", "G2", "G3"),
    taxon_name = c("Gen1", "Gen2", "Gen3"),
    stringsAsFactors = FALSE
  )
  t_spe <- data.frame(
    taxon = c("S1", "S2", "S3"),
    generic_epithet = c("Gen1", "Gen2", "Gen3"),
    stringsAsFactors = FALSE
  )
  t_var <- t_spe[0, , drop = FALSE]
  t_cpd <- data.frame(
    taxon = c("S1", "S2", "S3", "S1"),
    connectivity_layer = c("IK_WIDE", "IK_WIDE", "IK_WIDE", "IK_MONO"),
    stringsAsFactors = FALSE
  )
  lotus <- data.frame(
    taxon = c("S1", paste0("OUT", 1:20)),
    connectivity_layer = c("IK_WIDE", rep("IK_OTHER", 20)),
    stringsAsFactors = FALSE
  )
  enr_res <- sum_enr(
    taxa_compounds = t_cpd,
    wikidata_compounds = lotus,
    taxa_gen = t_gen,
    taxa_spe = t_spe,
    taxa_var = t_var,
    taxon_name = "TestFam",
    n_multiple_genera = 2L
  )
  expect_identical(enr_res$widespread, "IK_WIDE")
  expect_identical(enr_res$specific_genus$n, c(3L, 1L))
  expect_identical(enr_res$enriched_widespread$connectivity_layer, "IK_WIDE")
})

test_that("connectivity_enrichment, compounds_residual, aggregate_species_subset, and escaping guard edge cases", {
  enrich <- pkg_internal("connectivity_enrichment")
  resid <- pkg_internal("compounds_residual")
  agg_sub <- pkg_internal("aggregate_species_subset")
  t_qid <- pkg_internal("taxon_name_to_qid")
  sp_json <- pkg_internal("sparql_execute_json")

  # NA and empty taxon / connectivity_layer are dropped before counting
  fam_dirty <- data.frame(
    taxon = c("F1", NA_character_, "", "F2"),
    connectivity_layer = c("AAA", "AAA", "BBB", ""),
    stringsAsFactors = FALSE
  )
  out_dirty <- data.frame(
    taxon = c("O1", NA_character_, "O2"),
    connectivity_layer = c("AAA", "CCC", NA_character_),
    stringsAsFactors = FALSE
  )
  enr_clean <- enrich(fam_dirty, out_dirty)
  expect_identical(enr_clean$connectivity_layer, "AAA")
  expect_identical(enr_clean$a_taxa, 1L)
  expect_identical(enr_clean$b_taxa, 1L)
  expect_identical(enr_clean$c_taxa, 0L)
  expect_identical(enr_clean$d_taxa, 0L)

  # compounds_residual rejects mismatched lengths and excludes negative counts
  expect_error(resid(c(1, 2), c(3)))
  res_neg <- resid(c(-5, 1, 10, 100), c(2, 2, 10, 100))
  expect_true(is.na(res_neg[1L]))
  expect_true(all(is.finite(res_neg[2:4])))

  # aggregate_species_subset drops table_ethnobotanical$taxon before OTT join
  eth_cnt <- data.frame(
    taxon = "QG1",
    taxon_name = "Gen1",
    taxon_id_ott = "1",
    compounds_count = 1L,
    species_count = 1L,
    ethnobotanical_count = 1L,
    stringsAsFactors = FALSE
  )
  spe_cpd <- data.frame(
    taxon = "QS1",
    generic_epithet = "Gen1",
    taxon_id_ott = "11",
    compound = "C1",
    compound_inchikey = "IK1-A",
    connectivity_layer = "IK1",
    stringsAsFactors = FALSE
  )
  tbl_eth <- data.frame(
    taxon = "Q_ALT",
    taxon_id_ott = "11",
    ethnobotanical = TRUE,
    stringsAsFactors = FALSE
  )
  wd_tbl <- data.frame(
    taxon = "QS1",
    taxon_name = "Gen1 a",
    stringsAsFactors = FALSE
  )
  sub_res <- agg_sub(eth_cnt, spe_cpd, tbl_eth, wd_tbl, 1L, 1L)
  expect_false(any(c("taxon.x.1", "taxon.y.1") %in% names(sub_res$taxa_known)))
  expect_identical(sub_res$taxa_known_sub$taxon, "QS1")

  # taxon_name_to_qid escapes CR and LF characters
  seen_q <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    query_wikidata_with_retry = function(endpoint, sparql_query) {
      seen_q$sparql <- sparql_query
      data.table::data.table(taxon = "http://www.wikidata.org/entity/Q42")
    },
    .package = "EthnoBotaPhyWR"
  )
  expect_identical(t_qid("Bad\"Name\\\r\nInject"), "Q42")
  expect_true(grepl("Bad\\\\\"Name\\\\\\\\\\\\r\\\\nInject", seen_q$sparql))

  # sparql_execute_json normalizes fractional seconds and +00:00 offsets
  payload <- list(
    head = list(vars = list("ts")),
    results = list(
      bindings = list(
        list(
          ts = list(
            type = "literal",
            datatype = "http://www.w3.org/2001/XMLSchema#dateTime",
            value = "2026-05-01T12:34:56.789+00:00"
          )
        ),
        list(
          ts = list(
            type = "literal",
            datatype = "http://www.w3.org/2001/XMLSchema#dateTime",
            value = "2026-05-02T01:02:03.4Z"
          )
        )
      )
    )
  )
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      list(
        status_code = 200L,
        content = charToRaw(jsonlite::toJSON(payload, auto_unbox = TRUE))
      )
    },
    .package = "curl"
  )
  dt_ts <- sp_json(
    "https://example.org/sparql",
    "SELECT ?ts",
    "agent",
    5L,
    TRUE
  )
  expect_s3_class(dt_ts$ts, "POSIXct")
  expect_false(anyNA(dt_ts$ts))
  expect_identical(
    format(dt_ts$ts, "%Y-%m-%dT%H:%M:%SZ", tz = "GMT"),
    c("2026-05-01T12:34:56Z", "2026-05-02T01:02:03Z")
  )
})

test_that("map_compounds_to_genera covers subspecies (Q68947) and form (Q279749) ranks", {
  ext_sub <- pkg_internal("extract_subrank")
  map_fn <- pkg_internal("map_compounds_to_genera")
  sum_enr <- pkg_internal("summarize_family_enrichment")

  wd_all <- data.frame(
    taxon = c("G1", "S1", "V1", "SS1", "F1"),
    taxon_name = c(
      "GenOne",
      "GenOne alpha",
      "GenOne alpha var. beta",
      "GenOne alpha subsp. gamma",
      "GenOne alpha f. delta"
    ),
    taxon_rank = c("Q34740", "Q7432", "Q767728", "Q68947", "Q279749"),
    stringsAsFactors = FALSE
  )
  t_gen <- wd_all[wd_all$taxon_rank == "Q34740", c("taxon", "taxon_name")]
  t_spe <- ext_sub(wd_all, "Q7432")
  t_var <- ext_sub(wd_all, "Q767728")
  t_subsp <- ext_sub(wd_all, "Q68947")
  t_form <- ext_sub(wd_all, "Q279749")

  cpd <- data.frame(
    taxon = c("G1", "S1", "V1", "SS1", "F1"),
    connectivity_layer = c("IK_G", "IK_S", "IK_V", "IK_SS", "IK_F"),
    stringsAsFactors = FALSE
  )
  mapped <- map_fn(cpd, t_gen, t_spe, t_var, t_subsp, t_form)
  expect_setequal(
    mapped$connectivity_layer,
    c("IK_G", "IK_S", "IK_V", "IK_SS", "IK_F")
  )
  expect_identical(unique(mapped$generic_epithet), "GenOne")

  lotus <- data.frame(
    taxon = paste0("OUT", 1:5),
    connectivity_layer = paste0("IK_OUT", 1:5),
    stringsAsFactors = FALSE
  )
  enr <- sum_enr(
    taxa_compounds = cpd,
    wikidata_compounds = lotus,
    taxa_gen = t_gen,
    taxa_spe = t_spe,
    taxa_var = t_var,
    taxon_name = "TestFam",
    n_multiple_genera = 2L,
    taxa_subsp = t_subsp,
    taxa_form = t_form
  )
  expect_identical(sum(enr$specific_genus$n == 1L), 5L)
  expect_setequal(
    enr$enrichment$connectivity_layer,
    c("IK_G", "IK_S", "IK_V", "IK_SS", "IK_F")
  )
})

test_that("log_genus_summary_and_fisher logs both all-genera and non-empty Fisher tests", {
  log_fisher <- pkg_internal("log_genus_summary_and_fisher")
  df_cnt <- data.frame(
    taxon_name = paste0("G", seq_len(20L)),
    taxon = paste0("Q", seq_len(20L)),
    taxon_id_ott = as.character(seq_len(20L)),
    species_count = c(rep(0L, 8L), rep(3L, 12L)),
    ethnobotanical_count = c(
      rep(0L, 8L),
      1L,
      1L,
      1L,
      1L,
      1L,
      0L,
      0L,
      0L,
      0L,
      0L,
      0L,
      1L
    ),
    compounds_count = c(
      rep(0L, 8L),
      1L,
      1L,
      1L,
      1L,
      0L,
      1L,
      0L,
      0L,
      0L,
      0L,
      0L,
      0L
    ),
    stringsAsFactors = FALSE
  )
  log_path <- tempfile(fileext = ".txt")
  on.exit(unlink(log_path), add = TRUE)
  ft_out <- with_test_log_appender(
    logger::appender_file(log_path),
    log_fisher(df_cnt, "TestFam")
  )
  lines <- readLines(log_path)
  expect_identical(sum(grepl("Fisher's exact test", lines, fixed = TRUE)), 2L)
  expect_true(any(grepl("all OTT-mapped genera \\(n = 20\\)", lines)))
  expect_true(any(grepl(
    "non-empty genera \\(species_count > 0\\) \\(n = 12\\)",
    lines
  )))
  expect_gt(unname(ft_out$all$estimate), unname(ft_out$nonempty$estimate))

  # Use and compounds both follow species count and are unrelated given it
  df_size <- data.frame(
    taxon_name = paste0("G", 1:80),
    taxon = paste0("Q", 1:80),
    taxon_id_ott = as.character(1:80),
    species_count = rep(c(1L, 100L), each = 40L),
    ethnobotanical_count = rep(c(1:0, 1:0), c(8L, 32L, 32L, 8L)),
    compounds_count = c(
      rep(c(1L, 0L, 0L, 0L), 10L),
      rep(c(1L, 1L, 1L, 0L), 10L)
    )
  )
  ft_size <- with_test_log_appender(
    logger::appender_file(log_path),
    log_fisher(df_size, "TestFam")
  )
  expect_lt(ft_size$nonempty$p.value, 0.05)
  expect_equal(unname(ft_size$by_richness$estimate), 1)
  expect_equal(
    unname(ft_out$nonempty$estimate),
    unname(
      stats::fisher.test(table(
        df_cnt$ethnobotanical_count[df_cnt$species_count > 0] >= 1L,
        df_cnt$compounds_count[df_cnt$species_count > 0] >= 1L
      ))$estimate
    ),
    tolerance = 1e-12
  )
})

test_that("pipeline input and metric helpers normalize hybrids and break ties deterministically", {
  res_qid <- pkg_internal("resolve_single_taxon_qid")
  ext_sub <- pkg_internal("extract_subrank")
  join_ott <- pkg_internal("join_ott_ids")
  cls_cache <- pkg_internal("classify_smiles_cached")
  agg_sub <- pkg_internal("aggregate_species_subset")

  # Deterministic numeric QID ordering
  testthat::local_mocked_bindings(
    taxon_name_to_qid = function(name) c("Q100", "Q20", "Q5"),
    .package = "EthnoBotaPhyWR"
  )
  expect_identical(res_qid("Ambig"), "Q5")

  # Hybrid multiplication sign followed by whitespace
  wd_hyb <- data.frame(
    taxon = c("Q1", "Q2"),
    taxon_name = c("\u00d7 Cattleya foo", "Dendrobium nobile"),
    taxon_rank = c("Q7432", "Q7432"),
    stringsAsFactors = FALSE
  )
  hyb_res <- ext_sub(wd_hyb, "Q7432")
  expect_identical(
    hyb_res$generic_epithet,
    c("\u00d7Cattleya", "Dendrobium")
  )

  # join_ott_ids picks smallest integer OTT ID deterministically
  df_t <- data.frame(taxon = c("Q1", "Q1"), stringsAsFactors = FALSE)
  df_o <- data.frame(
    taxon = c("Q1", "Q1"),
    taxon_id_ott = c("100", "20"),
    stringsAsFactors = FALSE
  )
  expect_identical(join_ott(df_t, df_o, "taxon")$taxon_id_ott, "20")

  # classify_smiles_cached prefers non-NA glycoside row regardless of row order
  dup_seed <- data.frame(
    query = c("CCO", "CCO"),
    pathway = c(NA_character_, "Terpenoids"),
    superclass = c(NA_character_, "Mono"),
    class = c(NA_character_, "Iridoid"),
    glycoside = c(NA, FALSE),
    stringsAsFactors = FALSE
  )
  cls_dup <- cls_cache("CCO", dup_seed)
  expect_identical(nrow(cls_dup), 1L)
  expect_identical(cls_dup$pathway, "Terpenoids")
  expect_identical(cls_dup$glycoside, FALSE)

  # aggregate_species_subset chooses lexicographically first taxon_name on duplicate taxon QID
  eth_cnt <- data.frame(
    taxon = "QG1",
    taxon_name = "Gen1",
    taxon_id_ott = "1",
    compounds_count = 1L,
    species_count = 1L,
    ethnobotanical_count = 1L,
    stringsAsFactors = FALSE
  )
  spe_cpd <- data.frame(
    taxon = "QS1",
    generic_epithet = "Gen1",
    taxon_id_ott = "11",
    compound = "C1",
    compound_inchikey = "IK1-A",
    connectivity_layer = "IK1",
    stringsAsFactors = FALSE
  )
  tbl_eth <- data.frame(
    taxon = "QS1",
    taxon_id_ott = "11",
    ethnobotanical = TRUE,
    stringsAsFactors = FALSE
  )
  wd_dup <- data.frame(
    taxon = c("QS1", "QS1"),
    taxon_name = c("Gen1 zeta", "Gen1 alpha"),
    stringsAsFactors = FALSE
  )
  sub_dup <- agg_sub(eth_cnt, spe_cpd, tbl_eth, wd_dup, 1L, 1L)$taxa_known_sub
  expect_identical(nrow(sub_dup), 1L)
  expect_identical(sub_dup$taxon_name, "Gen1 alpha")
})

test_that("aggregate_species_subset deduplicates species sharing taxon_id_ott and build_compound_classes keeps connectivity_layer", {
  agg_sub <- pkg_internal("aggregate_species_subset")
  eth_cnt <- data.frame(
    taxon = "QG1",
    taxon_name = "Gen1",
    taxon_id_ott = "1",
    compounds_count = 2L,
    species_count = 1L,
    ethnobotanical_count = 1L,
    stringsAsFactors = FALSE
  )
  spe_cpd <- data.frame(
    taxon = c("QS1", "QS2"),
    generic_epithet = c("Gen1", "Gen1"),
    taxon_id_ott = c("11", "11"),
    compound = c("C1", "C2"),
    compound_inchikey = c("IK1-A", "IK2-A"),
    connectivity_layer = c("IK1", "IK2"),
    stringsAsFactors = FALSE
  )
  tbl_eth <- data.frame(
    taxon = "QS1",
    taxon_id_ott = "11",
    ethnobotanical = TRUE,
    stringsAsFactors = FALSE
  )
  wd_tbl <- data.frame(
    taxon = c("QS1", "QS2"),
    taxon_name = c("Gen1 a", "Gen1 b"),
    stringsAsFactors = FALSE
  )
  sub_ott <- agg_sub(eth_cnt, spe_cpd, tbl_eth, wd_tbl, 1L, 1L)$taxa_known_sub
  expect_identical(nrow(sub_ott), 1L)
  expect_identical(sub_ott$compounds_count, 2L)
  expect_identical(sub_ott$ethnobotanical_count, 1L)

  cls_df <- data.frame(
    query = c("C(O)C", "C[C@H](O)C"),
    pathway = c("Terpenoids", "Terpenoids"),
    superclass = c("Mono", "Mono"),
    class = c("Iridoid", "Iridoid"),
    glycoside = c(FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  inp <- data.frame(
    taxon_name = c("Gen1", "Gen1"),
    compound_smiles_canonical = c("C(O)C", "C[C@H](O)C"),
    connectivity_layer = c("SAMEIK12345678", "SAMEIK12345678"),
    stringsAsFactors = FALSE
  )
  built <- pkg_internal("build_compound_classes")(inp, cls_df)
  expect_identical(nrow(built), 1L)

  cls_empty <- pkg_internal("classify_smiles_cached")(character(0), NULL)
  expect_s3_class(cls_empty, "data.frame")
  expect_identical(nrow(cls_empty), 0L)
  expect_identical(
    names(cls_empty),
    c("query", "pathway", "superclass", "class", "glycoside")
  )
})

test_that("compute_pipeline_tables retains synonym OTT compounds and orders representatives deterministically", {
  cpt <- pkg_internal("compute_pipeline_tables")
  testthat::local_mocked_bindings(
    get_all_compounds_wd = function() {
      data.frame(
        compound = "C1",
        compound_smiles_canonical = "CCO",
        compound_inchikey = "IK111111111111-A",
        taxon = "Q11",
        stringsAsFactors = FALSE
      )
    },
    .package = "EthnoBotaPhyWR"
  )

  classes_tbl <- data.frame(
    query = c("CCO", "CCC", "CCN", "CCCC"),
    pathway = c("Terpenoids", "Terpenoids", "Alkaloids", "Polyketides"),
    superclass = c("Mono", "Sesqui", "Indole", "Macrolide"),
    class = c("Iridoid", "Eudesmane", "Simple", "Polyene"),
    glycoside = FALSE,
    stringsAsFactors = FALSE
  )

  make_raw <- function(compounds_df) {
    extract_sr <- pkg_internal("extract_subrank")
    taxa_wd <- data.frame(
      taxon = c("Q10", "Q11", "Q12"),
      taxon_name = c("Gen1", "Gen1 alpha", "Gen1 beta"),
      taxon_rank = c("Q34740", "Q7432", "Q7432"),
      stringsAsFactors = FALSE
    )
    taxa_gen <- taxa_wd[
      taxa_wd$taxon_rank == "Q34740",
      c("taxon", "taxon_name"),
      drop = FALSE
    ]
    taxa_spe <- extract_sr(taxa_wd, "Q7432")
    empty_sr <- extract_sr(taxa_wd[0L, , drop = FALSE], "Q767728")
    list(
      taxa_wd = taxa_wd,
      taxa_gen = taxa_gen,
      taxa_spe = taxa_spe,
      taxa_var = empty_sr,
      taxa_subsp = empty_sr,
      taxa_form = empty_sr,
      taxa_gen_ott = data.frame(
        taxon = "Q10",
        taxon_name = "Gen1",
        taxon_id_ott = "1",
        stringsAsFactors = FALSE
      ),
      taxa_spe_ott = data.frame(
        taxon = c("Q11", "Q12"),
        generic_epithet = c("Gen1", "Gen1"),
        taxon_id_ott = c("11", "11"),
        stringsAsFactors = FALSE
      ),
      family_ott_id = "100",
      table_ethnobotanical = data.frame(
        taxon = "Q11",
        taxon_id_ott = "11",
        ethnobotanical = TRUE,
        stringsAsFactors = FALSE
      ),
      taxa_compounds_tot = compounds_df,
      example_family_compounds_wd = list()
    )
  }

  cpd_fwd <- data.frame(
    compound = c("C1", "C2", "C3", "C2b"),
    compound_smiles_canonical = c("CCO", "CCC", "CCN", "CCCC"),
    compound_inchikey = c(
      "CK100000000000-AA",
      "CK200000000000-AA",
      "CK300000000000-AA",
      "CK200000000000-ZZ"
    ),
    taxon = c("Q11", "Q12", "Q12", "Q12"),
    stringsAsFactors = FALSE
  )
  cpd_rev <- cpd_fwd[rev(seq_len(nrow(cpd_fwd))), , drop = FALSE]

  res_fwd <- cpt(make_raw(cpd_fwd), "TestFam", 1L, 1L, 1L, classes_tbl)
  res_rev <- cpt(make_raw(cpd_rev), "TestFam", 1L, 1L, 1L, classes_tbl)

  sub_fwd <- res_fwd$taxa_classes_sub
  sub_rev <- res_rev$taxa_classes_sub

  expect_equal(sum(sub_fwd$values), 3)
  expect_setequal(
    sub_fwd$ids,
    c("Terpenoids-Mono", "Terpenoids-Sesqui", "Alkaloids-Indole")
  )
  expect_false("Polyketides-Macrolide" %in% sub_fwd$ids)
  expect_identical(
    sub_fwd$ids,
    sub_rev$ids
  )
  expect_equal(sub_fwd, sub_rev)
})

test_that("genus and cross-genus species OTT synonyms collapse once and nothospecies are included", {
  # extract_subrank accepts a vector of rank QIDs (species + nothospecies)
  extract_sr <- pkg_internal("extract_subrank")
  wd_rank <- data.frame(
    taxon = c("Q1", "Q2", "Q3"),
    taxon_name = c("GenA one", "GenA × hybrida", "GenA var. minor"),
    taxon_rank = c("Q7432", "Q1306176", "Q767728"),
    stringsAsFactors = FALSE
  )
  spe_sr <- extract_sr(wd_rank, c("Q7432", "Q1306176"))
  expect_setequal(spe_sr$taxon, c("Q1", "Q2"))
  expect_identical(spe_sr$generic_epithet, c("GenA", "GenA"))

  # Two genus QIDs sharing one OTT ID collapse to one canonical row, merging
  # compounds/species/uses attached to the synonym genus; a species OTT ID
  # shared across two genera is counted only under the genus with direct data.
  agg_gen <- pkg_internal("aggregate_genus_counts")
  gen_ott <- data.frame(
    taxon = c("QG_MAIN", "QG_SYN", "QG_OTHER"),
    taxon_name = c("GenMain", "GenSyn", "GenOther"),
    taxon_id_ott = c("10", "10", "20"),
    stringsAsFactors = FALSE
  )
  spe_ott <- data.frame(
    taxon = c("QS1", "QS2", "QS3_A", "QS3_B"),
    generic_epithet = c("GenMain", "GenSyn", "GenMain", "GenOther"),
    taxon_id_ott = c("101", "102", "910503", "910503"),
    stringsAsFactors = FALSE
  )
  gen_cpd <- data.frame(
    taxon = c("QS1", "QS2", "QG_SYN"),
    generic_epithet = c("GenMain", "GenSyn", "GenSyn"),
    connectivity_layer = c("IK1", "IK2", "IK3"),
    stringsAsFactors = FALSE
  )
  tbl_eth <- data.frame(
    taxon = "QS3_B",
    taxon_id_ott = "910503",
    ethnobotanical = TRUE,
    stringsAsFactors = FALSE
  )
  g_res <- agg_gen(gen_ott, spe_ott, gen_cpd, tbl_eth)
  expect_identical(nrow(g_res), 2L)
  expect_setequal(g_res$taxon_name, c("GenMain", "GenOther"))
  expect_identical(g_res$compounds_count[g_res$taxon_name == "GenMain"], 3L)
  expect_identical(g_res$species_count[g_res$taxon_name == "GenMain"], 2L)
  expect_identical(
    g_res$ethnobotanical_count[g_res$taxon_name == "GenMain"],
    0L
  )
  expect_identical(g_res$species_count[g_res$taxon_name == "GenOther"], 1L)
  expect_identical(
    g_res$ethnobotanical_count[g_res$taxon_name == "GenOther"],
    1L
  )

  # aggregate_species_subset prefers the species QID with direct records
  # when synonyms share taxon_id_ott
  agg_sub <- pkg_internal("aggregate_species_subset")
  wd_sub <- data.frame(
    taxon = c("QS3_A", "QS3_B"),
    taxon_name = c("GenMain alpha", "GenOther beta"),
    stringsAsFactors = FALSE
  )
  spe_cpd <- data.frame(
    taxon = c("QS3_A", "QS3_B"),
    generic_epithet = c("GenMain", "GenOther"),
    taxon_id_ott = c("910503", "910503"),
    compound = c(NA_character_, NA_character_),
    compound_inchikey = c(NA_character_, NA_character_),
    connectivity_layer = c(NA_character_, NA_character_),
    stringsAsFactors = FALSE
  )
  sub_res <- agg_sub(g_res, spe_cpd, tbl_eth, wd_sub, 1L, 1L)$taxa_known_sub
  expect_identical(nrow(sub_res), 1L)
  expect_identical(sub_res$taxon_name, "GenOther beta")
})

test_that("compute_pipeline_tables resolves exemplars post-harmonization and breaks tied species OTT consistently", {
  cpt <- pkg_internal("compute_pipeline_tables")
  testthat::local_mocked_bindings(
    get_all_compounds_wd = function() {
      data.frame(
        compound = "C1",
        compound_smiles_canonical = "CCO",
        compound_inchikey = "IK100000000000-AA",
        taxon = "Q100",
        stringsAsFactors = FALSE
      )
    },
    fetch_otl_induced_subtree = function(ids_int, timeout = 25L) {
      list(ids_clean = ids_int, broken = character(0L))
    },
    .package = "EthnoBotaPhyWR"
  )
  extract_sr <- pkg_internal("extract_subrank")
  taxa_wd <- data.frame(
    taxon = c(
      "Q10",
      "Q11",
      "Q20",
      "Q30",
      "Q40",
      "Q101",
      "Q202",
      "Q203",
      "Q100",
      "Q50"
    ),
    taxon_name = c(
      "GenMain",
      "GenSyn",
      "GenEmpty",
      "GenAlpha",
      "GenBeta",
      "GenSyn one",
      "GenMain two",
      "GenEmpty two",
      "GenAlpha sp",
      "GenBeta sp"
    ),
    taxon_rank = c(rep("Q34740", 5L), rep("Q7432", 5L)),
    stringsAsFactors = FALSE
  )
  taxa_gen <- taxa_wd[
    taxa_wd$taxon_rank == "Q34740",
    c("taxon", "taxon_name"),
    drop = FALSE
  ]
  taxa_spe <- extract_sr(taxa_wd, c("Q7432", "Q1306176"))
  empty_sr <- extract_sr(taxa_wd[0L, , drop = FALSE], "Q767728")
  raw_d <- list(
    taxa_wd = taxa_wd,
    taxa_gen = taxa_gen,
    taxa_spe = taxa_spe,
    taxa_var = empty_sr,
    taxa_subsp = empty_sr,
    taxa_form = empty_sr,
    taxa_gen_ott = data.frame(
      taxon = c("Q10", "Q11", "Q20", "Q30", "Q40"),
      taxon_name = c("GenMain", "GenSyn", "GenEmpty", "GenAlpha", "GenBeta"),
      taxon_id_ott = c("10", "10", "20", "30", "40"),
      stringsAsFactors = FALSE
    ),
    taxa_spe_ott = data.frame(
      taxon = c("Q101", "Q202", "Q203", "Q100", "Q50"),
      generic_epithet = c(
        "GenSyn",
        "GenMain",
        "GenEmpty",
        "GenAlpha",
        "GenBeta"
      ),
      taxon_id_ott = c("101", "202", "202", "999", "999"),
      stringsAsFactors = FALSE
    ),
    family_ott_id = "1000",
    table_ethnobotanical = data.frame(
      taxon = "Q50",
      taxon_id_ott = "999",
      ethnobotanical = TRUE,
      stringsAsFactors = FALSE
    ),
    taxa_compounds_tot = data.frame(
      compound = c("C1", "C2"),
      compound_smiles_canonical = c("CCO", "CCC"),
      compound_inchikey = c("IK100000000000-AA", "IK200000000000-AA"),
      taxon = c("Q100", "Q202"),
      stringsAsFactors = FALSE
    ),
    example_family_compounds_wd = list()
  )
  classes_tbl <- data.frame(
    query = c("CCO", "CCC"),
    pathway = c("Terpenoids", "Terpenoids"),
    superclass = c("Mono", "Sesqui"),
    class = c("Iridoid", "Eudesmane"),
    glycoside = FALSE,
    stringsAsFactors = FALSE
  )
  res <- cpt(raw_d, "TestFam", 1L, 1L, 1L, classes_tbl)
  cnt <- res$taxa_ethno_counted
  expect_identical(cnt$species_count[cnt$taxon_name == "GenEmpty"], 0L)
  expect_true(is.na(cnt$exemplar_ott_id[cnt$taxon_name == "GenEmpty"]))
  expect_identical(cnt$exemplar_ott_id[cnt$taxon_name == "GenMain"], "101")
  expect_identical(cnt$species_count[cnt$taxon_name == "GenBeta"], 1L)
  expect_identical(cnt$species_count[cnt$taxon_name == "GenAlpha"], 0L)
  sub <- res$taxa_known_sub
  expect_identical(
    sub$taxon_name[sub$taxon_id_ott == "999"],
    "GenBeta sp"
  )
})

test_that("OTT harmonization preserves taxa when one rank is absent", {
  harmonize <- pkg_internal("harmonize_ott_taxa")
  genus <- data.frame(taxon = "Q1", taxon_name = "Gen", taxon_id_ott = "1")
  species <- data.frame(
    taxon = "Q2",
    generic_epithet = "Gen",
    taxon_id_ott = "2"
  )
  compounds <- data.frame(
    taxon = "Q2",
    generic_epithet = "Gen",
    connectivity_layer = "IK"
  )
  uses <- data.frame(taxon_id_ott = "2")
  no_genus <- harmonize(genus[0, ], species, compounds, uses)
  expect_identical(no_genus$taxa_spe_ott$generic_epithet, "Gen")
  expect_identical(no_genus$genus_compounds$generic_epithet, "Gen")

  no_species <- harmonize(genus, species[0, ], compounds[0, ], uses)
  expect_identical(no_species$taxa_gen_ott$taxon_name, "Gen")
  expect_identical(no_species$taxa_spe_ott, species[0, ])
})

test_that("cross-genus OTT harmonization retains canonical genera over unmapped synonyms", {
  harmonize <- pkg_internal("harmonize_ott_taxa")
  gen_ott <- data.frame(
    taxon = "Q1",
    taxon_name = "CanonGen",
    taxon_id_ott = "10",
    stringsAsFactors = FALSE
  )
  spe_ott <- data.frame(
    taxon = c("Q11", "Q12"),
    generic_epithet = c("CanonGen", "GhostSyn"),
    taxon_id_ott = c("100", "100"),
    stringsAsFactors = FALSE
  )
  gen_cpd <- data.frame(
    taxon = "Q12",
    generic_epithet = "GhostSyn",
    connectivity_layer = "IK1",
    stringsAsFactors = FALSE
  )
  tbl_eth <- data.frame(
    taxon = "Q12",
    taxon_id_ott = "100",
    ethnobotanical = TRUE,
    stringsAsFactors = FALSE
  )
  res <- harmonize(gen_ott, spe_ott, gen_cpd, tbl_eth)
  expect_identical(unique(res$taxa_spe_ott$generic_epithet), "CanonGen")
  expect_identical(res$genus_compounds$generic_epithet, "CanonGen")
})

test_that("compute_pipeline_tables summarizes enrichment post-harmonization and conserves connectivity_layer mass", {
  cpt <- pkg_internal("compute_pipeline_tables")
  seen_enr <- new.env(parent = emptyenv())
  orig_sum_enr <- pkg_internal("summarize_family_enrichment")
  testthat::local_mocked_bindings(
    get_all_compounds_wd = function() {
      data.frame(
        compound = c("C1", "C2", "C3"),
        compound_smiles_canonical = c("CCN", "CCN", NA_character_),
        compound_inchikey = c(
          "IK100000000000-AA",
          "IK200000000000-AA",
          "IK300000000000-AA"
        ),
        taxon = c("Q11", "Q12", "Q11"),
        stringsAsFactors = FALSE
      )
    },
    summarize_family_enrichment = function(...) {
      out <- orig_sum_enr(...)
      seen_enr$enrichment <- out$enrichment
      invisible(out)
    },
    fetch_otl_induced_subtree = function(ids_int, timeout = 25L) {
      list(status_code = 200L, ids_clean = ids_int, broken = character(0L))
    },
    .package = "EthnoBotaPhyWR"
  )
  extract_sr <- pkg_internal("extract_subrank")
  taxa_wd <- data.frame(
    taxon = c("Q10", "Q10_SYN", "Q11", "Q12"),
    taxon_name = c("GenMain", "GenSyn", "GenMain one", "GenSyn two"),
    taxon_rank = c("Q34740", "Q34740", "Q7432", "Q7432"),
    stringsAsFactors = FALSE
  )
  taxa_gen <- taxa_wd[
    taxa_wd$taxon_rank == "Q34740",
    c("taxon", "taxon_name"),
    drop = FALSE
  ]
  taxa_spe <- extract_sr(taxa_wd, "Q7432")
  empty_sr <- extract_sr(taxa_wd[0L, , drop = FALSE], "Q767728")
  raw_d <- list(
    taxa_wd = taxa_wd,
    taxa_gen = taxa_gen,
    taxa_spe = taxa_spe,
    taxa_var = empty_sr,
    taxa_subsp = empty_sr,
    taxa_form = empty_sr,
    taxa_gen_ott = data.frame(
      taxon = c("Q10", "Q10_SYN"),
      taxon_name = c("GenMain", "GenSyn"),
      taxon_id_ott = c("10", "10"),
      stringsAsFactors = FALSE
    ),
    taxa_spe_ott = data.frame(
      taxon = c("Q11", "Q12"),
      generic_epithet = c("GenMain", "GenSyn"),
      taxon_id_ott = c("11", "12"),
      stringsAsFactors = FALSE
    ),
    family_ott_id = "100",
    table_ethnobotanical = data.frame(
      taxon = "Q11",
      taxon_id_ott = "11",
      ethnobotanical = TRUE,
      stringsAsFactors = FALSE
    ),
    taxa_compounds_tot = data.frame(
      compound = c("C1", "C1b", "C2", "C3"),
      compound_smiles_canonical = c("CCN", "CCN", "CCN", NA_character_),
      compound_inchikey = c(
        "IK100000000000-AA",
        "IK100000000000-AA",
        "IK200000000000-AA",
        "IK300000000000-AA"
      ),
      taxon = c("Q11", "Q12", "Q12", "Q11"),
      stringsAsFactors = FALSE
    ),
    example_family_compounds_wd = list()
  )
  classes_tbl <- data.frame(
    query = "CCN",
    pathway = "Alkaloids",
    superclass = "Indoles",
    class = "Simple",
    glycoside = FALSE,
    stringsAsFactors = FALSE
  )
  res <- cpt(raw_d, "TestFam", 1L, 1L, 1L, classes_tbl)
  # GenMain and GenSyn collapse to one OTT genus, so IK1 has n_genera == 1L
  ik1_n <- seen_enr$enrichment$n_genera[
    seen_enr$enrichment$connectivity_layer == "IK100000000000"
  ]
  expect_identical(ik1_n, 1L)
  # Three distinct genus connectivity layers (IK1, IK2 sharing CCN; IK3 NA SMILES -> Other)
  # and four species-compound pairs (IK1 in Q11 and Q12, IK3 in Q11, IK2 in Q12)
  expect_identical(res$taxa_ethno_counted$compounds_count, 3L)
  expect_equal(sum(res$taxa_classes$values), 3)
  expect_true("Other-Other Other" %in% res$taxa_classes$ids)
  expect_equal(
    sum(res$taxa_classes_sub$values),
    sum(res$taxa_known_sub$compounds_count)
  )
  expect_equal(sum(res$taxa_classes_sub$values), 4)
})

test_that("resolve_exemplar_otts warns and falls back on HTTP >= 400 responses", {
  res_ex <- pkg_internal("resolve_exemplar_otts")
  spe_df <- data.frame(
    generic_epithet = c("GenA", "GenA"),
    taxon_id_ott = c("10", "20"),
    stringsAsFactors = FALSE
  )
  testthat::local_mocked_bindings(
    fetch_otl_induced_subtree = function(ids_int, timeout = 25L) {
      list(
        status_code = 500L,
        body = list(),
        ids_clean = ids_int,
        broken = c("10")
      )
    },
    .package = "EthnoBotaPhyWR"
  )
  log_env <- new.env(parent = emptyenv())
  log_env$msgs <- character(0L)
  ex_500 <- with_test_log_appender(
    function(lines) {
      log_env$msgs <- c(log_env$msgs, lines)
    },
    res_ex(spe_df)
  )
  expect_identical(ex_500$exemplar_ott_id, "10")
  expect_true(any(grepl("HTTP 500", log_env$msgs, fixed = TRUE)))
})
