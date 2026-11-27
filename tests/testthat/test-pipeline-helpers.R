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

  if (requireNamespace("ggtree", quietly = TRUE)) {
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
  }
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
    suppressWarnings(try(
      retry(max_retries = 3L, base_delay = 0),
      silent = TRUE
    ))
    state$calls
  }
  expect_identical(fail_with("HTTP error 400."), 1L)
  expect_identical(fail_with("HTTP 404 from https://x"), 1L)
  expect_identical(fail_with("HTTP error 503."), 3L)
  expect_identical(fail_with("HTTP error 429."), 3L)
  expect_identical(fail_with("Timeout was reached: Operation timed out"), 3L)
})
