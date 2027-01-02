test_that("ethnobotafever_tree produces species-level counts, superclass Hill diversity, and exports offline", {
  out_dir <- tempfile("pipeline_offline_")
  dir.create(out_dir, recursive = TRUE)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  cache_dir <- file.path(out_dir, "cache")
  itol_dir <- file.path(out_dir, "itol")

  mock_subtaxa <- data.frame(
    taxon = c(
      "Q10",
      "Q20",
      "Q30",
      "Q11",
      "Q12",
      "Q13",
      "Q21",
      "Q22",
      "Q31"
    ),
    taxon_name = c(
      "GenAlpha",
      "GenBeta",
      "GenGamma",
      "GenAlpha one",
      "GenAlpha two",
      "GenAlpha three",
      "GenBeta one",
      "GenBeta two",
      "GenGamma one"
    ),
    taxon_rank = c(
      "Q34740",
      "Q34740",
      "Q34740",
      "Q7432",
      "Q7432",
      "Q7432",
      "Q7432",
      "Q7432",
      "Q7432"
    ),
    stringsAsFactors = FALSE
  )

  mock_otts <- data.frame(
    taxon = mock_subtaxa$taxon,
    taxon_id_ott = c(
      "10",
      "20",
      "30",
      "11",
      "12",
      "13",
      "21",
      "22",
      "31"
    ),
    stringsAsFactors = FALSE
  )

  mock_compounds <- data.frame(
    compound = c("QC1", "QC2", "QC3", "QC4"),
    compound_smiles_canonical = c("CCO", "CCC", "CCN", "CC=O"),
    compound_inchikey = c(
      "IKONE-0000-01",
      "IKTWO-0000-01",
      "IKTHR-0000-01",
      "IKFOU-0000-01"
    ),
    taxon = c("Q11", "Q12", "Q21", "Q31"),
    stringsAsFactors = FALSE
  )
  # Give Q31 two distinct superclasses via two compounds in the same species
  mock_compounds <- rbind(
    mock_compounds,
    data.frame(
      compound = "QC5",
      compound_smiles_canonical = "CCCC",
      compound_inchikey = "IKFIV-0000-01",
      taxon = "Q31",
      stringsAsFactors = FALSE
    )
  )
  # Stereoisomer of QC1 (same connectivity layer IKONE) in another species of
  # the same genus: one connectivity layer at genus level
  mock_compounds <- rbind(
    mock_compounds,
    data.frame(
      compound = "QC6",
      compound_smiles_canonical = "CCO",
      compound_inchikey = "IKONE-1111-01",
      taxon = "Q12",
      stringsAsFactors = FALSE
    )
  )

  # A compound reported for a subspecies and one for a form count for the genus
  mock_subtaxa <- rbind(
    mock_subtaxa,
    data.frame(
      taxon = c("Q23", "Q24"),
      taxon_name = c("GenBeta one subsp. minor", "GenBeta two f. alba"),
      taxon_rank = c("Q68947", "Q279749"),
      stringsAsFactors = FALSE
    )
  )
  mock_otts <- rbind(
    mock_otts,
    data.frame(
      taxon = c("Q23", "Q24"),
      taxon_id_ott = c("23", "24"),
      stringsAsFactors = FALSE
    )
  )
  mock_compounds <- rbind(
    mock_compounds,
    data.frame(
      compound = c("QC7", "QC8"),
      compound_smiles_canonical = "CCN",
      compound_inchikey = c("IKSEV-0000-01", "IKEIG-0000-01"),
      taxon = c("Q23", "Q24"),
      stringsAsFactors = FALSE
    )
  )

  # A species without an OTT ID cannot be placed, but its compound counts for
  # the genus; a synonym sharing the OTT ID of a species is not a second species
  mock_subtaxa <- rbind(
    mock_subtaxa,
    data.frame(
      taxon = c("Q14", "Q25"),
      taxon_name = c("GenAlpha four", "GenBeta synonym"),
      taxon_rank = "Q7432",
      stringsAsFactors = FALSE
    )
  )
  mock_otts <- rbind(
    mock_otts,
    data.frame(taxon = "Q25", taxon_id_ott = "22", stringsAsFactors = FALSE)
  )
  mock_compounds <- rbind(
    mock_compounds,
    data.frame(
      compound = "QC9",
      compound_smiles_canonical = "CC=O",
      compound_inchikey = "IKNIN-0000-01",
      taxon = "Q14",
      stringsAsFactors = FALSE
    )
  )

  # The Q99 record carries GenBeta two's OTT ID under a different QID; use
  # records join on OTT ID at genus and species level alike
  mock_uses <- data.frame(
    taxon = c("Q11", "Q13", "Q21", "Q99"),
    taxon_id_ott = c("11", "13", "21", "22"),
    stringsAsFactors = FALSE
  )

  mock_lotus <- data.frame(
    compound = c("QC1", "QL1", "QL2"),
    compound_smiles_canonical = c("CCO", "c1ccccc1", "O"),
    compound_inchikey = c("IKONE-0000-01", "IKOUTA-0000-01", "IKOUTB-0000-01"),
    taxon = c("Q11", "Q999", "Q998"),
    stringsAsFactors = FALSE
  )

  seed_classes <- data.frame(
    query = c("CCO", "CCC", "CCN", "CC=O", "CCCC"),
    pathway = c("Terpenoids", "Terpenoids", "", "Terpenoids", "Terpenoids"),
    superclass = c(
      "Monoterpenoids",
      "Sesquiterpenoids",
      "",
      "Monoterpenoids",
      "Sesquiterpenoids"
    ),
    class = c("Iridoids", "Eudesmanes", "", "Iridoids", "Eudesmanes"),
    glycoside = c(FALSE, FALSE, FALSE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )

  testthat::local_mocked_bindings(
    taxon_name_to_qid = function(taxon_name) "Q1000",
    get_subtaxa_wd = function(taxon_qid) mock_subtaxa,
    get_ott_ids_wd = function(taxon_qid) mock_otts,
    get_compounds_wd = function(taxon_qid) mock_compounds,
    get_uses_wd = function(taxon_qid) mock_uses,
    get_all_compounds_wd = function() mock_lotus,
    fetch_otl_induced_subtree = function(ids_int, timeout = 30L) {
      list(ids_clean = ids_int, broken = character())
    },
    get_trees_cached = function(
      ott_ids,
      df_counted,
      taxon_name,
      cache_dir,
      ...
    ) {
      tips <- df_counted$taxon_name
      tr <- ape::stree(length(tips), type = "star")
      tr$tip.label <- tips
      tr$tip_id_ott <- df_counted$taxon_id_ott
      tr$edge.length <- rep(1, nrow(tr$edge))
      list(
        taxa_not_in_tree = make_orphan_df(df_counted),
        tree_taxa_full = tr,
        tree_taxa_phyto = tr
      )
    },
    .package = "EthnoBotaPhyWR"
  )

  existing_assets <- file.path(out_dir, "full_files")
  dir.create(existing_assets)
  writeLines("another export", file.path(existing_assets, "original.txt"))
  res <- EthnoBotaPhyWR::ethnobotafever_tree(
    taxon_name = "Testaceae",
    n_multiple_genera = 1,
    n_ethnobotanical_count_min = 1,
    n_compounds_count_min = 1,
    example_family_names = NULL,
    path_molecules = NULL,
    path_classes = seed_classes,
    path_ethnobotanical = NULL,
    export_tree_full = file.path(out_dir, "full.svg"),
    export_tree_phyto = file.path(out_dir, "phyto.svg"),
    export_tree_phyto_sub = file.path(out_dir, "phyto_sub.svg"),
    export_table_classified = file.path(out_dir, "classified.tsv"),
    export_table_counts = file.path(out_dir, "counts.tsv"),
    export_table_counts_sub = file.path(out_dir, "counts_sub.tsv"),
    local_cache = cache_dir,
    log_dir = out_dir
  )

  sub_df <- res$df_taxa_known_sub
  expect_true(all(sub_df$species_count == 1L))
  expect_identical(
    sub_df$ethnobotanical_count[sub_df$taxon_name == "GenAlpha one"],
    1L
  )
  expect_identical(
    sub_df$ethnobotanical_count[sub_df$taxon_name == "GenAlpha two"],
    0L
  )
  expect_identical(
    sub_df$ethnobotanical_count[sub_df$taxon_name == "GenGamma one"],
    0L
  )

  cnt_df <- res$df_taxa_ethno_counted
  expect_identical(
    cnt_df$ethnobotanical_count[cnt_df$taxon_name == "GenBeta"],
    2L
  )
  expect_identical(
    cnt_df$species_count[cnt_df$taxon_name == "GenBeta"],
    2L
  )
  # GenAlpha: QC1, QC2, QC6, QC9 are four compounds but three connectivity
  # layers
  expect_identical(
    cnt_df$compounds_count[cnt_df$taxon_name == "GenAlpha"],
    3L
  )
  expect_identical(
    cnt_df$compounds_count[cnt_df$taxon_name == "GenBeta"],
    3L
  )
  # Genus multibar sums must match connectivity-deduplicated compounds_count
  gen_mb <- readLines(
    file.path(itol_dir, "Testaceae_full_genera_itol_compounds_multibar.txt")
  )
  alpha_mb <- gen_mb[startsWith(gen_mb, "GenAlpha\t")]
  alpha_vals <- as.numeric(strsplit(alpha_mb, "\t")[[1L]][-1L])
  expect_equal(sum(alpha_vals), 3)
  beta_mb <- gen_mb[startsWith(gen_mb, "GenBeta\t")]
  beta_vals <- as.numeric(strsplit(beta_mb, "\t")[[1L]][-1L])
  expect_equal(sum(beta_vals), 3)
  # counts_sub.tsv orders by genus, -compounds_count, then taxon_name
  sub_tsv <- data.table::fread(file.path(out_dir, "counts_sub.tsv"))
  alpha_sub <- sub_tsv[startsWith(sub_tsv$taxon_name, "GenAlpha "), ]
  expect_identical(
    alpha_sub$taxon_name,
    alpha_sub$taxon_name[order(
      -alpha_sub$compounds_count,
      alpha_sub$taxon_name
    )]
  )
  # Explicit tie-break test on equal compounds_count in export_pipeline_tables()
  tie_cls <- tempfile(fileext = ".tsv")
  tie_cnt <- tempfile(fileext = ".tsv")
  tie_out <- tempfile(fileext = ".tsv")
  on.exit(unlink(c(tie_cls, tie_cnt, tie_out)), add = TRUE)
  pkg_internal("export_pipeline_tables")(
    taxa_wd = data.frame(
      taxon = character(0),
      taxon_rank = character(0),
      stringsAsFactors = FALSE
    ),
    taxa_compounds = data.frame(
      taxon = character(0),
      compound_smiles_canonical = character(0),
      stringsAsFactors = FALSE
    ),
    classes = data.frame(query = character(0), stringsAsFactors = FALSE),
    taxa_ethno_counted = data.frame(
      taxon_name = character(0),
      stringsAsFactors = FALSE
    ),
    taxa_known_sub = data.frame(
      taxon_name = c("GenA zeta", "GenA alpha", "GenA middle"),
      compounds_count = c(2L, 2L, 2L),
      stringsAsFactors = FALSE
    ),
    export_table_classified = tie_cls,
    export_table_counts = tie_cnt,
    export_table_counts_sub = tie_out
  )
  expect_identical(
    data.table::fread(tie_out)$taxon_name,
    c("GenA alpha", "GenA middle", "GenA zeta")
  )
  # GenBeta had only a blank/unclassified compound (""): no class distribution,
  # so diversity is undefined rather than the one-superclass value H = 0
  expect_true(is.na(cnt_df$shannon_diversity[cnt_df$taxon_name == "GenBeta"]))
  expect_true(is.na(cnt_df$hill_q1[cnt_df$taxon_name == "GenBeta"]))
  # GenGamma had 1:1 Monoterpenoids + Sesquiterpenoids -> log(2), Hill q1 = 2
  expect_equal(
    cnt_df$shannon_diversity[cnt_df$taxon_name == "GenGamma"],
    round(log(2), 4),
    tolerance = 1e-4
  )
  expect_equal(
    cnt_df$hill_q1[cnt_df$taxon_name == "GenGamma"],
    2,
    tolerance = 1e-4
  )

  # Non-medicinal species with compounds must appear in species multibar iTOL
  mb_file <- file.path(
    itol_dir,
    "Testaceae_phyto_species_itol_compounds_multibar.txt"
  )
  expect_true(file.exists(mb_file))
  mb_lines <- readLines(mb_file)
  expect_true(any(startsWith(mb_lines, "GenAlpha_two\t")))
  expect_true(any(startsWith(mb_lines, "GenGamma_one\t")))

  # Gradient values are log10(1 + n); the label must say so
  eb_lines <- readLines(
    file.path(itol_dir, "Testaceae_phyto_species_itol_ethnobotany.txt")
  )
  expect_true("DATASET_LABEL\tlog10(1 + ethnobotanical species)" %in% eb_lines)
  expect_true("GenAlpha_one\t0.3010" %in% eb_lines)

  expect_true(file.exists(file.path(out_dir, "full.svg")))
  expect_true(file.exists(file.path(out_dir, "full.pdf")))
  expect_gt(file.info(file.path(out_dir, "full.pdf"))$size, 0)
  if (
    requireNamespace("ggiraph", quietly = TRUE) &&
      requireNamespace("htmlwidgets", quietly = TRUE)
  ) {
    expect_true(file.exists(file.path(existing_assets, "original.txt")))
    expect_true(file.exists(file.path(out_dir, "full.html")))
    expect_gt(file.info(file.path(out_dir, "full.html"))$size, 0)
  }
  expect_true(file.exists(file.path(out_dir, "counts.tsv")))
  expect_true(file.exists(file.path(out_dir, "counts_sub.tsv")))
  expect_true(file.exists(res$log_file))
})

test_that("ethnobotafever_tree logs Fisher 2x2 enrichment, example families, local merges, and hot clades", {
  out_dir <- tempfile("pipeline_hot_")
  dir.create(out_dir, recursive = TRUE)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  # Pre-existing log file exercises overwrite removal branch
  writeLines("stale log", file.path(out_dir, "Testaceae_log.txt"))
  cache_dir <- file.path(out_dir, "cache")

  # 8 genera: G1-G4 in one clade (all ethno-rich) vs G5-G8 (0 ethno)
  # 2x2 table: both (G1,G2), ethno-only (G3,G4), cpd-only (G5,G6), neither (G7,G8)
  gen_names <- sprintf("Gen%d", 1:8)
  gen_qids <- sprintf("Q%d0", 1:8)
  gen_otts <- sprintf("%d0", 1:8)

  sp_rows <- do.call(
    rbind,
    lapply(1:8, function(g) {
      data.frame(
        taxon = sprintf("Q%d%d", g, 1:4),
        taxon_name = sprintf("Gen%d sp%d", g, 1:4),
        taxon_rank = "Q7432",
        stringsAsFactors = FALSE
      )
    })
  )
  mock_subtaxa <- rbind(
    data.frame(
      taxon = gen_qids,
      taxon_name = gen_names,
      taxon_rank = "Q34740",
      stringsAsFactors = FALSE
    ),
    sp_rows
  )
  mock_otts <- data.frame(
    taxon = mock_subtaxa$taxon,
    taxon_id_ott = c(gen_otts, sprintf("%d%d", rep(1:8, each = 4L), 1:4)),
    stringsAsFactors = FALSE
  )

  # Wikidata compounds for G1, G5; local molecules add G2, G6
  mock_compounds_wd <- data.frame(
    compound = c("QC1", "QC5"),
    compound_smiles_canonical = c("CCO", "CCC"),
    compound_inchikey = c("IKONE-0000-01", "IKFIV-0000-01"),
    taxon = c("Q11", "Q51"),
    stringsAsFactors = FALSE
  )
  local_molecules <- data.frame(
    compound = c("QC1", "QC2", "QC6"),
    compound_smiles_canonical = c("CCO", "CCN", "CC=O"),
    compound_inchikey = c("IKONE-0000-01", "IKTWO-0000-01", "IKSIX-0000-01"),
    taxon = c("Q11", "Q21", "Q61"),
    stringsAsFactors = FALSE
  )

  # Wikidata uses for G1, G3; local uses add G2, G4 across all 4 species each
  use_idx_wd <- c(11:14, 31:34)
  mock_uses_wd <- data.frame(
    taxon = paste0("Q", use_idx_wd),
    taxon_id_ott = as.character(use_idx_wd),
    stringsAsFactors = FALSE
  )
  use_idx_loc <- c(11, 21:24, 41:44)
  local_ethno <- data.frame(
    taxon = paste0("Q", use_idx_loc),
    taxon_id_ott = as.character(use_idx_loc),
    stringsAsFactors = FALSE
  )

  mock_lotus <- data.frame(
    compound = c("QC1", "QL1"),
    compound_smiles_canonical = c("CCO", "c1ccccc1"),
    compound_inchikey = c("IKONE-0000-01", "IKOUT-0000-01"),
    taxon = c("Q11", "Q999"),
    stringsAsFactors = FALSE
  )
  seed_classes <- data.frame(
    query = c("CCO", "CCC", "CCN", "CC=O"),
    pathway = c("Terpenoids", "Terpenoids", "Alkaloids", "Terpenoids"),
    superclass = c(
      "Monoterpenoids",
      "Sesquiterpenoids",
      "Indoles",
      "Diterpenoids"
    ),
    class = c("Iridoids", "Eudesmanes", "Simple", "Abietanes"),
    glycoside = c(FALSE, FALSE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )

  tr_gen_struct <- ape::read.tree(
    text = paste0(
      "(((Gen1:1,Gen2:1):1,(Gen3:1,Gen4:1):1):1,",
      "((Gen5:1,Gen6:1):1,(Gen7:1,Gen8:1):1):1);"
    )
  )
  tr_phyto_struct <- ape::keep.tip(tr_gen_struct, sprintf("Gen%d", 1:6))

  export_state <- new.env(parent = emptyenv())
  export_state$calls <- 0L

  testthat::local_mocked_bindings(
    taxon_name_to_qid = function(taxon_name) {
      if (identical(taxon_name, "Fabaceae")) "Q44448" else "Q1000"
    },
    get_subtaxa_wd = function(taxon_qid) {
      if (identical(taxon_qid, "Q44448")) {
        mock_subtaxa[1:4, , drop = FALSE]
      } else {
        mock_subtaxa
      }
    },
    get_ott_ids_wd = function(taxon_qid) mock_otts,
    get_compounds_wd = function(taxon_qid) {
      if (identical(taxon_qid, "Q44448")) {
        mock_compounds_wd[1L, , drop = FALSE]
      } else {
        mock_compounds_wd
      }
    },
    get_uses_wd = function(taxon_qid) mock_uses_wd,
    get_all_compounds_wd = function() mock_lotus,
    fetch_otl_induced_subtree = function(ids_int, timeout = 30L) {
      list(ids_clean = ids_int, broken = character())
    },
    get_trees_cached = function(
      ott_ids,
      df_counted,
      taxon_name,
      cache_dir,
      ...
    ) {
      if (nrow(df_counted) == 8L) {
        tr_gen_struct$tip_id_ott <- df_counted$taxon_id_ott[
          match(tr_gen_struct$tip.label, df_counted$taxon_name)
        ]
        tr_phyto_struct$tip_id_ott <- df_counted$taxon_id_ott[
          match(tr_phyto_struct$tip.label, df_counted$taxon_name)
        ]
        list(
          taxa_not_in_tree = make_orphan_df(df_counted),
          tree_taxa_full = tr_gen_struct,
          tree_taxa_phyto = tr_phyto_struct
        )
      } else {
        tips <- df_counted$taxon_name
        tr_s <- ape::stree(length(tips), type = "star")
        tr_s$tip.label <- tips
        tr_s$tip_id_ott <- df_counted$taxon_id_ott
        tr_s$edge.length <- rep(1, nrow(tr_s$edge))
        list(
          taxa_not_in_tree = make_orphan_df(df_counted),
          tree_taxa_full = tr_s,
          tree_taxa_phyto = tr_s
        )
      }
    },
    export_tree_bundle = function(
      plot_obj,
      girafe_obj,
      layout_cfg,
      file_path,
      title = "Phylogenetic Tree"
    ) {
      export_state$calls <- export_state$calls + 1L
      invisible(file_path)
    },
    .package = "EthnoBotaPhyWR"
  )

  res <- EthnoBotaPhyWR::ethnobotafever_tree(
    taxon_name = "Testaceae",
    n_multiple_genera = 1,
    n_ethnobotanical_count_min = 1,
    n_compounds_count_min = 1,
    example_family_names = c("Fabaceae"),
    path_molecules = local_molecules,
    path_classes = seed_classes,
    path_ethnobotanical = local_ethno,
    export_tree_full = file.path(out_dir, "full.svg"),
    export_tree_phyto = file.path(out_dir, "phyto.svg"),
    export_tree_phyto_sub = file.path(out_dir, "phyto_sub.svg"),
    export_table_classified = file.path(out_dir, "classified.tsv"),
    export_table_counts = file.path(out_dir, "counts.tsv"),
    export_table_counts_sub = file.path(out_dir, "counts_sub.tsv"),
    local_cache = cache_dir,
    log_dir = out_dir
  )

  expect_identical(export_state$calls, 4L)
  log_lines <- readLines(res$log_file)
  expect_true(any(grepl("Fisher's exact test", log_lines, fixed = TRUE)))
  expect_true(any(grepl("Blomberg's K", log_lines, fixed = TRUE)))
  expect_true(any(grepl("Fabaceae", log_lines, fixed = TRUE)))
  expect_true(any(grepl("reported locally", log_lines, fixed = TRUE)))
  expect_gte(
    sum(
      !res$plots_gen$tree_data_phyto$is_tip &
        res$plots_gen$tree_data_phyto$is_hot_node,
      na.rm = TRUE
    ),
    1L
  )
})

test_that("ethnobotafever_tree restores a custom function logger appender on exit", {
  out_dir <- tempfile("appender_restore_")
  dir.create(out_dir, recursive = TRUE)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  custom_app <- function(lines) invisible(NULL)
  testthat::local_mocked_bindings(
    taxon_name_to_qid = function(taxon_name) stop("stop after logger setup"),
    .package = "EthnoBotaPhyWR"
  )

  with_test_log_appender(custom_app, {
    expect_error(
      EthnoBotaPhyWR::ethnobotafever_tree(
        taxon_name = "Testaceae",
        n_multiple_genera = 1,
        n_ethnobotanical_count_min = 1,
        n_compounds_count_min = 1,
        example_family_names = NULL,
        export_tree_full = file.path(out_dir, "full.svg"),
        export_tree_phyto = file.path(out_dir, "phyto.svg"),
        export_tree_phyto_sub = file.path(out_dir, "phyto_sub.svg"),
        export_table_classified = file.path(out_dir, "classified.tsv"),
        export_table_counts = file.path(out_dir, "counts.tsv"),
        export_table_counts_sub = file.path(out_dir, "counts_sub.tsv"),
        local_cache = out_dir,
        log_dir = out_dir
      ),
      "stop after logger setup"
    )
    expect_identical(logger::log_appender(), custom_app)
  })
})

test_that("ethnobotafever_tree validates taxon_name and numeric arguments", {
  call_tree <- function(taxon_name, n_multiple_genera) {
    EthnoBotaPhyWR::ethnobotafever_tree(
      taxon_name = taxon_name,
      n_multiple_genera = n_multiple_genera,
      n_ethnobotanical_count_min = 0,
      n_compounds_count_min = 0,
      example_family_names = NULL,
      path_molecules = NULL,
      path_classes = NULL,
      path_ethnobotanical = NULL,
      export_tree_full = NULL,
      export_tree_phyto = NULL,
      export_tree_phyto_sub = NULL,
      export_table_classified = NULL,
      export_table_counts = NULL,
      export_table_counts_sub = NULL,
      local_cache = NULL,
      log_dir = NULL
    )
  }
  expect_error(call_tree("Orchidaceae", -1), "non-negative")
  expect_error(call_tree("", 1), "taxon_name")
  expect_error(call_tree(NA_character_, 1), "taxon_name")
})

test_that("a partial iTOL copy leaves the original export intact", {
  script <- system.file(
    "scripts",
    "ethnobotafever_tree.R",
    package = "EthnoBotaPhyWR",
    mustWork = TRUE
  )
  root <- tempfile()
  src <- file.path(root, "data-raw", "itol")
  dir.create(src, recursive = TRUE)
  old <- setwd(root)
  on.exit({
    setwd(old)
    unlink(root, recursive = TRUE)
  })
  writeLines("tree", file.path(src, "a.tre"))
  writeLines("data", file.path(src, "b.txt"))
  env <- new.env()
  env$ethnobotafever_tree <- function(...) NULL
  env$file.copy <- function(...) c(TRUE, FALSE)
  expect_error(sys.source(script, envir = env), "Could not copy .*b.txt")
  expect_identical(list.files(src), c("a.tre", "b.txt"))
})
