#' @title Ethnobota fever
#'
#' @description
#' Collects and plots ethnobotanical and phytochemical data for a given taxon.
#' This function performs data retrieval, merging, and logging, and produces
#' summary statistics and outputs for downstream analysis and visualization.
#'
#' @include calculate_branches_values.R
#' @include get_npclassifier_taxonomy.R
#' @include get_results_wd.R
#' @include get_trees.R
#' @include get_trees_cache.R
#' @include normalize_ott_ids.R
#' @include pipeline_exports.R
#' @include pipeline_inputs.R
#' @include pipeline_metrics.R
#' @include plot_trees.R
#'
#' @param taxon_name Character. Name of the taxon of interest.
#' @param n_multiple_genera Integer. Minimum number of genera for filtering.
#' @param n_ethnobotanical_count_min Integer. Minimum ethnobotanical count for
#' filtering.
#' @param n_compounds_count_min Integer. Minimum compound count for filtering.
#' @param example_family_names Character vector. Example family names for
#' comparison.
#' @param path_molecules Character, data.frame, or NULL. Local molecules file or
#' table.
#' @param path_classes Character, data.frame, or NULL. Local classes file or
#' seed data. When a file path is provided and uncached SMILES are classified,
#' the updated lookup table is written back to this file.
#' @param path_ethnobotanical Character, data.frame, or NULL. Local
#' ethnobotanical file or table.
#' @param export_tree_full Character. Figure path (e.g. `.svg`) for the full
#' genus tree; `.pdf` and `.html` versions are written next to it.
#' @param export_tree_phyto Character. Figure path for the genus tree
#' restricted to taxa with compounds or uses; `.pdf` and `.html` versions are
#' written next to it.
#' @param export_tree_phyto_sub Character. Figure path for the species-level
#' tree; `.pdf` and `.html` versions are written next to it.
#' @param export_table_classified Character. Path for the classified compounds
#' export.
#' @param export_table_counts Character. Path for the genus-level summary table
#' export.
#' @param export_table_counts_sub Character. Path for the filtered species-level
#' counts export.
#' @param local_cache Character or NULL. Directory holding `.rda` tree caches;
#' `NULL` uses `data` in the working directory.
#' @param log_dir Character. Directory for log files.
#'
#' @return A list containing the rendered plots, interactive widgets, exported
#' tables (`df_taxa_full`, `df_taxa_ethno_counted`, `df_taxa_known_sub`), and
#' the log-file path (`log_file`).
#'
#' @details
#' Executes the full analysis pipeline:
#' - Counts compounds (`compounds_count`) as distinct InChIKey connectivity
#'   layers, for genera over the genus and its species and varieties, so
#'   stereoisomers reported in different species count once.
#' - Resolves Open Tree of Life synthetic subtrees in a single batch query,
#'   substituting exemplar species OTT IDs (`exemplar_ott_id`) for paraphyletic
#'   genera and matching tips by `_ott<ID>` suffix.
#' - Computes genus-level NPClassifier superclass Shannon entropy
#'   (`shannon_diversity`) and Hill numbers (`hill_q1`), Empirical Bayes
#'   Beta-Binomial shrunken ethnobotanical rates (`ethnobotanical_rate_eb`),
#'   and log-log OLS compound residuals adjusted for species richness
#'   (`compounds_residual`).
#' - Tests family-wide chemotaxonomic scaffold enrichment against LOTUS
#'   (hypergeometric test with Benjamini-Hochberg FDR and Haldane-Anscombe
#'   `log2` odds ratio) and ethnobotanical-phytochemical association across
#'   genera (Fisher's exact test).
#' - Computes Grafen branch lengths, Felsenstein pruning ML ancestral states,
#'   Blomberg's `K` phylogenetic signal, and species-weighted hypergeometric
#'   clade enrichment (`is_hot_node`).
#'
#' @section EDAM:
#' - Topics:
#'   - `http://edamontology.org/topic_0780` (Plant biology)
#'   - `http://edamontology.org/topic_0154` (Small molecules)
#'   - `http://edamontology.org/topic_2258` (Cheminformatics)
#'   - `http://edamontology.org/topic_3293` (Phylogenetics)
#'   - `http://edamontology.org/topic_0637` (Taxonomy)
#' - Operations:
#'   - `http://edamontology.org/operation_0224` (Query and retrieval)
#'   - `http://edamontology.org/operation_2422` (Data retrieval)
#'   - `http://edamontology.org/operation_2990` (Classification)
#'   - `http://edamontology.org/operation_0324` (Phylogenetic analysis)
#'   - `http://edamontology.org/operation_0567`
#'     (Phylogenetic tree visualisation)
#' - Data:
#'   - `http://edamontology.org/data_0872` (Phylogenetic tree)
#'   - `http://edamontology.org/data_3272` (Species tree)
#'   - `http://edamontology.org/data_1463` (Small molecule structure)
#'   - `http://edamontology.org/data_2301` (SMILES string)
#'   - `http://edamontology.org/data_1086` (Compound identifier)
#'   - `http://edamontology.org/data_1868` (Taxon)
#'   - `http://edamontology.org/data_1872` (Taxonomic classification)
#' - Formats:
#'   - `http://edamontology.org/format_1196` (SMILES)
#'   - `http://edamontology.org/format_1199` (InChIKey)
#'   - `http://edamontology.org/format_3475` (TSV)
#'   - `http://edamontology.org/format_3508` (PDF)
#'   - `http://edamontology.org/format_3604` (SVG)
#'
#' @export
#'
#' @examples
#' NULL
ethnobotafever_tree <- function(
  taxon_name,
  n_multiple_genera,
  n_ethnobotanical_count_min,
  n_compounds_count_min,
  example_family_names,
  path_molecules,
  path_classes,
  path_ethnobotanical,
  export_tree_full,
  export_tree_phyto,
  export_tree_phyto_sub,
  export_table_classified,
  export_table_counts,
  export_table_counts_sub,
  local_cache,
  log_dir
) {
  example_family_names <- validate_pipeline_args(
    taxon_name = taxon_name,
    n_multiple_genera = n_multiple_genera,
    n_ethnobotanical_count_min = n_ethnobotanical_count_min,
    n_compounds_count_min = n_compounds_count_min,
    example_family_names = example_family_names,
    export_tree_full = export_tree_full,
    export_tree_phyto = export_tree_phyto,
    export_tree_phyto_sub = export_tree_phyto_sub,
    export_table_classified = export_table_classified,
    export_table_counts = export_table_counts,
    export_table_counts_sub = export_table_counts_sub,
    local_cache = local_cache,
    log_dir = log_dir
  )

  dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  log_file <- file.path(log_dir, paste0(taxon_name, "_log.txt"))
  if (file.exists(log_file)) {
    file.remove(log_file)
  }
  previous_appender <- logger::log_appender()
  logger::log_appender(appender = logger::appender_tee(file = log_file))
  on.exit(
    logger::log_appender(
      appender = if (is.function(previous_appender)) {
        previous_appender
      } else {
        get(
          as.character(previous_appender),
          mode = "function",
          envir = asNamespace("logger")
        )
      }
    ),
    add = TRUE
  )

  taxon_qid <- resolve_single_taxon_qid(taxon_name)
  example_family_qids <- lapply(example_family_names, resolve_single_taxon_qid)
  taxa_wd <- get_subtaxa_wd(taxon_qid)
  example_family_taxa_wd <- lapply(example_family_qids, get_subtaxa_wd)

  table_ethnobotanical_wd <- taxon_qid |>
    get_uses_wd() |>
    tidytable::distinct(taxon, taxon_id_ott) |>
    tidytable::mutate(
      taxon_id_ott = normalize_ott_ids(taxon_id_ott),
      ethnobotanical = TRUE
    )
  log_unique_taxa(
    table_ethnobotanical_wd,
    taxon_name,
    "subtaxa with ethnobotanical use reported on Wikidata"
  )

  table_ethnobotanical_local <- resolve_input_table(
    path_ethnobotanical,
    "path_ethnobotanical"
  )
  if (!is.null(table_ethnobotanical_local)) {
    table_ethnobotanical_local$taxon_id_ott <- normalize_ott_ids(
      table_ethnobotanical_local$taxon_id_ott
    )
    table_ethnobotanical_local$ethnobotanical <- TRUE
    table_ethnobotanical_local <- tidytable::distinct(
      table_ethnobotanical_local
    )
  }
  table_ethnobotanical <- merge_local_with_wd(
    table_ethnobotanical_local,
    table_ethnobotanical_wd,
    taxon_name,
    "subtaxa with ethnobotanical use reported locally",
    "subtaxa with ethnobotanical use reported in total"
  )

  logger::log_info(
    "We found ",
    nrow(taxa_wd),
    " ",
    taxon_name,
    " subtaxa in Wikidata"
  )
  taxa_gen <- taxa_wd |>
    tidytable::filter(taxon_rank == "Q34740") |>
    tidytable::distinct(taxon, taxon_name)
  logger::log_info("... ", nrow(taxa_gen), " unique genera")
  taxa_spe <- extract_subrank(taxa_wd, "Q7432")
  logger::log_info("... ", nrow(taxa_spe), " unique species")
  taxa_var <- extract_subrank(taxa_wd, "Q767728")
  logger::log_info("... and ", nrow(taxa_var), " unique varieties")

  for (fam_name in names(example_family_taxa_wd)) {
    logger::log_info(
      "In comparison, ",
      fam_name,
      " had ",
      nrow(example_family_taxa_wd[[fam_name]]),
      " subtaxa in Wikidata"
    )
  }

  taxa_ott_wd <- get_ott_ids_wd(taxon_qid)
  logger::log_info(
    "We found ",
    nrow(taxa_ott_wd),
    " ",
    taxon_name,
    " subtaxa with an Open Tree of Life ID in Wikidata"
  )
  taxa_gen_ott <- join_ott_ids(taxa_gen, taxa_ott_wd, "taxon_name")
  logger::log_info("... ", nrow(taxa_gen_ott), " unique genera")
  taxa_spe_ott <- join_ott_ids(taxa_spe, taxa_ott_wd, "taxon")
  logger::log_info("... ", nrow(taxa_spe_ott), " unique species")
  taxa_var_ott <- join_ott_ids(taxa_var, taxa_ott_wd, "taxon")
  logger::log_info("... ", nrow(taxa_var_ott), " unique varieties")

  example_family_compounds_wd <- lapply(example_family_qids, get_compounds_wd)
  taxa_compounds_wd <- get_compounds_wd(taxon_qid)
  log_unique_taxa(
    taxa_compounds_wd,
    taxon_name,
    "subtaxa with at least one chemical compound reported in Wikidata"
  )
  taxa_compounds_local <- resolve_input_table(
    path_molecules,
    "path_molecules"
  )
  if (!is.null(taxa_compounds_local)) {
    taxa_compounds_local <- tidytable::distinct(
      taxa_compounds_local,
      compound,
      compound_smiles_canonical,
      compound_inchikey,
      taxon
    )
  }
  taxa_compounds_tot <- merge_local_with_wd(
    taxa_compounds_local,
    taxa_compounds_wd,
    taxon_name,
    "subtaxa with at least one chemical compound reported locally",
    "subtaxa with chemical compounds reported in total"
  )

  logger::log_info(
    "... ",
    taxa_compounds_tot |>
      tidytable::distinct(taxon, compound_inchikey) |>
      nrow(),
    " unique chemical compound-taxon pairs"
  )
  logger::log_info(
    "... ",
    taxa_compounds_tot |>
      tidytable::distinct(compound_inchikey) |>
      nrow(),
    " unique chemical compounds"
  )

  taxa_compounds <- collapse_to_connectivity(taxa_compounds_tot)
  example_family_taxa_compounds <- lapply(
    example_family_compounds_wd,
    collapse_to_connectivity
  )

  n_connectivities <- taxa_compounds |>
    tidytable::distinct(connectivity_layer) |>
    nrow()
  logger::log_info("... ", n_connectivities, " unique connectivities")

  for (fam_name in names(example_family_taxa_compounds)) {
    logger::log_info(
      "In comparison, ",
      fam_name,
      " had ",
      example_family_taxa_compounds[[fam_name]] |>
        tidytable::distinct(connectivity_layer) |>
        nrow(),
      " unique connectivities"
    )
  }

  lotus_compounds <- get_lotus_wd() |>
    collapse_to_connectivity()
  logger::log_info(
    "And ",
    lotus_compounds |> tidytable::distinct(connectivity_layer) |> nrow(),
    " unique connectivities were found among all taxa in Wikidata"
  )
  logger::log_info(
    "Among the ",
    n_connectivities,
    " unique connectivities found in ",
    taxon_name,
    " ..."
  )
  taxa_compounds_specific <- taxa_compounds |>
    tidytable::anti_join(
      lotus_compounds |>
        tidytable::anti_join(
          taxa_compounds,
          by = c("taxon" = "taxon")
        ),
      by = c("connectivity_layer" = "connectivity_layer")
    )
  logger::log_info(
    "... ",
    taxa_compounds_specific |>
      tidytable::distinct(connectivity_layer) |>
      nrow(),
    " were specific to the family ..."
  )

  taxa_compounds_specific_genus <- map_compounds_to_genera(
    taxa_compounds_specific,
    taxa_gen,
    taxa_spe,
    taxa_var
  ) |>
    tidytable::distinct(connectivity_layer, generic_epithet) |>
    tidytable::group_by(connectivity_layer) |>
    tidytable::count(sort = TRUE)
  logger::log_info(
    "... ... of which ",
    taxa_compounds_specific_genus |>
      tidytable::filter(n == 1L) |>
      nrow(),
    " were specific to a genus within the family"
  )
  logger::log_info(
    "... ... of which ",
    taxa_compounds_specific_genus |>
      tidytable::filter(n > 1L) |>
      nrow(),
    " were found in multiple genera within the family"
  )
  widespread_connectivities <- taxa_compounds_specific_genus |>
    tidytable::filter(n >= n_multiple_genera) |>
    tidytable::pull(connectivity_layer)
  logger::log_info(
    "... ... of which ",
    length(widespread_connectivities),
    " were found in at least ",
    n_multiple_genera,
    " genera within the family"
  )
  logger::log_info(
    "... ... ... these were ",
    paste0(widespread_connectivities, collapse = ", ")
  )

  lotus_outside <- lotus_compounds |>
    tidytable::anti_join(taxa_compounds, by = c("taxon" = "taxon"))
  conn_genera <- map_compounds_to_genera(
    taxa_compounds,
    taxa_gen,
    taxa_spe,
    taxa_var
  ) |>
    tidytable::summarize(
      n_genera = tidytable::n_distinct(generic_epithet),
      .by = connectivity_layer
    )
  conn_enrichment <- connectivity_enrichment(taxa_compounds, lotus_outside) |>
    tidytable::inner_join(conn_genera, by = "connectivity_layer") |>
    tidytable::arrange(-n_genera, -log2_or)
  enriched_widespread <- conn_enrichment |>
    tidytable::filter(
      n_genera >= n_multiple_genera & q_val < 0.05 & log2_or > 2
    )
  logger::log_info(
    "... Using hypergeometric enrichment (FDR q < 0.05, log2 OR > 2) vs LOTUS, ",
    nrow(enriched_widespread),
    " widespread connectivities (>= ",
    n_multiple_genera,
    " genera) were statistically enriched chemotaxonomic markers: ",
    paste0(enriched_widespread$connectivity_layer, collapse = ", ")
  )

  genus_agg <- aggregate_genus_counts(
    taxa_gen_ott,
    taxa_spe_ott,
    taxa_var_ott,
    taxa_compounds,
    table_ethnobotanical
  )
  taxa_gen_ott_cpd <- genus_agg$taxa_gen_ott_cpd
  taxa_spe_ott_cpd <- genus_agg$taxa_spe_ott_cpd
  taxa_var_ott_cpd <- genus_agg$taxa_var_ott_cpd
  taxa_ethno_counted <- genus_agg$taxa_ethno_counted

  count_distinct_genera <- function(df) {
    df |>
      tidytable::distinct(taxon_name, taxon, taxon_id_ott) |>
      nrow()
  }
  logger::log_info(
    "Among the ",
    count_distinct_genera(taxa_ethno_counted),
    " ",
    taxon_name,
    " genera and their subtaxa with an Open Tree of Life ID in Wikidata ..."
  )
  logger::log_info(
    "... ",
    count_distinct_genera(
      tidytable::filter(taxa_ethno_counted, ethnobotanical_count >= 1L)
    ),
    " had an ethnobotanical use reported"
  )
  logger::log_info(
    "... ",
    count_distinct_genera(
      tidytable::filter(taxa_ethno_counted, compounds_count >= 1L)
    ),
    " had at least one chemical compound reported in Wikidata"
  )
  logger::log_info(
    "... ",
    count_distinct_genera(
      tidytable::filter(
        taxa_ethno_counted,
        ethnobotanical_count >= 1L & compounds_count >= 1L
      )
    ),
    " had both"
  )

  tab_2x2 <- table(
    has_ethno = taxa_ethno_counted$ethnobotanical_count >= 1L,
    has_cpd = taxa_ethno_counted$compounds_count >= 1L
  )
  if (all(dim(tab_2x2) == c(2L, 2L))) {
    ft_res <- stats::fisher.test(tab_2x2)
    logger::log_info(
      sprintf(
        paste0(
          "... Fisher's exact test for ethnobotanical-phytochemical ",
          "enrichment across genera: OR = %.2f (95%% CI [%.2f, %.2f], p = %.3g)"
        ),
        unname(ft_res$estimate),
        ft_res$conf.int[1L],
        ft_res$conf.int[2L],
        ft_res$p.value
      )
    )
  }

  sub_agg <- aggregate_species_subset(
    taxa_ethno_counted = taxa_ethno_counted,
    taxa_spe_ott_cpd = taxa_spe_ott_cpd,
    table_ethnobotanical = table_ethnobotanical,
    taxa_wd = taxa_wd,
    n_ethnobotanical_count_min = n_ethnobotanical_count_min,
    n_compounds_count_min = n_compounds_count_min
  )
  taxa_known <- sub_agg$taxa_known
  taxa_known_sub <- sub_agg$taxa_known_sub

  logger::log_info(
    "... ",
    taxa_known |>
      tidytable::distinct(taxon_name) |>
      tidytable::arrange(taxon_name) |>
      tidytable::pull() |>
      paste(collapse = ", "),
    " had at least ",
    n_ethnobotanical_count_min,
    " ethnobotanical uses or ",
    n_compounds_count_min,
    " compounds reported"
  )
  logger::log_info(
    "... ... they encompass ",
    taxa_known |>
      tidytable::distinct(taxon_id_ott.y) |>
      nrow(),
    " species"
  )
  logger::log_info(
    "... ... ... of which ",
    taxa_known_sub |>
      tidytable::distinct(taxon_id_ott) |>
      nrow(),
    " had at least one compound or ethnobotanical use reported"
  )

  logger::log_trace("Retrieving compounds classification ...")
  smiles <- taxa_compounds |>
    tidytable::distinct(compound_smiles_canonical) |>
    tidytable::pull()
  classes <- classify_smiles_cached(smiles, path_classes)

  gen_names <- tidytable::distinct(taxa_gen_ott_cpd, taxon_name)
  taxa_compounds_classes <- tidytable::bind_rows(
    taxa_gen_ott_cpd,
    tidytable::left_join(
      gen_names,
      taxa_spe_ott_cpd,
      by = c("taxon_name" = "generic_epithet")
    ),
    tidytable::left_join(
      gen_names,
      taxa_var_ott_cpd,
      by = c("taxon_name" = "generic_epithet")
    )
  ) |>
    tidytable::filter(!is.na(compound_smiles_canonical)) |>
    build_compound_classes(classes)

  taxa_compounds_classes_sub <- taxa_known |>
    tidytable::filter(
      !is.na(compound_inchikey) & !is.na(compound_smiles_canonical)
    ) |>
    tidytable::select(
      taxon = taxon.y,
      compound_smiles_canonical
    ) |>
    tidytable::distinct() |>
    tidytable::inner_join(
      tidytable::distinct(taxa_known_sub, taxon, taxon_name),
      by = "taxon"
    ) |>
    build_compound_classes(classes)

  taxa_classes <- prepare_taxa_classes(taxa_compounds_classes, gen_names)
  taxa_classes_sub <- prepare_taxa_classes(
    taxa_compounds_classes_sub,
    taxa_compounds_classes_sub |>
      tidytable::rename(taxon_name = organism) |>
      tidytable::distinct(taxon_name)
  )

  hill_by_genus <- compute_hill_diversity(taxa_compounds_classes)
  exemplar_map <- resolve_exemplar_otts(taxa_spe_ott)

  taxa_ethno_counted <- taxa_ethno_counted |>
    tidytable::left_join(hill_by_genus, by = c("taxon_name" = "organism")) |>
    tidytable::left_join(exemplar_map, by = "taxon_name") |>
    tidytable::mutate(
      ethnobotanical_rate_eb = round(
        eb_beta_binomial_rate(ethnobotanical_count, species_count),
        5L
      ),
      compounds_residual = compounds_residual(compounds_count, species_count),
      shannon_diversity = tidytable::replace_na(shannon_diversity, 0),
      hill_q1 = tidytable::replace_na(hill_q1, 0)
    )

  taxa_ott_wd_ids <- unique(taxa_ethno_counted$taxon_id_ott)
  taxa_ott_wd_ids_sub <- unique(taxa_known_sub$taxon_id_ott)

  logger::log_trace("Retrieving Open Tree of Life subtrees")
  cache_dir <- local_cache %||% file.path("data")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  trees_gen <- get_trees_cached(
    ott_ids = taxa_ott_wd_ids,
    df_counted = taxa_ethno_counted,
    taxon_name = taxon_name,
    cache_dir = cache_dir
  )
  trees_sub <- get_trees_cached(
    ott_ids = taxa_ott_wd_ids_sub,
    df_counted = taxa_known_sub,
    taxon_name = taxon_name,
    cache_dir = cache_dir
  )

  plots_gen <- plot_trees(
    taxa_not_in_tree = trees_gen$taxa_not_in_tree,
    tree_taxa_full = trees_gen$tree_taxa_full,
    tree_taxa_phyto = trees_gen$tree_taxa_phyto,
    df_counted = taxa_ethno_counted,
    df_classes = taxa_classes
  )

  log_phylo_signal(plots_gen$phylo_signal_full, "full genus tree")
  log_phylo_signal(plots_gen$phylo_signal_phyto, "active phyto genus tree")
  if (!is.null(plots_gen$tree_data_phyto)) {
    hot_df <- plots_gen$tree_data_phyto
    logger::log_info(
      "Clade-level hypergeometric hot-node analysis identified ",
      sum(!hot_df$is_tip & hot_df$is_hot_node, na.rm = TRUE),
      " statistically significant ethnobotanical clades (FDR q < 0.05)"
    )
  }

  plots_sub <- plot_trees(
    taxa_not_in_tree = trees_sub$taxa_not_in_tree,
    tree_taxa_full = trees_sub$tree_taxa_full,
    tree_taxa_phyto = trees_sub$tree_taxa_phyto,
    df_counted = taxa_known_sub,
    df_classes = taxa_classes_sub,
    genus = FALSE,
    drop = TRUE
  )

  logger::log_trace("Exporting ...")
  export_pipeline_trees_and_itol(
    taxon_name = taxon_name,
    plots_gen = plots_gen,
    plots_sub = plots_sub,
    trees_gen = trees_gen,
    trees_sub = trees_sub,
    taxa_ethno_counted = taxa_ethno_counted,
    taxa_classes = taxa_classes,
    taxa_known_sub = taxa_known_sub,
    taxa_classes_sub = taxa_classes_sub,
    export_tree_full = export_tree_full,
    export_tree_phyto = export_tree_phyto,
    export_tree_phyto_sub = export_tree_phyto_sub,
    export_table_counts = export_table_counts
  )
  exported_tables <- export_pipeline_tables(
    taxa_wd = taxa_wd,
    taxa_compounds = taxa_compounds,
    classes = classes,
    taxa_ethno_counted = taxa_ethno_counted,
    taxa_known_sub = taxa_known_sub,
    export_table_classified = export_table_classified,
    export_table_counts = export_table_counts,
    export_table_counts_sub = export_table_counts_sub
  )

  list(
    plots_gen = plots_gen,
    plots_sub = plots_sub,
    df_taxa_full = exported_tables$taxa_full,
    df_taxa_ethno_counted = exported_tables$taxa_ethno_counted,
    df_taxa_known_sub = exported_tables$taxa_known_sub,
    log_file = log_file
  )
}
