#' @noRd
fetch_pipeline_data <- function(
  taxon_name,
  example_family_names,
  path_molecules,
  path_ethnobotanical
) {
  taxon_qid <- resolve_single_taxon_qid(taxon_name)
  cmp_family_names <- example_family_names[example_family_names != taxon_name]
  example_family_qids <- lapply(cmp_family_names, resolve_single_taxon_qid)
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
  taxa_spe <- extract_subrank(taxa_wd, c("Q7432", "Q1306176"))
  logger::log_info("... ", nrow(taxa_spe), " unique species and nothospecies")
  taxa_var <- extract_subrank(taxa_wd, c("Q767728", "Q59779184"))
  logger::log_info("... and ", nrow(taxa_var), " unique varieties")
  taxa_subsp <- extract_subrank(taxa_wd, c("Q68947", "Q59772023"))
  logger::log_info("... and ", nrow(taxa_subsp), " unique subspecies")
  taxa_form <- extract_subrank(taxa_wd, c("Q279749", "Q59779207"))
  logger::log_info("... and ", nrow(taxa_form), " unique forms")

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
  family_ott_id <- taxa_ott_wd$taxon_id_ott[match(taxon_qid, taxa_ott_wd$taxon)]
  taxa_gen_ott <- join_ott_ids(taxa_gen, taxa_ott_wd, "taxon_name")
  logger::log_info("... ", nrow(taxa_gen_ott), " unique genera")
  taxa_spe_ott <- join_ott_ids(taxa_spe, taxa_ott_wd, "taxon")
  logger::log_info("... ", nrow(taxa_spe_ott), " unique species")
  taxa_infra_ott <- join_ott_ids(
    tidytable::bind_rows(taxa_var, taxa_subsp, taxa_form),
    taxa_ott_wd,
    "taxon"
  )
  logger::log_info(
    "... ",
    nrow(taxa_infra_ott),
    " unique varieties, subspecies and forms"
  )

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

  list(
    taxa_wd = taxa_wd,
    taxa_gen = taxa_gen,
    taxa_spe = taxa_spe,
    taxa_var = taxa_var,
    taxa_subsp = taxa_subsp,
    taxa_form = taxa_form,
    taxa_gen_ott = taxa_gen_ott,
    taxa_spe_ott = taxa_spe_ott,
    family_ott_id = family_ott_id,
    table_ethnobotanical = table_ethnobotanical,
    taxa_compounds_tot = taxa_compounds_tot,
    example_family_compounds_wd = example_family_compounds_wd
  )
}

#' @noRd
compute_pipeline_tables <- function(
  raw_data,
  taxon_name,
  n_multiple_genera,
  n_ethnobotanical_count_min,
  n_compounds_count_min,
  path_classes
) {
  taxa_compounds_tot <- raw_data$taxa_compounds_tot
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
    raw_data$example_family_compounds_wd,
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

  wikidata_compounds <- get_all_compounds_wd() |>
    collapse_to_connectivity()
  summarize_family_enrichment(
    taxa_compounds = taxa_compounds,
    wikidata_compounds = wikidata_compounds,
    taxa_gen = raw_data$taxa_gen,
    taxa_spe = raw_data$taxa_spe,
    taxa_var = raw_data$taxa_var,
    taxon_name = taxon_name,
    n_multiple_genera = n_multiple_genera,
    taxa_subsp = raw_data$taxa_subsp,
    taxa_form = raw_data$taxa_form
  )

  genus_compounds <- map_compounds_to_genera(
    taxa_compounds,
    raw_data$taxa_gen,
    raw_data$taxa_spe,
    raw_data$taxa_var,
    taxa_subsp = raw_data$taxa_subsp,
    taxa_form = raw_data$taxa_form
  )
  ott_harm <- harmonize_ott_taxa(
    taxa_gen_ott = raw_data$taxa_gen_ott,
    taxa_spe_ott = raw_data$taxa_spe_ott,
    genus_compounds = genus_compounds,
    table_ethnobotanical = raw_data$table_ethnobotanical
  )
  genus_compounds <- ott_harm$genus_compounds
  taxa_ethno_counted <- aggregate_genus_counts(
    ott_harm$taxa_gen_ott,
    ott_harm$taxa_spe_ott,
    genus_compounds,
    raw_data$table_ethnobotanical,
    .harmonized = TRUE
  )

  log_genus_summary_and_fisher(taxa_ethno_counted, taxon_name)

  sub_agg <- aggregate_species_subset(
    taxa_ethno_counted = taxa_ethno_counted,
    taxa_spe_ott_cpd = tidytable::left_join(
      ott_harm$taxa_spe_ott,
      taxa_compounds,
      by = "taxon"
    ),
    table_ethnobotanical = raw_data$table_ethnobotanical,
    taxa_wd = raw_data$taxa_wd,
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

  gen_names <- tidytable::distinct(taxa_ethno_counted, taxon_name)
  taxa_compounds_classes <- genus_compounds |>
    tidytable::rename(taxon_name = generic_epithet) |>
    tidytable::inner_join(gen_names, by = "taxon_name") |>
    tidytable::filter(!is.na(compound_smiles_canonical)) |>
    tidytable::arrange(
      taxon_name,
      connectivity_layer,
      compound_inchikey,
      compound_smiles_canonical
    ) |>
    tidytable::distinct(taxon_name, connectivity_layer, .keep_all = TRUE) |>
    build_compound_classes(classes)

  taxa_compounds_classes_sub <- taxa_known |>
    tidytable::filter(
      !is.na(compound_inchikey) & !is.na(compound_smiles_canonical)
    ) |>
    tidytable::select(
      taxon_id_ott = taxon_id_ott.y,
      connectivity_layer,
      compound_inchikey,
      compound_smiles_canonical
    ) |>
    tidytable::inner_join(
      tidytable::distinct(taxa_known_sub, taxon_id_ott, taxon_name),
      by = "taxon_id_ott"
    ) |>
    tidytable::arrange(
      taxon_name,
      connectivity_layer,
      compound_inchikey,
      compound_smiles_canonical
    ) |>
    tidytable::distinct(taxon_name, connectivity_layer, .keep_all = TRUE) |>
    build_compound_classes(classes)

  taxa_classes <- prepare_taxa_classes(taxa_compounds_classes, gen_names)
  taxa_classes_sub <- prepare_taxa_classes(
    taxa_compounds_classes_sub,
    taxa_compounds_classes_sub |>
      tidytable::rename(taxon_name = organism) |>
      tidytable::distinct(taxon_name)
  )

  hill_by_genus <- compute_hill_diversity(taxa_compounds_classes)
  exemplar_map <- resolve_exemplar_otts(ott_harm$taxa_spe_ott)

  taxa_ethno_counted <- taxa_ethno_counted |>
    tidytable::left_join(hill_by_genus, by = c("taxon_name" = "organism")) |>
    tidytable::left_join(exemplar_map, by = "taxon_name") |>
    tidytable::mutate(
      ethnobotanical_rate_eb = round(
        eb_beta_binomial_rate(ethnobotanical_count, species_count),
        5L
      ),
      compounds_residual = compounds_residual(compounds_count, species_count)
    )

  list(
    taxa_compounds = taxa_compounds,
    classes = classes,
    taxa_ethno_counted = taxa_ethno_counted,
    taxa_known_sub = taxa_known_sub,
    taxa_classes = taxa_classes,
    taxa_classes_sub = taxa_classes_sub
  )
}

#' @noRd
analyze_and_plot_trees <- function(
  tables,
  taxon_name,
  local_cache,
  family_ott_id
) {
  logger::log_trace("Retrieving Open Tree of Life subtrees")
  cache_dir <- local_cache %||% file.path("data")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  trees_gen <- get_trees_cached(
    ott_ids = unique(tables$taxa_ethno_counted$taxon_id_ott),
    df_counted = tables$taxa_ethno_counted,
    taxon_name = taxon_name,
    cache_dir = cache_dir,
    family_ott_id = family_ott_id
  )
  trees_sub <- get_trees_cached(
    ott_ids = unique(tables$taxa_known_sub$taxon_id_ott),
    df_counted = tables$taxa_known_sub,
    taxon_name = taxon_name,
    cache_dir = cache_dir,
    family_ott_id = family_ott_id
  )

  analysis_gen <- analyze_tree_traits(
    tree_taxa_full = trees_gen$tree_taxa_full,
    tree_taxa_phyto = trees_gen$tree_taxa_phyto,
    df_counted = tables$taxa_ethno_counted,
    df_classes = tables$taxa_classes
  )
  analysis_sub <- analyze_tree_traits(
    tree_taxa_full = trees_sub$tree_taxa_full,
    tree_taxa_phyto = trees_sub$tree_taxa_phyto,
    df_counted = tables$taxa_known_sub,
    df_classes = tables$taxa_classes_sub,
    genus = FALSE,
    drop = TRUE
  )

  plots_gen <- plot_trees(
    taxa_not_in_tree = trees_gen$taxa_not_in_tree,
    tree_taxa_full = trees_gen$tree_taxa_full,
    tree_taxa_phyto = trees_gen$tree_taxa_phyto,
    df_counted = tables$taxa_ethno_counted,
    df_classes = tables$taxa_classes,
    analysis = analysis_gen
  )
  log_phylo_signal(analysis_gen$phylo_signal_full, "full genus tree")
  logger::log_info(
    "Clade-level hypergeometric hot-node analysis of the full genus tree ",
    "identified ",
    sum(analysis_gen$tree_data_raw$is_hot_node),
    " statistically significant ethnobotanical clades (FDR q < 0.05)"
  )

  plots_sub <- plot_trees(
    taxa_not_in_tree = trees_sub$taxa_not_in_tree,
    tree_taxa_full = trees_sub$tree_taxa_full,
    tree_taxa_phyto = trees_sub$tree_taxa_phyto,
    df_counted = tables$taxa_known_sub,
    df_classes = tables$taxa_classes_sub,
    genus = FALSE,
    drop = TRUE,
    analysis = analysis_sub
  )

  list(
    trees_gen = trees_gen,
    trees_sub = trees_sub,
    plots_gen = plots_gen,
    plots_sub = plots_sub
  )
}

#' @noRd
export_pipeline_outputs <- function(
  taxon_name,
  raw_data,
  tables,
  tree_res,
  export_tree_full,
  export_tree_phyto,
  export_tree_phyto_sub,
  export_table_classified,
  export_table_counts,
  export_table_counts_sub
) {
  logger::log_trace("Exporting ...")
  export_pipeline_trees_and_itol(
    taxon_name = taxon_name,
    plots_gen = tree_res$plots_gen,
    plots_sub = tree_res$plots_sub,
    trees_gen = tree_res$trees_gen,
    trees_sub = tree_res$trees_sub,
    taxa_ethno_counted = tables$taxa_ethno_counted,
    taxa_classes = tables$taxa_classes,
    taxa_known_sub = tables$taxa_known_sub,
    taxa_classes_sub = tables$taxa_classes_sub,
    export_tree_full = export_tree_full,
    export_tree_phyto = export_tree_phyto,
    export_tree_phyto_sub = export_tree_phyto_sub,
    export_table_counts = export_table_counts
  )
  export_pipeline_tables(
    taxa_wd = raw_data$taxa_wd,
    taxa_compounds = tables$taxa_compounds,
    classes = tables$classes,
    taxa_ethno_counted = tables$taxa_ethno_counted,
    taxa_known_sub = tables$taxa_known_sub,
    export_table_classified = export_table_classified,
    export_table_counts = export_table_counts,
    export_table_counts_sub = export_table_counts_sub
  )
}

#' @title Ethnobota fever
#'
#' @description
#' Collects the ethnobotanical uses and reported compounds of a plant family
#' from Wikidata and local tables, summarizes them per genus and species, and
#' draws them on Open Tree of Life phylogenies.
#'
#' @param taxon_name Character. Scientific name of the family.
#' @param n_multiple_genera Integer. Number of genera a compound must be
#' reported in to count as widespread in the family.
#' @param n_ethnobotanical_count_min Integer. Number of species with a reported
#' use from which a genus enters the species-level outputs.
#' @param n_compounds_count_min Integer. Number of compounds from which a genus
#' enters the species-level outputs.
#' @param example_family_names Character vector. Families whose taxon and
#' compound totals are logged for comparison.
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
#' @return A list with `plots_gen` and `plots_sub` (each containing rendered
#' `ggplot` trees, interactive `ggiraph` widgets when installed, orphan panel,
#' layout settings, and phylogenetic summaries), exported tables
#' (`df_taxa_full`, `df_taxa_ethno_counted`, `df_taxa_known_sub`), and the
#' log-file path (`log_file`).
#'
#' @details
#' Executes the full analysis pipeline:
#' - Counts compounds (`compounds_count`) as distinct InChIKey connectivity
#'   layers, for genera over the genus and its species, nothospecies
#'   (`Q1306176`), varieties, subspecies, forms, and infraspecific nothotaxa
#'   (`Q59779184`, `Q59772023`, `Q59779207`), so stereoisomers reported in
#'   different species count once.
#' - Collapses genera and species sharing an Open Tree of Life ID to one
#'   canonical taxon per OTT ID (`taxon_id_ott`), so synonyms (including
#'   cross-genus species synonyms) count once in `species_count`,
#'   `ethnobotanical_count`, and genus-level Fisher tests.
#' - Resolves Open Tree of Life synthetic subtrees in a single batch query,
#'   substituting exemplar species OTT IDs (`exemplar_ott_id`) for paraphyletic
#'   genera and matching tips by `ott<ID>` suffix. Trees hold only taxa placed
#'   within the family: a taxon whose OTT ID lies outside the family's Open
#'   Tree taxonomy (a homonym) is represented by its exemplar species or left
#'   out, and taxa that the synthetic tree attaches above the family are left
#'   out.
#' - Classifies compounds with NPClassifier, which returns every class,
#'   superclass and pathway it retains for a structure, without scores. A
#'   compound gets the lineage of the NPClassifier ontology on which these
#'   results agree: its full lineage when one class is returned; the superclass
#'   and pathway, or the pathway only, that several returned classes share; and
#'   `NA` at the levels where they differ. Where a class belongs to two
#'   superclasses or pathways and both are returned, the first one the ontology
#'   lists is kept.
#' - Computes genus-level NPClassifier superclass Shannon entropy
#'   (`shannon_diversity`) and Hill numbers (`hill_q1`), both `NA` for genera
#'   without a classified compound, Empirical Bayes
#'   Beta-Binomial shrunken ethnobotanical rates (`ethnobotanical_rate_eb`),
#'   and log-log OLS compound residuals adjusted for species richness
#'   (`compounds_residual`).
#' - Tests family-wide chemotaxonomic scaffold enrichment against all other taxa
#'   with a compound in Wikidata, LOTUS records included (hypergeometric test
#'   with Benjamini-Hochberg FDR and Haldane-Anscombe `log2` odds ratio).
#' - Tests the association of reported uses and reported compounds across genera
#'   with Fisher's exact test and, because species-rich genera are more likely
#'   to have both, with an exact conditional test stratified by species count.
#'   Neither accounts for research effort.
#' - Computes Grafen branch lengths, Felsenstein pruning ML ancestral states,
#'   and Blomberg's `K` phylogenetic signal of the logit empirical Bayes
#'   ethnobotanical rate across the genera of the full tree with known species.
#'   The null distribution draws the used species of each genus from the
#'   Beta-Binomial prior given its species count, independently of the tree, so
#'   that a signal of species richness alone is not taken for one of use.
#' - Tests each clade of the full genus tree for enrichment in ethnobotanical
#'   species against all known species of the family (species-weighted
#'   hypergeometric test, `is_hot_node`). Clades of the other genus trees take
#'   the test of the full-tree clade they span. Species-level trees hold only
#'   species with a record and carry neither rates nor clade tests.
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
#' @examples \dontrun{
#' out_dir <- tempdir()
#' ethnobotafever_tree(
#'   taxon_name = "Orchidaceae",
#'   n_multiple_genera = 10L,
#'   n_ethnobotanical_count_min = 10L,
#'   n_compounds_count_min = 50L,
#'   example_family_names = c("Poaceae", "Fabaceae"),
#'   path_molecules = EthnoBotaPhyWR::orchids_compounds,
#'   path_classes = EthnoBotaPhyWR::orchids_compound_classes,
#'   path_ethnobotanical = EthnoBotaPhyWR::orchids_ethnobotanical,
#'   export_tree_full = file.path(out_dir, "tree_full.svg"),
#'   export_tree_phyto = file.path(out_dir, "tree_phyto.svg"),
#'   export_tree_phyto_sub = file.path(out_dir, "tree_phyto_sub.svg"),
#'   export_table_classified = file.path(out_dir, "classified.tsv"),
#'   export_table_counts = file.path(out_dir, "counts.tsv"),
#'   export_table_counts_sub = file.path(out_dir, "counts_sub.tsv"),
#'   local_cache = out_dir,
#'   log_dir = out_dir
#' )
#' }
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
  on.exit(restore_log_appender(previous_appender), add = TRUE)

  raw_data <- fetch_pipeline_data(
    taxon_name = taxon_name,
    example_family_names = example_family_names,
    path_molecules = path_molecules,
    path_ethnobotanical = path_ethnobotanical
  )
  tables <- compute_pipeline_tables(
    raw_data = raw_data,
    taxon_name = taxon_name,
    n_multiple_genera = n_multiple_genera,
    n_ethnobotanical_count_min = n_ethnobotanical_count_min,
    n_compounds_count_min = n_compounds_count_min,
    path_classes = path_classes
  )
  tree_res <- analyze_and_plot_trees(
    tables = tables,
    taxon_name = taxon_name,
    local_cache = local_cache,
    family_ott_id = raw_data$family_ott_id
  )
  exported_tables <- export_pipeline_outputs(
    taxon_name = taxon_name,
    raw_data = raw_data,
    tables = tables,
    tree_res = tree_res,
    export_tree_full = export_tree_full,
    export_tree_phyto = export_tree_phyto,
    export_tree_phyto_sub = export_tree_phyto_sub,
    export_table_classified = export_table_classified,
    export_table_counts = export_table_counts,
    export_table_counts_sub = export_table_counts_sub
  )

  list(
    plots_gen = tree_res$plots_gen,
    plots_sub = tree_res$plots_sub,
    df_taxa_full = exported_tables$taxa_full,
    df_taxa_ethno_counted = exported_tables$taxa_ethno_counted,
    df_taxa_known_sub = exported_tables$taxa_known_sub,
    log_file = log_file
  )
}
