#' @noRd
validate_pipeline_args <- function(
  taxon_name,
  n_multiple_genera,
  n_ethnobotanical_count_min,
  n_compounds_count_min,
  example_family_names,
  export_tree_full,
  export_tree_phyto,
  export_tree_phyto_sub,
  export_table_classified,
  export_table_counts,
  export_table_counts_sub,
  local_cache,
  log_dir
) {
  if (!is_nonempty_scalar_char(taxon_name)) {
    stop("taxon_name must be a single non-empty character string")
  }
  num_args <- list(
    n_multiple_genera = n_multiple_genera,
    n_ethnobotanical_count_min = n_ethnobotanical_count_min,
    n_compounds_count_min = n_compounds_count_min
  )
  for (arg in names(num_args)) {
    value <- num_args[[arg]]
    bad_num <- !is.numeric(value) ||
      length(value) != 1L ||
      !is.finite(value) ||
      value < 0
    if (bad_num) {
      stop(sprintf("%s must be a single finite non-negative number", arg))
    }
  }
  if (!is.null(example_family_names) && !is.character(example_family_names)) {
    stop("example_family_names must be a character vector or NULL")
  }
  if (
    is.character(example_family_names) && is.null(names(example_family_names))
  ) {
    names(example_family_names) <- example_family_names
  }
  path_args <- list(
    export_tree_full = export_tree_full,
    export_tree_phyto = export_tree_phyto,
    export_tree_phyto_sub = export_tree_phyto_sub,
    export_table_classified = export_table_classified,
    export_table_counts = export_table_counts,
    export_table_counts_sub = export_table_counts_sub,
    log_dir = log_dir
  )
  for (arg in names(path_args)) {
    if (!is_nonempty_scalar_char(path_args[[arg]])) {
      stop(sprintf("%s must be a single non-empty character path", arg))
    }
  }
  if (!is.null(local_cache) && !is_nonempty_scalar_char(local_cache)) {
    stop("local_cache must be a single non-empty character path or NULL")
  }
  example_family_names
}

#' @noRd
resolve_input_table <- function(x, label) {
  if (is.null(x)) {
    return(NULL)
  }
  if (is.data.frame(x)) {
    return(as.data.frame(x, stringsAsFactors = FALSE))
  }
  if (is.character(x) && length(x) == 1L && file.exists(x)) {
    return(as.data.frame(
      data.table::fread(x, fill = TRUE),
      stringsAsFactors = FALSE
    ))
  }
  stop(label, " must be a data.frame, an existing file path, or NULL")
}

#' @noRd
resolve_single_taxon_qid <- function(name) {
  qids <- taxon_name_to_qid(name)
  qids <- unique(qids[!is.na(qids) & nzchar(qids)])
  if (length(qids) == 0L) {
    stop(
      sprintf("Could not resolve Wikidata QID for '%s'", name),
      call. = FALSE
    )
  }
  qids <- qids[order(
    parse_numeric_clean(sub("^Q", "", qids), default = Inf),
    qids
  )]
  if (length(qids) > 1L) {
    logger::log_warn(
      "Multiple Wikidata QIDs matched '",
      name,
      "'; using ",
      qids[1L]
    )
  }
  qids[1L]
}

#' @noRd
log_unique_taxa <- function(df, taxon_name, label) {
  logger::log_info(
    "We found ",
    df |> tidytable::distinct(taxon) |> nrow(),
    " ",
    taxon_name,
    " ",
    label
  )
}

#' @noRd
merge_local_with_wd <- function(
  local_df,
  wd_df,
  taxon_name,
  local_label,
  total_label
) {
  if (is.null(local_df)) {
    return(wd_df)
  }
  log_unique_taxa(local_df, taxon_name, local_label)
  # Local records (e.g. taxon-compound pairs) that Wikidata lacks. A taxon can
  # be on Wikidata and still contribute records here.
  to_upload <- local_df |>
    tidytable::anti_join(wd_df, by = intersect(names(local_df), names(wd_df)))
  n_taxa_absent <- length(setdiff(unique(local_df$taxon), unique(wd_df$taxon)))
  n_taxa_upload <- to_upload |>
    tidytable::distinct(taxon) |>
    nrow()
  logger::log_info("... of which ", n_taxa_absent, " are absent from Wikidata")
  logger::log_info(
    "... ",
    nrow(to_upload),
    " local records (from ",
    n_taxa_upload,
    " subtaxa) are not on Wikidata"
  )
  merged <- wd_df |>
    tidytable::bind_rows(to_upload)
  log_unique_taxa(merged, taxon_name, total_label)
  merged
}

#' @noRd
extract_subrank <- function(taxa_wd, rank_qid) {
  taxa_wd |>
    tidytable::filter(taxon_rank %in% rank_qid) |>
    tidytable::mutate(
      generic_epithet = sub(
        " .*",
        "",
        sub("^\u00d7\\s+", "\u00d7", trimws(as.character(taxon_name)))
      )
    ) |>
    tidytable::distinct(taxon, generic_epithet)
}

#' @noRd
join_ott_ids <- function(df, taxa_ott_wd, distinct_col) {
  df |>
    tidytable::inner_join(taxa_ott_wd, by = "taxon") |>
    tidytable::mutate(taxon_id_ott = normalize_ott_ids(taxon_id_ott)) |>
    tidytable::filter(!is.na(taxon_id_ott)) |>
    tidytable::arrange(taxon, as.integer(taxon_id_ott)) |>
    tidytable::distinct(tidytable::all_of(distinct_col), .keep_all = TRUE)
}

#' @noRd
classify_smiles_cached <- function(smiles, path_classes) {
  smiles <- unique(blank_to_na(smiles))
  smiles <- smiles[!is.na(smiles)]
  classes_known <- resolve_input_table(path_classes, "path_classes")
  if (!is.null(classes_known)) {
    classes_known <- tidytable::distinct(classes_known)
    cached_valid <- classes_known$query[!is.na(classes_known$glycoside)]
    smiles_unknown <- smiles[!smiles %in% cached_valid]
  } else {
    smiles_unknown <- smiles
  }
  has_new <- length(smiles_unknown) > 0L
  if (has_new) {
    new_classes <- smiles_unknown |>
      get_npclassifier_taxonomy() |>
      tidytable::bind_rows()
    classes <- if (!is.null(classes_known)) {
      tidytable::bind_rows(new_classes, classes_known)
    } else {
      new_classes
    }
  } else {
    classes <- classes_known
  }
  if (
    !is.null(classes) &&
      nrow(classes) > 0L &&
      all(c("query", "glycoside") %in% names(classes))
  ) {
    classes <- classes |>
      tidytable::arrange(is.na(glycoside)) |>
      tidytable::distinct(query, .keep_all = TRUE)
  }
  if (
    is.character(path_classes) &&
      length(path_classes) == 1L &&
      (is.null(classes_known) || has_new)
  ) {
    classes |>
      tidytable::fwrite(file = path_classes, sep = "\t")
  }
  if (is.null(classes)) {
    return(data.frame(
      query = character(0),
      pathway = character(0),
      superclass = character(0),
      class = character(0),
      glycoside = logical(0),
      stringsAsFactors = FALSE
    ))
  }
  classes
}

#' @noRd
build_compound_classes <- function(df_taxon_smiles, classes_df) {
  base_tbl <- if ("connectivity_layer" %in% names(df_taxon_smiles)) {
    df_taxon_smiles |>
      tidytable::distinct(taxon_name, connectivity_layer, .keep_all = TRUE)
  } else {
    df_taxon_smiles |>
      tidytable::distinct(taxon_name, compound_smiles_canonical)
  }
  base_tbl |>
    tidytable::left_join(
      classes_df,
      by = c("compound_smiles_canonical" = "query")
    ) |>
    tidytable::distinct(
      smiles_2D = compound_smiles_canonical,
      organism = taxon_name,
      best_candidate_1 = pathway,
      best_candidate_2 = superclass,
      best_candidate_3 = class
    ) |>
    tidytable::mutate(
      sample = organism,
      species = organism,
      best_candidate_1 = blank_to_na(best_candidate_1),
      best_candidate_2 = blank_to_na(best_candidate_2),
      best_candidate_3 = blank_to_na(best_candidate_3),
      best_candidate_1 = tidytable::if_else(
        condition = is.na(best_candidate_1),
        true = "Other",
        false = best_candidate_1
      )
    ) |>
    tidytable::distinct(
      smiles_2D,
      organism,
      best_candidate_1,
      best_candidate_2,
      .keep_all = TRUE
    )
}

#' @noRd
prepare_taxa_classes <- function(df_cls, names_df) {
  hierarchy <- df_cls |>
    prepare_hierarchy() |>
    prepare_plot() |>
    tidytable::rename(taxon_name = species)
  names_df |>
    tidytable::inner_join(hierarchy, by = "taxon_name") |>
    tidytable::relocate(taxon_name, .before = ids) |>
    tidytable::distinct(taxon_name, values, ids, color, .keep_all = TRUE)
}
