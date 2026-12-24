#' Build deterministic cache key from OTT IDs, counts, taxon name, and family
#' OTT ID
#' @noRd
get_trees_cache_key <- function(
  ott_ids,
  df_counted,
  taxon_name,
  family_ott_id = NA_character_
) {
  ott_ids <- normalize_ott_ids(ott_ids)
  ott_ids <- sort(unique(ott_ids[!is.na(ott_ids)]))

  id_cols <- intersect(c("taxon_id_ott", "exemplar_ott_id"), names(df_counted))
  cols <- intersect(
    c(
      "taxon_id_ott",
      "taxon_name",
      "compounds_count",
      "ethnobotanical_count",
      "exemplar_ott_id"
    ),
    names(df_counted)
  )
  df_frame <- as.data.frame(df_counted)[, cols, drop = FALSE]
  df_frame[id_cols] <- lapply(df_frame[id_cols], normalize_ott_ids)
  df_frame[] <- lapply(df_frame, as.character)
  df_frame <- unique(df_frame[
    rowSums(!is.na(df_frame[id_cols])) > 0L,
    ,
    drop = FALSE
  ])
  df_frame <- df_frame[do.call(order, unname(df_frame)), , drop = FALSE]

  key_parts <- c(
    "tree-v3",
    as.character(taxon_name),
    paste(ott_ids, collapse = ","),
    paste(df_frame$taxon_id_ott, collapse = ","),
    paste(df_frame$taxon_name, collapse = "|"),
    paste(df_frame$compounds_count, collapse = ","),
    paste(df_frame$ethnobotanical_count, collapse = ","),
    if ("exemplar_ott_id" %in% names(df_frame)) {
      paste(df_frame$exemplar_ott_id, collapse = ",")
    },
    normalize_ott_ids(family_ott_id)
  )
  paste(key_parts, collapse = "::")
}

#' Return cached tree result or build and atomically persist to `.rda`
#'
#' Star-tree fallbacks (`attr(, "otl_failed")`) are returned without caching.
#' The taxa not in a cached tree are taken from `df_counted`, whose columns the
#' key covers only in part.
#' @noRd
get_trees_cached <- function(
  ott_ids,
  df_counted,
  taxon_name,
  cache_dir,
  family_ott_id = NA_character_
) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  cache_key <- get_trees_cache_key(
    ott_ids,
    df_counted,
    taxon_name,
    family_ott_id
  )
  cache_hash <- unname(tools::md5sum(bytes = charToRaw(cache_key)))
  cache_object_name <- paste0("trees_", cache_hash)
  cache_file <- file.path(
    cache_dir,
    paste0(cache_object_name, ".rda")
  )

  if (file.exists(cache_file)) {
    cache_env <- new.env(parent = emptyenv())
    load(cache_file, envir = cache_env)
    result <- get(cache_object_name, envir = cache_env, inherits = FALSE)
    result$taxa_not_in_tree <- taxa_missing_from_tree(
      df_counted,
      result$tree_taxa_full
    )
    return(result)
  }

  result <- get_trees(
    ott_ids = ott_ids,
    df_counted = df_counted,
    taxon_name = taxon_name,
    family_ott_id = family_ott_id
  )
  if (isTRUE(attr(result, "otl_failed"))) {
    logger::log_warn(
      "Open Tree of Life query failed; star-tree result not cached to ",
      cache_file
    )
    return(result)
  }
  cache_env <- list2env(
    stats::setNames(list(result), cache_object_name),
    parent = emptyenv()
  )
  tmp_file <- tempfile(
    pattern = ".tmp_trees_",
    tmpdir = cache_dir,
    fileext = ".rda"
  )
  on.exit(if (file.exists(tmp_file)) unlink(tmp_file), add = TRUE)
  save(list = cache_object_name, file = tmp_file, envir = cache_env)
  if (!file.rename(tmp_file, cache_file)) {
    stop("Failed to atomically move cache file into place: ", cache_file)
  }
  result
}
