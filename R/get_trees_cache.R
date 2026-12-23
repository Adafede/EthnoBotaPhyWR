#' Build deterministic cache key from OTT IDs, counts, taxon name, and family
#' OTT IDs
#' @noRd
get_trees_cache_key <- function(
  ott_ids,
  df_counted,
  taxon_name,
  family_ott_ids = character()
) {
  cache_version <- "tree-v3"
  ott_ids <- normalize_ott_ids(ott_ids)
  ott_ids <- unique(ott_ids[!is.na(ott_ids)])
  ott_ids <- sort(ott_ids)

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
  df_frame <- as.data.frame(df_counted, stringsAsFactors = FALSE)[,
    cols,
    drop = FALSE
  ]
  if ("taxon_id_ott" %in% names(df_frame)) {
    df_frame$taxon_id_ott <- normalize_ott_ids(df_frame$taxon_id_ott)
  }
  if ("exemplar_ott_id" %in% names(df_frame)) {
    df_frame$exemplar_ott_id <- normalize_ott_ids(df_frame$exemplar_ott_id)
  }
  if ("taxon_name" %in% names(df_frame)) {
    df_frame$taxon_name <- as.character(df_frame$taxon_name)
  }
  if ("compounds_count" %in% names(df_frame)) {
    df_frame$compounds_count <- as.character(df_frame$compounds_count)
  }
  if ("ethnobotanical_count" %in% names(df_frame)) {
    df_frame$ethnobotanical_count <- as.character(df_frame$ethnobotanical_count)
  }

  keep_rows <- !is.na(df_frame$taxon_id_ott)
  if ("exemplar_ott_id" %in% names(df_frame)) {
    keep_rows <- keep_rows | !is.na(df_frame$exemplar_ott_id)
  }
  df_frame <- df_frame[keep_rows, , drop = FALSE]
  if (nrow(df_frame) > 0L) {
    df_frame <- unique(df_frame)
    ord <- do.call(order, unname(df_frame))
    df_frame <- df_frame[ord, , drop = FALSE]
  }

  key_parts <- c(
    cache_version,
    as.character(taxon_name),
    paste(ott_ids, collapse = ","),
    paste(df_frame$taxon_id_ott, collapse = ","),
    paste(df_frame$taxon_name, collapse = "|"),
    paste(df_frame$compounds_count, collapse = ","),
    paste(df_frame$ethnobotanical_count, collapse = ","),
    if ("exemplar_ott_id" %in% names(df_frame)) {
      paste(df_frame$exemplar_ott_id, collapse = ",")
    },
    paste(sort(unique(normalize_ott_ids(family_ott_ids))), collapse = ",")
  )
  paste(key_parts, collapse = "::")
}

#' Return cached tree result or build and atomically persist to `.rda`
#'
#' Star-tree fallbacks (`attr(, "otl_failed")`) are returned without caching.
#' @noRd
get_trees_cached <- function(
  ott_ids,
  df_counted,
  taxon_name,
  cache_dir,
  family_ott_ids = character()
) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  cache_key <- get_trees_cache_key(
    ott_ids,
    df_counted,
    taxon_name,
    family_ott_ids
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
    if (exists(cache_object_name, envir = cache_env, inherits = FALSE)) {
      return(get(cache_object_name, envir = cache_env, inherits = FALSE))
    }
    if (exists("result", envir = cache_env, inherits = FALSE)) {
      return(get("result", envir = cache_env, inherits = FALSE))
    }
    stop("Cached tree file does not contain an expected object name")
  }

  result <- get_trees(
    ott_ids = ott_ids,
    df_counted = df_counted,
    taxon_name = taxon_name,
    family_ott_ids = family_ott_ids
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
