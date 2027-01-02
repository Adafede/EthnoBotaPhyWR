#' Parse numeric vector without silent coercion warnings
#'
#' @param x Input vector.
#' @param default Numeric scalar replacement for missing, non-finite, or
#'   out-of-range elements.
#' @param min_val Optional numeric lower bound.
#' @param strict_min Logical. If `TRUE`, values `<= min_val` are replaced by
#'   `default`; otherwise values `< min_val` are replaced.
#' @param warn_context Optional character context. When non-NULL, non-empty
#'   character tokens that do not parse as finite numbers trigger a structured
#'   warning.
#' @return A numeric vector of the same length as `x`.
#' @noRd
parse_numeric_clean <- function(
  x,
  default = NA_real_,
  min_val = NULL,
  strict_min = FALSE,
  warn_context = NULL
) {
  if (length(x) == 0L) {
    return(numeric(0L))
  }
  if (is.factor(x)) {
    x <- as.character(x)
  }
  if (is.character(x)) {
    trimmed <- trimws(x)
    non_empty <- !is.na(trimmed) & nzchar(trimmed)
    num_pat <- "^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$"
    valid <- non_empty & grepl(num_pat, trimmed)
    bad <- non_empty & !valid
    if (any(bad) && !is.null(warn_context)) {
      warning(
        sprintf(
          "%s: %d non-numeric value(s) coerced to NA (first: '%s')",
          warn_context,
          sum(bad),
          trimmed[bad][1L]
        ),
        call. = FALSE
      )
    }
    v <- rep(NA_real_, length(x))
    if (any(valid)) {
      v[valid] <- as.numeric(trimmed[valid])
    }
  } else if (is.numeric(x) || is.logical(x)) {
    v <- as.numeric(x)
  } else {
    stop("Expected numeric, character, factor, or logical input", call. = FALSE)
  }

  invalid <- !is.finite(v)
  if (!is.null(min_val)) {
    below <- if (strict_min) v <= min_val else v < min_val
    invalid <- invalid | (!is.na(below) & below)
  }
  v[invalid] <- default
  v
}

#' Parse integer vector without silent coercion warnings
#'
#' @param x Input vector.
#' @param default Integer scalar replacement for missing or invalid elements.
#' @param warn_context Optional character context for malformed token warnings.
#' @return An integer vector of the same length as `x`.
#' @noRd
parse_integer_clean <- function(x, default = NA_integer_, warn_context = NULL) {
  if (length(x) == 0L) {
    return(integer(0L))
  }
  if (is.factor(x)) {
    x <- as.character(x)
  }
  if (is.integer(x)) {
    v <- x
  } else if (is.numeric(x) || is.logical(x)) {
    v <- rep(NA_integer_, length(x))
    ok <- !is.na(x) & is.finite(x) & abs(x) <= .Machine$integer.max
    if (any(ok)) {
      v[ok] <- as.integer(x[ok])
    }
  } else if (is.character(x)) {
    trimmed <- trimws(x)
    non_empty <- !is.na(trimmed) & nzchar(trimmed)
    valid_pat <- non_empty & grepl("^[+-]?[0-9]+$", trimmed)
    bad <- non_empty & !valid_pat
    if (any(bad) && !is.null(warn_context)) {
      warning(
        sprintf(
          "%s: %d non-integer value(s) coerced to NA (first: '%s')",
          warn_context,
          sum(bad),
          trimmed[bad][1L]
        ),
        call. = FALSE
      )
    }
    v <- rep(NA_integer_, length(x))
    if (any(valid_pat)) {
      num_v <- as.numeric(trimmed[valid_pat])
      in_range <- is.finite(num_v) & abs(num_v) <= .Machine$integer.max
      idx_valid <- which(valid_pat)[in_range]
      v[idx_valid] <- as.integer(num_v[in_range])
    }
  } else {
    stop(
      "Expected integer, numeric, character, factor, or logical input",
      call. = FALSE
    )
  }
  v[is.na(v)] <- default
  v
}

#' Replace blank or whitespace-only strings with NA_character_
#'
#' @param x Character-like vector.
#' @return Character vector with trimmed strings and `NA_character_` for blanks.
#' @noRd
blank_to_na <- function(x) {
  v <- trimws(as.character(x))
  v[!nzchar(v)] <- NA_character_
  v
}

#' Strip Wikidata entity URI prefix
#'
#' @param x Character vector of URIs or QIDs.
#' @return Character vector with `http(s)://www.wikidata.org/entity/` removed.
#' @noRd
strip_wikidata_entity_prefix <- function(x) {
  sub(
    "^https?://www\\.wikidata\\.org/entity/",
    "",
    as.character(x),
    perl = TRUE
  )
}

#' Check whether val is a single non-missing value satisfying predicate
#' @noRd
is_scalar_nonmissing <- function(val, predicate) {
  predicate(val) && length(val) == 1L && !is.na(val)
}

#' Check whether val is a single non-empty, non-missing character string
#' @noRd
is_nonempty_scalar_char <- function(val) {
  is_scalar_nonmissing(val, is.character) && nzchar(val)
}

#' Normalize Open Tree of Life (OTT) identifiers
#'
#' Converts OTT identifiers to a consistent character representation while
#' preserving missing values as `NA_character_`.
#'
#' @param x Vector of numeric, integer, character, or factor OTT IDs.
#' @return Character vector of canonical decimal OTT ID strings or
#'   `NA_character_`.
#' @noRd
normalize_ott_ids <- function(x) {
  if (is.factor(x)) {
    x <- as.character(x)
  }
  as.character(as.integer(x))
}

#' Validate a phylogenetic edge matrix and optional postorder invariant
#'
#' Ensures `tree` is a `phylo` object whose `edge` matrix has two columns of
#' valid node indices in `1:(Ntip + Nnode)` without self-loops. When
#' `require_postorder = TRUE`, verifies in \eqn{O(E)} time that no internal
#' node emits child edges after appearing as a child itself.
#'
#' @param tree Candidate `phylo` object.
#' @param require_postorder Logical; if `TRUE`, enforce postorder edge ordering.
#' @return Invisibly returns `TRUE`; throws an error on contract violation.
#' @noRd
validate_phylo_edge_matrix <- function(tree, require_postorder = FALSE) {
  if (!inherits(tree, "phylo")) {
    stop("tree must be a phylo object", call. = FALSE)
  }
  edges <- tree$edge
  if (!is.matrix(edges) || ncol(edges) != 2L) {
    stop("tree$edge must be a two-column matrix", call. = FALSE)
  }
  n_tips <- ape::Ntip(tree)
  n_nodes <- ape::Nnode(tree)
  total_nodes <- n_tips + n_nodes
  n_edges <- nrow(edges)
  if (n_edges == 0L) {
    return(invisible(TRUE))
  }
  if (!is.numeric(edges) || !all(is.finite(edges))) {
    stop("tree$edge entries must be finite node indices", call. = FALSE)
  }
  if (any(edges != trunc(edges))) {
    stop("tree$edge entries must be integer node indices", call. = FALSE)
  }
  e_int <- matrix(as.integer(edges), nrow = n_edges, ncol = 2L)
  if (any(e_int < 1L | e_int > total_nodes)) {
    stop("tree$edge indices must lie in 1:(Ntip + Nnode)", call. = FALSE)
  }
  if (any(e_int[, 1L] == e_int[, 2L])) {
    stop("tree$edge must not contain self-loops", call. = FALSE)
  }
  if (isTRUE(require_postorder)) {
    seen_as_child <- logical(total_nodes)
    for (i in seq_len(n_edges)) {
      if (seen_as_child[e_int[i, 1L]]) {
        stop(
          "tree$edge violates postorder: child edge appears after incoming edge",
          call. = FALSE
        )
      }
      seen_as_child[e_int[i, 2L]] <- TRUE
    }
  }
  invisible(TRUE)
}

#' Validate normalized Open Tree of Life (OTT) identifier vectors
#'
#' Ensures `x` is a character vector whose non-missing elements consist solely
#' of ASCII digits (`^[0-9]+$`).
#'
#' @param x Candidate OTT ID character vector.
#' @param allow_na Logical; whether `NA_character_` entries are permitted.
#' @param context Character label included in error messages.
#' @return Invisibly returns `TRUE`; throws an error on contract violation.
#' @noRd
validate_ott_ids <- function(x, allow_na = TRUE, context = "ott_ids") {
  if (!is.character(x)) {
    stop(sprintf("%s must be a character vector", context), call. = FALSE)
  }
  na_mask <- is.na(x)
  if (!isTRUE(allow_na) && any(na_mask)) {
    stop(
      sprintf("%s must not contain missing (NA) values", context),
      call. = FALSE
    )
  }
  non_na <- x[!na_mask]
  if (length(non_na) > 0L && !all(grepl("^[0-9]+$", non_na))) {
    stop(
      sprintf("%s must contain normalized digit-only OTT IDs", context),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Validate genus- vs species-level count-table contracts
#'
#' Verifies non-negative finite counts and rank-specific invariants:
#' - Genus tables satisfy `0 <= ethnobotanical_count <= species_count` wherever
#'   both counts are non-missing.
#' - Species tables satisfy `species_count == 1` and
#'   `ethnobotanical_count %in% c(0, 1)`.
#'
#' @param df Data frame containing `species_count` and `ethnobotanical_count`
#'   (and optionally `compounds_count`).
#' @param level Either `"genus"` or `"species"`.
#' @return Invisibly returns `TRUE`; throws an error on contract violation.
#' @noRd
validate_count_table_contract <- function(df, level = c("genus", "species")) {
  level <- match.arg(level)
  if (!is.data.frame(df)) {
    stop("df must be a data.frame", call. = FALSE)
  }
  req_cols <- c("species_count", "ethnobotanical_count")
  missing_cols <- setdiff(req_cols, names(df))
  if (length(missing_cols) > 0L) {
    stop(
      "df is missing required count columns: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
  num_cols <- intersect(
    c("species_count", "ethnobotanical_count", "compounds_count"),
    names(df)
  )
  for (col in num_cols) {
    v <- df[[col]]
    if (!is.numeric(v)) {
      stop(sprintf("%s must be numeric", col), call. = FALSE)
    }
    bad <- !is.na(v) & (!is.finite(v) | v < 0)
    if (any(bad)) {
      stop(
        sprintf("%s must contain finite non-negative values", col),
        call. = FALSE
      )
    }
  }
  sp <- df$species_count
  eth <- df$ethnobotanical_count
  if (level == "species") {
    if (any(!is.na(sp) & sp != 1)) {
      stop("species-level table must have species_count == 1", call. = FALSE)
    }
    if (any(!is.na(eth) & !(eth %in% c(0, 1)))) {
      stop(
        "species-level table must have ethnobotanical_count in c(0, 1)",
        call. = FALSE
      )
    }
  } else {
    both <- !is.na(sp) & !is.na(eth)
    if (any(eth[both] > sp[both])) {
      stop(
        "genus-level table must satisfy ethnobotanical_count <= species_count",
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

#' Escape HTML special characters
#' @noRd
escape_html <- function(x) {
  x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  gsub("'", "&#39;", x, fixed = TRUE)
}

#' Restore a previously captured logger appender
#' @noRd
restore_log_appender <- function(previous_appender) {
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
  )
}
