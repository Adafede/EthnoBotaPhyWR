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
