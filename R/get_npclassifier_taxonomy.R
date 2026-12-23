#' One NPClassifier lineage from the unordered result lists of a response
#'
#' The API returns classes, superclasses and pathways as three unordered sets.
#' Takes the first class, then the superclass and pathway that are its parents
#' in the NPClassifier ontology, preferring parents the response also lists.
#' Without a class the first superclass is used, without a superclass the first
#' pathway. Names absent from the bundled ontology fall back to the first
#' element of each list.
#'
#' @param pathways,superclasses,classes Character vectors from one response.
#' @return Character vector `c(pathway, superclass, class)`, `NA` where empty.
#' @noRd
npclassifier_lineage <- function(pathways, superclasses, classes) {
  pick <- function(listed, parents) {
    c(listed[listed %in% parents], parents, listed, NA_character_)[[1L]]
  }
  class <- c(classes, NA_character_)[[1L]]
  superclass <- pick(superclasses, npclassifier_index$class_superclass[[class]])
  pathway_parents <- npclassifier_index$superclass_pathway[[superclass]]
  if (!is.null(npclassifier_index$class_pathway[[class]])) {
    pathway_parents <- intersect(
      npclassifier_index$class_pathway[[class]],
      pathway_parents
    )
  }
  c(pick(pathways, pathway_parents), superclass, class)
}

#' Classify SMILES strings via the NPClassifier API using a pooled curl handle
#'
#' Queries unique non-blank SMILES once and preserves input order and length.
#' Each SMILES gets one pathway, superclass and class that form a lineage of
#' the NPClassifier ontology (`npclassifier_lineage()`). Failed entries return
#' `NA` columns with a single summary warning.
#' @noRd
get_npclassifier_taxonomy <- function(smiles, timeout = 30) {
  if (!is.character(smiles) && !is.list(smiles)) {
    stop("smiles must be a character vector or list")
  }

  handle <- curl::new_handle(
    timeout = as.integer(timeout),
    followlocation = 1L
  )
  base_url <- "https://npclassifier.gnps2.org/classify?smiles="

  na_row <- function(q) {
    data.frame(
      query = q,
      pathway = NA_character_,
      superclass = NA_character_,
      class = NA_character_,
      glycoside = NA,
      stringsAsFactors = FALSE
    )
  }

  smiles_chr <- vapply(
    smiles,
    function(x) if (length(x) == 1L) as.character(x) else NA_character_,
    character(1L)
  )
  valid_mask <- !is.na(smiles_chr) & nzchar(trimws(smiles_chr))
  unique_valid <- unique(smiles_chr[valid_mask])
  n_u <- length(unique_valid)
  fail_msgs <- character(n_u)
  n_fail <- 0L
  cache_res <- vector("list", n_u)
  names(cache_res) <- unique_valid

  for (i in seq_len(n_u)) {
    s <- unique_valid[[i]]
    res <- tryCatch(
      {
        url_id <- paste0(base_url, curl::curl_escape(s))
        resp <- curl::curl_fetch_memory(url_id, handle = handle)
        if (resp$status_code >= 400L) {
          stop("HTTP error ", resp$status_code)
        }
        result <- jsonlite::fromJSON(rawToChar(resp$content))
        lineage <- npclassifier_lineage(
          pathways = as.character(unlist(result$pathway_results)),
          superclasses = as.character(unlist(result$superclass_results)),
          classes = as.character(unlist(result$class_results))
        )
        list(
          ok = TRUE,
          row = data.frame(
            query = s,
            pathway = lineage[[1L]],
            superclass = lineage[[2L]],
            class = lineage[[3L]],
            glycoside = as.logical(c(unlist(result$isglycoside), NA)[[1L]]),
            stringsAsFactors = FALSE
          )
        )
      },
      error = function(e) {
        list(ok = FALSE, msg = conditionMessage(e), row = na_row(s))
      }
    )
    if (!res$ok) {
      n_fail <- n_fail + 1L
      fail_msgs[[n_fail]] <- res$msg
    }
    cache_res[[i]] <- res$row
  }

  if (n_fail > 0L) {
    warning(
      sprintf(
        "NPClassifier failed for %d of %d SMILES (first error: %s); ",
        n_fail,
        n_u,
        fail_msgs[[1L]]
      ),
      "these rows have NA classification and are retried on the next run",
      call. = FALSE
    )
  }

  lapply(seq_along(smiles_chr), function(idx) {
    if (!valid_mask[[idx]]) {
      na_row(smiles_chr[[idx]])
    } else {
      cache_res[[smiles_chr[[idx]]]]
    }
  })
}
