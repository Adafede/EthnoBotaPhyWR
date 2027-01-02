#' The NPClassifier lineage on which the results of one response agree
#'
#' NPClassifier is a multi-label classifier: for one structure the API returns
#' every class, superclass and pathway it retains, as three unordered lists
#' without scores. Elements at the same position of the lists are unrelated, so
#' a lineage has to be rebuilt from the NPClassifier ontology
#' (`npclassifier_index`), in which a class has one or two superclasses and
#' pathways.
#'
#' The deepest level returned (classes, else superclasses, else pathways)
#' defines the candidates. Each candidate has the lineages the ontology gives
#' it, restricted to the superclasses and pathways the response also lists when
#' it lists any of them. A level is reported only where all unique candidates
#' agree:
#' - one unique class (including repeated identical tokens): its full lineage;
#' - several distinct classes of one superclass: that superclass and its
#'   pathway, the class is `NA`;
#' - several distinct classes of different superclasses and one pathway: that
#'   pathway;
#' - nothing in common: all `NA`.
#'
#' Where a candidate belongs to two superclasses or pathways and both remain,
#' the first the ontology lists is kept. A listed pathway or superclass that is
#' no parent of the candidates is not part of their lineage and is ignored.
#'
#' @param pathways,superclasses,classes Character vectors from one response.
#' @return Character vector `c(pathway, superclass, class)`, `NA` from the
#' level at which the results disagree. Errors when the deepest level holds a
#' name that is not in the bundled ontology.
#' @noRd
npclassifier_lineage <- function(pathways, superclasses, classes) {
  if (length(c(pathways, superclasses, classes)) == 0L) {
    return(rep(NA_character_, 3L))
  }
  idx <- npclassifier_index
  listed_or_all <- function(parents, listed) {
    hit <- parents[parents %in% listed]
    if (length(hit) > 0L) hit else parents
  }
  superclass_lineages <- function(candidate, superclass, within) {
    parents <- intersect(within, idx$superclass_pathway[[superclass]])
    parents <- listed_or_all(parents, pathways)
    data.frame(
      candidate = candidate,
      pathway = if (length(parents) > 0L) parents else NA_character_,
      superclass = superclass
    )
  }

  if (length(classes) > 0L) {
    candidates <- unique(classes)
    known <- names(idx$class_superclass)
    lineages <- function(x) {
      listed_or_all(idx$class_superclass[[x]], superclasses) |>
        lapply(\(s) superclass_lineages(x, s, idx$class_pathway[[x]])) |>
        tidytable::bind_rows()
    }
  } else if (length(superclasses) > 0L) {
    candidates <- unique(superclasses)
    known <- names(idx$superclass_pathway)
    lineages <- function(x) {
      superclass_lineages(x, x, idx$superclass_pathway[[x]])
    }
  } else {
    candidates <- unique(pathways)
    known <- unlist(idx$superclass_pathway)
    lineages <- function(x) {
      data.frame(candidate = x, pathway = x, superclass = NA_character_)
    }
  }
  if (!all(candidates %in% known)) {
    stop(
      "NPClassifier returned names that are not in the bundled ontology: ",
      toString(setdiff(candidates, known)),
      call. = FALSE
    )
  }
  rows <- tidytable::bind_rows(lapply(candidates, lineages))

  first_shared <- function(rows, col) {
    pairs <- unique(data.frame(candidate = rows$candidate, value = rows[[col]]))
    shared <- names(which(table(pairs$value) == length(candidates)))
    rows[[col]][rows[[col]] %in% shared][1L]
  }
  superclass <- first_shared(rows, "superclass")
  if (!is.na(superclass)) {
    # Computed outside `[`: there, `superclass` would be the column of `rows`
    through_superclass <- rows$superclass %in% superclass
    rows <- rows[through_superclass, ]
  }
  c(
    first_shared(rows, "pathway"),
    superclass,
    if (length(classes) > 0L && length(candidates) == 1L) {
      candidates
    } else {
      NA_character_
    }
  )
}

#' Classify SMILES strings via the NPClassifier API using a pooled curl handle
#'
#' Queries unique non-blank SMILES once and preserves input order and length.
#' Each SMILES gets the pathway, superclass and class on which the results of
#' the classifier agree (`npclassifier_lineage()`). Failed entries return `NA`
#' columns with a single summary warning.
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
