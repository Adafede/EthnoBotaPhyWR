## Vendored from cascade (https://github.com/adafede/cascade)
## Maintainer: Adriano Rutz <adafede@gmail.com>
##
## This function was vendored from cascade's R/prepare_hierarchy.R to
## avoid pulling in the full cascade dependency tree. It prepares
## NPClassifier taxonomy results into a hierarchical data structure for
## plotting.
##
## Adapted from cascade's hierarchy rollup utilities (R/hierarchy.R in
## adafede/cascade).

#' Transform NPClassifier annotations into a mass-conserving 3-level hierarchy
#'
#' Drops rows with missing `sample` or `species`, ranks top pathways (up to
#' `length(microshades)`) and top 4 named superclasses per pathway by marginal
#' abundance (deterministic tie-breaking), and evaluates fallback labels inside
#' `dt` on its rolled-up `pw` column. Overflow superclasses fold into
#' `"Other Other"` under `pw == "Other"` (staying within the 5-shade
#' `microshades_grey` palette) and into `"<Pathway> Other"` otherwise.
#' @param dataframe Data frame with NPClassifier candidate columns
#'   (`best_candidate_1`, `best_candidate_2`, `best_candidate_3`) and taxon
#'   identifiers (`sample`, `organism`, or `species`).
#' @return A `tidytable` with columns `parents`, `ids`, `labels`, `sample`,
#'   `species`, and `values` conserving total weight across all 3 levels.
#' @noRd
prepare_hierarchy <- function(dataframe) {
  df <- as.data.frame(dataframe, stringsAsFactors = FALSE)
  if (nrow(df) == 0L) {
    return(tidytable::tidytable(
      parents = character(0),
      ids = character(0),
      labels = character(0),
      sample = character(0),
      species = character(0),
      values = numeric(0)
    ))
  }

  clean_token <- function(x) {
    x <- trimws(as.character(x))
    bad <- is.na(x) |
      !nzchar(x) |
      grepl(
        "notAnnotated|notClassified|notConfident|^not",
        x,
        ignore.case = TRUE
      ) |
      x == "Other"
    ifelse(bad, NA_character_, x)
  }

  pw <- clean_token(df$best_candidate_1)
  pw[is.na(pw)] <- "Other"
  sc <- clean_token(df$best_candidate_2)
  cl <- clean_token(df$best_candidate_3)

  sample_col <- if ("sample" %in% names(df)) {
    as.character(df$sample)
  } else if ("organism" %in% names(df)) {
    as.character(df$organism)
  } else {
    as.character(df$species)
  }
  species_col <- if ("species" %in% names(df)) {
    as.character(df$species)
  } else {
    sample_col
  }
  w_col <- if ("weight" %in% names(df)) {
    parse_numeric_clean(
      df$weight,
      default = 1,
      min_val = 0,
      strict_min = TRUE,
      warn_context = "prepare_hierarchy(weight)"
    )
  } else {
    rep(1, nrow(df))
  }

  dt <- data.table::data.table(
    pw = pw,
    sc = sc,
    cl = cl,
    sample = sample_col,
    species = species_col,
    w = w_col
  )
  dt <- dt[!is.na(sample) & !is.na(species)]
  if (nrow(dt) == 0L) {
    return(tidytable::tidytable(
      parents = character(0),
      ids = character(0),
      labels = character(0),
      sample = character(0),
      species = character(0),
      values = numeric(0)
    ))
  }

  max_pws <- length(microshades)
  pw_totals <- dt[pw != "Other", .(tot = sum(w)), by = pw][order(-tot, pw)]
  top_pws <- utils::head(pw_totals$pw, max_pws)
  dt[
    !pw %in% top_pws,
    `:=`(
      sc = ifelse(pw == "Other", sc, paste("Other", pw)),
      pw = "Other"
    )
  ]

  sc_totals <- dt[!is.na(sc), .(tot = sum(w)), by = .(pw, sc)][
    order(pw, -tot, sc)
  ]
  sc_totals[, rnk := seq_len(.N), by = pw]
  top_sc <- sc_totals[rnk <= 4L, .(pw, sc, keep = TRUE)]

  dt <- merge(dt, top_sc, by = c("pw", "sc"), all.x = TRUE, sort = FALSE)
  dt[,
    sc_label := ifelse(
      !is.na(keep),
      sc,
      ifelse(pw == "Other", "Other Other", paste(pw, "Other"))
    )
  ]
  dt[,
    cl_label := ifelse(
      !is.na(cl) & cl != sc_label,
      cl,
      paste(sc_label, "Other")
    )
  ]
  dt[, sc_id := paste(pw, sc_label, sep = "-")]
  dt[, cl_id := paste(sc_label, cl_label, sep = "-")]

  lvl1 <- dt[,
    .(parents = "", values = sum(w)),
    by = .(ids = pw, labels = pw, sample, species)
  ]
  lvl2 <- dt[,
    .(values = sum(w)),
    by = .(parents = pw, ids = sc_id, labels = sc_label, sample, species)
  ]
  lvl3 <- dt[,
    .(values = sum(w)),
    by = .(parents = sc_id, ids = cl_id, labels = cl_label, sample, species)
  ]

  tidytable::bind_rows(lvl1, lvl2, lvl3) |>
    tidytable::filter(!is.na(sample))
}
