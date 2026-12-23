#' Collapse compound-taxon pairs to connectivity layers
#'
#' Adds `connectivity_layer` (first InChIKey block, constitution without
#' stereochemistry, isotopes, or protonation) and keeps one row per
#' `taxon` x `connectivity_layer`: the row with the lexicographically smallest
#' `compound_inchikey`, then `compound`, so the result does not depend on input
#' row order.
#'
#' @param df Data frame with `compound`, `compound_inchikey`, and `taxon`.
#'
#' @return `df` with `connectivity_layer`, one row per taxon and layer.
#' @noRd
collapse_to_connectivity <- function(df) {
  df |>
    tidytable::mutate(
      connectivity_layer = sub("-.*", "", compound_inchikey)
    ) |>
    tidytable::arrange(
      taxon,
      connectivity_layer,
      compound_inchikey,
      compound
    ) |>
    tidytable::distinct(taxon, connectivity_layer, .keep_all = TRUE)
}

#' Connectivity-layer enrichment of a family against LOTUS
#'
#' For each connectivity layer (first InChIKey block) reported in the family,
#' builds the 2 x 2 table of taxa with at least one compound: `a` family taxa
#' with the layer, `b` outside taxa with it, `c = N_family - a`,
#' `d = N_outside - b`. `p_val` is the one-sided hypergeometric upper tail
#' `P(X >= a)`, equal to Fisher's exact test with `alternative = "greater"`;
#' `q_val` is the Benjamini-Hochberg adjustment over all family layers;
#' `log2_or` is the Haldane-Anscombe odds ratio
#' `log2((a + 0.5)(d + 0.5) / ((b + 0.5)(c + 0.5)))`.
#'
#' @param family_pairs Data frame with `taxon` and `connectivity_layer` for
#' the family.
#' @param outside_pairs Data frame with `taxon` and `connectivity_layer` for
#' taxa outside the family.
#'
#' @return A data frame with `connectivity_layer`, `a_taxa`, `b_taxa`,
#' `c_taxa`, `d_taxa`, `log2_or`, `p_val`, `q_val`.
#' @noRd
connectivity_enrichment <- function(family_pairs, outside_pairs) {
  clean_pairs <- function(df) {
    df |>
      tidytable::filter(
        !is.na(taxon) &
          nzchar(trimws(as.character(taxon))) &
          !is.na(connectivity_layer) &
          nzchar(trimws(as.character(connectivity_layer)))
      )
  }
  family_pairs <- clean_pairs(family_pairs)
  outside_pairs <- clean_pairs(outside_pairs)
  n_fam_taxa <- length(unique(family_pairs$taxon))
  n_out_taxa <- length(unique(outside_pairs$taxon))
  fam <- family_pairs |>
    tidytable::summarize(
      a_taxa = tidytable::n_distinct(taxon),
      .by = connectivity_layer
    )
  out <- outside_pairs |>
    tidytable::filter(connectivity_layer %in% fam$connectivity_layer) |>
    tidytable::summarize(
      b_taxa = tidytable::n_distinct(taxon),
      .by = connectivity_layer
    )
  fam |>
    tidytable::left_join(out, by = "connectivity_layer") |>
    tidytable::mutate(
      b_taxa = tidytable::replace_na(b_taxa, 0L),
      c_taxa = n_fam_taxa - a_taxa,
      d_taxa = n_out_taxa - b_taxa,
      log2_or = log2(
        ((a_taxa + 0.5) * (d_taxa + 0.5)) / ((b_taxa + 0.5) * (c_taxa + 0.5))
      ),
      p_val = stats::phyper(
        q = a_taxa - 1L,
        m = a_taxa + b_taxa,
        n = c_taxa + d_taxa,
        k = n_fam_taxa,
        lower.tail = FALSE
      ),
      q_val = stats::p.adjust(p_val, method = "BH")
    ) |>
    as.data.frame()
}

#' Exemplar species candidates per genus
#'
#' Species with an OTT ID, at most `n` per genus, taken in increasing numeric
#' OTT ID order so the selection does not depend on input row order.
#'
#' @param spe_df Data frame with `generic_epithet` and `taxon_id_ott`.
#' @param n Integer. Candidates per genus.
#'
#' @return Data frame of candidate rows ordered by genus and OTT ID.
#' @noRd
exemplar_candidates <- function(spe_df, n) {
  spe_df <- as.data.frame(spe_df)
  spe_df <- spe_df[!is.na(spe_df$taxon_id_ott), , drop = FALSE]
  spe_df <- spe_df[
    order(spe_df$generic_epithet, parse_integer_clean(spe_df$taxon_id_ott)),
    ,
    drop = FALSE
  ]
  keep <- stats::ave(
    seq_len(nrow(spe_df)),
    spe_df$generic_epithet,
    FUN = seq_along
  ) <=
    n
  out <- spe_df[keep, , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Compound richness residuals
#'
#' OLS residuals of `log10(compounds_count + 1)` on
#' `log10(species_count + 1)` across genera, rounded to 4 decimals. Genera with
#' `species_count = 0` have no known species, are left out of the fit, and get
#' `NA`. All values are `NA` when fewer than two genera with known species
#' remain or their species counts do not vary.
#'
#' @param compounds_count Numeric. Connectivity layers per genus.
#' @param species_count Numeric. Known species per genus.
#'
#' @return Numeric vector of residuals (`log10` units).
#' @noRd
compounds_residual <- function(compounds_count, species_count) {
  stopifnot(length(compounds_count) == length(species_count))
  out <- rep(NA_real_, length(compounds_count))
  fit_rows <- is.finite(compounds_count) &
    compounds_count >= 0 &
    is.finite(species_count) &
    species_count > 0
  y <- log10(compounds_count[fit_rows] + 1)
  x <- log10(species_count[fit_rows] + 1)
  if (length(x) < 2L || stats::sd(x) == 0) {
    return(out)
  }
  out[fit_rows] <- round(unname(stats::lm.fit(cbind(1, x), y)$residuals), 4L)
  out
}

#' @noRd
map_compounds_to_genera <- function(
  df,
  taxa_gen,
  taxa_spe,
  taxa_var,
  taxa_subsp = NULL,
  taxa_form = NULL
) {
  out <- df |>
    tidytable::inner_join(taxa_gen, by = "taxon") |>
    tidytable::rename(generic_epithet = taxon_name)
  for (sub_tbl in list(taxa_spe, taxa_var, taxa_subsp, taxa_form)) {
    if (!is.null(sub_tbl) && nrow(sub_tbl) > 0L) {
      out <- tidytable::bind_rows(
        out,
        df |> tidytable::inner_join(sub_tbl, by = "taxon")
      )
    }
  }
  out
}

#' @noRd
compute_hill_diversity <- function(taxa_compounds_classes) {
  taxa_compounds_classes |>
    tidytable::mutate(cls_key = trimws(as.character(best_candidate_2))) |>
    tidytable::filter(
      !is.na(cls_key) &
        nzchar(cls_key) &
        cls_key != "Other" &
        !grepl("^not", cls_key, ignore.case = TRUE)
    ) |>
    tidytable::summarize(n_cls = tidytable::n(), .by = c(organism, cls_key)) |>
    tidytable::mutate(p_cls = n_cls / sum(n_cls), .by = organism) |>
    tidytable::summarize(
      shannon_diversity = round(-sum(p_cls * log(p_cls)), 4L),
      hill_q1 = round(exp(-sum(p_cls * log(p_cls))), 4L),
      .by = organism
    )
}

#' @noRd
aggregate_genus_counts <- function(
  taxa_gen_ott,
  taxa_spe_ott,
  taxa_infra_ott,
  taxa_compounds,
  table_ethnobotanical
) {
  taxa_gen_ott_cpd <- taxa_gen_ott |>
    tidytable::left_join(taxa_compounds, by = "taxon")

  taxa_spe_ott_cpd <- taxa_spe_ott |>
    tidytable::left_join(taxa_compounds, by = "taxon")

  taxa_infra_ott_cpd <- taxa_infra_ott |>
    tidytable::inner_join(taxa_compounds, by = "taxon")

  gen_base <- tidytable::distinct(
    taxa_gen_ott_cpd,
    taxon,
    taxon_name,
    taxon_id_ott
  )
  spe_counts_by_genus <- taxa_spe_ott |>
    tidytable::summarize(
      species_count = sum(!is.na(unique(taxon))),
      .by = generic_epithet
    )
  # compounds_count: distinct InChIKey connectivity layers across the genus, its
  # species and its infraspecific taxa
  cpd_counts_by_genus <- tidytable::bind_rows(
    tidytable::select(
      taxa_gen_ott_cpd,
      taxon,
      taxon_id_ott,
      taxon_name,
      connectivity_layer
    ),
    tidytable::inner_join(
      gen_base,
      tidytable::select(
        taxa_spe_ott_cpd,
        taxon_name = generic_epithet,
        connectivity_layer
      ),
      by = "taxon_name"
    ),
    tidytable::inner_join(
      gen_base,
      tidytable::select(
        taxa_infra_ott_cpd,
        taxon_name = generic_epithet,
        connectivity_layer
      ),
      by = "taxon_name"
    )
  ) |>
    tidytable::filter(!is.na(connectivity_layer)) |>
    tidytable::summarize(
      compounds_count = tidytable::n_distinct(connectivity_layer),
      .by = c(taxon, taxon_id_ott, taxon_name)
    )

  taxa_counted <- gen_base |>
    tidytable::left_join(
      cpd_counts_by_genus,
      by = c("taxon", "taxon_id_ott", "taxon_name")
    ) |>
    tidytable::left_join(
      spe_counts_by_genus,
      by = c("taxon_name" = "generic_epithet")
    ) |>
    tidytable::mutate(
      compounds_count = tidytable::replace_na(compounds_count, 0L),
      species_count = tidytable::replace_na(species_count, 0L)
    ) |>
    tidytable::relocate(taxon_name, .before = taxon_id_ott) |>
    tidytable::distinct()

  taxa_ethno <- taxa_spe_ott |>
    tidytable::select(generic_epithet, taxon_id_ott) |>
    tidytable::distinct() |>
    tidytable::inner_join(
      tidytable::distinct(table_ethnobotanical, taxon_id_ott),
      by = "taxon_id_ott"
    ) |>
    tidytable::summarize(
      ethnobotanical_count = tidytable::n_distinct(taxon_id_ott),
      .by = generic_epithet
    ) |>
    tidytable::rename(taxon_name = generic_epithet)

  taxa_ethno_counted <- taxa_counted |>
    tidytable::left_join(taxa_ethno, by = "taxon_name") |>
    tidytable::mutate(
      ethnobotanical_count = tidytable::replace_na(ethnobotanical_count, 0L)
    )

  list(
    taxa_gen_ott_cpd = taxa_gen_ott_cpd,
    taxa_spe_ott_cpd = taxa_spe_ott_cpd,
    taxa_infra_ott_cpd = taxa_infra_ott_cpd,
    taxa_ethno_counted = taxa_ethno_counted
  )
}

#' @noRd
aggregate_species_subset <- function(
  taxa_ethno_counted,
  taxa_spe_ott_cpd,
  table_ethnobotanical,
  taxa_wd,
  n_ethnobotanical_count_min,
  n_compounds_count_min
) {
  taxa_known <- taxa_ethno_counted |>
    tidytable::filter(
      ethnobotanical_count >= n_ethnobotanical_count_min |
        compounds_count >= n_compounds_count_min
    ) |>
    tidytable::select(-compounds_count) |>
    tidytable::inner_join(
      taxa_spe_ott_cpd |>
        tidytable::distinct(taxon, connectivity_layer, .keep_all = TRUE) |>
        tidytable::mutate(
          compounds_count = sum(!is.na(connectivity_layer)),
          .by = taxon
        ),
      by = c("taxon_name" = "generic_epithet")
    ) |>
    tidytable::left_join(
      table_ethnobotanical |>
        tidytable::select(-tidytable::any_of(c("taxon", "taxon_name"))),
      by = c("taxon_id_ott.y" = "taxon_id_ott")
    )

  taxa_known_sub <- taxa_known |>
    tidytable::filter(
      !is.na(compound_inchikey) | (!is.na(ethnobotanical) & ethnobotanical)
    ) |>
    tidytable::summarize(
      compounds_count = max(0L, as.integer(compounds_count), na.rm = TRUE),
      species_count = 1L,
      ethnobotanical_count = as.integer(any(
        !is.na(ethnobotanical) & ethnobotanical
      )),
      .by = c(taxon.y, taxon_id_ott.y)
    ) |>
    tidytable::rename(
      taxon = taxon.y,
      taxon_id_ott = taxon_id_ott.y
    ) |>
    tidytable::inner_join(
      taxa_wd |>
        tidytable::select(taxon, taxon_name) |>
        tidytable::arrange(taxon, taxon_name) |>
        tidytable::distinct(taxon, .keep_all = TRUE),
      by = "taxon"
    ) |>
    tidytable::relocate(taxon_name, .after = taxon) |>
    tidytable::distinct()

  list(taxa_known = taxa_known, taxa_known_sub = taxa_known_sub)
}

#' @noRd
resolve_exemplar_otts <- function(spe_df) {
  cand <- data.table::as.data.table(exemplar_candidates(spe_df, n = 4L))
  if (nrow(cand) == 0L) {
    return(data.frame(
      taxon_name = character(0),
      exemplar_ott_id = character(0),
      stringsAsFactors = FALSE
    ))
  }
  ids_u <- unique(parse_integer_clean(cand$taxon_id_ott))
  ids_u <- ids_u[!is.na(ids_u)]
  good_ids <- tryCatch(
    {
      res <- fetch_otl_induced_subtree(ids_u, timeout = 25L)
      if (!is.list(res) || is.null(res$ids_clean)) {
        stop(
          "Malformed response from fetch_otl_induced_subtree()",
          call. = FALSE
        )
      }
      setdiff(res$ids_clean, parse_integer_clean(res$broken))
    },
    error = function(e) {
      logger::log_warn(
        "Exemplar OTT ID check against Open Tree of Life failed (",
        conditionMessage(e),
        "); using the first candidate per genus unchecked"
      )
      ids_u
    }
  )
  cand_ok <- cand[parse_integer_clean(taxon_id_ott) %in% good_ids][,
    utils::head(.SD, 1L),
    by = generic_epithet
  ]
  data.frame(
    taxon_name = as.character(cand_ok$generic_epithet),
    exemplar_ott_id = as.character(cand_ok$taxon_id_ott),
    stringsAsFactors = FALSE
  )
}

#' @noRd
summarize_family_enrichment <- function(
  taxa_compounds,
  lotus_compounds,
  taxa_gen,
  taxa_spe,
  taxa_var,
  taxon_name,
  n_multiple_genera,
  taxa_subsp = NULL,
  taxa_form = NULL
) {
  n_connectivities <- taxa_compounds |>
    tidytable::distinct(connectivity_layer) |>
    nrow()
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
  lotus_outside <- lotus_compounds |>
    tidytable::anti_join(taxa_compounds, by = c("taxon" = "taxon"))
  taxa_compounds_specific <- taxa_compounds |>
    tidytable::anti_join(
      lotus_outside,
      by = c("connectivity_layer" = "connectivity_layer")
    )
  logger::log_info(
    "... ",
    taxa_compounds_specific |>
      tidytable::distinct(connectivity_layer) |>
      nrow(),
    " were specific to the family ..."
  )

  mapped_compounds <- map_compounds_to_genera(
    taxa_compounds,
    taxa_gen,
    taxa_spe,
    taxa_var,
    taxa_subsp = taxa_subsp,
    taxa_form = taxa_form
  )
  specific_layers <- unique(taxa_compounds_specific$connectivity_layer)
  taxa_compounds_specific_genus <- mapped_compounds |>
    tidytable::filter(connectivity_layer %in% specific_layers) |>
    tidytable::distinct(connectivity_layer, generic_epithet) |>
    tidytable::group_by(connectivity_layer) |>
    tidytable::count(sort = TRUE)
  logger::log_info(
    "... ... of which ",
    sum(taxa_compounds_specific_genus$n == 1L),
    " were specific to a genus within the family"
  )
  logger::log_info(
    "... ... of which ",
    sum(taxa_compounds_specific_genus$n > 1L),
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

  conn_genera <- mapped_compounds |>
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

  invisible(list(
    specific = taxa_compounds_specific,
    specific_genus = taxa_compounds_specific_genus,
    widespread = widespread_connectivities,
    enrichment = conn_enrichment,
    enriched_widespread = enriched_widespread
  ))
}
