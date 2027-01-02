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

#' Connectivity-layer enrichment of a family against Wikidata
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

#' Map compound records at genus, species, and infraspecific ranks to genera
#'
#' Joins compound records against genus, species, variety, subspecies, and form
#' lookup tables, collecting matching chunks into a list for a single
#' `tidytable::bind_rows()` call.
#'
#' @param df Data frame containing `taxon` and compound columns.
#' @param taxa_gen Genus table (`taxon`, `taxon_name`).
#' @param taxa_spe,taxa_var,taxa_subsp,taxa_form Optional subrank tables
#'   mapping `taxon` to `generic_epithet`.
#' @return Combined table with `generic_epithet` populated for every matched
#'   compound record.
#' @noRd
map_compounds_to_genera <- function(
  df,
  taxa_gen,
  taxa_spe,
  taxa_var,
  taxa_subsp = NULL,
  taxa_form = NULL
) {
  chunks <- list(
    df |>
      tidytable::inner_join(taxa_gen, by = "taxon") |>
      tidytable::rename(generic_epithet = taxon_name)
  )
  for (sub_tbl in list(taxa_spe, taxa_var, taxa_subsp, taxa_form)) {
    if (!is.null(sub_tbl) && nrow(sub_tbl) > 0L) {
      chunks[[length(chunks) + 1L]] <- df |>
        tidytable::inner_join(sub_tbl, by = "taxon")
    }
  }
  if (length(chunks) == 1L) {
    chunks[[1L]]
  } else {
    tidytable::bind_rows(chunks)
  }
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

#' Canonicalize genus and cross-genus species OTT synonyms
#'
#' Collapses genus rows sharing `taxon_id_ott` to one canonical genus (preferring
#' the row with the most compounds and uses, then species count, then name and
#' QID), remaps synonym `generic_epithet`s, and assigns any species
#' `taxon_id_ott` shared across multiple genera to a single canonical genus
#' (preferring direct records on `taxon`, then membership in the canonical genus
#' table, then smaller QID, name, and QID string).
#'
#' @noRd
harmonize_ott_taxa <- function(
  taxa_gen_ott,
  taxa_spe_ott,
  genus_compounds,
  table_ethnobotanical
) {
  gen_df <- as.data.frame(taxa_gen_ott, stringsAsFactors = FALSE)
  spe_df <- as.data.frame(taxa_spe_ott, stringsAsFactors = FALSE)
  cpd_df <- as.data.frame(genus_compounds, stringsAsFactors = FALSE)
  eth_df <- as.data.frame(table_ethnobotanical, stringsAsFactors = FALSE)

  if ("taxon_id_ott" %in% names(gen_df)) {
    gen_df$taxon_id_ott <- normalize_ott_ids(gen_df$taxon_id_ott)
  }
  if ("taxon_id_ott" %in% names(spe_df)) {
    spe_df$taxon_id_ott <- normalize_ott_ids(spe_df$taxon_id_ott)
  }

  # 1. Collapse genus synonyms sharing taxon_id_ott
  if (nrow(gen_df) > 0L) {
    init_spe <- spe_df |>
      tidytable::summarize(
        .spe_n = tidytable::n_distinct(taxon_id_ott),
        .by = generic_epithet
      )
    init_cpd <- cpd_df |>
      tidytable::filter(!is.na(connectivity_layer)) |>
      tidytable::summarize(
        .cpd_n = tidytable::n_distinct(connectivity_layer),
        .by = generic_epithet
      )
    init_eth <- spe_df |>
      tidytable::select(generic_epithet, taxon_id_ott) |>
      tidytable::distinct() |>
      tidytable::inner_join(
        tidytable::distinct(eth_df, taxon_id_ott),
        by = "taxon_id_ott"
      ) |>
      tidytable::summarize(
        .eth_n = tidytable::n_distinct(taxon_id_ott),
        .by = generic_epithet
      )
    gen_scored <- gen_df |>
      tidytable::distinct(taxon, taxon_name, taxon_id_ott) |>
      tidytable::left_join(
        init_cpd,
        by = c("taxon_name" = "generic_epithet")
      ) |>
      tidytable::left_join(
        init_spe,
        by = c("taxon_name" = "generic_epithet")
      ) |>
      tidytable::left_join(
        init_eth,
        by = c("taxon_name" = "generic_epithet")
      ) |>
      tidytable::mutate(
        .cpd_n = tidytable::replace_na(.cpd_n, 0L),
        .spe_n = tidytable::replace_na(.spe_n, 0L),
        .eth_n = tidytable::replace_na(.eth_n, 0L),
        .score = -(.cpd_n + .eth_n)
      ) |>
      tidytable::arrange(.score, -.spe_n, taxon_name, taxon)

    has_gen_ott <- !is.na(gen_scored$taxon_id_ott)
    canon_gen_ott <- gen_scored[has_gen_ott, , drop = FALSE]
    canon_gen_ott <- canon_gen_ott[
      !duplicated(canon_gen_ott$taxon_id_ott),
      ,
      drop = FALSE
    ]
    canon_gen <- tidytable::bind_rows(
      canon_gen_ott,
      gen_scored[!has_gen_ott, , drop = FALSE]
    ) |>
      tidytable::select(taxon, taxon_name, taxon_id_ott) |>
      as.data.frame()

    syn_idx <- match(
      gen_df$taxon_id_ott,
      canon_gen_ott$taxon_id_ott,
      incomparables = NA_character_
    )
    gen_keys <- as.character(gen_df$taxon_name)
    gen_vals <- ifelse(
      !is.na(syn_idx),
      canon_gen_ott$taxon_name[syn_idx],
      gen_keys
    )
    remap_genus <- function(x) {
      xc <- as.character(x)
      m_idx <- match(xc, gen_keys, incomparables = NA_character_)
      ifelse(!is.na(m_idx), gen_vals[m_idx], xc)
    }
    if (nrow(spe_df) > 0L && "generic_epithet" %in% names(spe_df)) {
      spe_df$generic_epithet <- remap_genus(spe_df$generic_epithet)
    }
    if (nrow(cpd_df) > 0L && "generic_epithet" %in% names(cpd_df)) {
      cpd_df$generic_epithet <- remap_genus(cpd_df$generic_epithet)
    }
  } else {
    canon_gen <- gen_df
  }

  # 2. Assign cross-genus species OTT synonyms to one canonical genus
  if (nrow(spe_df) > 0L) {
    direct_eth_taxa <- unique(as.character(eth_df[["taxon"]]))
    direct_cpd <- if (
      all(c("taxon", "connectivity_layer") %in% names(cpd_df))
    ) {
      cpd_df |>
        tidytable::filter(!is.na(connectivity_layer)) |>
        tidytable::summarize(
          .direct_cpd = tidytable::n_distinct(connectivity_layer),
          .by = taxon
        )
    } else {
      data.frame(
        taxon = character(0L),
        .direct_cpd = integer(0L),
        stringsAsFactors = FALSE
      )
    }
    spe_scored <- spe_df |>
      tidytable::left_join(direct_cpd, by = "taxon") |>
      tidytable::mutate(
        .direct_cpd = tidytable::replace_na(.direct_cpd, 0L),
        .direct_eth = as.integer(taxon %in% direct_eth_taxa),
        .direct_score = -(.direct_cpd + .direct_eth),
        .in_gen = as.integer(generic_epithet %in% canon_gen$taxon_name),
        .qid_num = parse_numeric_clean(sub("^Q", "", taxon), default = Inf)
      ) |>
      tidytable::arrange(
        -.in_gen,
        .direct_score,
        .qid_num,
        generic_epithet,
        taxon
      )
    has_spe_ott <- !is.na(spe_scored$taxon_id_ott)
    canon_spe_ott <- spe_scored[has_spe_ott, , drop = FALSE]
    canon_spe_ott <- canon_spe_ott[
      !duplicated(canon_spe_ott$taxon_id_ott),
      ,
      drop = FALSE
    ]
    spe_mapped <- spe_df
    hit_idx <- match(
      spe_mapped$taxon_id_ott,
      canon_spe_ott$taxon_id_ott,
      incomparables = NA_character_
    )
    spe_mapped$generic_epithet <- ifelse(
      !is.na(hit_idx),
      canon_spe_ott$generic_epithet[hit_idx],
      spe_mapped$generic_epithet
    )
    if (nrow(cpd_df) > 0L && "taxon" %in% names(cpd_df)) {
      t_idx <- match(
        as.character(cpd_df$taxon),
        spe_df$taxon,
        incomparables = NA_character_
      )
      t_ott <- spe_df$taxon_id_ott[t_idx]
      hit_c_idx <- match(
        t_ott,
        canon_spe_ott$taxon_id_ott,
        incomparables = NA_character_
      )
      cpd_df$generic_epithet <- ifelse(
        !is.na(hit_c_idx),
        canon_spe_ott$generic_epithet[hit_c_idx],
        cpd_df$generic_epithet
      )
    }
  } else {
    spe_mapped <- spe_df
  }

  list(
    taxa_gen_ott = canon_gen,
    taxa_spe_ott = as.data.frame(spe_mapped, stringsAsFactors = FALSE),
    genus_compounds = as.data.frame(cpd_df, stringsAsFactors = FALSE)
  )
}

#' Species, uses and compounds per genus
#'
#' Genera, species and uses are each counted as distinct OTT IDs, so that
#' synonyms sharing an OTT ID collapse to one canonical taxon. Compounds are the
#' distinct InChIKey connectivity layers across the genus, its species,
#' nothospecies and infraspecific taxa (including nothotaxa), with or without an
#' OTT ID.
#'
#' @param taxa_gen_ott,taxa_spe_ott Genera and species with an OTT ID.
#' @param genus_compounds Output of `map_compounds_to_genera()`.
#' @param table_ethnobotanical Data frame with the `taxon_id_ott` of used taxa.
#' @param .harmonized Logical; `TRUE` when inputs were already passed through
#'   `harmonize_ott_taxa()`.
#'
#' @return One row per canonical OTT genus of `taxa_gen_ott`.
#' @noRd
aggregate_genus_counts <- function(
  taxa_gen_ott,
  taxa_spe_ott,
  genus_compounds,
  table_ethnobotanical,
  .harmonized = FALSE
) {
  if (!isTRUE(.harmonized)) {
    harm <- harmonize_ott_taxa(
      taxa_gen_ott = taxa_gen_ott,
      taxa_spe_ott = taxa_spe_ott,
      genus_compounds = genus_compounds,
      table_ethnobotanical = table_ethnobotanical
    )
    taxa_gen_ott <- harm$taxa_gen_ott
    taxa_spe_ott <- harm$taxa_spe_ott
    genus_compounds <- harm$genus_compounds
  }

  spe_counts_by_genus <- taxa_spe_ott |>
    tidytable::summarize(
      species_count = tidytable::n_distinct(taxon_id_ott),
      .by = generic_epithet
    )
  cpd_counts_by_genus <- genus_compounds |>
    tidytable::filter(!is.na(connectivity_layer)) |>
    tidytable::summarize(
      compounds_count = tidytable::n_distinct(connectivity_layer),
      .by = generic_epithet
    )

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

  taxa_gen_ott |>
    tidytable::distinct(taxon, taxon_name, taxon_id_ott) |>
    tidytable::left_join(
      cpd_counts_by_genus,
      by = c("taxon_name" = "generic_epithet")
    ) |>
    tidytable::left_join(
      spe_counts_by_genus,
      by = c("taxon_name" = "generic_epithet")
    ) |>
    tidytable::left_join(taxa_ethno, by = "taxon_name") |>
    tidytable::mutate(
      compounds_count = tidytable::replace_na(compounds_count, 0L),
      species_count = tidytable::replace_na(species_count, 0L),
      ethnobotanical_count = tidytable::replace_na(ethnobotanical_count, 0L)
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

  direct_eth_taxa <- unique(as.character(table_ethnobotanical[["taxon"]]))
  rep_taxa <- taxa_known |>
    tidytable::summarize(
      .direct_cpd = tidytable::n_distinct(connectivity_layer, na.rm = TRUE),
      .by = c(taxon_name, taxon.y, taxon_id_ott.y)
    ) |>
    tidytable::rename(
      canon_gen = taxon_name,
      taxon = taxon.y,
      taxon_id_ott = taxon_id_ott.y
    ) |>
    tidytable::left_join(
      taxa_wd |>
        tidytable::select(taxon, taxon_name),
      by = "taxon"
    ) |>
    tidytable::mutate(
      .direct_eth = as.integer(taxon %in% direct_eth_taxa),
      .direct_score = -(.direct_cpd + .direct_eth),
      .same_gen = -as.integer(
        sub(
          " .*",
          "",
          sub("^\u00d7\\s+", "\u00d7", trimws(as.character(taxon_name)))
        ) ==
          canon_gen
      ),
      .qid_num = parse_numeric_clean(sub("^Q", "", taxon), default = Inf)
    ) |>
    tidytable::arrange(
      taxon_id_ott,
      .direct_score,
      .same_gen,
      .qid_num,
      taxon_name,
      taxon
    ) |>
    tidytable::distinct(taxon_id_ott, .keep_all = TRUE) |>
    tidytable::select(taxon, taxon_name, taxon_id_ott)

  taxa_known_sub <- taxa_known |>
    tidytable::filter(
      !is.na(compound_inchikey) | (!is.na(ethnobotanical) & ethnobotanical)
    ) |>
    tidytable::summarize(
      compounds_count = tidytable::n_distinct(connectivity_layer, na.rm = TRUE),
      species_count = 1L,
      ethnobotanical_count = as.integer(any(
        !is.na(ethnobotanical) & ethnobotanical
      )),
      .by = taxon_id_ott.y
    ) |>
    tidytable::left_join(
      rep_taxa,
      by = c("taxon_id_ott.y" = "taxon_id_ott")
    ) |>
    tidytable::rename(taxon_id_ott = taxon_id_ott.y) |>
    tidytable::relocate(taxon, taxon_name, .before = taxon_id_ott) |>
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
      if (
        !is.null(res$status_code) &&
          (!is.finite(res$status_code) || res$status_code >= 400L)
      ) {
        stop(
          sprintf("Open Tree of Life returned HTTP %s", res$status_code),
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
  wikidata_compounds,
  taxa_gen,
  taxa_spe,
  taxa_var,
  taxon_name,
  n_multiple_genera,
  taxa_subsp = NULL,
  taxa_form = NULL,
  mapped_compounds = NULL
) {
  n_connectivities <- taxa_compounds |>
    tidytable::distinct(connectivity_layer) |>
    nrow()
  logger::log_info(
    "And ",
    wikidata_compounds |> tidytable::distinct(connectivity_layer) |> nrow(),
    " unique connectivities were found among all taxa in Wikidata"
  )
  logger::log_info(
    "Among the ",
    n_connectivities,
    " unique connectivities found in ",
    taxon_name,
    " ..."
  )
  outside_compounds <- wikidata_compounds |>
    tidytable::anti_join(taxa_compounds, by = c("taxon" = "taxon"))
  taxa_compounds_specific <- taxa_compounds |>
    tidytable::anti_join(
      outside_compounds,
      by = c("connectivity_layer" = "connectivity_layer")
    )
  logger::log_info(
    "... ",
    taxa_compounds_specific |>
      tidytable::distinct(connectivity_layer) |>
      nrow(),
    " were specific to the family ..."
  )

  if (is.null(mapped_compounds)) {
    mapped_compounds <- map_compounds_to_genera(
      taxa_compounds,
      taxa_gen,
      taxa_spe,
      taxa_var,
      taxa_subsp = taxa_subsp,
      taxa_form = taxa_form
    )
  }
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
  conn_enrichment <- connectivity_enrichment(
    taxa_compounds,
    outside_compounds
  ) |>
    tidytable::inner_join(conn_genera, by = "connectivity_layer") |>
    tidytable::arrange(-n_genera, -log2_or)
  enriched_widespread <- conn_enrichment |>
    tidytable::filter(
      n_genera >= n_multiple_genera & q_val < 0.05 & log2_or > 2
    )
  logger::log_info(
    "... Using hypergeometric enrichment (FDR q < 0.05, log2 OR > 2) vs all other taxa in Wikidata, ",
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
