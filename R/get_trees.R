#' @noRd
fetch_otl_induced_subtree <- function(ids_int, timeout = 30L) {
  h <- curl::new_handle(timeout = as.integer(timeout), followlocation = 1L)
  curl::handle_setheaders(h, "Content-Type" = "application/json")
  url <- "https://api.opentreeoflife.org/v3/tree_of_life/induced_subtree"
  post_ids <- function(ids) {
    curl::handle_setopt(
      h,
      postfields = jsonlite::toJSON(list(ott_ids = ids), auto_unbox = TRUE)
    )
    resp <- curl::curl_fetch_memory(url, handle = h)
    body <- tryCatch(
      jsonlite::fromJSON(rawToChar(resp$content)),
      error = function(e) {
        stop(
          "Open Tree of Life returned invalid JSON (HTTP ",
          resp$status_code,
          "): ",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )
    if (!is.list(body)) {
      stop(
        "Open Tree of Life returned invalid JSON payload (HTTP ",
        resp$status_code,
        ")",
        call. = FALSE
      )
    }
    list(status_code = resp$status_code, body = body)
  }
  res <- post_ids(ids_int)
  ids_clean <- ids_int
  if (res$status_code == 400L && !is.null(res$body$unknown)) {
    bad_ids <- parse_integer_clean(
      sub("^ott", "", names(res$body$unknown)),
      warn_context = "fetch_otl_induced_subtree(unknown)"
    )
    bad_ids <- bad_ids[!is.na(bad_ids)]
    ids_clean <- setdiff(ids_int, bad_ids)
    if (length(ids_clean) < 2L) {
      return(list(
        status_code = res$status_code,
        body = res$body,
        ids_clean = ids_clean,
        broken = character()
      ))
    }
    res <- post_ids(ids_clean)
  }
  broken <- if (length(res$body$broken) > 0L) {
    sub("^ott", "", names(res$body$broken))
  } else {
    character()
  }
  list(
    status_code = res$status_code,
    body = res$body,
    ids_clean = ids_clean,
    broken = broken
  )
}

#' @noRd
query_otl_induced <- function(ids_int) {
  ids_int <- unique(parse_integer_clean(ids_int))
  ids_int <- ids_int[!is.na(ids_int)]
  if (length(ids_int) < 2L) {
    return(list(
      tree = NULL,
      broken = character(),
      error = "fewer than 2 valid OTT IDs"
    ))
  }
  primary <- tryCatch(
    list(ok = TRUE, res = fetch_otl_induced_subtree(ids_int, timeout = 30L)),
    error = function(e) list(ok = FALSE, msg = conditionMessage(e))
  )
  if (primary$ok) {
    res <- primary$res
    if (length(res$ids_clean) < 2L) {
      return(list(
        tree = NULL,
        broken = res$broken,
        error = "fewer than 2 valid OTT IDs after pruning unknown IDs"
      ))
    }
    if (res$status_code >= 400L || is.null(res$body$newick)) {
      return(list(
        tree = NULL,
        broken = res$broken,
        error = sprintf(
          "OTL v3 API returned HTTP %s without a Newick tree",
          res$status_code
        )
      ))
    }
    tr <- ape::read.tree(text = res$body$newick)
    if (inherits(tr, "phylo")) {
      tr <- ape::collapse.singles(tr)
      return(list(tree = tr, broken = res$broken, error = NULL))
    }
    return(list(
      tree = NULL,
      broken = res$broken,
      error = "OTL v3 API returned an unparseable Newick string"
    ))
  }
  fallback <- tryCatch(
    list(ok = TRUE, tree = rotl::tol_induced_subtree(ids_int)),
    error = function(e2) list(ok = FALSE, msg = conditionMessage(e2))
  )
  if (fallback$ok && inherits(fallback$tree, "phylo")) {
    return(list(
      tree = ape::collapse.singles(fallback$tree),
      broken = character(),
      error = NULL
    ))
  }
  fallback_msg <- if (fallback$ok) {
    "did not return a phylo object"
  } else {
    fallback$msg
  }
  list(
    tree = NULL,
    broken = character(),
    error = sprintf(
      "OTL v3 API failed (%s); rotl fallback failed (%s)",
      primary$msg,
      fallback_msg
    )
  )
}

#' @noRd
extract_tip_ott <- function(labels) {
  labels <- gsub("^'+|'+$", "", as.character(labels))
  has_ott <- grepl("(?:^|[_ ])ott([0-9]+)$", labels)
  ifelse(
    has_ott,
    sub(".*(?:^|[_ ])ott([0-9]+)$", "\\1", labels),
    NA_character_
  )
}

#' @noRd
build_placeholder_tree <- function(ott_ids_subset, df_frame) {
  ott_ids_subset <- normalize_ott_ids(ott_ids_subset)
  ott_ids_subset <- unique(ott_ids_subset[!is.na(ott_ids_subset)])
  if (length(ott_ids_subset) == 0L) {
    return(ape::read.tree(text = "(A);"))
  }
  tip_labels <- df_frame$taxon_name[
    match(ott_ids_subset, normalize_ott_ids(df_frame$taxon_id_ott))
  ]
  tip_labels[is.na(tip_labels)] <- ott_ids_subset[is.na(tip_labels)]
  if (length(ott_ids_subset) == 1L) {
    tree <- ape::read.tree(text = "(A);")
    tree$tip.label <- tip_labels[1L]
  } else {
    tree <- ape::stree(length(ott_ids_subset), "star")
    tree$tip.label <- tip_labels
  }
  tree$tip_id_ott <- ott_ids_subset
  tree
}

#' @noRd
build_taxon_lookup <- function(df_counted) {
  cpd_ord <- ifelse(
    is.finite(df_counted$compounds_count),
    df_counted$compounds_count,
    0
  )
  eth_ord <- ifelse(
    is.finite(df_counted$ethnobotanical_count),
    df_counted$ethnobotanical_count,
    0
  )
  sp_ord <- if ("species_count" %in% names(df_counted)) {
    ifelse(is.finite(df_counted$species_count), df_counted$species_count, 0)
  } else {
    rep(0L, nrow(df_counted))
  }
  ord_lookup <- order(
    -(cpd_ord + eth_ord),
    -sp_ord,
    as.character(df_counted$taxon_name)
  )
  df_sorted <- df_counted[ord_lookup, , drop = FALSE]

  df_lookup <- data.frame(
    taxon_name = as.character(df_sorted$taxon_name),
    taxon_id_ott = normalize_ott_ids(df_sorted$taxon_id_ott),
    exemplar_ott_id = if ("exemplar_ott_id" %in% names(df_sorted)) {
      normalize_ott_ids(df_sorted$exemplar_ott_id)
    } else {
      rep(NA_character_, nrow(df_sorted))
    },
    stringsAsFactors = FALSE
  )
  df_lookup <- df_lookup[
    !is.na(df_lookup$taxon_name) & nzchar(df_lookup$taxon_name),
    ,
    drop = FALSE
  ]
  df_lookup <- df_lookup[!duplicated(df_lookup$taxon_name), , drop = FALSE]
  has_ott_id <- !is.na(df_lookup$taxon_id_ott)
  df_lookup[!has_ott_id | !duplicated(df_lookup$taxon_id_ott), , drop = FALSE]
}

#' @noRd
resolve_otl_subtree <- function(
  ott_ids_subset,
  fallback_labels,
  df_lookup,
  df_counted,
  taxon_name,
  otl_state,
  family_ott_ids = character()
) {
  ott_ids_subset <- normalize_ott_ids(ott_ids_subset)
  ott_ids_subset <- unique(ott_ids_subset[!is.na(ott_ids_subset)])
  fallback_labels <- unique(
    as.character(fallback_labels[
      !is.na(fallback_labels) & nzchar(fallback_labels)
    ])
  )

  if (length(ott_ids_subset) == 0L && length(fallback_labels) == 0L) {
    return(build_placeholder_tree(character(), df_counted))
  }

  sub_map <- df_lookup[
    df_lookup$taxon_id_ott %in%
      ott_ids_subset |
      df_lookup$taxon_name %in% fallback_labels,
    ,
    drop = FALSE
  ]
  if (nrow(sub_map) == 0L) {
    sub_map <- data.frame(
      taxon_name = ott_ids_subset,
      taxon_id_ott = ott_ids_subset,
      exemplar_ott_id = NA_character_,
      stringsAsFactors = FALSE
    )
  }
  sub_map$query_ott <- sub_map$taxon_id_ott
  no_ott <- is.na(sub_map$query_ott)
  sub_map$query_ott[no_ott] <- sub_map$exemplar_ott_id[no_ott]

  q_int <- parse_integer_clean(sub_map$query_ott)
  res1 <- query_otl_induced(q_int[!is.na(q_int)])

  for (iter in 1:2) {
    if (is.null(res1$tree) || !inherits(res1$tree, "phylo")) {
      break
    }
    tip_otts1 <- extract_tip_ott(res1$tree$tip.label)
    missing_in_tr <- !(sub_map$query_ott %in% tip_otts1) |
      (sub_map$query_ott %in% res1$broken) |
      (length(family_ott_ids) > 0L & !(sub_map$query_ott %in% family_ott_ids))
    can_swap <- missing_in_tr &
      !is.na(sub_map$exemplar_ott_id) &
      sub_map$exemplar_ott_id != sub_map$query_ott
    if (!any(can_swap)) {
      break
    }
    sub_map$query_ott[can_swap] <- sub_map$exemplar_ott_id[can_swap]
    q_int2 <- parse_integer_clean(sub_map$query_ott)
    res2 <- query_otl_induced(q_int2[!is.na(q_int2)])
    if (!is.null(res2$tree) && inherits(res2$tree, "phylo")) {
      res1 <- res2
    } else {
      break
    }
  }

  if (is.null(res1$tree) || !inherits(res1$tree, "phylo")) {
    reason <- res1$error %||% "unknown error"
    logger::log_warn(
      "Failed to build Open Tree of Life subtree for ",
      taxon_name,
      " (",
      reason,
      "); falling back to a star tree containing all requested IDs."
    )
    warning(
      sprintf(
        "Failed to build Open Tree of Life subtree for '%s' (%s); falling back to a star tree.",
        taxon_name,
        reason
      ),
      call. = FALSE
    )
    otl_state$failed <- TRUE
    return(build_placeholder_tree(ott_ids_subset, df_counted))
  }

  tree_result <- drop_tips_outside_family(res1$tree, family_ott_ids)
  tip_otts <- extract_tip_ott(tree_result$tip.label)
  raw_lbl <- gsub("^'+|'+$", "", as.character(tree_result$tip.label))
  clean_lbl <- gsub(
    "_",
    " ",
    sub("[_ ]ott[0-9]+$", "", raw_lbl),
    fixed = TRUE
  )
  idx_match <- match(
    tip_otts,
    sub_map$query_ott,
    incomparables = NA_character_
  )
  # When multiple taxon_names share the same OTT ID, prefer the one matching
  # Open Tree of Life's cleaned tip label over an arbitrary alphabetical tie.
  dup_otts <- unique(sub_map$query_ott[
    !is.na(sub_map$query_ott) & duplicated(sub_map$query_ott)
  ])
  if (length(dup_otts) > 0L) {
    dup_rows <- which(
      !is.na(sub_map$query_ott) & sub_map$query_ott %in% dup_otts
    )
    dup_groups <- split(dup_rows, sub_map$query_ott[dup_rows])
    for (ti in which(!is.na(tip_otts) & tip_otts %in% dup_otts)) {
      cand <- dup_groups[[tip_otts[[ti]]]]
      lbl_hits <- cand[sub_map$taxon_name[cand] == clean_lbl[[ti]]]
      if (length(lbl_hits) == 0L) {
        lbl_hits <- cand[
          gsub("_", " ", sub_map$taxon_name[cand], fixed = TRUE) ==
            clean_lbl[[ti]]
        ]
      }
      if (length(lbl_hits) > 0L) {
        idx_match[[ti]] <- lbl_hits[[1L]]
      }
    }
  }
  matched_names <- sub_map$taxon_name[idx_match]
  matched_orig_otts <- sub_map$taxon_id_ott[idx_match]

  unresolved_tips <- is.na(matched_names)
  if (any(unresolved_tips)) {
    idx_lbl <- match(
      clean_lbl[unresolved_tips],
      sub_map$taxon_name,
      incomparables = NA_character_
    )
    matched_names[unresolved_tips] <- ifelse(
      !is.na(idx_lbl),
      sub_map$taxon_name[idx_lbl],
      clean_lbl[unresolved_tips]
    )
    matched_orig_otts[unresolved_tips] <- ifelse(
      !is.na(idx_lbl),
      sub_map$taxon_id_ott[idx_lbl],
      tip_otts[unresolved_tips]
    )
  }

  tree_result$tip.label <- as.character(matched_names)
  tree_result$tip_id_ott <- as.character(matched_orig_otts)
  tree_result
}

#' OTT IDs of a taxon and all its subtaxa in the Open Tree of Life taxonomy
#'
#' @param ott_id OTT ID of the taxon.
#' @return Character vector of OTT IDs.
#' @noRd
fetch_otl_taxonomy_ids <- function(ott_id, timeout = 60L) {
  h <- curl::new_handle(timeout = as.integer(timeout), followlocation = 1L)
  curl::handle_setheaders(h, "Content-Type" = "application/json")
  curl::handle_setopt(
    h,
    postfields = jsonlite::toJSON(
      list(ott_id = as.integer(ott_id), label_format = "id"),
      auto_unbox = TRUE
    )
  )
  resp <- curl::curl_fetch_memory(
    "https://api.opentreeoflife.org/v3/taxonomy/subtree",
    handle = h
  )
  newick <- jsonlite::fromJSON(rawToChar(resp$content))$newick
  if (resp$status_code >= 400L || is.null(newick)) {
    stop(
      "Open Tree of Life returned no taxonomy for OTT ID ",
      ott_id,
      " (HTTP ",
      resp$status_code,
      ")",
      call. = FALSE
    )
  }
  unique(regmatches(newick, gregexpr("(?<=ott)[0-9]+", newick, perl = TRUE))[[
    1L
  ]])
}

#' Drop tips that are not placed within the family
#'
#' Two kinds of tips of an induced subtree do not belong to the family clade.
#' A tip whose OTT taxon is not in the family's Open Tree taxonomy is another
#' taxon, typically a homonym reached through a wrong OTT ID in Wikidata. A tip
#' that the synthetic tree attaches above the family hangs off an internal node
#' labeled with a taxon that is not in the family's taxonomy: of the lineages
#' below such a node, those holding no labeled node of the family are dropped,
#' and nothing is dropped below a node none of whose lineages holds one.
#' Runs in O(N) time by propagating `holds_family` bottom-up in postorder,
#' short-circuiting when no cut edge exists, and propagating `is_cut_node`
#' top-down in reverse postorder without `ape::prop.part()`.
#'
#' @param tree `phylo` with Open Tree labels (`<name>_ott<ID>`,
#' `mrcaott<ID>ott<ID>`).
#' @param family_ott_ids Character. OTT IDs of the family and its subtaxa in
#' the Open Tree taxonomy; nothing is dropped when empty.
#'
#' @return `tree` without the dropped tips.
#' @noRd
drop_tips_outside_family <- function(tree, family_ott_ids) {
  if (length(family_ott_ids) == 0L) {
    return(tree)
  }
  n_tips <- ape::Ntip(tree)
  n_nodes <- ape::Nnode(tree)
  total_nodes <- n_tips + n_nodes
  other_taxon <- which(!extract_tip_ott(tree$tip.label) %in% family_ott_ids)
  node_ott <- extract_tip_ott(tree$node.label %||% rep("", n_nodes))
  is_taxon <- !is.na(node_ott)
  in_family <- is_taxon & node_ott %in% family_ott_ids
  holds_family <- c(rep(FALSE, n_tips), in_family)
  edges <- ape::reorder.phylo(tree, "postorder")$edge
  for (i in seq_len(nrow(edges))) {
    if (holds_family[edges[i, 2L]]) {
      holds_family[edges[i, 1L]] <- TRUE
    }
  }
  above <- n_tips + which(is_taxon & !in_family)
  cut <- edges[, 1L] %in%
    above &
    holds_family[edges[, 1L]] &
    !holds_family[edges[, 2L]]
  if (!any(cut)) {
    return(drop_tree_tips(tree, other_taxon))
  }
  # Propagate cut clades top-down in reverse postorder (O(N), zero prop.part)
  is_cut_node <- logical(total_nodes)
  is_cut_node[edges[cut, 2L]] <- TRUE
  for (i in seq.int(nrow(edges), 1L, by = -1L)) {
    if (is_cut_node[edges[i, 1L]]) {
      is_cut_node[edges[i, 2L]] <- TRUE
    }
  }
  drop_tree_tips(tree, c(other_taxon, which(is_cut_node[seq_len(n_tips)])))
}

#' Taxa with a compound or a use that are not tips of the tree
#' @noRd
taxa_missing_from_tree <- function(df_counted, tree) {
  has_record <- (is.finite(df_counted$compounds_count) &
    df_counted$compounds_count > 0) |
    (is.finite(df_counted$ethnobotanical_count) &
      df_counted$ethnobotanical_count > 0)
  in_tree <- as.character(df_counted$taxon_name) %in% tree$tip.label
  if (!is.null(tree$tip_id_ott) && "taxon_id_ott" %in% names(df_counted)) {
    tip_ott <- normalize_ott_ids(tree$tip_id_ott)
    row_ott <- normalize_ott_ids(df_counted$taxon_id_ott)
    in_tree <- in_tree | (!is.na(row_ott) & row_ott %in% tip_ott)
  }
  df_counted[has_record & !in_tree, , drop = FALSE]
}

#' Build full and phytochemical trees from Open Tree of Life OTT IDs
#'
#' Resolves paraphyletic/broken genus nodes via exemplar species OTT IDs when
#' available and matches returned Newick tips by their exact `_ott<ID>` suffix.
#' With `family_ott_id`, taxa outside the family's Open Tree taxonomy are
#' replaced by their exemplar species when it lies within it, and tips not
#' placed within the family are dropped (`drop_tips_outside_family()`). On
#' query failure, returns a star-tree fallback flagged with
#' `attr(, "otl_failed") = TRUE`.
#'
#' @noRd
get_trees <- function(
  ott_ids,
  df_counted,
  taxon_name,
  family_ott_id = NA_character_
) {
  if (!(is.numeric(ott_ids) || is.character(ott_ids))) {
    stop("ott_ids must be numeric or character (integer vector of OTT IDs)")
  }
  if (!is.data.frame(df_counted)) {
    stop("df_counted must be a data.frame")
  }
  if (!is_nonempty_scalar_char(taxon_name)) {
    stop("taxon_name must be a single non-empty character string")
  }
  required_cols <- c("taxon_id_ott", "compounds_count", "ethnobotanical_count")
  if (!all(required_cols %in% names(df_counted))) {
    stop(
      "df_counted must contain columns: ",
      paste(required_cols, collapse = ", ")
    )
  }

  ott_ids_normalized <- normalize_ott_ids(ott_ids)
  otl_state <- new.env(parent = emptyenv())
  otl_state$failed <- FALSE

  if (all(is.na(ott_ids_normalized))) {
    tree_taxa_full <- build_placeholder_tree(character(), df_counted)
    tree_taxa_phyto <- build_placeholder_tree(character(), df_counted)
    return(list(
      taxa_not_in_tree = taxa_missing_from_tree(df_counted, tree_taxa_full),
      tree_taxa_full = tree_taxa_full,
      tree_taxa_phyto = tree_taxa_phyto
    ))
  }

  family_ott_ids <- if (is.na(family_ott_id)) {
    character()
  } else {
    tryCatch(
      fetch_otl_taxonomy_ids(family_ott_id),
      error = function(e) {
        warning(
          sprintf(
            "Failed to fetch the Open Tree of Life taxonomy of '%s' (%s); tips outside the family are kept.",
            taxon_name,
            conditionMessage(e)
          ),
          call. = FALSE
        )
        otl_state$failed <- TRUE
        character()
      }
    )
  }

  df_lookup <- build_taxon_lookup(df_counted)
  tree_query_ids <- unique(ott_ids_normalized)
  phyto_mask <- (is.finite(df_counted$compounds_count) &
    df_counted$compounds_count >= 1) |
    (is.finite(df_counted$ethnobotanical_count) &
      df_counted$ethnobotanical_count >= 1)
  phyto_taxa_ids <- normalize_ott_ids(df_counted$taxon_id_ott[phyto_mask])
  phyto_labels <- unique(
    as.character(df_counted$taxon_name[
      phyto_mask &
        !is.na(df_counted$taxon_name) &
        nzchar(df_counted$taxon_name)
    ])
  )

  resolve_family_subtree <- function(query_ids) {
    resolve_otl_subtree(
      query_ids,
      fallback_labels = phyto_labels,
      df_lookup = df_lookup,
      df_counted = df_counted,
      taxon_name = taxon_name,
      otl_state = otl_state,
      family_ott_ids = family_ott_ids
    )
  }
  tree_taxa_full <- resolve_family_subtree(tree_query_ids)

  phyto_query_ids <- tree_query_ids[tree_query_ids %in% phyto_taxa_ids]
  tree_taxa_phyto <- if (
    !otl_state$failed && setequal(phyto_query_ids, tree_query_ids)
  ) {
    tree_taxa_full
  } else {
    resolve_family_subtree(phyto_query_ids)
  }

  result <- list(
    taxa_not_in_tree = taxa_missing_from_tree(df_counted, tree_taxa_full),
    tree_taxa_full = tree_taxa_full,
    tree_taxa_phyto = tree_taxa_phyto
  )
  if (otl_state$failed) {
    attr(result, "otl_failed") <- TRUE
  }
  result
}
