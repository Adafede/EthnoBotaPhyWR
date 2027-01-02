#' @noRd
drop_tree_tips <- function(tree, tips) {
  if (length(tips) == 0L) {
    return(tree)
  }
  drop_idx <- if (is.character(tips)) {
    which(tree$tip.label %in% tips)
  } else {
    as.integer(tips)
  }
  drop_idx <- unique(drop_idx[!is.na(drop_idx) & drop_idx >= 1L])
  if (length(drop_idx) == 0L || length(drop_idx) >= length(tree$tip.label)) {
    return(tree)
  }
  if (
    !is.null(tree$tip_id_ott) &&
      length(tree$tip_id_ott) == length(tree$tip.label)
  ) {
    kept_ott <- tree$tip_id_ott[-drop_idx]
    tree <- ape::drop.tip(tree, tip = drop_idx)
    tree$tip_id_ott <- kept_ott
  } else {
    tree <- ape::drop.tip(tree, tip = drop_idx)
    tree$tip_id_ott <- NULL
  }
  tree
}

#' @noRd
scale_tip_sizes <- function(counts) {
  counts <- parse_numeric_clean(
    counts,
    default = 1,
    min_val = 1,
    warn_context = "scale_tip_sizes"
  )
  if (length(counts) == 0L) {
    return(numeric(0))
  }
  log10(counts)
}

#' @noRd
compute_tip_size <- function(sp_count, genus = TRUE) {
  if (genus) scale_tip_sizes(sp_count) else rep(0.4, length(sp_count))
}

#' @noRd
compute_fruit_bar_scaling <- function(df_cls, vals, totals, dc_pos) {
  log_totals <- log1p(dc_pos)
  max_log <- max(log_totals, na.rm = TRUE)
  if (!is.finite(max_log) || max_log <= 0) {
    df_cls$bar_frac <- rep(0, nrow(df_cls))
    df_cls$values_plot <- rep(0, nrow(df_cls))
  } else {
    df_cls$bar_frac <- ifelse(totals > 0 & dc_pos > 0, log_totals / max_log, 0)
    df_cls$values_plot <- ifelse(
      totals > 0,
      (vals / totals) * df_cls$bar_frac,
      0
    )
  }
  df_cls
}

#' @noRd
prepare_counted_plot_df <- function(df_counted, genus = TRUE) {
  as.data.frame(df_counted, stringsAsFactors = FALSE) |>
    tidytable::mutate(
      taxon_name_original = taxon_name,
      plot_label = format_tip_labels(taxon_name, genus),
      label = plot_label,
      taxon_name = plot_label,
      species_count = parse_numeric_clean(
        species_count,
        default = 0,
        min_val = 0,
        warn_context = "plot_trees(species_count)"
      ),
      ethnobotanical_count = parse_numeric_clean(
        ethnobotanical_count,
        default = 0,
        min_val = 0,
        warn_context = "plot_trees(ethnobotanical_count)"
      ),
      tip_weight = 1,
      is_collapsed = FALSE,
      collapsed_members = ""
    )
}

#' @noRd
prepare_classes_plot_df <- function(df_classes, df_counted_plot, genus = TRUE) {
  as.data.frame(df_classes, stringsAsFactors = FALSE) |>
    tidytable::mutate(
      taxon_name_original = taxon_name,
      plot_label = format_tip_labels(taxon_name, genus),
      label = plot_label,
      taxon_name = plot_label,
      values = parse_numeric_clean(
        values,
        default = 0,
        warn_context = "plot_trees(values)"
      )
    ) |>
    scale_fruit_values_by_taxon(df_counted_plot) |>
    tidytable::mutate(
      bar_tooltip = sprintf(
        paste0(
          "<b>%s</b><br/>Class: %s<br/>",
          "Class count: %s<br/>Taxon total compounds: %s"
        ),
        escape_html(label),
        escape_html(ifelse(is.na(ids), "Unclassified", as.character(ids))),
        format(round(values, 1), trim = TRUE),
        format(round(display_count, 1), trim = TRUE)
      )
    )
}

#' @noRd
attach_display_counts <- function(df_cls, df_cnt, totals) {
  cnt_lookup <- df_cnt[!duplicated(df_cnt$label), , drop = FALSE]
  cnt_match <- if ("compounds_count" %in% names(cnt_lookup)) {
    parse_numeric_clean(
      cnt_lookup$compounds_count[match(
        df_cls$label,
        cnt_lookup$label,
        incomparables = NA_character_
      )],
      default = NA_real_,
      warn_context = "scale_fruit_values_by_taxon(compounds_count)"
    )
  } else {
    rep(NA_real_, nrow(df_cls))
  }
  df_cls$display_count <- ifelse(
    is.finite(cnt_match) & cnt_match > 0,
    cnt_match,
    totals
  )
  df_cls
}

#' @noRd
scale_fruit_values_by_taxon <- function(df_cls, df_cnt) {
  if (nrow(df_cls) == 0L) {
    df_cls$values_plot <- numeric(0)
    df_cls$bar_frac <- numeric(0)
    df_cls$display_count <- numeric(0)
    return(df_cls)
  }
  vals <- parse_numeric_clean(
    df_cls$values,
    default = 0,
    min_val = 0,
    warn_context = "scale_fruit_values_by_taxon(values)"
  )
  totals <- stats::ave(vals, df_cls$label, FUN = sum)
  df_cls <- attach_display_counts(df_cls, df_cnt, totals)
  compute_fruit_bar_scaling(df_cls, vals, totals, df_cls$display_count)
}

#' @noRd
rescale_fruit_for_tree <- function(df_cls, tip_labels) {
  sub <- df_cls[df_cls$label %in% tip_labels, , drop = FALSE]
  if (nrow(sub) == 0L) {
    return(list(
      df_cls = sub,
      max_display_compounds = 0,
      tip_bar_frac = stats::setNames(numeric(0L), character(0L))
    ))
  }
  vals <- parse_numeric_clean(
    sub$values,
    default = 0,
    min_val = 0,
    warn_context = "rescale_fruit_for_tree(values)"
  )
  totals <- stats::ave(vals, sub$label, FUN = sum)
  dc <- as.numeric(sub$display_count)
  dc_pos <- ifelse(is.finite(dc) & dc > 0, dc, 0)
  max_dc <- max(dc_pos, na.rm = TRUE)
  sub <- compute_fruit_bar_scaling(sub, vals, totals, dc_pos)
  bar_by_lbl <- tapply(sub$bar_frac, sub$label, function(x) {
    max(x, 0, na.rm = TRUE)
  })
  tip_bar_frac <- stats::setNames(as.numeric(bar_by_lbl), names(bar_by_lbl))
  list(
    df_cls = sub,
    max_display_compounds = max_dc,
    tip_bar_frac = tip_bar_frac
  )
}

#' @noRd
compute_compound_ticks <- function(max_display_compounds) {
  cap <- max(1, max_display_compounds)
  raw_ticks <- c(0, 1, 10, 50, 100, 250, 500, 1000)
  if (cap > 1000) {
    extra_mag <- 10^seq(3, floor(log10(cap)))
    raw_ticks <- unique(c(
      raw_ticks,
      extra_mag * 2.5,
      extra_mag * 5,
      extra_mag * 10
    ))
  }
  keep_ticks <- sort(unique(raw_ticks[raw_ticks <= cap]))
  if (
    length(keep_ticks) > 0L &&
      max_display_compounds > max(keep_ticks) * 1.15
  ) {
    keep_ticks <- c(keep_ticks, as.integer(round(max_display_compounds)))
  }
  keep_ticks
}

#' @noRd
postorder_subtrees <- function(tr) {
  if (tr$Nnode <= 0L) {
    return(list())
  }
  unclass(ape::prop.part(tr))
}

#' @noRd
clean_clade_node_label <- function(lbl) {
  if (is.null(lbl) || is.na(lbl) || !nzchar(lbl) || grepl("^mrca", lbl)) {
    return(NA_character_)
  }
  lbl <- gsub("^'+|'+$", "", as.character(lbl))
  lbl <- sub("[_ ]ott[0-9]+$", "", lbl)
  lbl <- gsub("_", " ", lbl, fixed = TRUE)
  lbl <- sub(" [(].*[)]$", "", lbl)
  if (
    lbl %in%
      c(
        "Eukaryota",
        "Euphyllophyta",
        "Mesangiospermae",
        "Pezizomycotina"
      )
  ) {
    return(NA_character_)
  }
  lbl
}

#' @noRd
format_collapsed_label <- function(base_nm, total_w, existing) {
  extra <- max(1L, as.integer(total_w) - 1L)
  cand <- sprintf("%s (+%d)", base_nm, extra)
  if (cand %in% existing) {
    cand <- make.unique(c(existing, cand))[length(existing) + 1L]
  }
  cand
}

#' Collapse unstudied clades into weighted representative tips
#'
#' Uses O(N) postorder clade counts and vector-aligned tip metadata (avoiding
#' repeated `ape::prop.part()` calls and per-tip hash environment lookups).
#' @noRd
collapse_unstudied_clades <- function(tree, df_cnt, df_cls) {
  n_orig <- length(tree$tip.label)
  if (n_orig <= 60L) {
    return(list(tree = tree, df_counted = df_cnt))
  }
  has_ethno <- is.finite(df_cnt$ethnobotanical_count) &
    df_cnt$ethnobotanical_count > 0
  has_comp <- if ("compounds_count" %in% names(df_cnt)) {
    is.finite(df_cnt$compounds_count) & df_cnt$compounds_count > 0
  } else {
    rep(FALSE, nrow(df_cnt))
  }
  active_cnt <- df_cnt$taxon_name[has_ethno | has_comp]
  active_cls <- df_cls$taxon_name[
    !is.na(df_cls$ids) & is.finite(df_cls$values) & df_cls$values > 0
  ]
  active_set <- unique(c(active_cnt, active_cls))
  if (length(active_set) == 0L || !any(tree$tip.label %in% active_set)) {
    return(list(tree = tree, df_counted = df_cnt))
  }

  cnt_lookup <- df_cnt |>
    tidytable::distinct(taxon_name, .keep_all = TRUE)
  sp_match <- cnt_lookup$species_count[match(
    tree$tip.label,
    cnt_lookup$taxon_name,
    incomparables = NA_character_
  )]
  sp_match[!is.finite(sp_match) | sp_match < 0] <- 0

  state <- new.env(parent = emptyenv())
  state$tree <- tree
  state$tip_weight <- rep(1L, n_orig)
  state$tip_species <- as.numeric(sp_match)
  state$tip_base <- as.character(tree$tip.label)
  state$tip_members <- as.list(tree$tip.label)

  collapse_tip_group <- function(idx, node_lbl = NA_character_) {
    best_local <- which.max(state$tip_species[idx])
    rep_idx <- idx[best_local]
    total_w <- sum(state$tip_weight[idx])
    total_sp <- sum(state$tip_species[idx])
    members <- unique(unlist(state$tip_members[idx], use.names = FALSE))
    base_nm <- if (!is.na(node_lbl) && !(node_lbl %in% state$tip_base)) {
      node_lbl
    } else {
      state$tip_base[rep_idx]
    }
    new_lbl <- format_collapsed_label(
      base_nm,
      total_w,
      state$tree$tip.label[-rep_idx]
    )
    state$tree$tip.label[rep_idx] <- new_lbl
    if (
      !is.null(state$tree$tip_id_ott) &&
        length(state$tree$tip_id_ott) >= rep_idx
    ) {
      state$tree$tip_id_ott[rep_idx] <- NA_character_
    }
    state$tip_weight[rep_idx] <- total_w
    state$tip_species[rep_idx] <- total_sp
    state$tip_base[rep_idx] <- base_nm
    state$tip_members[[rep_idx]] <- members
    idx[-best_local]
  }

  drop_and_sync <- function(drop_idx) {
    if (length(drop_idx) == 0L) {
      return(invisible(FALSE))
    }
    drop_idx <- unique(drop_idx)
    state$tree <- drop_tree_tips(state$tree, drop_idx)
    state$tip_weight <- state$tip_weight[-drop_idx]
    state$tip_species <- state$tip_species[-drop_idx]
    state$tip_base <- state$tip_base[-drop_idx]
    state$tip_members <- state$tip_members[-drop_idx]
    invisible(TRUE)
  }

  repeat {
    n_before <- length(state$tree$tip.label)
    if (n_before <= 3L) {
      break
    }

    n_tips <- n_before
    n_nodes <- ape::Nnode(state$tree)
    total_nodes <- n_tips + n_nodes
    is_act <- state$tip_base %in% active_set

    if (n_nodes > 0L && nrow(state$tree$edge) > 0L) {
      edges_post <- ape::reorder.phylo(state$tree, "postorder")$edge
      n_edges <- nrow(edges_post)
      n_desc <- integer(total_nodes)
      n_act <- integer(total_nodes)
      n_desc[seq_len(n_tips)] <- 1L
      n_act[seq_len(n_tips)] <- as.integer(is_act)
      parent_of <- integer(total_nodes)
      for (i in seq_len(n_edges)) {
        p <- edges_post[i, 1L]
        ch <- edges_post[i, 2L]
        n_desc[p] <- n_desc[p] + n_desc[ch]
        n_act[p] <- n_act[p] + n_act[ch]
        parent_of[ch] <- p
      }
      int_idx <- seq.int(n_tips + 1L, total_nodes)
      inact_node <- logical(total_nodes)
      inact_node[int_idx] <- n_act[int_idx] == 0L & n_desc[int_idx] > 1L

      if (any(inact_node[int_idx])) {
        p_int <- parent_of[int_idx]
        parent_inact <- logical(length(int_idx))
        has_p <- p_int > 0L
        parent_inact[has_p] <- inact_node[p_int[has_p]]
        max_inodes <- int_idx[inact_node[int_idx] & !parent_inact]
        # Top-down reverse-postorder pass labels descendant tips of each clade
        gid <- integer(total_nodes)
        gid[max_inodes] <- seq_along(max_inodes)
        for (i in seq.int(n_edges, 1L, by = -1L)) {
          p <- edges_post[i, 1L]
          if (gid[p] > 0L) {
            gid[edges_post[i, 2L]] <- gid[p]
          }
        }
        tip_gid <- gid[seq_len(n_tips)]
        hit_tips <- which(tip_gid > 0L)
        clade_tips <- split(hit_tips, tip_gid[hit_tips])
        to_drop <- unlist(
          lapply(seq_along(max_inodes), function(gi) {
            nd <- max_inodes[gi]
            nl <- if (!is.null(state$tree$node.label)) {
              clean_clade_node_label(state$tree$node.label[nd - n_tips])
            } else {
              NA_character_
            }
            collapse_tip_group(clade_tips[[as.character(gi)]], nl)
          }),
          use.names = FALSE
        )
        drop_and_sync(to_drop)
      }
    }

    n_tips <- length(state$tree$tip.label)
    is_act <- state$tip_base %in% active_set
    edges <- state$tree$edge
    dir_inact <- edges[
      edges[, 2L] <= n_tips & !is_act[edges[, 2L]],
      ,
      drop = FALSE
    ]
    if (nrow(dir_inact) > 0L) {
      by_p <- split(dir_inact[, 2L], dir_inact[, 1L])
      multi_sibs <- by_p[lengths(by_p) > 1L]
      to_drop2 <- unlist(
        lapply(multi_sibs, collapse_tip_group),
        use.names = FALSE
      )
      drop_and_sync(to_drop2)
    }
    if (length(state$tree$tip.label) == n_before) {
      break
    }
  }

  kept_labels <- state$tree$tip.label
  kept_weights <- state$tip_weight
  collapsed_summary <- data.frame(
    taxon_name = kept_labels,
    plot_label = kept_labels,
    label = kept_labels,
    species_count = state$tip_species,
    ethnobotanical_count = ifelse(
      kept_labels %in% cnt_lookup$taxon_name,
      cnt_lookup$ethnobotanical_count[match(
        kept_labels,
        cnt_lookup$taxon_name,
        incomparables = NA_character_
      )],
      0
    ),
    tip_weight = as.numeric(kept_weights),
    is_collapsed = kept_weights > 1L,
    collapsed_members = vapply(
      state$tip_members,
      function(m) {
        if (length(m) <= 1L) {
          ""
        } else if (length(m) <= 10L) {
          paste(m, collapse = ", ")
        } else {
          sprintf(
            "%s, ... (+%d more)",
            paste(m[1:10], collapse = ", "),
            length(m) - 10L
          )
        }
      },
      character(1L)
    ),
    stringsAsFactors = FALSE
  )

  list(
    tree = state$tree,
    df_counted = collapsed_summary,
    tip_members = state$tip_members
  )
}

#' @noRd
summarize_compounds_by_label <- function(df_classes_plot) {
  if (nrow(df_classes_plot) == 0L) {
    return(data.frame(
      label = character(0),
      tip_bar_frac = numeric(0),
      bar_count_num = numeric(0),
      compound_summary = character(0),
      stringsAsFactors = FALSE
    ))
  }
  df_classes_plot |>
    tidytable::filter(!is.na(ids) & values > 0) |>
    tidytable::summarise(
      tip_bar_frac = max(bar_frac, 0, na.rm = TRUE),
      bar_count_num = max(display_count, 0, na.rm = TRUE),
      compound_summary = paste0(
        "Reported compounds: ",
        format(round(max(display_count, 0, na.rm = TRUE), 1), trim = TRUE),
        " across ",
        length(unique(ids)),
        " superclasses"
      ),
      .by = label
    )
}

#' @noRd
enrich_tree_data <- function(
  tree_df,
  df_cnt,
  compound_summary_by_label,
  genus = TRUE
) {
  meta_cols <- intersect(
    c(
      "label",
      "species_count",
      "ethnobotanical_count",
      "tip_weight",
      "is_collapsed",
      "collapsed_members"
    ),
    names(df_cnt)
  )
  tree_df |>
    tidytable::left_join(
      as.data.frame(df_cnt)[, meta_cols, drop = FALSE] |>
        tidytable::distinct(label, .keep_all = TRUE),
      by = "label"
    ) |>
    tidytable::left_join(compound_summary_by_label, by = "label") |>
    tidytable::distinct(node, .keep_all = TRUE) |>
    tidytable::mutate(
      species_count = parse_numeric_clean(
        species_count,
        default = 0,
        min_val = 0,
        warn_context = "enrich_tree_data(species_count)"
      ),
      ethnobotanical_count = parse_numeric_clean(
        ethnobotanical_count,
        default = 0,
        min_val = 0,
        warn_context = "enrich_tree_data(ethnobotanical_count)"
      ),
      tip_bar_frac = ifelse(
        is.finite(tip_bar_frac) & tip_bar_frac > 0,
        tip_bar_frac,
        0
      ),
      bar_count_label = ifelse(
        tip_bar_frac > 0 & is.finite(bar_count_num) & bar_count_num > 0,
        as.character(as.integer(round(bar_count_num))),
        ""
      ),
      is_collapsed = ifelse(is.na(is_collapsed), FALSE, is_collapsed),
      tip_shape = ifelse(is_collapsed, 17L, 16L),
      label_face = ifelse(is_collapsed, "plain", "italic"),
      tip_size = compute_tip_size(species_count, genus = genus),
      ethnobotanical_species_average = ifelse(
        is.finite(ethnobotanical_species_average) &
          ethnobotanical_species_average > 0,
        ethnobotanical_species_average,
        NA_real_
      ),
      is_hot_node = !is_tip &
        is.finite(hot_node_qval) &
        hot_node_qval < 0.05,
      tooltip_text = ifelse(
        is_tip,
        sprintf(
          paste0(
            "<b>%s</b>%s<br/>Known species: %d<br/>",
            "Ethnobotanical species: %d%s%s"
          ),
          escape_html(ifelse(is.na(label), "", label)),
          ifelse(
            is_collapsed & nzchar(collapsed_members),
            paste0("<br/>Collapsed: ", escape_html(collapsed_members)),
            ""
          ),
          as.integer(round(species_count)),
          as.integer(round(ethnobotanical_count)),
          ifelse(
            is.finite(eb_rate),
            sprintf(" (EB rate: %.1f%%)", 100 * eb_rate),
            ""
          ),
          ifelse(
            !is.na(compound_summary) & nzchar(compound_summary),
            paste0("<br/>", escape_html(compound_summary)),
            ""
          )
        ),
        sprintf(
          paste0(
            "<b>Clade %s</b><br/>Ethnobotanical species: %s%s<br/>",
            "Brownian ML ancestral value: %.2f%s"
          ),
          escape_html(ifelse(
            is.na(label) | !nzchar(label),
            paste0("#", node),
            label
          )),
          format(clade_count, trim = TRUE),
          ifelse(
            is.finite(clade_species),
            paste0(" of ", format(clade_species, trim = TRUE), " known"),
            ""
          ),
          phylo_asr,
          ifelse(
            is.finite(hot_node_qval),
            sprintf("<br/>Hot-clade FDR q = %.3g", hot_node_qval),
            ""
          )
        )
      )
    )
}

#' Build an iterative Euler-tour + sparse-table RMQ LCA index for a `phylo` tree
#'
#' Precomputes Euler entry positions (`first`), tour vertices (`tour`), depths
#' (`depth`), and an RMQ sparse table (`st`) in O(N log N) time without
#' recursion, allowing O(1) lowest-common-ancestor queries for arbitrarily deep
#' pectinate trees.
#'
#' @param tree Rooted `phylo` object.
#' @return List with `tour`, `depth`, `first`, and `st`.
#' @noRd
build_lca_index <- function(tree) {
  n_tips <- ape::Ntip(tree)
  n_nodes <- ape::Nnode(tree)
  total <- n_tips + n_nodes
  edges <- tree$edge
  if (is.null(edges) || nrow(edges) == 0L || total <= 1L) {
    return(list(
      tour = seq_len(total),
      depth = integer(total),
      first = seq_len(total),
      st = matrix(1L, nrow = 1L, ncol = max(1L, total))
    ))
  }

  # Adjacency list via CSR-style integer arrays (head / nxt / to)
  head_e <- integer(total)
  n_edges <- nrow(edges)
  nxt_e <- integer(n_edges)
  to_v <- as.integer(edges[, 2L])
  is_child <- logical(total)
  for (i in seq.int(n_edges, 1L, by = -1L)) {
    p <- as.integer(edges[i, 1L])
    nxt_e[i] <- head_e[p]
    head_e[p] <- i
    is_child[to_v[i]] <- TRUE
  }
  root <- which(!is_child)[1L]

  # Iterative Euler-tour DFS (safe against R C-stack overflow on deep trees)
  tour_len <- 2L * n_edges + 1L
  tour <- integer(tour_len)
  depth <- integer(tour_len)
  first <- integer(total)
  st_node <- integer(total)
  st_edge <- integer(total)
  st_depth <- integer(total)

  sp <- 1L
  st_node[1L] <- root
  st_edge[1L] <- head_e[root]
  st_depth[1L] <- 0L
  pos <- 1L
  tour[1L] <- root
  depth[1L] <- 0L
  first[root] <- 1L

  while (sp > 0L) {
    ei <- st_edge[sp]
    if (ei != 0L) {
      st_edge[sp] <- nxt_e[ei]
      ch <- to_v[ei]
      d_ch <- st_depth[sp] + 1L
      pos <- pos + 1L
      tour[pos] <- ch
      depth[pos] <- d_ch
      first[ch] <- pos
      if (head_e[ch] != 0L) {
        sp <- sp + 1L
        st_node[sp] <- ch
        st_edge[sp] <- head_e[ch]
        st_depth[sp] <- d_ch
      } else {
        # Leaf: immediately record return to parent
        pos <- pos + 1L
        tour[pos] <- st_node[sp]
        depth[pos] <- st_depth[sp]
      }
    } else {
      sp <- sp - 1L
      if (sp > 0L) {
        pos <- pos + 1L
        tour[pos] <- st_node[sp]
        depth[pos] <- st_depth[sp]
      }
    }
  }

  tour <- tour[seq_len(pos)]
  depth <- depth[seq_len(pos)]
  max_k <- as.integer(floor(log2(pos)))
  st <- matrix(0L, nrow = max_k + 1L, ncol = pos)
  st[1L, ] <- seq_len(pos)
  if (max_k >= 1L) {
    for (k in seq_len(max_k)) {
      half <- bitwShiftL(1L, k - 1L)
      span <- bitwShiftL(1L, k)
      len_k <- pos - span + 1L
      left_idx <- st[k, seq_len(len_k)]
      right_idx <- st[k, seq.int(1L + half, len_k + half)]
      st[k + 1L, seq_len(len_k)] <- ifelse(
        depth[left_idx] <= depth[right_idx],
        left_idx,
        right_idx
      )
    }
  }
  list(tour = tour, depth = depth, first = first, st = st)
}

#' Clade totals and enrichment tests of a derived tree, from the full genus tree
#'
#' A clade of a tree restricted to taxa with records, or with unstudied clades
#' collapsed, stands for the clade of the full genus tree spanned by the same
#' taxa. It takes that clade's species totals and enrichment test, so that
#' every genus tree is tested against all known species of the family.
#'
#' Computes mapped reference nodes in O(N_ref log N_ref + N) time by propagating
#' Euler-tour entry intervals `(min_first, max_first, n_mapped)` bottom-up over
#' postorder edges and answering `LCA(v_min, v_max)` in O(1) via sparse-table
#' RMQ.
#'
#' @param tree_df Output of `calculate_branches_values()` for `tree`.
#' @param tree Derived `phylo`.
#' @param reference List with the full genus `tree` and its enriched `data`.
#' @param tip_members List of full-tree tip labels per tip of `tree`; its own
#'   tip labels when `NULL`.
#'
#' @return `tree_df` with clade columns taken from `reference`.
#' @noRd
transfer_clade_tests <- function(tree_df, tree, reference, tip_members = NULL) {
  n_tips <- ape::Ntip(tree)
  n_nodes <- ape::Nnode(tree)
  if (n_nodes == 0L) {
    return(tree_df)
  }
  total_nodes <- n_tips + n_nodes
  lca_idx <- build_lca_index(reference$tree)
  members <- tip_members %||% as.list(tree$tip.label)

  all_m <- unlist(members, use.names = FALSE)
  m_ref <- match(all_m, reference$tree$tip.label, incomparables = NA_character_)
  hit <- !is.na(m_ref)
  tip_owner <- rep.int(seq_len(n_tips), lengths(members))

  big_pos <- length(lca_idx$tour) + 1L
  min_first <- rep(big_pos, total_nodes)
  max_first <- integer(total_nodes)
  n_mapped <- integer(total_nodes)

  if (any(hit)) {
    hit_owner <- tip_owner[hit]
    hit_first <- lca_idx$first[m_ref[hit]]
    # Accumulate per tip in O(sum(lengths(members)))
    for (j in seq_along(hit_owner)) {
      t_id <- hit_owner[j]
      fj <- hit_first[j]
      if (fj < min_first[t_id]) {
        min_first[t_id] <- fj
      }
      if (fj > max_first[t_id]) {
        max_first[t_id] <- fj
      }
      n_mapped[t_id] <- n_mapped[t_id] + 1L
    }
  }

  if (!is.null(tree$edge) && nrow(tree$edge) > 0L) {
    edges_post <- ape::reorder.phylo(tree, "postorder")$edge
    p_col <- edges_post[, 1L]
    c_col <- edges_post[, 2L]
    for (i in seq_len(nrow(edges_post))) {
      p <- p_col[i]
      ch <- c_col[i]
      if (min_first[ch] < min_first[p]) {
        min_first[p] <- min_first[ch]
      }
      if (max_first[ch] > max_first[p]) {
        max_first[p] <- max_first[ch]
      }
      n_mapped[p] <- n_mapped[p] + n_mapped[ch]
    }
  }

  int_nodes <- seq.int(n_tips + 1L, total_nodes)
  ref_node <- rep(NA_integer_, n_nodes)
  valid_int <- n_mapped[int_nodes] >= 2L
  if (any(valid_int)) {
    l_pos <- min_first[int_nodes[valid_int]]
    r_pos <- max_first[int_nodes[valid_int]]
    span_len <- r_pos - l_pos + 1L
    k_pow <- as.integer(floor(log2(span_len)))
    span <- bitwShiftL(1L, k_pow)
    a_idx <- lca_idx$st[cbind(k_pow + 1L, l_pos)]
    b_idx <- lca_idx$st[cbind(k_pow + 1L, r_pos - span + 1L)]
    best_pos <- ifelse(
      lca_idx$depth[a_idx] <= lca_idx$depth[b_idx],
      a_idx,
      b_idx
    )
    ref_node[valid_int] <- lca_idx$tour[best_pos]
  }

  rows <- match(int_nodes, tree_df$node)
  ref_rows <- match(ref_node, reference$data$node)
  for (col in c(
    "clade_count",
    "clade_species",
    "hot_node_pval",
    "hot_node_qval"
  )) {
    tree_df[[col]][rows] <- reference$data[[col]][ref_rows]
  }
  tree_df
}

#' @noRd
compute_enriched_tree <- function(
  tree,
  df_cnt,
  compound_summary_by_label,
  genus = TRUE,
  compute_signal = TRUE,
  reference = NULL,
  tip_members = NULL,
  eb_prior = NULL
) {
  raw_bv <- calculate_branches_values(
    tree = tree,
    df = df_cnt,
    variable = "ethnobotanical_count",
    name = "ethnobotanical_species_average",
    method = "phylo",
    compute_signal = genus && compute_signal,
    eb_prior = eb_prior
  )
  if (!genus) {
    # A species-level tree holds only species with a record, so the share of
    # used species among its tips is not a rate and no clade can be tested
    # against it
    for (col in c(
      "eb_rate",
      "clade_species",
      "hot_node_pval",
      "hot_node_qval"
    )) {
      raw_bv[[col]] <- NA_real_
    }
  } else if (!is.null(reference)) {
    raw_bv <- transfer_clade_tests(raw_bv, tree, reference, tip_members)
  }
  list(
    data = enrich_tree_data(
      raw_bv,
      df_cnt,
      compound_summary_by_label,
      genus = genus
    ),
    phylo_signal = attr(raw_bv, "phylo_signal")
  )
}

#' @noRd
compute_bar_axis_geometry <- function(
  tree,
  p_base_data,
  layout_cfg,
  max_display_compounds
) {
  max_x <- layout_cfg$tree_span
  label_x <- max_x + layout_cfg$tip_label_offset
  bar_x0 <- max_x * (1 + layout_cfg$fruit_offset)
  bar_span <- max_x * layout_cfg$fruit_width
  n_tips_tree <- max(1L, length(tree$tip.label))
  max_log_val <- log1p(max(1, max_display_compounds))
  keep_ticks <- compute_compound_ticks(max_display_compounds)
  tick_x_vals <- bar_x0 + bar_span * (log1p(keep_ticks) / max_log_val)
  tick_df <- data.frame(
    tick_x = tick_x_vals,
    tick_y = rep(n_tips_tree + 0.9, length(keep_ticks)),
    tick_label = as.character(keep_ticks),
    stringsAsFactors = FALSE
  )
  tick_bottom_df <- data.frame(
    tick_x = tick_x_vals,
    tick_y = rep(0.25, length(keep_ticks)),
    tick_label = as.character(keep_ticks),
    stringsAsFactors = FALSE
  )
  pos_tick_x <- tick_x_vals[keep_ticks > 0]
  grid_df <- data.frame(
    tick_x = pos_tick_x,
    y = rep(0.45, length(pos_tick_x)),
    tick_y = rep(n_tips_tree + 0.65, length(pos_tick_x)),
    stringsAsFactors = FALSE
  )

  tip_rows <- p_base_data[
    p_base_data$isTip &
      !is.na(p_base_data$tip_bar_frac) &
      p_base_data$tip_bar_frac > 0,
    ,
    drop = FALSE
  ]
  leader_df <- if (nrow(tip_rows) > 0L) {
    vw_i <- visual_str_width(tip_rows$label)
    max_vw <- max(1, layout_cfg$max_visual_width)
    label_col_w <- max(0.01 * max_x, bar_x0 - label_x)
    x_start <- label_x +
      label_col_w * pmin(0.95, (vw_i / max_vw) * 0.90 + 0.04)
    x_end <- rep(bar_x0 - 0.005 * max_x, nrow(tip_rows))
    keep_ldr <- x_end > (x_start + 0.006 * max_x)
    data.frame(
      x = x_start[keep_ldr],
      tick_x = x_end[keep_ldr],
      y = tip_rows$y[keep_ldr],
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      x = numeric(0),
      tick_x = numeric(0),
      y = numeric(0),
      stringsAsFactors = FALSE
    )
  }

  list(
    bar_x0 = bar_x0,
    bar_span = bar_span,
    n_tips_tree = n_tips_tree,
    tick_df = tick_df,
    tick_bottom_df = tick_bottom_df,
    grid_df = grid_df,
    leader_df = leader_df
  )
}
