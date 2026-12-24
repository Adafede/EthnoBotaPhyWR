#' Calculate branch values, ASR, EB rates, hot-node enrichment, and Blomberg's K
#'
#' Assigns tip values from `df` and computes internal node states via weighted
#' descendant means (`count`) and two-pass Felsenstein pruning ML ancestral
#' state reconstruction (`phylo_asr`) on Grafen-calibrated branch lengths.
#' `eb_rate` is the empirical Bayes rate of each tip under `eb_prior`, by
#' default the prior fitted to the tips; clades carry their summed values and
#' species (`clade_count`, `clade_species`) instead.
#' Internal edges display `(node + parent) / 2` while tips retain unsmoothed
#' values. `hot_node_qval` applies Benjamini-Hochberg adjustment over nested
#' clades as an exploratory PRDS approximation. Blomberg's `K` is attached as
#' `attr(result, "phylo_signal")` when `compute_signal = TRUE`. When `df` has
#' `species_count`, `K` is that of the logit empirical Bayes rate over tips with
#' known species, tested against uses drawn from `eb_prior` given the species
#' count of each tip, as the rate itself varies with that count; otherwise it is
#' that of `log1p(value)`, tested by shuffling tips.
#'
#' @noRd
calculate_branches_values <- function(
  tree,
  df,
  variable,
  name,
  method = c("mean", "phylo"),
  compute_signal = TRUE,
  eb_prior = NULL
) {
  if (!inherits(tree, "phylo")) {
    stop("tree must be a phylo object")
  }
  if (!all(c("taxon_name", variable) %in% names(df))) {
    stop("df must contain 'taxon_name' and the specified variable column")
  }
  method <- match.arg(method)

  values <- parse_numeric_clean(
    df[[variable]],
    default = NA_real_,
    warn_context = sprintf("calculate_branches_values(%s)", variable)
  )
  weights <- if ("tip_weight" %in% names(df)) {
    parse_numeric_clean(
      df$tip_weight,
      default = 1,
      min_val = 0,
      strict_min = TRUE,
      warn_context = "calculate_branches_values(tip_weight)"
    )
  } else {
    rep(1, nrow(df))
  }
  # species_count = 0 means no species is known, not one non-medicinal species
  sp_counts <- if ("species_count" %in% names(df)) {
    parse_numeric_clean(
      df$species_count,
      default = 0,
      min_val = 0,
      warn_context = "calculate_branches_values(species_count)"
    )
  } else {
    weights
  }

  matched_nodes <- match(
    df$taxon_name,
    tree$tip.label,
    incomparables = NA_character_
  )
  if (!is.null(tree$tip_id_ott) && "taxon_id_ott" %in% names(df)) {
    df_ids <- normalize_ott_ids(df$taxon_id_ott)
    if (!all(is.na(df_ids))) {
      matched_nodes <- match(
        df_ids,
        normalize_ott_ids(tree$tip_id_ott),
        incomparables = NA_character_
      )
      missing_idx <- is.na(matched_nodes)
      if (any(missing_idx)) {
        matched_nodes[missing_idx] <- match(
          df$taxon_name[missing_idx],
          tree$tip.label,
          incomparables = NA_character_
        )
      }
    }
  }
  node_values <- data.frame(
    node = matched_nodes,
    taxon_name = as.character(df$taxon_name),
    count = values,
    weight = weights,
    sp_count = sp_counts,
    stringsAsFactors = FALSE
  )
  node_values <- node_values[!is.na(node_values$node), , drop = FALSE]
  if (nrow(node_values) > 0L) {
    exact_label <- !is.na(node_values$taxon_name) &
      node_values$taxon_name == tree$tip.label[node_values$node]
    node_values <- node_values[order(!exact_label), , drop = FALSE]
  }
  dup_node <- duplicated(node_values$node)
  if (any(dup_node)) {
    warning(
      sprintf(
        "%d rows map to %d tip(s); exact taxon-name matches are preferred, otherwise the first row per tip is used",
        sum(dup_node) + length(unique(node_values$node[dup_node])),
        length(unique(node_values$node[dup_node]))
      ),
      call. = FALSE
    )
  }
  node_values <- node_values[!dup_node, , drop = FALSE]

  n_tips <- ape::Ntip(tree)
  n_nodes <- ape::Nnode(tree)
  total_nodes <- n_tips + n_nodes

  tip_val_vec <- rep(NA_real_, n_tips)
  tip_w_vec <- rep(1, n_tips)
  tip_sp_vec <- rep(0, n_tips)
  tip_val_vec[node_values$node] <- node_values$count
  tip_w_vec[node_values$node] <- node_values$weight
  tip_sp_vec[node_values$node] <- pmax(
    node_values$sp_count,
    ifelse(is.finite(node_values$count), node_values$count, 0)
  )

  valid_tips <- is.finite(tip_val_vec) & tip_val_vec >= 0
  eb_prior <- eb_prior %||%
    eb_beta_prior(tip_val_vec[valid_tips], tip_sp_vec[valid_tips])
  tip_eb_vec <- rep(NA_real_, n_tips)
  tip_eb_vec[valid_tips] <- eb_beta_binomial_rate(
    k = tip_val_vec[valid_tips],
    n = tip_sp_vec[valid_tips],
    prior = eb_prior
  )

  partitions <- if (n_nodes > 0L) ape::prop.part(tree) else list()
  internal_counts <- vapply(
    partitions,
    function(descendants) {
      desc_vals <- tip_val_vec[descendants]
      desc_w <- tip_w_vec[descendants]
      valid <- is.finite(desc_vals)
      if (any(valid)) {
        sum(desc_vals[valid] * desc_w[valid]) / sum(desc_w[valid])
      } else {
        NA_real_
      }
    },
    numeric(1L)
  )

  clade_sum <- function(x) {
    vapply(
      partitions,
      function(descendants) sum(x[descendants][valid_tips[descendants]]),
      numeric(1L)
    )
  }

  hot_res <- compute_hot_nodes(partitions, tip_val_vec, tip_sp_vec, valid_tips)
  asr_vals <- felsenstein_asr(tree, tip_val_vec, tip_w_vec)
  phylo_signal <- if (isTRUE(compute_signal)) {
    if ("species_count" %in% names(df)) {
      draw_unstructured_use <- function() {
        n <- round(tip_sp_vec)
        p <- stats::rbeta(n_tips, eb_prior[1L], eb_prior[2L])
        k <- stats::rbinom(n_tips, n, p)
        stats::qlogis(eb_beta_binomial_rate(k, n, eb_prior))
      }
      compute_blombergs_k(
        tree,
        ifelse(tip_sp_vec > 0, stats::qlogis(tip_eb_vec), NA_real_),
        null_draw = draw_unstructured_use
      )
    } else {
      compute_blombergs_k(tree, log1p(pmax(0, tip_val_vec)))
    }
  } else {
    NULL
  }

  all_nodes <- seq_len(total_nodes)
  all_counts <- c(tip_val_vec, internal_counts)
  all_hot_p <- c(rep(NA_real_, n_tips), hot_res$pval)
  all_hot_q <- c(rep(NA_real_, n_tips), hot_res$qval)

  edge_idx <- match(all_nodes, tree$edge[, 2L])
  parent <- tree$edge[edge_idx, 1L]
  parent[is.na(parent)] <- all_nodes[is.na(parent)]

  node_labels <- if (!is.null(tree$node.label)) {
    as.character(tree$node.label)
  } else {
    rep(NA_character_, n_nodes)
  }
  labels <- c(as.character(tree$tip.label), node_labels)

  tree_data <- data.frame(
    parent = as.integer(parent),
    node = as.integer(all_nodes),
    stringsAsFactors = FALSE
  )
  if (!is.null(tree$edge.length)) {
    branch_length <- tree$edge.length[edge_idx]
    if (!is.null(tree$root.edge)) {
      branch_length[parent == all_nodes] <- tree$root.edge
    }
    tree_data$branch.length <- as.numeric(branch_length)
  }
  tree_data$label <- labels

  tree_data$count <- ifelse(is.finite(all_counts), all_counts, NA_real_)
  tree_data$phylo_asr <- ifelse(is.finite(asr_vals), asr_vals, NA_real_)
  tree_data$eb_rate <- c(tip_eb_vec, rep(NA_real_, n_nodes))
  tree_data$clade_count <- c(rep(NA_real_, n_tips), clade_sum(tip_val_vec))
  tree_data$clade_species <- c(rep(NA_real_, n_tips), clade_sum(tip_sp_vec))
  tree_data$hot_node_pval <- ifelse(is.finite(all_hot_p), all_hot_p, NA_real_)
  tree_data$hot_node_qval <- ifelse(is.finite(all_hot_q), all_hot_q, NA_real_)
  tree_data$is_hot_node <- !is.na(tree_data$hot_node_qval) &
    tree_data$hot_node_qval < 0.05

  tree_data$is_tip <- tree_data$node <= n_tips
  p_idx <- match(tree_data$parent, tree_data$node)
  tree_data$parent_count <- tree_data$count[p_idx]
  parent_asr <- tree_data$phylo_asr[p_idx]

  branch_val <- if (identical(method, "phylo")) {
    ifelse(
      test = tree_data$is_tip,
      yes = tree_data$phylo_asr,
      no = (tree_data$phylo_asr + parent_asr) / 2
    )
  } else {
    ifelse(
      test = tree_data$is_tip,
      yes = tree_data$count,
      no = (tree_data$count + tree_data$parent_count) / 2
    )
  }
  tree_data[[name]] <- ifelse(is.finite(branch_val), branch_val, NA_real_)
  attr(tree_data, "phylo_signal") <- phylo_signal

  tree_data
}

#' Compute enriched tree data and phylogenetic signal before plotting
#' @noRd
analyze_tree_traits <- function(
  tree_taxa_full,
  tree_taxa_phyto,
  df_counted,
  df_classes,
  genus = TRUE,
  drop = FALSE,
  collapse_inactive = TRUE
) {
  stopifnot(
    inherits(tree_taxa_full, "phylo"),
    inherits(tree_taxa_phyto, "phylo"),
    is.data.frame(df_counted),
    is.data.frame(df_classes)
  )

  tree_taxa_full$tip.label <- format_tip_labels(tree_taxa_full$tip.label, genus)
  tree_taxa_phyto$tip.label <- format_tip_labels(
    tree_taxa_phyto$tip.label,
    genus
  )

  df_counted_plot <- prepare_counted_plot_df(df_counted, genus = genus)
  df_classes_plot <- prepare_classes_plot_df(
    df_classes,
    df_counted_plot,
    genus = genus
  )

  if (drop) {
    labelz <- setdiff(tree_taxa_full$tip.label, df_counted_plot$taxon_name)
    labelz_phyto <- setdiff(
      tree_taxa_phyto$tip.label,
      df_counted_plot$taxon_name
    )
    tree_taxa_full <- drop_tree_tips(tree_taxa_full, labelz)
    tree_taxa_phyto <- drop_tree_tips(tree_taxa_phyto, labelz_phyto)
  }

  tree_taxa_full_raw <- tree_taxa_full
  df_counted_full <- df_counted_plot
  if (isTRUE(collapse_inactive)) {
    collapsed_res <- collapse_unstudied_clades(
      tree = tree_taxa_full,
      df_cnt = df_counted_plot,
      df_cls = df_classes_plot
    )
    tree_taxa_full <- collapsed_res$tree
    df_counted_full <- collapsed_res$df_counted
    tip_members_full <- collapsed_res$tip_members
  }

  compound_summary_by_label <- summarize_compounds_by_label(df_classes_plot)

  logger::log_trace(
    "Calculating ethnobotanical use at different levels of the tree..."
  )
  # One prior for the family, so that a genus has the same rate on every tree
  eb_prior <- if (genus) {
    eb_beta_prior(
      df_counted_plot$ethnobotanical_count,
      df_counted_plot$species_count
    )
  }
  is_collapsed_tree <- !identical(
    tree_taxa_full$tip.label,
    tree_taxa_full_raw$tip.label
  )
  uncollapsed_res <- compute_enriched_tree(
    tree_taxa_full_raw,
    df_counted_plot,
    compound_summary_by_label,
    genus = genus,
    eb_prior = eb_prior
  )
  tree_data_raw <- uncollapsed_res$data
  reference <- if (genus) {
    list(tree = tree_taxa_full_raw, data = tree_data_raw)
  }
  tree_data <- if (is_collapsed_tree) {
    compute_enriched_tree(
      tree_taxa_full,
      df_counted_full,
      compound_summary_by_label,
      genus = genus,
      compute_signal = FALSE,
      reference = reference,
      tip_members = tip_members_full,
      eb_prior = eb_prior
    )$data
  } else {
    tree_data_raw
  }

  # Genera are in this tree because they have a record, so the use of its tips
  # carries no signal that could be tested
  phyto_res <- compute_enriched_tree(
    tree_taxa_phyto,
    df_counted_plot,
    compound_summary_by_label,
    genus = genus,
    compute_signal = FALSE,
    reference = reference,
    eb_prior = eb_prior
  )

  list(
    tree_taxa_full = tree_taxa_full,
    tree_taxa_full_raw = tree_taxa_full_raw,
    tree_taxa_phyto = tree_taxa_phyto,
    df_counted_plot = df_counted_plot,
    df_classes_plot = df_classes_plot,
    tree_data = tree_data,
    tree_data_raw = tree_data_raw,
    tree_data_phyto = phyto_res$data,
    phylo_signal_full = uncollapsed_res$phylo_signal
  )
}
