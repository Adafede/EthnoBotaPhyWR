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
#' clades as an exploratory PRDS approximation, using a Beta-Binomial Monte
#' Carlo test on empirical Bayes logit rates for species-pool genus tables and
#' an exact hypergeometric test for binary presence traits. Blomberg's `K` is
#' attached as `attr(result, "phylo_signal")` when `compute_signal = TRUE`. When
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

  node_values <- match_tip_values(tree, df, variable)
  n_tips <- ape::Ntip(tree)
  n_nodes <- ape::Nnode(tree)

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

  if (n_nodes > 0L && !is.null(tree$edge) && nrow(tree$edge) > 0L) {
    total_nodes <- n_tips + n_nodes
    tr_post <- ape::reorder.phylo(tree, "postorder")
    edges <- tr_post$edge
    p_col <- edges[, 1L]
    c_col <- edges[, 2L]

    # Single O(N) postorder pass accumulating all additive clade summaries
    use_species_pool <- any(tip_sp_vec > 1, na.rm = TRUE) ||
      any(is.finite(tip_sp_vec) & tip_sp_vec == 0)
    if (use_species_pool) {
      raw_k <- ifelse(valid_tips & tip_val_vec > 0, round(tip_val_vec), 0)
      raw_n <- pmax(round(tip_sp_vec), raw_k, na.rm = TRUE)
      tip_k_eff <- ifelse(valid_tips & is.finite(raw_k), raw_k, 0)
      tip_n_eff <- ifelse(valid_tips & is.finite(raw_n), raw_n, 0)
    } else {
      tip_k_eff <- as.numeric(valid_tips & tip_val_vec > 0)
      tip_n_eff <- as.numeric(valid_tips)
    }
    total_active <- sum(tip_k_eff)
    total_pool <- sum(tip_n_eff)
    pool_neg <- max(0L, total_pool - total_active)

    is_fin <- is.finite(tip_val_vec)
    n_desc <- integer(total_nodes)
    n_valid <- integer(total_nodes)
    n_fin <- integer(total_nodes)
    sum_wx <- numeric(total_nodes)
    sum_w_fin <- numeric(total_nodes)
    clade_val <- numeric(total_nodes)
    clade_sp <- numeric(total_nodes)
    clade_k <- numeric(total_nodes)
    clade_n <- numeric(total_nodes)

    tip_idx <- seq_len(n_tips)
    n_desc[tip_idx] <- 1L
    n_valid[tip_idx] <- as.integer(valid_tips)
    n_fin[tip_idx] <- as.integer(is_fin)
    sum_wx[tip_idx] <- ifelse(is_fin, tip_val_vec * tip_w_vec, 0)
    sum_w_fin[tip_idx] <- ifelse(is_fin, tip_w_vec, 0)
    clade_val[tip_idx] <- ifelse(valid_tips, tip_val_vec, 0)
    clade_sp[tip_idx] <- ifelse(valid_tips, tip_sp_vec, 0)
    clade_k[tip_idx] <- tip_k_eff
    clade_n[tip_idx] <- tip_n_eff

    for (i in seq_len(nrow(edges))) {
      p <- p_col[i]
      ch <- c_col[i]
      n_desc[p] <- n_desc[p] + n_desc[ch]
      n_valid[p] <- n_valid[p] + n_valid[ch]
      n_fin[p] <- n_fin[p] + n_fin[ch]
      sum_wx[p] <- sum_wx[p] + sum_wx[ch]
      sum_w_fin[p] <- sum_w_fin[p] + sum_w_fin[ch]
      clade_val[p] <- clade_val[p] + clade_val[ch]
      clade_sp[p] <- clade_sp[p] + clade_sp[ch]
      clade_k[p] <- clade_k[p] + clade_k[ch]
      clade_n[p] <- clade_n[p] + clade_n[ch]
    }

    int_idx <- seq.int(n_tips + 1L, total_nodes)
    internal_counts <- ifelse(
      n_fin[int_idx] > 0L,
      sum_wx[int_idx] / sum_w_fin[int_idx],
      NA_real_
    )
    clade_val_int <- clade_val[int_idx]
    clade_sp_int <- clade_sp[int_idx]
    clade_stats <- list(
      n_desc = n_desc[int_idx],
      n_valid = n_valid[int_idx],
      clade_k = clade_k[int_idx],
      clade_n = clade_n[int_idx],
      total_active = total_active,
      pool_neg = pool_neg
    )
    hot_res <- compute_hot_nodes(
      clade_stats = clade_stats,
      use_species_pool = use_species_pool,
      edges = edges,
      n_tips = n_tips,
      valid_tips = valid_tips,
      tip_k = tip_k_eff,
      tip_n = tip_n_eff,
      eb_prior = eb_prior
    )
  } else {
    internal_counts <- if (n_nodes > 0L) rep(NA_real_, n_nodes) else numeric(0L)
    clade_val_int <- if (n_nodes > 0L) rep(0, n_nodes) else numeric(0L)
    clade_sp_int <- if (n_nodes > 0L) rep(0, n_nodes) else numeric(0L)
    clade_stats <- list(
      n_desc = integer(n_nodes),
      n_valid = integer(n_nodes),
      clade_k = numeric(n_nodes),
      clade_n = numeric(n_nodes),
      total_active = 0,
      pool_neg = 0
    )
    hot_res <- compute_hot_nodes(clade_stats = clade_stats)
  }

  asr_vals <- felsenstein_asr(tree, tip_val_vec, tip_w_vec)
  phylo_signal <- if (isTRUE(compute_signal)) {
    if ("species_count" %in% names(df)) {
      compute_rate_signal(tree, tip_sp_vec, tip_eb_vec, eb_prior)
    } else {
      compute_blombergs_k(tree, log1p(pmax(0, tip_val_vec)))
    }
  }

  all_counts <- c(tip_val_vec, internal_counts)
  all_hot_p <- c(rep(NA_real_, n_tips), hot_res$pval)
  all_hot_q <- c(rep(NA_real_, n_tips), hot_res$qval)

  tree_data <- tree_node_table(tree)
  tree_data$count <- ifelse(is.finite(all_counts), all_counts, NA_real_)
  tree_data$phylo_asr <- ifelse(is.finite(asr_vals), asr_vals, NA_real_)
  tree_data$eb_rate <- c(tip_eb_vec, rep(NA_real_, n_nodes))
  tree_data$clade_count <- c(rep(NA_real_, n_tips), clade_val_int)
  tree_data$clade_species <- c(rep(NA_real_, n_tips), clade_sp_int)
  tree_data$hot_node_pval <- ifelse(is.finite(all_hot_p), all_hot_p, NA_real_)
  tree_data$hot_node_qval <- ifelse(is.finite(all_hot_q), all_hot_q, NA_real_)
  tree_data$is_hot_node <- !is.na(tree_data$hot_node_qval) &
    tree_data$hot_node_qval < 0.05

  tree_data$is_tip <- tree_data$node <= n_tips
  tree_data$parent_count <- tree_data$count[tree_data$parent]
  trait <- if (method == "phylo") tree_data$phylo_asr else tree_data$count
  branch_val <- ifelse(
    tree_data$is_tip,
    trait,
    (trait + trait[tree_data$parent]) / 2
  )
  tree_data[[name]] <- ifelse(is.finite(branch_val), branch_val, NA_real_)
  attr(tree_data, "phylo_signal") <- phylo_signal

  tree_data
}

#' @noRd
match_tip_values <- function(tree, df, variable) {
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
    by_id <- match(
      df_ids,
      normalize_ott_ids(tree$tip_id_ott),
      incomparables = NA_character_
    )
    has_id <- !is.na(by_id)
    matched_nodes[has_id] <- by_id[has_id]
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
    n_dup <- length(unique(node_values$node[dup_node]))
    warning(
      sprintf(
        "%d rows map to %d tip(s); exact taxon-name matches are preferred, otherwise the first row per tip is used",
        sum(dup_node) + n_dup,
        n_dup
      ),
      call. = FALSE
    )
  }
  node_values[!dup_node, , drop = FALSE]
}

#' Test phylogenetic signal of empirical Bayes rates under a parametric null
#'
#' Draws unstructured use counts from the fitted Beta-Binomial prior given each
#' genus's species count (preserving exact `rbeta` then `rbinom` call order)
#' and evaluates Blomberg's `K` on the logit posterior mean rates.
#'
#' @param tree `phylo` object.
#' @param tip_sp_vec Numeric vector of tip known-species counts.
#' @param tip_eb_vec Numeric vector of tip empirical Bayes rates.
#' @param eb_prior Numeric vector `c(alpha, beta)`.
#' @return List with `K`, `p_val`, and `n_contrasts` from `compute_blombergs_k()`.
#' @noRd
compute_rate_signal <- function(tree, tip_sp_vec, tip_eb_vec, eb_prior) {
  n <- round(tip_sp_vec)
  len_n <- length(n)
  alpha <- eb_prior[1L]
  beta_p <- eb_prior[2L]
  denom <- n + alpha + beta_p
  draw_unstructured_use <- function() {
    p <- stats::rbeta(len_n, alpha, beta_p)
    k <- stats::rbinom(len_n, n, p)
    stats::qlogis((k + alpha) / denom)
  }
  compute_blombergs_k(
    tree,
    ifelse(tip_sp_vec > 0, stats::qlogis(tip_eb_vec), NA_real_),
    null_draw = draw_unstructured_use
  )
}

#' @noRd
tree_node_table <- function(tree) {
  n_nodes <- ape::Nnode(tree)
  all_nodes <- seq_len(ape::Ntip(tree) + n_nodes)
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
