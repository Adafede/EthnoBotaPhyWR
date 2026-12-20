#' @title Calculate branches values
#'
#' @description
#' Calculates values for each branch (node) in a phylogenetic tree. Assigns tip
#' values from a data frame and computes internal node states via both weighted
#' descendant means (`count`) and two-pass Felsenstein pruning / belief
#' propagation ancestral state reconstruction (`phylo_asr`) on Grafen-calibrated
#' branch lengths. Also computes Empirical Bayes Beta-Binomial shrunk rates
#' (`eb_rate`), clade-level hypergeometric "hot node" enrichment p/q-values
#' (`hot_node_pval`, `hot_node_qval`, `is_hot_node`), and Blomberg's K
#' phylogenetic signal (`attr(result, "phylo_signal")`).
#'
#' @include normalize_ott_ids.R
#' @include phylo_comparative.R
#'
#' @param tree A `phylo` object (from the `ape` package).
#' @param df A `data.frame` containing at least a `taxon_name` column and a
#' column for the variable of interest.
#' @param variable Character. Name of the column in `df` to use for tip values.
#' @param name Character. Name for the output column in the result.
#' @param method Character. Source of the branch value: `"mean"` (default,
#' `tip_weight`-weighted mean of descendant tip values) or `"phylo"`
#' (Brownian-motion ML ancestral states by two-pass Felsenstein pruning on the
#' tree's branch lengths, or Grafen branch lengths with `power = 1` when the
#' tree has none). Terminal branches of collapsed tips with `tip_weight` `w`
#' enter ASR with effective branch length `b / w`, equivalent to `w`
#' independent observations at distance `b`.
#'
#' @param compute_signal Logical. Whether to compute Blomberg's `K`
#' phylogenetic signal (default `TRUE`). Set `FALSE` to skip permutation testing
#' when building auxiliary trees such as the collapsed display tree.
#'
#' @details
#' - **Branch display rule**: Tips take their own observed (`method = "mean"`)
#'   or reconstructed (`method = "phylo"`) value without smoothing, whereas
#'   internal edges take the midpoint `(node + parent) / 2` to produce smooth
#'   internal branch gradients while keeping exact tip values intact.
#' - **Nested-clade multiple testing**: `hot_node_pval` evaluates the
#'   hypergeometric upper tail of successes within each internal clade. Because
#'   nested clades are positively dependent, Benjamini-Hochberg adjustment
#'   (`hot_node_qval`) relies on positive regression dependence on a subset
#'   (PRDS; Benjamini & Yekutieli 2001) as a standard exploratory approximation
#'   rather than an exact guarantee for arbitrary tree topologies; `is_hot_node`
#'   should therefore be interpreted as an exploratory clade-enrichment flag.
#'
#' @return A `data.frame` with `parent`, `node`, `label`, `count`, `phylo_asr`,
#' `eb_rate`, `hot_node_pval`, `hot_node_qval`, `is_hot_node`, `is_tip`,
#' `parent_count`, and the branch value (named by `name`): the node value for
#' tips and the mean of node and parent values for internal nodes. Attribute
#' `phylo_signal` holds Blomberg et al. (2003,
#' \doi{10.1111/j.0014-3820.2003.tb00285.x}) `K` of `log1p(variable)` on the
#' finite tips (polytomies resolved with zero-length branches), `p_val`
#' (one-sided permutation p-value of the contrast mean square from 199 tip
#' shuffles with seed 42; the caller's RNG state is restored), and
#' `n_contrasts`. `eb_rate` is the `eb_beta_binomial_rate()` posterior with
#' `variable` as successes and `species_count` as trials, propagated to internal
#' nodes with the `"phylo"` reconstruction. `hot_node_pval` is the
#' hypergeometric upper tail of successes within each clade (species pool when
#' any `species_count > 1`, otherwise tips with `variable > 0`);
#' `hot_node_qval` is its Benjamini-Hochberg adjustment over internal nodes, and
#' `is_hot_node` is `hot_node_qval < 0.05`.
#'
#' @section EDAM:
#' - Topic: `http://edamontology.org/topic_3293` (Phylogenetics)
#' - Operation: `http://edamontology.org/operation_0324`
#'   (Phylogenetic analysis)
#' - Data: `http://edamontology.org/data_0872` (Phylogenetic tree),
#'   `http://edamontology.org/data_3272` (Species tree)
#'
#' @keywords internal
#'
#' @examples
#' NULL
calculate_branches_values <- function(
  tree,
  df,
  variable,
  name,
  method = c("mean", "phylo"),
  compute_signal = TRUE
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
  tip_eb_vec <- rep(NA_real_, n_tips)
  tip_eb_vec[valid_tips] <- eb_beta_binomial_rate(
    k = tip_val_vec[valid_tips],
    n = tip_sp_vec[valid_tips]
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

  hot_res <- compute_hot_nodes(partitions, tip_val_vec, tip_sp_vec, valid_tips)
  asr_vals <- felsenstein_asr(tree, tip_val_vec, tip_w_vec)
  eb_asr_vals <- felsenstein_asr(tree, tip_eb_vec, tip_w_vec)
  phylo_signal <- if (isTRUE(compute_signal)) {
    compute_blombergs_k(tree, tip_val_vec)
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
  tree_data$eb_rate <- ifelse(is.finite(eb_asr_vals), eb_asr_vals, NA_real_)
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
