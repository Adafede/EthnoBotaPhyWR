#' @noRd
prepare_fruit_layer_data <- function(df_classes_plot, tip_labels, use_ggiraph) {
  leg_spec <- build_hierarchical_legend_spec(df_classes_plot, tip_labels)
  df_cls_sub <- df_classes_plot
  if (length(leg_spec$limits) > 0L) {
    df_cls_sub$ids <- factor(
      as.character(df_cls_sub$ids),
      levels = leg_spec$limits
    )
  }
  fruit_mapping <- if (use_ggiraph) {
    ggplot2::aes(
      y = label,
      x = values_plot,
      fill = ids,
      tooltip = bar_tooltip,
      data_id = label
    )
  } else {
    ggplot2::aes(y = label, x = values_plot, fill = ids)
  }
  list(
    leg_spec = leg_spec,
    df_cls_sub = df_cls_sub,
    fruit_mapping = fruit_mapping
  )
}

#' @noRd
build_tree_bars_plot <- function(
  tree,
  tr_data,
  layout_cfg,
  df_classes_plot,
  max_display_compounds,
  genus,
  use_ggiraph,
  base_tree_theme
) {
  max_x <- layout_cfg$tree_span
  label_x <- max_x + layout_cfg$tip_label_offset
  has_collapsed <- any(tr_data$is_collapsed, na.rm = TRUE)

  p_base <- ggtree::ggtree(
    tree,
    layout = "rectangular",
    linewidth = 0.45,
    mapping = ggplot2::aes(color = log10(ethnobotanical_species_average))
  ) |>
    ggtree::`%<+%`(tr_data) +
    scale_ethno_color() +
    ggplot2::geom_segment(
      data = function(d) d[d$isTip & d$x < max_x, , drop = FALSE],
      mapping = ggplot2::aes(
        x = x,
        xend = max_x,
        y = y,
        yend = y
      ),
      linetype = "dotted",
      linewidth = 0.25,
      inherit.aes = FALSE,
      color = "#9ca3af"
    )

  if (use_ggiraph) {
    p_base <- p_base +
      ggiraph::geom_point_interactive(
        data = function(d) {
          d[!d$isTip & !is.na(d$is_hot_node) & d$is_hot_node, , drop = FALSE]
        },
        mapping = ggplot2::aes(
          x = x,
          y = y,
          tooltip = tooltip_text,
          data_id = as.character(node)
        ),
        shape = 18L,
        size = 3.2,
        color = "#dc2626",
        inherit.aes = FALSE
      ) +
      ggiraph::geom_point_interactive(
        data = function(d) d[d$isTip, , drop = FALSE],
        mapping = ggplot2::aes(
          x = x,
          y = y,
          size = tip_size,
          shape = tip_shape,
          tooltip = tooltip_text,
          data_id = label
        )
      ) +
      ggiraph::geom_text_interactive(
        data = function(d) d[d$isTip, , drop = FALSE],
        mapping = ggplot2::aes(
          x = label_x,
          y = y,
          label = label,
          fontface = label_face,
          tooltip = tooltip_text,
          data_id = label
        ),
        hjust = 0,
        size = layout_cfg$label_size
      )
  } else {
    p_base <- p_base +
      ggplot2::geom_point(
        data = function(d) {
          d[!d$isTip & !is.na(d$is_hot_node) & d$is_hot_node, , drop = FALSE]
        },
        mapping = ggplot2::aes(x = x, y = y),
        shape = 18L,
        size = 3.2,
        color = "#dc2626",
        inherit.aes = FALSE
      ) +
      ggtree::geom_tippoint(
        mapping = ggplot2::aes(size = tip_size, shape = tip_shape)
      ) +
      ggtree::geom_tiplab(
        mapping = ggplot2::aes(fontface = label_face),
        size = layout_cfg$label_size,
        align = TRUE,
        hjust = 0,
        offset = layout_cfg$tip_label_offset,
        linesize = 0.25
      )
  }

  p_base <- p_base +
    ggplot2::scale_shape_identity(
      name = "Tip representation",
      breaks = c(16L, 17L),
      labels = c("Single taxon", "Collapsed unstudied clade (+N)"),
      guide = if (has_collapsed) "legend" else "none"
    ) +
    ggplot2::scale_size(
      name = "Known species",
      labels = label_math_10,
      range = c(1.6, 5.4),
      breaks = c(0, 1, 2, 3),
      limits = c(0, 4),
      guide = if (genus) "legend" else "none"
    ) +
    base_tree_theme

  fruit_data <- prepare_fruit_layer_data(
    df_classes_plot,
    tree$tip.label,
    use_ggiraph
  )
  leg_spec <- fruit_data$leg_spec
  df_cls_sub <- fruit_data$df_cls_sub
  fruit_mapping <- fruit_data$fruit_mapping

  bar_x0 <- max_x * (1 + layout_cfg$fruit_offset)
  bar_span <- max_x * layout_cfg$fruit_width
  n_tips_tree <- max(1L, length(tree$tip.label))
  max_log_val <- log1p(max(1, max_display_compounds))
  raw_ticks <- c(0, 1, 10, 50, 100, 250, 500, 1000)
  keep_ticks <- raw_ticks[raw_ticks <= max(1, max_display_compounds)]
  if (
    length(keep_ticks) > 0L &&
      max_display_compounds > max(keep_ticks) * 1.15
  ) {
    keep_ticks <- c(keep_ticks, as.integer(round(max_display_compounds)))
  }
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
  grid_df <- if (length(pos_tick_x) > 0L) {
    data.frame(
      tick_x = pos_tick_x,
      y = rep(0.45, length(pos_tick_x)),
      tick_y = rep(n_tips_tree + 0.65, length(pos_tick_x)),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      tick_x = numeric(0),
      y = numeric(0),
      tick_y = numeric(0),
      stringsAsFactors = FALSE
    )
  }

  tip_rows <- p_base$data[
    p_base$data$isTip &
      !is.na(p_base$data$tip_bar_frac) &
      p_base$data$tip_bar_frac > 0,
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

  taxon_hdr_label <- if (has_collapsed) {
    "Taxon (+N collapsed)"
  } else if (genus) {
    "Genus"
  } else {
    "Species / Taxon"
  }

  header_annot <- function(x, label, hjust = 0.5) {
    ggplot2::annotate(
      "text",
      x = x,
      y = n_tips_tree + 2.45,
      label = label,
      size = layout_cfg$label_size * 0.86,
      fontface = "bold",
      color = "#1e293b",
      hjust = hjust,
      vjust = 0
    )
  }

  with_fruit_geom(
    {
      p_out <- p_base +
        ggplot2::geom_segment(
          data = leader_df,
          mapping = ggplot2::aes(
            x = x,
            xend = tick_x,
            y = y,
            yend = y
          ),
          linetype = "dotted",
          linewidth = 0.25,
          color = "#cbd5e1",
          inherit.aes = FALSE
        )
      if (nrow(df_cls_sub) > 0L) {
        p_out <- p_out +
          ggtreeExtra::geom_fruit(
            data = df_cls_sub,
            geom = "geom_col",
            mapping = fruit_mapping,
            offset = layout_cfg$fruit_offset,
            pwidth = layout_cfg$fruit_width,
            axis.params = list(axis = "none"),
            show.legend = c(fill = TRUE, size = FALSE, colour = FALSE)
          ) +
          scale_compound_fill(leg_spec)
      }
      p_out +
        ggplot2::geom_segment(
          data = grid_df,
          mapping = ggplot2::aes(
            x = tick_x,
            xend = tick_x,
            y = y,
            yend = tick_y
          ),
          linetype = "dashed",
          linewidth = 0.22,
          color = "#cbd5e1",
          alpha = 0.55,
          inherit.aes = FALSE
        ) +
        ggplot2::annotate(
          "segment",
          x = bar_x0,
          xend = bar_x0,
          y = 0.25,
          yend = n_tips_tree + 0.90,
          color = "#64748b",
          linewidth = 0.35
        ) +
        ggplot2::geom_text(
          data = function(d) {
            d[d$isTip & nzchar(d$bar_count_label), , drop = FALSE]
          },
          mapping = ggplot2::aes(
            x = bar_x0 + bar_span * tip_bar_frac + 0.008 * max_x,
            y = y,
            label = bar_count_label
          ),
          hjust = 0,
          size = layout_cfg$label_size * 0.80,
          color = "#334155",
          inherit.aes = FALSE
        ) +
        ggplot2::annotate(
          "segment",
          x = 0,
          xend = max_x * 0.96,
          y = n_tips_tree + 0.85,
          yend = n_tips_tree + 0.85,
          color = "#cbd5e1",
          linewidth = 0.30
        ) +
        ggplot2::annotate(
          "segment",
          x = label_x,
          xend = bar_x0 - 0.01 * max_x,
          y = n_tips_tree + 0.85,
          yend = n_tips_tree + 0.85,
          color = "#cbd5e1",
          linewidth = 0.30
        ) +
        ggplot2::annotate(
          "segment",
          x = bar_x0,
          xend = bar_x0 + bar_span,
          y = n_tips_tree + 0.85,
          yend = n_tips_tree + 0.85,
          color = "#64748b",
          linewidth = 0.35
        ) +
        ggplot2::annotate(
          "segment",
          x = bar_x0,
          xend = bar_x0 + bar_span,
          y = 0.25,
          yend = 0.25,
          color = "#64748b",
          linewidth = 0.35
        ) +
        ggplot2::geom_segment(
          data = rbind(tick_df, tick_bottom_df),
          mapping = ggplot2::aes(
            x = tick_x,
            xend = tick_x,
            y = tick_y - 0.22,
            yend = tick_y + 0.22
          ),
          color = "#64748b",
          linewidth = 0.35,
          inherit.aes = FALSE
        ) +
        ggplot2::geom_text(
          data = tick_df,
          mapping = ggplot2::aes(
            x = tick_x,
            y = tick_y + 0.45,
            label = tick_label
          ),
          size = layout_cfg$label_size * 0.76,
          color = "#475569",
          vjust = 0,
          inherit.aes = FALSE
        ) +
        ggplot2::geom_text(
          data = tick_bottom_df,
          mapping = ggplot2::aes(
            x = tick_x,
            y = tick_y - 0.45,
            label = tick_label
          ),
          size = layout_cfg$label_size * 0.76,
          color = "#475569",
          vjust = 1,
          inherit.aes = FALSE
        ) +
        header_annot(
          max_x * 0.48,
          "Phylogenetic topology (Open Tree of Life)"
        ) +
        header_annot(label_x, taxon_hdr_label, hjust = 0) +
        header_annot(bar_x0 + bar_span / 2, "Reported compounds (log scale)") +
        build_tree_guides(
          leg_spec,
          shape_guide = if (has_collapsed) {
            ggplot2::guide_legend(
              title.position = "top",
              title.hjust = 0.5,
              nrow = 1L,
              override.aes = list(size = 3.2, colour = "#334155"),
              order = 4L
            )
          } else {
            "none"
          }
        ) +
        ggplot2::coord_cartesian(clip = "off")
    },
    interactive = use_ggiraph
  )
}

#' @noRd
build_circular_si_plot <- function(
  tree,
  tr_data,
  df_classes_plot,
  max_display_compounds,
  use_ggiraph,
  base_tree_theme
) {
  n_tips <- max(1L, length(tree$tip.label))
  lbl_size <- if (n_tips > 600L) {
    0.82
  } else if (n_tips > 250L) {
    1.2
  } else {
    1.8
  }

  p_circ <- with_ggtree_handlers(
    ggtree::ggtree(
      tree,
      layout = "fan",
      open.angle = 12,
      root.position = 8,
      linewidth = 0.25,
      mapping = ggplot2::aes(color = log10(ethnobotanical_species_average))
    ) |>
      ggtree::`%<+%`(tr_data)
  ) +
    scale_ethno_color()

  if (use_ggiraph) {
    p_circ <- p_circ +
      ggiraph::geom_point_interactive(
        data = function(d) d[d$isTip, , drop = FALSE],
        mapping = ggplot2::aes(
          x = x,
          y = y,
          size = tip_size,
          tooltip = tooltip_text,
          data_id = label
        ),
        alpha = 0.85
      )
  } else {
    p_circ <- p_circ +
      ggtree::geom_tippoint(
        mapping = ggplot2::aes(size = tip_size),
        alpha = 0.85
      )
  }

  p_circ <- p_circ +
    ggtree::geom_tiplab(
      size = lbl_size,
      fontface = "italic",
      offset = 0.18
    ) +
    ggplot2::scale_size(
      name = "Known species",
      labels = label_math_10,
      range = c(0.6, 2.8),
      breaks = c(0, 1, 2, 3),
      limits = c(0, 4)
    ) +
    base_tree_theme

  fruit_data <- prepare_fruit_layer_data(
    df_classes_plot,
    tree$tip.label,
    use_ggiraph
  )
  leg_spec <- fruit_data$leg_spec
  df_cls_sub <- fruit_data$df_cls_sub
  fruit_mapping <- fruit_data$fruit_mapping

  max_r <- max(p_circ$data$x, na.rm = TRUE)
  circ_bar_r0 <- max_r * (1 + 0.026)
  circ_bar_span <- max_r * 0.20
  max_log_c <- log1p(max(1, max_display_compounds))
  c_ticks <- c(0, 10, 100, 500)
  c_ticks <- c_ticks[c_ticks <= max(1, max_display_compounds)]
  circ_tick_df <- data.frame(
    tick_x = circ_bar_r0 + circ_bar_span * (log1p(c_ticks) / max_log_c),
    tick_y = rep(n_tips + max(0.15, n_tips * 0.008), length(c_ticks)),
    tick_label = as.character(c_ticks),
    stringsAsFactors = FALSE
  )

  with_ggtree_handlers(
    with_fruit_geom(
      {
        p_circ_out <- p_circ
        if (nrow(df_cls_sub) > 0L) {
          p_circ_out <- p_circ_out +
            ggtreeExtra::geom_fruit(
              data = df_cls_sub,
              geom = "geom_col",
              mapping = fruit_mapping,
              offset = 0.026,
              pwidth = 0.20,
              axis.params = list(axis = "none"),
              grid.params = list(
                linetype = "dashed",
                color = "#cbd5e1",
                size = 0.25
              ),
              show.legend = c(fill = TRUE, size = FALSE, colour = FALSE)
            ) +
            scale_compound_fill(leg_spec)
        }
        p_circ_out +
          ggplot2::geom_text(
            data = circ_tick_df,
            mapping = ggplot2::aes(
              x = tick_x,
              y = tick_y,
              label = tick_label
            ),
            size = 2.2,
            fontface = "bold",
            color = "#475569",
            na.rm = TRUE,
            inherit.aes = FALSE
          ) +
          build_tree_guides(leg_spec)
      },
      interactive = use_ggiraph
    )
  )
}

#' @noRd
build_orphan_taxa_plot <- function(
  taxa_not_in_tree,
  df_classes_plot,
  layout_full,
  genus
) {
  if (nrow(taxa_not_in_tree) == 0L) {
    return(list(
      data = data.frame(),
      plot = ggplot2::ggplot() + ggplot2::theme_void()
    ))
  }

  orphan_plot_data <- as.data.frame(
    taxa_not_in_tree,
    stringsAsFactors = FALSE
  ) |>
    tidytable::select(
      -tidytable::any_of(c("ids", "values", "values_plot", "color"))
    ) |>
    tidytable::left_join(
      df_classes_plot |>
        tidytable::select(
          taxon_name_original,
          ids,
          values,
          values_plot,
          color
        ) |>
        tidytable::distinct(),
      by = c("taxon_name" = "taxon_name_original")
    ) |>
    tidytable::mutate(
      plot_label = format_tip_labels(taxon_name, genus),
      species_count = parse_numeric_clean(
        species_count,
        default = 0,
        min_val = 0,
        warn_context = "build_orphan_taxa_plot(species_count)"
      ),
      tip_size = compute_tip_size(species_count, genus = genus),
      ethnobotanical_count = parse_numeric_clean(
        ethnobotanical_count,
        default = 0,
        min_val = 0,
        warn_context = "build_orphan_taxa_plot(ethnobotanical_count)"
      ),
      values = ifelse(is.finite(values), values, 0),
      values_plot = ifelse(is.finite(values_plot), values_plot, 0)
    )

  orphan_leg <- build_hierarchical_legend_spec(
    df_classes_plot,
    orphan_plot_data$plot_label
  )
  if (length(orphan_leg$limits) > 0L) {
    orphan_plot_data$ids <- factor(
      as.character(orphan_plot_data$ids),
      levels = orphan_leg$limits
    )
  }

  plot_orphan_taxa <- orphan_plot_data |>
    ggplot2::ggplot(mapping = ggplot2::aes(y = plot_label)) +
    ggplot2::geom_point(
      mapping = ggplot2::aes(
        x = layout_full$orphan_point_x,
        size = tip_size,
        color = ifelse(
          ethnobotanical_count > 0,
          log10(ethnobotanical_count),
          NA_real_
        )
      ),
      shape = 16
    ) +
    ggplot2::scale_size(
      name = "Known species",
      labels = label_math_10,
      range = c(1.6, 5.4),
      breaks = c(0, 1, 2, 3),
      limits = c(0, 4)
    ) +
    ggplot2::geom_col(
      mapping = ggplot2::aes(x = values_plot, y = plot_label, fill = ids),
      inherit.aes = FALSE,
      show.legend = c(fill = TRUE, size = FALSE, colour = FALSE)
    ) +
    scale_compound_fill(orphan_leg) +
    ggplot2::geom_text(
      mapping = ggplot2::aes(
        x = layout_full$orphan_text_x,
        y = plot_label,
        label = plot_label,
        color = ifelse(
          ethnobotanical_count > 0,
          log10(ethnobotanical_count),
          NA_real_
        )
      ),
      fontface = "italic",
      hjust = 0
    ) +
    scale_ethno_color(na_value = "#4a4a4a") +
    ggplot2::scale_x_continuous(n.breaks = 4L) +
    ggplot2::scale_y_discrete(limits = rev) +
    ggplot2::theme_minimal() +
    ggplot2::guides(
      fill = ggplot2::guide_legend(
        ncol = 6L,
        byrow = TRUE,
        title.position = "top",
        override.aes = list(alpha = orphan_leg$alphas)
      )
    ) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      legend.position = "left",
      legend.text = ggplot2::element_text(colour = "#2b2b2b"),
      plot.caption = ggplot2::element_text(color = "#4a4a4a"),
      plot.margin = grid::unit(c(6, 8, 6, 8), "pt"),
      text = ggplot2::element_text(color = "#2b2b2b")
    )

  list(data = orphan_plot_data, plot = plot_orphan_taxa)
}

#' @title Plot trees
#'
#' @description
#' Plots phylogenetic trees with ethnobotanical and phytochemical overlays.
#' Uses Grafen-calibrated branch lengths with Felsenstein pruning ML ancestral
#' state reconstruction (`method = "phylo"`), highlights statistically enriched
#' ethnobotanical clades (`is_hot_node`, FDR `q < 0.05`) with red
#' diamond markers, scales tip points by `log10` species richness and
#' compound bars by `log(1 + n)`, and exports static vector (SVG/PDF),
#' interactive HTML (`ggiraph`), and iTOL v6 files.
#'
#' @include plot_trees_theme.R
#' @include plot_trees_data.R
#' @include plot_trees_export.R
#'
#' @param taxa_not_in_tree Data.frame. Taxa that are absent from the tree and
#' should be shown in the orphan panel.
#' @param tree_taxa_full phylo. Full tree object used for the overview plot.
#' @param tree_taxa_phyto phylo. Tree object restricted to taxa with reported
#' compounds or uses.
#' @param df_counted Data.frame. Count table containing tip labels and
#' summary counts such as `species_count` and `ethnobotanical_count`.
#' @param df_classes Data.frame. Classification table providing the compound
#' superclass values, colours, and per-taxon annotations.
#' @param offset Numeric. Optional override for the fruit-panel offset.
#' @param adjust_point Numeric. Optional override for the x-position of
#' orphan-panel points.
#' @param adjust_text Numeric. Optional override for the x-position of
#' orphan-panel labels.
#' @param genus Logical. If `TRUE`, tip labels are reduced to genus-level names.
#' @param drop Logical. If `TRUE`, tips not present in `df_counted` are dropped
#' before plotting.
#' @param collapse_inactive Logical. If `TRUE` (default), collapses purely
#' unstudied clades and polytomy siblings in the rectangular `tree_taxa_full`
#' plot when the tree has more than 60 tips, while keeping the circular SI
#' overview uncollapsed.
#'
#' @return A list containing the rectangular and circular tree plots,
#' interactive `girafe` widgets (when `ggiraph` is installed), the orphan-taxon
#' plot, the orphan data frame, and the derived layout settings.
#'
#' @section EDAM:
#' - Topic: `http://edamontology.org/topic_3293` (Phylogenetics)
#' - Operation: `http://edamontology.org/operation_0567`
#'   (Phylogenetic tree visualisation)
#' - Data: `http://edamontology.org/data_0872` (Phylogenetic tree)
#'
#' @keywords internal
#'
#' @examples
#' # plot_trees(...)
plot_trees <- function(
  taxa_not_in_tree,
  tree_taxa_full,
  tree_taxa_phyto,
  df_counted,
  df_classes,
  offset = NULL,
  adjust_point = NULL,
  adjust_text = NULL,
  genus = TRUE,
  drop = FALSE,
  collapse_inactive = TRUE
) {
  stopifnot(is.data.frame(taxa_not_in_tree))
  stopifnot(inherits(tree_taxa_full, "phylo"))
  stopifnot(inherits(tree_taxa_phyto, "phylo"))
  stopifnot(is.data.frame(df_counted))
  stopifnot(is.data.frame(df_classes))

  use_ggiraph <- requireNamespace("ggiraph", quietly = TRUE)

  tree_taxa_full$tip.label <- format_tip_labels(tree_taxa_full$tip.label, genus)
  tree_taxa_phyto$tip.label <- format_tip_labels(
    tree_taxa_phyto$tip.label,
    genus
  )

  df_counted_plot <- as.data.frame(df_counted, stringsAsFactors = FALSE) |>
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

  df_classes_plot <- as.data.frame(df_classes, stringsAsFactors = FALSE) |>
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
        label,
        ifelse(is.na(ids), "Unclassified", as.character(ids)),
        format(round(values, 1), trim = TRUE),
        format(round(display_count, 1), trim = TRUE)
      )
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
  }

  max_display_compounds <- if (nrow(df_classes_plot) > 0L) {
    max(df_classes_plot$display_count, 0, na.rm = TRUE)
  } else {
    0
  }
  compound_summary_by_label <- summarize_compounds_by_label(df_classes_plot)

  logger::log_trace(
    "Calculating ethnobotanical use at different levels of the tree..."
  )
  tree_data <- compute_enriched_tree(
    tree_taxa_full,
    df_counted_full,
    compound_summary_by_label,
    genus = genus
  )$data

  uncollapsed_res <- compute_enriched_tree(
    tree_taxa_full_raw,
    df_counted_plot,
    compound_summary_by_label,
    genus = genus
  )
  phylo_signal_full <- uncollapsed_res$phylo_signal
  tree_data_raw <- uncollapsed_res$data

  phyto_res <- compute_enriched_tree(
    tree_taxa_phyto,
    df_counted_plot,
    compound_summary_by_label,
    genus = genus
  )
  phylo_signal_phyto <- phyto_res$phylo_signal
  tree_data_phyto <- phyto_res$data

  layout_full <- estimate_tree_layout(
    tree_taxa_full,
    offset,
    genus_mode = genus,
    adjust_point = adjust_point,
    adjust_text = adjust_text
  )
  layout_phyto <- estimate_tree_layout(
    tree_taxa_phyto,
    offset,
    genus_mode = genus,
    adjust_point = adjust_point,
    adjust_text = adjust_text
  )
  layout_circular <- list(export_width = 28, export_height = 30)

  logger::log_trace("Plotting ...")
  base_tree_theme <- build_base_tree_theme()

  plot_tree_taxa_bars <- build_tree_bars_plot(
    tree_taxa_full,
    tree_data,
    layout_full,
    df_classes_plot,
    max_display_compounds,
    genus,
    use_ggiraph,
    base_tree_theme
  )
  plot_tree_taxa_circular_bars <- build_circular_si_plot(
    tree_taxa_full_raw,
    tree_data_raw,
    df_classes_plot,
    max_display_compounds,
    use_ggiraph,
    base_tree_theme
  )
  plot_tree_taxa_phyto_bars <- build_tree_bars_plot(
    tree_taxa_phyto,
    tree_data_phyto,
    layout_phyto,
    df_classes_plot,
    max_display_compounds,
    genus,
    use_ggiraph,
    base_tree_theme
  )

  orphan_res <- build_orphan_taxa_plot(
    taxa_not_in_tree,
    df_classes_plot,
    layout_full,
    genus
  )

  list(
    plot_tree_taxa_bars = plot_tree_taxa_bars,
    plot_tree_taxa_circular_bars = plot_tree_taxa_circular_bars,
    plot_tree_taxa_phyto_bars = plot_tree_taxa_phyto_bars,
    interactive_tree_taxa_bars = build_girafe_widget(
      plot_tree_taxa_bars,
      layout_full,
      use_ggiraph
    ),
    interactive_tree_taxa_circular_bars = build_girafe_widget(
      plot_tree_taxa_circular_bars,
      layout_circular,
      use_ggiraph
    ),
    interactive_tree_taxa_phyto_bars = build_girafe_widget(
      plot_tree_taxa_phyto_bars,
      layout_phyto,
      use_ggiraph
    ),
    plot_orphan_taxa = orphan_res$plot,
    taxa_orphan = orphan_res$data,
    layout_full = layout_full,
    layout_circular = layout_circular,
    layout_phyto = layout_phyto,
    phylo_signal_full = phylo_signal_full,
    phylo_signal_phyto = phylo_signal_phyto,
    tree_data_phyto = tree_data_phyto
  )
}
