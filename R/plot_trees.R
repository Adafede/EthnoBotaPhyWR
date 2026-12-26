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
add_tree_tip_layers <- function(p_base, layout_cfg, label_x, use_ggiraph) {
  hot_filter <- function(d) {
    d[!d$isTip & !is.na(d$is_hot_node) & d$is_hot_node, , drop = FALSE]
  }
  tip_filter <- function(d) d[d$isTip, , drop = FALSE]
  if (use_ggiraph) {
    return(
      p_base +
        ggiraph::geom_point_interactive(
          data = hot_filter,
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
          data = tip_filter,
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
          data = tip_filter,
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
    )
  }
  p_base +
    ggplot2::geom_point(
      data = hot_filter,
      mapping = ggplot2::aes(x = x, y = y),
      shape = 18L,
      size = 3.2,
      color = "#dc2626",
      inherit.aes = FALSE
    ) +
    ggtree::geom_tippoint(
      mapping = ggplot2::aes(size = tip_size, shape = tip_shape)
    ) +
    ggplot2::geom_text(
      data = tip_filter,
      mapping = ggplot2::aes(
        x = label_x,
        y = y,
        label = label,
        fontface = label_face
      ),
      hjust = 0,
      size = layout_cfg$label_size
    )
}

#' @noRd
add_bar_axis_layers <- function(
  p_out,
  geom,
  layout_cfg,
  max_x,
  label_x,
  taxon_hdr_label
) {
  bar_x0 <- geom$bar_x0
  bar_span <- geom$bar_span
  n_tips_tree <- geom$n_tips_tree
  tick_df <- geom$tick_df
  tick_bottom_df <- geom$tick_bottom_df
  grid_df <- geom$grid_df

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
    header_annot(bar_x0 + bar_span / 2, "Reported compounds (log scale)")
}

#' @noRd
build_tree_bars_plot <- function(
  tree,
  tr_data,
  layout_cfg,
  df_classes_plot,
  genus,
  use_ggiraph,
  base_tree_theme
) {
  max_x <- layout_cfg$tree_span
  label_x <- max_x + layout_cfg$tip_label_offset
  has_collapsed <- any(tr_data$is_collapsed, na.rm = TRUE)
  rescaled <- rescale_fruit_for_tree(df_classes_plot, tree$tip.label)
  df_classes_tree <- rescaled$df_cls
  if ("tip_bar_frac" %in% names(tr_data)) {
    frac_idx <- match(
      tr_data$label,
      names(rescaled$tip_bar_frac),
      incomparables = NA_character_
    )
    tr_data$tip_bar_frac <- ifelse(
      tr_data$is_tip & !is.na(frac_idx),
      rescaled$tip_bar_frac[frac_idx],
      0
    )
  }
  size_max <- max(4, ceiling(max(tr_data$tip_size, 0, na.rm = TRUE)))

  p_base <- ggtree::ggtree(
    tree,
    layout = "rectangular",
    ladderize = ape::Ntip(tree) > 1L,
    linewidth = 0.45,
    mapping = ggplot2::aes(
      color = log1p(ethnobotanical_species_average) / log(10)
    )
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

  p_base <- add_tree_tip_layers(p_base, layout_cfg, label_x, use_ggiraph) +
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
      limits = c(0, size_max),
      guide = if (genus) "legend" else "none"
    ) +
    base_tree_theme

  fruit_data <- prepare_fruit_layer_data(
    df_classes_tree,
    tree$tip.label,
    use_ggiraph
  )
  leg_spec <- fruit_data$leg_spec
  df_cls_sub <- fruit_data$df_cls_sub
  fruit_mapping <- fruit_data$fruit_mapping

  geom <- compute_bar_axis_geometry(
    tree = tree,
    p_base_data = p_base$data,
    layout_cfg = layout_cfg,
    max_display_compounds = rescaled$max_display_compounds
  )

  taxon_hdr_label <- if (has_collapsed) {
    "Taxon (+N collapsed)"
  } else if (genus) {
    "Genus"
  } else {
    "Species / Taxon"
  }

  with_fruit_geom(
    {
      p_out <- p_base +
        ggplot2::geom_segment(
          data = geom$leader_df,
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
      add_bar_axis_layers(
        p_out = p_out,
        geom = geom,
        layout_cfg = layout_cfg,
        max_x = max_x,
        label_x = label_x,
        taxon_hdr_label = taxon_hdr_label
      ) +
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
  use_ggiraph,
  base_tree_theme
) {
  n_tips <- max(1L, length(tree$tip.label))
  rescaled <- rescale_fruit_for_tree(df_classes_plot, tree$tip.label)
  df_classes_tree <- rescaled$df_cls
  size_max <- max(4, ceiling(max(tr_data$tip_size, 0, na.rm = TRUE)))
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
      ladderize = ape::Ntip(tree) > 1L,
      linewidth = 0.25,
      mapping = ggplot2::aes(
        color = log1p(ethnobotanical_species_average) / log(10)
      )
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
      limits = c(0, size_max)
    ) +
    base_tree_theme

  fruit_data <- prepare_fruit_layer_data(
    df_classes_tree,
    tree$tip.label,
    use_ggiraph
  )
  leg_spec <- fruit_data$leg_spec
  df_cls_sub <- fruit_data$df_cls_sub
  fruit_mapping <- fruit_data$fruit_mapping

  min_r <- min(p_circ$data$x, na.rm = TRUE)
  max_r <- max(p_circ$data$x, na.rm = TRUE)
  span_r <- max(max_r - min_r, 1e-6)
  circ_bar_r0 <- max_r + 0.026 * span_r
  circ_bar_span <- 0.20 * max(max_r, 1e-6)
  max_log_c <- log1p(max(1, rescaled$max_display_compounds))
  c_ticks <- compute_compound_ticks(rescaled$max_display_compounds)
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
              show.legend = c(fill = TRUE, size = FALSE, colour = FALSE)
            ) +
            scale_compound_fill(leg_spec)
        }
        p_circ_out +
          ggplot2::geom_vline(
            xintercept = circ_tick_df$tick_x,
            linetype = "dashed",
            color = "#cbd5e1",
            linewidth = 0.25
          ) +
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

  size_max <- max(4, ceiling(max(orphan_plot_data$tip_size, 0, na.rm = TRUE)))
  plot_orphan_taxa <- orphan_plot_data |>
    ggplot2::ggplot(mapping = ggplot2::aes(y = plot_label)) +
    ggplot2::geom_point(
      mapping = ggplot2::aes(
        x = layout_full$orphan_point_x,
        size = tip_size,
        color = ifelse(
          ethnobotanical_count > 0,
          log1p(ethnobotanical_count) / log(10),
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
      limits = c(0, size_max)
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
          log1p(ethnobotanical_count) / log(10),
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

#' Render phylogenetic trees with ethnobotanical and phytochemical overlays
#'
#' Uses Grafen-calibrated branch lengths with Felsenstein pruning ML ancestral
#' state reconstruction (`method = "phylo"`), highlights enriched ethnobotanical
#' clades (`is_hot_node`, FDR `q < 0.05`) with red diamond markers, scales tip
#' point area by `log10` species richness and compound bars by `log(1 + n)`, and
#' returns static `ggplot` objects and interactive `ggiraph` widgets (when
#' installed) ready for export via `export_tree_bundle()` and
#' `export_itol_files()`.
#'
#' @noRd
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
  collapse_inactive = TRUE,
  analysis = NULL
) {
  stopifnot(
    is.data.frame(taxa_not_in_tree),
    inherits(tree_taxa_full, "phylo"),
    inherits(tree_taxa_phyto, "phylo"),
    is.data.frame(df_counted),
    is.data.frame(df_classes)
  )

  use_ggiraph <- requireNamespace("ggiraph", quietly = TRUE)

  if (is.null(analysis)) {
    analysis <- analyze_tree_traits(
      tree_taxa_full = tree_taxa_full,
      tree_taxa_phyto = tree_taxa_phyto,
      df_counted = df_counted,
      df_classes = df_classes,
      genus = genus,
      drop = drop,
      collapse_inactive = collapse_inactive
    )
  }

  tree_taxa_full <- analysis$tree_taxa_full
  tree_taxa_full_raw <- analysis$tree_taxa_full_raw
  tree_taxa_phyto <- analysis$tree_taxa_phyto
  df_classes_plot <- analysis$df_classes_plot
  tree_data <- analysis$tree_data
  tree_data_raw <- analysis$tree_data_raw
  tree_data_phyto <- analysis$tree_data_phyto
  phylo_signal_full <- analysis$phylo_signal_full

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
    genus,
    use_ggiraph,
    base_tree_theme
  )
  plot_tree_taxa_circular_bars <- build_circular_si_plot(
    tree_taxa_full_raw,
    tree_data_raw,
    df_classes_plot,
    use_ggiraph,
    base_tree_theme
  )
  plot_tree_taxa_phyto_bars <- build_tree_bars_plot(
    tree_taxa_phyto,
    tree_data_phyto,
    layout_phyto,
    df_classes_plot,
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
    tree_data_phyto = tree_data_phyto
  )
}
