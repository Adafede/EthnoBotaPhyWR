#' @noRd
format_tip_labels <- function(labels, genus_mode) {
  labels <- as.character(labels)
  if (genus_mode) {
    sub("_.*", "", labels)
  } else {
    labels <- sub("_ott.*", "", labels)
    gsub("_", " ", labels, fixed = TRUE)
  }
}

#' @noRd
label_math_10 <- function(x) {
  parse(text = paste0("10^", x))
}

#' @noRd
with_ggtree_handlers <- function(expr) {
  withCallingHandlers(
    expr,
    message = function(m) {
      msg <- conditionMessage(m)
      if (
        grepl(
          "Scale for y is already present|Coordinate system already present",
          msg
        )
      ) {
        invokeRestart("muffleMessage")
      }
    },
    warning = function(w) {
      msg <- conditionMessage(w)
      if (
        grepl(
          "Using `size` aesthetic for lines was deprecated",
          msg,
          fixed = TRUE
        )
      ) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

# ggtreeExtra:::ggplot_add.fruit_plot resolves `geom` by name via do.call
# inside namespace:ggtreeExtra without importing geom_col / geom_col_interactive.
#' @noRd
with_fruit_geom <- function(expr, interactive = FALSE) {
  env <- globalenv()
  geom_fn <- if (interactive) {
    ggiraph::geom_col_interactive
  } else {
    ggplot2::geom_col
  }
  had_geom <- exists("geom_col", envir = env, inherits = FALSE)
  old_geom <- if (had_geom) get("geom_col", envir = env, inherits = FALSE)
  assign("geom_col", geom_fn, envir = env)
  on.exit(
    {
      if (had_geom) {
        assign("geom_col", old_geom, envir = env)
      } else if (exists("geom_col", envir = env, inherits = FALSE)) {
        rm("geom_col", envir = env)
      }
    },
    add = TRUE
  )
  force(expr)
}

#' @noRd
visual_str_width <- function(s) {
  narrow_chars <- c(
    "i",
    "I",
    "l",
    "j",
    "t",
    "f",
    "r",
    "1",
    "(",
    ")",
    " ",
    ".",
    "-"
  )
  wide_chars <- c("M", "W", "m", "w", "Q", "G", "O", "D", "C", "U", "+")
  weights <- c(
    stats::setNames(rep(0.52, length(narrow_chars)), narrow_chars),
    stats::setNames(rep(1.32, length(wide_chars)), wide_chars)
  )
  vapply(
    as.character(s),
    function(x) {
      if (is.na(x) || !nzchar(x)) {
        return(0)
      }
      ch <- strsplit(x, "", fixed = TRUE)[[1L]]
      w <- unname(weights[ch])
      w[is.na(w)] <- 1.0
      sum(w)
    },
    numeric(1L)
  )
}

#' @noRd
build_base_tree_theme <- function() {
  ggplot2::theme(
    legend.text = ggplot2::element_text(colour = "#1e293b", size = 8.5),
    legend.title = ggplot2::element_text(
      colour = "#0f172a",
      face = "bold",
      size = 9.5
    ),
    legend.key = ggplot2::element_blank(),
    legend.key.size = grid::unit(0.38, "cm"),
    legend.spacing.x = grid::unit(0.18, "cm"),
    legend.spacing.y = grid::unit(0.16, "cm"),
    legend.box.background = ggplot2::element_rect(
      fill = "#f8fafc",
      colour = "#e2e8f0",
      linewidth = 0.4
    ),
    legend.box.margin = ggplot2::margin(8, 14, 8, 14),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "vertical",
    plot.caption = ggplot2::element_text(color = "#475569"),
    plot.margin = grid::unit(c(26, 28, 16, 14), "pt"),
    text = ggplot2::element_text(color = "#1e293b")
  )
}

#' @noRd
breaks_log10_1p <- function(limits) {
  if (length(limits) != 2L || !all(is.finite(limits))) {
    return(numeric(0L))
  }
  hi <- max(0, limits[2L])
  candidates <- c(1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000)
  c_log <- log1p(candidates) / log(10)
  kept <- c_log[c_log >= limits[1L] - 1e-9 & c_log <= hi + 1e-9]
  if (length(kept) < 3L) {
    raw_max <- max(1, expm1(hi * log(10)))
    raw_breaks <- unique(pmax(0, round(pretty(c(0, raw_max), n = 4L))))
    kept <- log1p(raw_breaks) / log(10)
    kept <- kept[kept >= limits[1L] - 1e-9 & kept <= hi + 1e-9]
  }
  kept
}

#' @noRd
label_log10_1p <- function(x) {
  ifelse(
    is.na(x),
    NA_character_,
    as.character(round(pmax(0, expm1(x * log(10)))))
  )
}

#' @noRd
scale_ethno_color <- function(na_value = "#64748b") {
  khroma::scale_color_batlow(
    name = "Known ethnobotanical species",
    range = c(0, 0.80),
    na.value = na_value,
    breaks = breaks_log10_1p,
    labels = label_log10_1p
  )
}

#' @noRd
scale_compound_fill <- function(leg_spec) {
  ggplot2::scale_fill_manual(
    name = "Compound pathway & superclass (5 shades per pathway row)",
    values = leg_spec$values,
    labels = leg_spec$labels,
    limits = leg_spec$limits,
    drop = FALSE,
    na.value = "transparent"
  )
}

#' @noRd
build_tree_guides <- function(leg_spec, shape_guide = NULL) {
  args <- list(
    colour = ggplot2::guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = grid::unit(5.5, "cm"),
      barheight = grid::unit(0.32, "cm"),
      order = 2L
    ),
    size = ggplot2::guide_legend(
      title.position = "top",
      title.hjust = 0.5,
      nrow = 1L,
      override.aes = list(shape = 16L, colour = "#334155"),
      order = 3L
    )
  )
  if (length(leg_spec$limits) > 0L) {
    args$fill <- ggplot2::guide_legend(
      ncol = 6L,
      byrow = TRUE,
      title.position = "top",
      order = 1L,
      override.aes = list(
        alpha = leg_spec$alphas,
        tooltip = NULL,
        data_id = NULL
      )
    )
  }
  if (!is.null(shape_guide)) {
    args$shape <- shape_guide
  }
  do.call(ggplot2::guides, args)
}

#' @noRd
build_hierarchical_legend_spec <- function(df_cls, tip_labels = NULL) {
  sub_df <- as.data.frame(df_cls, stringsAsFactors = FALSE)
  sub_df <- sub_df[!is.na(sub_df$ids), , drop = FALSE]
  if (!is.null(tip_labels)) {
    sub_df <- sub_df[sub_df$taxon_name %in% tip_labels, , drop = FALSE]
  }
  if (nrow(sub_df) == 0L) {
    return(list(
      limits = character(0),
      values = character(0),
      labels = character(0),
      alphas = numeric(0)
    ))
  }

  sub_df$id_chr <- as.character(sub_df$ids)
  sub_df$col_chr <- as.character(sub_df$color)
  sub_df$pathway_chr <- if ("parents" %in% names(sub_df)) {
    ifelse(
      is.na(sub_df$parents) | !nzchar(as.character(sub_df$parents)),
      sub("-.*", "", sub_df$id_chr),
      as.character(sub_df$parents)
    )
  } else {
    sub("-.*", "", sub_df$id_chr)
  }
  sub_df$grp_int <- if ("group" %in% names(sub_df)) {
    parse_integer_clean(
      sub_df$group,
      warn_context = "build_hierarchical_legend_spec(group)"
    )
  } else {
    as.integer(factor(
      sub_df$pathway_chr,
      levels = unique(sub_df$pathway_chr)
    ))
  }
  sub_df$subgrp_int <- if ("subgroup" %in% names(sub_df)) {
    parse_integer_clean(
      sub_df$subgroup,
      warn_context = "build_hierarchical_legend_spec(subgroup)"
    )
  } else {
    seq_len(nrow(sub_df))
  }

  uniq <- sub_df[
    !duplicated(sub_df$id_chr),
    c("id_chr", "col_chr", "pathway_chr", "grp_int", "subgrp_int"),
    drop = FALSE
  ]
  uniq <- uniq[order(uniq$grp_int, uniq$subgrp_int), , drop = FALSE]

  clean_sub_label <- function(id_str, pw_raw) {
    short <- sub("^[^-]+-", "", id_str)
    if (!nzchar(short)) {
      return("Unclassified")
    }
    prefix <- paste0(pw_raw, " ")
    if (startsWith(short, prefix)) {
      short <- substr(short, nchar(prefix) + 1L, nchar(short))
    }
    if (identical(short, "Other")) {
      return("Other superclass")
    }
    short
  }

  blocks <- lapply(unique(uniq$grp_int), function(g) {
    rows_g <- uniq[uniq$grp_int == g, , drop = FALSE]
    if (nrow(rows_g) > 5L) {
      rows_g <- rows_g[1:5, , drop = FALSE]
    }
    pw_raw <- rows_g$pathway_chr[1L]
    hdr_lbl <- paste0(
      toupper(gsub(" and ", " & ", pw_raw, fixed = TRUE)),
      " :"
    )
    sub_lbls <- vapply(
      seq_len(nrow(rows_g)),
      function(j) clean_sub_label(rows_g$id_chr[j], rows_g$pathway_chr[j]),
      character(1L)
    )
    n_pad <- 5L - nrow(rows_g)
    pad_ids <- if (n_pad > 0L) {
      paste0("__pad_", g, "_", seq_len(n_pad))
    } else {
      character(0)
    }
    list(
      limits = c(paste0("__hdr_", g), rows_g$id_chr, pad_ids),
      values = c(NA_character_, rows_g$col_chr, rep(NA_character_, n_pad)),
      labels = c(hdr_lbl, sub_lbls, rep("", n_pad))
    )
  })

  limits <- as.character(unlist(
    lapply(blocks, `[[`, "limits"),
    use.names = FALSE
  ))
  values <- as.character(unlist(
    lapply(blocks, `[[`, "values"),
    use.names = FALSE
  ))
  labels <- as.character(unlist(
    lapply(blocks, `[[`, "labels"),
    use.names = FALSE
  ))

  names(values) <- limits
  names(labels) <- limits
  alphas <- as.numeric(!is.na(values))

  list(
    limits = limits,
    values = values,
    labels = labels,
    alphas = alphas
  )
}

#' @noRd
compute_tree_span <- function(tree) {
  if (!is.null(tree$edge.length) && !anyNA(tree$edge.length)) {
    max(ape::node.depth.edgelength(tree), na.rm = TRUE)
  } else if (ape::Ntip(tree) <= 1L || nrow(tree$edge) == 0L) {
    1
  } else {
    max(ape::node.depth(tree, method = 2), na.rm = TRUE) - 1
  }
}

#' @noRd
estimate_tree_layout <- function(
  tree,
  preferred_offset = NULL,
  genus_mode = TRUE,
  adjust_point = NULL,
  adjust_text = NULL
) {
  tip_labels <- tree$tip.label[
    !is.na(tree$tip.label) & nzchar(tree$tip.label)
  ]
  n_tips <- max(1L, length(tip_labels))
  max_label_width <- max(nchar(tip_labels), 0L, na.rm = TRUE)
  max_visual_width <- max(visual_str_width(tip_labels), 1, na.rm = TRUE)

  tree_span <- max(1, compute_tree_span(tree))

  label_size <- if (n_tips <= 160L) {
    2.9
  } else if (n_tips <= 320L) {
    2.5
  } else {
    2.2
  }

  tip_label_offset <- 0.008 * tree_span

  fruit_width <- if (genus_mode) 0.36 else 0.34
  export_width <- max(
    18,
    min(24, 15 + 0.15 * max_label_width)
  )
  export_height <- max(
    14,
    min(64, 5.2 + 0.145 * n_tips)
  )

  panel_w_in <- max(10, (export_width - 0.6) / 1.10)
  label_w_in <- max_visual_width * label_size * 0.0218 + 0.14
  rel_label_frac <- min(0.24, label_w_in / panel_w_in)
  auto_offset <- (1 + fruit_width + 0.03) *
    rel_label_frac /
    (1 - rel_label_frac)

  fruit_offset <- preferred_offset %||%
    max(0.092, min(0.20, auto_offset))

  list(
    fruit_offset = fruit_offset,
    fruit_width = fruit_width,
    tip_label_offset = tip_label_offset,
    tree_span = tree_span,
    label_size = label_size,
    max_visual_width = max_visual_width,
    orphan_point_x = adjust_point %||% -0.2,
    orphan_text_x = adjust_text %||% -0.05,
    export_width = export_width,
    export_height = export_height
  )
}
