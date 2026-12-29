#' @noRd
build_girafe_widget <- function(plot_obj, layout_cfg, use_ggiraph) {
  if (!use_ggiraph) {
    return(NULL)
  }
  ggiraph::girafe(
    ggobj = plot_obj,
    width_svg = layout_cfg$export_width,
    height_svg = layout_cfg$export_height,
    options = list(
      ggiraph::opts_hover(
        css = "stroke:#000000;stroke-width:1.5px;fill-opacity:1;"
      ),
      ggiraph::opts_tooltip(
        css = paste0(
          "background-color:#1e293b;color:#f8fafc;padding:8px 12px;",
          "border-radius:6px;font-family:system-ui,sans-serif;",
          "font-size:12px;line-height:1.4;",
          "box-shadow:0 4px 12px rgba(0,0,0,0.25);"
        )
      ),
      ggiraph::opts_zoom(min = 0.5, max = 10),
      ggiraph::opts_toolbar(saveaspng = TRUE)
    )
  )
}

#' @title Export tree bundle (SVG, PDF, and interactive HTML)
#'
#' @description
#' Saves the static tree plot to the target path (`.svg`), alongside a
#' publication-ready vector `.pdf` and a searchable interactive `.html` widget
#' (when `ggiraph` and `htmlwidgets` are installed).
#'
#' @param plot_obj ggplot object returned by `plot_trees()`.
#' @param girafe_obj Optional `girafe` htmlwidget returned by `plot_trees()`.
#' @param layout_cfg Layout list (`export_width`, `export_height`) from
#' `plot_trees()`.
#' @param file_path Character. Target output path (typically ending in `.svg` or
#' `.pdf`).
#' @param title Character. Title shown in the interactive HTML search bar.
#'
#' @return Character vector of written file paths.
#' @noRd
export_tree_bundle <- function(
  plot_obj,
  girafe_obj,
  layout_cfg,
  file_path,
  title = "Phylogenetic Tree"
) {
  w <- layout_cfg$export_width %||% 20
  h <- layout_cfg$export_height %||% 28

  ggplot2::ggsave(
    filename = file_path,
    plot = plot_obj,
    width = w,
    height = h,
    limitsize = FALSE,
    create.dir = TRUE
  )
  written <- file_path

  base_no_ext <- sub("\\.[A-Za-z0-9]+$", "", file_path)
  pdf_path <- paste0(base_no_ext, ".pdf")
  if (!identical(pdf_path, file_path)) {
    # Use grDevices::pdf (ggsave "pdf") rather than cairo_pdf: CRAN macOS R
    # reports capabilities("cairo") == TRUE without XQuartz (/opt/X11), where
    # cairo_pdf() warns and exits without creating the output file.
    ggplot2::ggsave(
      filename = pdf_path,
      plot = plot_obj,
      device = "pdf",
      width = w,
      height = h,
      limitsize = FALSE,
      create.dir = TRUE
    )
    written <- c(written, pdf_path)
  }

  if (
    !is.null(girafe_obj) &&
      requireNamespace("htmlwidgets", quietly = TRUE)
  ) {
    html_path <- paste0(base_no_ext, ".html")
    # htmlwidgets removes its asset directory after embedding it. The
    # default <name>_files directory may already belong to another export.
    assets <- tempfile("widget_", tmpdir = dirname(html_path))
    on.exit(unlink(assets, recursive = TRUE), add = TRUE)
    htmlwidgets::saveWidget(
      libdir = basename(assets),
      widget = girafe_obj,
      file = normalizePath(html_path, mustWork = FALSE),
      selfcontained = TRUE,
      title = title
    )
    if (file.exists(html_path)) {
      inject_tree_search_bar(html_path, title = title)
      written <- c(written, html_path)
    }
  }

  invisible(written)
}

#' @title Export iTOL tree and annotation files
#'
#' @description
#' Exports a Newick `.tre` file alongside three official iTOL v6 annotation
#' datasets (`DATASET_GRADIENT` for ethnobotanical species, `DATASET_SIMPLEBAR`
#' for species richness, and `DATASET_MULTIBAR` for compound superclass counts
#' with matching `microshades` hex colors) ready for drag-and-drop into
#' `https://itol.embl.de`.
#'
#' @param tree `phylo` object.
#' @param df_counted Data.frame with `taxon_name`, `species_count`, and
#' `ethnobotanical_count`.
#' @param df_classes Data.frame with `taxon_name`, `ids`, `values`, and `color`.
#' @param out_dir Character. Output directory for the iTOL files.
#' @param prefix Character. Filename prefix.
#' @param genus Logical. Whether tip labels are genus-level.
#'
#' @return Character vector of written file paths.
#' @noRd
export_itol_files <- function(
  tree,
  df_counted,
  df_classes,
  out_dir,
  prefix,
  genus = TRUE
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  clean_id <- function(x) {
    gsub(" ", "_", format_tip_labels(x, genus), fixed = TRUE)
  }

  tree_itol <- tree
  tree_itol$tip.label <- clean_id(tree_itol$tip.label)
  if (!is.null(tree_itol$node.label)) {
    tree_itol$node.label <- gsub(" ", "_", tree_itol$node.label, fixed = TRUE)
  }
  tre_path <- file.path(out_dir, paste0(prefix, "_tree.tre"))
  ape::write.tree(tree_itol, file = tre_path)

  cnt <- as.data.frame(df_counted, stringsAsFactors = FALSE)
  cnt$id <- clean_id(cnt$taxon_name)
  cnt <- cnt[
    cnt$id %in% tree_itol$tip.label & !duplicated(cnt$id),
    ,
    drop = FALSE
  ]

  ethno_path <- file.path(out_dir, paste0(prefix, "_itol_ethnobotany.txt"))
  ethno_vals <- parse_numeric_clean(
    cnt$ethnobotanical_count,
    default = 0,
    min_val = 0,
    warn_context = "export_itol_files(ethnobotanical_count)"
  )
  ethno_lines <- c(
    "DATASET_GRADIENT",
    "SEPARATOR TAB",
    "DATASET_LABEL\tlog10(1 + ethnobotanical species)",
    "COLOR\t#148F77",
    "COLOR_MIN\t#001959",
    "COLOR_MAX\t#E68653",
    "DATA",
    sprintf("%s\t%.4f", cnt$id, log10(1 + ethno_vals))
  )
  writeLines(ethno_lines, ethno_path, useBytes = TRUE)

  sp_path <- file.path(out_dir, paste0(prefix, "_itol_species_richness.txt"))
  sp_vals <- parse_numeric_clean(
    cnt$species_count,
    default = 0,
    min_val = 0,
    warn_context = "export_itol_files(species_count)"
  )
  sp_lines <- c(
    "DATASET_SIMPLEBAR",
    "SEPARATOR TAB",
    "DATASET_LABEL\tKnown species count",
    "COLOR\t#334155",
    "DATA",
    sprintf("%s\t%d", cnt$id, as.integer(round(sp_vals)))
  )
  writeLines(sp_lines, sp_path, useBytes = TRUE)

  written <- c(tre_path, ethno_path, sp_path)

  cls <- as.data.frame(df_classes, stringsAsFactors = FALSE)
  cls$id <- clean_id(cls$taxon_name)
  cls <- cls[
    !is.na(cls$ids) & cls$id %in% tree_itol$tip.label,
    ,
    drop = FALSE
  ]
  if (nrow(cls) > 0L) {
    cls$id_chr <- as.character(cls$ids)
    cls$col_chr <- as.character(cls$color)
    cls$col_chr[is.na(cls$col_chr) | !nzchar(cls$col_chr)] <- "#94a3b8"
    u_cls <- cls[!duplicated(cls$id_chr), c("id_chr", "col_chr"), drop = FALSE]
    u_cls <- u_cls[order(u_cls$id_chr), , drop = FALSE]
    field_ids <- u_cls$id_chr
    field_cols <- u_cls$col_chr

    taxa_ids <- unique(cls$id)
    mat <- matrix(
      0,
      nrow = length(taxa_ids),
      ncol = length(field_ids),
      dimnames = list(taxa_ids, field_ids)
    )
    v <- parse_numeric_clean(
      cls$values,
      default = NA_real_,
      warn_context = "export_itol_files(values)"
    )
    ok <- is.finite(v) & v > 0
    if (any(ok)) {
      dt_agg <- data.table::data.table(
        r = cls$id[ok],
        c = cls$id_chr[ok],
        x = v[ok]
      )
      agg <- dt_agg[, lapply(.SD, sum), by = c("r", "c"), .SDcols = "x"]
      mat[cbind(agg$r, agg$c)] <- agg$x
    }

    row_lines <- vapply(
      taxa_ids,
      function(tid) {
        paste(
          c(tid, format(round(mat[tid, ], 2), trim = TRUE)),
          collapse = "\t"
        )
      },
      character(1L)
    )
    bar_path <- file.path(
      out_dir,
      paste0(prefix, "_itol_compounds_multibar.txt")
    )
    bar_lines <- c(
      "DATASET_MULTIBAR",
      "SEPARATOR TAB",
      "DATASET_LABEL\tCompound superclasses",
      "COLOR\t#4E7705",
      paste(c("FIELD_COLORS", field_cols), collapse = "\t"),
      paste(c("FIELD_LABELS", field_ids), collapse = "\t"),
      "DATA",
      unname(row_lines)
    )
    writeLines(bar_lines, bar_path, useBytes = TRUE)
    written <- c(written, bar_path)
  }

  invisible(written)
}

#' @noRd
inject_tree_search_bar <- function(html_path, title = "Phylogenetic Tree") {
  lines <- readLines(html_path, warn = FALSE, encoding = "UTF-8")
  body_idx <- grep("<body[^>]*>", lines)
  end_idx <- grep("</body>", lines, fixed = TRUE)
  if (length(body_idx) == 0L || length(end_idx) == 0L) {
    return(invisible(FALSE))
  }

  toolbar_html <- sprintf(
    paste0(
      '<div id="eb-search-bar" style="position:sticky;top:0;z-index:9999;',
      "background:#0f172a;color:#f8fafc;padding:10px 16px;",
      "font-family:system-ui,-apple-system,sans-serif;font-size:13px;",
      "display:flex;align-items:center;gap:12px;",
      'box-shadow:0 2px 8px rgba(0,0,0,0.2);">',
      '<strong style="font-size:14px;">%s</strong>',
      '<input id="eb-search-input" type="search" ',
      'placeholder="Search taxon or clade..." ',
      'style="padding:5px 10px;border-radius:4px;border:1px solid #475569;',
      'background:#1e293b;color:#f8fafc;width:320px;font-size:13px;" />',
      '<button id="eb-prev-btn" style="padding:4px 10px;border-radius:4px;',
      "border:1px solid #475569;background:#334155;color:#f8fafc;",
      'cursor:pointer;">Prev</button>',
      '<button id="eb-next-btn" style="padding:4px 10px;border-radius:4px;',
      "border:1px solid #475569;background:#334155;color:#f8fafc;",
      'cursor:pointer;">Next</button>',
      '<span id="eb-search-status" style="color:#94a3b8;">',
      "Hover tips/bars for details; scroll/drag inside tree to zoom/pan.",
      "</span></div>"
    ),
    escape_html(title)
  )

  search_js <- paste0(
    "<script>",
    "(function(){",
    "var input=document.getElementById('eb-search-input');",
    "var status=document.getElementById('eb-search-status');",
    "var prevBtn=document.getElementById('eb-prev-btn');",
    "var nextBtn=document.getElementById('eb-next-btn');",
    "var matches=[],idx=0;",
    "function clearHighlights(){",
    "document.querySelectorAll('.eb-match-text').forEach(function(el){",
    "el.style.fill=el.getAttribute('data-orig-fill')||'';",
    "el.style.fontWeight=el.getAttribute('data-orig-fw')||'';",
    "el.classList.remove('eb-match-text');});",
    "}",
    "function focusMatch(i){",
    "if(!matches.length)return;",
    "idx=(i+matches.length)%matches.length;",
    "var el=matches[idx];",
    "el.scrollIntoView({behavior:'smooth',block:'center',inline:'center'});",
    "status.textContent=(idx+1)+' of '+matches.length+' matches';",
    "}",
    "function runSearch(){",
    "clearHighlights();matches=[];idx=0;",
    "var q=(input.value||'').trim().toLowerCase();",
    "if(!q){status.textContent='Hover tips/bars for details;';return;}",
    "document.querySelectorAll('svg text').forEach(function(el){",
    "var txt=(el.textContent||'').toLowerCase();",
    "if(txt.indexOf(q)!==-1){",
    "if(!el.hasAttribute('data-orig-fill'))",
    "el.setAttribute('data-orig-fill',el.style.fill||'');",
    "if(!el.hasAttribute('data-orig-fw'))",
    "el.setAttribute('data-orig-fw',el.style.fontWeight||'');",
    "el.style.fill='#dc2626';el.style.fontWeight='900';",
    "el.classList.add('eb-match-text');matches.push(el);",
    "}});",
    "if(matches.length){focusMatch(0);}else{status.textContent='0 matches';}",
    "}",
    "input.addEventListener('input',runSearch);",
    "nextBtn.addEventListener('click',function(){focusMatch(idx+1);});",
    "prevBtn.addEventListener('click',function(){focusMatch(idx-1);});",
    "})();</script>"
  )

  b1 <- body_idx[1L]
  lines[b1] <- paste0(lines[b1], "\n", toolbar_html)
  e1 <- end_idx[length(end_idx)]
  lines[e1] <- paste0(search_js, "\n", lines[e1])
  writeLines(lines, html_path, useBytes = TRUE)
  invisible(TRUE)
}
