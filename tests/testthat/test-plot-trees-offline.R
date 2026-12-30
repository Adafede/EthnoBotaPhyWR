test_that("plot_trees handles empty orphans, >60-tip clade collapsing, and fan layout", {
  plot_tr <- pkg_internal("plot_trees")

  set.seed(123)
  n_tips <- 65L
  tip_names <- sprintf("Genus%02d", seq_len(n_tips))
  tr_full <- ape::rcoal(n_tips, tip.label = tip_names)
  tr_phyto <- ape::keep.tip(tr_full, tip_names[1:6])

  df_counted <- data.frame(
    taxon = paste0("Q", seq_len(n_tips)),
    taxon_name = tip_names,
    taxon_id_ott = as.character(seq_len(n_tips)),
    compounds_count = c(5L, 3L, 2L, 0L, 0L, 1L, rep(0L, n_tips - 6L)),
    species_count = c(10L, 8L, 4L, 20L, 5L, 2L, rep(3L, n_tips - 6L)),
    ethnobotanical_count = c(2L, 0L, 1L, 4L, 1L, 0L, rep(0L, n_tips - 6L)),
    stringsAsFactors = FALSE
  )

  df_comp <- data.frame(
    organism = c("Genus01", "Genus01", "Genus02", "Genus03", "Genus06"),
    species = c("Genus01", "Genus01", "Genus02", "Genus03", "Genus06"),
    sample = c("Genus01", "Genus01", "Genus02", "Genus03", "Genus06"),
    best_candidate_1 = c(
      "Terpenoids",
      "Alkaloids",
      "Terpenoids",
      "Other",
      "Terpenoids"
    ),
    best_candidate_2 = c(
      "Monoterpenoids",
      "Indoles",
      "Diterpenoids",
      NA,
      "Monoterpenoids"
    ),
    best_candidate_3 = c("Iridoids", "Simple", "Abietanes", NA, "Iridoids"),
    stringsAsFactors = FALSE
  )
  df_classes <- make_plotted_classes(df_comp)

  orphan_df <- make_orphan_df(df_counted)

  plots <- plot_tr(
    taxa_not_in_tree = orphan_df,
    tree_taxa_full = tr_full,
    tree_taxa_phyto = tr_phyto,
    df_counted = df_counted,
    df_classes = df_classes,
    collapse_inactive = TRUE
  )

  expect_s3_class(plots$plot_tree_taxa_bars, "gg")
  expect_s3_class(plots$plot_tree_taxa_circular_bars, "gg")
  expect_s3_class(plots$plot_tree_taxa_phyto_bars, "gg")
  expect_s3_class(plots$plot_orphan_taxa, "gg")
  expect_lt(
    sum(plots$plot_tree_taxa_bars$data$isTip, na.rm = TRUE),
    n_tips
  )
})

test_that("export_itol_files and export_tree_bundle write valid offline outputs", {
  exp_itol <- pkg_internal("export_itol_files")

  tr <- ape::read.tree(text = "(Alpha_ott1:1,(Beta_ott2:1,Gamma_ott3:1):1);")
  df_cnt <- data.frame(
    taxon_name = c("Alpha", "Beta", "Gamma"),
    compounds_count = c(4L, 1L, 0L),
    species_count = c(10L, 3L, 2L),
    ethnobotanical_count = c(2L, 0L, 1L),
    stringsAsFactors = FALSE
  )
  df_cls <- data.frame(
    organism = c("Alpha", "Beta"),
    species = c("Alpha", "Beta"),
    sample = c("Alpha", "Beta"),
    best_candidate_1 = c("Terpenoids", "Alkaloids"),
    best_candidate_2 = c("Monoterpenoids", "Indoles"),
    best_candidate_3 = c("Iridoids", "Simple"),
    stringsAsFactors = FALSE
  ) |>
    make_plotted_classes()

  out_dir <- tempfile("itol_test_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  written <- exp_itol(
    tree = tr,
    df_counted = df_cnt,
    df_classes = df_cls,
    out_dir = out_dir,
    prefix = "Test_genera",
    genus = TRUE
  )

  expect_true(all(file.exists(written)))
  expect_length(written, 4L)

  tr_written <- ape::read.tree(file.path(out_dir, "Test_genera_tree.tre"))
  expect_setequal(tr_written$tip.label, c("Alpha", "Beta", "Gamma"))

  ethno_lines <- readLines(file.path(
    out_dir,
    "Test_genera_itol_ethnobotany.txt"
  ))
  expect_identical(ethno_lines[1L], "DATASET_GRADIENT")
  data_rows <- ethno_lines[
    (which(ethno_lines == "DATA") + 1L):length(ethno_lines)
  ]
  data_ids <- vapply(strsplit(data_rows, "\t"), `[`, character(1L), 1L)
  expect_true(all(data_ids %in% tr_written$tip.label))

  if (requireNamespace("svglite", quietly = TRUE)) {
    exp_bundle <- pkg_internal("export_tree_bundle")
    p_min <- ggplot2::ggplot(
      data.frame(x = 1, y = 1),
      ggplot2::aes(x = x, y = y)
    ) +
      ggplot2::geom_point()
    svg_out <- file.path(out_dir, "bundle.svg")
    pdf_out <- file.path(out_dir, "bundle.pdf")
    bundle_written <- expect_no_warning(
      exp_bundle(
        plot_obj = p_min,
        girafe_obj = NULL,
        layout_cfg = list(export_width = 6, export_height = 4),
        file_path = svg_out
      )
    )
    expect_true(all(c(svg_out, pdf_out) %in% bundle_written))
    expect_true(file.exists(svg_out))
    expect_true(file.exists(pdf_out))
    expect_gt(file.info(pdf_out)$size, 0)
  }
})

test_that("inject_tree_search_bar escapes HTML title and orphan plot handles zero counts", {
  inj <- pkg_internal("inject_tree_search_bar")
  plot_tr <- pkg_internal("plot_trees")

  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_html), add = TRUE)
  writeLines("<html><body><div>ok</div></body></html>", tmp_html)
  inj(tmp_html, title = 'Tree <script>alert("xss")</script>')
  html_out <- paste(readLines(tmp_html), collapse = "\n")
  expect_false(grepl("<script>alert", html_out, fixed = TRUE))
  expect_true(grepl(
    "&lt;script&gt;alert(&quot;xss&quot;)",
    html_out,
    fixed = TRUE
  ))

  tr <- ape::read.tree(text = "(GenA:1,GenB:1);")
  df_cnt <- data.frame(
    taxon = c("Q1", "Q2", "Q3"),
    taxon_name = c("GenA", "GenB", "GenOrphan"),
    taxon_id_ott = c("1", "2", "3"),
    compounds_count = c(2L, 0L, 1L),
    species_count = c(5L, 2L, 3L),
    ethnobotanical_count = c(1L, 0L, 0L),
    stringsAsFactors = FALSE
  )
  df_cls <- data.frame(
    organism = c("GenA", "GenOrphan"),
    species = c("GenA", "GenOrphan"),
    sample = c("GenA", "GenOrphan"),
    best_candidate_1 = c("Terpenoids", "Alkaloids"),
    best_candidate_2 = c("Monoterpenoids", "Indoles"),
    best_candidate_3 = c("Iridoids", "Simple"),
    stringsAsFactors = FALSE
  ) |>
    make_plotted_classes()

  orphan_df <- make_orphan_df(df_cnt, 3L)

  res <- plot_tr(
    taxa_not_in_tree = orphan_df,
    tree_taxa_full = tr,
    tree_taxa_phyto = tr,
    df_counted = df_cnt,
    df_classes = df_cls
  )
  expect_s3_class(res$plot_orphan_taxa, "gg")
})

test_that("plot_trees handles empty df_classes, all-zero >60-tip trees, drop=TRUE, and genus=FALSE", {
  plot_tr <- pkg_internal("plot_trees")

  set.seed(99)
  n_tips <- 65L
  tip_names <- sprintf("Gen%02d_sp_ott%d", seq_len(n_tips), seq_len(n_tips))
  tr_big <- ape::rcoal(n_tips, tip.label = tip_names)
  df_zero <- data.frame(
    taxon = paste0("Q", seq_len(n_tips)),
    taxon_name = sprintf("Gen%02d sp", seq_len(n_tips)),
    taxon_id_ott = as.character(seq_len(n_tips)),
    compounds_count = rep(0L, n_tips),
    species_count = rep(1L, n_tips),
    ethnobotanical_count = rep(0L, n_tips),
    stringsAsFactors = FALSE
  )
  empty_cls <- data.frame(
    taxon_name = character(0),
    ids = character(0),
    values = numeric(0),
    color = character(0),
    parents = character(0),
    group = integer(0),
    subgroup = integer(0),
    stringsAsFactors = FALSE
  )

  # Include an unmatched tip to verify drop = TRUE
  tr_extra <- ape::rcoal(
    n_tips + 1L,
    tip.label = c(tip_names, "Extra_taxon_ott999")
  )
  res_zero <- plot_tr(
    taxa_not_in_tree = df_zero[0, , drop = FALSE],
    tree_taxa_full = tr_extra,
    tree_taxa_phyto = ape::keep.tip(tr_big, tip_names[1:3]),
    df_counted = df_zero,
    df_classes = empty_cls,
    genus = FALSE,
    drop = TRUE,
    collapse_inactive = TRUE
  )
  expect_s3_class(res_zero$plot_tree_taxa_bars, "gg")
  expect_s3_class(res_zero$plot_tree_taxa_circular_bars, "gg")
  expect_s3_class(res_zero$plot_tree_taxa_phyto_bars, "gg")
  expect_s3_class(res_zero$plot_orphan_taxa, "gg")
  expect_false("Extra taxon" %in% res_zero$plot_tree_taxa_bars$data$label)
  expect_true("Gen01 sp" %in% res_zero$plot_tree_taxa_phyto_bars$data$label)
})

test_that("extracted plot_trees helpers behave accurately on boundary inputs", {
  scale_fruit <- pkg_internal("scale_fruit_values_by_taxon")
  leg_fn <- pkg_internal("build_hierarchical_legend_spec")
  post_fn <- pkg_internal("postorder_subtrees")

  empty_res <- scale_fruit(
    data.frame(
      label = character(0),
      values = numeric(0),
      stringsAsFactors = FALSE
    ),
    data.frame(
      label = character(0),
      compounds_count = numeric(0),
      stringsAsFactors = FALSE
    )
  )
  expect_identical(nrow(empty_res), 0L)
  expect_true(all(
    c("values_plot", "bar_frac", "display_count") %in% names(empty_res)
  ))

  zero_leg <- leg_fn(
    data.frame(
      taxon_name = "A",
      ids = NA_character_,
      color = "#000000",
      stringsAsFactors = FALSE
    )
  )
  expect_identical(length(zero_leg$limits), 0L)

  tr <- ape::read.tree(text = "(A:1,(B:1,C:1):1);")
  parts <- post_fn(tr)
  expect_length(parts, 2L)
  expect_setequal(parts[[1L]], 1:3)
  expect_setequal(parts[[2L]], 2:3)
  tr1 <- ape::read.tree(text = "(A);")
  tr1$Nnode <- 0L
  expect_identical(post_fn(tr1), list())

  drop_fn <- pkg_internal("drop_tree_tips")
  expect_identical(drop_fn(tr, character(0)), tr)
  expect_identical(drop_fn(tr, c("A", "B", "C")), tr)
  expect_identical(ape::Ntip(drop_fn(tr, 1L)), 2L)
})

test_that("compute_tree_span and estimate_tree_layout match ggtree span to 1e-12", {
  span_fn <- pkg_internal("compute_tree_span")
  lay_fn <- pkg_internal("estimate_tree_layout")

  e <- new.env(parent = emptyenv())
  utils::data(
    "trees_0a36a629b86fd2f0f119c3c4147667e1",
    package = "EthnoBotaPhyWR",
    envir = e
  )
  tr_orch <- e$trees_0a36a629b86fd2f0f119c3c4147667e1$tree_taxa_full

  set.seed(12)
  tr_no_bl <- ape::rtree(15L)
  tr_no_bl$edge.length <- NULL
  tr_un_bl <- ape::unroot(ape::rtree(15L))
  tr_un_nobl <- ape::unroot(ape::rtree(15L))
  tr_un_nobl$edge.length <- NULL

  cases <- list(
    orchid_full = tr_orch,
    orchid_grafen = ape::compute.brlen(tr_orch, method = "Grafen"),
    rooted_bl = ape::rtree(15L),
    rooted_nobl = tr_no_bl,
    unrooted_bl = tr_un_bl,
    unrooted_nobl = tr_un_nobl,
    poly_nobl = ape::read.tree(text = "(A,B,(C,D,E));"),
    poly_bl = ape::read.tree(text = "(A:1,B:2,(C:0.5,D:1.5,E:2.5):3);")
  )
  for (nm in names(cases)) {
    tr_i <- cases[[nm]]
    ref_x <- max(
      ggtree::ggtree(tr_i, layout = "rectangular")$data$x,
      na.rm = TRUE
    )
    expect_equal(span_fn(tr_i), ref_x, tolerance = 1e-12, info = nm)
    expect_equal(
      lay_fn(tr_i)$tree_span,
      max(1, ref_x),
      tolerance = 1e-12,
      info = nm
    )
  }

  tr1 <- ape::read.tree(text = "(Solo);")
  expect_identical(span_fn(tr1), 1)
  expect_identical(lay_fn(ape::rtree(200L))$label_size, 2.5)
})

test_that("clade label, axis geometry, legend spec, and static plot helpers cover all branches", {
  clean_lbl <- pkg_internal("clean_clade_node_label")
  fmt_lbl <- pkg_internal("format_collapsed_label")
  geom_fn <- pkg_internal("compute_bar_axis_geometry")
  leg_fn <- pkg_internal("build_hierarchical_legend_spec")
  vw_fn <- pkg_internal("visual_str_width")
  bars_fn <- pkg_internal("build_tree_bars_plot")
  circ_fn <- pkg_internal("build_circular_si_plot")
  theme_fn <- pkg_internal("build_base_tree_theme")
  lay_fn <- pkg_internal("estimate_tree_layout")

  expect_true(is.na(clean_lbl(NULL)))
  expect_true(is.na(clean_lbl(NA_character_)))
  expect_true(is.na(clean_lbl("mrcaott1ott2")))
  expect_true(is.na(clean_lbl("Eukaryota")))
  expect_identical(clean_lbl("Epidendroideae ott123"), "Epidendroideae")
  expect_identical(clean_lbl("Vandeae (tribe)"), "Vandeae")
  expect_true(is.na(clean_lbl("'Eukaryota_ott99'")))
  expect_true(is.na(clean_lbl("Eukaryota (domain in something) ott12")))
  expect_identical(
    clean_lbl("'Epidendroideae_sub_ott12'"),
    "Epidendroideae sub"
  )

  expect_identical(fmt_lbl("Clade", 3L, c("Other")), "Clade (+2)")
  expect_identical(fmt_lbl("Clade", 3L, c("Clade (+2)")), "Clade (+2).1")

  expect_equal(unname(vw_fn(c("", NA_character_))), c(0, 0))

  tr <- ape::read.tree(text = "(GenA:1,(GenB:1,GenC_very_long_name:1):1);")
  lay <- lay_fn(tr)
  p_dat <- data.frame(
    isTip = c(TRUE, TRUE, TRUE, FALSE, FALSE),
    label = c("GenA", "GenB", "GenC_very_long_name", "", ""),
    y = c(1, 2, 3, 1.5, 2.5),
    tip_bar_frac = c(0.8, 0.2, 0, NA, NA),
    stringsAsFactors = FALSE
  )
  g_hi <- geom_fn(tr, p_dat, lay, max_display_compounds = 1500)
  expect_true("1500" %in% g_hi$tick_df$tick_label)
  expect_gt(nrow(g_hi$grid_df), 0L)
  expect_gt(nrow(g_hi$leader_df), 0L)

  g_zero <- geom_fn(
    tr,
    transform(p_dat, tip_bar_frac = 0),
    lay,
    max_display_compounds = 0
  )
  expect_identical(nrow(g_zero$grid_df), 1L)
  expect_identical(nrow(g_zero$leader_df), 0L)

  df_leg <- data.frame(
    taxon_name = c("GenA", "GenA", "GenA", "GenA", "GenA", "GenA", "GenA"),
    ids = c(
      "Terpenoids-Terpenoids Mono",
      "Terpenoids-Other",
      "Terpenoids-",
      "Terpenoids-Sesqui",
      "Terpenoids-Di",
      "Terpenoids-Tri",
      "Alkaloids-Indoles"
    ),
    color = rep("#112233", 7L),
    stringsAsFactors = FALSE
  )
  spec <- leg_fn(df_leg)
  expect_true("Mono" %in% spec$labels)
  expect_true("Other superclass" %in% spec$labels)
  expect_true("Unclassified" %in% spec$labels)

  # Non-interactive (use_ggiraph = FALSE) plot builders
  tr_static <- ape::read.tree(text = "(GenA:1,(GenB:1,GenC:1):1);")
  lay_static <- lay_fn(tr_static)
  df_cnt <- data.frame(
    taxon = c("Q1", "Q2", "Q3"),
    taxon_name = c("GenA", "GenB", "GenC"),
    label = c("GenA", "GenB", "GenC"),
    taxon_id_ott = c("1", "2", "3"),
    compounds_count = c(3L, 1L, 0L),
    species_count = c(5L, 2L, 1L),
    ethnobotanical_count = c(2L, 0L, 1L),
    is_collapsed = FALSE,
    collapsed_members = "",
    stringsAsFactors = FALSE
  )
  df_cls <- data.frame(
    organism = c("GenA", "GenB"),
    species = c("GenA", "GenB"),
    sample = c("GenA", "GenB"),
    best_candidate_1 = c("Terpenoids", "Alkaloids"),
    best_candidate_2 = c("Monoterpenoids", "Indoles"),
    best_candidate_3 = c("Iridoids", "Simple"),
    stringsAsFactors = FALSE
  ) |>
    make_plotted_classes() |>
    tidytable::mutate(
      taxon_name_original = taxon_name,
      plot_label = taxon_name,
      label = taxon_name
    ) |>
    pkg_internal("scale_fruit_values_by_taxon")(df_cnt) |>
    tidytable::mutate(bar_tooltip = "tip")
  tr_data <- pkg_internal("compute_enriched_tree")(
    tr_static,
    df_cnt,
    pkg_internal("summarize_compounds_by_label")(df_cls),
    genus = TRUE
  )$data
  p_static <- bars_fn(
    tr_static,
    tr_data,
    lay_static,
    df_cls,
    genus = TRUE,
    use_ggiraph = FALSE,
    base_tree_theme = theme_fn()
  )
  p_circ <- circ_fn(
    tr_static,
    tr_data,
    df_cls,
    use_ggiraph = FALSE,
    base_tree_theme = theme_fn()
  )
  expect_s3_class(p_static, "gg")
  expect_s3_class(p_circ, "gg")

  # Force static hot-node ggplot layer evaluation
  p_static_built <- ggplot2::ggplot_build(p_static)
  expect_s3_class(p_static_built$plot, "gg")
})

test_that("additional plot_trees data, theme, export, and circular label-size branches work offline", {
  drop_fn <- pkg_internal("drop_tree_tips")
  tip_sz <- pkg_internal("scale_tip_sizes")
  scale_fruit <- pkg_internal("scale_fruit_values_by_taxon")
  collapse_fn <- pkg_internal("collapse_unstudied_clades")
  girafe_fn <- pkg_internal("build_girafe_widget")
  exp_itol <- pkg_internal("export_itol_files")
  inj <- pkg_internal("inject_tree_search_bar")
  with_fg <- pkg_internal("with_fruit_geom")
  circ_fn <- pkg_internal("build_circular_si_plot")
  theme_fn <- pkg_internal("build_base_tree_theme")

  # drop_tree_tips preserves tip_id_ott
  tr_ott <- ape::read.tree(text = "(A:1,(B:1,C:1):1);")
  tr_ott$tip_id_ott <- c("1", "2", "3")
  tr_dropped <- drop_fn(tr_ott, "B")
  expect_identical(tr_dropped$tip_id_ott, c("1", "3"))

  # scale_tip_sizes empty input
  expect_identical(tip_sz(numeric(0)), numeric(0))

  # scale_fruit_values_by_taxon without compounds_count and all-zero totals
  df_cls0 <- data.frame(
    label = c("A", "B"),
    values = c(0, 0),
    stringsAsFactors = FALSE
  )
  df_cnt_no_comp <- data.frame(
    label = c("A", "B"),
    stringsAsFactors = FALSE
  )
  sf0 <- scale_fruit(df_cls0, df_cnt_no_comp)
  expect_identical(sf0$bar_frac, c(0, 0))
  expect_identical(sf0$values_plot, c(0, 0))

  # collapse_unstudied_clades: missing compounds_count, valid node.label,
  # tip_id_ott, multi_sibs sibling collapse, and n_before <= 3 termination
  n_tot <- 62L
  # Build tree: ((Act1, Inact01, Inact02), (Inact03..Inact61))
  sub_inact <- sprintf("Inact%02d:1", 3:61)
  nwk_inact <- paste0(
    "(",
    paste(sub_inact, collapse = ","),
    "):1"
  )
  nwk_full <- paste0("((Act1:1,Inact01:1,Inact02:1):1,", nwk_inact, ");")
  tr_col <- ape::read.tree(text = nwk_full)
  tr_col$node.label <- c("Root", "", "CladeX ott99")
  tr_col$tip_id_ott <- as.character(seq_len(n_tot))
  df_cnt_col <- data.frame(
    taxon_name = tr_col$tip.label,
    ethnobotanical_count = ifelse(tr_col$tip.label == "Act1", 2L, 0L),
    species_count = rep(1L, n_tot),
    stringsAsFactors = FALSE
  )
  df_cls_col <- data.frame(
    taxon_name = character(0),
    ids = character(0),
    values = numeric(0),
    stringsAsFactors = FALSE
  )
  col_res <- collapse_fn(tr_col, df_cnt_col, df_cls_col)
  expect_lte(ape::Ntip(col_res$tree), 3L)
  expect_true(any(grepl("^CladeX \\(\\+", col_res$tree$tip.label)))
  expect_true(anyNA(col_res$tree$tip_id_ott))

  # build_girafe_widget returns NULL when use_ggiraph = FALSE
  expect_null(girafe_fn(ggplot2::ggplot(), list(), use_ggiraph = FALSE))

  # export_itol_files normalizes node.label spaces
  tr_nl <- ape::read.tree(
    text = "(Alpha_ott1:1,(Beta_ott2:1,Gamma_ott3:1)Inner_node:1)Root_node:1;"
  )
  tr_nl$node.label <- c("Root node", "Inner node")
  out_dir <- tempfile("itol_nl_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  df_cnt_nl <- data.frame(
    taxon_name = c("Alpha", "Beta", "Gamma"),
    compounds_count = c(1L, 0L, 0L),
    species_count = c(2L, 1L, 1L),
    ethnobotanical_count = c(1L, 0L, 0L),
    stringsAsFactors = FALSE
  )
  exp_itol(tr_nl, df_cnt_nl, df_cls_col, out_dir, prefix = "Nl", genus = TRUE)
  tr_nl_out <- ape::read.tree(file.path(out_dir, "Nl_tree.tre"))
  expect_identical(tr_nl_out$node.label, c("Root_node", "Inner_node"))

  # inject_tree_search_bar returns FALSE when <body> is absent
  tmp_no_body <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_no_body), add = TRUE)
  writeLines("<html><div>no body</div></html>", tmp_no_body)
  expect_false(inj(tmp_no_body))

  # with_fruit_geom restores pre-existing geom_col in globalenv()
  had_geom <- exists("geom_col", envir = globalenv(), inherits = FALSE)
  old_geom <- if (had_geom) {
    get("geom_col", envir = globalenv(), inherits = FALSE)
  } else {
    NULL
  }
  on.exit(
    {
      if (had_geom) {
        assign("geom_col", old_geom, envir = globalenv())
      } else if (exists("geom_col", envir = globalenv(), inherits = FALSE)) {
        rm("geom_col", envir = globalenv())
      }
    },
    add = TRUE
  )
  sentinel <- function(...) "sentinel"
  assign("geom_col", sentinel, envir = globalenv())
  with_fg(
    expect_true(exists("geom_col", envir = globalenv())),
    interactive = FALSE
  )
  expect_identical(
    get("geom_col", envir = globalenv(), inherits = FALSE),
    sentinel
  )

  # build_circular_si_plot label_size branches (>250 and >600 tips)
  make_circ_inputs <- function(n) {
    tips <- sprintf("G%03d", seq_len(n))
    tr_c <- ape::stree(n, type = "star")
    tr_c$tip.label <- tips
    tr_c$edge.length <- rep(1, n)
    td <- data.frame(
      label = tips,
      ethnobotanical_species_average = rep(1, n),
      tip_size = rep(0.5, n),
      tip_shape = rep(16L, n),
      label_face = rep("italic", n),
      tooltip_text = tips,
      stringsAsFactors = FALSE
    )
    dc <- data.frame(
      taxon_name = "G001",
      label = "G001",
      ids = "Terpenoids-Mono",
      values = 1,
      display_count = 1,
      values_plot = 0.5,
      color = "#112233",
      bar_tooltip = "tip",
      stringsAsFactors = FALSE
    )
    list(tree = tr_c, td = td, dc = dc)
  }
  c260 <- make_circ_inputs(260L)
  p260 <- circ_fn(c260$tree, c260$td, c260$dc, FALSE, theme_fn())
  expect_s3_class(p260, "gg")
  c610 <- make_circ_inputs(610L)
  p610 <- circ_fn(c610$tree, c610$td, c610$dc, FALSE, theme_fn())
  expect_s3_class(p610, "gg")
})

test_that("rescale_fruit_for_tree, compute_compound_ticks, iTOL zero-species, and placeholder behave accurately", {
  rescale_fn <- pkg_internal("rescale_fruit_for_tree")
  ticks_fn <- pkg_internal("compute_compound_ticks")
  bars_fn <- pkg_internal("build_tree_bars_plot")
  theme_fn <- pkg_internal("build_base_tree_theme")
  lay_fn <- pkg_internal("estimate_tree_layout")
  exp_itol <- pkg_internal("export_itol_files")
  inj <- pkg_internal("inject_tree_search_bar")
  collapse_fn <- pkg_internal("collapse_unstudied_clades")

  # Global max taxon "AbsentMax" (500) is absent from tree; in-tree max "GenA" (10)
  # must rescale to bar_frac == 1 and max_display_compounds == 10
  df_cls <- data.frame(
    label = c("AbsentMax", "GenA", "GenB"),
    values = c(500, 10, 2),
    display_count = c(500, 10, 2),
    bar_frac = c(1, log1p(10) / log1p(500), log1p(2) / log1p(500)),
    values_plot = c(1, log1p(10) / log1p(500), log1p(2) / log1p(500)),
    ids = c("Terpenoids-Mono", "Terpenoids-Mono", "Alkaloids-Indoles"),
    color = c("#112233", "#112233", "#445566"),
    taxon_name = c("AbsentMax", "GenA", "GenB"),
    bar_tooltip = "tip",
    stringsAsFactors = FALSE
  )
  rsc <- rescale_fn(df_cls, c("GenA", "GenB"))
  expect_identical(rsc$max_display_compounds, 10)
  expect_equal(unname(rsc$tip_bar_frac[["GenA"]]), 1, tolerance = 1e-12)
  expect_equal(
    unname(rsc$tip_bar_frac[["GenB"]]),
    log1p(2) / log1p(10),
    tolerance = 1e-12
  )
  expect_identical(
    nrow(rescale_fn(df_cls[0, , drop = FALSE], "GenA")$df_cls),
    0L
  )

  # Dynamic ticks cover both small and >1000 maxima
  expect_identical(ticks_fn(0), c(0, 1))
  expect_identical(ticks_fn(10), c(0, 1, 10))
  expect_true(all(c(0, 1000, 2500) %in% ticks_fn(3000)))

  # build_tree_bars_plot applies in-tree rescaling and dynamic scale_size upper limit
  tr <- ape::read.tree(text = "(GenA:1,GenB:1);")
  df_cnt <- data.frame(
    taxon = c("Q1", "Q2"),
    taxon_name = c("GenA", "GenB"),
    label = c("GenA", "GenB"),
    taxon_id_ott = c("1", "2"),
    compounds_count = c(10L, 2L),
    species_count = c(1e5, 2),
    ethnobotanical_count = c(1L, 0L),
    is_collapsed = FALSE,
    collapsed_members = "",
    stringsAsFactors = FALSE
  )
  tr_data <- pkg_internal("compute_enriched_tree")(
    tr,
    df_cnt,
    pkg_internal("summarize_compounds_by_label")(df_cls),
    genus = TRUE
  )$data
  p_bars <- bars_fn(
    tr,
    tr_data,
    lay_fn(tr),
    df_cls,
    genus = TRUE,
    use_ggiraph = FALSE,
    base_tree_theme = theme_fn()
  )
  sz_scale <- p_bars$scales$get_scales("size")
  expect_gte(sz_scale$limits[2L], 5)
  expect_equal(
    p_bars$data$tip_bar_frac[p_bars$data$isTip & p_bars$data$label == "GenA"],
    1,
    tolerance = 1e-12
  )

  # export_itol_files preserves zero-species genera as 0 (not 1)
  out_dir <- tempfile("itol_zero_sp_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  df_cnt_zero <- data.frame(
    taxon_name = c("GenA", "GenB"),
    compounds_count = c(0L, 0L),
    species_count = c(0L, 12L),
    ethnobotanical_count = c(0L, 1L),
    stringsAsFactors = FALSE
  )
  exp_itol(tr, df_cnt_zero, df_cls[0, , drop = FALSE], out_dir, "Zero", TRUE)
  sp_lines <- readLines(file.path(out_dir, "Zero_itol_species_richness.txt"))
  expect_true("GenA\t0" %in% sp_lines)
  expect_true("GenB\t12" %in% sp_lines)

  # inject_tree_search_bar uses a taxon-agnostic placeholder
  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_html), add = TRUE)
  writeLines("<html><body><div>ok</div></body></html>", tmp_html)
  inj(tmp_html, title = "Any Family")
  html_txt <- paste(readLines(tmp_html), collapse = "\n")
  expect_true(grepl(
    'placeholder="Search taxon or clade..."',
    html_txt,
    fixed = TRUE
  ))
  expect_false(grepl("Dendrobium", html_txt, fixed = TRUE))
  expect_false(grepl("Vanilla", html_txt, fixed = TRUE))

  # collapse_unstudied_clades uses deduplicated cnt_lookup
  n_tot <- 62L
  tips <- sprintf("G%02d", seq_len(n_tot))
  tr_c <- ape::rcoal(n_tot, tip.label = tips)
  df_dup <- data.frame(
    taxon_name = c(tips[1L], tips),
    ethnobotanical_count = c(9L, rep(2L, n_tot)),
    species_count = c(5L, rep(1L, n_tot)),
    stringsAsFactors = FALSE
  )
  res_c <- collapse_fn(
    tr_c,
    df_dup,
    data.frame(
      taxon_name = character(0),
      ids = character(0),
      values = numeric(0),
      stringsAsFactors = FALSE
    )
  )
  expect_identical(nrow(res_c$df_counted), n_tot)
  expect_identical(
    res_c$df_counted$ethnobotanical_count[
      res_c$df_counted$taxon_name == tips[1L]
    ],
    9L
  )

  # Ethnobotanical branch color uses log10(1 + x) matching iTOL gradient
  col_expr <- paste(format(p_bars$mapping$colour), collapse = " ")
  expect_true(grepl(
    "log1p\\(ethnobotanical_species_average\\)\\s*/\\s*log\\(10\\)",
    col_expr
  ))

  brk_fn <- pkg_internal("breaks_log10_1p")
  lbl_fn <- pkg_internal("label_log10_1p")
  brks_wide <- brk_fn(c(0, log10(1 + 66)))
  expect_identical(lbl_fn(brks_wide), c("1", "2", "5", "10", "20", "50"))
  brks_narrow <- brk_fn(c(0, log10(2)))
  expect_true(all(c("0", "1") %in% lbl_fn(brks_narrow)))
  expect_identical(lbl_fn(NA_real_), NA_character_)
})

test_that("tooltip escaping, iTOL NA color fallback, extension-less export, static label_x, and analyze_tree_traits work", {
  analyze_fn <- pkg_internal("analyze_tree_traits")
  plot_tr <- pkg_internal("plot_trees")
  exp_itol <- pkg_internal("export_itol_files")
  exp_pipe <- pkg_internal("export_pipeline_trees_and_itol")

  tr <- ape::read.tree(text = "(Gen<A>:1,GenB:1);")
  df_cnt <- data.frame(
    taxon = c("Q1", "Q2"),
    taxon_name = c("Gen<A>", "GenB"),
    taxon_id_ott = c("1", "2"),
    compounds_count = c(2L, 1L),
    species_count = c(5L, 2L),
    ethnobotanical_count = c(1L, 0L),
    stringsAsFactors = FALSE
  )
  df_cls <- data.frame(
    taxon_name = c("Gen<A>", "GenB"),
    ids = c("Zeta-Class<1>", "Alpha-Class"),
    values = c(2, 1),
    color = c(NA_character_, "#112233"),
    parents = c("Zeta", "Alpha"),
    group = c(2L, 1L),
    subgroup = c(1L, 1L),
    stringsAsFactors = FALSE
  )

  analysis <- analyze_fn(
    tree_taxa_full = tr,
    tree_taxa_phyto = tr,
    df_counted = df_cnt,
    df_classes = df_cls,
    genus = TRUE
  )
  expect_true(any(grepl(
    "Gen&lt;A&gt;",
    analysis$tree_data$tooltip_text,
    fixed = TRUE
  )))
  expect_true(any(grepl(
    "Zeta-Class&lt;1&gt;",
    analysis$df_classes_plot$bar_tooltip,
    fixed = TRUE
  )))

  plots <- plot_tr(
    taxa_not_in_tree = make_orphan_df(df_cnt),
    tree_taxa_full = tr,
    tree_taxa_phyto = tr,
    df_counted = df_cnt,
    df_classes = df_cls,
    analysis = analysis
  )
  expect_identical(plots$phylo_signal_full, analysis$phylo_signal_full)
  expect_identical(plots$tree_data_phyto, analysis$tree_data_phyto)

  # Static bars plot uses geom_text at x = label_x (not geom_tiplab)
  p_static <- pkg_internal("build_tree_bars_plot")(
    tree = analysis$tree_taxa_full,
    tr_data = analysis$tree_data,
    layout_cfg = plots$layout_full,
    df_classes_plot = analysis$df_classes_plot,
    genus = TRUE,
    use_ggiraph = FALSE,
    base_tree_theme = pkg_internal("build_base_tree_theme")()
  )
  text_layers <- Filter(
    function(l) inherits(l$geom, "GeomText"),
    p_static$layers
  )
  expect_true(any(vapply(
    text_layers,
    function(l) {
      !is.null(l$mapping$x) &&
        grepl(
          "label_x",
          paste(format(l$mapping$x), collapse = " "),
          fixed = TRUE
        )
    },
    logical(1L)
  )))

  # export_itol_files coalesces NA color to #94a3b8 and sorts field IDs
  out_dir <- tempfile("itol_na_col_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  exp_itol(tr, df_cnt, df_cls, out_dir, prefix = "NaCol", genus = TRUE)
  mb_lines <- readLines(file.path(
    out_dir,
    "NaCol_itol_compounds_multibar.txt"
  ))
  expect_true(
    "FIELD_LABELS\tAlpha-Class\tZeta-Class<1>" %in% mb_lines
  )
  expect_true(
    "FIELD_COLORS\t#112233\t#94a3b8" %in% mb_lines
  )

  # export_pipeline_trees_and_itol handles extension-less export_tree_full
  seen_paths <- new.env(parent = emptyenv())
  seen_paths$files <- character(0)
  testthat::local_mocked_bindings(
    export_tree_bundle = function(file_path, ...) {
      seen_paths$files <- c(seen_paths$files, file_path)
      invisible(file_path)
    },
    export_itol_files = function(...) invisible(character(0)),
    .package = "EthnoBotaPhyWR"
  )
  extless <- file.path(out_dir, "tree_full")
  exp_pipe(
    taxon_name = "TestFam",
    plots_gen = plots,
    plots_sub = plots,
    trees_gen = list(tree_taxa_full = tr, tree_taxa_phyto = tr),
    trees_sub = list(tree_taxa_phyto = tr),
    taxa_ethno_counted = df_cnt,
    taxa_classes = df_cls,
    taxa_known_sub = df_cnt,
    taxa_classes_sub = df_cls,
    export_tree_full = extless,
    export_tree_phyto = file.path(out_dir, "phyto.svg"),
    export_tree_phyto_sub = file.path(out_dir, "sub.svg"),
    export_table_counts = file.path(out_dir, "counts.tsv")
  )
  expect_true(paste0(extless, "_circular_si") %in% seen_paths$files)
})

test_that("hot clades are tested against the whole family on every genus tree", {
  analyze_fn <- pkg_internal("analyze_tree_traits")
  full <- ape::read.tree(text = "(((A,B),(C,D)),((E,F),(G,H)));")
  phyto <- ape::keep.tip(full, c("A", "B", "E"))
  df_cnt <- data.frame(
    taxon_name = LETTERS[1:8],
    taxon_id_ott = as.character(1:8),
    compounds_count = c(1L, 1L, 0L, 0L, 1L, 0L, 0L, 0L),
    species_count = c(10, 10, 40, 40, 50, 50, 50, 50),
    ethnobotanical_count = c(8, 7, 0, 0, 1, 0, 0, 0),
    stringsAsFactors = FALSE
  )
  df_cls <- data.frame(
    taxon_name = character(0),
    ids = character(0),
    values = numeric(0),
    color = character(0),
    stringsAsFactors = FALSE
  )
  res <- analyze_fn(full, phyto, df_cnt, df_cls)
  clade_ab <- function(d, tr) d[d$node == ape::getMRCA(tr, c("A", "B")), ]
  # 15 of 20 species used in (A, B), against 16 of 300 in the family
  expect_identical(
    clade_ab(res$tree_data_phyto, res$tree_taxa_phyto)$hot_node_pval,
    stats::phyper(14, 16, 284, 20, lower.tail = FALSE)
  )
  expect_identical(
    clade_ab(res$tree_data_phyto, res$tree_taxa_phyto)$hot_node_qval,
    clade_ab(res$tree_data_raw, res$tree_taxa_full_raw)$hot_node_qval
  )
  # The phyto root spans the family: 16 used of 300 known, not 16 of 70
  root <- res$tree_data_phyto[res$tree_data_phyto$node == 4L, ]
  expect_match(root$tooltip_text, "Ethnobotanical species: 16 of 300 known")
})

test_that("a genus has the same empirical Bayes rate on every tree and in the table", {
  analyze_fn <- pkg_internal("analyze_tree_traits")
  eb <- pkg_internal("eb_beta_binomial_rate")
  full <- ape::read.tree(text = "(((A,B),(C,D)),((E,F),(G,H)));")
  phyto <- ape::keep.tip(full, c("A", "B", "E"))
  # I has a use and species but no place in the tree
  df_cnt <- data.frame(
    taxon_name = LETTERS[1:9],
    taxon_id_ott = as.character(1:9),
    compounds_count = c(1L, 1L, 0L, 0L, 1L, 0L, 0L, 0L, 0L),
    species_count = c(10, 10, 40, 40, 50, 50, 50, 50, 30),
    ethnobotanical_count = c(8, 7, 0, 0, 1, 0, 0, 0, 9),
    stringsAsFactors = FALSE
  )
  df_cls <- data.frame(
    taxon_name = character(0),
    ids = character(0),
    values = numeric(0),
    color = character(0),
    stringsAsFactors = FALSE
  )
  res <- analyze_fn(full, phyto, df_cnt, df_cls)
  rate <- eb(df_cnt$ethnobotanical_count, df_cnt$species_count)
  for (tree_data in list(res$tree_data_raw, res$tree_data_phyto)) {
    tips <- tree_data[tree_data$is_tip, ]
    expect_equal(tips$eb_rate, rate[match(tips$label, df_cnt$taxon_name)])
  }
})

test_that("species-level trees report no rate and test no clade", {
  analyze_fn <- pkg_internal("analyze_tree_traits")
  tr <- ape::read.tree(text = "((Gen_a,Gen_b),(Gen_c,Gen_d));")
  df_cnt <- data.frame(
    taxon_name = c("Gen a", "Gen b", "Gen c", "Gen d"),
    taxon_id_ott = as.character(1:4),
    compounds_count = c(0L, 0L, 3L, 2L),
    species_count = 1L,
    ethnobotanical_count = c(1L, 1L, 0L, 0L),
    stringsAsFactors = FALSE
  )
  df_cls <- data.frame(
    taxon_name = character(0),
    ids = character(0),
    values = numeric(0),
    color = character(0),
    stringsAsFactors = FALSE
  )
  res <- analyze_fn(tr, tr, df_cnt, df_cls, genus = FALSE, drop = TRUE)
  expect_true(all(is.na(res$tree_data$hot_node_pval)))
  expect_false(any(grepl("rate", res$tree_data$tooltip_text)))
  expect_null(res$phylo_signal_full)
})

test_that("single-tip trees render without ladderize error and circular plot draws dashed tick circles", {
  tr1 <- ape::read.tree(text = "(Solo:1);")
  tr1$node.label <- "Root"
  df_cnt1 <- data.frame(
    taxon = "Q1",
    taxon_name = "Solo",
    label = "Solo",
    taxon_id_ott = "1",
    compounds_count = 1L,
    species_count = 1L,
    ethnobotanical_count = 1L,
    is_collapsed = FALSE,
    collapsed_members = "",
    stringsAsFactors = FALSE
  )
  df_cls1 <- data.frame(
    taxon_name = "Solo",
    label = "Solo",
    ids = "Terpenoids-Mono",
    values = 1,
    display_count = 1,
    bar_frac = 1,
    values_plot = 1,
    color = "#112233",
    bar_tooltip = "tip",
    stringsAsFactors = FALSE
  )
  tr_data1 <- pkg_internal("compute_enriched_tree")(
    tr1,
    df_cnt1,
    pkg_internal("summarize_compounds_by_label")(df_cls1),
    genus = TRUE
  )$data
  theme_fn <- pkg_internal("build_base_tree_theme")()
  lay1 <- pkg_internal("estimate_tree_layout")(tr1)
  expect_s3_class(
    pkg_internal("build_tree_bars_plot")(
      tr1,
      tr_data1,
      lay1,
      df_cls1,
      TRUE,
      FALSE,
      theme_fn
    ),
    "gg"
  )
  p_c1 <- pkg_internal("build_circular_si_plot")(
    tr1,
    tr_data1,
    df_cls1,
    FALSE,
    theme_fn
  )
  expect_s3_class(p_c1, "gg")

  # Multi-tip circular plot with non-zero root.position matches ggtreeExtra
  # geometry: bar origin at max_r + 0.026 * (max_r - min_r), bar width
  # 0.20 * max_r, and dashed circular grid lines at plotted tick radii
  tr3 <- ape::read.tree(text = "(A:1,(B:1,C:1):1);")
  df_cnt3 <- data.frame(
    taxon = c("Q1", "Q2", "Q3"),
    taxon_name = c("A", "B", "C"),
    label = c("A", "B", "C"),
    taxon_id_ott = c("1", "2", "3"),
    compounds_count = c(529L, 206L, 0L),
    species_count = c(1L, 1L, 1L),
    ethnobotanical_count = c(1L, 0L, 0L),
    is_collapsed = FALSE,
    collapsed_members = "",
    stringsAsFactors = FALSE
  )
  df_cls3 <- data.frame(
    taxon_name = c("A", "B"),
    label = c("A", "B"),
    ids = c("Terpenoids-Mono", "Terpenoids-Mono"),
    values = c(529, 206),
    display_count = c(529, 206),
    bar_frac = c(1, 1),
    values_plot = c(1, log1p(206) / log1p(529)),
    color = c("#112233", "#112233"),
    bar_tooltip = c("a", "b"),
    stringsAsFactors = FALSE
  )
  tr_data3 <- pkg_internal("compute_enriched_tree")(
    tr3,
    df_cnt3,
    pkg_internal("summarize_compounds_by_label")(df_cls3),
    genus = TRUE
  )$data
  p_c3 <- pkg_internal("build_circular_si_plot")(
    tr3,
    tr_data3,
    df_cls3,
    FALSE,
    theme_fn
  )
  gb3 <- ggplot2::ggplot_build(p_c3)
  geom_classes <- vapply(
    p_c3$layers,
    function(l) class(l$geom)[1L],
    character(1L)
  )
  col_idx <- which(geom_classes == "GeomCol")
  vline_idx <- which(geom_classes == "GeomVline")
  text_idx <- which(geom_classes == "GeomText")
  expect_length(vline_idx, 1L)
  col_df <- gb3$data[[col_idx[1L]]]
  vline_x <- gb3$data[[vline_idx[1L]]]$xintercept
  text_df <- gb3$data[[text_idx[1L]]]
  min_r <- min(p_c3$data$x, na.rm = TRUE)
  max_r <- max(p_c3$data$x, na.rm = TRUE)
  expect_equal(
    min(col_df$xmin),
    max_r + 0.026 * (max_r - min_r),
    tolerance = 1e-6
  )
  expect_equal(
    vline_x[text_df$label == "0"],
    min(col_df$xmin),
    tolerance = 1e-6
  )
  expect_equal(
    max(col_df$xmax) - min(col_df$xmin),
    0.20 * max_r,
    tolerance = 1e-6
  )
  tick_500 <- vline_x[text_df$label == "500"]
  expect_equal(
    tick_500,
    min(col_df$xmin) + 0.20 * max_r * (log1p(500) / log1p(529)),
    tolerance = 1e-6
  )
  expect_lt(min(col_df$xmax), tick_500)
  expect_gt(max(col_df$xmax), tick_500)
})

test_that("tree plotting forwards warnings unrelated to line size", {
  handle <- pkg_internal("with_ggtree_handlers")
  expect_no_warning(handle(warning(
    "Using `size` aesthetic for lines was deprecated"
  )))
  expect_warning(
    handle(warning("Removed missing tips")),
    "Removed missing tips"
  )
})
