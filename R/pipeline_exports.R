#' @noRd
log_phylo_signal <- function(sig, label) {
  if (!is.null(sig) && is.finite(sig$K)) {
    logger::log_info(
      sprintf(
        paste0(
          "Phylogenetic signal across %s (Blomberg's K): ",
          "K = %.3f (permutation p = %.3f across %d contrasts)"
        ),
        label,
        sig$K,
        sig$p_val,
        sig$n_contrasts
      )
    )
  }
}

#' @noRd
export_pipeline_trees_and_itol <- function(
  taxon_name,
  plots_gen,
  plots_sub,
  trees_gen,
  trees_sub,
  taxa_ethno_counted,
  taxa_classes,
  taxa_known_sub,
  taxa_classes_sub,
  export_tree_full,
  export_tree_phyto,
  export_tree_phyto_sub,
  export_table_counts
) {
  export_tree_circular <- sub(
    "\\.([A-Za-z0-9]+)$",
    "_circular_si.\\1",
    export_tree_full
  )
  bundles <- list(
    list(
      plot_obj = plots_gen$plot_tree_taxa_bars,
      girafe_obj = plots_gen$interactive_tree_taxa_bars,
      layout_cfg = plots_gen$layout_full,
      file_path = export_tree_full,
      title = paste0(
        taxon_name,
        " - Full Genus Tree (Collapsed Unstudied Clades)"
      )
    ),
    list(
      plot_obj = plots_gen$plot_tree_taxa_circular_bars,
      girafe_obj = plots_gen$interactive_tree_taxa_circular_bars,
      layout_cfg = plots_gen$layout_circular,
      file_path = export_tree_circular,
      title = paste0(
        taxon_name,
        " - Uncollapsed Circular Genus Tree (Supplementary)"
      )
    ),
    list(
      plot_obj = plots_gen$plot_tree_taxa_phyto_bars,
      girafe_obj = plots_gen$interactive_tree_taxa_phyto_bars,
      layout_cfg = plots_gen$layout_phyto,
      file_path = export_tree_phyto,
      title = paste0(taxon_name, " - Phytochemical & Ethnobotanical Genus Tree")
    ),
    list(
      plot_obj = plots_sub$plot_tree_taxa_phyto_bars,
      girafe_obj = plots_sub$interactive_tree_taxa_phyto_bars,
      layout_cfg = plots_sub$layout_phyto,
      file_path = export_tree_phyto_sub,
      title = paste0(taxon_name, " - Species-Level Phytochemical Tree")
    )
  )
  for (b in bundles) {
    export_tree_bundle(
      plot_obj = b$plot_obj,
      girafe_obj = b$girafe_obj,
      layout_cfg = b$layout_cfg,
      file_path = b$file_path,
      title = b$title
    )
  }

  itol_dir <- file.path(dirname(export_table_counts), "itol")
  itol_specs <- list(
    list(
      tree = trees_gen$tree_taxa_full,
      df_counted = taxa_ethno_counted,
      df_classes = taxa_classes,
      prefix = paste0(taxon_name, "_full_genera"),
      genus = TRUE
    ),
    list(
      tree = trees_gen$tree_taxa_phyto,
      df_counted = taxa_ethno_counted,
      df_classes = taxa_classes,
      prefix = paste0(taxon_name, "_phyto_genera"),
      genus = TRUE
    ),
    list(
      tree = trees_sub$tree_taxa_phyto,
      df_counted = taxa_known_sub,
      df_classes = taxa_classes_sub,
      prefix = paste0(taxon_name, "_phyto_species"),
      genus = FALSE
    )
  )
  for (spec in itol_specs) {
    export_itol_files(
      tree = spec$tree,
      df_counted = spec$df_counted,
      df_classes = spec$df_classes,
      out_dir = itol_dir,
      prefix = spec$prefix,
      genus = spec$genus
    )
  }
  invisible(itol_dir)
}

#' @noRd
export_pipeline_tables <- function(
  taxa_wd,
  taxa_compounds,
  classes,
  taxa_ethno_counted,
  taxa_known_sub,
  export_table_classified,
  export_table_counts,
  export_table_counts_sub
) {
  taxa_full <- taxa_wd |>
    tidytable::inner_join(taxa_compounds) |>
    tidytable::left_join(
      classes,
      by = c("compound_smiles_canonical" = "query")
    ) |>
    tidytable::select(-taxon_rank)
  taxa_full |>
    tidytable::fwrite(file = export_table_classified, sep = "\t")
  taxa_ethno_counted |>
    tidytable::fwrite(file = export_table_counts, sep = "\t")
  taxa_known_sub |>
    tidytable::select(taxon_name, compounds_count) |>
    tidytable::arrange(
      sub(" .*", "", taxon_name),
      -compounds_count
    ) |>
    tidytable::fwrite(file = export_table_counts_sub, sep = "\t")

  list(
    taxa_full = data.frame(taxa_full),
    taxa_ethno_counted = data.frame(taxa_ethno_counted),
    taxa_known_sub = data.frame(taxa_known_sub)
  )
}
