start <- Sys.time()

library(EthnoBotaPhyWR)

pkg_root <- normalizePath(file.path("data-raw", ".."), mustWork = TRUE)
data_raw_dir <- file.path(pkg_root, "data-raw")
figures_dir <- file.path(pkg_root, "man", "figures")
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_raw_dir, recursive = TRUE, showWarnings = FALSE)

example_families <- c(
  "Poaceae",
  "Fabaceae",
  "Asteraceae",
  "Rosaceae",
  "Solanaceae"
)

results <- ethnobotafever_tree(
  taxon_name = "Orchidaceae",
  n_multiple_genera = 10L,
  n_ethnobotanical_count_min = 10L,
  n_compounds_count_min = 50L,
  example_family_names = example_families,
  path_molecules = EthnoBotaPhyWR::orchids_compounds,
  path_classes = file.path(data_raw_dir, "orchids_compounds_classes.tsv"),
  path_ethnobotanical = EthnoBotaPhyWR::orchids_ethnobotanical,
  export_tree_full = file.path(figures_dir, "tree_orchids_full.svg"),
  export_tree_phyto = file.path(figures_dir, "tree_orchids_phyto.svg"),
  export_tree_phyto_sub = file.path(figures_dir, "tree_orchids_phyto_sub.svg"),
  export_table_classified = file.path(
    data_raw_dir,
    "orchids_table_unique_connectivity_classified.tsv"
  ),
  export_table_counts = file.path(data_raw_dir, "orchids_table_counts.tsv"),
  export_table_counts_sub = file.path(
    data_raw_dir,
    "orchids_table_counts_sub.tsv"
  ),
  local_cache = file.path(pkg_root, "data"),
  log_dir = data_raw_dir
)

extdata_itol <- file.path(pkg_root, "inst", "extdata", "itol")
if (!dir.exists(extdata_itol) && !dir.create(extdata_itol, recursive = TRUE)) {
  stop("Could not create ", extdata_itol)
}
itol_src_dir <- file.path(data_raw_dir, "itol")
itol_src <- list.files(itol_src_dir, full.names = TRUE)
if (length(itol_src) > 0L) {
  copied <- file.copy(itol_src, extdata_itol, overwrite = TRUE)
  if (!all(copied)) {
    stop("Could not copy ", paste(itol_src[!copied], collapse = ", "))
  }
  if (!all(file.remove(itol_src))) {
    stop("Could not remove copied files from ", itol_src_dir)
  }
}

logger::log_success("Script finished in ", format(Sys.time() - start))
