pkg_internal <- function(name) {
  get(name, envir = asNamespace("EthnoBotaPhyWR"), inherits = FALSE)
}

make_plotted_classes <- function(df) {
  pkg_internal("prepare_hierarchy")(df) |>
    pkg_internal("prepare_plot")() |>
    tidytable::rename(taxon_name = species)
}

make_orphan_df <- function(df_counted, rows = integer(0)) {
  df_counted[rows, , drop = FALSE]
}

with_test_log_appender <- function(appender, code) {
  prev <- logger::log_appender()
  restore <- pkg_internal("restore_log_appender")
  on.exit(restore(prev), add = TRUE)
  logger::log_appender(appender)
  force(code)
}
