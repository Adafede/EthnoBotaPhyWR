classes_tsv <- "data-raw/orchids_compounds_classes.tsv"

orchids_compound_classes <- data.table::fread(
  classes_tsv,
  fill = TRUE,
  na.strings = c("", "NA")
)

for (col in c("query", "pathway", "superclass", "class")) {
  val <- trimws(as.character(orchids_compound_classes[[col]]))
  val[!nzchar(val)] <- NA_character_
  orchids_compound_classes[[col]] <- val
}
orchids_compound_classes$glycoside <- as.logical(
  orchids_compound_classes$glycoside
)

orchids_compound_classes <- unique(as.data.frame(orchids_compound_classes))
class(orchids_compound_classes) <- "data.frame"
rownames(orchids_compound_classes) <- NULL

save(
  orchids_compound_classes,
  file = "data/orchids_compound_classes.rda",
  compress = "xz"
)
