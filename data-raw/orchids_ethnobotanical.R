ethnobotanical_tsv <- "data-raw/Species_medicinal_output_with_ott_id.tsv"

orchids_ethnobotanical <- data.table::fread(
  ethnobotanical_tsv,
  fill = TRUE,
  na.strings = c("", "NA")
)

orchids_ethnobotanical <- as.data.frame(orchids_ethnobotanical)
class(orchids_ethnobotanical) <- "data.frame"

orchids_ethnobotanical <- orchids_ethnobotanical[,
  colSums(!is.na(orchids_ethnobotanical)) > 0,
  drop = FALSE
]

orchids_ethnobotanical$taxon_name <- as.character(
  orchids_ethnobotanical$taxon_name
)
orchids_ethnobotanical$taxon <- as.character(orchids_ethnobotanical$taxon)
orchids_ethnobotanical$taxon_id_ott <- as.character(
  orchids_ethnobotanical$taxon_id_ott
)

orchids_ethnobotanical <- orchids_ethnobotanical[
  !is.na(orchids_ethnobotanical$taxon_id_ott),
]

orchids_ethnobotanical <- unique(orchids_ethnobotanical)
rownames(orchids_ethnobotanical) <- NULL

save(
  orchids_ethnobotanical,
  file = "data/orchids_ethnobotanical.rda",
  compress = "xz"
)
