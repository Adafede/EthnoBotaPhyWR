# NPClassifier ontology (Kim et al. 2021, doi:10.1021/acs.jnatprod.1c00399):
# parent superclasses and pathways of each class, and parent pathways of each
# superclass, from the classifier's own index (MIT license).
index_url <- paste0(
  "https://raw.githubusercontent.com/mwang87/NP-Classifier/",
  "78e52f1d27484841b303417dc2847430036092d6/Classifier/dict/index_v1.json"
)
index <- jsonlite::fromJSON(index_url, simplifyVector = FALSE)

names_by_position <- function(level) {
  positions <- unlist(index[[level]])
  names(positions)[order(positions)]
}
pathways <- names_by_position("Pathway")
superclasses <- names_by_position("Superclass")
classes <- names_by_position("Class")

parents <- function(hierarchy, children, level, parent_names) {
  ids <- as.character(seq_along(children) - 1L)
  out <- lapply(index[[hierarchy]][ids], function(node) {
    parent_names[unlist(node[[level]]) + 1L]
  })
  stats::setNames(out, children)
}

npclassifier_index <- list(
  class_superclass = parents(
    "Class_hierarchy",
    classes,
    "Superclass",
    superclasses
  ),
  class_pathway = parents("Class_hierarchy", classes, "Pathway", pathways),
  superclass_pathway = parents(
    "Super_hierarchy",
    superclasses,
    "Pathway",
    pathways
  )
)

save(npclassifier_index, file = "R/sysdata.rda", compress = "xz")
