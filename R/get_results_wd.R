#' @title Query Wikidata with retries
#'
#' @description
#' Runs a Wikidata query and retries transient failures (HTTP 429 and 5xx,
#' rate limits, timeouts) with linearly increasing delay. Other errors are
#' raised immediately.
#'
#' @param ... Arguments passed to `query_wikidata()`.
#' @param max_retries Integer. Maximum number of attempts before failing.
#' @param base_delay Numeric. Base delay for retry backoff.
#'
#' @return The query result returned by `query_wikidata()`.
#'
#' @section EDAM:
#' - Topic: `http://edamontology.org/topic_3077` (Data acquisition)
#' - Operation: `http://edamontology.org/operation_2422` (Data retrieval)
#'
#' @noRd
query_wikidata_with_retry <- function(..., max_retries = 5L, base_delay = 2) {
  attempt <- 1L
  while (attempt <= max_retries) {
    result <- tryCatch(
      query_wikidata(...),
      error = function(e) {
        if (
          grepl(
            "HTTP (error )?(429|5[0-9]{2})|Too Many Requests|rate limit|time(d)? ?out",
            conditionMessage(e),
            ignore.case = TRUE
          ) &&
            attempt < max_retries
        ) {
          logger::log_warn(
            "Wikidata request failed with a transient error; retrying in ",
            base_delay * attempt,
            " seconds"
          )
          Sys.sleep(base_delay * attempt)
          NULL
        } else {
          stop(e)
        }
      }
    )
    if (!is.null(result)) {
      return(result)
    }
    attempt <- attempt + 1L
  }
  stop("Wikidata query failed after retries")
}

#' @noRd
validate_taxon_qid <- function(taxon_qid) {
  if (
    !is.character(taxon_qid) ||
      length(taxon_qid) != 1L ||
      is.na(taxon_qid) ||
      !grepl("^Q[1-9][0-9]*$", taxon_qid)
  ) {
    stop("taxon_qid must be a single Wikidata QID (e.g. 'Q133080')")
  }
}

QLEVER_WD_ENDPOINT <- "https://qlever.dev/api/wikidata"

#' @noRd
query_qlever_wd <- function(sparql_query, taxon_qid = NULL) {
  if (!is.null(taxon_qid)) {
    validate_taxon_qid(taxon_qid)
  }
  query_wikidata_with_retry(
    endpoint = QLEVER_WD_ENDPOINT,
    sparql_query = sparql_query
  )
}

#' Resolve a scientific taxon name (`wdt:P225`) to its Wikidata QID via QLever
#' @noRd
taxon_name_to_qid <- function(taxon_name) {
  if (!is_nonempty_scalar_char(taxon_name)) {
    stop("taxon_name must be a single non-empty character string")
  }
  safe_name <- gsub("([\"\\\\])", "\\\\\\1", taxon_name)
  safe_name <- gsub("\r", "\\r", safe_name, fixed = TRUE)
  safe_name <- gsub("\n", "\\n", safe_name, fixed = TRUE)
  query <- paste0(
    "PREFIX wdt: <http://www.wikidata.org/prop/direct/>\n",
    "SELECT DISTINCT ?taxon WHERE {\n",
    "  ?taxon wdt:P225 \"",
    safe_name,
    "\".\n",
    "}\n"
  )
  query_qlever_wd(sparql_query = query) |>
    tidytable::pull(taxon) |>
    strip_wikidata_entity_prefix()
}

#' @title Get subtaxa from Wikidata
#'
#' @description
#' Retrieves all subtaxa and their ranks for a given Wikidata taxon QID.
#'
#' @param taxon_qid Character. Wikidata QID of the focal taxon.
#'
#' @return A data frame with the retrieved taxon names and ranks.
#'
#' @section EDAM:
#' - Topic: `http://edamontology.org/topic_0637` (Taxonomy)
#' - Operation: `http://edamontology.org/operation_2422` (Data retrieval)
#' - Data: `http://edamontology.org/data_1868` (Taxon)
#'
#' @noRd
get_subtaxa_wd <- function(taxon_qid) {
  query_qlever_wd(
    sparql_query = paste0(
      "PREFIX wd: <http://www.wikidata.org/entity/>\n",
      "PREFIX wdt: <http://www.wikidata.org/prop/direct/>\n",
      "SELECT DISTINCT ?taxon ?taxon_name ?taxon_rank WHERE {\n",
      "  ?taxon (wdt:P171*) wd:",
      taxon_qid,
      ".\n",
      "  ?taxon wdt:P105 ?taxon_rank.\n",
      "  ?taxon wdt:P225 ?taxon_name.\n",
      "}\n"
    ),
    taxon_qid = taxon_qid
  )
}

#' @title Get OTT IDs from Wikidata
#'
#' @description
#' Retrieves the Open Tree of Life identifiers for all subtaxa of the given
#' Wikidata taxon.
#'
#' @param taxon_qid Character. Wikidata QID of the focal taxon.
#'
#' @return A data frame with the retrieved taxon identifiers and OTT IDs.
#'
#' @section EDAM:
#' - Topic: `http://edamontology.org/topic_3293` (Phylogenetics)
#' - Operation: `http://edamontology.org/operation_2422` (Data retrieval)
#' - Data: `http://edamontology.org/data_1868` (Taxon)
#'
#' @noRd
get_ott_ids_wd <- function(taxon_qid) {
  query_qlever_wd(
    sparql_query = paste0(
      "PREFIX wd: <http://www.wikidata.org/entity/>\n",
      "PREFIX wdt: <http://www.wikidata.org/prop/direct/>\n",
      "SELECT DISTINCT ?taxon ?taxon_id_ott WHERE {\n",
      "  ?taxon (wdt:P171*) wd:",
      taxon_qid,
      ".\n",
      "  ?taxon wdt:P9157 ?taxon_id_ott.\n",
      "}\n"
    ),
    taxon_qid = taxon_qid
  )
}

#' @title Get compounds from Wikidata
#'
#' @description
#' Retrieves compound annotations for a given Wikidata taxon QID.
#'
#' @param taxon_qid Character. Wikidata QID of the focal taxon.
#'
#' @return A data frame with compound, SMILES, InChIKey, and taxon identifiers.
#'
#' @section EDAM:
#' - Topic: `http://edamontology.org/topic_2258` (Cheminformatics)
#' - Operation: `http://edamontology.org/operation_2422` (Data retrieval)
#' - Data: `http://edamontology.org/data_1463` (Small molecule structure)
#' - Format: `http://edamontology.org/format_1196` (SMILES),
#'   `http://edamontology.org/format_1199` (InChIKey)
#'
#' @noRd
get_compounds_wd <- function(taxon_qid) {
  query_qlever_wd(
    sparql_query = paste0(
      "PREFIX wd: <http://www.wikidata.org/entity/>\n",
      "PREFIX wdt: <http://www.wikidata.org/prop/direct/>\n",
      "SELECT DISTINCT ?compound ?compound_smiles_canonical ",
      "?compound_inchikey ?taxon\n",
      "WHERE {\n",
      "  ?taxon (wdt:P171*) wd:",
      taxon_qid,
      ".\n",
      "  ?compound wdt:P703 ?taxon.\n",
      "  ?compound wdt:P233 ?compound_smiles_canonical.\n",
      "  ?compound wdt:P235 ?compound_inchikey.\n",
      "}\n"
    ),
    taxon_qid = taxon_qid
  )
}

#' @title Get ethnobotanical uses from Wikidata
#'
#' @description
#' Retrieves ethnobotanical-use annotations for a given Wikidata taxon QID.
#'
#' @param taxon_qid Character. Wikidata QID of the focal taxon.
#'
#' @return A data frame with the retrieved use information.
#'
#' @section EDAM:
#' - Topic: `http://edamontology.org/topic_0780` (Plant biology)
#' - Operation: `http://edamontology.org/operation_2422` (Data retrieval)
#'
#' @noRd
get_uses_wd <- function(taxon_qid) {
  query_qlever_wd(
    sparql_query = paste0(
      "PREFIX p: <http://www.wikidata.org/prop/>\n",
      "PREFIX ps: <http://www.wikidata.org/prop/statement/>\n",
      "PREFIX pr: <http://www.wikidata.org/prop/reference/>\n",
      "PREFIX prov: <http://www.w3.org/ns/prov#>\n",
      "PREFIX wd: <http://www.wikidata.org/entity/>\n",
      "PREFIX wdt: <http://www.wikidata.org/prop/direct/>\n",
      "SELECT DISTINCT ?taxon ?taxon_id_ott ?taxon_use ?ref WHERE {\n",
      "  ?taxon (wdt:P171*) wd:",
      taxon_qid,
      ".\n",
      "  ?taxon wdt:P9157 ?taxon_id_ott;\n",
      "  p:P366 ?use_statement.\n",
      "  ?use_statement ps:P366 ?taxon_use;\n",
      "  prov:wasDerivedFrom/pr:P248 ?ref.\n",
      "}\n"
    ),
    taxon_qid = taxon_qid
  )
}

#' @title Get LOTUS data from Wikidata
#'
#' @description
#' Retrieves LOTUS compound annotations from Wikidata.
#'
#' @return A data frame with compound, SMILES, InChIKey, and taxon identifiers.
#'
#' @section EDAM:
#' - Topic: `http://edamontology.org/topic_2258` (Cheminformatics)
#' - Operation: `http://edamontology.org/operation_2422` (Data retrieval)
#' - Data: `http://edamontology.org/data_1463` (Small molecule structure)
#'
#' @noRd
get_lotus_wd <- function() {
  query_qlever_wd(
    sparql_query = paste0(
      "PREFIX wdt: <http://www.wikidata.org/prop/direct/>\n",
      "SELECT DISTINCT ?compound ?compound_smiles_canonical ",
      "?compound_inchikey ?taxon\n",
      "WHERE {\n",
      "  ?compound wdt:P703 ?taxon.\n",
      "  ?compound wdt:P233 ?compound_smiles_canonical.\n",
      "  ?compound wdt:P235 ?compound_inchikey.\n",
      "}\n"
    )
  )
}
