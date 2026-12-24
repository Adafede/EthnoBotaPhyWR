#' Query Wikidata with linear backoff retries for transient errors
#'
#' Retries HTTP 429 and 5xx, rate limits, and timeouts; raises other errors
#' immediately.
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
            "HTTP (error )?(429|5[0-9]{2})|returned error:\\s*(429|5[0-9]{2})|Too Many Requests|rate limit|time(d)? ?out",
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

#' Retrieve all subtaxa and their ranks for a Wikidata taxon QID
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

#' Retrieve Open Tree of Life identifiers for subtaxa of a Wikidata taxon QID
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

#' Retrieve compound annotations for a Wikidata taxon QID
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

#' Retrieve referenced ethnobotanical-use taxa for a Wikidata taxon QID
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
      "SELECT DISTINCT ?taxon ?taxon_id_ott WHERE {\n",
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

#' Retrieve the compound annotations of all taxa in Wikidata
#'
#' Every "found in taxon" (`wdt:P703`) statement, whether or not it comes from
#' LOTUS, as for the family (`get_compounds_wd()`)
#' @noRd
get_all_compounds_wd <- function() {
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
