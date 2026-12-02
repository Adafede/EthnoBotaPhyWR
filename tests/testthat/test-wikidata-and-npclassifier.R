test_that("query_wikidata parses CSV responses and strips Wikidata entity IRIs", {
  q_wd <- pkg_internal("query_wikidata")

  testthat::local_mocked_bindings(
    curl_download = function(url, destfile, handle = NULL, quiet = TRUE) {
      writeLines(
        c(
          "taxon,taxon_name",
          "http://www.wikidata.org/entity/Q100,Dendrobium"
        ),
        destfile
      )
      destfile
    },
    .package = "curl"
  )

  res <- q_wd(
    sparql_query = "SELECT ?taxon ?taxon_name WHERE {}",
    endpoint = "https://qlever.dev/api/wikidata",
    fallback = FALSE
  )
  expect_equal(nrow(res), 1L)
  expect_identical(res$taxon, "Q100")
  expect_identical(res$taxon_name, "Dendrobium")
})

test_that("query_wikidata_with_retry retries transient HTTP 429 errors", {
  q_retry <- pkg_internal("query_wikidata_with_retry")

  state <- new.env(parent = emptyenv())
  state$attempts <- 0L
  state$attempts_err <- 0L
  testthat::local_mocked_bindings(
    query_wikidata = function(...) {
      state$attempts <- state$attempts + 1L
      if (state$attempts < 2L) {
        stop("HTTP 429 Too Many Requests")
      }
      data.frame(taxon = "Q1", stringsAsFactors = FALSE)
    },
    .package = "EthnoBotaPhyWR"
  )

  res <- q_retry(
    endpoint = "https://qlever.dev/api/wikidata",
    sparql_query = "SELECT ?taxon WHERE {}",
    max_retries = 3L,
    base_delay = 0.001
  )
  expect_identical(state$attempts, 2L)
  expect_identical(res$taxon, "Q1")

  # Non-transient error must abort immediately without retrying
  testthat::local_mocked_bindings(
    query_wikidata = function(...) {
      state$attempts_err <- state$attempts_err + 1L
      stop("Malformed syntax")
    },
    .package = "EthnoBotaPhyWR"
  )
  expect_error(
    q_retry(
      endpoint = "https://qlever.dev/api/wikidata",
      sparql_query = "BAD",
      max_retries = 3L,
      base_delay = 0.001
    ),
    "Malformed syntax"
  )
  expect_identical(state$attempts_err, 1L)
})

test_that("get_npclassifier_taxonomy parses valid payloads and returns NA on failure", {
  npc <- pkg_internal("get_npclassifier_taxonomy")

  state <- new.env(parent = emptyenv())
  state$urls <- character(0)
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      state$urls <- c(state$urls, url)
      if (grepl("BAD", url, fixed = TRUE)) {
        return(list(status_code = 500L, content = raw(0)))
      }
      payload <- list(
        pathway_results = list("Alkaloids"),
        superclass_results = list("Indole alkaloids"),
        class_results = list("Simple indole alkaloids"),
        isglycoside = list(FALSE)
      )
      list(
        status_code = 200L,
        content = charToRaw(jsonlite::toJSON(payload, auto_unbox = TRUE))
      )
    },
    .package = "curl"
  )

  expect_warning(
    out <- npc(c("CCO", "BAD_SMILES", "C%10CC%10", NA_character_, "  ")),
    "1 of 3 SMILES.*HTTP error 500"
  )
  expect_length(out, 5L)
  expect_identical(out[[1L]]$pathway, "Alkaloids")
  expect_identical(out[[1L]]$glycoside, FALSE)
  expect_true(is.na(out[[2L]]$pathway))
  expect_true(is.na(out[[2L]]$glycoside))
  expect_identical(out[[3L]]$pathway, "Alkaloids")
  expect_length(state$urls, 3L)
  expect_true(grepl("C%2510CC%2510", state$urls[[3L]], fixed = TRUE))
  expect_true(is.na(out[[4L]]$pathway))
  expect_true(is.na(out[[5L]]$pathway))
})

test_that("validate_taxon_qid enforces QID format and taxon_name_to_qid escapes literals", {
  val_qid <- pkg_internal("validate_taxon_qid")
  t_qid <- pkg_internal("taxon_name_to_qid")

  expect_silent(val_qid("Q133080"))
  expect_error(val_qid("not-a-qid"), "QID")
  expect_error(val_qid("Q0"), "QID")
  expect_error(val_qid(NA_character_), "QID")

  state <- new.env(parent = emptyenv())
  state$sparql <- NULL
  testthat::local_mocked_bindings(
    query_wikidata_with_retry = function(..., sparql_query) {
      state$sparql <- sparql_query
      data.frame(
        taxon = "http://www.wikidata.org/entity/Q42",
        stringsAsFactors = FALSE
      )
    },
    .package = "EthnoBotaPhyWR"
  )

  res <- t_qid('Genus "x"\\y')
  expect_identical(res, "Q42")
  expect_true(grepl('Genus \\\\"x\\\\"\\\\\\\\y', state$sparql))
})

test_that("query_wikidata rejects malformed SPARQL JSON and parses valid JSON edge cases", {
  q_wd <- pkg_internal("query_wikidata")

  for (bad_json in c(
    "{bad",
    "{}",
    '{"head":{"vars":["a"]},"results":{}}'
  )) {
    testthat::local_mocked_bindings(
      curl_download = function(url, destfile, handle = NULL, quiet = TRUE) {
        writeLines("<html>502 Bad Gateway</html>", destfile)
        destfile
      },
      curl_fetch_memory = function(url, handle = NULL) {
        list(status_code = 200L, content = charToRaw(bad_json))
      },
      .package = "curl"
    )
    expect_error(
      q_wd(
        sparql_query = "SELECT ?a WHERE {}",
        endpoint = "https://qlever.dev/api/wikidata",
        fallback = FALSE
      ),
      "Malformed SPARQL JSON"
    )
  }

  empty_json <- '{"head":{"vars":["taxon","name"]},"results":{"bindings":[]}}'
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      list(status_code = 200L, content = charToRaw(empty_json))
    },
    .package = "curl"
  )
  empty_dt <- q_wd(
    sparql_query = "SELECT ?taxon ?name WHERE {}",
    endpoint = "https://qlever.dev/api/wikidata",
    headers = "application/sparql-results+json",
    fallback = FALSE
  )
  expect_identical(nrow(empty_dt), 0L)
  expect_identical(names(empty_dt), c("taxon", "name"))

  dt_json <- paste0(
    '{"head":{"vars":["taxon","modified"]},',
    '"results":{"bindings":[{"taxon":{"type":"uri",',
    '"value":"http://www.wikidata.org/entity/Q123"},',
    '"modified":{"type":"literal",',
    '"datatype":"http://www.w3.org/2001/XMLSchema#dateTime",',
    '"value":"2026-01-15T12:30:00Z"}}]}}'
  )
  testthat::local_mocked_bindings(
    curl_download = function(url, destfile, handle = NULL, quiet = TRUE) {
      writeLines("<html>502</html>", destfile)
      destfile
    },
    curl_fetch_memory = function(url, handle = NULL) {
      if (grepl("qlever", url, fixed = TRUE)) {
        return(list(status_code = 200L, content = charToRaw(dt_json)))
      }
      list(status_code = 500L, content = raw(0))
    },
    .package = "curl"
  )
  expect_warning(
    fb_dt <- q_wd(
      sparql_query = "SELECT ?taxon ?modified WHERE {}",
      endpoint = "https://query.wikidata.org/sparql",
      fallback = TRUE
    ),
    "Primary endpoint failed"
  )
  expect_identical(fb_dt$taxon, "Q123")
  expect_s3_class(fb_dt$modified, "POSIXct")
})
