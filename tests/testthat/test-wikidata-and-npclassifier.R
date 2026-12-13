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

test_that("get_results_wd helpers construct valid QLever SPARQL queries and validate QIDs", {
  sub_wd <- pkg_internal("get_subtaxa_wd")
  ott_wd <- pkg_internal("get_ott_ids_wd")
  cpd_wd <- pkg_internal("get_compounds_wd")
  use_wd <- pkg_internal("get_uses_wd")
  lot_wd <- pkg_internal("get_lotus_wd")
  q_retry <- pkg_internal("query_wikidata_with_retry")

  calls <- new.env(parent = emptyenv())
  calls$records <- list()
  testthat::local_mocked_bindings(
    query_wikidata = function(endpoint, sparql_query, ...) {
      calls$records[[length(calls$records) + 1L]] <- list(
        endpoint = endpoint,
        sparql_query = sparql_query
      )
      data.table::data.table(ok = "1")
    },
    .package = "EthnoBotaPhyWR"
  )

  expect_identical(sub_wd("Q133080")$ok, "1")
  expect_identical(ott_wd("Q133080")$ok, "1")
  expect_identical(cpd_wd("Q133080")$ok, "1")
  expect_identical(use_wd("Q133080")$ok, "1")
  expect_identical(lot_wd()$ok, "1")

  expect_length(calls$records, 5L)
  for (rec in calls$records) {
    expect_identical(rec$endpoint, "https://qlever.dev/api/wikidata")
  }
  expect_true(grepl(
    "wd:Q133080",
    calls$records[[1L]]$sparql_query,
    fixed = TRUE
  ))
  expect_true(grepl("wdt:P105", calls$records[[1L]]$sparql_query, fixed = TRUE))
  expect_true(grepl("wdt:P225", calls$records[[1L]]$sparql_query, fixed = TRUE))
  expect_true(grepl(
    "wd:Q133080",
    calls$records[[2L]]$sparql_query,
    fixed = TRUE
  ))
  expect_true(grepl(
    "wdt:P9157",
    calls$records[[2L]]$sparql_query,
    fixed = TRUE
  ))
  expect_true(grepl(
    "wd:Q133080",
    calls$records[[3L]]$sparql_query,
    fixed = TRUE
  ))
  expect_true(grepl("wdt:P703", calls$records[[3L]]$sparql_query, fixed = TRUE))
  expect_true(grepl(
    "wd:Q133080",
    calls$records[[4L]]$sparql_query,
    fixed = TRUE
  ))
  expect_true(grepl("p:P366", calls$records[[4L]]$sparql_query, fixed = TRUE))
  expect_true(grepl(
    "prov:wasDerivedFrom/pr:P248",
    calls$records[[4L]]$sparql_query,
    fixed = TRUE
  ))
  expect_false(grepl("wd:Q", calls$records[[5L]]$sparql_query, fixed = TRUE))
  expect_true(grepl("wdt:P235", calls$records[[5L]]$sparql_query, fixed = TRUE))

  expect_error(ott_wd("bad"), "QID")
  expect_error(cpd_wd("Q0"), "QID")
  expect_error(use_wd(NA_character_), "QID")
  expect_error(q_retry(max_retries = 0L), "failed after retries")
})

test_that("query_wikidata validates all parameters, supports POST/remove_url=FALSE, and handles JSON edge cases", {
  q_wd <- pkg_internal("query_wikidata")
  build_url <- pkg_internal("sparql_build_url")

  expect_error(q_wd("SELECT *", remove_url = "yes"), "remove_url")
  expect_error(q_wd("SELECT *", endpoint = 123), "endpoint")
  expect_error(q_wd("SELECT *", agent = NA_character_), "agent")
  expect_error(q_wd("SELECT *", headers = 123), "headers")
  expect_error(q_wd("SELECT *", fallback = NA), "fallback")
  expect_error(q_wd("SELECT *", post = "no"), "post")

  expect_true(grepl(
    "&query=",
    build_url("https://ep.example/sparql?format=csv", "SELECT *"),
    fixed = TRUE
  ))

  # remove_url = FALSE + post = TRUE via CSV
  seen_urls <- new.env(parent = emptyenv())
  seen_urls$urls <- character(0)
  testthat::local_mocked_bindings(
    curl_download = function(url, destfile, handle = NULL, quiet = TRUE) {
      seen_urls$urls <- c(seen_urls$urls, url)
      writeLines(
        c(
          "taxon,name",
          "http://www.wikidata.org/entity/Q100,Dendrobium"
        ),
        destfile
      )
      destfile
    },
    .package = "curl"
  )
  dt_raw <- q_wd(
    sparql_query = "SELECT ?taxon ?name WHERE {}",
    remove_url = FALSE,
    endpoint = "https://qlever.dev/api/wikidata",
    fallback = FALSE,
    post = TRUE
  )
  expect_identical(seen_urls$urls, "https://qlever.dev/api/wikidata")
  expect_identical(dt_raw$taxon, "http://www.wikidata.org/entity/Q100")

  # JSON edge cases: empty vars, non-character vars, mixed null/missing + dateTime
  empty_vars_json <- '{"head":{"vars":[]},"results":{"bindings":[]}}'
  bad_vars_json <- '{"head":{"vars":[1,2]},"results":{"bindings":[]}}'
  mixed_json <- paste0(
    '{"head":{"vars":["taxon","label","modified"]},',
    '"results":{"bindings":[',
    '{"taxon":{"type":"uri","value":"http://www.wikidata.org/entity/Q1"},',
    '"modified":{"type":"literal","datatype":"http://www.w3.org/2001/XMLSchema#dateTime","value":"2026-01-15T12:30:00Z"}},',
    '{"taxon":{"type":"uri","value":"http://www.wikidata.org/entity/Q2"},',
    '"label":{"type":"literal","value":"Two"}}',
    "]}}"
  )
  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      list(status_code = 200L, content = charToRaw(empty_vars_json))
    },
    .package = "curl"
  )
  dt_ev <- q_wd(
    "SELECT * WHERE {}",
    endpoint = "https://qlever.dev/api/wikidata",
    headers = "application/sparql-results+json",
    fallback = FALSE
  )
  expect_identical(ncol(dt_ev), 0L)

  testthat::local_mocked_bindings(
    curl_download = function(url, destfile, handle = NULL, quiet = TRUE) {
      stop("csv disabled")
    },
    curl_fetch_memory = function(url, handle = NULL) {
      list(status_code = 200L, content = charToRaw(bad_vars_json))
    },
    .package = "curl"
  )
  expect_error(
    pkg_internal("sparql_execute_json")(
      "https://qlever.dev/api/wikidata",
      "SELECT * WHERE {}",
      "EthnoBotaPhyWR",
      10L,
      TRUE
    ),
    "variable names"
  )

  testthat::local_mocked_bindings(
    curl_fetch_memory = function(url, handle = NULL) {
      list(status_code = 200L, content = charToRaw(mixed_json))
    },
    .package = "curl"
  )
  dt_mix <- q_wd(
    "SELECT ?taxon ?label ?modified WHERE {}",
    endpoint = "https://qlever.dev/api/wikidata",
    headers = "application/sparql-results+json",
    fallback = FALSE
  )
  expect_identical(dt_mix$taxon, c("Q1", "Q2"))
  expect_identical(dt_mix$label, c(NA_character_, "Two"))
  expect_s3_class(dt_mix$modified, "POSIXct")
  expect_true(is.na(dt_mix$modified[2L]))

  # Both primary and fallback failing raises combined error after warning
  testthat::local_mocked_bindings(
    curl_download = function(url, destfile, handle = NULL, quiet = TRUE) {
      stop("csv down")
    },
    curl_fetch_memory = function(url, handle = NULL) {
      list(status_code = 503L, content = raw(0))
    },
    .package = "curl"
  )
  expect_warning(
    expect_error(
      q_wd(
        "SELECT * WHERE {}",
        endpoint = "https://query.wikidata.org/sparql",
        fallback = TRUE
      ),
      "Both endpoints failed.*Primary.*Fallback"
    ),
    "Primary endpoint failed"
  )
})

test_that("taxon_name_to_qid and query_wikidata_with_retry validate boundaries and backoff", {
  t2q <- pkg_internal("taxon_name_to_qid")
  q_retry <- pkg_internal("query_wikidata_with_retry")
  val_qid <- pkg_internal("validate_taxon_qid")

  expect_error(t2q(""), "taxon_name")
  expect_error(t2q(NA_character_), "taxon_name")
  expect_error(t2q(123), "taxon_name")
  expect_error(t2q(c("A", "B")), "taxon_name")
  expect_error(val_qid(NA_character_), "QID")

  state <- new.env(parent = emptyenv())
  state$calls <- 0L
  testthat::local_mocked_bindings(
    query_wikidata = function(...) {
      state$calls <- state$calls + 1L
      "ok"
    },
    .package = "EthnoBotaPhyWR"
  )
  expect_identical(q_retry(max_retries = 1L, base_delay = 0), "ok")
  expect_identical(state$calls, 1L)

  state$calls <- 0L
  testthat::local_mocked_bindings(
    query_wikidata = function(...) {
      state$calls <- state$calls + 1L
      stop("TOO MANY REQUESTS")
    },
    .package = "EthnoBotaPhyWR"
  )
  log_env <- new.env(parent = emptyenv())
  log_env$msgs <- character(0)
  prev_app <- logger::log_appender()
  on.exit(
    logger::log_appender(
      if (is.function(prev_app)) {
        prev_app
      } else {
        get(
          as.character(prev_app),
          mode = "function",
          envir = asNamespace("logger")
        )
      }
    ),
    add = TRUE
  )
  logger::log_appender(function(lines) {
    log_env$msgs <- c(log_env$msgs, lines)
  })
  expect_error(
    q_retry(max_retries = 3L, base_delay = 0.001),
    "TOO MANY REQUESTS"
  )
  expect_identical(state$calls, 3L)
  expect_true(any(grepl("0.001 seconds", log_env$msgs, fixed = TRUE)))
  expect_true(any(grepl("0.002 seconds", log_env$msgs, fixed = TRUE)))
})
