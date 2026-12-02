## Vendored from cascade (https://github.com/adafede/cascade)
## Maintainer: Adriano Rutz <adafede@gmail.com>
##
## Vendored to avoid cascade's heavy dependency tree (it pulls in
## cheminformatics packages like MSnbase, CAMERA, etc.). Only the
## SPARQL query function is needed here. Dependencies (curl, data.table,
## jsonlite) are declared in this package's DESCRIPTION.
##
## Original file: R/query_wikidata.R in adafede/cascade

#' @title Query a SPARQL endpoint
#'
#' @description
#' Runs a SPARQL query and returns a `data.table`. Requests gzip-encoded CSV,
#' downloads it to a temporary file, and parses it with `data.table::fread()`.
#' If that fails, retries the same endpoint with SPARQL JSON results; if both
#' fail and `fallback = TRUE`, retries on the QLever Wikidata endpoint with a
#' warning.
#'
#' @param sparql_query  Character. SPARQL query string.
#' @param remove_url    Logical. Strip `http://www.wikidata.org/entity/` prefix
#'                      from character columns (default TRUE).
#' @param endpoint      Character. SPARQL endpoint URL.
#' @param agent         Character. User-Agent header string.
#' @param timeout       Integer. Total request timeout in seconds
#'                      (default 3600).
#' @param fallback      Logical. Retry with QLever Wikidata endpoint on failure.
#' @param headers       Character or NULL. `Accept` header of the first
#'                      attempt; a value containing `json` makes JSON the
#'                      first format.
#' @param post          Logical. If TRUE, send the query as an
#'                      `application/x-www-form-urlencoded` POST body instead
#'                      of a GET parameter.
#'
#' @return A `data.table`.
#'
#' @section EDAM:
#' - Topic: `http://edamontology.org/topic_3077` (Data acquisition)
#' - Operation: `http://edamontology.org/operation_2422` (Data retrieval)
#'
#' @keywords internal
query_wikidata <- function(
  sparql_query,
  remove_url = TRUE,
  endpoint = "https://query.wikidata.org/sparql",
  agent = "EthnoBotaPhyWR (https://github.com/adafede/EthnoBotaPhyWR)",
  timeout = 3600L,
  fallback = TRUE,
  headers = NULL,
  post = FALSE
) {
  if (
    !is.character(sparql_query) ||
      length(sparql_query) != 1L ||
      is.na(sparql_query)
  ) {
    stop(
      "`sparql_query` must be a single non-missing character string.",
      call. = FALSE
    )
  }
  if (
    !is.logical(remove_url) || length(remove_url) != 1L || is.na(remove_url)
  ) {
    stop(
      "`remove_url` must be a single non-missing logical value.",
      call. = FALSE
    )
  }
  if (!is.character(endpoint) || length(endpoint) != 1L || is.na(endpoint)) {
    stop(
      "`endpoint` must be a single non-missing character string.",
      call. = FALSE
    )
  }
  if (!is.character(agent) || length(agent) != 1L || is.na(agent)) {
    stop(
      "`agent` must be a single non-missing character string.",
      call. = FALSE
    )
  }
  valid_headers <- is.null(headers) ||
    (is.character(headers) && length(headers) == 1L && !is.na(headers))
  if (!valid_headers) {
    stop(
      "`headers` must be NULL or a single non-missing character string.",
      call. = FALSE
    )
  }
  if (
    !(is.numeric(timeout)) ||
      length(timeout) != 1L ||
      is.na(timeout) ||
      timeout <= 0
  ) {
    stop(
      "`timeout` must be a single positive numeric value (seconds).",
      call. = FALSE
    )
  }
  if (!is.logical(fallback) || length(fallback) != 1L || is.na(fallback)) {
    stop(
      "`fallback` must be a single non-missing logical value.",
      call. = FALSE
    )
  }
  if (!is.logical(post) || length(post) != 1L || is.na(post)) {
    stop(
      "`post` must be a single non-missing logical value.",
      call. = FALSE
    )
  }

  build_url <- function(ep) {
    sep <- if (grepl("?", ep, fixed = TRUE)) "&" else "?"
    paste0(ep, sep, "query=", curl::curl_escape(sparql_query))
  }

  make_handle <- function(accept, use_post) {
    h <- curl::new_handle()
    hdrs <- list(
      "Accept" = accept,
      "Accept-Encoding" = "gzip, deflate",
      "User-Agent" = agent
    )
    curl::handle_setopt(h, timeout = as.integer(timeout), followlocation = 1L)
    if (use_post) {
      curl::handle_setopt(
        h,
        post = 1L,
        postfields = paste0("query=", curl::curl_escape(sparql_query))
      )
      hdrs[["Content-Type"]] <- "application/x-www-form-urlencoded"
    }
    curl::handle_setheaders(h, .list = hdrs)
    h
  }

  strip_wd <- function(dt) {
    wd <- "^https?://www\\.wikidata\\.org/entity/"
    char_j <- which(vapply(dt, is.character, logical(1L)))
    for (j in char_j) {
      v <- dt[[j]]
      if (any(grepl(wd, v, perl = TRUE), na.rm = TRUE)) {
        data.table::set(dt, j = j, value = strip_wikidata_entity_prefix(v))
      }
    }
    dt
  }

  execute_csv <- function(ep, accept = "text/csv", use_post = post) {
    tmp <- tempfile(fileext = ".csv")
    on.exit(unlink(tmp), add = TRUE)

    h <- make_handle(accept = accept, use_post = use_post)
    url <- if (use_post) ep else build_url(ep)
    curl::curl_download(url, destfile = tmp, handle = h, quiet = TRUE)

    first_line <- readLines(tmp, n = 1L, warn = FALSE)
    if (length(first_line) && startsWith(trimws(first_line), "<")) {
      stop(
        "Endpoint returned non-CSV response (HTML/XML). ",
        "Check the URL or query syntax.",
        call. = FALSE
      )
    }

    dt <- data.table::fread(
      tmp,
      sep = ",",
      header = TRUE,
      encoding = "UTF-8",
      showProgress = FALSE,
      data.table = TRUE
    )

    if (remove_url && nrow(dt) > 0L) {
      dt <- strip_wd(dt)
    }
    dt
  }

  execute_json <- function(
    ep,
    accept = "application/sparql-results+json",
    use_post = post
  ) {
    h <- make_handle(accept = accept, use_post = use_post)
    url <- if (use_post) ep else build_url(ep)
    resp <- curl::curl_fetch_memory(url, handle = h)
    if (resp$status_code >= 400L) {
      stop("HTTP ", resp$status_code, " from ", ep, call. = FALSE)
    }

    body <- tryCatch(
      jsonlite::fromJSON(rawToChar(resp$content), simplifyVector = FALSE),
      error = function(e) {
        stop(
          "Malformed SPARQL JSON response from ",
          ep,
          ": ",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )
    if (
      !is.list(body) ||
        !is.list(body$head) ||
        is.null(body$head$vars) ||
        !is.list(body$results) ||
        !is.list(body$results$bindings)
    ) {
      stop(
        "Malformed SPARQL JSON response from ",
        ep,
        ": missing 'head$vars' or 'results$bindings'.",
        call. = FALSE
      )
    }
    col_names <- unlist(body$head$vars, use.names = FALSE)
    if (length(col_names) == 0L) {
      return(data.table::data.table())
    }
    if (!is.character(col_names)) {
      stop(
        "Malformed SPARQL JSON response from ",
        ep,
        ": 'head$vars' must contain variable names.",
        call. = FALSE
      )
    }
    bindings <- body$results$bindings

    if (length(bindings) == 0L) {
      return(data.table::as.data.table(
        stats::setNames(
          replicate(length(col_names), character(0L), simplify = FALSE),
          col_names
        )
      ))
    }

    dt <- data.table::as.data.table(
      stats::setNames(
        lapply(col_names, function(col) {
          vapply(
            bindings,
            function(row) {
              row[[col]]$value %||% NA_character_
            },
            character(1L)
          )
        }),
        col_names
      )
    )

    for (col in col_names) {
      is_datetime <- any(vapply(
        bindings,
        FUN = function(row) {
          dt_type <- row[[col]]$datatype
          !is.null(dt_type) &&
            dt_type == "http://www.w3.org/2001/XMLSchema#dateTime"
        },
        FUN.VALUE = logical(1L)
      ))
      if (is_datetime) {
        data.table::set(
          dt,
          j = col,
          value = as.POSIXct(
            dt[[col]],
            format = "%Y-%m-%dT%H:%M:%SZ",
            tz = "GMT"
          )
        )
      }
    }

    if (remove_url && nrow(dt) > 0L) {
      dt <- strip_wd(dt)
    }
    dt
  }

  execute <- function(ep, use_post = post) {
    prefer_json <- !is.null(headers) &&
      grepl("json", headers, ignore.case = TRUE)
    preferred <- if (prefer_json) execute_json else execute_csv
    alternate <- if (identical(preferred, execute_csv)) {
      execute_json
    } else {
      execute_csv
    }

    preferred_accept <- headers %||%
      if (identical(preferred, execute_csv)) {
        "text/csv"
      } else {
        "application/sparql-results+json"
      }
    alternate_accept <- if (identical(alternate, execute_csv)) {
      "text/csv"
    } else {
      "application/sparql-results+json"
    }

    tryCatch(
      preferred(ep, accept = preferred_accept, use_post = use_post),
      error = function(e) {
        logger::log_warn(
          "Preferred format attempt failed on ",
          ep,
          " (",
          conditionMessage(e),
          "); retrying with alternate format."
        )
        alternate(ep, accept = alternate_accept, use_post = use_post)
      }
    )
  }

  fallback_ep <- "https://qlever.dev/api/wikidata"

  tryCatch(
    execute(endpoint),
    error = function(e) {
      if (fallback && !identical(endpoint, fallback_ep)) {
        warning(
          "Primary endpoint failed: ",
          conditionMessage(e),
          "\nRetrying with fallback: ",
          fallback_ep,
          call. = FALSE
        )
        tryCatch(
          execute(fallback_ep, use_post = TRUE),
          error = function(e2) {
            stop(
              "Both endpoints failed.\n",
              "Primary : ",
              conditionMessage(e),
              "\n",
              "Fallback: ",
              conditionMessage(e2),
              call. = FALSE
            )
          }
        )
      } else {
        stop(conditionMessage(e), call. = FALSE)
      }
    }
  )
}
