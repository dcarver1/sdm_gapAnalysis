#' Download Genesys passport data for a project
#'
#' Run deliberately, outside the pipeline. Uses `genesysr` with the project's
#' genus and species filter and all passport fields. Records the request and
#' retrieval date in the manifest. Genesys issues no DOI per query, so the
#' checksum is the identity of the file.
#'
#' Login: in an interactive session a browser window opens
#' (`genesysr::user_login()`). Otherwise set `GENESYS_CLIENT_ID` and
#' `GENESYS_CLIENT_SECRET` for an API client registered with Genesys, or
#' `GENESYS_TOKEN` to a bearer token from an earlier login (valid ~3 days).
#'
#' @param project Project list from `read_project()`;
#'   `project$sources$genesys$query` holds `genus` and optional `species`
#'   (epithets).
#' @return The manifest row for the downloaded file.
fetch_genesys <- function(project) {
  
  q <- project$sources$genesys$query
  client <- Sys.getenv(c("GENESYS_CLIENT_ID", "GENESYS_CLIENT_SECRET"))
  token <- Sys.getenv("GENESYS_TOKEN")
  if (nzchar(token)) {
    genesysr::setup_production()
    invisible(utils::capture.output(suppressMessages(genesysr::authorization(token))))
  } else if (all(nzchar(client))) {
    genesysr::setup(server = "https://api.genesys-pgr.org",
                    client_id = client[[1]], client_secret = client[[2]])
    genesysr::client_login()
  } else if (interactive()) {
    # The login redirects the browser to 127.0.0.1:48913, where this R session
    # listens. On a remote machine, run R in an SSH session opened with
    # `ssh -L 48913:127.0.0.1:48913` (not RStudio Server) and open the printed
    # address in the local browser.
    if (!nzchar(Sys.getenv("DISPLAY"))) {
      old <- options(browser = function(url) {
        message("Open this address in your browser:\n", url)
      })
      on.exit(options(old), add = TRUE)
    }
    genesysr::setup_production()
    genesysr::user_login()
  } else {
    stop("Genesys needs a login: run interactively, or set GENESYS_TOKEN, or ",
         "GENESYS_CLIENT_ID and GENESYS_CLIENT_SECRET.", call. = FALSE)
  }

  # The API rejects a single value sent as a string (HTTP 500); as.list()
  # keeps genus and species as JSON arrays, which genesysr::mcpd_filter() does
  # not for length-one input.
  filters <- list(taxonomy = list(genus = as.list(q$genus)))
  if (length(q$species)) filters$taxonomy$species <- as.list(unlist(q$species))
  accessions <- genesys_accessions(filters)

  date <- format(Sys.Date(), "%Y%m%d")
  dir <- file.path("inputs", "occurrence", "genesys")
  dir.create(file.path(data_root(), dir), recursive = TRUE, showWarnings = FALSE)
  file <- file.path(dir, paste0(project$name, "_", date, ".csv"))
  readr::write_csv(accessions, file.path(data_root(), file), na = "")

  manifest_add(
    file = file,
    input_id = paste0("genesys_", project$name, "_", date),
    kind = "occurrence",
    source = "genesys",
    version = date,
    retrieved_by = "fetch_genesys",
    query = jsonlite::toJSON(q, auto_unbox = TRUE),
    notes = paste(nrow(accessions), "accessions")
  )
}

#' Request passport data from Genesys and parse it without loss
#'
#' `genesysr::get_accessions()` parses the tab-separated reply with quoting
#' on, so one unbalanced quote in a free-text field (remarks, collecting
#' site) silently swallows every row up to the next quote. This makes the
#' same request and parses with quoting off, then checks that every line of
#' the reply became a row.
#' @param filters Genesys filter list.
#' @return Data frame of accessions, all columns character.
genesys_accessions <- function(filters) {
  pages <- list()
  page <- 0
  repeat {
    reply <- genesysr:::.postForm(
      path = genesysr::api2_url("/acn/query"), query = list(p = page, l = 100000),
      accept = "text/csv,*/*", mcpd = "true",
      filter = jsonlite::toJSON(filters, auto_unbox = TRUE),
      select = genesysr:::.fieldsToSelect(genesysr::SELECT_ALL_FIELDS)
    )
    if (!nzchar(trimws(reply))) break
    rows <- readr::read_tsv(I(reply), col_types = readr::cols(.default = "c"), quote = "",
                            na = "", show_col_types = FALSE, progress = FALSE)
    lines <- length(strsplit(sub("\n+$", "", reply), "\n")[[1]]) - 1
    if (nrow(rows) != lines) {
      stop("Genesys reply has ", lines, " lines but parsed to ", nrow(rows), " rows.", call. = FALSE)
    }
    if (!nrow(rows)) break
    pages[[length(pages) + 1]] <- rows
    page <- page + 1
  }
  accessions <- as.data.frame(do.call(rbind, pages))
  if (anyDuplicated(accessions$UUID)) stop("Genesys returned duplicate accessions.", call. = FALSE)
  accessions
}
