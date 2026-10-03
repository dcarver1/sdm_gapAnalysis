#' Plain-language names of the predictors
#'
#' WorldClim's bioclimatic variables and the other layers `fetch_worldclim()`
#' builds. A predictor without an entry is shown under its layer name.
predictor_labels <- c(
  bio_1 = "Annual mean temperature",
  bio_2 = "Mean diurnal temperature range",
  bio_3 = "Isothermality (diurnal range relative to annual range)",
  bio_4 = "Temperature seasonality",
  bio_5 = "Maximum temperature of the warmest month",
  bio_6 = "Minimum temperature of the coldest month",
  bio_7 = "Annual temperature range",
  bio_8 = "Mean temperature of the wettest quarter",
  bio_9 = "Mean temperature of the driest quarter",
  bio_10 = "Mean temperature of the warmest quarter",
  bio_11 = "Mean temperature of the coldest quarter",
  bio_12 = "Annual precipitation",
  bio_13 = "Precipitation of the wettest month",
  bio_14 = "Precipitation of the driest month",
  bio_15 = "Precipitation seasonality",
  bio_16 = "Precipitation of the wettest quarter",
  bio_17 = "Precipitation of the driest quarter",
  bio_18 = "Precipitation of the warmest quarter",
  bio_19 = "Precipitation of the coldest quarter",
  srad = "Solar radiation (annual mean)",
  vapr = "Water vapour pressure (annual mean)",
  wind = "Wind speed (annual mean)",
  elevation = "Elevation",
  slope = "Slope",
  aspect_ns = "Aspect: north-facing to south-facing",
  aspect_ew = "Aspect: east-facing to west-facing"
)

predictor_label <- function(name) {
  label <- predictor_labels[name]
  unname(ifelse(is.na(label), name, label))
}

#' Render the HTML report for one taxon of a run
#'
#' Reads the taxon's folder under `runs/<run_id>/taxa/` and the run-level
#' `run.yml` and `provenance.yml`, so `write_run()` must have run. Writes a
#' self-contained `report.html` into the taxon's folder.
#'
#' @param run_id Run identifier.
#' @param concept_id Concept to report on.
#' @param taxon Name used as the title.
#' @param template Report template.
#' @return Path of the report.
render_taxon_report <- function(run_id, concept_id, taxon = concept_id,
                                template = file.path("reports", "taxon.Rmd")) {
  # rmarkdown changes the working directory while it renders, so every path
  # is resolved first
  run <- normalizePath(run_dir(run_id))
  dir <- file.path(run, "taxa", concept_id)
  root <- getwd()
  if (!dir.exists(dir)) stop("No results for ", concept_id, " in run ", run_id, call. = FALSE)
  rmarkdown::render(
    normalizePath(template), output_file = "report.html", output_dir = dir,
    intermediates_dir = tempdir(), knit_root_dir = root, quiet = TRUE,
    params = list(run_dir = run, concept_id = concept_id, title = taxon),
    envir = new.env(parent = globalenv())
  )
  file.path(run_dir(run_id), "taxa", concept_id, "report.html")
}
