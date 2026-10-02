#' Table schemas
#'
#' The column contracts every stage obeys. Each schema is a named character
#' vector: column name -> type. `validate_schema()` checks a data frame
#' against one.
#' @name schemas
NULL

#' Occurrence table: one row per source record, every record retained.
#' @rdname schemas
schema_occurrence <- c(
  record_id            = "character", # hash of source + source_record_id
  source               = "character", # gbif | genesys | grin
  source_record_id     = "character",
  input_id             = "character", # manifest row the record came from
  type                 = "character", # G (germplasm) | H (reference)
  basis_of_record      = "character",
  # names: matching uses verbatim_name only; the source's own interpretation
  # is kept for audit
  verbatim_name        = "character",
  parsed_name          = "character", # canonical, no authorship
  authorship           = "character",
  source_interpreted_name = "character",
  concept_id           = "character", # most specific concept; NA if unmatched
  match_type           = "character", # exact | synonym | fuzzy | override | unmatched
  match_score          = "numeric",
  latitude             = "numeric",
  longitude            = "numeric",
  coord_uncertainty_m  = "numeric",
  country_iso3         = "character",
  state_province       = "character",
  county               = "character",
  locality             = "character",
  year                 = "integer",
  institute_code       = "character",
  accession_number     = "character",
  duplicate_group      = "character", # shared id across sources; NA if unique
  flags                = "character", # every fate code that applies, ";"-separated
  fate                 = "character"  # the first applicable code in fate_codes
)

#' Fate codes, in precedence order. `kept` means no code applies.
#'
#' Preprocessing codes describe the record. Run codes are added at the model
#' stage and are written to the run folder, not to the occurrence table.
#' @rdname schemas
fate_codes <- list(
  preprocessing = c(
    unresolved_name   = "verbatim name matches nothing in the taxonomy index",
    excluded_name     = "name is explicitly excluded in the index",
    absent_record     = "source marks the record as an absence",
    fossil            = "fossil specimen",
    duplicate         = "same accession or specimen held in another source; not the primary",
    no_coordinates    = "latitude or longitude missing",
    coord_invalid     = "coordinates out of range, zero, or not numeric",
    coord_in_sea      = "coordinates fall outside any land polygon",
    coord_country_mismatch = "coordinates fall outside the stated country"
  ),
  run = c(
    outside_extent    = "outside the study extent for this concept",
    thinned           = "removed by spatial thinning"
  )
)

#' Taxonomy index: one row per name, mapping it to a project concept.
#' @rdname schemas
schema_taxonomy_index <- c(
  name               = "character", # canonical name as matched
  authorship         = "character",
  concept_id         = "character",
  concept_name       = "character",
  relationship       = "character", # accepted | synonym | excluded
  parent_concept_id  = "character", # informational; roll-up is a run setting
  rank               = "character",
  hybrid             = "logical",
  model              = "logical",   # is this concept modelled
  origin             = "character", # wcvp | wfo | file | override
  reference_version  = "character",
  reference_taxon_id = "character",
  reason             = "character", # overrides only
  decider            = "character", # overrides only
  decision_date      = "character"  # overrides only, ISO date
)

#' Overrides: manual decisions applied on top of the generated draft.
#' @rdname schemas
schema_overrides <- c(
  action            = "character", # add | reassign | exclude | set_parent | set_model
  name              = "character",
  authorship        = "character",
  concept_id        = "character",
  concept_name      = "character",
  parent_concept_id = "character",
  model             = "logical",
  reason            = "character",
  decider           = "character",
  decision_date     = "character"
)

#' Input manifest: one row per file under `inputs/` in the data root.
#' @rdname schemas
schema_manifest <- c(
  input_id     = "character",
  path         = "character", # relative to the data root
  sha256       = "character",
  bytes        = "numeric",
  kind         = "character", # occurrence | reference | raster | vector
  source       = "character",
  version      = "character",
  doi          = "character",
  retrieved    = "character", # ISO date
  retrieved_by = "character", # fetch function name, or "manual"
  query        = "character", # JSON of the request, for API sources
  notes        = "character"
)

#' Metrics: one long table per run.
#' @rdname schemas
schema_metrics <- c(
  run_id     = "character",
  concept_id = "character",
  taxon      = "character",
  method     = "character", # sdm | buffer | none
  metric     = "character", # e.g. SRSex, GRSin, FCSc_mean, n_records_direct
  value      = "numeric",
  class      = "character"  # UP | HP | MP | LP where the metric has one
)

#' Check a data frame against a schema
#'
#' @param x Data frame.
#' @param schema One of the `schema_*` vectors.
#' @param name Label used in the error message.
#' @return `x`, invisibly; errors listing missing columns and wrong types.
validate_schema <- function(x, schema, name = deparse(substitute(schema))) {
  missing <- setdiff(names(schema), names(x))
  present <- intersect(names(schema), names(x))
  is_type <- function(col, type) {
    switch(type,
      character = is.character(col),
      numeric   = is.numeric(col),
      integer   = is.integer(col),
      logical   = is.logical(col)
    )
  }
  wrong <- present[!mapply(function(n) is_type(x[[n]], schema[[n]]), present)]
  if (length(missing) || length(wrong)) {
    stop(
      name, " failed validation.",
      if (length(missing)) paste0("\n  missing: ", paste(missing, collapse = ", ")),
      if (length(wrong)) paste0("\n  wrong type: ", paste(wrong, collapse = ", ")),
      call. = FALSE
    )
  }
  invisible(x)
}

not_implemented <- function() {
  stop(deparse(sys.call(-1)[[1]]), "() is not implemented yet", call. = FALSE)
}
