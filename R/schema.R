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
  record_id            = "character", # "<source>:<source_record_id>"
  source               = "character", # gbif | genesys | grin
  source_record_id     = "character",
  input_id             = "character", # manifest row the record came from
  type                 = "character", # G (germplasm) | H (reference)
  basis_of_record      = "character",
  occurrence_status    = "character", # PRESENT | ABSENT where the source states it
  biological_status    = "character", # source's wild/cultivated/breeding code
  # names: matching uses verbatim_name only; the source's own interpretation
  # is kept for audit
  verbatim_name        = "character",
  parsed_name          = "character", # canonical, no authorship
  authorship           = "character",
  name_qualifier       = "character", # cultivar | hybrid_formula | aff | cf
  source_interpreted_name = "character",
  concept_id           = "character", # most specific concept; NA if unmatched
  match_type           = "character", # exact | synonym | autonym | fuzzy | override |
                                      # curator | excluded | hybrid_formula | uncertain_id |
                                      # unplaced | ambiguous | unmatched
  match_score          = "numeric",
  latitude             = "numeric",
  longitude            = "numeric",
  coord_uncertainty_m  = "numeric",
  country_iso3         = "character", # as stated by the source
  coord_country_iso3   = "character", # country the coordinates fall in
  state_province       = "character",
  county               = "character",
  locality             = "character",
  year                 = "integer",
  institute_code       = "character",
  accession_number     = "character",
  source_issues        = "character", # the source's own quality flags (GBIF `issue`)
  duplicate_group      = "character", # shared id across sources; NA if unique
  review_status        = "character", # decided | reviewed | unreviewed (curator review)
  flags                = "character", # every code that applies, advisory included, ";"-separated
  fate                 = "character"  # the first applicable excluding code, else kept
)

#' Fate codes, in precedence order. `kept` means no code applies.
#'
#' Preprocessing codes describe the record and exclude it. Advisory codes are
#' recorded in `flags` for review and for a run to act on, but do not change
#' the fate. Run codes are added at the model stage and are written to the
#' run folder, not to the occurrence table.
#' @rdname schemas
fate_codes <- list(
  preprocessing = c(
    curator_removed   = "removed by a curator (see the project's curation log)",
    unresolved_name   = "verbatim name is unmatched, ambiguous or unplaced in the taxonomy index",
    excluded_name     = "name is explicitly excluded in the index",
    hybrid            = "name is a hybrid formula; not counted toward either parent",
    uncertain_identification = "name carries aff. or cf.; the identification is not confirmed",
    absent_record     = "source marks the record as an absence",
    fossil            = "fossil specimen",
    not_wild          = "source marks the material as cultivated, bred or improved",
    duplicate         = "same accession reported by another source; not the primary",
    no_coordinates    = "latitude or longitude missing",
    # coordinate tests from CoordinateCleaner, with its defaults
    coord_invalid     = "coordinates not numeric or out of range (cc_val)",
    coord_zero        = "within 0.5 degrees of 0,0, or zero latitude or longitude (cc_zero)",
    coord_equal       = "latitude equals longitude (cc_equ)",
    coord_in_sea      = "outside every country polygon (cc_sea)",
    coord_country_mismatch = "outside the country the source states (cc_coun)",
    coord_capital     = "within 10 km of a country capital (cc_cap)",
    coord_centroid    = "within 1 km of a country or province centroid (cc_cen)",
    coord_institution = "within 100 m of a herbarium, museum or botanic garden (cc_inst)",
    coord_gbif_hq     = "at GBIF headquarters (cc_gbif)"
  ),
  # advisory flags are recorded in `flags` but never change a record's fate
  advisory = c(
    coord_outlier     = "geographic outlier within its concept (cc_outl, quantile method)",
    coord_uncertainty_over_1km  = "stated coordinate uncertainty above 1 km, up to 5 km",
    coord_uncertainty_over_5km  = "stated coordinate uncertainty above 5 km, up to 10 km",
    coord_uncertainty_over_10km = "stated coordinate uncertainty above 10 km, up to 25 km",
    coord_uncertainty_over_25km = "stated coordinate uncertainty above 25 km",
    curator_restored  = "kept by a curator; overrides the automated excluding flags",
    curator_reassigned = "moved to another concept by a curator"
  ),
  # set only by import_legacy_model_data(): the earlier workflow's point
  # rules. Such a record still counts toward its taxon's totals; it is not a
  # model point.
  legacy = c(
    legacy_same_coordinates     = "same coordinates and type as an earlier record of the taxon",
    legacy_outside_bounds       = "outside the longitude or latitude bounds of the project's legacy rules",
    legacy_no_admin_unit        = "falls in no administrative unit and the source states none",
    legacy_outside_listed_range = "outside the administrative units listed for the taxon"
  ),
  # run fates are written to the run folder (record_fates.csv), not here
  run = c(
    model             = "used as a model point",
    not_spatial       = "counted, but no usable coordinates",
    outside_region    = "counted, but outside the project region",
    thinned           = "counted, but removed by spatial thinning"
  )
)

#' Taxonomy index: one row per name, mapping it to a project concept.
#' @rdname schemas
schema_taxonomy_index <- c(
  name               = "character", # canonical name as matched
  authorship         = "character",
  concept_id         = "character",
  concept_name       = "character",
  relationship       = "character", # accepted | synonym | excluded | unplaced
  parent_concept_id  = "character", # informational; roll-up is a run setting
  rank               = "character",
  hybrid             = "logical",
  model              = "logical",   # is this concept modelled
  origin             = "character", # wcvp | wfo | file | override
  reference_version  = "character",
  reference_taxon_id = "character",
  reference_status   = "character", # the reference's own status for the name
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

#' Curation log: one row per curator decision, append-only.
#' @rdname schemas
schema_curation <- c(
  record_id     = "character",
  action        = "character", # remove | restore | reassign | clear
  concept_id    = "character", # reassign target
  reason        = "character",
  curator       = "character",
  decision_date = "character"  # ISO date
)

#' Review log: which records a curator has looked at, per concept.
#' @rdname schemas
schema_reviewed <- c(
  record_id   = "character",
  concept_id  = "character", # the concept the record was reviewed under
  curator     = "character",
  review_date = "character"  # ISO date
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
