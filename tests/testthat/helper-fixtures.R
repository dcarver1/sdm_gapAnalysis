# A small index: one accepted species with a synonym, an illegitimate homonym
# belonging to another species, a variety with its parent, and an unplaced name.
test_index <- function() {
  row <- function(name, authorship, concept, relationship, parent = NA, model = TRUE) {
    data.frame(
      name = name, authorship = authorship, concept_id = concept_slug(concept),
      concept_name = concept, relationship = relationship,
      parent_concept_id = concept_slug(parent), rank = NA_character_, hybrid = FALSE,
      model = model, origin = "wcvp", reference_version = "test",
      reference_taxon_id = NA_character_, reference_status = NA_character_,
      reason = NA_character_, decider = NA_character_, decision_date = NA_character_
    )
  }
  rbind(
    row("Vitis californica", "Benth.", "Vitis californica", "accepted"),
    row("Vitis californica", "Parry", "Vitis arizonica", "synonym"),
    row("Vitis arizonica", "Engelm.", "Vitis arizonica", "accepted"),
    row("Vitis treleasei", "Munson ex L.H.Bailey", "Vitis arizonica", "synonym"),
    row("Vitis aestivalis", "Michx.", "Vitis aestivalis", "accepted"),
    row("Vitis aestivalis var. bicolor", "Deam", "Vitis aestivalis var. bicolor",
        "accepted", parent = "Vitis aestivalis"),
    row("Vitis andersonii", "Rehder", NA, "unplaced", model = FALSE)
  )
}

test_records <- function(names) {
  n <- length(names)
  d <- data.frame(
    source = "gbif", source_record_id = as.character(seq_len(n)), input_id = "x",
    type = "H", basis_of_record = "PRESERVED_SPECIMEN", occurrence_status = "PRESENT",
    biological_status = NA_character_, verbatim_name = names,
    source_interpreted_name = names, latitude = 38, longitude = -122,
    coord_uncertainty_m = NA_real_, country_iso3 = "USA", state_province = NA_character_,
    county = NA_character_, locality = NA_character_, year = NA_integer_,
    institute_code = NA_character_, accession_number = NA_character_,
    source_issues = NA_character_
  )
  combine_sources(d)
}

test_override <- function(action, name = NA, concept_id = NA, concept_name = NA,
                          authorship = NA, parent = NA, model = NA) {
  data.frame(
    action = action, name = as.character(name), authorship = as.character(authorship),
    concept_id = as.character(concept_id), concept_name = as.character(concept_name),
    parent_concept_id = as.character(parent), model = as.logical(model),
    reason = "test", decider = "tester", decision_date = "2026-10-02"
  )
}

# A rectangular 'country' for the coordinate tests.
square <- function(xmin, xmax, ymin, ymax, iso3) {
  v <- terra::vect(terra::ext(xmin, xmax, ymin, ymax), crs = "EPSG:4326")
  v$ISO_A3_EH <- iso3
  v
}
