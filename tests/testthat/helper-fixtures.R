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

model_cfg <- function() {
  list(seed = 1, run_id = "t",
       model = list(min_points = 8, regmult = 1, fold_workers = 1,
                    validity = list(auc_min = 0.7, auc_sd_max = 0.15, asd15_max = 10, on_fail = "flag")),
       gap = list(g_buffer_km = 50, limit_by_points = FALSE, ecoregion_id = "ECO_ID"))
}

# A 6 x 6 degree world: `warm` rises to the east, `wet` to the north, and the
# taxon lives in the warm east.
toy_world <- function() {
  grid <- terra::rast(nrows = 60, ncols = 60, xmin = 0, xmax = 6, ymin = 0, ymax = 6, crs = "EPSG:4326")
  warm <- terra::init(grid, "x")
  wet <- terra::init(grid, "y")
  predictors <- c(warm, wet, warm * 2 + 1)
  names(predictors) <- c("warm", "wet", "warm_copy")
  ecoregions <- rbind(square(0, 3, 0, 6, "AAA"), square(3, 6, 0, 6, "AAA"))
  ecoregions$ECO_ID <- c(1, 2)
  set.seed(42)
  presence <- data.frame(longitude = runif(120, 3.6, 5.9), latitude = runif(120, 0.2, 5.8),
                         type = rep(c("G", "H"), c(4, 116)))
  list(predictors = predictors, ecoregions = ecoregions, presence = presence)
}

