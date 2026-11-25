# The earlier workflow's point rules, applied as fates by the legacy import.

legacy_raw <- function() {
  data.frame(
    taxon = c(rep("Vitis a", 8), "Vitis b", "Vitis b"),
    type = c("G", "H", "H", "H", "H", "H", "H", "H", "H", "H"),
    #          1    2    3    4     5    6    7     8    9   10
    longitude = c("-1", "-1", "-1", NA, "0", "1", "-1.5", "-3", "-3", "-1"),
    latitude = c("1", "1", "1", "1", "0", "1", "75", "1", "1", "1"),
    iso3 = NA_character_, state = NA_character_,
    stringsAsFactors = FALSE
  )
}
legacy_units <- function() {
  u <- rbind(terra::vect(terra::ext(-2, 0, 0, 80), crs = "EPSG:4326"),
             terra::vect(terra::ext(-4, -2, 0, 80), crs = "EPSG:4326"))
  u$name <- c("East", "West")
  u$adm0_a3 <- c("AAA", "AAA")
  u
}

test_that("legacy fates follow the earlier driver's rules in its order", {
  rules <- list(one_per_coordinate = TRUE, longitude_below = 0, latitude_below = 70,
                admin_range_countries = "AAA")
  ranges <- data.frame(taxon = c("Vitis a", "Vitis b"), units = c("East,", "NA,"))
  f <- legacy_fates(legacy_raw(), list(), rules, legacy_units(), ranges)
  expect_equal(f$fate, c(
    "kept",                          # a G point
    "kept",                          # H at the same place: kept, types are apart
    "legacy_same_coordinates",       # second H at that place
    "no_coordinates",
    "coord_zero",
    "legacy_no_admin_unit",          # in no unit, and the source states none
    "legacy_outside_bounds",         # north of the latitude bound
    "legacy_outside_listed_range",   # West is not on the taxon's list
    "kept",                          # a taxon with an empty list is not filtered
    "kept"
  ))
  expect_equal(f$unit_country[1], "AAA")
})

test_that("a listed range is enforced only in the named countries, and drops come first", {
  rules <- list(one_per_coordinate = TRUE, admin_range_countries = "BBB")
  ranges <- data.frame(taxon = "Vitis a", units = "East,")
  drop <- list(list(taxon = "Vitis a", longitude = -3))
  f <- legacy_fates(legacy_raw(), drop, rules, legacy_units(), ranges)
  expect_equal(f$fate[8], "curator_removed")
  expect_equal(f$fate[9], "kept")            # same place, another taxon
  expect_false("legacy_outside_listed_range" %in% f$fate)
})

test_that("records set aside by the legacy rules still count; dropped ones do not", {
  sets <- record_sets(data.frame(concept_id = "x", fate = c("kept", "legacy_same_coordinates",
                                                            "legacy_outside_listed_range",
                                                            "curator_removed")))
  expect_equal(sets$counted, c(TRUE, TRUE, TRUE, FALSE))
  expect_equal(sets$spatial, c(TRUE, FALSE, FALSE, FALSE))
})

test_that("the legacy index gives a variety its species as parent when both are taxa", {
  index <- legacy_index(c("Vitis cinerea", "Vitis cinerea var. cinerea", "Vitis x doaniana",
                          "Vitis rotundifolia var. pygmaea"), "v")
  parent <- stats::setNames(index$parent_concept_id, index$concept_id)
  expect_equal(parent[["vitis_cinerea_var_cinerea"]], "vitis_cinerea")
  expect_true(is.na(parent[["vitis_rotundifolia_var_pygmaea"]]))
  expect_true(index$hybrid[index$concept_id == "vitis_x_doaniana"])
})

test_that("a run can be limited to named concepts", {
  index <- test_index()
  expect_equal(run_concepts(index, list("vitis_arizonica")), "vitis_arizonica")
  expect_length(run_concepts(index), 4)
  expect_error(run_concepts(index, "vitis_missing"), "does not model")
})
