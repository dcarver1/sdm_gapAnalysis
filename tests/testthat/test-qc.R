test_that("records are flagged, never dropped, and fate follows precedence", {
  r <- test_records(rep("Vitis californica", 9))
  r$latitude <- c(5, NA, 0, 95, 5, 5.01, 30, 5, 6)
  r$longitude <- c(5, 5, 0, 5, 25, 10.02, 31, 5, 6.5)
  r$country_iso3 <- c("AAA", "AAA", "AAA", "AAA", "AAA", "AAA", NA, NA, "AAA")
  r$coord_uncertainty_m <- c(rep(NA, 8), 20000)
  r$occurrence_status[8] <- "ABSENT"
  r$basis_of_record[2] <- "FOSSIL_SPECIMEN"
  countries <- rbind(square(0, 10, 0, 10, "AAA"), square(20, 30, 0, 10, "BBB"))

  q <- match_taxonomy(r, test_index()) |>
    flag_record_status() |>
    flag_coordinates(countries, tests = c("equal", "zeros", "seas", "countries")) |>
    flag_duplicates() |>
    assign_fate()

  expect_equal(nrow(q), 9)
  expect_named(q, names(schema_occurrence))
  expect_equal(q$fate, c("coord_equal", "fossil", "coord_zero", "coord_invalid",
                         "coord_country_mismatch", "coord_in_sea", "coord_in_sea",
                         "absent_record", "kept"))
  # uncertainty and outliers are advisory: flagged, fate unchanged
  expect_equal(q$flags[9], "coord_uncertainty_over_10km")
  expect_true(flag_summary(q)$advisory[flag_summary(q)$flag == "coord_uncertainty_over_10km"])
  r$flags <- "coord_outlier;coord_uncertainty_over_1km"
  expect_equal(unique(assign_fate(flag_duplicates(transform(
    r, concept_id = NA_character_, match_type = NA_character_, match_score = NA_real_,
    coord_country_iso3 = NA_character_)))$fate), "kept")
  expect_equal(q$flags[2], "fossil;no_coordinates")
  expect_equal(q$coord_country_iso3[c(1, 5, 6, 7, 9)], c("AAA", "BBB", NA, NA, "AAA"))
  # no stated country, so no country test: only the sea test applies
  expect_equal(q$flags[7], "coord_in_sea")
  expect_equal(sum(fate_summary(q)$n_records), 9)

  # records with missing or doubtful coordinates still count; fossils and
  # absences do not
  sets <- record_sets(q)
  expect_equal(sets$counted, c(TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE))
  expect_equal(sets$spatial, c(rep(FALSE, 8), TRUE))
  counts <- record_counts(q, test_index())
  cal <- counts[counts$concept_id == "vitis_californica", ]
  expect_equal(c(cal$total_records, cal$total_H, cal$H_with_coordinates, cal$not_counted),
               c(7, 7, 1, 2))
})

test_that("unknown coordinate tests are refused", {
  r <- match_taxonomy(test_records("Vitis californica"), test_index())
  expect_error(flag_coordinates(r, square(0, 1, 0, 1, "AAA"), tests = "typo"), "Unknown")
})

test_that("a US Genesys accession duplicates its GRIN record; GRIN is primary", {
  r <- test_records(rep("Vitis californica", 4))
  r$source <- c("grin", "genesys", "genesys", "gbif")
  r$type <- c("G", "G", "G", "H")
  r$institute_code <- c("W6", "USA022", "GBR004", "E")
  r$accession_number <- c("W6 30282", "W630282", "W6 30282", "W6 30282")
  r$biological_status <- c("UNCERTAIN", "100", "410", NA)
  q <- flag_duplicates(flag_record_status(r))
  # GRIN keeps only WILD; Genesys keeps wild codes, 999 and missing
  expect_equal(q$flags, c("not_wild", "duplicate", "not_wild", NA))
  expect_equal(flag_record_status(transform(r, biological_status = c(NA, "999", NA, NA)))$flags,
               c("not_wild", NA, NA, NA))
  expect_equal(is.na(q$duplicate_group), c(FALSE, FALSE, TRUE, TRUE))
  rules <- modifyList(default_record_rules, list(duplicate_priority = c("genesys", "grin")))
  expect_equal(flag_duplicates(r, rules)$flags[1:2], c("duplicate", NA))
  # "any": GRIN says not wild, Genesys says wild, so the Genesys record stands
  # for the accession
  any_rule <- modifyList(default_record_rules, list(duplicate_status_from = "any"))
  expect_equal(flag_duplicates(flag_record_status(r), any_rule)$flags, c("not_wild;duplicate", NA, "not_wild", NA))
})

test_that("the occurrence table is written whole and not overwritten silently", {
  root <- withr::local_tempdir()
  withr::local_envvar(SDM_GAP_DATA_ROOT = root)
  withr::local_dir(root)
  dir.create("manifest")
  writeLines(paste(names(schema_manifest), collapse = ","), "manifest/inputs.csv")
  q <- match_taxonomy(test_records("Vitis californica"), test_index()) |>
    flag_coordinates(square(-130, -110, 30, 45, "USA"), tests = "seas") |>
    flag_duplicates() |>
    assign_fate()
  project <- list(name = "p")
  path <- write_occurrence_table(q, list(fate_summary = fate_summary(q)), project, "v1")
  expect_true(all(file.exists(file.path(dirname(path),
                                        c("occurrence.csv", "fate_summary.csv", "provenance.yml")))))
  expect_error(write_occurrence_table(q, list(), project, "v1"), "exists")
  expect_silent(write_occurrence_table(q, list(), project, "v1", overwrite = TRUE))
})
