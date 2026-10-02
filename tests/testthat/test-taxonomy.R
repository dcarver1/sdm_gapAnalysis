test_that("names match by exact, synonym, authorship, autonym and fuzzy rules", {
  r <- test_records(c(
    "Vitis californica", "Vitis californica Bentham", "Vitis californica [Parry]",
    "Vitis treleasei", "Vitis aestivalis var. aestivalis", "Vitis californiaca",
    "Vitis aff. californica", "Vitis californica x vinifera", "Vitis x andersonii",
    "Vitis spp.", "Vitis californica cv. Roger's Red"
  ))
  m <- match_taxonomy(r, test_index())
  expect_equal(nrow(m), nrow(r))
  expect_equal(m$match_type, c("exact", "exact", "synonym", "synonym", "autonym", "fuzzy",
                               "uncertain_id", "hybrid_formula", "unplaced", "unmatched", "exact"))
  expect_equal(m$concept_id, c(
    "vitis_californica", "vitis_californica", "vitis_arizonica", "vitis_arizonica",
    "vitis_aestivalis", "vitis_californica", NA, NA, NA, NA, "vitis_californica"
  ))
  expect_equal(is.na(m$flags),
               !m$match_type %in% c("unmatched", "unplaced", "hybrid_formula", "uncertain_id"))
  expect_equal(m$flags[7:8], c("uncertain_identification", "hybrid"))

  report <- report_unmatched_names(m, test_index())
  # rule-based exclusions (hybrid, aff./cf.) are decided, so not listed for review
  expect_setequal(report$verbatim_name, r$verbatim_name[m$match_type %in% c("unmatched", "unplaced")])
})

test_that("a homonym with no accepted candidate and no author is ambiguous", {
  index <- test_index()
  index <- rbind(index, transform(index[4, ], concept_id = "vitis_californica",
                                  concept_name = "Vitis californica", authorship = "Other"))
  m <- match_taxonomy(test_records("Vitis treleasei"), index)
  expect_equal(m$match_type, "ambiguous")
  expect_equal(m$flags, "unresolved_name")
})

test_that("overrides add, reassign, exclude and are reported when stale", {
  overrides <- rbind(
    test_override("add", "Vitis californica x vinifera", "vitis_californica"),
    test_override("reassign", "Vitis aestivalis var. bicolor", "vitis_aestivalis"),
    test_override("exclude", "Vitis aff. californica"),
    test_override("add", "Vitis nova", "vitis_nova", "Vitis nova"),
    test_override("set_model", concept_id = "vitis_arizonica", model = FALSE),
    test_override("reassign", "Vitis nonexistent", "vitis_californica"),
    test_override("set_parent", concept_id = "vitis_missing", parent = "vitis_californica")
  )
  built <- build_taxonomy_index(test_index(), overrides)
  index <- built$index
  expect_equal(nrow(built$applied), 5)
  expect_equal(nrow(built$stale), 2)
  expect_silent(validate_taxonomy_index(index))
  expect_false(any(index$model[index$concept_id %in% "vitis_arizonica"]))
  expect_equal(index$relationship[index$name == "Vitis nova"], "accepted")

  m <- match_taxonomy(test_records(c(
    "Vitis californica x vinifera", "Vitis aestivalis var. bicolor",
    "Vitis aff. californica", "Vitis nova"
  )), index)
  expect_equal(m$concept_id, c("vitis_californica", "vitis_aestivalis", NA, "vitis_nova"))
  expect_equal(m$match_type, c("override", "override", "excluded", "override"))
  expect_equal(m$flags[3], "excluded_name")
})

test_that("validation catches a modelled concept with no accepted name", {
  index <- test_index()
  index$relationship[index$name == "Vitis arizonica"] <- "synonym"
  expect_error(validate_taxonomy_index(index), "vitis_arizonica")
})

test_that("concepts with no usable records are reported", {
  m <- match_taxonomy(test_records("Vitis californica"), test_index())
  expect_setequal(report_concepts_without_records(m, test_index())$concept_id,
                  c("vitis_arizonica", "vitis_aestivalis", "vitis_aestivalis_var_bicolor"))
})
