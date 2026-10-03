test_that("parse_name separates name, authorship and qualifiers", {
  p <- parse_name(c(
    "Vitis californica", "Vitis californica Benth.", "VITIS CALIFORNICA BENTHAM",
    "Vitis californica [Parry]", "Vitis californica Benth.",
    "Vitis aestivalis Michx. var. bicolor Deam", "Vitis aestivalis var. aestivalis",
    "Vitis cinerea ssp. floridana", "Vitis × champinii Planch.", "Vitis x doaniana",
    "Vitis californica Benth. X Vitis vinifera L.", "Vitis californica x vinifera",
    "Vitis californica Benth. cv. Roger's Red", "Vitis aff. californica",
    "Vitis spp.", "Vitis hybr.", NA
  ))
  expect_equal(p$parsed_name, c(
    rep("Vitis californica", 5),
    "Vitis aestivalis var. bicolor", "Vitis aestivalis var. aestivalis",
    "Vitis cinerea subsp. floridana", "Vitis champinii", "Vitis doaniana",
    rep("Vitis californica × Vitis vinifera", 2),
    "Vitis californica", "Vitis aff. californica", "Vitis", "Vitis", NA
  ))
  expect_equal(p$authorship[1:6], c(NA, "Benth.", "Bentham", "Parry", "Benth.", "Deam"))
  expect_equal(p$authorship[9], "Planch.")
  expect_equal(p$name_qualifier[11:14], c("hybrid_formula", "hybrid_formula", "cultivar", "aff"))
  expect_equal(p$hybrid[9:12], rep(TRUE, 4))
  expect_equal(p$cultivar[13], "Roger's Red")
})

test_that("authors match on abbreviation, concept ids are stable slugs", {
  expect_true(authorship_matches("Benth.", "Bentham"))
  expect_false(authorship_matches("Benth.", "Parry"))
  expect_false(authorship_matches("Benth.", NA))
  expect_equal(concept_slug("Vitis aestivalis var. bicolor"), "vitis_aestivalis_var_bicolor")
  expect_equal(autonym_species(c("Vitis aestivalis var. aestivalis", "Vitis aestivalis var. bicolor")),
               c("Vitis aestivalis", NA))
})

test_that("upper-case infraspecific names and the author abbreviation f. parse correctly", {
  p <- parse_name(c("VITIS AESTIVALIS VAR. BICOLOR DEAM", "VITIS CINEREA SSP. FLORIDANA",
                    "Vitis foo Hook. f. ex Bar", "Vitis riparia f. praecox Fernald"))
  expect_equal(p$parsed_name, c("Vitis aestivalis var. bicolor", "Vitis cinerea subsp. floridana",
                                "Vitis foo", "Vitis riparia f. praecox"))
  expect_equal(p$authorship, c("Deam", NA, "Hook. f. ex Bar", "Fernald"))
})
