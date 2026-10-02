test_that("validate_schema reports missing columns and wrong types", {
  ok <- data.frame(input_id = "a", bytes = 1)
  schema <- c(input_id = "character", bytes = "numeric")
  expect_invisible(validate_schema(ok, schema))
  expect_error(validate_schema(ok["input_id"], schema), "missing: bytes")
  expect_error(validate_schema(transform(ok, bytes = "1"), schema), "wrong type: bytes")
})

test_that("header-only project files match their schemas", {
  root <- testthat::test_path("..", "..")
  skip_if_not(file.exists(file.path(root, "manifest", "inputs.csv")))
  expect_named(read.csv(file.path(root, "manifest", "inputs.csv")), names(schema_manifest))
  expect_named(read.csv(file.path(root, "projects", "vitis", "overrides.csv")), names(schema_overrides))
})
