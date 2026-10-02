test_that("manifest registers, verifies and detects a changed file", {
  root <- withr::local_tempdir()
  withr::local_envvar(SDM_GAP_DATA_ROOT = root)
  manifest <- file.path(root, "inputs.csv")
  writeLines(paste(names(schema_manifest), collapse = ","), manifest)
  writeLines("a,b\n1,2", file.path(root, "x.csv"))

  row <- manifest_add("x.csv", "x", kind = "occurrence", source = "test", path = manifest)
  expect_equal(nchar(row$sha256), 64)
  expect_equal(manifest_verify(path = manifest)$status, "ok")
  expect_error(manifest_add("x.csv", "x", "occurrence", "test", path = manifest), "already")
  expect_equal(input_path("x", manifest), file.path(root, "x.csv"))

  writeLines("a,b\n1,3", file.path(root, "x.csv"))
  expect_equal(manifest_verify(path = manifest)$status, "changed")
  expect_error(input_path("x", manifest), "changed")
})
