# Run from the repo root: Rscript tests/run_tests.R
for (f in list.files("R", full.names = TRUE)) source(f)
testthat::test_dir("tests/testthat", stop_on_failure = TRUE)
