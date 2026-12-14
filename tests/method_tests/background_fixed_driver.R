# Runs the old pipeline's driver (cwr_wildgrapes, run_round2_20260916.R) with
# generateModelData() replaced by background_fixed_override.R. The driver is
# read as it stands and the override is sourced straight after global.R has
# loaded the pipeline's functions; nothing in the old repo is changed.
#
# From the cwr_wildgrapes root, with the run parameters preset as for the
# driver itself and BACKGROUND_FIXED_DIR pointing at this folder:
#   Rscript -e 'runVersion <- "run12022026_exp_bgSeed"; speciesToRun <- "Vitis shuttleworthii";
#               overwrite <- TRUE; checkTaxonomy <- FALSE; backgroundMode <- "seeded";
#               source(file.path(Sys.getenv("BACKGROUND_FIXED_DIR"), "background_fixed_driver.R"))'
local({
  override <- file.path(Sys.getenv("BACKGROUND_FIXED_DIR"), "background_fixed_override.R")
  stopifnot(file.exists(override), file.exists("run_round2_20260916.R"))
  driver <- readLines("run_round2_20260916.R")
  at <- grep('^source\\("global.R"\\)', driver)
  stopifnot(length(at) == 1)
  driver <- append(driver, sprintf('source("%s")', override), after = at)
  source(exprs = parse(text = driver, keep.source = FALSE), local = globalenv())
})
