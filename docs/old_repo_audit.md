# Audit of the old repository

Written 2026-11-25 from a read of `cwr_wildgrapes` as it stood that day
(commit `6adaec9`): `global.R`, the driver `run_round2_20260916.R`, and the
53 files under `R2/`. Read only; nothing there was changed or run.

How it was read: every `.R` file in full except the plotting bodies of
`compileConservationData.R`, `grabData_majorEdit.R`,
`generateCountyMapSummaryTable.R` and `optimalProtectedAreas.R`, which were
read for their logic and searched for hard-coded values; the six `.Rmd`
report templates were searched, not read line by line. `preprocessing/` and
`utilities/` are outside this audit.

Three branches were also run through this repo to check the reading: two
buffer-method taxa and one taxon without coordinates
(`data/runs/regression_published_small`).

## 1. The workflow as it runs

`global.R` is sourced first, then the driver loops over taxa.

### Set-up (`global.R`)

| Step | Reads | Produces |
|---|---|---|
| Load 27 packages with `pacman` | | `raster` and `dismo` are needed although the spatial work is `terra` |
| `set.seed(1234)`, `bufferDist <- 50000` | | globals |
| `sourceFiles()` | every `.R` under `R2/`, alphabetically | all functions as globals; a later file silently replaces an earlier one of the same name |
| States and provinces | `rnaturalearth::ne_states()` for Mexico, Canada, United States | `naStates`, from whatever package version is installed |
| Predictors | `bioVar_1km.RDS` (a wrapped `terra` object pointing at `bioVar_1km.tif`, 18.6 GB, global, 25 layers) | `bioVars`, `templateRast` |
| Ecoregions | `tnc_terr_ecoregions.gpkg` | `ecoregions` (`sf`) |
| Protected areas | `wdpa_1km_all_.tif` (WDPA March 2023, already a raster) | `protectedAreas` |
| State lists | `data/source_data/FNA_stateClassification.csv` | `fnaData` |

### Per taxon (driver, section 6)

Every step is wrapped in `write_CSV()`, `write_GPKG()`, `write_Rast()` or
`write_RDS()`: if the file exists and `overwrite` is false, the file is read
and the step is skipped.

| # | Step | Function | Reads | Writes (`data/Vitis/<taxon>/<run>/`) |
|---|---|---|---|---|
| 1 | Records of the taxon | `taxonRecords()` | the model-data file | |
| 2 | Fingerprint of those records | `taxonFingerprint()` | | `occurances/inputFingerprint.csv` (at the end) |
| 3 | Counts | `generateCounts()` | records | `occurances/counts.csv` |
| 4 | SRS ex situ | `srs_exsitu()` | counts | `gap_analysis/srs_ex.csv` |
| 5 | Points | `createSF_Objects()`, `removeDuplicates()` | records | `occurances/spatialData.gpkg` |
| 6 | State filter | `applyFNA()` | points, `fnaData`, `naStates` | the same file, overwritten |
| 7 | **No points left**: scores from SRS alone, a short report, next taxon | `fcs_exsitu(noModel = TRUE)` and others | counts | `fcs_ex.csv`, `fcs_in.csv`, `fcs_combined.csv`; report |
| 8 | Natural area | `nat_area_shp()` | points, ecoregions | `results/naturalArea.gpkg` |
| 9 | Background and predictor values | `numberBackground()`, `generateModelData()` | natural area, predictors | `occurances/allmodelData.csv` |
| 10 | **8 or more points**: germplasm buffers | `create_buffers()` | G points, natural area | `results/ga50.tif` |
| 11 | Drop repeated background rows | in the driver | | `occurances/modelDataSummary.csv` |
| 12 | Variable selection | `varaibleSelection()` | model data | `variableSelectionData.RDS`, `topVariablesData.csv` |
| 13 | Predictors cut to the natural area | `cropRasters()` | | `results/croppedRasters.tif` |
| 14 | Maxnet, k folds | `runMaxnet()` | | `results/sdm_results.RDS` (100 to 230 MB per taxon) |
| 15 | Mean, median, SD of the folds | `rasterResults()` | | `mean.tif`, `median.tif`, `stdev.tif`, `modeledRasters.RDS` |
| 16 | Validity | `calc_sdm_metrics()` | SD raster, fold AUCs | `results/aucMetrics.csv` |
| 17 | Evaluation table | `evaluateTable()` | | `results/evaluationTable.csv` |
| 18 | Distribution | `generateThresholdModel()` | median, mean fold threshold | `results/prj_threshold.tif` (1 / 0) |
| 19 | Buffers within the distribution | `cropG_Buffer()` | | `results/ga50_masked.tif` |
| 20 | Scores | the nine functions of `R2/gapAnalysis/` | points, distribution, natural area, protected areas | eleven files in `gap_analysis/` |
| 21 | Report data and report | `grabData()`, `singleSpeciesSummary_1k_editsSGCK.Rmd` | everything above | `<taxon>_Summary.RDS` (45 MB), an HTML file |
| 22 | **Fewer than 8 points, or an invalid model when `bufferOnInvalidModel` is on**: 50 km buffer round every point, within the natural area, then steps 20 and 21 with the buffer report | in the driver | | the same files |
| 23 | Timing | `writeTiming()` | | `results/timing.csv`, `data/Vitis/timing_<run>.csv` |

### After the loop (switched off in the driver by two flags)

| Step | Function | Produces |
|---|---|---|
| Richness maps: distributions, germplasm buffers, ERS gaps | `generateRunSummaries()`, `speciesRichnessMap.R` | five rasters and their taxon lists |
| Taxa per protected area, by points and by distribution | `richnessPerProtectedArea.R` | tables |
| Run summary document | `compileConservationData()`, `runSummary_editsSGCK.Rmd` | HTML |
| Predictor box plots per taxon | `boxplotSummaries_editsSGCK.Rmd` | HTML |
| Summary table | `summaryTable()` | CSV in the layout of the paper's table |

### Across runs (by hand, outside the driver)

| Step | Function | Purpose |
|---|---|---|
| Which taxa need a rerun | `taxaNeedingRerun()`, `rerunGroups()` | compares record fingerprints and newly added state lists |
| One table from several runs | `aggregateRuns()` | each taxon's row from the run named for it in `taxonomyUpdateStatus` |
| One run folder from several runs | `buildAggregateRun()` | copies taxon folders so the run-level summaries can read one run |
| Smallest set of protected areas covering every taxon | `calculate_optimal_protected_areas()` | greedy selection, 20 seeds |

## 2. Where Vitis or a taxon is hard-coded

### In the method (changes results)

| Where | What |
|---|---|
| `taxonRecords.R` 19 to 21 | *V. cinerea* and *V. aestivalis* pool the records of their named varieties |
| `taxonRecords.R` 29 to 33 | one *V. shuttleworthii* record dropped by its longitude (-80.001483) |
| `fnaFilter.R` 48; `global.R` | the state filter is enforced in USA, MEX and CAN only, with states of those three countries |
| `fnaFilter.R` 28 to 29 | every taxon: points must lie west of 0 and south of 70 degrees |
| `data/source_data/FNA_stateClassification.csv` | the state lists themselves, edited by hand as the revision proceeds |
| `ers_exsitu.R`, `ers_insitu.R`, `data_processing_functions.R` 95 to 98 | the TNC ecoregion id column `ECO_ID_U` |
| `aggregateRuns.R` 39 to 88 | `taxonomyUpdateStatus`: every taxon listed by name against the run its result comes from |
| `compileConservationData.R` 57 to 93; `runSummary_editsSGCK.Rmd` 67 to 100; `summaryDocForNoRecords.Rmd` 84, 103 | hand-written score rows for *V. rufotomentosa* and *V. novogranatensis* |
| `aggregateRuns.R` 126 to 136 | an "unchanged" taxon's row is replaced by the published table where the run folder differs from it |

### In paths, names and reports (does not change scores)

| Where | What |
|---|---|
| driver; `definePaths.R` 94; `summaryTable.R` 8; `richnessPerProtectedArea.R` 159; `aggregateRuns.R`; `buildAggregateRun.R`; `optimalProtectedAreas.R` 53 | the folder `data/Vitis` |
| `gatherAUCMetrics.R` 12, 38; defaults in three other functions | the run name `run08282025_1k` |
| driver | `genus = "Vitis"`; the taxon sheet `data/New World Vitis.csv` and its column names |
| `runSummary_editsSGCK.Rmd` 265, 349 | writes two rasters to an absolute path under `~/trueNAS/work/cwr_wildgrapes` |
| `runSummary_editsSGCK.Rmd` 61 | a branch for `genus == "Daucus"` |
| both species report templates 91; `grabData_majorEdit.R` 44 | one *V. bloodworthiana* point (longitude -100) is hidden in the report. It is still a model point |
| both species report templates 176 to 192 | *V. riparia*, *V. rotundifolia* and *V. tiliifolia* named for special map handling |
| `boxplotSummaries_editsSGCK.Rmd` 28 to 37 | the pooled varieties again |
| `variableNames_072025.csv`, `grabData.R` 98, `generateBoxPlots.R` 22 | a column called `vitisModelNames` |
| `generateCountyMapSummaryTable.R` | US counties, "Total Vitis Species", `vitisSummarizedByCounty.csv` |

## 3. Dead code, duplicated logic and manual steps

### Behaviour that is not what the code appears to do

| Where | What |
|---|---|
| `generateModelData.R` 20 to 40 | reference points are thinned to 5 km when a taxon has more than 50, and the result is then discarded: the next statement rebuilds the points from the unthinned set. Thinning has never applied |
| `additionalAUCMeasures.R` | ASD15 is a proportion compared with 10, so that condition cannot fail (decision 32) |
| `runMaxnet.R` 234 | the threshold is one candidate drawn at random |
| `runMaxnet.R` 375 | a failed fit is retried up to ten times, silently, with new folds |
| `runMaxnet.R` 385 to 393 | on error the function returns `NA`; the driver tests `is.null()`, so the next step would stop the whole loop |
| `runMaxnet.R` 181, 245, 359 | training predictions use `terra::predict`, test predictions and projections `raster::predict` |
| driver, buffer branch | the buffer distribution includes cells that have no climate value (106 sea cells of 4,353 for *V. rubriflora*) |
| `exportFeatures.R` | a step is skipped when its file exists, whatever has changed upstream. The fingerprint was added later to detect one such case, changed records |
| `grabData.R` and `grabData_majorEdit.R` | both define `grabData()`. Which one runs depends on the sort order of the session's locale; on this machine (`en_US.UTF-8`) `grabData.R` is sourced last and wins |
| species reports | the hidden *V. bloodworthiana* point (above) |
| `nat_area_shp()` | turns off spherical geometry for the whole session |
| `evaluateTable.R` 8 to 9 | refers to a variable `species` that does not exist there |

### Never called from the driver

| File or function | Note |
|---|---|
| `primaryWorkflow.R` | an earlier driver as one function: calls `subsetSpecies()` (commented out) and a report template that no longer exists; models from 5 points, not 8 |
| `exporting/exportFunctions.R` `writeData()` | superseded by the `write_*` helpers; its arguments would fail |
| `prepPrimaryRasterData.R` `prepRasterData()` | superseded by `global.R` |
| `assignPriority.R` | ranks G, other and iNaturalist records; unused |
| `data_processing_functions.R` `countryCheck()` | empty body |
| `dataSourcesSummary.R`, `gatherAUCMetrics.R` | one-off summaries; the second is tied to the 2025 run |
| `generateBoxPlots.R` `generateBoxPlot_export()` | builds a list and returns nothing |
| `speciesRichnessMap.R` `replaceNAN()` | unused |
| `richnessPerProtectedArea.R` `protectedAreaRichness()`, `areaPerSpecies()`, `intersectTest()` | the first builds a table and returns nothing |
| `generateCountyMapSummaryTable.R` | excluded from sourcing because it errors |
| `helperFunctions.R` | options for a `furrr/` folder and a `renderCountySummaries.R` that do not exist |
| `organizationsOfFunctions.Rmd` | a list of functions, out of date |

### Duplicated logic

| What | Where |
|---|---|
| The SDM branch and the buffer branch each call the nine scoring functions and `grabData()` | driver, twice, about 150 lines each |
| The two species report templates | 1,446 and 1,275 lines, largely the same |
| The scoring functions | `R2/gapAnalysis/` duplicates `GapAnalysis` |
| The priority-class thresholds (25, 50, 75) | `fcs_exsitu.R`, `fcs_insitu.R`, three times in `fcs_combined.R` |
| The same plot built three times | `compileConservationData.R`, about 600 of its 730 lines |
| Rows for the two taxa without scores | three files (section 2) |
| The definitions text | `definitions.Rmd` says it is the one place to edit; five templates carry their own copy |
| `sigfig()`, `grabData()` | two files each |
| `removeDuplicates()` | applied twice in a row to the same points |

### Manual steps

| Step | How it is done now |
|---|---|
| Choosing the run | `runVersion`, `overwrite`, `speciesToRun` and `bufferOnInvalidModel` are set before sourcing the driver |
| Run-level summaries | two flags in the driver are edited to `TRUE` |
| Which run a taxon's result comes from | the lists in `aggregateRuns.R` are edited by hand after each rerun |
| State lists | rows added to the CSV by hand; a rerun is then triggered by `rerunGroups()` |
| Taxon list | a Google sheet, synced to `data/New World Vitis.csv`; the driver only warns when they differ |
| States layer | downloaded by `rnaturalearth` at each session, not pinned |
| Removing single records | conditions on a longitude, in three places |
| Two taxa without scores | rows typed into three files |
| Publication tables | the published table overrides the run folder for "unchanged" taxa |

## 4. Behaviour that differs from GapAnalysis 2.1.0

"Upstream" means a proposal in `docs/gapanalysis_candidates.md` (entry
number given); nothing is implemented here. "Setting" means a choice in
this repo outside the scoring code. These are my recommendations, for your
decision.

| # | Old behaviour | GapAnalysis 2.1.0 | Measured | Recommendation | Reason |
|---|---|---|---|---|---|
| 1 | ERS counts only the ecoregions holding a point (the natural area) | counts every ecoregion with a distribution cell, unless `limitByPoints = TRUE` | nesbittiana ERSex 75 against 45.5; biformis class HP against UP | **keep here as a setting** (`gap.limit_by_points`, exists); upstream only the default and an area-based guard (entry 1) | the option is already released; what remains is which default is right |
| 2 | No point in the distribution: SRSin is `NaN`, then counted as 0 | stops with an error | not met by the baseline taxa | **move upstream** (entry 2; already in the unreleased 2.1.1); until then the setting `gap.srs_in_without_points` | it is a bug in the package, and the repo's own default (`exclude`) is a third behaviour that should go once the release exists |
| 3 | A missing component still divides by 3 | mean of the components present | not met by the baseline taxa | **drop**, once entries 2 and 8 are released | with SRSin returning 0 and `noModel` for unmodelled taxa, no component is ever missing, so the rule has nothing left to do |
| 4 | No usable coordinates: FCSex = SRSex / 3, in situ scores 0 | no path; FCSex would equal SRSex | rufotomentosa in the published run: 33.3 against 100 | **move upstream** (entry 8; already in the unreleased 2.1.1) | a scoring rule, so it belongs in the package; this repo writes SRSex only until then |
| 5 | Fewer than 8 points: the distribution is a 50 km buffer round every point, within the natural area | no such function; scores any raster it is given | jaegeriana FCSin 67.17 against 67.04 here; rubriflora 71.00 against 70.81 | **keep here as a setting** (`model.min_points`, `model.buffer_km`, exist) | it is how a distribution is made, not how it is scored; the package is right to take the raster as given |
| 6 | Invalid model: the same buffer (since October) | not applicable | none in the baseline | **keep here as a setting** (`model.validity.on_fail`, exists) | as 5 |
| 7 | Areas as sums of exact cell areas | `GRSex` the same; `GRSin` uses `terra::expanse` | equal to 1e-12 | **drop** from the list of differences | there is none in 2.1.0. Only the rounding of reported areas remains (entry 4) |
| 8 | Germplasm buffers rasterised on the natural-area grid, then cut to the distribution | rasterised on the distribution | equal for the four taxa | **drop** | no difference in result |
| 9 | Protected areas resampled to the distribution grid before use | assumes the same grid | equal | **keep here**: this repo checks the grid when the layer is registered | an input check, not scoring |
| 10 | One cell makes an ecoregion count as protected or conserved | the same | × champinii ERSin 66.7 or 100 | **move upstream** as an option (entry 7) | not a difference between the two, but the weakness is in the score's definition |
| 11 | SRS ex situ counts every record, with or without coordinates | the same | equal | nothing to do | |
| 12 | Final-score classes at 25, 50 and 75 | the same | equal | nothing to do | |

The buffer method in row 5 differs slightly between the old code and this
repo, both outside GapAnalysis: this repo's buffer keeps the natural area's
edge cells (335 extra cells of 13,009 for jaegeriana) and leaves out cells
without climate values (106 for rubriflora), where the old code did the
reverse. Final classes are the same.

## 5. What the old code handles that this repo does not

| # | Gap | Old code | Here | Note |
|---|---|---|---|---|
| 1 | Final scores for a taxon with records but no usable coordinates | scores from SRS, and a short report | SRSex only, no final scores | waits on GapAnalysis `noModel` (section 4, row 4) |
| 2 | A listed range per taxon that limits model points | `applyFNA()` and the state lists | only through the legacy import; `expected_range.csv` exists and nothing acts on it | already under Open: naturalised records outside the native range |
| 3 | One point per coordinate pair | `removeDuplicates()` | only through the legacy import | overlaps pending method change 2 (one presence per cell) |
| 4 | Run-level products: richness maps of distributions, germplasm buffers and ERS gaps | `generateRunSummaries()` | none | the per-run report is already listed as not built |
| 5 | Taxa per protected area, by points and by distribution | `richnessPerProtectedArea.R` | none | needs protected-area polygons with ids; the regression layer is a raster |
| 6 | Smallest set of protected areas covering every taxon | `optimalProtectedAreas.R` | none | |
| 7 | Run summary document and the all-taxa score figure | `runSummary_editsSGCK.Rmd` | none | |
| 8 | Predictor box plots across taxa | `boxplotSummaries_editsSGCK.Rmd` | none | |
| 9 | Summary table in the paper's layout | `summaryTable()` | `metrics.csv`, long | a reshaping step |
| 10 | Per-taxon gap rasters (`ers_ex_gaps.tif`, `ers_in_gaps.tif`) | written by the ERS functions | `ecoregions.gpkg` with gap flags; a raster only for GRS ex situ | probably enough; say if the rasters are wanted |
| 11 | A species assessed through its varieties is left out of genus-level sums | `genusLevelTaxa()` | none (no genus-level products yet) | carry the rule over with gap 4 |
| 12 | A concept with zero records still gets a row | driver, from the taxon sheet | yes for a built index; the legacy index lists only taxa that have records | affects *V. cinerea* var. *tomentosa* in a 40-taxon legacy run |
| 13 | Same-coordinate removal after pooling varieties | driver | the legacy import removes within each taxon before roll-up | to settle before the 40-taxon run |
| 14 | Readable predictor names in reports | `variableNames_072025.csv` | not checked | |
| 15 | Step timings and peak memory per taxon | `writeTiming()` | seconds per taxon | |
| 16 | Large distributions coarsened for the report maps | `grabData()` | not checked; the taxon report has not been viewed at 1 km | |
| 17 | Sources beyond GBIF, Genesys and GRIN (WIEWS, UC Davis, botanic garden survey, publications) | `preprocessing/` | out of scope by decision 7 | 1,365 of 112,988 records in the old file |
| 18 | County-level maps and tables for the United States | `generateCountyMapSummaryTable.R` | none | United States only; excluded from sourcing in the old repo |
| 19 | Null-model AUC | `runMaxnet()` | dropped by decision 32 | |

Things the old code does that this repo already covers differently, so they
are not gaps: rerun detection by fingerprint (here the pipeline reruns a
taxon when its records, layers, settings or code change), combining runs
(`compare_runs()`, one run per config), the validity gate, pooling of
varieties (`taxonomy.rollup`), and single-record removals (the curation
log).
