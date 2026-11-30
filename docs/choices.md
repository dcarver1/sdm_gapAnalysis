# Choices to make for a new project

The workflow separates **method**, which is the same for every project and
lives in code, from **choices**, which depend on the taxa, the data and the
purpose of the analysis. Every choice is a setting in a file, never a value
in code. This page lists them all.

Start a project with:

```r
for (f in list.files("R", full.names = TRUE)) source(f)
create_project("my_project")
```

It copies `projects/_template/project.yml`, where every choice without a safe
universal default is `CHOOSE`. The pipeline refuses to run the project until
none is left.

## In `projects/<name>/project.yml`

These describe the project and its data.

| Setting | What it decides | Vitis value |
|---|---|---|
| `genus`, `family` | the group being analysed | Vitis, Vitaceae |
| `taxonomy.reference` | which checklist defines the names: `wcvp` or `file` (`wfo` not built yet) | wcvp |
| `taxonomy.scope` | which accepted names are modelled; `~` = all in the genus | Vitis californica (test) |
| `sources.*.query` | what is downloaded from GBIF and Genesys | genus or species names |
| `record_rules.gbif_living_specimen_type` | whether GBIF living specimens count as germplasm (G) or reference (H) | G |
| `record_rules.grin_wild_status` | which GRIN improvement statuses are wild; everything else, blank included, is excluded as not wild | [WILD] |
| `record_rules.genesys_not_wild_from_sampstat` | Genesys SAMPSTAT code from which material is not wild (999 and missing are kept) | 300 |
| `record_rules.duplicate_priority` | which source stands for an accession reported by several | [grin, genesys, gbif] |
| `record_rules.duplicate_status_from` | `primary`: that source's wild status decides; `any`: a wild or unknown status in any source keeps the accession | primary |
| `region.extent` | the box climate and protected areas are fetched for; model points must fall inside it | California and Oregon (test) |
| `layers.*` | which version of each layer is used | set after each fetch |

Two more choices are made in the project folder rather than in the file:
- the resolution of the climate layers, when calling `fetch_worldclim(project, res = ...)`;
- whether to supply your own `expected_range.csv` instead of the Kew draft.

## In the run config (`config/<run>.yml`)

These are method settings with defaults in `config/default.yml`. A run file
states only what it changes. The defaults are the published Vitis method
unless noted.

| Setting | What it decides | Default |
|---|---|---|
| `occurrence.fuzzy_threshold` | how close a misspelt name must be to match | 0.9 |
| `occurrence.coordinate_tests` | which CoordinateCleaner tests exclude records | all nine |
| `occurrence.uncertainty_bands_km` | the advisory uncertainty bands | 1, 5, 10, 25 |
| `taxonomy.rollup` | whether varieties' records also count toward their species | false (as GapAnalysis) |
| `taxonomy.only` | concept ids to run, when a run should cover only some taxa | every modelled concept |
| `model.min_points` | fewer model points than this uses the buffer method | 8 |
| `model.buffer_km` | radius of the buffer method | 50 |
| `model.thin.enabled` | thin dense reference points before modelling | false |
| `model.corr_pruning.full` | test every predictor for correlation, not just the top five | false |
| `model.one_per_cell` | keep one presence per predictor cell | false |
| `model.features` | feature classes by number of presences: `published` (lp to 12, then lqph) or `maxent` (l under 10, q from 10, h from 15, p from 80); or the classes themselves, e.g. `lq` | published |
| `model.presences_per_predictor` | cap the predictors at one per this many presences | no cap |
| `model.exclude_predictors` | predictors never offered to selection | none |
| `model.variable_selection.method` | `vsurf`, or `fixed` with the list in `fixed` | vsurf |
| `model.natural_area.min_points` | points an ecoregion needs to join the natural area | 1 |
| `model.background.method` | `uniform`, or `target_group` (weighted by where any taxon of the run was recorded) | uniform |
| `model.threshold` | `fold_mean` (median of folds, mean fold threshold) or `full_model` (one model on all points) | fold_mean |
| `model.tune.enabled` | choose regularisation and feature classes per taxon by spatial-block AUC | false |
| `model.spatial_cv` | also report AUC on spatial blocks | false |
| `model.spatial_blocks.partitions` | how many times the spatial blocks are drawn; the AUC is the mean. The blocks do not depend on the run seed | 5 |
| `model.replicates` | background draws, each with its own folds; the map is the median over all of them | 1 |
| `model.small_models.enabled` | an ensemble of two-predictor models, weighted by held-out skill, in place of one model | false |
| `model.validity.basis` | the AUCs the validity rule reads: `random` folds or `spatial` blocks | random |
| `model.validity.*` | the limits of the validity rule | AUC > 0.7, SD < 0.15, ASD15 <= 10 % |
| `model.validity.on_fail` | what an invalid model does: `flag` it, or use the `buffer` method | flag |
| `compute.taxon_workers` | how many taxa are modelled at once (does not change results) | 6 |
| `compute.tiers` | run taxa in passes by number of points, each with its own worker count (does not change results) | one pass |
| `gap.g_buffer_km` | radius round germplasm sites for GRS and ERS ex situ | 50 |
| `gap.limit_by_points` | restrict ERS to ecoregions holding points | false |
| `gap.srs_in_without_points` | when no point falls in the distribution: leave SRSin out of FCSin (`exclude`) or count it as 0 (`zero`) | exclude |

## Not choices

Kept in code because they are the method: how records are flagged and given
a fate, how names are parsed and matched, the CoordinateCleaner tests
themselves, background sampling, variable selection, the maxnet fit and
threshold rule, and every score, which comes from `GapAnalysis`. Changing one
of those is a change to the method, recorded in `decisions.md`.
