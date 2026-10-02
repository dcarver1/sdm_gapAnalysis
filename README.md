# sdmGapAnalysis

Reproducible species distribution modelling and conservation gap analysis for
crop wild relatives. Genus-agnostic; *Vitis* is the first project.

A repository of sourced functions, not a package: start a new modelling
project by adding a folder under `projects/`.

**Status.** Implemented: schemas, input manifest, project config, GBIF and
Genesys fetch. Everything else is a documented stub (`not_implemented()`).
Test project: `projects/vitis_californica`.

## How the pieces fit

```
acquisition        preprocessing                     per-taxon run
(outside pipeline) (pipeline stage 1)                (pipeline stage 2)

fetch_gbif    ─┐   ingest_*  -> standard schema      extent rule + roll-up
fetch_genesys ─┼─> taxonomy_match -> concept         natural area, background
GRIN file     ─┘   qc flags, de-duplication          variable selection
     │             │                                 maxnet SDM or buffer
     v             v                                 GapAnalysis scores
manifest/     occurrence table (versioned)           long metrics table
inputs.csv    + unmatched names                      runs/<run_id>/
              + concepts without records
```

Four things that change at different rates are kept apart:

| What | Where | Changes when |
|---|---|---|
| Functions | `R/` | the method or code changes |
| Run settings | `config/*.yml` | a run is defined |
| Genus-specific data | `projects/<genus>/` | a genus is added or its taxonomy is edited |
| Inputs and outputs | `$SDM_GAP_DATA_ROOT` (not in git) | data is downloaded or a run completes |

## Layout

```
R/
  schema.R            column specs and fate codes: the contracts everything else obeys
  config.R            read and validate project + run config
  manifest.R          checksummed register of every input file
  fetch_gbif.R  fetch_genesys.R   download -> file + manifest row
  ingest.R            one adapter per source (GBIF, Genesys, GRIN) -> standard schema
  reference.R         WCVP, WFO or a supplied file -> draft index
  taxonomy_index.R    draft + overrides -> index; validation; snapshot
  taxonomy_match.R    records -> matched / unmatched names / concepts without records
  taxonomy_compare.R  WCVP vs WFO disagreement report
  qc.R                coordinate checks and de-duplication (flags, never drops)
  extent.R            study extent, variety roll-up, thinning (run decisions)
  model.R             natural area, variables, SDM, buffer; terra only
  gap.R               calls GapAnalysis; no scoring code lives here
  metrics.R           long metrics table, record sets per metric, run comparison
  run_io.R            atomic run folders
_targets.R            wiring only
config/               default.yml (new defaults), published.yml (regression)
projects/vitis/       project.yml, overrides.csv, taxonomy/ snapshots
projects/vitis_californica/   single-species test project
manifest/inputs.csv   one row per input file
tests/                run_tests.R; testthat/ unit tests and regression fixtures
docs/decisions.md     design decisions and open questions
```

## Use

Data lives in `data/` (git-ignored) unless `SDM_GAP_DATA_ROOT` points
elsewhere. `GBIF_USER`, `GBIF_PWD` and `GBIF_EMAIL` go in `~/.Renviron`.

```r
for (f in list.files("R", full.names = TRUE)) source(f)
project <- read_project("vitis_californica")
fetch_gbif(project)      # requests a GBIF download, records key + DOI
fetch_genesys(project)   # interactive session: opens a browser login
manifest_verify()        # every input present and unchanged

# once implemented
targets::tar_make(occurrence_table)   # preprocessing only
targets::tar_make()                   # full run
```

Tests: `Rscript tests/run_tests.R`
