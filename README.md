# sdmGapAnalysis

Reproducible species distribution modelling and conservation gap analysis for
crop wild relatives. Genus-agnostic; *Vitis* is the first project.

A repository of sourced functions, not a package: start a new modelling
project by adding a folder under `projects/`.

**Status.** Acquisition and preprocessing work end to end on the test
project `projects/vitis_californica`: fetch, ingest, taxonomy index (WCVP),
name matching, quality flags (coordinate tests from `CoordinateCleaner`),
de-duplication, versioned occurrence table.
The per-taxon modelling and gap-analysis stage, and the World Flora Online
reference, are documented stubs (`not_implemented()`).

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
  fetch_gbif.R fetch_genesys.R fetch_reference.R   download -> file + manifest row
  ingest.R            one adapter per source (GBIF, Genesys, GRIN) -> standard schema
  names.R             one name parser for sources, checklists and overrides
  reference.R         WCVP, WFO or a supplied file -> draft index
  taxonomy_index.R    draft + overrides -> index; validation
  taxonomy_match.R    records -> matched / unmatched names / concepts without records
  taxonomy_compare.R  WCVP vs WFO disagreement report
  curation.R          curator decision log and how it is applied
  curation_app.R      Shiny map for reviewing a taxon's points
  qc.R                coordinate checks and de-duplication (flags, never drops)
  extent.R            study extent, variety roll-up, thinning (run decisions)
  model.R             natural area, variables, SDM, buffer; terra only
  gap.R               calls GapAnalysis; no scoring code lives here
  metrics.R           long metrics table, record sets per metric, run comparison
  run_io.R            atomic run folders
_targets.R            wiring only
config/               default.yml (new defaults), published.yml (regression)
apps/curation/        launcher for the curation app
projects/vitis/       project.yml, overrides.csv, curation.csv (reviewed.csv is git-ignored)
projects/vitis_californica/   single-species test project
manifest/inputs.csv   one row per input file
tests/                run_tests.R; testthat/ unit tests and regression fixtures
docs/decisions.md     design decisions and open questions
```

## Use

Data lives in `data/` (git-ignored) unless `SDM_GAP_DATA_ROOT` points
elsewhere. `GBIF_USER`, `GBIF_PWD` and `GBIF_EMAIL` go in `~/.Renviron`.

Acquisition, run deliberately:

```r
for (f in list.files("R", full.names = TRUE)) source(f)
project <- read_project("vitis_californica")
fetch_gbif(project)      # requests a GBIF download, records key + DOI
fetch_genesys(project)   # needs a Genesys login; see R/fetch_genesys.R
fetch_wcvp()             # current Kew checklist
fetch_countries()        # Natural Earth boundaries for the coordinate checks
fetch_ecoregions()       # TNC ecoregions, the layer GapAnalysis uses
manifest_verify()        # every input present and unchanged
```

Each fetch prints a manifest row; put its `input_id` in the project's
`project.yml`. A GRIN export is registered by hand with `manifest_add()`.

Preprocessing:

```sh
SDM_GAP_RUN=config/test_californica.yml Rscript -e 'targets::tar_make(occurrence_file)'
```

writes `data/occurrence/<project>/<version>/`:

| File | Content |
|---|---|
| `occurrence.csv` | every source record, with concept, flags and fate |
| `fate_summary.csv` | record counts by source, type and fate |
| `record_counts.csv` | per taxon: all records, G and H, and those with usable coordinates |
| `taxonomy_index.csv` | the name-to-concept index the table was built with |
| `native_range_draft.csv` | regions the Kew checklist records each taxon in; a draft, not applied |
| `unmatched_names.csv` | names the index did not capture, with nearest candidates |
| `concepts_without_records.csv` | modelled concepts with no usable records |
| `flag_summary.csv` | counts of every flag, advisory included |
| `overrides_applied.csv`, `overrides_stale.csv` | what each taxonomy decision changed |
| `curation_applied.csv`, `curation_stale.csv` | curator decisions in force, and those matching no record |
| `provenance.yml` | inputs with checksums, code commit |

To resolve a name, add a row to the project's `overrides.csv` (actions:
`add`, `reassign`, `exclude`, `set_parent`, `set_model`) and rerun.

## Curator review

```sh
Rscript -e 'shiny::runApp("apps/curation", launch.browser = TRUE)'
```

(or open `apps/curation/app.R` in RStudio and press "Run App"). Choose a
project, an occurrence table and a taxon. Click points, or draw a polygon or
rectangle, to select them; then remove, restore or reassign them, giving your
name and a reason. Decisions are appended to `projects/<name>/curation.csv`;
rerun the preprocessing command to apply them. A removed record gets the fate
`curator_removed`; a restored one is kept despite the automated checks.

When a taxon's points look right, press "Mark shown points as reviewed".
That sign-off is stored in `projects/<name>/reviewed.csv`. After new data or
a taxonomy change, tick "Only points not yet reviewed" to see just the
records that are new or have moved to this taxon; earlier decisions and
sign-offs are reapplied automatically. `review_summary.csv` shows progress.

Tests: `Rscript tests/run_tests.R`
