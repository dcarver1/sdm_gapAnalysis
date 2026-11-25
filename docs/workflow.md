# Workflow

How the steps fit together, what each one reads and writes, and where people
make decisions. The diagrams are Mermaid: they render on GitHub and in
RStudio's and VS Code's Markdown previews.

For why things are the way they are, see `decisions.md`.

## The whole workflow

Rounded boxes are files; rectangles are steps; the stadium shapes are the
places a person decides something.

```mermaid
flowchart TD
  subgraph A["1. Acquisition: run by hand, when you choose to refresh data"]
    fetch["fetch_gbif, fetch_genesys<br/>fetch_wcvp, fetch_countries<br/>fetch_ecoregions, fetch_worldclim<br/>fetch_protected_areas"]
    grin(["GRIN export supplied by hand"])
    inputs("data/inputs/<br/>one file per download")
    manifest("manifest/inputs.csv<br/>checksum, version, DOI, query")
    fetch --> inputs
    grin --> inputs
    inputs --- manifest
  end

  subgraph B["2. Taxonomy"]
    draft["reference_draft<br/>every name in the genus from the checklist"]
    overrides(["projects/NAME/overrides.csv<br/>manual name decisions"])
    index["build_taxonomy_index<br/>name to concept index"]
    draft --> index
    overrides --> index
  end

  subgraph C["3. Preprocessing: one occurrence table"]
    ingest["ingest_gbif, ingest_genesys, ingest_grin<br/>combine_sources: one schema, parsed names"]
    match["match_taxonomy<br/>record to concept"]
    curate["apply_curation<br/>curator decisions become flags"]
    flags["flag_record_status<br/>flag_coordinates (CoordinateCleaner)<br/>flag_duplicates"]
    fate["assign_fate<br/>one fate per record, nothing dropped"]
    occ("data/occurrence/NAME/VERSION/<br/>occurrence.csv + reports")
    ingest --> match --> curate --> flags --> fate --> occ
  end

  subgraph D["4. Curator review"]
    app["apps/curation<br/>map of one taxon's points"]
    curation(["projects/NAME/curation.csv<br/>remove, restore, reassign"])
    reviewed(["projects/NAME/reviewed.csv<br/>sign-off"])
    app --> curation
    app --> reviewed
  end

  subgraph E["5. Per-taxon run: once per modelled concept"]
    sets["record_sets, run_fates<br/>counted records and model points"]
    area["natural_area<br/>ecoregions holding points"]
    vars["background_points, model_data<br/>select_variables"]
    fit["fit_sdm<br/>k-fold maxnet"]
    proj["project_sdm, assess_validity<br/>distribution map, 1 or NA"]
    buffer["buffer_distribution<br/>fewer than 8 points"]
    gap["gap_scores<br/>GapAnalysis: SRS, GRS, ERS, FCS"]
    sets --> area --> vars --> fit --> proj --> gap
    area --> buffer --> gap
  end

  subgraph F["6. Run outputs"]
    run("data/runs/RUN_ID/<br/>metrics.csv, record_fates.csv<br/>run.yml, provenance.yml")
    taxa("taxa/CONCEPT/<br/>maps, evaluation, report.html")
  end

  config(["config/RUN.yml<br/>run settings"])
  project(["projects/NAME/project.yml<br/>sources, region, layers, scope"])

  manifest --> draft
  inputs --> ingest
  index --> match
  occ --> app
  curation --> curate
  reviewed --> curate
  occ --> sets
  index --> sets
  inputs --> area
  inputs --> vars
  inputs --> gap
  gap --> run
  gap --> taxa
  config -.-> match
  config -.-> flags
  config -.-> sets
  config -.-> fit
  project -.-> fetch
  project -.-> draft
  project -.-> ingest
```

## What each stage does

### 1. Acquisition

Run deliberately, outside the pipeline. Every download lands in `data/inputs/`
and gets a row in `manifest/inputs.csv`. The pipeline refuses to run if a
registered file is missing or its checksum has changed.

| Step | Source | Scope | Identity |
|---|---|---|---|
| `fetch_gbif(project)` | GBIF download API | the project's taxa | DOI |
| `fetch_genesys(project)` | Genesys API | the project's taxa | date + checksum |
| `manifest_add()` | GRIN export | supplied by hand | date + checksum |
| `fetch_wcvp()` | Kew's World Checklist | global | release date |
| `fetch_countries()` | Natural Earth | global | version |
| `fetch_ecoregions()` | RESOLVE Ecoregions 2017 | global | version |
| `fetch_worldclim(project)` | WorldClim 2.1 | the project's region | version + extent |
| `fetch_protected_areas(project)` | WDPA web service | the project's region | retrieval date |

After a fetch, put the new `input_id` in the project's `project.yml`. That edit
is what makes the pipeline use the new data.

### 2. Taxonomy

| Step | Reads | Produces |
|---|---|---|
| `reference_draft()` | the checklist copy | every name in the genus, each pointing at its accepted name |
| `build_taxonomy_index()` | the draft, `overrides.csv` | the index: name to concept, with what each override changed |
| `expected_range()` | the checklist, or the project's `expected_range.csv` | the regions each taxon is expected in (informational) |

### 3. Preprocessing

One table, one row per source record, none removed.

| Step | Adds |
|---|---|
| `ingest_*`, `combine_sources()` | the standard columns; `parsed_name`, `authorship`, `name_qualifier` |
| `match_taxonomy()` | `concept_id`, `match_type`; flags for unresolved, excluded, hybrid and uncertain names |
| `apply_curation()` | curator flags; `review_status` |
| `flag_record_status()` | `absent_record`, `fossil`, `not_wild` |
| `flag_coordinates()` | `no_coordinates`, the CoordinateCleaner flags, `coord_country_iso3`; advisory outlier and uncertainty flags |
| `flag_duplicates()` | `duplicate_group`, `duplicate` |
| `assign_fate()` | `fate`: the first excluding flag, or `kept` |

Written beside the table: `fate_summary`, `flag_summary`, `record_counts`,
`unmatched_names`, `concepts_without_records`, `review_summary`,
`expected_range`, `taxonomy_index`, the override and curation reports, and
`provenance.yml`.

### 4. Curator review

The app reads the occurrence table and appends to two files in the project
folder. It never edits the table. The next pipeline run applies the decisions.

### 5. Per-taxon run

Which records are used for what:

```mermaid
flowchart LR
  all["all records<br/>assigned to the concept"]
  counted["counted<br/>wild records of the taxon"]
  spatial["usable coordinates<br/>fate is kept"]
  points["model points<br/>inside the project region"]
  out1["not counted:<br/>curator_removed, not_wild, duplicate,<br/>fossil, absent, hybrid, uncertain name"]
  out2["counted only:<br/>no coordinates, or a failed<br/>coordinate test"]
  out3["outside the region<br/>or thinned"]
  all --> counted --> spatial --> points
  all --> out1
  counted --> out2
  spatial --> out3
  counted ==> srs["SRS ex situ"]
  points ==> model["model, distribution,<br/>all other scores"]
```

| Step | Reads | Produces |
|---|---|---|
| `natural_area()` | model points, ecoregions | the ecoregions holding at least one point |
| `background_points()`, `model_data()` | natural area, predictors | presence rows, and background rows drawn from the area's grid cells, with predictor values |
| `select_variables()` | model data | ranked predictors, correlated ones dropped |
| `fit_sdm()` | model data, selected predictors | one maxnet model per fold, with evaluation |
| `project_sdm()` | fold models, predictors | median, mean and SD maps; the distribution (1 / NA) |
| `assess_validity()` | fold evaluation, SD map | pass or fail, with the reason |
| `buffer_distribution()` | model points | the distribution when there are fewer than 8 points |
| `protected_area_raster()` | WDPA polygons, predictor grid | protected cells (made once per project) |
| `gap_scores()` | counted records, model points, distribution, ecoregions, protected cells | every score, from `GapAnalysis` |
| `write_gap_layers()` | the scores, model points, distribution | `ecoregions.gpkg`, `model_points.csv`: where the gaps are |
| `render_taxon_report()` | the taxon's folder | `report.html` |

### 6. Run outputs

`data/runs/<run_id>/` holds one long `metrics.csv` for all taxa,
`record_fates.csv`, `failures.csv`, the config as used, and `provenance.yml`.
Each taxon has a folder of maps, tables and its report, written whole or not at
all. `compare_runs()` joins two runs' metrics tables.

## Where people decide

Every human decision is a file in git, never an edit to data.

| File | Decides | Who |
|---|---|---|
| `projects/NAME/project.yml` | sources, taxa in scope, record rules, region, which input versions (see `choices.md`) | project lead |
| `projects/NAME/overrides.csv` | how a name maps to a concept | taxonomist |
| `projects/NAME/curation.csv` | remove, restore or reassign a record | curator, through the app |
| `projects/NAME/reviewed.csv` | which records have been looked at (not in git) | curator, through the app |
| `projects/NAME/expected_range.csv` | where a taxon is expected (optional; informational) | taxonomist |
| `config/RUN.yml` | method settings for a run | analyst |

## What reruns when something changes

The pipeline (`targets`) reruns only what depends on the change.

| You change | Reruns |
|---|---|
| A new GBIF download registered in `project.yml` | ingest, matching, flags, the table, every taxon |
| A row in `overrides.csv` | the index, matching, flags, the table, every taxon |
| A decision in `curation.csv` | curation, flags, the table, every taxon |
| A sign-off in `reviewed.csv` | the table's `review_status` and reports; every taxon |
| A model setting in the run config | every taxon; the table is untouched |
| The report template | the reports only; no model is refitted |
| Code in one function | the steps that call it, and everything after them |

Curator work is never asked for twice: decisions and sign-offs are applied
first on every rebuild, and only records that are new, or have moved to a
different taxon, come back as `unreviewed`.

Every taxon reruns when the occurrence table changes at all, even if that
taxon's records did not change. Narrowing that to the affected taxa is a
planned refinement for genus-scale runs.

## Commands

```r
for (f in list.files("R", full.names = TRUE)) source(f)

run_pipeline("config/test_californica.yml", "occurrence_file")   # preprocessing only
run_pipeline("config/test_californica.yml")                      # table, models, scores, reports
```

```sh
# curator review
Rscript -e 'shiny::runApp("apps/curation", launch.browser = TRUE)'
```

Each run config has its own pipeline store, `_targets_<run_id>/`. Taxa are
modelled several at a time (`compute.taxon_workers` in the run config).
