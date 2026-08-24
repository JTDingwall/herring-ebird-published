# Pacific herring × eBird event study

Bare-bones R code accompanying the manuscript *Coastal bird observations reveal a selective response to Pacific herring spawning*.

The workflow links complete eBird checklists collected in the Strait of Georgia (2005–2025) to recorded Pacific herring spawning events, constructs additive event-time exposures, and fits the reporting and positive-count models described in the manuscript.

## Data are not included

This repository contains code only. It contains no eBird records, observer or checklist identifiers, coordinates, herring records, derived row-level data, fitted objects, results, or figures.

- Request the [eBird Basic Dataset and Sampling Event Data](https://support.ebird.org/en/support/solutions/articles/48000838205-download-ebird-data) from the Cornell Lab of Ornithology. The analysis used the May 2026 release.
- Download the [Pacific Herring Spawn Index Data](https://open.canada.ca/data/en/dataset/d892511c-d851-4f85-a0ec-708bc05d2810) from Fisheries and Oceans Canada.

Use and redistribution of the source data remain subject to their providers' terms. The herring spawn index is a relative index, not absolute biomass. Unrecorded or unsurveyed spawn is not coded as zero.

## Required private inputs

Create `data/private/` locally and place four RDS files there. Column names are part of the reproducibility contract.

`checklists.rds` — one row per complete checklist:

```
checklist_id, checklist_date, latitude, longitude, complete_checklist,
protocol, duration_minutes, effort_distance_km, observer_count,
observer_cluster, location_cluster, minutes_after_sunrise
```

`detections.rds` — one row per reported focal species and checklist:

```
checklist_id, species, count_raw
```

`count_raw` may be a positive integer or `"X"`. An omitted focal species on an eligible complete checklist is treated as not reported. `X` contributes to the reporting outcome but not the positive numeric-count outcome.

`herring_events.rds` — one row per recorded spawn event:

```
event_id, start_date, latitude, longitude, spawn_index
```

`start_date` is required and `spawn_index` may be missing. Additional source fields, including `end_date`, may be retained in the input but are not used to define event day. All current analyses, including the focused distance analysis, anchor day 0 to the first recorded DFO `start_date`. No midpoint, end-date fallback, or inferred biological onset is used.

`species_registry.rds` — exactly the 49 prespecified focal species:

```
species
```

Input preparation from the provider files is intentionally kept separate because the eBird download format and access terms can change. Before running, map the provider columns to this contract without changing checklist membership, focal taxonomy, or count handling.

## Run

The analysis was developed for R 4.5.1. Install the required packages once:

```r
install.packages(c(
  "data.table", "sf", "igraph", "lme4", "lmerTest", "pbkrtest",
  "glmmTMB", "ggplot2"
))
```

Then run from the repository root:

```r
source("run_all.R")
```

Generated files are written under `data/derived/` and `output/`; both directories are ignored by Git.

## Workflow

1. `R/01_build_event_exposures.R` applies checklist eligibility rules, links checklists to all concurrent spawn events, anchors every event-time analysis to the first recorded DFO start date, constructs connected event blocks, and creates the near/reference and distance-band exposures.
2. `R/02_fit_primary_models.R` fits species-level reporting and positive finite-count mixed models and applies Benjamini–Hochberg correction over fixed 49-species outcome families.
3. `R/03_secondary_analyses.R` runs the phase-specific timing, observation-process, pretrend, and zero-truncated negative-binomial diagnostics.
4. `R/04_distance_case_study.R` fits the 13 × 2-km StartDate-anchored distance-band models for Bald Eagle and Glaucous-winged Gull.
5. `R/05_make_figures.R` produces compact manuscript-style summaries from the generated model tables.

The models estimate associations in checklist reporting and reported group size conditional on a positive numeric report. They do not estimate biological absence, absolute abundance, causal effects, or individual movement.

## Citation

Please cite the associated article and the archived repository release. Citation metadata will be updated with the article DOI after publication.

## License

Code is released under the MIT License. The license does not apply to eBird or Government of Canada source data.
