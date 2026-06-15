# GCS2.0 Data Extraction

This folder builds the analytic MIMIC-IV / MIMIC-IV-ED cohort for the
GCS2.0 paper. The pipeline is intentionally read-only: it connects to a
local DuckDB copy of MIMIC, writes derived parquet/CSV/PNG outputs under
the project-level `output/` directory, and proves at the end that the
database file was not mutated during the run. MIMIC source data and
derived patient-level outputs must not be committed or redistributed.

## Reproducing this extraction

You will need:

1. A local DuckDB built from MIMIC-IV + MIMIC-IV-ED, with the table-name
   convention `hosp_*` / `icu_*` / `ed_*`. The exact list of tables touched
   by the pipeline is enumerated in `R/db.R::mimic_table_row_counts()`.
2. R (≥ 4.3) with the packages listed in the chunk headers of each `.qmd`
   (DBI, duckdb, dplyr, tidyr, arrow, lubridate, knitr, zoo, comorbidity,
   icdpicr, digest).
3. Quarto CLI to drive the staged render.

Set the DuckDB path through one environment variable:

```sh
# bash / zsh
export MIMIC_DUCKDB_PATH=/absolute/path/to/mimic.duckdb
```

```powershell
# Windows PowerShell
$env:MIMIC_DUCKDB_PATH = "C:\path\to\mimic.duckdb"
```

For interactive checks the connection helper also accepts
`options(gcs2.mimic_db_path = "...")`. See `.Renviron.example` for the
single required variable.

Render the full pipeline from this directory:

```sh
quarto render
```

`_quarto.yml` enforces the stage order. Each stage writes its own outputs
into `output/data/` and `output/reports/`, and each subsequent stage reads
the parquet outputs of the previous ones — there is no in-memory state
shared between qmd files.

## Stages (read the file headers for the full intent)

Each `.qmd` opens with a `<!-- PURPOSE ... -->` block that describes its
inputs, outputs, and the key reproducibility-relevant design decisions in
plain English. The summary below is just an index.

| Stage | File | What it does |
| ----- | ---- | ------------ |
| 0 | `00_setup.qmd` | DB audit, ICU whitelist verification, itemid drift check, dynamic resolution of pupil + sedation/analgesia itemids → `setup_resolved_itemids.parquet` |
| 1 | `01_cohort.qmd` | Cohort gates G0-G8 → `cohort_ids.parquet`, `attrition.parquet`, `attrition_figure1.parquet` |
| 2 | `02_gcs_exposure_serial.qmd` | Vendor-derived ventilation, serial GCS, untestable classification, Initial GCS → `gcs2_serial.parquet`, `initial_gcs_cohort.parquet` |
| 3 | `03_outcomes_landmark.qmd` | Day 1-14 landmarks (LOCF), ICU discharge GCS, mortality, favorable_day_K series → `gcs2_landmark_daily.parquet`, `outcomes_cohort.parquet`, discharge-GCS timing QC |
| 4 | `04_covariates.qmd` | Charlson, SOFA-no-GCS, ICDPIC-R, presentation physiology, sedation duration (interval union), intubation timing, medications, dementia / seizure proxies, **ICU treatment intensity / process-of-care (SAP §5.7; descriptive ever/never + 3 composites)** → `covariates_cohort.parquet` |
| 5 | `05_assemble.qmd` | Join everything into `gcs2_cohort.parquet`, build `measurement_vulnerability.parquet`, re-filter serial/landmark tables, run the final read-only audit |

## Reusable utilities

The `R/` directory holds the side-effect-free utilities used across
stages. They are unit-testable in isolation and each one has its own
roxygen-style block describing inputs and outputs.

- `R/db.R` — DBI/duckdb connection helpers, read-only audit
  (`mimic_db_audit()`), table row counts (`mimic_table_row_counts()`),
  itemid drift check (`verify_itemid_labels()`).
- `R/codelists.R` — Static lookups: TBI ICD prefixes, polytrauma ICD
  proxies (strict + liberal), penetrating-mechanism E-codes, dementia
  ICDs, seizure ICDs, drug-name regex seeds (anticoagulants split by
  home-oral vs parenteral; antiplatelets split into aspirin / P2Y12;
  sedation / analgesia split by ICU-continuous vs ED Pyxis dispense),
  ICU careunit whitelist with the inclusion / exclusion rationale.
- `R/helpers.R` — Stratification axis recoding (race / age / sex /
  language), window helpers, GCS classifiers (untestable_reason /
  communication_context / neurologic_state), the
  `build_complete_triplet_pool()` helper that produces same-charttime +
  ±30 min synthesized GCS triplets, landmark LOCF, and
  `compute_favorable_at_landmark()`.

## MIMIC vendor code

`reference_sql/mimic-code/` contains the vendored MIMIC concept SQL we use
as a reference for ventilation, oxygen delivery, blood gas, SOFA, and
related concepts. The extraction code ports the relevant logic to the
local flattened DuckDB schema (`icu_*`, `hosp_*`, `ed_*` table prefixes).
The vendor commit hash that codelists were validated against is recorded
at the top of `R/codelists.R`.

Important vendor-aligned choices:

- Ventilation status is derived from MIMIC ventilator-setting and
  oxygen-delivery concepts rather than a single procedure itemid. The
  resulting `derived_ventilation` table is grouped into non-overlapping
  episodes by the vendor's gaps-and-islands logic with a 14-hour gap
  threshold.
- SOFA-respiratory uses arterial PaO2 (`50821`, specimen
  `52033 = 'ART.'`) and the closest preceding FiO2 source (lab `50816`
  if available, otherwise charted `223835` within 4 hours prior),
  following the MIT-LCP `bg.sql` pattern.
- SOFA-no-GCS is a first-24h ICU severity proxy with component-level
  missing flags for the S5 sensitivity series.
- The ventilator-setting / O2-delivery source queries use the same
  pre-intime window as the Initial-GCS pull
  (`intime - 2h .. GREATEST(outtime, intime + 2h)`) so ED-intubated
  patients whose first ICU vent_setting lag-stamps just before official
  intime are still correctly flagged as "already intubated at ICU
  admission". The downstream Stage 4 LEFT JOIN to `_vent` re-enforces
  ICU-stay overlap, so episodes that never touch the ICU stay are still
  excluded.

## Time-window summary

| Stage | Source pull window | Output filter |
| ----- | ------------------ | ------------- |
| 2 GCS chartevents | `intime - 2h .. GREATEST(outtime, intime + 2h)` | `intime..outtime` at gcs2_serial write |
| 2 vent_setting / o2 | same pre-intime window | (internal, no parquet write) |
| 2 inputevents (sedation) | no `charttime` window | starttime..endtime overlap with GCS charttime |
| 3 landmark + chart pool | inherits Stage 2 output | charttime ≤ outtime, ≤ deathtime, < dod-day when deathtime is NA |
| 4 _vent_set / _o2 | `intime - 2h .. GREATEST(outtime, intime + 2h)` | `_vent` overlap predicate at intubation join |
| 4 sedation duration | overlap with `intime..outtime` | gaps-and-islands union before SUM |
| 4 ICU treatment (SAP §5.7) | procedures / hcpcs / rx by `hadm_id`; procedureevents / inputevents / chartevents by `stay_id` | ever/never over index ICU stay (no time clip) |

## Outputs

Primary outputs are written to:

- `output/data/gcs2_cohort.parquet`
- `output/data/gcs2_serial.parquet`
- `output/data/gcs2_landmark_daily.parquet`
- `output/data/measurement_vulnerability.parquet`
- `output/data/attrition.parquet`
- `output/data/attrition_figure1.parquet`

QC and audit outputs are written to `output/reports/`, including database audit snapshots, setup decisions, and ICU discharge GCS offset summaries. Rendered HTML reports are generated under `docs/reports/extraction/` when using `_quarto.yml`.

## Public-Release Notes

Do not commit:

- MIMIC source files or DuckDB files.
- Patient-level parquet outputs.
- Rendered HTML reports containing patient-level summaries or local paths.
- Quarto cache/support folders.

The repository `.gitignore` excludes these by default.
