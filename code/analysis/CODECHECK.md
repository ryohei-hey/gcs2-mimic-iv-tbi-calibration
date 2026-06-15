# Analysis Code Check

Last reviewed: 2026-05-29

This note summarizes the file-by-file code check for the Paper 1 analysis
pipeline. It is intended as a public-facing audit trail for review.

## Scope

- Folder checked: `code/analysis/`
- Inputs assumed: derived de-identified parquet files in `output/data/`
- Direct MIMIC SQL access: none in this folder
- Primary estimand: standardized risk difference in favorable ICU-discharge
  outcome at fixed Initial GCS values

## File-by-file review

| File | Status | Notes |
|---|---|---|
| `run_all_analysis.R` | Added | Runs the standard Stage 0-8 analysis scripts in the former Quarto project order using separate `Rscript` processes. |
| `00_analysis_setup.R` | Migrated | Validates required schema and writes the strict-cohort analysis frame. |
| `01_cohort_descriptives.R` | Migrated | Figure 1 uses the dedicated Figure 1 attrition table. Baseline seizure variable is labeled as an ICD-coded proxy. |
| `02_primary_calibration.R` | Migrated | Fits primary models, global interaction LRTs, Figures 2-3, eTables 6-7, exploratory displays, and row-count assertions for curves, gaps, and LRTs. |
| `03_state_occupancy.R` | Migrated | Transition heatmaps include ICU death as an explicit discharge state. Figure 4 remains descriptive. |
| `04_sensitivity.R` | Migrated | Runs sensitivity row-stack generation, SOFA missing handling, GCS functional-form checks, E/V/M triplet evaluation, and mandatory sensitivity-output assertions. |
| `05_ipw_sensitivity.R` | Migrated | Aligns propensity score covariates with the sensitive-attribute definitions and checks weighted output content rather than fragile RDS file-size thresholds. |
| `06_measurement_vulnerability.R` | Migrated | Untestable reason levels align with extraction output: `testable`, `intubation`, `sedation_context`, and `other`. |
| `07_manuscript_assembly.R` | Migrated | Output inventory and manuscript snippets are generated from current upstream artifacts. |
| `08_publication_outputs.R` | Migrated | Publication exports are generated from current figure/table artifacts and use shared publication config. |
| `09_extra_descriptives.R` | Migrated / optional | Supplemental extra descriptives script; not included in the standard Stage 0-8 runner. |
| `10_etable1_icd_phenotypes.R` | Migrated / optional | Supplemental eTable 1 phenotype-definition script; not included in the standard Stage 0-8 runner. |
| `Archive/qmd_2026-05-29/` | Added | Contains the former `.qmd` sources and `_quarto.yml` for historical reference only. |
| `Archive/legacy_quarto_artifacts_2026-05-29/` | Added | Contains pre-migration Quarto HTML/support folders and editor temporary files kept out of the executable source root. |
| `R/analysis_helpers.R` | Added/Revised | Shared paths, formatting, figure saving, Wilson CIs, and robust `rms::lrm` fitting. |
| `R/theme_gcs2.R` | Added | Shared analysis theme and palettes. |
| `R/publication_config.R` | Added | Shared publication dimensions and export settings. |

## Statistical checks

- Stage 2 primary models: 16 binary-contrast models plus 2 exploratory models
  fit with 4-knot restricted cubic splines.
- Stage 2 standardized curves: 416 rows
  (`4 contrasts * 4 models * 13 GCS values * 2 levels`).
- Stage 2 anchor gaps: 48 rows
  (`4 contrasts * 4 models * 3 anchors`).
- Stage 2 global interaction LRT: 12 rows
  (`4 contrasts * Models 1-3`).
- Stage 4 mandatory sensitivity outputs: 12 rows each for S1, S2b, S3a,
  S3b, S3c, S4a, S4b, S5, S6a, S6b, S7, and S8.
- Stage 5 weighted gaps: 12 rows
  (`4 contrasts * 3 anchors`).

## Public-release checks

- Generated Quarto HTML, support folders, and knit markdown are ignored.
- The executable analysis source now lives in `.R` scripts. Former Quarto
  sources are archived under `Archive/qmd_2026-05-29/`.
- Stale variable references were searched and removed from analysis code,
  including the legacy seizure proxy, old untestable/death field names, fixed
  cohort-size hard stops, and old publication wording.
- The analysis folder does not contain direct database credentials or MIMIC
  paths.

## Known environment note

On Windows with Dropbox-synced folders, Quarto may occasionally emit cleanup
warnings for temporary `*_files` or `.quarto` directories after a successful
render. The analysis execution layer was therefore migrated to plain `Rscript`
stage scripts while preserving the former Quarto section narrative as comments.
