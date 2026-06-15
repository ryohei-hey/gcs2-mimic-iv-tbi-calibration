# GCS2.0 Paper 1 Analysis

This folder contains the R analysis pipeline for the Paper 1 differential
calibration study.

Inputs are the de-identified derived parquet files from `output/data/`, produced by `code/data_extraction/`. The analysis code does not query MIMIC directly.

## Run Order

Run the standard analysis from the project root with:

```sh
Rscript code/analysis/run_all_analysis.R
```

The standard stage order is:

1. `00_analysis_setup.R` validates schema, snapshots the R environment, and saves the strict-cohort modeling frame.
2. `01_cohort_descriptives.R` creates Figure 1, Table 1, and eTables 2-5.
3. `02_primary_calibration.R` fits primary calibration models, global interaction LRTs, Figure 2, Figure 3, eTable 6, and eTable 7.
4. `03_state_occupancy.R` creates descriptive Day 1-14 occupancy plots and transition heatmaps.
5. `04_sensitivity.R` runs sensitivity and subgroup analyses for eTable 8 and eFigure 3.
6. `05_ipw_sensitivity.R` runs IPW robustness analyses for eFigures 4-5 and weighted eTable 6.
7. `06_measurement_vulnerability.R` creates eFigure 2.
8. `07_manuscript_assembly.R` inventories analysis outputs and writes manuscript include snippets.
9. `08_publication_outputs.R` exports journal-ready figures and tables using `R/publication_config.R`.

Supplemental scripts are run separately when needed:

```sh
Rscript code/analysis/09_extra_descriptives.R
Rscript code/analysis/10_etable1_icd_phenotypes.R
```

The previous Quarto sources and project render contract are archived in
`Archive/qmd_2026-05-29/`. Legacy Quarto render artifacts and editor
temporary files were moved to `Archive/legacy_quarto_artifacts_2026-05-29/`
to keep this folder focused on executable analysis sources. The executable
analysis source is now the `.R` scripts.

## Statistical Conventions

- Primary analysis uses the strict cohort.
- Figure 2 is unadjusted observed calibration: cell proportions with Wilson CIs, overlaid with Model 0 smoothed curves, plus unadjusted calibration gaps.
- Figure 3 and eTables use standardized probability differences on the risk scale.
- Model 1 is the primary adjusted model. Models 2-3 and IPW are robustness/attenuation checks, not causal estimands.
- Unknown-Missing race/language values remain descriptive but are excluded from the relevant race/language inference.
- `language_3cat` is used as an adjustment covariate when language is not the target stratum; `lep_proxy` is used only for the documented-language contrast.

## Public-Release Notes

Do not commit generated reports, figures, tables, model RDS objects, or patient-level data. The repository `.gitignore` excludes Quarto artifacts and project-level output directories by default.

This folder was migrated away from Quarto as the primary execution layer
because Windows/Dropbox cleanup locks can make Quarto temporary directories
noisy even after successful chunk execution. The R scripts keep the analysis
logic and section narrative together while using plain `Rscript` execution.

See `CODECHECK.md` for the current file-by-file audit trail and statistical
sanity checks.
