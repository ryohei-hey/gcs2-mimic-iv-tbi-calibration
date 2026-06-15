# GCS2.0 MIMIC-IV TBI Calibration

This repository contains the data-extraction and analysis code for a
retrospective MIMIC-IV / MIMIC-IV-ED study evaluating whether the same first
ICU Glasgow Coma Scale (GCS) value maps to the same near-term outcome across
patient groups in adults with traumatic brain injury.

The public repository is code-only. It does not contain MIMIC source data,
derived patient-level files, model objects, rendered reports, figures, tables,
or manuscript submission files.

## Repository Structure

```text
code/data_extraction/   Quarto pipeline that builds the analytic cohort
code/analysis/          R analysis pipeline for the Paper 1 calibration study
docs/                   Codebook and data-structure notes
```

## Data Access

The extraction pipeline requires credentialed access to MIMIC-IV and
MIMIC-IV-ED. Users must obtain data access through PhysioNet and build a local
DuckDB copy with the table naming convention expected by the extraction code.

Set the local DuckDB path before running extraction:

```sh
export MIMIC_DUCKDB_PATH=/absolute/path/to/mimic.duckdb
```

On Windows PowerShell:

```powershell
$env:MIMIC_DUCKDB_PATH = "C:\path\to\mimic.duckdb"
```

## Running The Code

Run extraction from `code/data_extraction/`:

```sh
quarto render
```

Run the standard analysis from the repository root after extraction outputs
exist under `output/data/`:

```sh
Rscript code/analysis/run_all_analysis.R
```

See `code/data_extraction/README.md` and `code/analysis/README.md` for the
stage-by-stage contracts and public-release notes.

## What Is Not Included

The following are intentionally excluded:

- MIMIC source files, DuckDB files, and derived patient-level parquet files.
- Rendered HTML reports and Quarto support folders.
- Generated tables, figures, model objects, and logs.
- Local environment files such as `.Renviron`.
- Manuscript submission documents and coauthor materials.

## Third-Party Code

`code/data_extraction/reference_sql/mimic-code/` contains vendored MIT-LCP
MIMIC concept SQL used as a reference for selected extraction logic. Its
license file is retained in that directory.

## License

No project-level license is included in this initial public code release.
Reuse terms for this repository's original code should be confirmed with the
authors. Third-party files retain their original licenses.
