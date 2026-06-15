# GCS2.0 Paper 1 Analysis runner
#
# Runs the standard analysis stages in their canonical order.
# Stages 09 and 10 are supplemental and are intentionally not part of this
# default run.
#
# S10 code-status / WLST sensitivity sub-stages (04b -> 04c -> 04d):
#   04b extracts code status from the MIMIC DuckDB (DB-dependent, needs
#       MIMIC_DUCKDB_PATH) -> output/data/code_status_flags.parquet
#   04c runs the S10a/b/c sensitivity (DB-free) -> s10_codestatus_*.csv
#   04d formats the CSVs into eTable 10A/B docx (DB-free)
# Every other analysis stage is DB-free, so 04b is treated as "DB-optional":
# if it fails (e.g. the DB is not reachable in this environment) but its cached
# code_status_flags.parquet already exists, the runner warns and continues; it
# only stops if the parquet is absent (because 04c would then fail).

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)

if (length(file_arg) > 0) {
  script_path <- normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE)
  analysis_dir <- dirname(script_path)
} else {
  analysis_dir <- normalizePath(getwd(), mustWork = TRUE)
}

stages <- c(
  "00_analysis_setup.R",
  "01_cohort_descriptives.R",
  "02_primary_calibration.R",
  "03_state_occupancy.R",
  "04_sensitivity.R",
  "04b_code_status_extract.R",        # S10: code-status extraction (DB-dependent)
  "04c_s10_codestatus_sensitivity.R", # S10a/b/c sensitivity (DB-free)
  "04d_etable10_build.R",             # S10: build eTable 10A/B docx (DB-free)
  "05_ipw_sensitivity.R",
  "06_measurement_vulnerability.R",
  "07_manuscript_assembly.R",
  "08_publication_outputs.R"
)

# DB-optional stages: if the stage fails but its cached output already exists,
# the runner downgrades the failure to a warning and continues (keeps the
# otherwise DB-free analysis run usable without the MIMIC DuckDB). Maps the
# stage script to the output file that must be present for a skip to be safe.
db_optional <- list(
  "04b_code_status_extract.R" = normalizePath(
    file.path(analysis_dir, "..", "..", "output", "data", "code_status_flags.parquet"),
    mustWork = FALSE)
)

rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
if (!file.exists(rscript)) {
  rscript <- "Rscript"
}

cat("GCS2.0 Paper 1 standard analysis run\n")
cat(sprintf("Analysis directory: %s\n", analysis_dir))
cat(sprintf("Stages: %s\n", paste(stages, collapse = " -> ")))

for (stage in stages) {
  stage_path <- file.path(analysis_dir, stage)
  if (!file.exists(stage_path)) {
    stop(sprintf("Missing stage script: %s", stage_path), call. = FALSE)
  }

  cat(sprintf("\n=== Running %s ===\n", stage))
  status <- system2(rscript, args = shQuote(stage_path), stdout = "", stderr = "")

  if (!identical(status, 0L)) {
    fallback <- db_optional[[stage]]
    if (!is.null(fallback) && file.exists(fallback)) {
      cat(sprintf(paste0("WARNING: %s exited with status %s, but its cached output\n",
                         "  %s\nexists; continuing with the existing extract.\n"),
                  stage, status, fallback))
    } else {
      stop(sprintf("Stage failed with exit status %s: %s", status, stage), call. = FALSE)
    }
  }
}

cat("\nAll standard analysis stages completed successfully.\n")
