# GCS2.0 Paper 1 Analysis — Stage 0: Setup & sanity check


# ---- What this stage does ----

# This first analysis stage prepares the working environment for the Paper 1
# analytic pipeline. It **does not produce any figure or table** for the
# manuscript; instead it verifies that the extracted dataset is consistent with
# the Statistical Analysis Plan (SAP; `protocol/analysis_plan.qmd`) and records
# the exact R / package versions used.

# **Why a separate setup stage?** Reproducibility audits require knowing the
# environment, seed, and data fingerprint that produced each result. Snapshotting
# once here lets later stages reuse that snapshot without re-querying the database.


# section: setup-libraries

# ---------------------------------------------------------------------------
# What this step does: load the analytic R packages used across all stages.
# Why: collecting library() calls in one place lets the reader see the full
# dependency surface at a glance, and surfaces version drift quickly.
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  # Data handling
  library(dplyr)        # grammar of data manipulation
  library(tidyr)        # tidy reshape (pivot_*, separate)
  library(arrow)        # Parquet I/O
  library(forcats)      # factor utilities (fct_relevel, fct_recode)
  library(stringr)      # consistent string handling

  # Regression modelling
  library(rms)          # restricted cubic splines, ordinal/logistic regression (Harrell)
  library(sandwich)     # heteroskedasticity-consistent (robust) covariance
  library(survey)       # survey design + weighted GLM for IPW sensitivity

  # Marginal / standardized predictions (g-computation)
  library(marginaleffects)

  # Causal-inference utilities
  library(WeightIt)     # propensity-score weighting estimation
  library(cobalt)       # covariate balance diagnostics (Love plot)

  # Missing data
  library(mice)         # multiple imputation by chained equations

  # Tables + figures
  library(gtsummary)    # publication-style descriptive tables
  library(flextable)    # tighter DOCX export for tables
  library(ggplot2)      # core plotting
  library(cowplot)      # multi-panel composition for Figure 2/4
})

# Source project-internal helpers and theme.
# here::i_am() anchors the project root to .Rproj / .here, so paths resolve
# identically in RStudio, VS Code, and batch Rscript runs.
here::i_am("code/analysis/00_analysis_setup.R")
source(here::here("code/analysis/R/analysis_helpers.R"))   # decision logging, RCS fit, standardized ΔP
source(here::here("code/analysis/R/theme_gcs2.R"))         # ggplot theme + Okabe-Ito palette
# publication_config.R is loaded by Stage 8 only.

dirs <- out_dirs()


# ---- 1. Random seed ----

# A single project-wide seed makes bootstrap / multiple-imputation runs
# deterministic. We re-`set.seed()` at the top of each stage to insulate stages
# from cross-stage ordering changes.


# section: seed

# 20260518 = date of pipeline build commit; chosen to be human-readable.
set.seed(20260518)


# ---- 2. Load Parquet artifacts ----

# All analytic inputs come from the extraction pipeline outputs in
# `output/data/`. The extraction was audited and verified read-only against the
# authoritative DuckDB (`build_report.md`).


# section: load-parquet

# ---------------------------------------------------------------------------
# What this step does: read the 10 Parquet files produced by the extraction
# pipeline. We do not re-query the database; that has already been audited.
# Why: separating extraction from analysis enforces the principle that the
# analyst never modifies upstream raw data.
# ---------------------------------------------------------------------------
cohort        <- arrow::read_parquet(file.path(dirs$data, "gcs2_cohort.parquet"))
landmark      <- arrow::read_parquet(file.path(dirs$data, "gcs2_landmark_daily.parquet"))
serial_gcs    <- arrow::read_parquet(file.path(dirs$data, "gcs2_serial.parquet"))
cohort_ids    <- arrow::read_parquet(file.path(dirs$data, "cohort_ids.parquet"))
attrition     <- arrow::read_parquet(file.path(dirs$data, "attrition.parquet"))
meas_vuln     <- arrow::read_parquet(file.path(dirs$data, "measurement_vulnerability.parquet"))

cat("Loaded artifacts (rows × cols):\n")
cat(sprintf("  gcs2_cohort:              %d × %d\n", nrow(cohort),     ncol(cohort)))
cat(sprintf("  gcs2_landmark_daily:      %d × %d\n", nrow(landmark),   ncol(landmark)))
cat(sprintf("  gcs2_serial:              %d × %d\n", nrow(serial_gcs), ncol(serial_gcs)))
cat(sprintf("  cohort_ids:               %d × %d\n", nrow(cohort_ids), ncol(cohort_ids)))
cat(sprintf("  attrition:                %d × %d\n", nrow(attrition),  ncol(attrition)))
cat(sprintf("  measurement_vulnerability:%d × %d\n", nrow(meas_vuln),  ncol(meas_vuln)))


# ---- 3. Schema sanity check ----

# Verify the **must-have columns** are present in `gcs2_cohort.parquet`. These
# columns are referenced directly by Stages 1-8 and the SAP. Catching missing
# columns here prevents cryptic errors deep in regression code.


# section: schema-check

# ---------------------------------------------------------------------------
# What this step does: stop the pipeline immediately if any required column
# is missing, with a clear error listing what is absent.
# Why: this is a contract between the extraction and analysis halves of the
# pipeline. Schema drift should never propagate silently.
# ---------------------------------------------------------------------------
required_cols <- c(
  # Identifiers
  "subject_id", "hadm_id", "stay_id",
  # Demographics + stratification axes (raw + recoded)
  "age", "age_topcoded_91", "age_group_4cat", "age_binary_ge75",
  "sex",
  "race", "race_5cat", "race_unknown", "race_binary_white_vs_other",
  "language", "language_3cat", "language_unknown", "lep_proxy",
  "insurance",
  # Cohort flags + polytrauma
  "cohort_member_strict", "cohort_member_liberal",
  "eligible_member_strict", "eligible_member_liberal",
  "cohort_member_strict_pre_head_ais_minimum",
  "cohort_member_liberal_pre_head_ais_minimum",
  "gate_g8_head_ais_ge2",
  "cohort_member_strict_pre_competing", "cohort_member_liberal_pre_competing",
  "non_tbi_competing_cause_of_impaired_consciousness",
  "gate_g9_no_non_tbi_competing_cause",
  "gate_g10_initial_gcs",
  "polytrauma_strict", "polytrauma_liberal",
  # Initial GCS exposure
  "initial_gcs_eye", "initial_gcs_verbal", "initial_gcs_motor", "initial_gcs_total",
  "initial_gcs_has_untestable", "initial_gcs_untestable_reason",
  "initial_gcs_intubated", "initial_gcs_sedated", "initial_gcs_nmb",
  # Discharge GCS + primary outcome
  "gcs_icu_discharge_total", "gcs_icu_discharge_missing",
  "primary_composite_favorable_icu_dc",
  "primary_composite_favorable_icu_dc_missing_unfav",
  "primary_composite_strict_full_recovery",
  # Landmark favorable series (4 specs × Day 3/7/14 = 12 cols)
  "favorable_day_3_main",  "favorable_day_7_main",  "favorable_day_14_main",
  "favorable_day_3_locf",  "favorable_day_7_locf",  "favorable_day_14_locf",
  "favorable_day_3_main_strict15",  "favorable_day_7_main_strict15",
  "favorable_day_14_main_strict15",
  "favorable_day_3_locf_strict15",  "favorable_day_7_locf_strict15",
  "favorable_day_14_locf_strict15",
  # Mortality
  "icu_expire_flag", "hospital_expire_flag", "dod_30d", "dod_1y",
  "icu_los_days",
  # Confounders (Model 1-3)
  "charlson_index",
  "mechanism",
  "sofa_no_gcs", "sofa_no_gcs_n_missing",
  "sedation_context_at_initial_gcs", "analgesic_context_at_initial_gcs",
  "intubation_timing_category",
  "icd_coded_seizure_proxy",
  # ED / first-ICU-hour physiology
  "ed_hypoxia_flag", "ed_hypotension_flag"
)

missing_cols <- setdiff(required_cols, names(cohort))
if (length(missing_cols) > 0) {
  stop("FATAL: gcs2_cohort.parquet missing required columns:\n  ",
       paste(missing_cols, collapse = ", "))
}
cat(sprintf("Schema check: PASS (all %d required columns present in gcs2_cohort)\n",
            length(required_cols)))

# Cohort N sanity (set by extraction; we verify rather than recompute).
stopifnot(nrow(cohort) >= 1000)
stopifnot(sum(cohort$cohort_member_strict)  >= 1000)
stopifnot(sum(cohort$cohort_member_liberal) >= sum(cohort$cohort_member_strict))
cat(sprintf("Cohort sizes: strict=%d, liberal=%d\n",
            sum(cohort$cohort_member_strict),
            sum(cohort$cohort_member_liberal)))


# ---- 4. Variable distributions (quick health check) ----

# A handful of summary statistics on **exposure**, **outcome**, and **stratification
# axes** to flag any obvious extraction issue before we invest in modelling.


# section: quick-check

# ---------------------------------------------------------------------------
# What this step does: print compact distributions of the most analytically
# critical variables.
# Why: surfaces problems like an outcome that has only one level (which would
# break logistic regression), or a stratum with effectively zero variation.
# ---------------------------------------------------------------------------
strict <- filter_strict_cohort(cohort)
liberal <- filter_liberal_cohort(cohort)

cat("---- Exposure: Initial GCS total (strict cohort) ----\n")
print(summary(strict$initial_gcs_total))

cat("\n---- Outcome: primary composite (strict cohort) ----\n")
print(table(strict$primary_composite_favorable_icu_dc, useNA = "ifany"))

cat("\n---- Stratum: race_5cat ----\n")
print(table(strict$race_5cat, useNA = "ifany"))

cat("\n---- Stratum: sex ----\n")
print(table(strict$sex, useNA = "ifany"))

cat("\n---- Stratum: age_group_4cat ----\n")
print(table(strict$age_group_4cat, useNA = "ifany"))

cat("\n---- Stratum: language_3cat ----\n")
print(table(strict$language_3cat, useNA = "ifany"))

cat("\n---- Confounder: SOFA-no-GCS distribution ----\n")
print(summary(strict$sofa_no_gcs))

cat("\n---- Confounder: Charlson distribution ----\n")
print(summary(strict$charlson_index))


# ---- 5. R environment snapshot ----

# Save `sessionInfo()` and `installed.packages()` so reviewers / future analysts
# can reproduce the exact environment.


# section: r-env-snapshot

# ---------------------------------------------------------------------------
# What this step does: write a plaintext environment snapshot to
# output/reports/r_env_snapshot.txt.
# Why: with no renv.lock (User chose system R for speed), this snapshot is the
# primary reproducibility artifact. Reviewers can recreate the environment by
# matching versions listed here.
# ---------------------------------------------------------------------------
snap_path <- file.path(dirs$reports, "r_env_snapshot.txt")
sink(snap_path)
cat("=== GCS2.0 Paper 1 Analysis — R environment snapshot ===\n")
cat("Captured:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")
cat("--- sessionInfo() ---\n")
print(sessionInfo())
cat("\n--- installed.packages() (subset of analytic stack) ---\n")
ip <- installed.packages()[, c("Package", "Version")]
analytic_pkgs <- c("dplyr","tidyr","arrow","forcats","stringr",
                   "rms","sandwich","survey","marginaleffects",
                   "WeightIt","cobalt","mice",
                   "gtsummary","flextable","ggplot2","cowplot",
                   "ragg",  # used by save_analysis_figure() for TIFF/PNG 600 DPI export
                   "DiagrammeR","ggforce","magick","scales","Hmisc")
print(ip[rownames(ip) %in% analytic_pkgs, , drop = FALSE])
sink()

cat(sprintf("Environment snapshot written: %s\n", snap_path))


# ---- 6. Save cleaned strict-cohort frame for downstream stages ----

# A working data frame restricted to `cohort_member_strict == TRUE`, plus stratum
# factor levels relabelled for downstream readability.


# section: prepare-strict

# ---------------------------------------------------------------------------
# What this step does: prepare the strict-cohort working data frame with
# factors set to reference levels per SAP Section 6 (White / Male / 18-44 /
# English preferred).
# Why: rms::lrm uses contrast coding sensitive to factor reference levels;
# pinning them here keeps Stage 2 / 4 / 5 consistent.
# ---------------------------------------------------------------------------
prep_strict <- strict |>
  dplyr::mutate(
    # Factor reference levels per SAP Section 6
    sex = forcats::fct_relevel(factor(sex), "M"),
    race_5cat = forcats::fct_relevel(
      factor(race_5cat),
      "White", "Black", "Hispanic", "Asian", "Other"
    ),
    race_binary_white_vs_other = forcats::fct_relevel(
      factor(race_binary_white_vs_other),
      "White", "non-White"
    ),
    age_group_4cat = forcats::fct_relevel(
      factor(dplyr::recode(as.character(age_group_4cat), ">=75" = "≥75")),
      "18-44", "45-64", "65-74", "≥75"
    ),
    age_binary_ge75 = forcats::fct_relevel(
      factor(dplyr::recode(as.character(age_binary_ge75), ">=75" = "≥75")),
      "<75", "≥75"
    ),
    language_3cat = forcats::fct_relevel(
      factor(language_3cat),
      "English preferred", "Non-English preferred", "Unknown-Missing"
    ),
    lep_proxy = forcats::fct_relevel(
      factor(lep_proxy),
      "English preferred", "Non-English preferred"
    ),
    mechanism = forcats::fct_relevel(factor(mechanism), "Blunt", "Penetrating"),
    intubation_timing_category = forcats::fct_relevel(
      factor(intubation_timing_category),
      "no_invasive_vent_evidence",
      "already_intubated_at_icu_admission",
      "new_in_icu"
    )
  ) |>
  dplyr::mutate(
    # What: hospital length of stay in days, derived from the admission and
    # discharge timestamps carried through from extraction (05_assemble).
    # Why: SAP Section 5.3 lists Hospital length of stay as a secondary outcome
    # (reported in Table 2), but only icu_los_days was precomputed during
    # extraction. We derive it here so it parallels icu_los_days and is a stable
    # column for all downstream stages. difftime() returns the elapsed time
    # between the two POSIXct stamps; units = "days" expresses it as fractional
    # days, matching how icu_los_days = outtime - intime is defined.
    hospital_los_days = as.numeric(difftime(dischtime, admittime, units = "days"))
  )

# Save as RDS so Stage 1+ can `readRDS()` without repeating factor releveling.
saveRDS(prep_strict, file.path(dirs$models, "prep_strict_cohort.rds"))
cat(sprintf("Prepared strict-cohort frame saved (%d rows, %d cols)\n",
            nrow(prep_strict), ncol(prep_strict)))


# ---- 7. Setup self-check ----


# section: self-check

stopifnot(file.exists(snap_path))
stopifnot(file.exists(file.path(dirs$models, "prep_strict_cohort.rds")))
stopifnot(length(missing_cols) == 0)
cat("Stage 0 self-check: PASS\n")


# ---- Summary ----


# section: summary-table

summary_df <- data.frame(
  Metric = c(
    "Cohort N (strict)",
    "Cohort N (liberal extended)",
    "Initial GCS total median (IQR)",
    "Primary composite favorable (Alive and GCS 13-15)",
    "ICU mortality",
    "Hospital mortality",
    "Median Charlson",
    "Median SOFA-no-GCS"
  ),
  Value = c(
    sum(cohort$cohort_member_strict),
    sum(cohort$cohort_member_liberal),
    fmt_median_iqr(strict$initial_gcs_total),
    fmt_n_pct(sum(strict$primary_composite_favorable_icu_dc, na.rm = TRUE),
              nrow(strict)),
    fmt_n_pct(sum(strict$icu_expire_flag), nrow(strict)),
    fmt_n_pct(sum(strict$hospital_expire_flag), nrow(strict)),
    fmt_median_iqr(strict$charlson_index, digits = 0),
    fmt_median_iqr(strict$sofa_no_gcs, digits = 0)
  ),
  stringsAsFactors = FALSE
)
cat("\nStage 0 cohort summary (strict cohort):\n")
print(summary_df, row.names = FALSE)
