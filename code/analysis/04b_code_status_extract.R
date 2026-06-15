# =============================================================================
# code/analysis/04b_code_status_extract.R
# Stage 4b: Extract ICU code-status (DNR/DNI/CMO) for the WLST sensitivity
# analysis (S10), addressing the neurocritical-care review point that the
# age (and low-GCS sex) calibration gap could reflect differential
# withdrawal/limitation of life-sustaining treatment (self-fulfilling
# prophecy) rather than a prognostic difference in the score itself.
#
# WHAT: pulls code-status from icu_chartevents (itemid 223758) UNION the
# hospital-wide POE 'Code status' orders restricted to the ICU stay window,
# then derives per-stay flags:
#   - icu_code_limited_ever : any CMO/DNR/DNI charted during the ICU stay
#                             (mediator/collider on low GCS -> WLST -> death)
#   - baseline_code_limited : first limitation <=24 h after ICU admission,
#                             i.e. a limitation in place from the outset
#                             (treated as a baseline confounder)
#   - cmo_ever              : comfort-measures-only ever (strongest signal)
#
# WHY the time split: a limitation already present at admission reflects the
# patient's prior wishes/condition (a confounder we can adjust for); a
# limitation that ARISES during the stay lies on the causal path from a low
# GCS to death and must be handled by exclusion, not adjustment (over-control).
#
# OUTPUT: output/data/code_status_flags.parquet (one row per cohort stay_id).
# DB dependency lives ONLY in this script; the S10 analysis reads the parquet.
# =============================================================================
here::i_am("code/analysis/04b_code_status_extract.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
source(here::here("code/data_extraction/R/db.R"))
suppressPackageStartupMessages({
  library(dplyr); library(arrow); library(DBI)
})

dirs   <- out_dirs()
cohort <- arrow::read_parquet(file.path(dirs$data, "gcs2_cohort.parquet"))
keys   <- cohort |>
  dplyr::select(stay_id, hadm_id, subject_id, intime,
                age_binary_ge75, sex, initial_gcs_total, cohort_member_strict)
stays  <- unique(keys$stay_id)
instr  <- paste(stays, collapse = ",")

con <- connect_mimic()
on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

# --- ICU chartevents code-status (itemid 223758) ---------------------------
ce <- DBI::dbGetQuery(con, sprintf(
  "SELECT stay_id, charttime, value FROM icu_chartevents
   WHERE itemid = 223758 AND stay_id IN (%s)", instr)) |>
  dplyr::mutate(
    is_limit = value %in% c("Comfort measures only", "DNI (do not intubate)",
                            "DNR (do not resuscitate)", "DNR / DNI"),
    is_cmo   = value == "Comfort measures only") |>
  dplyr::select(stay_id, charttime, is_limit, is_cmo)

# --- POE 'Code status' orders within the ICU stay window -------------------
poe <- DBI::dbGetQuery(con, sprintf(
  "SELECT ie.stay_id, p.ordertime AS charttime, pd.field_value AS value
   FROM hosp_poe p
   JOIN hosp_poe_detail pd ON p.poe_id = pd.poe_id
   JOIN icu_icustays ie ON p.hadm_id = ie.hadm_id
     AND p.ordertime >= ie.intime AND p.ordertime <= ie.outtime
   WHERE p.order_type = 'General Care' AND p.order_subtype = 'Code status'
     AND ie.stay_id IN (%s)", instr)) |>
  dplyr::mutate(
    is_limit = grepl("Do not resuscitate|DNAR", value),
    is_cmo   = FALSE) |>           # CMO is charted only in icu_chartevents
  dplyr::select(stay_id, charttime, is_limit, is_cmo)

allcs <- dplyr::bind_rows(ce, poe) |>
  dplyr::inner_join(dplyr::select(keys, stay_id, intime), by = "stay_id")

per_stay <- allcs |>
  dplyr::group_by(stay_id) |>
  dplyr::summarise(
    n_codestatus          = dplyr::n(),
    icu_code_limited_ever = any(is_limit),
    cmo_ever              = any(is_cmo),
    first_limitation_time = if (any(is_limit)) min(charttime[is_limit]) else as.POSIXct(NA),
    intime                = dplyr::first(intime),
    .groups = "drop") |>
  dplyr::mutate(
    hours_to_first_limit  = as.numeric(difftime(first_limitation_time, intime, units = "hours")),
    baseline_code_limited = !is.na(first_limitation_time) & hours_to_first_limit <= 24,
    icu_acquired_limit    = icu_code_limited_ever &
                            (is.na(hours_to_first_limit) | hours_to_first_limit > 24))

# --- expand to ALL cohort stays (no record => all FALSE / 0) ---------------
cs_flags <- keys |>
  dplyr::select(stay_id) |>
  dplyr::left_join(
    dplyr::select(per_stay, stay_id, n_codestatus, icu_code_limited_ever,
                  cmo_ever, baseline_code_limited, icu_acquired_limit,
                  hours_to_first_limit),
    by = "stay_id") |>
  dplyr::mutate(
    any_codestatus_record = !is.na(n_codestatus) & n_codestatus > 0,
    dplyr::across(c(icu_code_limited_ever, cmo_ever, baseline_code_limited,
                    icu_acquired_limit), ~ dplyr::coalesce(., FALSE)),
    n_codestatus = dplyr::coalesce(n_codestatus, 0L))

arrow::write_parquet(cs_flags, file.path(dirs$data, "code_status_flags.parquet"))
cat("Wrote code_status_flags.parquet  (n =", nrow(cs_flags), "stays)\n")

# --- Face validity: limitation frequency by stratum (strict cohort) --------
fv <- keys |>
  dplyr::filter(cohort_member_strict) |>
  dplyr::left_join(cs_flags, by = "stay_id") |>
  dplyr::mutate(
    sev_band = dplyr::case_when(
      initial_gcs_total <= 8  ~ "severe (3-8)",
      initial_gcs_total <= 12 ~ "moderate (9-12)",
      TRUE                    ~ "mild (13-15)"))

show_freq <- function(df, grp) {
  df |>
    dplyr::group_by(.data[[grp]]) |>
    dplyr::summarise(
      n = dplyr::n(),
      any_record_pct = round(100 * mean(any_codestatus_record), 1),
      limited_ever_pct = round(100 * mean(icu_code_limited_ever), 1),
      baseline_pct = round(100 * mean(baseline_code_limited), 1),
      cmo_ever_pct = round(100 * mean(cmo_ever), 1),
      .groups = "drop")
}
cat("\n=== STRICT cohort (N =", sum(keys$cohort_member_strict), ") limitation frequency ===\n")
cat("\n-- by age (>=75) --\n");        print(show_freq(fv, "age_binary_ge75"))
cat("\n-- by sex --\n");               print(show_freq(fv, "sex"))
cat("\n-- by initial severity band --\n"); print(show_freq(fv, "sev_band"))