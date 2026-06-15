# =============================================================================
# code/analysis/04c_s10_codestatus_sensitivity.R
# Stage 4c: S10 — code-status / WLST sensitivity analysis.
#
# Addresses the neurocritical-care review point that the age (and low-GCS sex)
# calibration gap could reflect differential withholding/withdrawal of
# life-sustaining treatment (self-fulfilling prophecy) rather than a prognostic
# property of the GCS itself. Re-estimates the standardized adjusted delta-P at
# GCS 3/8/13/15 (same Model-1 estimand as Stage 2/4) under:
#   - Primary M1             : reference (no code-status handling)
#   - S10a baseline-adjusted : + baseline_code_limited as a covariate (a
#                              limitation in place at admission = confounder)
#   - S10b WLST-excluded     : drop stays with ANY ICU code-status limitation
#                              (CMO/DNR/DNI), removing the WLST pathway
# Plus S10c, the descriptive limitation frequency by stratum.
#
# Reads code_status_flags.parquet (from 04b) + prep_strict_cohort.rds. Each
# (analysis x contrast) block is appended to the results CSV immediately, so a
# crash never loses completed work. Outputs:
#   output/tables/paper1/s10_codestatus_deltas.csv
#   output/tables/paper1/s10_codestatus_freq.csv
# =============================================================================
here::i_am("code/analysis/04c_s10_codestatus_sensitivity.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
suppressPackageStartupMessages({
  library(dplyr); library(arrow); library(rms); library(marginaleffects)
  library(forcats); library(tibble)
})
set.seed(20260518)
dirs        <- out_dirs()
gcs_anchors <- c(3L, 8L, 13L, 15L)

strict <- readRDS(file.path(dirs$models, "prep_strict_cohort.rds"))
cs     <- arrow::read_parquet(file.path(dirs$data, "code_status_flags.parquet"))
strict_cs <- strict |>
  dplyr::left_join(cs, by = "stay_id") |>
  dplyr::mutate(dplyr::across(c(baseline_code_limited, icu_code_limited_ever,
                                cmo_ever), ~ dplyr::coalesce(., FALSE)))

PRIMARY_BINARY <- list(
  sex  = list(var = "sex", filter_unknown = NULL, label = "Sex: Female vs Male"),
  age  = list(var = "age_binary_ge75", filter_unknown = NULL, label = "Age: >=75 vs <75"),
  race = list(var = "race_binary_white_vs_other", filter_unknown = "race_unknown",
              label = "Race: non-White vs White"),
  lang = list(var = "lep_proxy", filter_unknown = "language_unknown",
              label = "Language: Non-English vs English")
)
M1_BASE_COVS <- c("age_group_4cat", "sex", "race_5cat", "language_3cat",
                  "mechanism", "charlson_index")
build_m1_formula <- function(outcome, stratum_var, extra_covs = character(0)) {
  drops <- switch(stratum_var,
    race_binary_white_vs_other = "race_5cat", age_binary_ge75 = "age_group_4cat",
    sex = "sex", lep_proxy = "language_3cat", character(0))
  covs <- setdiff(c(M1_BASE_COVS, extra_covs), drops)
  covs <- covs[vapply(covs, function(v) v %in% names(strict_cs) &&
                      dplyr::n_distinct(strict_cs[[v]][!is.na(strict_cs[[v]])]) > 1, logical(1))]
  as.formula(paste(outcome, "~",
    paste(c(paste("rcs(initial_gcs_total, 4) *", stratum_var), covs), collapse = " + ")))
}

OUT  <- "primary_composite_favorable_icu_dc"
PROG <- here::here("code/analysis/_s10_progress.txt")
csv  <- file.path(dirs$tables, "paper1", "s10_codestatus_deltas.csv")
unlink(c(PROG, csv))
step <- function(m) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), m),
                        file = PROG, append = TRUE)

# one (analysis x contrast) -> delta-P at anchors, appended to CSV right away
run_one <- function(data, cn, sens_label, extra_covs = character(0)) {
  cinfo <- PRIMARY_BINARY[[cn]]
  step(sprintf("%s | %s : start (n=%d)", sens_label, cn, nrow(data)))
  d <- data
  if (!is.null(cinfo$filter_unknown)) d <- dplyr::filter(d, !.data[[cinfo$filter_unknown]])
  d <- dplyr::filter(d, !is.na(.data[[OUT]]), !is.na(.data[[cinfo$var]]), !is.na(initial_gcs_total))
  d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))
  fml <- build_m1_formula(OUT, cinfo$var, extra_covs)
  fit <- tryCatch(fit_lrm_safe(fml, data = d),
                  error = function(e) { step(paste("  fit FAIL:", conditionMessage(e))); NULL })
  if (is.null(fit)) return(invisible(NULL))
  args <- list(initial_gcs_total = gcs_anchors, grid_type = "counterfactual", model = fit)
  args[[cinfo$var]] <- levels(d[[cinfo$var]])
  nd  <- do.call(marginaleffects::datagrid, args)
  # Delta-method 95% CI per SAP §8.4 (unweighted lrm); `vcov = "HC3"` is inert on
  # rms::lrm (silently ignored, falls back to delta-method) so it is not passed.
  cmp <- tryCatch(marginaleffects::avg_comparisons(
           fit, variables = setNames(list("revpairwise"), cinfo$var),
           newdata = nd, by = "initial_gcs_total"),
         error = function(e) { step(paste("  cmp FAIL:", conditionMessage(e))); NULL })
  if (is.null(cmp)) return(invisible(NULL))
  res <- tibble::tibble(sensitivity = sens_label, contrast = cinfo$label,
    gcs = cmp$initial_gcs_total, dP_pp = round(cmp$estimate * 100, 1),
    lo_pp = round(cmp$conf.low * 100, 1), hi_pp = round(cmp$conf.high * 100, 1), n = nrow(d))
  utils::write.table(res, csv, sep = ",", row.names = FALSE,
    col.names = !file.exists(csv), append = file.exists(csv))
  step(sprintf("  done: dP@8/13 = %s", paste(res$dP_pp[res$gcs %in% c(8,13)], collapse=", ")))
  invisible(res)
}

step("=== S10 run start ===")
plan <- list(
  list(data = strict_cs, label = "Primary M1", extra = character(0)),
  list(data = strict_cs, label = "S10a baseline-adj", extra = "baseline_code_limited"),
  list(data = dplyr::filter(strict_cs, !icu_code_limited_ever), label = "S10b WLST-excluded", extra = character(0))
)
for (p in plan) for (cn in names(PRIMARY_BINARY))
  run_one(p$data, cn, p$label, p$extra)
step("=== S10 deltas done ===")

# --- S10c: limitation frequency by stratum (strict cohort) -----------------
sevband <- function(g) dplyr::case_when(g <= 8 ~ "severe (3-8)", g <= 12 ~ "moderate (9-12)", TRUE ~ "mild (13-15)")
freq_by <- function(grp) strict_cs |>
  dplyr::mutate(.g = .data[[grp]]) |>
  dplyr::group_by(stratum = grp, level = as.character(.g)) |>
  dplyr::summarise(n = dplyr::n(),
    any_record_pct = round(100*mean(any_codestatus_record), 1),
    limited_ever_pct = round(100*mean(icu_code_limited_ever), 1),
    baseline_pct = round(100*mean(baseline_code_limited), 1),
    cmo_ever_pct = round(100*mean(cmo_ever), 1), .groups = "drop")
freq <- dplyr::bind_rows(
  freq_by("age_binary_ge75"), freq_by("sex"),
  strict_cs |> dplyr::mutate(sb = sevband(initial_gcs_total)) |>
    dplyr::group_by(stratum = "severity", level = sb) |>
    dplyr::summarise(n = dplyr::n(),
      any_record_pct = round(100*mean(any_codestatus_record),1),
      limited_ever_pct = round(100*mean(icu_code_limited_ever),1),
      baseline_pct = round(100*mean(baseline_code_limited),1),
      cmo_ever_pct = round(100*mean(cmo_ever),1), .groups="drop"))
utils::write.csv(freq, file.path(dirs$tables, "paper1", "s10_codestatus_freq.csv"), row.names = FALSE)
step("=== S10c freq done ===")

cat("\n===== S10 deltaP (pp) =====\n"); print(as.data.frame(read.csv(csv)))
cat("\n===== S10c limitation frequency =====\n"); print(as.data.frame(freq))
step("=== ALL DONE ===")