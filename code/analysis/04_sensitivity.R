# GCS2.0 Paper 1 Analysis — Stage 4: Sensitivity and subgroup analyses (S1-S9)


# ---- What this stage does ----

# Runs the **nine prespecified sensitivity / subgroup analyses** from SAP Section 12,
# re-using Stage 2's Model-1 RCS-logistic + g-computation machinery to compute the
# **standardized adjusted ΔP at GCS 8 / 13 / 15** under each alternative
# specification. Outputs feed two artifacts:

# - **eTable 8** — a row-stacked summary of all 9 sensitivities for the 4
#   primary binary contrasts (race / sex / age / language).
# - **eFigure 10** — three-panel forest plot dedicated to **S3 untestable
#   handling** (U+1 primary vs Exclude-untestable vs Multiple Imputation),
#   because that is the most methodologically consequential of the
#   sensitivities.

# **Why do this:** Sensitivity analyses test whether the headline calibration
# gap is **robust** to defensible alternative analytical choices. The aim is
# NOT to find an analysis that overturns the primary, but to show that the
# qualitative direction and magnitude persist across choices the SAP listed
# before unblinding.


# section: setup

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(forcats); library(ggplot2)
  library(arrow); library(scales); library(purrr); library(flextable)
  library(officer); library(rms); library(marginaleffects)
})
suppressPackageStartupMessages({
  if (!requireNamespace("mice", quietly = TRUE))
    stop("Package 'mice' is required for S3 multiple imputation. install.packages('mice').")
  library(mice)
})
here::i_am("code/analysis/04_sensitivity.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
source(here::here("code/analysis/R/theme_gcs2.R"))
set.seed(20260518)
dirs <- out_dirs()

cohort     <- arrow::read_parquet(file.path(dirs$data, "gcs2_cohort.parquet"))
strict     <- readRDS(file.path(dirs$models, "prep_strict_cohort.rds"))
gcs_anchors <- c(3L, 8L, 13L, 15L)  # 3 = exploratory worst-severity anchor (SAP §9)
gcs_grid    <- 3:15

# METHODOLOGY NOTE on CIs (applies to every avg_comparisons() call below):
# SAP §8.4 prescribes model-based / delta-method 95% CIs for the unweighted
# standardized gaps, and reserves robust sandwich variance for the WEIGHTED
# IPW analyses only (Stage 5, where survey::svyglm supplies genuine sandwich
# SE). We therefore do NOT pass `vcov = "HC3"` here: rms::lrm objects are not
# dispatched by sandwich::vcovHC, so the argument is silently ignored (it only
# emits "Unable to extract a variance-covariance matrix ... using the default
# variance instead" and falls back to the delta-method). Verified empirically:
# SE with vs without `vcov = "HC3"` are byte-identical on lrm. Leaving `vcov`
# unset uses marginaleffects' default = delta-method on the model's Fisher-
# information vcov, exactly what SAP §8.4 requests and identical to Stage 2.


# ---- 1. Helper: re-fit Model 1 under a (data, formula-template) variant ----


# section: helper

# ---------------------------------------------------------------------------
# What this function does: a thin wrapper that, for each of the four primary
# binary contrasts, fits Stage 2's Model 1 (RCS(initial_gcs)*stratum +
# demographics + mechanism + Charlson) on a user-supplied data frame, then
# extracts the standardized adjusted ΔP at GCS 8/13/15 via avg_comparisons.
# Why a wrapper: every sensitivity below is "same Model-1 estimand on a
# different subset / outcome / formula tweak". Encapsulating it keeps the
# nine sensitivity chunks short and uniformly comparable.
# ---------------------------------------------------------------------------
PRIMARY_BINARY <- list(
  sex  = list(var = "sex", filter_unknown = NULL,
              label = "Sex: Female vs Male"),
  age  = list(var = "age_binary_ge75", filter_unknown = NULL,
              label = "Age: ≥75 vs <75"),
  race = list(var = "race_binary_white_vs_other",
              filter_unknown = "race_unknown",
              label = "Race: non-White vs White"),
  lang = list(var = "lep_proxy", filter_unknown = "language_unknown",
              label = "Language: Non-English vs English preferred")
)

M1_BASE_COVS <- c("age_group_4cat", "sex", "race_5cat", "language_3cat",
                  "mechanism", "charlson_index")

build_m1_formula <- function(outcome, stratum_var, extra_covs = character(0),
                              gcs_term = "rcs(initial_gcs_total, 4)") {
  # Drop the stratum's parent categorical from covariates to avoid duplicating
  # information (e.g. when stratum = race_binary_white_vs_other we drop
  # race_5cat from covariate set, mirroring Stage 2).
  drops <- switch(stratum_var,
    race_binary_white_vs_other = "race_5cat",
    age_binary_ge75            = "age_group_4cat",
    sex                        = "sex",
    lep_proxy                  = "language_3cat",
    character(0))
  covs <- setdiff(c(M1_BASE_COVS, extra_covs), drops)
  rhs <- paste(c(paste(gcs_term, "*", stratum_var), covs), collapse = " + ")
  as.formula(paste(outcome, "~", rhs))
}

drop_noninformative_covs <- function(covs, data) {
  covs <- covs[covs %in% names(data)]
  covs[vapply(covs, function(v) {
    x <- data[[v]]
    dplyr::n_distinct(x[!is.na(x)]) > 1
  }, logical(1))]
}

run_sensitivity_one <- function(data, outcome_col, sens_label,
                                  extra_covs = character(0),
                                  gcs_term = "rcs(initial_gcs_total, 4)",
                                  anchor_values = gcs_anchors) {
  anchor_values <- as.integer(anchor_values)
  if (length(anchor_values) == 0L) return(NULL)

  purrr::map_dfr(names(PRIMARY_BINARY), function(cn) {
    cinfo <- PRIMARY_BINARY[[cn]]
    d <- data
    if (!is.null(cinfo$filter_unknown))
      d <- dplyr::filter(d, !.data[[cinfo$filter_unknown]])
    d <- d |> dplyr::filter(!is.na(.data[[outcome_col]]),
                              !is.na(.data[[cinfo$var]]),
                              !is.na(initial_gcs_total))
    d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))
    extra_covs_use <- drop_noninformative_covs(extra_covs, d)

    fml <- build_m1_formula(outcome_col, cinfo$var,
                            extra_covs = extra_covs_use, gcs_term = gcs_term)
    fit <- tryCatch(fit_lrm_safe(fml, data = d),
                    error = function(e) {
                      warning(sprintf("[%s | %s] fit failed: %s", sens_label,
                                       cn, conditionMessage(e)))
                      NULL
                    })
    if (is.null(fit)) return(NULL)

    args <- list(initial_gcs_total = anchor_values,
                  grid_type = "counterfactual", model = fit)
    args[[cinfo$var]] <- levels(d[[cinfo$var]])
    nd <- do.call(marginaleffects::datagrid, args)

    cmp <- tryCatch(
      marginaleffects::avg_comparisons(
        fit,
        variables = setNames(list("revpairwise"), cinfo$var),
        newdata = nd, by = "initial_gcs_total"),
      error = function(e) { warning(sprintf(
        "[%s | %s] avg_comparisons failed: %s",
        sens_label, cn, conditionMessage(e))); NULL })
    if (is.null(cmp)) return(NULL)
    tibble::tibble(
      sensitivity = sens_label,
      contrast_label = cinfo$label,
      initial_gcs_total = cmp$initial_gcs_total,
      delta_p = cmp$estimate,
      conf.low = cmp$conf.low,
      conf.high = cmp$conf.high,
      n = nrow(d)
    )
  })
}


# ---- 2. S1 — Strict outcome threshold (GCS = 15 only at ICU discharge) ----


# section: s1

# METHODOLOGY NOTE (SAP 12, bullet 1): The primary outcome counts GCS 13-15 at
# ICU discharge as "favorable". S1 tightens this to GCS = 15 only ("full
# recovery"). If a calibration gap is real, it should be at least as visible
# under this stricter outcome.
s1 <- run_sensitivity_one(strict,
                            outcome_col = "primary_composite_strict_full_recovery",
                            sens_label = "S1: Strict outcome (GCS=15)")


# ---- 3. S2 — Selection check: included vs excluded otherwise-eligible patients ----


# section: s2

# METHODOLOGY NOTE (SAP 12, bullet 2; descriptive only). Under gate-order (b)
# the eligible cohort (G1-G9) is materialized as gcs2_eligible.parquet and
# RETAINS GCS-missing patients, so selection due to missing/incomplete Initial
# GCS is the drop from the eligible cohort to the analytic cohort (the G10
# gate). We compute it per stratum on the strict-track eligible cohort.
elig <- arrow::read_parquet(file.path(dirs$data, "gcs2_eligible.parquet"))
elig_strict <- dplyr::filter(elig, eligible_member_strict == TRUE)

s2_one_stratum <- function(df, stype_col, stype_name) {
  df |>
    dplyr::mutate(
      .sv = if (stype_name == "overall") "overall"
            else as.character(.data[[stype_col]])
    ) |>
    dplyr::group_by(.sv) |>
    dplyr::summarise(
      n_otherwise_eligible = dplyr::n(),
      n_missing_or_incomplete_initial_gcs =
        sum(!gate_g10_initial_gcs, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::transmute(
      stratum_type = stype_name,
      stratum_value = .sv,
      n_otherwise_eligible,
      n_missing_or_incomplete_initial_gcs,
      pct_missing_or_incomplete_initial_gcs =
        n_missing_or_incomplete_initial_gcs / pmax(n_otherwise_eligible, 1L)
    )
}
s2_summary <- dplyr::bind_rows(
  s2_one_stratum(elig_strict, NA_character_,    "overall"),
  s2_one_stratum(elig_strict, "race_5cat",      "race_5cat"),
  s2_one_stratum(elig_strict, "sex",            "sex"),
  s2_one_stratum(elig_strict, "age_group_4cat", "age_group_4cat"),
  s2_one_stratum(elig_strict, "lep_proxy",      "lep_proxy")
)
saveRDS(s2_summary, file.path(dirs$models, "stage4_s2_selection_summary.rds"))

s2b <- run_sensitivity_one(strict,
  outcome_col = "primary_composite_favorable_icu_dc_missing_unfav",
  sens_label = "S2b: Missing ICU-discharge GCS unfavorable")


# ---- 4. S3 — Untestable handling (U+1 / Exclude / Multiple Imputation) ----


# section: s3-u1

# METHODOLOGY NOTE (SAP 12.1): "U+1" assigns score = 1 to untestable
# components (the primary strategy). S3a (U+1) is numerically identical to
# the main Stage 2 result; we re-run here only so that eFigure 10 can show all
# three panels using one consistent pipeline.
s3a <- run_sensitivity_one(strict,
                            outcome_col = "primary_composite_favorable_icu_dc",
                            sens_label = "S3a: U+1 (primary)")



# section: s3-exclude

# METHODOLOGY NOTE: S3b excludes any patient with ANY untestable GCS
# component at the Initial GCS measurement. This is a conservative subset
# that tests whether the gap survives without imputation-style score
# assignment.
strict_no_untestable <- strict |> dplyr::filter(!initial_gcs_has_untestable)
s3b <- run_sensitivity_one(strict_no_untestable,
                            outcome_col = "primary_composite_favorable_icu_dc",
                            sens_label = "S3b: Exclude untestable")



# section: s3-mi

# METHODOLOGY NOTE: S3c imputes the untestable GCS components via multiple
# imputation. We use mice with m=20 imputations and PMM (predictive mean
# matching) for the integer-valued GCS components. The predictor matrix
# follows SAP 12.1 spec (demographics, intubation, sedation, SOFA-no-GCS,
# mechanism, Charlson, outcome, mortality). The outcome IS in the predictor
# set (van Buuren 2018, *Flexible Imputation*, §3.4: outcome should be
# included to preserve outcome-predictor relationships under MAR).
# After imputation we re-compute initial_gcs_total per imputed dataset, fit
# the Model-1 RCS specification, and pool ΔP via Rubin's rules.

s3c_pool_one <- function(cn) {
  cinfo <- PRIMARY_BINARY[[cn]]
  d <- strict
  if (!is.null(cinfo$filter_unknown))
    d <- dplyr::filter(d, !.data[[cinfo$filter_unknown]])
  d <- d |> dplyr::filter(!is.na(.data[[cinfo$var]]),
                            !is.na(primary_composite_favorable_icu_dc))
  d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))

  # Build imputation frame: replace U+1 imputed values with NA where
  # gcs_*_is_untestable flags are TRUE, then mice fills them in.
  imp_frame <- d |>
    dplyr::mutate(
      e = ifelse(initial_gcs_eye_untestable,    NA_integer_, initial_gcs_eye),
      v = ifelse(initial_gcs_verbal_untestable, NA_integer_, initial_gcs_verbal),
      m = ifelse(initial_gcs_motor_untestable,  NA_integer_, initial_gcs_motor)
    ) |>
    dplyr::select(dplyr::all_of(unique(c(
      cinfo$var, "e","v","m", M1_BASE_COVS,
      "intubation_timing_category", "sedation_context_at_initial_gcs",
      "sofa_no_gcs", "primary_composite_favorable_icu_dc",
      "icu_expire_flag"
    ))))

  methods <- mice::make.method(imp_frame)
  methods[] <- ""
  methods[c("e", "v", "m")] <- "pmm"
  pred <- mice::make.predictorMatrix(imp_frame)
  pred[, cinfo$var] <- pred[, cinfo$var]
  imp <- tryCatch(
    mice::mice(imp_frame, m = 20, method = methods,
                predictorMatrix = pred, maxit = 10,
                printFlag = FALSE, seed = 20260518),
    error = function(e) { warning("mice failed: ", conditionMessage(e)); NULL })
  if (is.null(imp)) return(NULL)

  per_m <- purrr::map_dfr(seq_len(imp$m), function(i) {
    di <- mice::complete(imp, i) |>
      dplyr::mutate(
        e = pmin(pmax(round(e), 1L), 4L),
        v = pmin(pmax(round(v), 1L), 5L),
        m = pmin(pmax(round(m), 1L), 6L),
        initial_gcs_total = e + v + m
      ) |>
      dplyr::filter(initial_gcs_total >= 3, initial_gcs_total <= 15)
    fml <- build_m1_formula("primary_composite_favorable_icu_dc", cinfo$var)
    fit <- tryCatch(fit_lrm_safe(fml, data = di), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    args <- list(initial_gcs_total = gcs_anchors,
                  grid_type = "counterfactual", model = fit)
    args[[cinfo$var]] <- levels(di[[cinfo$var]])
    nd <- do.call(marginaleffects::datagrid, args)
    cmp <- tryCatch(marginaleffects::avg_comparisons(
        fit, variables = setNames(list("revpairwise"), cinfo$var),
        newdata = nd, by = "initial_gcs_total"),
      error = function(e) NULL)
    if (is.null(cmp)) return(NULL)
    tibble::tibble(imp_id = i, initial_gcs_total = cmp$initial_gcs_total,
                    est = cmp$estimate, se = cmp$std.error)
  })
  if (nrow(per_m) == 0) return(NULL)

  # Rubin's pooling: pooled estimate = mean of per-imp estimates.
  # pooled SE^2 = within-imp SE^2 (mean) + between-imp variance (1 + 1/m).
  pooled <- per_m |>
    dplyr::group_by(initial_gcs_total) |>
    dplyr::summarise(
      m_eff   = dplyr::n(),
      qbar    = mean(est),
      ubar    = mean(se^2),
      b       = stats::var(est),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      total_var = ubar + (1 + 1/m_eff) * b,
      se = sqrt(total_var),
      conf.low  = qbar - 1.96 * se,
      conf.high = qbar + 1.96 * se,
      delta_p   = qbar,
      sensitivity = "S3c: Multiple Imputation",
      contrast_label = cinfo$label,
      n = nrow(imp_frame)
    ) |>
    dplyr::select(sensitivity, contrast_label, initial_gcs_total, delta_p,
                  conf.low, conf.high, n)
  pooled
}

s3c <- purrr::map_dfr(names(PRIMARY_BINARY), s3c_pool_one)


# ---- 5. S4 — GCS functional form (linear vs 3-bin vs categorical) ----


# section: s4

# METHODOLOGY NOTE (SAP 12, bullet 4): Test whether the RCS functional form
# is doing meaningful work. S4a uses linear GCS, S4b uses 3-bin clinical
# bands, S4c uses categorical (each integer GCS its own level). If RCS is
# unnecessary, all three should yield similar ΔP at the anchor points.
s4a <- run_sensitivity_one(strict,
                            outcome_col = "primary_composite_favorable_icu_dc",
                            sens_label = "S4a: Linear GCS",
                            gcs_term = "initial_gcs_total")

strict_bin3 <- strict |>
  dplyr::mutate(initial_gcs_3bin = factor(
    dplyr::case_when(
      initial_gcs_total <= 8           ~ "severe",
      initial_gcs_total >= 9  & initial_gcs_total <= 12 ~ "moderate",
      initial_gcs_total >= 13          ~ "mild"),
    levels = c("severe","moderate","mild")))

s4b <- purrr::map_dfr(names(PRIMARY_BINARY), function(cn) {
  cinfo <- PRIMARY_BINARY[[cn]]
  d <- strict_bin3
  if (!is.null(cinfo$filter_unknown))
    d <- dplyr::filter(d, !.data[[cinfo$filter_unknown]])
  d <- d |> dplyr::filter(!is.na(d[[cinfo$var]]),
                            !is.na(primary_composite_favorable_icu_dc))
  d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))
  drops <- switch(cinfo$var,
    race_binary_white_vs_other = "race_5cat",
    age_binary_ge75            = "age_group_4cat",
    sex                        = "sex",
    lep_proxy                  = "language_3cat",
    character(0))
  covs <- setdiff(M1_BASE_COVS, drops)
  fml <- as.formula(paste(
    "primary_composite_favorable_icu_dc ~ initial_gcs_3bin *",
     cinfo$var, "+", paste(covs, collapse = " + ")))
  fit <- tryCatch(fit_lrm_safe(fml, data = d), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  args <- list(initial_gcs_3bin = c("severe","moderate","mild"),
                grid_type = "counterfactual", model = fit)
  args[[cinfo$var]] <- levels(d[[cinfo$var]])
  nd <- do.call(marginaleffects::datagrid, args)
  cmp <- tryCatch(marginaleffects::avg_comparisons(
    fit, variables = setNames(list("revpairwise"), cinfo$var),
    newdata = nd, by = "initial_gcs_3bin"),
    error = function(e) NULL)
  if (is.null(cmp)) return(NULL)
  # Map 3-bin results to the four GCS anchors (3, 8, 13, 15):
  #   severe bin (GCS ≤ 8)  → anchors 3 and 8 (both within-range for the bin)
  #   mild   bin (GCS ≥ 13) → anchors 13 and 15
  # moderate bin (GCS 9–12) is dropped: none of the four anchors falls in 9–12.
  cmp_df <- as.data.frame(cmp) |>
    dplyr::filter(initial_gcs_3bin %in% c("severe", "mild")) |>
    tidyr::uncount(weights = 2L, .id = "anchor_id") |>
    dplyr::mutate(
      initial_gcs_total = dplyr::case_when(
        initial_gcs_3bin == "severe" & anchor_id == 1L ~  3L,
        initial_gcs_3bin == "severe" & anchor_id == 2L ~  8L,
        initial_gcs_3bin == "mild"   & anchor_id == 1L ~ 13L,
        initial_gcs_3bin == "mild"   & anchor_id == 2L ~ 15L
      )
    )
  tibble::tibble(
    sensitivity = "S4b: 3-bin GCS",
    contrast_label = cinfo$label,
    initial_gcs_total = cmp_df$initial_gcs_total,
    delta_p = cmp_df$estimate, conf.low = cmp_df$conf.low, conf.high = cmp_df$conf.high,
    n = nrow(d))
})

# S4c (categorical): only feasible if support permits. If any GCS level has
# <5 patients in a stratum, we skip rather than over-parameterize.
support_ok <- strict |>
  dplyr::count(initial_gcs_total, race_binary_white_vs_other) |>
  dplyr::summarise(min_n = min(n)) |>
  dplyr::pull(min_n) >= 5

if (support_ok) {
  s4c <- run_sensitivity_one(strict,
                              outcome_col = "primary_composite_favorable_icu_dc",
                              sens_label = "S4c: Categorical GCS",
                              gcs_term = "factor(initial_gcs_total)")
} else {
  log_analysis_decision(
    stage = "Stage 4 S4c",
    context = "Categorical GCS support",
    choice  = "skip S4c",
    rationale = "Cell counts <5 in at least one stratum*GCS combo; categorical model not estimable.",
    user_action = "informational")
  s4c <- tibble::tibble(sensitivity = character(0))
}


# ---- 6. S5 — E/V/M component decomposition vs Total ----


# section: s5

# METHODOLOGY NOTE (SAP 12, bullet 5): Replace Total GCS with separate
# RCS-smoothed E, V, M components to test whether the calibration gap is
# driven by a single component (e.g. motor) rather than the composite. Each
# component gets its own 3-knot RCS (3-knot because each component is only
# 1-6 ordinal).
s5 <- purrr::map_dfr(names(PRIMARY_BINARY), function(cn) {
  cinfo <- PRIMARY_BINARY[[cn]]
  d <- strict
  if (!is.null(cinfo$filter_unknown))
    d <- dplyr::filter(d, !.data[[cinfo$filter_unknown]])
  d <- d |> dplyr::filter(!is.na(.data[[cinfo$var]]),
                            !is.na(primary_composite_favorable_icu_dc))
  d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))
  drops <- switch(cinfo$var,
    race_binary_white_vs_other = "race_5cat",
    age_binary_ge75            = "age_group_4cat",
    sex                        = "sex",
    lep_proxy                  = "language_3cat",
    character(0))
  covs <- setdiff(M1_BASE_COVS, drops)
  fml <- as.formula(paste(
    "primary_composite_favorable_icu_dc ~",
    "(initial_gcs_eye + initial_gcs_verbal + initial_gcs_motor) *",
    cinfo$var, "+",
    paste(covs, collapse = " + ")))
  fit <- tryCatch(fit_lrm_safe(fml, data = d, knots = c(3L)),
                    error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  # Evaluate ΔP at canonical (E, V, M) triplets corresponding to anchor totals 3/8/13/15.
  # GCS 3 = E:1 + V:1 + M:1 (floor of each subscale; worst severity).
  triplets <- tibble::tibble(
    initial_gcs_total  = c( 3L,  8L, 13L, 15L),
    initial_gcs_eye    = c( 1L,  2L,  3L,  4L),
    initial_gcs_verbal = c( 1L,  2L,  4L,  5L),
    initial_gcs_motor  = c( 1L,  4L,  6L,  6L)
  )
  base_nd <- d |>
    dplyr::select(dplyr::all_of(unique(all.vars(fml))))
  cmp_df <- purrr::map_dfr(seq_len(nrow(triplets)), function(i) {
    nd <- base_nd |>
      dplyr::mutate(
        initial_gcs_eye    = triplets$initial_gcs_eye[i],
        initial_gcs_verbal = triplets$initial_gcs_verbal[i],
        initial_gcs_motor  = triplets$initial_gcs_motor[i]
      )
    cmp <- tryCatch(marginaleffects::avg_comparisons(
      fit,
      variables = setNames(list("revpairwise"), cinfo$var),
      newdata = nd),
      error = function(e) NULL)
    if (is.null(cmp)) return(NULL)
    as.data.frame(cmp) |>
      dplyr::mutate(initial_gcs_total = triplets$initial_gcs_total[i])
  })
  if (nrow(cmp_df) == 0) return(NULL)
  tibble::tibble(
    sensitivity = "S5: E/V/M components",
    contrast_label = cinfo$label,
    initial_gcs_total = cmp_df$initial_gcs_total,
    delta_p = cmp_df$estimate, conf.low = cmp_df$conf.low,
    conf.high = cmp_df$conf.high, n = nrow(d))
})


# ---- 7. S6 — SOFA missing handling ----


# section: s6

# METHODOLOGY NOTE (SAP 12, bullet 6): The main analysis includes
# sofa_no_gcs (Model 2/3 onward). S6 contrasts (a) missing-indicator
# approach vs (b) complete-case re-fit, both at Model-1 spec extended with
# sofa_no_gcs.
s6a <- run_sensitivity_one(
  strict |>
    dplyr::mutate(sofa_missing = is.na(sofa_no_gcs),
                  sofa_no_gcs = ifelse(is.na(sofa_no_gcs),
                                       median(sofa_no_gcs, na.rm = TRUE),
                                       sofa_no_gcs)),
  outcome_col = "primary_composite_favorable_icu_dc",
  sens_label = "S6a: SOFA missing-indicator",
  extra_covs = c("sofa_no_gcs", "sofa_missing"))

s6b <- run_sensitivity_one(
  strict |> dplyr::filter(!is.na(sofa_no_gcs)),
  outcome_col = "primary_composite_favorable_icu_dc",
  sens_label = "S6b: SOFA complete-case",
  extra_covs = "sofa_no_gcs")


# ---- 8. S7 — Day-landmark LOCF ----


# section: s7

# METHODOLOGY NOTE (SAP Section 11; SAP 13.3): The main analysis uses the
# primary composite at ICU discharge. S7 swaps in fixed-day landmark outcomes
# at ICU days 3, 7, and 14 (SAP Section 11), each with
# last-observation-carried-forward for no-record days. One sub-row per day,
# rendered in ascending day order in eTable 8.
s7 <- purrr::map_dfr(c(3L, 7L, 14L), function(k) {
  run_sensitivity_one(strict,
    outcome_col = sprintf("favorable_day_%d_locf", k),
    sens_label  = sprintf("S7: Day-%d LOCF", k))
})


# ---- 9. S8 — Liberal polytrauma cohort ----


# section: s8

# METHODOLOGY NOTE (SAP 12, bullet 8): The strict cohort excludes patients
# with possible competing extracranial trauma (AIS-equivalent ICD proxy
# >=3). S8 reruns on the liberal cohort which retains those patients. A
# robust calibration gap should persist across the two cohort definitions.
liberal <- cohort |> dplyr::filter(cohort_member_liberal == TRUE)
# Apply same factor releveling as Stage 0
liberal <- liberal |>
  dplyr::mutate(
    race_binary_white_vs_other = forcats::fct_relevel(
      factor(race_binary_white_vs_other), "White"),
    sex = forcats::fct_relevel(factor(sex), "M"),
    age_binary_ge75 = forcats::fct_relevel(factor(age_binary_ge75), "<75"),
    lep_proxy = forcats::fct_relevel(factor(lep_proxy), "English preferred")
  )
s8 <- run_sensitivity_one(liberal,
  outcome_col = "primary_composite_favorable_icu_dc",
  sens_label = "S8: Liberal cohort")


# ---- 10. S9 — TBI severity subgroup (severe / mild) ----


# section: s9

# METHODOLOGY NOTE (SAP 12, bullet 10): Stratify the cohort by Initial GCS
# severity band and re-fit Model 1 within each band. Interpretation per
# SAP 12 final paragraph is *directional consistency*, not statistical
# significance — low-N severe TBI cells often inflate CI but should not
# reverse the sign of the gap.
s9_expected_rows <- function(d, sens_label) {
  purrr::map_dfr(names(PRIMARY_BINARY), function(cn) {
    cinfo <- PRIMARY_BINARY[[cn]]
    dd <- d
    if (!is.null(cinfo$filter_unknown))
      dd <- dplyr::filter(dd, !.data[[cinfo$filter_unknown]])
    dd <- dd |> dplyr::filter(!is.na(primary_composite_favorable_icu_dc),
                                !is.na(.data[[cinfo$var]]),
                                !is.na(initial_gcs_total))
    tibble::tibble(
      sensitivity = sens_label,
      contrast_label = cinfo$label,
      initial_gcs_total = gcs_anchors,
      delta_p = NA_real_,
      conf.low = NA_real_,
      conf.high = NA_real_,
      n = nrow(dd)
    )
  })
}

# Only the severe and mild bands are tabulated. The moderate band (GCS 9-12)
# is intentionally omitted from eTable 8: none of the four GCS anchors
# (3 / 8 / 13 / 15) falls within its observed range, so every cell would be an
# em-dash and the block would carry no information (see footnote). Dropping it
# also collapses the three former "S9-severe / -moderate / -mild" sub-blocks
# into a single, readable "S9: TBI severity subgroup" block.
s9 <- purrr::map_dfr(c("severe","mild"), function(band) {
  d <- switch(band,
    severe   = strict |> dplyr::filter(initial_gcs_total <= 8),
    mild     = strict |> dplyr::filter(initial_gcs_total >= 13))
  if (nrow(d) < 30) {
    warning(sprintf("S9 band '%s' n=%d < 30; skipped.", band, nrow(d)))
    return(NULL)
  }
  sens_label <- sprintf("S9-%s: TBI severity subgroup", band)
  expected <- s9_expected_rows(d, sens_label) |>
    dplyr::rename(n_expected = n)

  band_anchors <- gcs_anchors[gcs_anchors >= min(d$initial_gcs_total, na.rm = TRUE) &
                                gcs_anchors <= max(d$initial_gcs_total, na.rm = TRUE)]
  # Within each band, anchors outside the observed GCS range and failed fits
  # remain as em-dashes in eTable 8 instead of extrapolated model predictions
  # outside the observed band. (The length-0 guard below is defensive: the
  # moderate band that would trigger it is no longer iterated.)
  out <- if (length(band_anchors) == 0L) {
    NULL
  } else {
    run_sensitivity_one(d,
      outcome_col = "primary_composite_favorable_icu_dc",
      sens_label = sens_label,
      gcs_term = "initial_gcs_total",
      anchor_values = band_anchors)
  }
  if (is.null(out) || nrow(out) == 0L) {
    return(expected |>
      dplyr::transmute(sensitivity, contrast_label, initial_gcs_total,
                       delta_p, conf.low, conf.high, n = n_expected))
  }
  out <- out |>
    dplyr::rename(delta_p_fit = delta_p,
                  conf.low_fit = conf.low,
                  conf.high_fit = conf.high,
                  n_fit = n)
  expected |>
    dplyr::left_join(
      out,
      by = c("sensitivity", "contrast_label", "initial_gcs_total")
    ) |>
    dplyr::transmute(
      sensitivity, contrast_label, initial_gcs_total,
      delta_p = delta_p_fit,
      conf.low = conf.low_fit,
      conf.high = conf.high_fit,
      n = dplyr::coalesce(n_fit, n_expected)
    )
})

# Collapse the per-band labels into one unified S9 block. The severity is moved
# to the front of the stratification-axis label (e.g. "Severe: Female vs Male")
# so the whole subgroup analysis renders as a single merged "S9: TBI severity
# subgroup" cell rather than three separate sensitivity blocks.
s9 <- s9 |>
  dplyr::mutate(
    severity = dplyr::case_when(
      grepl("severe", sensitivity) ~ "Severe",
      grepl("mild",   sensitivity) ~ "Mild",
      TRUE                         ~ NA_character_),
    sensitivity    = "S9: TBI severity subgroup",
    contrast_label = paste0(severity, ": ", contrast_label)
  ) |>
  dplyr::select(-severity)


# ---- 10b. S11 — Clean-exam subset (exclude intubated/sedated/NMB at first ICU GCS) ----


# section: s11

# METHODOLOGY NOTE (SAP §12; Internal Review 2026-06-08): S11 isolates the
# calibration channel from the treatment/measurement channel. A first ICU GCS
# taken while the patient is intubated (verbal untestable), on a continuous
# sedative infusion (eye/motor pharmacologically suppressed), or on continuous
# neuromuscular blockade (motor mechanically fixed) does not reflect the
# neurologic exam itself. Restricting to the "clean-exam" subset tests whether
# differential calibration persists where the GCS is an unaltered exam.
#   - Complements (does NOT replace) Model 3: Model 3 *adjusts* for sedation /
#     intubation context; a mechanism-distorter cannot be recovered by
#     adjustment, so restriction is the appropriate design.
#   - Distinct from S3b (exclude untestable): S3b targets component
#     recordability; S11 targets the patient's pharmacologic / airway state.
# The three flags are point-in-time at the Initial GCS charttime (decision a/b:
# same window as the SAP; reuse initial_gcs_intubated / _sedated; initial_gcs_nmb
# is the new continuous-NMB flag added in Stage 2).
# NOTE (numbering): S10 is reserved for the code-status / WLST sensitivity in the
# master revision plan; S11 is the exposure-measurement complement to that
# outcome-decision analysis.
strict_clean_exam <- strict |>
  dplyr::filter(!initial_gcs_intubated,
                !initial_gcs_sedated,
                !initial_gcs_nmb)
cat(sprintf(paste0("S11 clean-exam subset: %d / %d retained ",
                   "(%.1f%% excluded for intubation/sedation/NMB at first ICU GCS)\n"),
            nrow(strict_clean_exam), nrow(strict),
            100 * (1 - nrow(strict_clean_exam) / nrow(strict))))
s11_raw <- run_sensitivity_one(
  strict_clean_exam,
  outcome_col = "primary_composite_favorable_icu_dc",
  sens_label  = "S11: Exclude intubated/sedated/NMB at first ICU GCS")

# RESULT NOTE: In this cohort the clean-exam restriction removes nearly all
# low-GCS support (~81% of the retained subset has GCS 13-15), because patients
# with a low GCS are largely the same patients who are intubated/sedated. The
# spline (and even linear) GCS×stratum interaction therefore hits quasi-complete
# separation and the lrm fit is singular for the sex/age/race axes; only the
# language axis converges (and is unstable). We report this honestly: scaffold
# the full 4-contrast × 4-anchor grid so the unestimable cells render as "—"
# rather than silently vanishing from eTable 8. The substantive clean-exam
# output is the selection-transparency table (eTable 11), which shows that the
# excluded subset is differential across strata — i.e., the calibration channel
# cannot be separated from the treatment/measurement channel in this cohort.
s11_grid <- tidyr::expand_grid(
  sensitivity       = "S11: Exclude intubated/sedated/NMB at first ICU GCS",
  contrast_label    = unname(vapply(PRIMARY_BINARY, `[[`, character(1), "label")),
  initial_gcs_total = as.integer(gcs_anchors)
)
s11 <- s11_grid |>
  dplyr::left_join(s11_raw, by = c("sensitivity", "contrast_label", "initial_gcs_total")) |>
  dplyr::mutate(n = tidyr::replace_na(n, nrow(strict_clean_exam)))


# ---- 11. Build eTable 8 — sensitivity row-stack ----


# section: etable-8

# ---------------------------------------------------------------------------
# What this step does: stack all sensitivity results, pivot to wide format
# (one row per sensitivity × contrast, columns = GCS anchors 3/8/13/15),
# then render a publication-quality flextable with three-line journal style.
# Why GCS 3 added: SAP §9 designates GCS 3 as an exploratory worst-severity
# anchor to summarize the severe-range end of the calibration curve (parallel
# to Stage 2's eTable 6). Including it here ensures consistency across tables.
# ---------------------------------------------------------------------------

sens_stack <- dplyr::bind_rows(s1, s2b, s3a, s3b, s3c, s4a, s4b, s4c, s5,
                                 s6a, s6b, s7, s8, s9, s11) |>
  dplyr::mutate(
    # Format: "X.X (X.X, X.X)" — sign carried naturally; units in header.
    estimate_pct = dplyr::if_else(
      is.na(delta_p) | is.na(conf.low) | is.na(conf.high),
      "—",
      sprintf("%.1f (%.1f, %.1f)",
              100 * delta_p, 100 * conf.low, 100 * conf.high)
    )
  ) |>
  dplyr::select(sensitivity, contrast_label, initial_gcs_total,
                 estimate_pct, n)

mandatory_sensitivities <- c(
  "S1: Strict outcome (GCS=15)",
  "S2b: Missing ICU-discharge GCS unfavorable",
  "S3a: U+1 (primary)",
  "S3b: Exclude untestable",
  "S3c: Multiple Imputation",
  "S4a: Linear GCS",
  "S4b: 3-bin GCS",
  "S5: E/V/M components",
  "S6a: SOFA missing-indicator",
  "S6b: SOFA complete-case",
  "S7: Day-3 LOCF",
  "S7: Day-7 LOCF",
  "S7: Day-14 LOCF",
  "S8: Liberal cohort",
  "S11: Exclude intubated/sedated/NMB at first ICU GCS"
)
missing_sensitivities <- setdiff(mandatory_sensitivities,
                                  unique(sens_stack$sensitivity))
if (length(missing_sensitivities) > 0) {
  stop("Missing mandatory sensitivity outputs: ",
       paste(missing_sensitivities, collapse = ", "))
}
# Row-count audit: each mandatory sensitivity should have 4 contrasts × up to
# 4 GCS anchors (GCS 3 may be outside the estimable range for some sensitivity
# designs, e.g., S4b 3-bin GCS). Missing anchor cells become "—" in the pivot.
mandatory_counts <- sens_stack |>
  dplyr::filter(sensitivity %in% mandatory_sensitivities) |>
  dplyr::count(sensitivity, name = "rows")
print(mandatory_counts)
low_counts <- mandatory_counts |> dplyr::filter(rows < 4L)
if (nrow(low_counts) > 0) {
  warning("Mandatory sensitivities with very few rows (< 4):\n",
          paste(sprintf("  %s: %d rows", low_counts$sensitivity, low_counts$rows),
                collapse = "\n"))
}

# Pivot: one row per (sensitivity × contrast); columns = GCS 3 / 8 / 13 / 15
etable8_wide <- sens_stack |>
  tidyr::pivot_wider(names_from  = initial_gcs_total,
                      values_from = estimate_pct,
                      names_prefix = "GCS_") |>
  # Replace any missing anchor cells (e.g. S4b moderate band) with an em-dash
  dplyr::mutate(
    dplyr::across(dplyr::starts_with("GCS_"),
                  ~ tidyr::replace_na(.x, "—"))
  ) |>
  dplyr::rename(
    `Sensitivity analysis` = sensitivity,
    `Stratification axis`  = contrast_label,
    `GCS 3`                = GCS_3,
    `GCS 8`                = GCS_8,
    `GCS 13`               = GCS_13,
    `GCS 15`               = GCS_15,
    N                      = n
  )

# Row indices where the sensitivity block changes — used for light dividers
sens_runs   <- rle(etable8_wide[["Sensitivity analysis"]])
block_ends  <- cumsum(sens_runs$lengths)
divider_rows <- block_ends[-length(block_ends)]

# Border definitions
thick <- officer::fp_border(color = "black",   width = 1.5)
thin  <- officer::fp_border(color = "black",   width = 0.75)
grey  <- officer::fp_border(color = "#AAAAAA", width = 0.5,  style = "dashed")

caption_text <- paste0(
  "eTable 8. Sensitivity and subgroup analyses (S1–S11): ",
  "standardized adjusted ΔP (percentage points, 95% CI) at ",
  "Initial GCS = 3, 8, 13, and 15 for the four primary binary ",
  "stratification axes. Values are reference-minus-comparison risk differences; ",
  "negative values indicate a higher probability of favorable outcome in the ",
  "comparison group (non-White / Female / ≥75 yr / Non-English preferred). ",
  "GCS = 3 is an exploratory worst-severity anchor (SAP§§9); ",
  "GCS 8/13/15 are clinical anchors. ",
  "95% CIs are model-based (delta-method) from the fitted coefficient covariance matrix (SAP §8.4). ",
  "N = analytic sample for each row. ",
  "— = anchor outside this sensitivity’s estimable GCS range."
)

ft8 <- flextable::flextable(etable8_wide) |>
  # Spanning sub-header over the four GCS anchor columns
  flextable::add_header_row(
    values    = c("", "", "ΔP, pp (95% CI)", ""),
    colwidths = c(1, 1, 4, 1)
  ) |>
  # ---- Three-line journal border style ----
  flextable::border_remove() |>
  flextable::hline_top(part = "header", border = thick) |>
  # Line between spanning row (i=1) and column-name row (i=2)
  flextable::hline(i = 1, part = "header", border = thin) |>
  # Line below column-name row
  flextable::hline_bottom(part = "header", border = thin) |>
  # Bottom rule of table body
  flextable::hline_bottom(part = "body", border = thick) |>
  # Light dashed dividers between sensitivity blocks
  flextable::hline(i = divider_rows, part = "body", border = grey) |>
  # ---- Merge repeated sensitivity names ----
  flextable::merge_v(j = "Sensitivity analysis", part = "body") |>
  # ---- Alignment ----
  flextable::align(part = "header", align = "center") |>
  flextable::align(j = c("Sensitivity analysis", "Stratification axis"),
                   part = "header", align = "left") |>
  flextable::align(part = "body", align = "center") |>
  flextable::align(j = c("Sensitivity analysis", "Stratification axis"),
                   part = "body", align = "left") |>
  flextable::valign(j = "Sensitivity analysis", valign = "top", part = "body") |>
  # ---- Typography ----
  flextable::bold(part = "header") |>
  flextable::bold(j = "Sensitivity analysis", part = "body") |>
  flextable::font(fontname = "Times New Roman", part = "all") |>
  flextable::fontsize(size = 9, part = "all") |>
  flextable::padding(padding.top = 3, padding.bottom = 3,
                      padding.left = 4, padding.right = 4, part = "all") |>
  # ---- Fit to page width ----
  # autofit() shrinks each column to its minimum content width first;
  # set_table_properties(width=1, layout="autofit") then tells Word to
  # stretch/shrink the whole table to fill the text-area width (= "Autofit
  # to Window").  Using both together avoids either over-wide columns or
  # a table that floats narrower than the page.
  flextable::autofit(add_w = 0, add_h = 0) |>
  flextable::set_table_properties(width = 1, layout = "autofit") |>
  flextable::add_footer_lines(values = c(
    paste0(
      "Cell values: ΔP (95% CI) in percentage points (pp). ",
      "ΔP = standardized difference in predicted probability of the favorable outcome ",
      "(alive at ICU discharge with GCS ≥13) between the index group and the reference group. ",
      "Positive values indicate a higher predicted probability in the reference group. ",
      "95% CIs are model-based (delta-method) intervals from the fitted coefficient covariance matrix (SAP §8.4)."
    ),
    paste0(
      "Reference groups — Race: White; Sex: Male; Age: <75 years; Language: English preferred."
    ),
    paste0(
      "Initial GCS anchors — GCS 3: exploratory worst-severity anchor; ",
      "GCS 8, 13, 15: prespecified clinical anchors (severe, mild–moderate, intact). ",
      "— = GCS anchor outside the estimable range for that sensitivity analysis, ",
      "or the within-subgroup model did not converge (see S9 note)."
    ),
    paste0(
      "S9 (TBI severity subgroup): rows are labeled Severe (initial GCS ≤8; ",
      "estimable at GCS 3 and 8) and Mild (initial GCS ≥13; estimable at GCS 13 ",
      "and 15). The Moderate band (initial GCS 9–12) is omitted because none of ",
      "the GCS anchors (3, 8, 13, 15) falls within its observed range, so no ",
      "anchor is estimable. Within the Mild band, the Model 1 fit did not ",
      "converge (singular Hessian) for the Race, Sex, and Age axes because ",
      "initial GCS spans only 13–15 and unfavorable outcomes are sparse; these ",
      "cells are therefore shown as —."
    ),
    paste0(
      "S11 (clean-exam subset): restricted to patients who were not intubated, not on a ",
      "continuous sedative infusion, and not on continuous neuromuscular blockade at the ",
      "first ICU GCS charttime, isolating the calibration channel from the treatment / ",
      "measurement channel. This complements (does not replace) the covariate-adjusted ",
      "Model 3 and is distinct from S3b (exclude untestable), which targets component ",
      "recordability rather than the patient's pharmacologic / airway state. In this ",
      "cohort the restriction removed nearly all low-GCS support (about four-fifths of the ",
      "retained subset had GCS 13-15, because low-GCS patients are largely the intubated / ",
      "sedated patients), so the calibration model was not estimable for the sex, age, and ",
      "race axes (quasi-complete separation; singular fit, shown as —); only the language ",
      "axis converged and its estimates are unstable. The excluded subset is differential ",
      "across strata; its composition and excluded-versus-retained balance are reported in ",
      "the clean-exam exclusion eTable. N for the non-estimable sex, age, and race rows is ",
      "the full clean-exam subset size (no model converged, so no contrast-specific sample ",
      "applies); the language N additionally excludes patients with unknown preferred language."
    ),
    paste0(
      "All rows use Model 1 covariates (age group, sex, race/ethnicity, language preference, ",
      "injury mechanism, Charlson comorbidity index) except where the sensitivity analysis ",
      "explicitly modifies the covariate set, GCS specification, or estimation approach ",
      "(see sensitivity label). N = analytic sample size for each row."
    ),
    paste0(
      "Abbreviations: CI, confidence interval; GCS, Glasgow Coma Scale; ",
      "ICU, intensive care unit; LOCF, last observation carried forward; ",
      "MI, multiple imputation; pp, percentage points; ΔP, standardized difference in predicted probability."
    )
  )) |>
  flextable::fontsize(size = 8, part = "footer") |>
  flextable::italic(part = "footer") |>
  flextable::font(fontname = "Times New Roman", part = "footer")

# ---- Selection-check sub-table (S2 descriptive) ----
ft8_selection <- s2_summary |>
  dplyr::mutate(
    pct_missing_or_incomplete_initial_gcs =
      scales::percent(pct_missing_or_incomplete_initial_gcs, accuracy = 0.1)
  ) |>
  flextable::flextable() |>
  flextable::border_remove() |>
  flextable::hline_top(part = "header",  border = thick) |>
  flextable::hline_bottom(part = "header", border = thin) |>
  flextable::hline_bottom(part = "body",   border = thick) |>
  flextable::bold(part = "header") |>
  flextable::font(fontname = "Times New Roman", part = "all") |>
  flextable::fontsize(size = 9, part = "all") |>
  flextable::autofit(add_w = 0, add_h = 0) |>
  flextable::set_table_properties(width = 1, layout = "autofit") |>
  flextable::add_footer_lines(values = c(
    paste0(
      "Denominator = eligible cohort (G1-G9) before the Initial GCS completeness gate (G10); ",
      "missing/incomplete = eligible patients without a complete Initial GCS. ",
      "Descriptive only; not an inferential test."
    ),
    "Abbreviations: GCS, Glasgow Coma Scale; ICU, intensive care unit."
  )) |>
  flextable::fontsize(size = 8, part = "footer") |>
  flextable::italic(part = "footer") |>
  flextable::font(fontname = "Times New Roman", part = "footer")

flextable::save_as_docx(
  ft8,
  path = file.path(dirs$tables, "etable_8.docx")
)
saveRDS(sens_stack, file.path(dirs$models, "stage4_sens_stack.rds"))
cat(sprintf("eTable 8 rows (sensitivity × contrast × GCS anchor): %d\n",
            nrow(sens_stack)))
ft8


# ---- 12. eFigure 10 — Untestable handling forest ----


# section: efigure-3

# WHAT: Forest plot dedicated to S3 (U+1 / Exclude / MI), 3-panel by GCS
# anchor 8/13/15, with one row per contrast × strategy.
# WHY: Untestable handling is the single most consequential analytic choice
# in this cohort because intubated patients (the highest-risk subgroup) are
# the ones most likely to have untestable verbal scores.
s3_all <- dplyr::bind_rows(s3a, s3b, s3c) |>
  dplyr::mutate(
    # Order the contrast axis Sex, Age, Race, Language (patient-level first,
    # then the axes more likely mediated by care and context).
    # With fct_rev() in the plot, the first level (Sex) is drawn at the TOP.
    contrast_label = factor(contrast_label,
                            levels = c("Sex: Female vs Male",
                                       "Age: ≥75 vs <75",
                                       "Race: non-White vs White",
                                       "Language: Non-English vs English preferred")),
    strategy = factor(stringr::str_remove(sensitivity, "^S3[abc]: "),
                       levels = c("U+1 (primary)", "Exclude untestable",
                                  "Multiple Imputation")),
    gcs_label = factor(sprintf("GCS = %d", initial_gcs_total),
                        levels = sprintf("GCS = %d", c(8, 13, 15))))

efig10 <- ggplot(s3_all,
                 aes(y = forcats::fct_rev(contrast_label),
                     x = 100 * delta_p,
                     xmin = 100 * conf.low,
                     xmax = 100 * conf.high,
                     color = strategy)) +
  geom_vline(xintercept = 0, linewidth = 0.4, color = "grey50") +
  geom_errorbarh(position = ggplot2::position_dodge(width = 0.6),
                  height = 0.25, linewidth = 0.5) +
  geom_point(position = ggplot2::position_dodge(width = 0.6), size = 2.2) +
  facet_wrap(~ gcs_label, ncol = 3) +
  scale_color_manual(values = palette_sensitivity_strategy) +
  labs(x = "Standardized adjusted ΔP (percentage points; non-ref minus ref)",
       y = NULL, color = "Untestable strategy",
       title = "eFigure 10. Untestable GCS handling — sensitivity at GCS 8/13/15",
       caption = paste("ΔP from RCS-logistic Model 1 g-computation; delta-method 95% CIs",
                        "(MI within-imputation SE pooled per Rubin's rules; m=20, mice PMM).",
                        "Negative ΔP favors the reference group.")) +
  theme_gcs2() + theme(legend.position = "bottom")
save_analysis_figure(efig10, "efigure_10", width = 11, height = 5)
efig10


# ---- 13. Self-check ----


# section: self-check

expected <- c(
  file.path(dirs$tables,  "etable_8.docx"),
  file.path(dirs$figures, "efigure_10.pdf"),
  file.path(dirs$figures, "efigure_10.png"),
  file.path(dirs$models,  "stage4_sens_stack.rds")
)
chk <- data.frame(file = basename(expected),
                  exists = file.exists(expected),
                  size = file.info(expected)$size)
print(chk)
stopifnot(all(chk$exists), all(chk$size > 1000, na.rm = TRUE))

cat(sprintf("Stage 4 sensitivities completed: S1 rows=%d, S2b=%d, S3a=%d, S3b=%d, S3c=%d, ",
            nrow(s1), nrow(s2b), nrow(s3a), nrow(s3b), nrow(s3c)))
cat(sprintf("S4a=%d, S4b=%d, S4c=%d, S5=%d, S6a=%d, S6b=%d, S7=%d, S8=%d, S9=%d, S11=%d\n",
            nrow(s4a), nrow(s4b), nrow(s4c %||% data.frame()), nrow(s5),
            nrow(s6a), nrow(s6b), nrow(s7), nrow(s8), nrow(s9), nrow(s11)))
cat("Stage 4 self-check: PASS\n")
