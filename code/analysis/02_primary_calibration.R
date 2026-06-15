# GCS2.0 Paper 1 Analysis — Stage 2: Primary calibration analysis


# ---- What this stage does ----

# This is the **main analytic stage** for Paper 1. We fit logistic regression
# models predicting the favorable composite outcome (alive at ICU discharge AND
# GCS total >= 13) as a function of Initial GCS, with progressive adjustment for
# case-mix, acute physiology, and treatment context. For each of the four
# primary binary stratification contrasts (race, sex, age, language) we estimate
# the **standardized adjusted difference in probability (ΔP)** of favorable
# outcome between groups at fixed Initial GCS anchor values (3, 8, 13, 15).
# GCS 8/13/15 are clinical anchors; GCS 3 is an exploratory worst-severity
# anchor added to summarize the severe end of the curve.

# **Why standardized ΔP?** SAP Section 9 frames the fairness audit on the
# probability scale: "what is the absolute percentage-point gap in favorable
# outcome between groups at the SAME Initial GCS value, after standardizing
# covariate distributions?" This is more interpretable than an odds ratio for
# clinicians and stakeholders. Computation uses g-computation via
# `marginaleffects::avg_predictions()` on a counterfactual grid, integrating
# predictions over the cohort's empirical covariate distribution.

# **Reference**: Hernán MA, Robins JM. *Causal Inference: What If*, Ch 13;
# Harrell FE. *Regression Modeling Strategies* 2nd ed., Ch 10.


# section: setup

# ---------------------------------------------------------------------------
# What this step does: load packages, source helpers, set seed, read the
# pre-prepared strict cohort frame from Stage 0.
# Why: Models 0-3 all use the strict cohort. Liberal cohort is for S8
# sensitivity (Stage 4 only).
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(forcats); library(stringr)
  library(arrow); library(ggplot2); library(cowplot); library(scales)
  library(rms); library(marginaleffects); library(sandwich)
  library(gtsummary); library(flextable); library(officer); library(ggforce)
  library(rlang)   # for !! and := dynamic argument names in datagrid()
  library(purrr)   # map_dfr functional iteration over (contrast, model) pairs
})
here::i_am("code/analysis/02_primary_calibration.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
source(here::here("code/analysis/R/theme_gcs2.R"))
set.seed(20260518)

dirs   <- out_dirs()
strict <- readRDS(file.path(dirs$models, "prep_strict_cohort.rds"))

# Coerce primary outcome to integer 0/1 for rms::lrm.
# Note: NA outcome rows (survivor without discharge GCS) are excluded from
# primary analysis per SAP Section 8.3.
strict_model_data <- strict |>
  dplyr::filter(!is.na(primary_composite_favorable_icu_dc)) |>
  dplyr::mutate(
    y = as.integer(primary_composite_favorable_icu_dc),
    # Recode the legacy ASCII age label (">=75") stored in prep_strict_cohort.rds
    # to the Unicode form ("≥75") used throughout the manuscript and the
    # exploratory display level_order (mirrors 00_analysis_setup.R; the
    # upstream parquet/RDS has not yet been regenerated). Doing it once here
    # keeps every Stage 2 model fit and marginaleffects datagrid on the same
    # factor levels — without this, build_exploratory_curve() passes "≥75" to a
    # model fit on ">=75" data and datagrid() errors on the mismatch. Idempotent:
    # if the column is already "≥75", recode() leaves it unchanged.
    age_group_4cat = forcats::fct_relevel(
      factor(dplyr::recode(as.character(age_group_4cat), ">=75" = "≥75")),
      "18-44", "45-64", "65-74", "≥75"
    )
  )

cat(sprintf("Modelling cohort (strict, non-NA outcome): %d rows\n",
            nrow(strict_model_data)))
cat(sprintf("Favorable: %d / %d (%s)\n",
            sum(strict_model_data$y), nrow(strict_model_data),
            fmt_pct(mean(strict_model_data$y))))


# ---- 1. Formula builder for Models 0-3 across binary contrasts ----


# section: formula-builder

# ---------------------------------------------------------------------------
# What this step does: build the regression formula for each (Model n,
# stratum_var) combination, ensuring the stratum variable is not double-
# included as both an interaction term and a main covariate.
# Why: SAP Sections 8-9 specify Models 0/1/2/3 with cumulative adjustment.
# Model 0 = unadjusted (only the spline interaction).
# Model 1 = + baseline case-mix (age_group_4cat, sex, race_5cat,
#           language_3cat, mechanism, charlson_index).
# Model 2 = Model 1 + sofa_no_gcs (first 24h ICU acute physiology).
# Model 3 = Model 2 + sedation_context_at_initial_gcs + intubation_timing_category.
#
# Implementation: When the stratum is, e.g., race_binary_white_vs_other, we
# exclude race_5cat from the covariate set (otherwise the stratum information
# would be partially absorbed by the covariate, leaving no group contrast to
# estimate).
# ---------------------------------------------------------------------------

build_formula <- function(model_n, stratum_var,
                          outcome = "y",
                          spline_var = "initial_gcs_total",
                          spline_knots = 4) {
  spline_term <- sprintf("rcs(%s, %d)", spline_var, spline_knots)
  m1_covs <- c("age_group_4cat", "sex", "race_5cat", "language_3cat",
               "mechanism", "charlson_index")
  m2_covs <- c(m1_covs, "sofa_no_gcs")
  m3_covs <- c(m2_covs, "sedation_context_at_initial_gcs",
               "intubation_timing_category")

  covs <- switch(model_n,
    "M0" = character(0),
    "M1" = m1_covs,
    "M2" = m2_covs,
    "M3" = m3_covs,
    stop("Unknown model_n: ", model_n)
  )

  # Drop the stratum-related covariate so we don't double-include it.
  # Why: e.g., for stratum = race_binary_white_vs_other, race_5cat carries the
  # same information; including both inflates the design matrix and obscures
  # the contrast we are trying to estimate.
  drops <- list(
    "race_binary_white_vs_other" = "race_5cat",
    "race_5cat"                  = "race_5cat",
    "sex"                        = "sex",
    "age_binary_ge75"            = "age_group_4cat",
    "age_group_4cat"             = "age_group_4cat",
    "lep_proxy"                  = "language_3cat"
  )
  if (stratum_var %in% names(drops)) {
    covs <- setdiff(covs, drops[[stratum_var]])
  }

  rhs <- paste0(spline_term, " * ", stratum_var)
  if (length(covs) > 0) rhs <- paste(rhs, paste(covs, collapse = " + "), sep = " + ")
  as.formula(paste(outcome, "~", rhs))
}

# Sanity demo: print the four model formulas for race_binary contrast
for (m in c("M0","M1","M2","M3")) {
  cat(sprintf("\n%s formula (race_binary contrast):\n", m))
  cat("  ", deparse1(build_formula(m, "race_binary_white_vs_other")), "\n")
}


# ---- 2. Fit Models 0-3 across all 4 primary binary contrasts ----


# section: fit-primary-models

# ---------------------------------------------------------------------------
# What this step does: fit Models 0/1/2/3 for each of the four primary
# binary stratification contrasts (16 fits total) and archive them as .rds.
# Why: 16 fits = small enough to keep in memory; saved to disk so Stage 5
# (IPW sensitivity) and Stage 7 (manuscript assembly) can re-use.
# Each fit uses rms::lrm via fit_lrm_safe() which falls back from 4 to 3
# knots if needed.
# ---------------------------------------------------------------------------

primary_contrasts <- list(
  race     = list(var = "race_binary_white_vs_other",
                  filter_expr = quote(!race_unknown),
                  label = "Race (White vs non-White)"),
  sex      = list(var = "sex",
                  filter_expr = NULL,
                  label = "Sex (Male vs Female)"),
  age      = list(var = "age_binary_ge75",
                  filter_expr = NULL,
                  label = "Age (≥75 vs <75)"),
  language = list(var = "lep_proxy",
                  filter_expr = quote(!language_unknown),
                  label = "Preferred language (Non-English vs English)")
)

models <- list()
for (cname in names(primary_contrasts)) {
  cinfo <- primary_contrasts[[cname]]
  d <- strict_model_data
  if (!is.null(cinfo$filter_expr)) d <- dplyr::filter(d, !!cinfo$filter_expr)
  d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))

  cat(sprintf("\n=== Fitting models for %s (n=%d) ===\n", cinfo$label, nrow(d)))
  for (m in c("M0","M1","M2","M3")) {
    fml <- build_formula(m, cinfo$var)
    fit <- fit_lrm_safe(fml, data = d)
    models[[paste(cname, m, sep = "_")]] <- list(
      fit = fit, data = d, contrast = cname, model = m,
      knots_used = attr(fit, "knots_used"), label = cinfo$label
    )
    save_model(fit, name = paste(cname, m, sep = "_"), stage_label = "stage2")
    cat(sprintf("  %s: knots=%d, n=%d\n", m, attr(fit, "knots_used"),
                fit$stats["Obs"]))
  }
}
cat(sprintf("\nTotal models fitted: %d\n", length(models)))


# ---- 2b. Global interaction LRT tests (SAP Section 8.2 — primary hypothesis test) ----


# section: global-lrt

# METHODOLOGY NOTE (SAP Section 8.2): the prespecified PRIMARY HYPOTHESIS
# TEST for differential calibration is the global likelihood-ratio test
# comparing:
#   Reduced model: f(GCS) + stratum + covariates
#   Full model:    f(GCS) + stratum + f(GCS) * stratum + covariates
# Both models share the same covariate set; they differ only in whether the
# GCS-by-stratum interaction is allowed. A small p-value is evidence that
# calibration of P(favorable | GCS) varies across stratum levels — i.e.
# differential calibration.
#
# Model series:
#   M0 — unadjusted (no covariates). Reduced = f(GCS) + stratum.
#        Reported for transparency only. The M0 interaction conflates true
#        differential calibration with unadjusted case-mix imbalance across
#        strata, so it should NOT be interpreted as a fairness test in the
#        SAP §8.2 sense.
#   M1 — + baseline case-mix. HEADLINE p-value cited in the manuscript.
#   M2 — M1 + sofa_no_gcs (acute physiology). Sensitivity layer.
#   M3 — M2 + sedation / intubation context. Sensitivity layer.

build_reduced_formula <- function(model_key, stratum_var) {
  # Reduced: drop the interaction term but keep the stratum main effect.
  # Same covariate set as the corresponding full model (covariates are
  # untouched; only f(GCS):stratum is removed).
  drops <- switch(stratum_var,
    race_binary_white_vs_other = "race_5cat",
    age_binary_ge75            = "age_group_4cat",
    sex                        = "sex",
    lep_proxy                  = "language_3cat",
    character(0))
  covs <- switch(model_key,
    "M0" = character(0),
    "M1" = c("age_group_4cat","sex","race_5cat","language_3cat","mechanism",
             "charlson_index"),
    "M2" = c("age_group_4cat","sex","race_5cat","language_3cat","mechanism",
             "charlson_index","sofa_no_gcs"),
    "M3" = c("age_group_4cat","sex","race_5cat","language_3cat","mechanism",
             "charlson_index","sofa_no_gcs",
             "sedation_context_at_initial_gcs","intubation_timing_category"),
    stop("Unknown model_key: ", model_key))
  covs <- setdiff(covs, drops)
  rhs <- paste(c("rcs(initial_gcs_total, 4)", stratum_var, covs),
                collapse = " + ")
  as.formula(paste("y ~", rhs))
}

lrt_rows <- purrr::map_dfr(names(primary_contrasts), function(cname) {
  cinfo <- primary_contrasts[[cname]]
  purrr::map_dfr(c("M0","M1","M2","M3"), function(mk) {
    full <- models[[paste(cname, mk, sep = "_")]]$fit
    d    <- models[[paste(cname, mk, sep = "_")]]$data
    fml_red <- build_reduced_formula(mk, cinfo$var)
    reduced <- tryCatch(fit_lrm_safe(fml_red, data = d),
                        error = function(e) NULL)
    if (is.null(reduced)) return(NULL)
    # Compute LRT manually from the rms::lrm deviance vector. lrm objects
    # store deviance = c(null_deviance, model_deviance); chi-square is the
    # difference between reduced and full model deviances, df is the
    # parameter-count difference. rms::lrtest() is silently incompatible
    # with our fit objects (returns length-0 stats), so we use the explicit
    # deviance arithmetic below — this is the same quantity lrtest() would
    # return when it works.
    chi <- reduced$deviance[length(reduced$deviance)] -
            full$deviance[length(full$deviance)]
    df_diff <- length(full$coef) - length(reduced$coef)
    p <- pchisq(chi, df_diff, lower.tail = FALSE)
    tibble::tibble(
      contrast_label = cinfo$label,
      model = mk,
      chisq = chi,
      df    = df_diff,
      p_value = p
    )
  })
})
print(lrt_rows)
saveRDS(lrt_rows, file.path(dirs$models, "stage2_global_lrt.rds"))


# ---- 3. Standardized predicted probability curves (for Figure 3) ----


# section: predicted-curves

# ---------------------------------------------------------------------------
# What this step does: for each (contrast, Model) pair, compute the
# standardized predicted probability of favorable outcome at each integer
# GCS value (3 through 15) for each stratum level.
# Why: Figure 2 displays these curves with 95% CI ribbons in the top row
# of its 2x2 panel grid (one panel per binary contrast).
# Implementation: marginaleffects::avg_predictions averages predictions over
# the cohort distribution of covariates (g-computation, SAP Section 9).
# ---------------------------------------------------------------------------

gcs_grid <- 3:15

# Helper: build a datagrid call without tidyeval gymnastics. The dynamic
# variable name is set via setNames() on a list, which marginaleffects::datagrid
# handles cleanly.
make_datagrid <- function(fit, gcs_values, stratum_var, stratum_levels) {
  args <- list(initial_gcs_total = gcs_values)
  args[[stratum_var]] <- stratum_levels
  args$grid_type <- "counterfactual"
  args$model     <- fit
  do.call(marginaleffects::datagrid, args)
}

# METHODOLOGY NOTE on CIs (applies to all marginaleffects calls in Stage 2):
# SAP §8.4 prescribes model-based / delta-method 95% CIs for the unweighted
# analysis, and reserves robust sandwich variance for weighted analyses
# (Stage 5 IPW, where survey::svyglm provides genuine sandwich SE). We
# therefore do NOT pass `vcov = "HC3"` to marginaleffects here — rms::lrm
# objects are not dispatched by sandwich::vcovHC anyway, so the argument
# would be silently ignored and emit a warning. Leaving `vcov` unset uses
# marginaleffects' default = delta-method on the model's Fisher-information
# vcov, which is exactly what SAP §8.4 requests.
#
# METHODOLOGY NOTE on link-scale CI back-transformation (curves_df only):
# For predicted probabilities, we compute the delta-method CI on the LOGIT
# (link) scale and back-transform with plogis(). This is statistically
# preferable to response-scale delta method because:
#   (1) the logit is the natural parameter scale where SE are approximately
#       normal even near the [0,1] boundary;
#   (2) plogis() is monotone, so the back-transformed CI preserves coverage
#       and is automatically bounded in [0,1] — no ad-hoc clipping needed;
#   (3) it avoids the boundary artifact where response-scale delta method
#       produces conf.high > 1 for small cells with near-perfect outcomes
#       (e.g., Non-English at GCS 11-15), which ggplot would silently drop.
# avg_comparisons() calls for ΔP below remain on the response scale because
# ΔP = P_a - P_ref is a *difference* of probabilities, not a probability;
# the difference of logits would be the log odds-ratio, a different
# estimand. ΔP figures do not pin their y-axis to [-1,1] so the boundary
# artifact does not arise visually.
curves_df <- purrr::map_dfr(names(models), function(key) {
  m  <- models[[key]]
  stratum_var <- primary_contrasts[[m$contrast]]$var
  stratum_levels <- levels(m$data[[stratum_var]])
  pred <- tryCatch({
    marginaleffects::avg_predictions(
      m$fit,
      newdata = make_datagrid(m$fit, gcs_grid, stratum_var, stratum_levels),
      by = c("initial_gcs_total", stratum_var),
      # rms::lrm dispatches `type = "lp"` for linear predictor (= logit
      # scale). For glm / svyglm the equivalent is `type = "link"`. See
      # marginaleffects' lrm support; the allowed set is {fitted, lp, mean}.
      type = "lp"
    )
  }, error = function(e) {
    message(sprintf("avg_predictions failed for %s: %s", key, conditionMessage(e)))
    NULL
  })
  if (is.null(pred)) return(NULL)
  tibble::tibble(
    contrast = m$contrast,
    contrast_label = m$label,
    model = m$model,
    initial_gcs_total = pred$initial_gcs_total,
    stratum_level = as.character(pred[[stratum_var]]),
    # plogis() back-transform: logit -> probability. Monotone, so CI
    # coverage is preserved and bounds are automatically in [0, 1].
    estimate  = plogis(pred$estimate),
    conf.low  = plogis(pred$conf.low),
    conf.high = plogis(pred$conf.high)
  )
})

cat(sprintf("Predicted curves rows: %d\n", nrow(curves_df)))
head(curves_df, 10)


# ---- 4. Standardized ΔP at clinical anchors (for Figure 4 + eTable 7) ----


# section: delta-p-anchors

# ---------------------------------------------------------------------------
# What this step does: compute the standardized risk-difference ΔP between
# the two levels of each binary contrast at fixed GCS anchors 3, 8, 13, and 15
# (SAP Section 9). GCS 8/13/15 are clinical anchors; GCS 3 is an exploratory
# worst-severity anchor for severe-range calibration signals.
# Important: these are NOT analyses restricted to patients observed at exactly
# GCS 3, 8, 13, or 15. We fit each model in the full eligible
# contrast-specific cohort, then use a counterfactual datagrid that sets
# initial_gcs_total to the anchor value while averaging over the model's
# empirical covariate distribution.
# These are the headline effect sizes for Paper 1.
# Why: Forest plots of ΔP across (contrast × anchor × model) are the most
# compact and interpretable summary of the fairness audit.
# ---------------------------------------------------------------------------

gcs_anchors <- c(3L, 8L, 13L, 15L)

# Helper: datagrid for fixed GCS anchors, no dynamic stratum var (used by
# avg_comparisons which itself iterates over the stratum levels via `variables`).
make_anchor_datagrid <- function(fit, gcs_values) {
  marginaleffects::datagrid(
    initial_gcs_total = gcs_values,
    grid_type = "counterfactual",
    model = fit
  )
}

deltas_df <- purrr::map_dfr(names(models), function(key) {
  m <- models[[key]]
  stratum_var <- primary_contrasts[[m$contrast]]$var
  cmp <- tryCatch({
    marginaleffects::avg_comparisons(
      m$fit,
      variables = setNames(list("revpairwise"), stratum_var),
      newdata = make_anchor_datagrid(m$fit, gcs_anchors),
      by = "initial_gcs_total"
    )
  }, error = function(e) {
    message(sprintf("avg_comparisons failed for %s: %s", key, conditionMessage(e)))
    NULL
  })
  if (is.null(cmp)) return(NULL)
  tibble::tibble(
    contrast = m$contrast,
    contrast_label = m$label,
    model = m$model,
    gcs_anchor = cmp$initial_gcs_total,
    contrast_text = cmp$contrast,
    delta_p = cmp$estimate,
    delta_se = cmp$std.error,
    conf.low = cmp$conf.low,
    conf.high = cmp$conf.high,
    p_value = cmp$p.value
  )
})

cat(sprintf("Delta P rows: %d (expected 4 contrasts * 3 anchors * 4 models = 48)\n",
            nrow(deltas_df)))
head(deltas_df, 12)


# ---- 5. Figure 3 — 2×2 panel calibration + ΔP ----


# section: figure-2-observed-data

# Figure 2 is deliberately anchored in observed unadjusted calibration.
# We therefore compute (a) cell-level observed proportions with Wilson 95%
# intervals and (b) observed reference-minus-comparison risk differences,
# matching marginaleffects::revpairwise used for the M0 smoother.
figure2_observed <- purrr::map_dfr(names(primary_contrasts), function(cname) {
  cinfo <- primary_contrasts[[cname]]
  d <- strict_model_data
  if (!is.null(cinfo$filter_expr)) d <- dplyr::filter(d, !!cinfo$filter_expr)
  d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))
  obs <- d |>
    dplyr::filter(!is.na(.data[[cinfo$var]])) |>
    dplyr::count(initial_gcs_total, stratum_level = .data[[cinfo$var]],
                 y, name = "n_y") |>
    tidyr::pivot_wider(names_from = y, values_from = n_y, values_fill = 0,
                       names_prefix = "y_") |>
    dplyr::mutate(
      n = y_0 + y_1,
      events = y_1,
      estimate = events / n,
      contrast = cname,
      contrast_label = cinfo$label,
      low_support = n < 10
    )
  dplyr::bind_cols(obs, wilson_ci(obs$events, obs$n))
})

figure2_observed_gap <- purrr::map_dfr(names(primary_contrasts), function(cname) {
  cinfo <- primary_contrasts[[cname]]
  d <- figure2_observed |> dplyr::filter(contrast == cname)
  lvls <- levels(models[[paste(cname, "M0", sep = "_")]]$data[[cinfo$var]])
  ref <- lvls[1]
  cmp <- lvls[2]
  wide <- d |>
    dplyr::select(initial_gcs_total, stratum_level, estimate, n) |>
    tidyr::pivot_wider(names_from = stratum_level,
                       values_from = c(estimate, n))
  est_cmp <- wide[[paste0("estimate_", cmp)]]
  est_ref <- wide[[paste0("estimate_", ref)]]
  n_cmp <- wide[[paste0("n_", cmp)]]
  n_ref <- wide[[paste0("n_", ref)]]
  se <- sqrt(est_cmp * (1 - est_cmp) / n_cmp + est_ref * (1 - est_ref) / n_ref)
  tibble::tibble(
    contrast = cname,
    contrast_label = cinfo$label,
    initial_gcs_total = wide$initial_gcs_total,
    delta_p = est_ref - est_cmp,
    conf.low = delta_p - 1.96 * se,
    conf.high = delta_p + 1.96 * se,
    low_support = pmin(n_cmp, n_ref, na.rm = TRUE) < 10
  ) |>
    dplyr::filter(is.finite(delta_p), is.finite(conf.low), is.finite(conf.high))
})

figure2_gap_m0 <- purrr::map_dfr(names(primary_contrasts), function(cname) {
  m <- models[[paste(cname, "M0", sep = "_")]]
  stratum_var <- primary_contrasts[[m$contrast]]$var
  cmp <- tryCatch(
    marginaleffects::avg_comparisons(
      m$fit,
      variables = setNames(list("revpairwise"), stratum_var),
      newdata = make_anchor_datagrid(m$fit, gcs_grid),
      by = "initial_gcs_total"
    ),
    error = function(e) {
      warning(sprintf("Figure 2 M0 gap failed for %s: %s", cname,
                      conditionMessage(e)))
      NULL
    }
  )
  if (is.null(cmp)) return(NULL)
  tibble::tibble(
    contrast = cname,
    contrast_label = m$label,
    initial_gcs_total = cmp$initial_gcs_total,
    delta_p = cmp$estimate,
    conf.low = cmp$conf.low,
    conf.high = cmp$conf.high
  )
})



# section: figure-2-calibration

# ---------------------------------------------------------------------------
# What this step does: build the 2x2 panel figure. Each panel = one binary
# stratum (race / sex / age / language). Top row: predicted P(favorable) vs
# Initial GCS for each stratum level (with 95% CI ribbon). Bottom row of the
# manuscript will be the forest plot (Figure 3); within Figure 2 we use a
# single row layout.
#
# Why this layout: SAP Section 9 prescribes Figure 2 as a calibration panel
# showing whether predicted P(favorable | g, group) tracks across strata at
# the same Initial GCS. Clinical bands (severe/moderate/mild) shaded in the
# background give readers a quick severity reference.
# ---------------------------------------------------------------------------

# METHODOLOGY NOTE (SAP Section 7): Figure 2 displays unadjusted observed
# calibration. Dots are observed cell proportions (size = cell N), vertical
# bars are Wilson 95% CIs, and faint/small-support points mark n < 10.
# Model 0 curves/gaps are overlaid only as smoothing aids. Adjusted Model 1+
# standardized gaps are summarized in Figure 3 and eTable 6/7.
curves_m0 <- curves_df |> dplyr::filter(model == "M0")
contrast_order <- c("sex","age","race","language")

# KM-style "numbers at risk" strip rendering helper. Used as the bottom row
# of each panel for both Figure 2 (this step) and the Figure 2 variant
# (§5b). Defined here so §5 uses the same helper without forward reference.
make_numbers_strip <- function(obs_data, gcs_grid, pal) {
  # Expand to the full (GCS x stratum) grid so missing cells render as "—"
  # rather than silently disappearing — important for honest reporting in
  # contrasts like language where Non-English cells can be absent at some
  # GCS values.
  lvls <- levels(factor(obs_data$stratum_level))
  full <- tidyr::expand_grid(
    initial_gcs_total = gcs_grid,
    stratum_level     = lvls
  ) |>
    dplyr::left_join(
      obs_data |> dplyr::select(initial_gcs_total, stratum_level, events, n),
      by = c("initial_gcs_total", "stratum_level")
    ) |>
    dplyr::mutate(
      label = dplyr::if_else(is.na(n), "—",
                             sprintf("%d/%d", events, n)),
      # Reverse the factor order so the upper stratum row in the table
      # matches the legend order in the curve panel above.
      stratum_level = factor(stratum_level, levels = rev(lvls))
    )

  ggplot(full, aes(x = initial_gcs_total, y = stratum_level,
                   label = label, color = stratum_level)) +
    geom_text(size = 2.4) +
    scale_color_manual(values = pal, na.value = "grey60", guide = "none") +
    scale_x_continuous(breaks = gcs_grid, limits = c(2.5, 15.5),
                       expand = c(0, 0)) +
    scale_y_discrete(expand = expansion(add = 0.5)) +
    labs(x = "Initial GCS total", y = NULL,
         caption = "Cells: N favorable / N total. '—' = no patients in cell.") +
    theme_gcs2() +
    theme(
      panel.grid       = element_blank(),
      panel.background = element_blank(),
      axis.text.y      = element_text(size = 7, color = "grey25"),
      axis.text.x      = element_text(size = 7),
      axis.title.x     = element_text(size = 8),
      axis.ticks       = element_blank(),
      plot.caption     = element_text(size = 7, hjust = 0, color = "grey40")
    )
}

panels <- purrr::map(contrast_order, function(cname) {
  panel_data <- curves_m0 |> dplyr::filter(contrast == cname)
  obs_data <- figure2_observed |> dplyr::filter(contrast == cname)
  gap_data <- figure2_gap_m0 |> dplyr::filter(contrast == cname)
  obs_gap <- figure2_observed_gap |> dplyr::filter(contrast == cname)
  pal_name <- switch(cname,
                     "race" = "race", "sex" = "sex",
                     "age" = "age_binary", "language" = "lep_proxy")
  pal <- palette_strata[[pal_name]]

  p_top <- ggplot(panel_data, aes(x = initial_gcs_total, y = estimate,
                                  color = stratum_level, fill = stratum_level,
                                  linetype = stratum_level, shape = stratum_level)) +
    ggplot2::annotate("rect",
      xmin = c(2.5, 8.5, 12.5), xmax = c(8.5, 12.5, 15.5),
      ymin = -Inf, ymax = Inf,
      fill = c("#FBE9E7","#FFF8E1","#E8F5E9"), alpha = 0.4) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
                alpha = 0.20, color = NA) +
    geom_line(linewidth = 0.7) +
    geom_errorbar(data = obs_data,
                  aes(ymin = conf.low, ymax = conf.high,
                      alpha = !low_support),
                  width = 0.12, linewidth = 0.35,
                  inherit.aes = TRUE) +
    geom_point(data = obs_data,
               aes(size = n, alpha = !low_support),
               stroke = 0.2, inherit.aes = TRUE) +
    scale_color_manual(values = pal, na.value = "grey60") +
    scale_fill_manual(values = pal, na.value = "grey60") +
    scale_alpha_manual(values = c(`FALSE` = 0.35, `TRUE` = 1), guide = "none") +
    scale_size_continuous(range = c(1.2, 3.8), guide = "none") +
    scale_x_continuous(breaks = gcs_grid, limits = c(2.5, 15.5),
                       expand = c(0, 0)) +
    # Use coord_cartesian(ylim=) rather than scale_y_continuous(limits=).
    # The CIs in curves_df are already naturally in [0,1] because we
    # back-transform from the logit scale via plogis() in Section 3;
    # coord_cartesian guards against future code paths that might
    # re-introduce response-scale CIs.
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       breaks = seq(0, 1, by = 0.25),
                       expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1), clip = "on") +
    labs(title = primary_contrasts[[cname]]$label,
         x = NULL,
         y = "Observed P(favorable)",
         color = NULL, fill = NULL,
         linetype = NULL, shape = NULL) +
    theme_gcs2() +
    theme(legend.position      = c(0.98, 0.02),
          legend.justification = c(1, 0),
          legend.direction     = "vertical",
          legend.background    = element_rect(fill = scales::alpha("white", 0.75),
                                              color = NA),
          plot.title           = element_text(size = 10),
          axis.text.x          = element_blank(),
          axis.ticks.x         = element_blank())

  p_gap <- ggplot(gap_data,
                  aes(x = initial_gcs_total, y = delta_p * 100)) +
    geom_hline(yintercept = 0, color = "grey45", linetype = "dashed") +
    geom_ribbon(aes(ymin = conf.low * 100, ymax = conf.high * 100),
                fill = "grey70", alpha = 0.35) +
    geom_line(color = "grey20", linewidth = 0.7) +
    geom_errorbar(data = obs_gap,
                  aes(ymin = conf.low * 100, ymax = conf.high * 100,
                      alpha = !low_support),
                  width = 0.12, color = "grey25", linewidth = 0.3) +
    geom_point(data = obs_gap,
               aes(alpha = !low_support),
               color = "grey10", size = 1.5) +
    scale_alpha_manual(values = c(`FALSE` = 0.35, `TRUE` = 1), guide = "none") +
    scale_x_continuous(breaks = gcs_grid, limits = c(2.5, 15.5),
                       expand = c(0, 0)) +
    labs(x = NULL,
         y = "Unadjusted ΔP, pp") +
    theme_gcs2() +
    theme(legend.position = "none",
          axis.text.x     = element_blank(),
          axis.ticks.x    = element_blank())

  p_table <- make_numbers_strip(obs_data, gcs_grid, pal)

  cowplot::plot_grid(p_top, p_gap, p_table, ncol = 1, align = "v",
                     axis = "lr",
                     rel_heights = c(3, 1.2, 1))
})

# Calibration money shot = Figure 3 in the manuscript (Descriptive -> Inference
# renumber, 2026-06). Formerly figure_2.
figure_3 <- cowplot::plot_grid(plotlist = panels, ncol = 2, labels = "AUTO",
                                label_size = 12)

save_analysis_figure(figure_3, "figure_3", width = 11, height = 12)
figure_3



# > **Figure 2 model provenance.** All four panels (A–D) display the
# > **unadjusted Model 0** fit (`y ~ rcs(initial_gcs_total, 4) * stratum`).
# > Solid lines and shaded ribbons are M0 predicted probabilities with
# > delta-method 95% CIs (clipped to [0, 1]); dots are observed cell
# > proportions sized by cell N with Wilson 95% CI bars; lower mini-panel
# > shows the M0 unadjusted ΔP across GCS. Adjusted Models 1–3 are not
# > shown here — those appear in Figure 3 (forest) and eTable 6 (numeric).
# >
# > **Why M0 and not Model 1+ here.** SAP §7 prescribes Figure 2 as the
# > *primary unadjusted calibration display*: the role of this figure is
# > to communicate the **observed bedside reality** a clinician would see
# > at GCS = g — i.e., "among real patients with this GCS, what fraction
# > of each stratum survived favorably?" Adjusting for case-mix at this
# > stage would obscure exactly that signal. M0 here is therefore a
# > **visual smoother** over the noisy cell-level dots (SAP §7, "model-
# > smoothed unadjusted curves may be overlaid using the same spline
# > structure as Model 0"), *not* an inferential model. The inferential
# > question — "do these gaps persist after adjusting for measured case-
# > mix (age, sex, mechanism, comorbidity, SOFA, sedation)?" — is the
# > remit of Models 1–3 and is answered in Figure 3 + eTable 6. Showing
# > both layers (raw signal in Figure 2, adjusted standardized gaps in
# > Figure 3) lets readers separate **what is observed** from **what
# > survives adjustment**, which is the core epistemic structure of the
# > fairness audit (SAP §11.1).

# ---- 5b. Figure 3 variant (DROPPED, not saved) — model-only curves ----


# section: figure-2-variant

# ---------------------------------------------------------------------------
# What this step does: alternative rendering of Figure 2 in which the
# observed cell dots and their Wilson 95% CI error bars are removed from
# each panel, and the underlying cell sample sizes are instead shown as a
# KM-style "numbers at risk" strip directly under each panel — printed as
# `events / N` per (GCS, stratum level).
# Why: the standard Figure 2 (Section 5) overlays a lot of visual elements
# (M0 ribbon + smoothed line + observed dots + Wilson CIs + low-support
# fading + clinical bands). For reviewers and clinical readers who only
# want to see (a) the model-smoothed calibration shape and (b) how many
# patients sit behind each GCS cell, this stripped-down variant is
# easier to read. It is *not* a replacement for Section 5's Figure 2 —
# both will be saved as separate artifacts, and the main-text figure is
# still the Section 5 version per SAP §7. This variant is intended for
# supplement (eFigure candidate) or coauthor circulation.
# ---------------------------------------------------------------------------

# `make_numbers_strip()` is defined earlier (§5, `figure-2-calibration`
# section) so the main Figure 2 and this variant share the same helper.

panels_variant <- purrr::map(contrast_order, function(cname) {
  panel_data <- curves_m0       |> dplyr::filter(contrast == cname)
  obs_data   <- figure2_observed |> dplyr::filter(contrast == cname)
  gap_data   <- figure2_gap_m0   |> dplyr::filter(contrast == cname)
  pal_name <- switch(cname,
                     "race" = "race", "sex" = "sex",
                     "age" = "age_binary", "language" = "lep_proxy")
  pal <- palette_strata[[pal_name]]

  p_curve <- ggplot(panel_data, aes(x = initial_gcs_total, y = estimate,
                                    color = stratum_level, fill = stratum_level,
                                    linetype = stratum_level)) +
    ggplot2::annotate("rect",
      xmin = c(2.5, 8.5, 12.5), xmax = c(8.5, 12.5, 15.5),
      ymin = -Inf, ymax = Inf,
      fill = c("#FBE9E7","#FFF8E1","#E8F5E9"), alpha = 0.4) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
                alpha = 0.20, color = NA) +
    geom_line(linewidth = 0.8) +
    scale_color_manual(values = pal, na.value = "grey60") +
    scale_fill_manual(values = pal, na.value = "grey60") +
    scale_x_continuous(breaks = gcs_grid, limits = c(2.5, 15.5)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       breaks = seq(0, 1, by = 0.25),
                       expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1), clip = "on") +
    labs(title = primary_contrasts[[cname]]$label,
         x = NULL,
         y = "M0 predicted P(favorable)",
         color = NULL, fill = NULL, linetype = NULL) +
    theme_gcs2() +
    theme(legend.position      = c(0.98, 0.02),
          legend.justification = c(1, 0),
          legend.direction     = "vertical",
          legend.background    = element_rect(fill = scales::alpha("white", 0.75),
                                              color = NA),
          plot.title           = element_text(size = 10),
          axis.text.x          = element_blank(),
          axis.ticks.x         = element_blank())

  # Model-only Gap (ΔP) mini-panel. Mirrors the main Figure 2 gap row
  # (Section 5) but, consistent with this variant's "model-only" philosophy,
  # drops the observed ΔP points and error bars — only the M0 smoothed
  # ΔP line and its 95% delta-method CI ribbon are shown.
  p_gap <- ggplot(gap_data,
                  aes(x = initial_gcs_total, y = delta_p * 100)) +
    geom_hline(yintercept = 0, color = "grey45", linetype = "dashed") +
    geom_ribbon(aes(ymin = conf.low * 100, ymax = conf.high * 100),
                fill = "grey70", alpha = 0.35) +
    geom_line(color = "grey20", linewidth = 0.7) +
    scale_x_continuous(breaks = gcs_grid, limits = c(2.5, 15.5),
                       expand = c(0, 0)) +
    labs(x = NULL,
         y = "M0 ΔP, pp") +
    theme_gcs2() +
    theme(legend.position = "none",
          axis.text.x     = element_blank(),
          axis.ticks.x    = element_blank())

  p_table <- make_numbers_strip(obs_data, gcs_grid, pal)

  cowplot::plot_grid(p_curve, p_gap, p_table, ncol = 1, align = "v",
                     axis = "lr",
                     rel_heights = c(3, 1.2, 1))
})

# DROPPED (2026-06 renumber): the Figure-2/3 model-only "variant" is no longer a
# manuscript display item, so it is not saved. Build retained for ad-hoc use.
figure_2_variant <- cowplot::plot_grid(plotlist = panels_variant, ncol = 2,
                                       labels = "AUTO", label_size = 12)

# save_analysis_figure(figure_2_variant, "figure_2_variant",
#                      width = 11, height = 12)
figure_2_variant


# > **Figure 2 variant provenance.** Same M0 fit as the main Figure 2
# > (`y ~ rcs(initial_gcs_total, 4) * stratum`), but observed dots and
# > Wilson 95% CI error bars are **removed** so the M0 smoothed line and
# > delta-method ribbon stand alone. Each panel is laid out in three
# > stacked rows: (1) M0 predicted P(favorable) by stratum, (2) a model-
# > only ΔP (gap) mini-panel showing the M0 unadjusted reference-minus-
# > comparison risk difference with its 95% delta-method CI ribbon — no
# > observed ΔP points or error bars are drawn, again consistent with the
# > variant's model-only philosophy, and (3) a KM-style "numbers at risk"
# > strip reporting cell-level sample sizes as `N favorable / N total`.
# > Cells with no patients are marked `—` (e.g., parts of panel D for
# > Non-English at some GCS values). Readers who want the observed ΔP
# > points overlaid on the gap curve should refer to the main Figure 2
# > (Section 5) or to eTable 7 (Section 7).

# ---- 5c. eFigure 6 — Overall (non-stratified) calibration ----


# section: efigure-9-overall-calibration

# ---------------------------------------------------------------------------
# What this step does: build a single-panel supplementary figure showing the
# pooled (non-stratified) calibration of P(favorable) on Initial GCS in the
# strict cohort. Observed cell-level proportions with Wilson 95% CIs (dots
# sized by N) are overlaid on a 4-knot RCS logistic curve fitted without any
# stratum interaction (y ~ rcs(initial_gcs_total, 4)).
# Why: the main-text Figure 2 (panels A-D) shows the GCS-favorable curve
# *stratified* by race / sex / age / language. Reviewers and clinical readers
# naturally ask "what does the overall, unstratified relationship look like
# before any group decomposition?" This eFigure provides that pooled baseline:
# it is the shape that each stratum-specific curve in Figure 2 is implicitly
# being compared against, and it gives a single reference picture of how
# strongly Initial GCS predicts favorable ICU-discharge status in the cohort
# as a whole. Like Figure 2's M0 layer (SAP Section 7), this is an
# *unadjusted* descriptive display, not an inferential model.
# ---------------------------------------------------------------------------

# Step A: fit the pooled (no-stratum) RCS model. fit_lrm_safe falls back to
# 3 knots if the 4-knot fit fails (e.g., too few unique values), matching the
# convention used elsewhere in Stage 2.
pooled_fit <- fit_lrm_safe(y ~ rcs(initial_gcs_total, 4),
                            data = strict_model_data)
save_model(pooled_fit, name = "pooled_overall", stage_label = "stage2")

# Step B: predicted curve over the same GCS grid as Figure 2, with delta-
# method 95% CIs computed on the logit (link) scale and back-transformed via
# plogis() so the CI is naturally bounded in [0, 1] (same convention as
# curves_df in Section 3).
pooled_pred <- marginaleffects::avg_predictions(
  pooled_fit,
  newdata = marginaleffects::datagrid(
    initial_gcs_total = gcs_grid,
    grid_type = "counterfactual",
    model = pooled_fit
  ),
  by = "initial_gcs_total",
  type = "lp"
)
pooled_curve <- tibble::tibble(
  initial_gcs_total = pooled_pred$initial_gcs_total,
  estimate  = plogis(pooled_pred$estimate),
  conf.low  = plogis(pooled_pred$conf.low),
  conf.high = plogis(pooled_pred$conf.high)
)

# Step C: observed cell-level proportions with Wilson 95% CIs.
pooled_obs <- strict_model_data |>
  dplyr::count(initial_gcs_total, y, name = "n_y") |>
  tidyr::pivot_wider(names_from = y, values_from = n_y, values_fill = 0,
                     names_prefix = "y_") |>
  dplyr::mutate(
    n           = y_0 + y_1,
    events      = y_1,
    estimate    = events / n,
    low_support = n < 10
  )
pooled_obs <- dplyr::bind_cols(pooled_obs, wilson_ci(pooled_obs$events,
                                                       pooled_obs$n))

efigure_6 <- ggplot(pooled_curve,
                    aes(x = initial_gcs_total, y = estimate)) +
  ggplot2::annotate("rect",
    xmin = c(2.5, 8.5, 12.5), xmax = c(8.5, 12.5, 15.5),
    ymin = -Inf, ymax = Inf,
    fill = c("#FBE9E7","#FFF8E1","#E8F5E9"), alpha = 0.4) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
              fill = "#0072B2", alpha = 0.20) +
  geom_line(color = "#0072B2", linewidth = 0.8) +
  geom_errorbar(data = pooled_obs,
                aes(ymin = conf.low, ymax = conf.high,
                    alpha = !low_support),
                width = 0.12, color = "grey25", linewidth = 0.35,
                inherit.aes = TRUE) +
  geom_point(data = pooled_obs,
             aes(size = n, alpha = !low_support),
             color = "grey15", stroke = 0.2, inherit.aes = TRUE) +
  scale_alpha_manual(values = c(`FALSE` = 0.35, `TRUE` = 1), guide = "none") +
  scale_size_continuous(name = "Cell N",
                        range = c(1.2, 4.0)) +
  scale_x_continuous(breaks = gcs_grid, limits = c(2.5, 15.5)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     breaks = seq(0, 1, by = 0.25),
                     expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 1), clip = "on") +
  labs(title = "Overall (non-stratified) calibration of favorable outcome on Initial GCS",
       subtitle = sprintf(
         "Strict cohort, n = %d (favorable = %d, %s). Curve: pooled RCS logistic (no stratum interaction); dots: observed cell proportions with Wilson 95%% CI.",
         nrow(strict_model_data),
         sum(strict_model_data$y),
         fmt_pct(mean(strict_model_data$y))),
       x = "Initial GCS total",
       y = "Observed / predicted P(favorable)") +
  theme_gcs2() +
  theme(legend.position = "bottom",
        plot.title    = element_text(size = 11),
        plot.subtitle = element_text(size = 9, color = "grey30"))

save_analysis_figure(efigure_6, "efigure_6", width = 8, height = 6)
efigure_6


# > **eFigure 9 provenance.** Pooled RCS logistic fit
# > `y ~ rcs(initial_gcs_total, 4)` on the strict cohort (no stratum
# > interaction, no covariate adjustment). The line + ribbon is the
# > model-smoothed predicted P(favorable) with delta-method 95% CIs
# > back-transformed from the logit scale (so CIs are naturally in
# > [0, 1]). Dots are observed cell proportions sized by cell N with
# > Wilson 95% CI bars; low-support cells (n < 10) are faded per SAP §7.
# > Background shading marks the clinical severity bands (severe GCS
# > 3-8, moderate 9-12, mild 13-15). This figure is the **unstratified
# > reference shape** that each stratum-specific curve in Figure 2 is
# > implicitly compared against; it is not used for any inferential test
# > and adds no adjustment beyond the spline. The numeric backing is the
# > aggregate of the per-GCS rows in eTable 7's "Primary binary (Model 1)"
# > tier collapsed over stratum — readers wanting the adjusted, stratified
# > contrast should consult Figure 2 / Figure 3 / eTable 6.

# ---- 6. Figure 4 — Forest plot of ΔP across (contrast × anchor × model) ----


# section: figure-3-forest

# ---------------------------------------------------------------------------
# What this step does: forest plot summarizing all 48 standardized ΔP
# estimates (4 contrasts × 4 GCS anchors × 4 Models 0-3). Each row is one
# combination; the model is mapped to color so readers can see how the gap
# changes with progressive adjustment.
# Important: rows labelled "GCS 3", "GCS 8", "GCS 13", and "GCS 15" are
# standardized model-based counterfactual contrasts at fixed anchor values.
# They are not subgroup analyses limited to patients whose observed GCS equals
# the anchor. GCS 3 is an exploratory worst-severity anchor.
# Why: Compact summary that lets reviewers compare unadjusted vs adjusted
# calibration gaps within the same plot. A reference line at ΔP=0 highlights
# the absence-of-gap baseline.
# ---------------------------------------------------------------------------

forest_data <- deltas_df |>
  dplyr::mutate(
    contrast_label = factor(contrast_label,
       levels = c("Sex (Male vs Female)",
                  "Age (≥75 vs <75)",
                  "Race (White vs non-White)",
                  "Preferred language (Non-English vs English)")),
    model = factor(model, levels = c("M0","M1","M2","M3")),
    gcs_anchor = factor(gcs_anchor, levels = gcs_anchors,
                        labels = paste("GCS", gcs_anchors)),
    row_id = gcs_anchor  # facet strip already shows the contrast; just label the GCS anchor
  ) |>
  dplyr::arrange(contrast_label, gcs_anchor, model) |>
  dplyr::mutate(row_id = forcats::fct_inorder(row_id))

figure_4 <- ggplot(forest_data,
       aes(x = delta_p * 100, y = row_id, color = model, shape = model)) +
  geom_vline(xintercept = 0, color = "grey50", linetype = "dashed") +
  geom_pointrange(aes(xmin = conf.low * 100, xmax = conf.high * 100),
                   position = position_dodge(width = 0.6), linewidth = 0.6) +
  scale_color_manual(values = palette_models) +
  scale_shape_manual(values = c(M0 = 16, M1 = 15, M2 = 17, M3 = 18)) +
  facet_grid(contrast_label ~ ., scales = "free_y", switch = "y",
             labeller = labeller(contrast_label = label_wrap_gen(width = 24))) +
  labs(x = paste0(
        "Standardized adjusted ΔP, percentage points (95% CI)\n",
        "Negative = comparison group more favorable; positive = reference group more favorable"),
       y = NULL, color = "Adjustment model", shape = "Adjustment model",
       caption = paste0(
         "Reference groups: White / Male / <75 / English preferred. ",
         "Comparison groups: non-White / Female / ≥75 / Non-English preferred.\n",
         "Positive ΔP = reference group has higher favorable-outcome probability than comparison.\n",
         "GCS anchors are standardized counterfactual contrasts from the full eligible model cohort;\n",
         "GCS 3 is an exploratory worst-severity anchor; not analyses restricted to patients at that exact GCS.\n",
         "Models 0/1/2/3 add progressive case-mix adjustment (SAP Section 8).")) +
  theme_gcs2() +
  theme(legend.position = "top",
        strip.placement = "outside",   # strata strip left of GCS axis labels
        strip.text.y.left = element_text(angle = 0, hjust = 0),
        axis.title.x = element_text(lineheight = 1.2))

save_analysis_figure(figure_4, "figure_4", width = 10, height = 9)
figure_4


# ---- 7. eTable 7 — Standardized ΔP at GCS anchors (unweighted, Models 0-3) ----


# section: etable-6

# ---------------------------------------------------------------------------
# What this step does: tabular form of Figure 3 — standardized ΔP at GCS 3,
# 8, 13, and 15 across the four primary binary contrasts and four Models. The
# IPW-weighted columns will be added in Stage 5.
# Why: Figure 3 is visual; eTable 6 is the numeric backing artifact reviewers
# cite for precise values.
# ---------------------------------------------------------------------------

etable6_long <- deltas_df |>
  dplyr::transmute(
    `Stratification axis` = contrast_label,
    `Initial GCS anchor`  = gcs_anchor,
    Model = model,
    # Combine ΔP and 95% CI into one cell (format: "X.X (Y.Y, Z.Z)" in pp)
    # Why: 95% CI alone conveys inference; a separate P value column is redundant
    `ΔP (95% CI, pp)` = sprintf("%.1f (%.1f, %.1f)",
                                 delta_p * 100, conf.low * 100, conf.high * 100)
  )

# Single values_from → one column per Model
# Arrange so that all anchors of the same stratification axis are contiguous;
# this is a prerequisite for merge_v() to collapse the repeated axis labels.
etable6_wide <- etable6_long |>
  dplyr::arrange(`Stratification axis`, `Initial GCS anchor`) |>
  tidyr::pivot_wider(names_from  = Model,
                     values_from = `ΔP (95% CI, pp)`,
                     names_glue  = "{Model}: {.value}")

ft6 <- flextable::flextable(etable6_wide) |>
  # Vertically merge repeated stratification-axis labels into a single cell
  # so each axis is printed once (top-aligned) instead of once per GCS anchor.
  flextable::merge_v(j = "Stratification axis") |>
  flextable::valign(j = "Stratification axis", valign = "top", part = "body") |>
  # Draw a horizontal rule between axis groups for readability after merging.
  flextable::hline(part = "body",
                   border = officer::fp_border(color = "grey70", width = 0.5)) |>
  flextable::autofit() |>
  flextable::fit_to_width(max_width = 6.5) |>
  flextable::add_footer_lines(values = c(
    paste0(
      "ΔP = standardized difference in predicted probability of the favorable outcome ",
      "(alive at ICU discharge with GCS ≥13) between the index group and the reference group, ",
      "in percentage points (pp). Positive values indicate a higher predicted probability ",
      "in the reference group. Estimates derive from g-computation ",
      "(marginaleffects::avg_predictions()) with 95% CIs via the delta method."
    ),
    paste0(
      "Reference groups — Race: White; Sex: Male; Age: <75 years; ",
      "Language: English preferred."
    ),
    paste0(
      "Initial GCS anchors — GCS 3: exploratory worst-severity anchor; ",
      "GCS 8, 13, 15: prespecified clinical anchors (severe, mild–moderate, intact)."
    ),
    paste0(
      "Models — ",
      "M0: unadjusted (GCS × stratum interaction only). ",
      "M1: M0 + age group, sex, race, language preference, injury mechanism, Charlson comorbidity index. ",
      "M2: M1 + acute physiology (SOFA score excluding GCS component). ",
      "M3: M2 + treatment context (sedation status and intubation timing at time of initial GCS recording). ",
      "When the stratification variable coincides with a covariate (e.g., race in the race contrast), ",
      "that covariate is excluded from the model to avoid collinearity."
    ),
    paste0(
      "Abbreviations: CI, confidence interval; GCS, Glasgow Coma Scale; ",
      "ICU, intensive care unit; pp, percentage points; ",
      "SOFA, Sequential Organ Failure Assessment; ΔP, standardized difference in predicted probability."
    )
  )) |>
  flextable::fontsize(size = 8, part = "footer") |>
  flextable::italic(part = "footer")
# eTable 6<->7 swap (2026-06 renumber): ft6 holds the clinically anchored ΔP
# (GCS 3/8/13/15, Models 0-3) = manuscript eTable 7; ft7 (below) holds the
# full-GCS ΔP + global interaction LRT = manuscript eTable 6 (primary test).
flextable::save_as_docx(ft6, path = file.path(dirs$tables, "etable_7.docx"))
ft6


# ---- 8. eTable 6 — Full GCS 3-15 ΔP (primary binary + exploratory full-category) ----


# section: etable-7-full-gcs

# ---------------------------------------------------------------------------
# What this step does: full GCS-by-GCS ΔP table covering GCS 3–15, presented
# in TALL format (one ROW per GCS value, one COLUMN per stratification axis)
# for Word readability. Columns = the four primary stratification axes
# (binary, Model 1, confirmatory); rows = GCS 3–15 grouped by severity band.
# Exploratory full-category contrasts (race 5-cat, age 4-cat) are still
# computed and saved to disk below, but are EXCLUDED from this published
# table to keep it scannable (decision 2026-05-29).
# LRT chi-sq and df are excluded; only the interaction p-value is retained.
# Why tall format (2026-05-29 decision): the earlier wide layout (13 GCS
# columns, each holding "ΔP (95% CI)") forced a ~2 pt font to fit the portrait
# text column. Transposing to GCS-in-rows leaves only six columns, which fit
# 6.5" at a readable 10 pt while keeping the full ΔP + 95% CI in every cell.
#
# Cell sparsity caveat: marginal effects can be unstable when a stratum × GCS
# cell has <50 patients. Wide CIs signal this; cells are not censored.
# ---------------------------------------------------------------------------

# Step A: primary binary contrasts at every integer GCS (Model 1 only)
# METHODOLOGY NOTE (eTable 7 primary tier): revpairwise here is the same
# contrast machinery as Figures 2-3, so ΔP values at GCS 3/8/13/15 are
# numerically identical to eTable 6 anchor values — eTable 7 extends them
# to the full GCS 3–15 grid for fine-grained inspection.
binary_full <- purrr::map_dfr(names(primary_contrasts), function(cname) {
  m <- models[[paste(cname, "M1", sep = "_")]]
  stratum_var <- primary_contrasts[[cname]]$var
  cmp <- tryCatch(
    marginaleffects::avg_comparisons(
      m$fit,
      variables = setNames(list("revpairwise"), stratum_var),
      newdata = make_anchor_datagrid(m$fit, gcs_grid),
      by = "initial_gcs_total"),
    error = function(e) {
      warning(sprintf("eTable 7 primary contrast '%s' failed: %s", cname,
                      conditionMessage(e)))
      NULL
    })
  if (is.null(cmp)) return(NULL)
  tibble::tibble(
    tier              = "Primary (binary, confirmatory)",
    contrast          = cname,
    contrast_label    = m$label,
    initial_gcs_total = cmp$initial_gcs_total,
    delta_p           = cmp$estimate,
    conf.low          = cmp$conf.low,
    conf.high         = cmp$conf.high
  )
})

# Step B: exploratory full-category contrasts (race 5-cat, age 4-cat)
# METHODOLOGY NOTE: variables="reference" computes ΔP for each non-reference
# level vs the reference (White / 18–44), yielding K-1 contrasts per stratum.
# revpairwise is not used here because all K(K-1) pairwise contrasts would
# inflate multiplicity; the reference-cell approach matches SAP Section 9.4.
exploratory_full <- purrr::map_dfr(list(
  list(var = "race_5cat",      filter = quote(!race_unknown),
       label = "Race / ethnicity (5-cat, exploratory)"),
  list(var = "age_group_4cat", filter = NULL,
       label = "Age group (4-cat, exploratory)")
), function(cinfo) {
  d <- strict_model_data
  if (!is.null(cinfo$filter)) d <- dplyr::filter(d, !!cinfo$filter)
  d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))
  fml <- build_formula("M1", cinfo$var)
  fit <- tryCatch(fit_lrm_safe(fml, data = d), error = function(e) {
    warning(sprintf("eTable 7 exploratory fit '%s' failed: %s", cinfo$var,
                    conditionMessage(e)))
    NULL
  })
  if (is.null(fit)) return(NULL)
  save_model(fit, name = paste0("exploratory_", cinfo$var), stage_label = "stage2")

  cmp <- tryCatch(
    marginaleffects::avg_comparisons(
      fit,
      variables = setNames(list("reference"), cinfo$var),
      newdata = make_anchor_datagrid(fit, gcs_grid),
      by = c("initial_gcs_total")),
    error = function(e) {
      warning(sprintf("eTable 7 exploratory contrast '%s' failed: %s",
                      cinfo$var, conditionMessage(e)))
      NULL
    })
  if (is.null(cmp)) return(NULL)
  tibble::tibble(
    tier              = "Exploratory (full-category)",
    contrast_label    = cinfo$label,
    initial_gcs_total = cmp$initial_gcs_total,
    delta_p           = cmp$estimate,
    conf.low          = cmp$conf.low,
    conf.high         = cmp$conf.high,
    contrast_text     = cmp$contrast
  )
})

# PRESENTATION DECISION (2026-05-29): the exploratory full-category contrasts
# (race 5-cat, age 4-cat) are RETAINED as an analysis and saved to disk, but
# are EXCLUDED from the published eTable 7 to keep the table scannable
# ("too much" otherwise). The fitted models are already persisted via
# save_model() above; here we also write the full ΔP-by-GCS results so the
# numbers remain fully reproducible and available for reviewers on request.
if (nrow(exploratory_full) > 0) {
  dir.create(dirs$data, recursive = TRUE, showWarnings = FALSE)
  saveRDS(exploratory_full,
          file.path(dirs$models, "stage2_exploratory_full_gcs_deltap.rds"))
  write.csv(exploratory_full,
            file.path(dirs$data, "etable7_exploratory_full_gcs_deltap.csv"),
            row.names = FALSE)
  cat(sprintf(
    "eTable 7 exploratory full-category ΔP results saved (%d rows) — excluded from published table.\n",
    nrow(exploratory_full)))
}

# LRT interaction p-value only (chi-sq and df excluded per eTable 7 design).
# Blank for exploratory contrasts — the global test is prespecified for binary
# primary contrasts only (SAP Section 8.2).
lrt_m1_p <- lrt_rows |>
  dplyr::filter(model == "M1") |>
  dplyr::transmute(
    contrast_label,
    LRT_p = dplyr::if_else(p_value < 0.001, "<0.001",
                           sprintf("%.3f", p_value))
  )

# Pivot TALL: GCS value as rows, one column per stratification axis. Published
# eTable 7 = primary binary contrasts ONLY (the exploratory full-category rows
# are computed and saved above but intentionally omitted here, 2026-05-29).
# The contrast-level interaction p-value (one per axis, not per GCS) is carried
# into the column headers rather than repeated down a column.
axis_levels <- unname(vapply(primary_contrasts, function(z) z$label,
                             character(1)))

# contrast_label -> interaction p string (for the header second line)
axis_p <- lrt_m1_p |>
  dplyr::mutate(LRT_p = dplyr::coalesce(LRT_p, "—")) |>
  tibble::deframe()

etable7_tall <- binary_full |>
  dplyr::mutate(
    cell_val = sprintf("%.1f (%.1f, %.1f)",
                       delta_p * 100, conf.low * 100, conf.high * 100),
    `Severity band` = factor(
      dplyr::case_when(
        initial_gcs_total <= 8  ~ "Severe (3–8)",
        initial_gcs_total <= 12 ~ "Moderate (9–12)",
        TRUE                    ~ "Mild (13–15)"),
      levels = c("Severe (3–8)", "Moderate (9–12)", "Mild (13–15)")),
    contrast_label = factor(contrast_label, levels = axis_levels)
  ) |>
  dplyr::select(`Severity band`, initial_gcs_total, contrast_label, cell_val) |>
  tidyr::pivot_wider(names_from = contrast_label, values_from = cell_val) |>
  dplyr::arrange(initial_gcs_total) |>
  # Cells with no estimate (sparse stratum × GCS) show an em dash, not NA.
  dplyr::mutate(dplyr::across(dplyr::all_of(axis_levels),
                              ~ dplyr::coalesce(.x, "—"))) |>
  dplyr::rename(`Initial GCS` = initial_gcs_total)

cat(sprintf("eTable 7 tall: %d GCS rows × %d axis columns\n",
            nrow(etable7_tall), length(axis_levels)))

# Publication-quality flextable (tall layout) --------------------------------
# Layout: [Severity band | Initial GCS | Race | Sex | Age | Language]
# Axis labels serve directly as the column headers; the per-axis interaction
# p-value is reported in a FOOTNOTE (ft7_p_footnote below) rather than the
# header, per author preference. The severity-band label is merged vertically
# so it prints once per band.
ft7_p_vals <- vapply(
  axis_levels,
  function(lb) if (lb %in% names(axis_p)) axis_p[[lb]] else "—",
  character(1))
ft7_p_footnote <- paste0(
  "Interaction p-value (per stratification axis): global GCS-by-stratum ",
  "likelihood-ratio test comparing the full model (GCS × stratum interaction) ",
  "to the reduced model (no interaction). Values — ",
  paste(sprintf("%s, %s", axis_levels, ft7_p_vals), collapse = "; "), "."
)

ft7 <- flextable::flextable(etable7_tall) |>
  flextable::theme_booktabs() |>
  # Collapse the repeated severity-band label into one cell per band.
  flextable::merge_v(j = "Severity band") |>
  flextable::valign(j = "Severity band", valign = "top", part = "body") |>
  flextable::bold(part = "header") |>
  flextable::fontsize(size = 10, part = "header") |>
  flextable::fontsize(size = 10, part = "body") |>
  flextable::align(j = c("Severity band", "Initial GCS"),
                   align = "center", part = "all") |>
  flextable::align(j = axis_levels, align = "center", part = "all") |>
  flextable::padding(padding.top = 2, padding.bottom = 2,
                     padding.left = 3, padding.right = 3, part = "all") |>
  flextable::hline(part = "body",
                   border = officer::fp_border(color = "grey85", width = 0.5)) |>
  # Explicit widths summing to 6.5" so the "ΔP (95% CI)" cells WRAP if needed
  # instead of forcing a font shrink; layout = "fixed" makes Word honour them.
  flextable::width(j = "Severity band", width = 0.75) |>
  flextable::width(j = "Initial GCS",   width = 0.55) |>
  flextable::width(j = axis_levels,     width = 1.30) |>
  flextable::set_table_properties(layout = "fixed") |>
  flextable::add_footer_lines(values = c(
    paste0(
      "Cell values: ΔP (95% CI) in percentage points (pp). ",
      "ΔP = standardized difference in predicted probability of the favorable outcome ",
      "(alive at ICU discharge with GCS ≥13) between the index group and the reference group. ",
      "Positive values indicate a higher predicted probability in the reference group. ",
      "Estimates derive from g-computation (marginaleffects::avg_predictions()) with 95% CIs via the delta method."
    ),
    paste0(
      "Reference groups — Race: White; Sex: Male; Age: <75 years; Language: English preferred."
    ),
    paste0(
      "Model — All estimates use Model 1 (primary adjusted): ",
      "age group, sex, race/ethnicity, language preference, injury mechanism, and Charlson comorbidity index. ",
      "When the stratification variable coincides with a covariate, that covariate is excluded from the model to avoid collinearity. ",
      "This table reports the primary binary (confirmatory) contrasts; exploratory full-category contrasts ",
      "(race/ethnicity 5-category, age 4-category) were analysed and are available on request but are not tabulated here."
    ),
    ft7_p_footnote,
    paste0(
      "Wide confidence intervals in individual cells may reflect sparse data (fewer than 50 patients ",
      "in a stratum × GCS cell); estimates are shown without censoring."
    ),
    paste0(
      "Abbreviations: CI, confidence interval; GCS, Glasgow Coma Scale; ",
      "ICU, intensive care unit; pp, percentage points; ΔP, standardized difference in predicted probability."
    )
  )) |>
  flextable::fontsize(size = 8, part = "footer") |>
  flextable::italic(part = "footer")

flextable::save_as_docx(ft7, path = file.path(dirs$tables, "etable_6.docx"))
cat(sprintf("eTable 7 saved: %d GCS rows × %d axis columns.\n",
            nrow(etable7_tall), length(axis_levels)))
ft7


# ---- 8a. eTable 9 component — curve-level absolute ΔP summaries, unweighted ----


# section: etable-9-curve-disparity-unweighted

# ---------------------------------------------------------------------------
# What this step does: summarize the magnitude of the signed ΔP curve over
# GCS 3-15 and over the clinical bands 3-8 / 9-12 / 13-15. These summaries
# complement anchor-specific eTable 6 by quantifying the full curve rather
# than only fixed anchors. They are descriptive and intentionally do not add
# p-values.
# ---------------------------------------------------------------------------

stage2_curve_disparity_summary <- dplyr::bind_rows(
  summarise_curve_disparity(
    figure2_gap_m0 |>
      dplyr::mutate(model = "M0"),
    analysis_label = "Unweighted M0 (Figure 2 variant)",
    group_cols = c("contrast", "contrast_label", "model")
  ),
  summarise_curve_disparity(
    binary_full |>
      dplyr::mutate(model = "M1"),
    analysis_label = "Unweighted M1 (primary adjusted)",
    group_cols = c("contrast", "contrast_label", "model")
  )
)

stage2_curve_disparity_table <- stage2_curve_disparity_summary |>
  dplyr::transmute(
    Analysis = analysis,
    `Stratification axis` = contrast_label,
    `GCS range` = gcs_range,
    `Mean |ΔP| (pp)` = sprintf("%.1f", mean_abs_delta_pp),
    `Max |ΔP| (pp)` = sprintf("%.1f", max_abs_delta_pp),
    `GCS at max |ΔP|` = gcs_at_max_abs,
    `Signed ΔP at max (pp)` = sprintf("%.1f", signed_delta_at_max_pp)
  )

saveRDS(stage2_curve_disparity_summary,
        file.path(dirs$models, "stage2_curve_disparity_summary.rds"))
utils::write.csv(stage2_curve_disparity_summary,
                 file.path(dirs$tables,
                           "etable_9_curve_disparity_unweighted.csv"),
                 row.names = FALSE)

ft9u <- flextable::flextable(stage2_curve_disparity_table) |>
  # Collapse repeated Analysis / Stratification-axis labels into single cells.
  # Passing both columns (Analysis leftmost) makes flextable merge the axis only
  # within each Analysis block — so the same axis (e.g., Race) appearing in both
  # the M0 and M1 blocks is NOT bridged into one cell across analyses.
  flextable::merge_v(j = c("Analysis", "Stratification axis")) |>
  flextable::valign(j = c("Analysis", "Stratification axis"),
                    valign = "top", part = "body") |>
  flextable::hline(part = "body",
                   border = officer::fp_border(color = "grey70", width = 0.5)) |>
  # Font sizing (portrait, maximised): do NOT use autofit() + fit_to_width().
  # autofit() lays every cell out on a single line, which blows the two long
  # text columns up to several inches; fit_to_width() then crushes the FONT
  # (down to ~4 pt) to squeeze that width into 6.5". Instead we fix a readable
  # 10 pt and assign explicit column widths summing to 6.5" so the long labels
  # WRAP (they sit in tall merge_v cells with ample vertical room) rather than
  # forcing a font shrink. layout = "fixed" makes Word honour these widths.
  flextable::fontsize(size = 10, part = "header") |>
  flextable::fontsize(size = 10, part = "body") |>
  flextable::padding(padding.top = 2, padding.bottom = 2,
                     padding.left = 3, padding.right = 3, part = "all") |>
  # Column order: Analysis | Stratification axis | GCS range | Mean |ΔP| |
  #               Max |ΔP| | GCS at max | Signed ΔP at max
  flextable::width(j = 1:7,
                   width = c(1.05, 1.30, 0.65, 0.75, 0.70, 0.85, 0.95)) |>
  flextable::set_table_properties(layout = "fixed") |>
  flextable::add_footer_lines(values = c(
    paste0(
      "Each row summarizes the ΔP curve over all integer GCS values in the indicated range. ",
      "Mean |ΔP| = equal-weight average of the absolute ΔP values over the range; ",
      "Max |ΔP| = largest absolute gap in the range; ",
      "GCS at max |ΔP| = the GCS value where the maximum gap occurs; ",
      "Signed ΔP at max = direction-preserved ΔP at that GCS value. ",
      "Positive values indicate a higher predicted probability in the reference group. ",
      "These are descriptive curve-level summaries; no hypothesis tests are performed."
    ),
    paste0(
      "Reference groups — Race: White; Sex: Male; Age: <75 years; Language: English preferred."
    ),
    paste0(
      "Models — M0: unadjusted. M1: primary adjusted (age group, sex, race/ethnicity, ",
      "language preference, injury mechanism, Charlson comorbidity index)."
    ),
    paste0(
      "Abbreviations: GCS, Glasgow Coma Scale; pp, percentage points; ",
      "ΔP, standardized difference in predicted probability."
    )
  )) |>
  flextable::fontsize(size = 8, part = "footer") |>
  flextable::italic(part = "footer")
flextable::save_as_docx(
  ft9u,
  path = file.path(dirs$tables,
                   "etable_9_curve_disparity_unweighted.docx")
)
ft9u


# ---- 8b. eFigure 7 — Full-category exploratory calibration display ----


# section: efigure-6

# ---------------------------------------------------------------------------
# What this step does: visual companion to eTable 7's exploratory tier.
# Two panels — race 5-cat (White / Black / Hispanic / Asian / Other) and
# age 4-cat (18-44 / 45-64 / 65-74 / ≥75) — each showing predicted
# P(favorable | Initial GCS, level) under Model 1, with observed cell
# proportions and Wilson 95% CI dots overlaid.
# Why (SAP §13.5, protocol/analysis_plan.qmd:676): the main-text Figure 2
# uses *binary* contrasts (White vs non-White, age <75 vs ≥75) for
# clarity and statistical power. SAP §11.1 requires that the full
# categorical race (5 levels) and age (4 levels) analyses be shown so
# reviewers can verify the binary collapse did not hide a non-monotone
# signal (e.g., Asian > White > Hispanic) and that the binary choice was
# not made post hoc to maximize a particular contrast. eFigure 6 is the
# visual evidence for that; eTable 7 is its numeric companion. Low-N
# cells (n<10) are faded per SAP §7 to flag sparse support without
# silently dropping them.
# ---------------------------------------------------------------------------

# Helper: reuse Section 3 make_datagrid + the link-scale + plogis pattern
# from curves_df so the exploratory curves' CIs are also naturally in
# [0, 1]. This matches the link-scale approach documented in the Stage 2
# METHODOLOGY NOTE (Section 3, curves_df construction).
build_exploratory_curve <- function(stratum_var, filter_expr, level_order,
                                    panel_label) {
  fit <- readRDS(file.path(dirs$models,
                           sprintf("stage2_exploratory_%s.rds", stratum_var)))
  d <- strict_model_data
  if (!is.null(filter_expr)) d <- dplyr::filter(d, !!filter_expr)
  d[[stratum_var]] <- forcats::fct_drop(factor(d[[stratum_var]],
                                                levels = level_order))

  pred <- marginaleffects::avg_predictions(
    fit,
    newdata = make_datagrid(fit, gcs_grid, stratum_var, level_order),
    by = c("initial_gcs_total", stratum_var),
    type = "lp"
  )
  pred_df <- as.data.frame(pred)
  curve <- tibble::tibble(
    panel             = panel_label,
    stratum_level     = factor(as.character(pred_df[[stratum_var]]),
                                levels = level_order),
    initial_gcs_total = as.integer(pred_df$initial_gcs_total),
    estimate  = plogis(as.numeric(pred_df$estimate)),
    conf.low  = plogis(as.numeric(pred_df$conf.low)),
    conf.high = plogis(as.numeric(pred_df$conf.high))
  )

  obs <- d |>
    dplyr::filter(!is.na(.data[[stratum_var]])) |>
    dplyr::count(initial_gcs_total,
                 stratum_level = .data[[stratum_var]], y,
                 name = "n_y") |>
    tidyr::pivot_wider(names_from = y, values_from = n_y,
                       values_fill = 0, names_prefix = "y_") |>
    dplyr::mutate(
      n           = y_0 + y_1,
      events      = y_1,
      estimate    = events / n,
      low_support = n < 10,
      panel       = panel_label,
      stratum_level = factor(as.character(stratum_level),
                              levels = level_order)
    )
  obs <- dplyr::bind_cols(obs, wilson_ci(obs$events, obs$n))

  list(curve = curve, obs = obs)
}

# Color palettes: pull from the centralized theme so these supplementary
# panels stay in sync with the main figures automatically.
palette_age_4cat  <- palette_age_4cat           # from theme_gcs2.R
palette_race_5cat <- palette_strata$race[       # from theme_gcs2.R
  c("White", "Black", "Hispanic", "Asian", "Other")]

exp_race <- build_exploratory_curve(
  stratum_var = "race_5cat",
  filter_expr = quote(!race_unknown),
  level_order = c("White", "Black", "Hispanic", "Asian", "Other"),
  panel_label = "Race / ethnicity (5-cat, Model 1, exploratory)"
)
exp_age <- build_exploratory_curve(
  stratum_var = "age_group_4cat",
  filter_expr = NULL,
  level_order = c("18-44", "45-64", "65-74", "≥75"),
  panel_label = "Age group (4-cat, Model 1, exploratory)"
)

build_exploratory_panel <- function(parts, pal) {
  ggplot(parts$curve, aes(x = initial_gcs_total, y = estimate,
                          color = stratum_level, fill = stratum_level,
                          linetype = stratum_level)) +
    ggplot2::annotate("rect",
      xmin = c(2.5, 8.5, 12.5), xmax = c(8.5, 12.5, 15.5),
      ymin = -Inf, ymax = Inf,
      fill = c("#FBE9E7","#FFF8E1","#E8F5E9"), alpha = 0.4) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
                alpha = 0.15, color = NA) +
    geom_line(linewidth = 0.7) +
    geom_errorbar(data = parts$obs,
                  aes(ymin = conf.low, ymax = conf.high,
                      alpha = !low_support),
                  width = 0.12, linewidth = 0.3, inherit.aes = TRUE) +
    geom_point(data = parts$obs,
               aes(size = n, alpha = !low_support),
               stroke = 0.2, inherit.aes = TRUE) +
    scale_color_manual(values = pal, na.value = "grey60") +
    scale_fill_manual(values = pal, na.value = "grey60") +
    scale_alpha_manual(values = c(`FALSE` = 0.35, `TRUE` = 1), guide = "none") +
    scale_size_continuous(range = c(1.0, 3.2), guide = "none") +
    scale_x_continuous(breaks = gcs_grid, limits = c(2.5, 15.5)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       breaks = seq(0, 1, by = 0.25),
                       expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1), clip = "on") +
    labs(title = unique(parts$curve$panel),
         x = "Initial GCS total",
         y = "M1 predicted P(favorable)",
         color = NULL, fill = NULL, linetype = NULL) +
    theme_gcs2() +
    theme(legend.position = "bottom",
          plot.title      = element_text(size = 10))
}

efig6_race <- build_exploratory_panel(exp_race, palette_race_5cat)
efig6_age  <- build_exploratory_panel(exp_age,  palette_age_4cat)

efigure_7 <- cowplot::plot_grid(efig6_age, efig6_race,
                                ncol = 2, labels = "AUTO",
                                label_size = 12)

save_analysis_figure(efigure_7, "efigure_7", width = 12, height = 6)
efigure_7


# > **eFigure 6 reading guide.** This figure is the *visual* companion to
# > eTable 7's exploratory tier. Panel A shows predicted P(favorable | GCS,
# > race) under Model 1 for the five known race / ethnicity categories
# > (White, Black, Hispanic, Asian, Other); Panel B shows the same for the
# > four age groups (18-44, 45-64, 65-74, ≥75). Solid lines are M1
# > predictions; ribbons are delta-method 95% CIs back-transformed from
# > the logit scale and so are naturally in [0, 1]; dots are observed
# > cell proportions sized by N with Wilson 95% CIs (low-support cells
# > n<10 faded). The purpose is to verify that the *binary* collapse used
# > in the main analysis (White vs non-White, age <75 vs ≥75) did not
# > hide a non-monotone signal across the full categorical scale, and
# > that the binary contrasts in Figure 2/3 were not chosen post hoc to
# > maximize a single comparison. Reviewers and equity stakeholders can
# > cross-check this against eTable 7 for numeric ΔP per non-reference
# > level (reference = White / 18-44).

# ---- 8c. eFigure 7 variant (DROPPED, not saved) — model-only curves ----


# section: efigure-6-variant

# ---------------------------------------------------------------------------
# What this step does: stripped-down rendering of eFigure 6 that drops
# the observed cell dots and Wilson 95% CI error bars from each panel and
# moves the per-cell sample sizes into a KM-style "numbers at risk" strip
# directly under each panel (events / N format).
# Why: parallel to Figure 2 variant (Section 5b). The race 5-cat panel of
# the main eFigure 6 has heavy visual overlap among low-N strata (Asian,
# Hispanic, Other) — five colored lines, five ribbons, plus error bars
# and dots, plus the clinical-band shading — which makes the calibration
# *shape* hard to read. This variant keeps only the smoothed M1 line +
# ribbon for shape clarity, and reports per-cell N below the panel for
# reviewers who want to verify support. Both eFigure 6 and this variant
# are saved; the main-text-equivalent supplement reference is eFigure 6
# (with dots), and this variant is auxiliary / coauthor circulation.
# Reuses `exp_race`, `exp_age`, `palette_race_5cat`, `palette_age_4cat`
# from Section 8b, and the `make_numbers_strip()` helper from Section 5b.
# ---------------------------------------------------------------------------

build_exploratory_variant_panel <- function(parts, pal, gcs_grid) {
  p_curve <- ggplot(parts$curve, aes(x = initial_gcs_total, y = estimate,
                                     color = stratum_level,
                                     fill  = stratum_level,
                                     linetype = stratum_level)) +
    ggplot2::annotate("rect",
      xmin = c(2.5, 8.5, 12.5), xmax = c(8.5, 12.5, 15.5),
      ymin = -Inf, ymax = Inf,
      fill = c("#FBE9E7","#FFF8E1","#E8F5E9"), alpha = 0.4) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
                alpha = 0.20, color = NA) +
    geom_line(linewidth = 0.8) +
    scale_color_manual(values = pal, na.value = "grey60") +
    scale_fill_manual(values = pal, na.value = "grey60") +
    scale_x_continuous(breaks = gcs_grid, limits = c(2.5, 15.5)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       breaks = seq(0, 1, by = 0.25),
                       expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1), clip = "on") +
    labs(title = unique(parts$curve$panel),
         x = NULL,
         y = "M1 predicted P(favorable)",
         color = NULL, fill = NULL, linetype = NULL) +
    theme_gcs2() +
    theme(legend.position = "bottom",
          plot.title      = element_text(size = 10),
          axis.text.x     = element_blank(),
          axis.ticks.x    = element_blank())

  p_table <- make_numbers_strip(parts$obs, gcs_grid, pal)

  cowplot::plot_grid(p_curve, p_table, ncol = 1, align = "v", axis = "lr",
                     rel_heights = c(3, 1))
}

efig6_variant_race <- build_exploratory_variant_panel(
  exp_race, palette_race_5cat, gcs_grid)
efig6_variant_age  <- build_exploratory_variant_panel(
  exp_age,  palette_age_4cat,  gcs_grid)

efigure_6_variant <- cowplot::plot_grid(
  efig6_variant_race, efig6_variant_age,
  ncol = 2, labels = "AUTO", label_size = 12)

# DROPPED (2026-06 renumber): the eFigure full-category "variant" is no longer a
# manuscript display item, so it is not saved. Build retained for ad-hoc use.
# save_analysis_figure(efigure_6_variant, "efigure_6_variant",
#                      width = 13, height = 7)
efigure_6_variant


# > **eFigure 6 variant provenance.** Same M1 fits as the main eFigure 6
# > (`y ~ rcs(initial_gcs_total, 4) * stratum + covariates`), but observed
# > dots and Wilson 95% CI error bars are **removed** so the M1 smoothed
# > line and delta-method ribbon (back-transformed from the logit scale)
# > stand alone for shape clarity. The strip directly below each panel
# > reports per-cell sample size as `N favorable / N total` in KM
# > "numbers at risk" style — preserving the transparency of cell support
# > without crowding the curve. Cells with no patients are marked `—`.
# > Use this variant when the question is "what does the M1-adjusted
# > calibration *shape* look like across categories?"; use the main
# > eFigure 6 when the question is "how well does the M1 spline fit the
# > observed cell proportions?".

# ---- 9. Save dataframes for downstream stages ----


# section: save-intermediate

# Stage 5 IPW sensitivity and Stage 7 manuscript assembly re-use these.
saveRDS(curves_df, file.path(dirs$models, "stage2_curves_df.rds"))
saveRDS(deltas_df, file.path(dirs$models, "stage2_deltas_df.rds"))
saveRDS(figure2_gap_m0, file.path(dirs$models, "stage2_figure2_gap_m0.rds"))
cat("Stage 2 intermediate dataframes saved.\n")


# ---- 9b. Convergence diagnostics + reference level verification ----


# section: convergence-diagnostics

# ---------------------------------------------------------------------------
# What this step does: post-fit diagnostic audit of all 16 primary models.
# Why: The stat-reviewer audit (2026-05-18) flagged that the original Stage 2
# implementation only persisted the fitted objects without recording (a)
# whether each model converged with the requested 4-knot RCS or fell back to
# 3, (b) whether the reference factor level for each binary stratum is the
# one specified by the SAP (White / M / <75 / English preferred). Both are
# critical because the downstream avg_comparisons() call uses revpairwise,
# which interprets the *first* factor level as the reference.
# ---------------------------------------------------------------------------
model_files <- list.files(dirs$models,
                          pattern = paste0(
                            "^stage2_((race|sex|age|language)_M[0-3]|",
                            "exploratory_(race_5cat|age_group_4cat))\\.rds$"
                          ),
                          full.names = TRUE)
diag_rows <- purrr::map_dfr(model_files, function(p) {
  m <- readRDS(p)
  knots_used <- attr(m, "knots_used")
  ok_fit     <- inherits(m, "lrm") && !is.null(m$coefficients) &&
                all(is.finite(m$coefficients))
  data.frame(
    file        = basename(p),
    n           = m$stats[["Obs"]],
    knots_used  = ifelse(is.null(knots_used), NA_integer_, knots_used),
    converged   = ok_fit,
    max_abs_coef = ifelse(ok_fit, max(abs(m$coefficients)), NA_real_)
  )
})
print(diag_rows)
saveRDS(diag_rows, file.path(dirs$models, "stage2_convergence_diag.rds"))

stopifnot(all(diag_rows$converged))
cat(sprintf("All %d Stage 2 models converged. knots_used tally: 4=%d, 3=%d\n",
            nrow(diag_rows),
            sum(diag_rows$knots_used == 4L, na.rm = TRUE),
            sum(diag_rows$knots_used == 3L, na.rm = TRUE)))

# Reference level verification: revpairwise treats the FIRST factor level as
# the reference. Stage 0 already re-levelled with White / M / <75 / English
# preferred as first level, but verifying here protects against accidental
# re-coercion during model fitting.
ref_audit <- list(
  race_binary_white_vs_other = levels(strict$race_binary_white_vs_other)[1],
  sex                        = levels(strict$sex)[1],
  age_binary_ge75            = levels(strict$age_binary_ge75)[1],
  lep_proxy                  = levels(strict$lep_proxy)[1]
)
print(ref_audit)
expected_refs <- list(
  race_binary_white_vs_other = "White",
  sex                        = "M",
  age_binary_ge75            = "<75",
  lep_proxy                  = "English preferred"
)
for (k in names(expected_refs)) {
  if (!identical(ref_audit[[k]], expected_refs[[k]])) {
    stop(sprintf("Reference-level mismatch for %s: expected '%s', got '%s'",
                 k, expected_refs[[k]], ref_audit[[k]]))
  }
}
cat("Reference levels match SAP convention.\n")


# ---- 10. Self-check ----


# section: self-check

# Expected outputs (2026-06 renumber): 16 models + figure_3 (calibration) +
# figure_4 (forest) + efigure_6 (overall calibration) + efigure_7 (full-category)
# PDF/PNG + etable 6/7 (swapped) + etable_9 unweighted. The figure_2/efigure_6
# "variants" are no longer saved.
expected <- c(
  file.path(dirs$figures, "figure_3.pdf"),
  file.path(dirs$figures, "figure_3.png"),
  file.path(dirs$figures, "figure_4.pdf"),
  file.path(dirs$figures, "figure_4.png"),
  file.path(dirs$figures, "efigure_6.pdf"),
  file.path(dirs$figures, "efigure_6.png"),
  file.path(dirs$figures, "efigure_7.pdf"),
  file.path(dirs$figures, "efigure_7.png"),
  file.path(dirs$tables,  "etable_6.docx"),
  file.path(dirs$tables,  "etable_7.docx"),
  file.path(dirs$tables,  "etable_9_curve_disparity_unweighted.docx"),
  file.path(dirs$models,  "stage2_curve_disparity_summary.rds"),
  file.path(dirs$models,  "stage2_figure2_gap_m0.rds")
)
sizes <- file.info(expected)$size
chk <- data.frame(file = basename(expected), exists = !is.na(sizes), size = sizes)
print(chk)
stopifnot(all(chk$exists))
stopifnot(all(chk$size[grepl("\\.(pdf|png|docx)$", chk$file)] > 1000,
              na.rm = TRUE))

curves_chk <- readRDS(file.path(dirs$models, "stage2_curves_df.rds"))
deltas_chk <- readRDS(file.path(dirs$models, "stage2_deltas_df.rds"))
lrt_chk    <- readRDS(file.path(dirs$models, "stage2_global_lrt.rds"))
curve_disparity_chk <- readRDS(file.path(dirs$models,
                                         "stage2_curve_disparity_summary.rds"))
stopifnot(
  nrow(curves_chk) == 4 * 4 * 13 * 2,
  nrow(deltas_chk) == 4 * 4 * 4,
  nrow(curve_disparity_chk) == 2 * 4 * 4,
  # 4 contrasts x 4 models (M0..M3). M0 row is reported for transparency
  # only; the SAP 8.2 headline p-value remains the M1 row (see Section 2b
  # METHODOLOGY NOTE for why M0 conflates differential calibration with
  # unadjusted case-mix imbalance).
  nrow(lrt_chk) == 4 * 4
)

# Number of fitted Stage 2 models on disk.
n_primary <- length(list.files(
  dirs$models,
  pattern = "^stage2_(race|sex|age|language)_M[0-3]\\.rds$"
))
n_exploratory <- length(list.files(
  dirs$models,
  pattern = "^stage2_exploratory_(race_5cat|age_group_4cat)\\.rds$"
))
cat(sprintf(
  "Stage 2 model RDS files on disk: %d primary + %d exploratory\n",
  n_primary, n_exploratory
))
stopifnot(n_primary == 16, n_exploratory == 2)

cat("Stage 2 self-check: PASS\n")
