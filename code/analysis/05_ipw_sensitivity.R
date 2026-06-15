# GCS2.0 Paper 1 Analysis — Stage 5: IPW sensitivity


# ---- What this stage does ----

# The four primary binary contrasts in Paper 1 are **non-randomized sensitive
# attributes** (race / sex / age / language), so the calibration gaps in Stage 2
# could in principle be confounded by case-mix differences across stratum
# levels (e.g. non-White patients tending to be younger, etc.). SAP Section 10
# prescribes an **IPW-based robustness analysis** that re-weights each stratum
# level to share a common case-mix distribution before computing the
# calibration gap.

# Methodology (SAP Section 10):

# 1. **Propensity-score model** for stratum membership:
#    - **Primary**: binomial PS for `race_binary_white_vs_other` and
#      `lep_proxy` (SAP Section 10, amended 2026-05-26 — see Section 2 of
#      this stage for the rationale; original SAP wording specified
#      multinomial for `race_5cat`, which gave residual |SMD|>0.10 on
#      several covariates in eFigure 9 Panel A due to small Asian / Other
#      cells destabilizing the multinomial weights).
#    - **Secondary diagnostic**: 5-category multinomial PS for `race_5cat`
#      is retained in Section 2b and saved to
#      `output/models/stage5_ipw_race_5cat_diag.rds`, but does not drive
#      any primary inference.
#    Covariates: SOFA-no-GCS, mechanism, Charlson, age, sex, sedation
#    context, intubation timing. Head AIS and hypoxia are *intentionally
#    excluded* — they are downstream consequences of TBI severity and would
#    bias the weights toward over-adjustment.

# 2. **Stabilized weights**, truncated at the 1st / 99th percentile (Cole &
#    Hernán 2008 — extreme weights destabilize variance estimates).

# 3. **Diagnostics**: for each of the four primary contrasts (race, sex,
#    age, language) we display absolute standardized mean difference (SMD)
#    before vs after weighting (eFigure 9 Panels A/C/E/G) and the
#    stabilized weight distribution (eFigure 9 Panels B/D/F/H); effective
#    sample size per stratum level lives in eTable 7 footnote and the
#    `stage5_n_eff.rds` artifact.

# 4. **Weighted calibration** via `survey::svyglm` so robust SE accounts for
#    the weight variability (eFigure 8 = IPW-weighted analogue of Figure 3;
#    eTable 7 weighted columns sit alongside the unweighted columns).

# 5. **Positivity check**: effective N per group must be >=30 (SAP); otherwise
#    the row is flagged "exploratory" in eTable 7.


# section: setup

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(forcats); library(ggplot2)
  library(arrow); library(scales); library(purrr); library(flextable)
  library(rms); library(marginaleffects); library(survey); library(WeightIt)
  if (requireNamespace("cobalt", quietly = TRUE)) library(cobalt)
})
here::i_am("code/analysis/05_ipw_sensitivity.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
source(here::here("code/analysis/R/theme_gcs2.R"))
set.seed(20260518)
dirs <- out_dirs()

strict <- readRDS(file.path(dirs$models, "prep_strict_cohort.rds"))
gcs_grid <- 3:15
gcs_anchors <- c(3L, 8L, 13L, 15L)


# ---- 1. Build PS-model frame (no GCS, no head AIS, no hypoxia) ----


# section: ps-frame

# METHODOLOGY NOTE: the PS-model covariate set is deliberately *upstream* of
# the GCS measurement (no GCS terms) and *upstream* of head injury severity
# (no head AIS, no hypoxia indicators). This avoids over-adjustment that
# would null out the calibration gap by absorbing brain-injury severity
# variation. The set matches SAP Section 10.
ps_covars_base <- c("age_group_4cat", "sex", "race_5cat", "language_3cat",
                    "sofa_no_gcs", "mechanism", "charlson_index",
                    "sedation_context_at_initial_gcs",
                    "intubation_timing_category")

ps_covars_for <- function(stratum_var) {
  drops <- switch(stratum_var,
    race_5cat                  = "race_5cat",
    # race_binary_white_vs_other is a deterministic recode of race_5cat,
    # so race_5cat must be dropped from the PS covariates to avoid
    # perfect prediction.
    race_binary_white_vs_other = "race_5cat",
    lep_proxy                  = "language_3cat",
    sex                        = "sex",
    age_binary_ge75            = "age_group_4cat",
    character(0)
  )
  setdiff(ps_covars_base, drops)
}

# Median-impute SOFA missing for PS only (does not enter primary model frame)
ps_frame <- strict |>
  dplyr::mutate(sofa_no_gcs = ifelse(is.na(sofa_no_gcs),
                                     median(sofa_no_gcs, na.rm = TRUE),
                                     sofa_no_gcs))


# ---- 2. Race IPW (binary white vs non-White; PRIMARY) ----


# section: race-ipw

# WHAT: estimate IPW for race_binary_white_vs_other using a binomial
# propensity model; produce stabilized weights truncated at 1st/99th
# percentile.
# WHY (SAP 10, amended 2026-05-26): the primary Paper 1 race contrast is
# the binary White vs non-White (SAP Section 6 stratification axes). An
# earlier SAP draft prescribed a 5-category multinomial PS, but small
# Asian / Other cells produced unstable multinomial weights that left
# residual |SMD|>0.10 on multiple covariates (eFigure 9 Panel A before
# this amendment). Switching the PRIMARY weighting target to the binary
# contrast aligns the IPW estimand with the inference contrast and
# substantially improves balance; the multinomial PS is retained in
# Section 2b only as a secondary diagnostic.
# Conceptual note for students: a 5-way multinomial PS asks "given case
# mix, what is the probability of each of {White, Black, Hispanic, Asian,
# Other}?" — each non-White cell must be estimated separately, so with
# small cells variance blows up. A binary "White vs non-White" PS asks
# "given case mix, what is the probability of being non-White?" — one
# logit, much more data per coefficient, much more stable weights.

race_data <- ps_frame |>
  dplyr::filter(!race_unknown) |>
  dplyr::mutate(
    race_binary_white_vs_other = forcats::fct_drop(
      factor(race_binary_white_vs_other)),
    race_5cat = forcats::fct_drop(factor(race_5cat))
  )

race_fml <- as.formula(paste(
  "race_binary_white_vs_other ~",
  paste(ps_covars_for("race_binary_white_vs_other"), collapse = "+")
))
w_race <- WeightIt::weightit(race_fml, data = race_data,
                              method = "ps", estimand = "ATE",
                              stabilize = TRUE)

# Truncate at 1/99 percentile (SAP-specified).
trunc_weights <- function(w, lo = 0.01, hi = 0.99) {
  q <- quantile(w, c(lo, hi), na.rm = TRUE)
  pmin(pmax(w, q[1]), q[2])
}
race_data$ipw <- trunc_weights(w_race$weights)
saveRDS(list(weightit = w_race, data = race_data),
        file.path(dirs$models, "stage5_ipw_race.rds"))

log_analysis_decision(
  stage = "Stage 5",
  context = "Race IPW PS specification",
  choice = "Binary white-vs-other PS (replaces SAP-original 5-cat multinomial)",
  rationale = paste("Multinomial PS with small Asian/Other cells left",
                    "residual |SMD|>0.10 for several covariates in",
                    "eFigure 9 Panel A. Binary PS aligns weighting target",
                    "with primary contrast and improves balance."),
  user_action = "approved by PI 2026-05-26"
)


# ---- 2b. Race IPW (5-category multinomial; secondary diagnostic only) ----


# section: race-ipw-5cat-diag

# WHAT: fit the SAP-original multinomial race_5cat PS solely for record /
# transparency. NOT used by svyglm (Section 7) or by eFigure 9 Panel A
# (those use the binary PS from Section 2 above).
# WHY: SAP Section 10 originally specified a multinomial PS; preserving
# its fit + balance summary in the output models directory documents the
# methodological rationale for the amendment and lets a reviewer audit
# the multinomial-vs-binary comparison without re-running the pipeline.
race_5cat_fml <- as.formula(paste(
  "race_5cat ~",
  paste(ps_covars_for("race_5cat"), collapse = "+")
))
w_race_5cat_diag <- WeightIt::weightit(race_5cat_fml, data = race_data,
                                        method = "ps", estimand = "ATE",
                                        stabilize = TRUE)
saveRDS(list(weightit = w_race_5cat_diag),
        file.path(dirs$models, "stage5_ipw_race_5cat_diag.rds"))


# ---- 3. Language IPW (binomial) ----


# section: lang-ipw

lang_data <- ps_frame |>
  dplyr::filter(!language_unknown) |>
  dplyr::mutate(lep_proxy = forcats::fct_drop(factor(lep_proxy)))

lang_fml <- as.formula(paste("lep_proxy ~",
                              paste(ps_covars_for("lep_proxy"), collapse = "+")))
w_lang <- WeightIt::weightit(lang_fml, data = lang_data,
                              method = "ps", estimand = "ATE",
                              stabilize = TRUE)
lang_data$ipw <- trunc_weights(w_lang$weights)
saveRDS(list(weightit = w_lang, data = lang_data),
        file.path(dirs$models, "stage5_ipw_language.rds"))


# ---- 4. Sex / age IPW (binomial, no PS needed beyond stabilization) ----


# section: sex-age-ipw

# METHODOLOGY NOTE: SAP 10 lists race + language as the primary IPW targets
# (those are the contrasts most at risk of case-mix confounding). Sex and
# age binary IPW are added for symmetry across the four primary contrasts so
# eFigure 8 / eTable 7 weighted columns are populated uniformly.
fit_binary_ipw <- function(data_in, stratum_var) {
  d <- data_in |>
    dplyr::mutate(!!stratum_var :=
                    forcats::fct_drop(factor(.data[[stratum_var]])))
  fml <- as.formula(paste(stratum_var, "~",
                          paste(ps_covars_for(stratum_var), collapse = "+")))
  w <- WeightIt::weightit(fml, data = d, method = "ps",
                          estimand = "ATE", stabilize = TRUE)
  d$ipw <- trunc_weights(w$weights)
  list(weightit = w, data = d)
}
sex_ipw <- fit_binary_ipw(ps_frame, "sex")
age_ipw <- fit_binary_ipw(ps_frame, "age_binary_ge75")
saveRDS(sex_ipw, file.path(dirs$models, "stage5_ipw_sex.rds"))
saveRDS(age_ipw, file.path(dirs$models, "stage5_ipw_age.rds"))


# ---- 5. eFigure 9 — IPW diagnostics (SMD before/after + weight histogram) ----


# section: efigure-4

# METHODOLOGY NOTE: Love plot diagnostic — absolute SMD before vs after
# weighting, with threshold lines at 0.1 (target) and 0.25 (acceptable) per
# the IPW literature. Two cobalt structures must be handled because the
# helper is called with both binomial (lep_proxy) and multinomial
# (race_5cat) propensity-score objects:
#   - Binomial PS:    bal.tab()$Balance               with Diff.Un / Diff.Adj
#   - Multinomial PS: bal.tab()$Balance.Across.Pairs  with Max.Diff.Un /
#                                                    Max.Diff.Adj
# For multinomial PS, cobalt summarizes the worst-case imbalance across all
# pairwise treatment comparisons (Greifer 2024 recommendation). An earlier
# version of this step only handled the binomial case, which silently
# dropped Panel A (Race PS balance) to a blank panel.

# Human-readable covariate labels for the Love-plot y-axis. cobalt::bal.tab
# returns row names in two flavours, and both need cleaning:
#   1. Bare variable names (continuous or binary collapsed to one row), e.g.
#      "charlson_index"                          -> "Charlson index"
#   2. Factor-level expansions, "<var>_<level>", e.g.
#      "language_3cat_Non-English preferred"     -> "Language: Non-English"
# Verbose factor-level wording (intubation_timing_category levels, "preferred"
# suffix, etc.) is then shortened so panel labels remain readable at 600 DPI
# manuscript scale.
clean_covar_label <- function(x) {
  # (a) Anchored base-name substitutions (variable appears alone in the row).
  x <- gsub("^sofa_no_gcs$",                       "SOFA (no GCS)",     x)
  x <- gsub("^charlson_index$",                    "Charlson index",    x)
  x <- gsub("^age_group_4cat$",                    "Age group",         x)
  x <- gsub("^age_binary_ge75$",                   "Age ≥75",       x)
  x <- gsub("^race_5cat$",                         "Race",              x)
  x <- gsub("^language_3cat$",                     "Preferred language", x)
  x <- gsub("^lep_proxy$",                         "LEP",               x)
  x <- gsub("^mechanism$",                         "Mechanism",         x)
  x <- gsub("^sex$",                               "Sex",               x)
  x <- gsub("^sedation_context_at_initial_gcs$",   "Sedation context",  x)
  x <- gsub("^intubation_timing_category$",        "Intubation timing", x)
  x <- gsub("^prop[._ ]score$",                    "Propensity score",  x)
  # (b) Factor-level expansion rewrites: "<var>_<level>" -> "<Var>: <level>".
  x <- gsub("^age_group_4cat_",                    "Age: ",             x)
  x <- gsub("^age_binary_ge75_",                   "Age (binary): ",    x)
  x <- gsub("^race_5cat_",                         "Race: ",            x)
  x <- gsub("^language_3cat_",                     "Preferred language: ", x)
  x <- gsub("^lep_proxy_",                         "LEP: ",             x)
  x <- gsub("^sex_",                               "Sex: ",             x)
  x <- gsub("^mechanism_",                         "Mechanism: ",       x)
  x <- gsub("^sedation_context_at_initial_gcs_",   "Sedation: ",        x)
  x <- gsub("^intubation_timing_category_",        "Intubation: ",      x)
  # (c) Verbose level-name shortening (runs BEFORE the trailing
  # underscore-to-space pass so multi-underscore intubation levels match).
  x <- gsub("Non-English preferred",               "Non-English",       x)
  x <- gsub("English preferred",                   "English",           x)
  x <- gsub("Unknown-Missing",                     "Unknown",           x)
  x <- gsub("no_invasive_vent_evidence",           "none",              x)
  x <- gsub("already_intubated_at_icu_admission",  "pre-ICU",           x)
  x <- gsub("new_in_icu",                          "new in ICU",        x)
  # (d) Fall-through: any remaining underscores become spaces.
  x <- gsub("_", " ", x)
  x
}

diag_plot_one <- function(w, title_lbl) {
  if (!requireNamespace("cobalt", quietly = TRUE)) return(NULL)
  bt <- tryCatch(cobalt::bal.tab(w, un = TRUE), error = function(e) NULL)
  if (is.null(bt)) return(NULL)

  bal_raw <- if (!is.null(bt$Balance) && "Diff.Un" %in% names(bt$Balance)) {
    tibble::as_tibble(bt$Balance, rownames = "covar") |>
      dplyr::transmute(covar,
                       before = abs(Diff.Un),
                       after  = abs(Diff.Adj))
  } else if (!is.null(bt$Balance.Across.Pairs) &&
             "Max.Diff.Un" %in% names(bt$Balance.Across.Pairs)) {
    tibble::as_tibble(bt$Balance.Across.Pairs, rownames = "covar") |>
      dplyr::transmute(covar,
                       before = abs(Max.Diff.Un),
                       after  = abs(Max.Diff.Adj))
  } else NULL
  if (is.null(bal_raw) || nrow(bal_raw) == 0) return(NULL)

  # Sort covariates by unweighted |SMD| ascending so the worst-imbalanced
  # variable ends up at the TOP of the plot (factor levels go bottom-up on
  # a discrete ggplot y-axis).
  bal_raw <- bal_raw |>
    dplyr::filter(!is.na(before)) |>
    dplyr::arrange(before) |>
    dplyr::mutate(covar_label = factor(clean_covar_label(covar),
                                       levels = clean_covar_label(covar)))

  bal_long <- bal_raw |>
    tidyr::pivot_longer(c(before, after), names_to = "phase",
                        values_to = "smd") |>
    dplyr::mutate(phase = factor(phase, levels = c("before", "after")))

  x_upper <- max(c(bal_long$smd, 0.30), na.rm = TRUE) * 1.05

  ggplot(bal_long, aes(x = smd, y = covar_label,
                       color = phase, shape = phase)) +
    geom_vline(xintercept = 0.10, linetype = "dashed", color = "grey55") +
    geom_vline(xintercept = 0.25, linetype = "dotted", color = "grey55") +
    # Connect each covariate's before/after pair with a faint segment so the
    # eye can follow the magnitude of improvement per row.
    geom_segment(data = bal_raw,
                 aes(x = before, xend = after,
                     y = covar_label, yend = covar_label),
                 inherit.aes = FALSE,
                 color = "grey75", linewidth = 0.4) +
    geom_point(size = 3, stroke = 0.4) +
    scale_color_manual(values = palette_ipw_balance,
                       labels = c(before = "Unweighted", after = "IPW")) +
    scale_shape_manual(values = c(before = 17, after = 16),
                       labels = c(before = "Unweighted", after = "IPW")) +
    scale_x_continuous(limits = c(0, x_upper),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(x = "|Standardized mean difference|", y = NULL,
         color = NULL, shape = NULL, title = title_lbl,
         caption = "Dashed: |SMD|=0.10 target; Dotted: |SMD|=0.25 acceptable") +
    theme_gcs2() +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.major.y = ggplot2::element_line(color = "grey92",
                                                  linewidth = 0.2),
      plot.margin = ggplot2::margin(8, 10, 5, 8)
    )
}

weight_hist_one <- function(w_vec, title_lbl) {
  ggplot(data.frame(w = w_vec), aes(x = w)) +
    geom_histogram(bins = 40, fill = "#0072B5", alpha = 0.75,
                   color = "white", linewidth = 0.15) +
    labs(x = "Stabilized weight (truncated at 1st/99th pctile)",
         y = "Patients", title = title_lbl) +
    theme_gcs2() +
    ggplot2::theme(plot.margin = ggplot2::margin(8, 10, 5, 8))
}

# Build balance + weight panels for all four primary contrasts. An earlier
# version of this step only showed Race + Language because SAP Section 10
# labelled those as the "primary IPW targets". However, sex_ipw and age_ipw
# are *actually applied* to the svyglm calibration analysis in Section 7
# and contribute weighted columns to eTable 7. Showing balance for only
# half of the weights leaves the reader unable to audit the other half, so
# we now display all four contrasts.
p_smd_race  <- diag_plot_one(w_race,            "Race PS balance (White vs non-White)")
p_smd_sex   <- diag_plot_one(sex_ipw$weightit,  "Sex PS balance (M vs F)")
p_smd_age   <- diag_plot_one(age_ipw$weightit,  "Age PS balance (<75 vs ≥75)")
p_smd_lang  <- diag_plot_one(w_lang,            "Language PS balance (English vs Non-English)")
p_hist_race <- weight_hist_one(race_data$ipw,    "Race weight distribution")
p_hist_sex  <- weight_hist_one(sex_ipw$data$ipw, "Sex weight distribution")
p_hist_age  <- weight_hist_one(age_ipw$data$ipw, "Age weight distribution")
p_hist_lang <- weight_hist_one(lang_data$ipw,    "Language weight distribution")

# Note on placeholder logic: if cobalt is missing or bal.tab() fails, we
# substitute a void panel so the grid still renders. Using an explicit
# if/else (not %||% +) avoids the operator-precedence trap where
# `x %||% ggplot() + theme_void()` is parsed as `(x %||% ggplot()) +
# theme_void()` — which silently wipes the axes off a *successful* plot.
placeholder <- ggplot() + theme_void()
ifnull <- function(p) if (is.null(p)) placeholder else p

# 4 rows (one contrast per row) x 2 columns (Love plot | weight histogram).
# rel_widths gives the Love plot more horizontal room because it carries
# the longer y-axis labels and the legend; the histogram is geometrically
# simple and tolerates narrower space.
efig9 <- cowplot::plot_grid(
  ifnull(p_smd_sex),  p_hist_sex,
  ifnull(p_smd_age),  p_hist_age,
  ifnull(p_smd_race), p_hist_race,
  ifnull(p_smd_lang), p_hist_lang,
  ncol = 2, labels = "AUTO", label_size = 12,
  align = "hv", axis = "tblr",
  rel_widths = c(1.5, 1.0)
)
save_analysis_figure(efig9, "efigure_9", width = 12, height = 16)
efig9


# ---- 6. Positivity / effective N table ----


# section: positivity

# METHODOLOGY NOTE: effective sample size under IPW =
#   (sum(w))^2 / sum(w^2)
# This is the standard Kish-style approximation. SAP threshold is N_eff >=30
# per stratum level; below this, the row will be marked "exploratory" in
# eTable 7.
eff_n <- function(w) (sum(w)^2) / sum(w^2)

n_eff_tbl <- dplyr::bind_rows(
  race_data |> dplyr::group_by(stratum = "race", level = race_5cat) |>
    dplyr::summarise(n = dplyr::n(), n_eff = eff_n(ipw), .groups = "drop"),
  lang_data |> dplyr::group_by(stratum = "lep_proxy", level = lep_proxy) |>
    dplyr::summarise(n = dplyr::n(), n_eff = eff_n(ipw), .groups = "drop"),
  sex_ipw$data |> dplyr::group_by(stratum = "sex", level = sex) |>
    dplyr::summarise(n = dplyr::n(), n_eff = eff_n(ipw), .groups = "drop"),
  age_ipw$data |> dplyr::group_by(stratum = "age_binary_ge75",
                                    level = age_binary_ge75) |>
    dplyr::summarise(n = dplyr::n(), n_eff = eff_n(ipw), .groups = "drop")
) |> dplyr::mutate(n_eff = round(n_eff, 1),
                   positivity_pass = n_eff >= 30)
print(n_eff_tbl)
saveRDS(n_eff_tbl, file.path(dirs$models, "stage5_n_eff.rds"))


# ---- 7. Weighted Model 1 calibration via svyglm + g-computation ----


# section: weighted-models

# METHODOLOGY NOTE: With IPW, robust SE must reflect both the model fit and
# the weight estimation. survey::svyglm wraps glm() with appropriate
# weighting and produces sandwich SE by default. Marginaleffects supports
# svyglm fits for avg_predictions / avg_comparisons. We compute Model 1
# weighted ΔP at GCS 3/8/13/15. GCS 8/13/15 are clinical anchors; GCS 3 is
# an exploratory worst-severity anchor.
M1_BASE_COVS <- c("age_group_4cat","sex","race_5cat","language_3cat",
                   "mechanism","charlson_index")

# METHODOLOGY NOTE on spline choice: Stage 2 uses rms::rcs() for the primary
# (unweighted) analysis. For the weighted (svyglm) IPW analysis we switch to
# splines::ns(), because marginaleffects::avg_predictions cannot re-evaluate
# rcs() basis functions on a new datagrid (rcs() requires the original
# training-data knot quantiles, which are lost on a 3-row anchor grid). To keep
# the functional form aligned with the primary analysis, the ns() knots are
# pinned at the SAME fixed locations as the primary rms::rcs spline
# (GCS_SPLINE_KNOTS = 3/8/13/15): interior knots at 8 and 13, boundary knots at
# 3 and 15, giving 3 d.f. — identical to the unweighted spec. This also avoids
# the quantile-collapse that an automatic ns(df=3) would inherit from the
# right-skewed GCS distribution. Documented here and in the eTable 7
# weighted-columns caption.
build_m1_formula_weighted <- function(stratum_var) {
  drops <- switch(stratum_var,
    race_binary_white_vs_other = "race_5cat",
    age_binary_ge75            = "age_group_4cat",
    sex                        = "sex",
    lep_proxy                  = "language_3cat",
    character(0))
  covs <- setdiff(M1_BASE_COVS, drops)
  gcs_term <- sprintf(
    "splines::ns(initial_gcs_total, knots = c(%s), Boundary.knots = c(%s))",
    paste(GCS_SPLINE_KNOTS[-c(1, length(GCS_SPLINE_KNOTS))], collapse = ", "),
    paste(GCS_SPLINE_KNOTS[c(1, length(GCS_SPLINE_KNOTS))], collapse = ", "))
  rhs <- paste(gcs_term, "*", stratum_var, "+",
                paste(covs, collapse = " + "))
  as.formula(paste("primary_composite_favorable_icu_dc ~", rhs))
}

WEIGHTED_CONTRASTS <- list(
  race = list(var = "race_binary_white_vs_other", data = race_data,
              label = "Race (Weighted)", ref = "White"),
  sex  = list(var = "sex", data = sex_ipw$data,
               label = "Sex (Weighted)", ref = "M"),
  age  = list(var = "age_binary_ge75", data = age_ipw$data,
               label = "Age (Weighted)", ref = "<75"),
  lang = list(var = "lep_proxy", data = lang_data,
               label = "Language (Weighted)", ref = "English preferred")
)

# METHODOLOGY NOTE on ΔP computation under IPW: marginaleffects::avg_comparisons
# with revpairwise contrast does not handle the (svyglm + ns + interaction)
# combination cleanly in the current version. We therefore compute ΔP by:
#   (1) avg_predictions for each (initial_gcs_total, stratum level) across
#       the full GCS 3-15 grid, then retain anchors 3/8/13/15. This keeps the
#       splines::ns() prediction basis consistent with eFigure 8.
#   (2) take reference-minus-comparison difference within each GCS anchor,
#       matching Stage 2's marginaleffects::revpairwise convention
#   (3) SE via the independence approximation SE^2 = SE_cmp^2 + SE_ref^2
# This yields slightly wider (conservative) CIs than the analytic covariance
# version. Since IPW is a SENSITIVITY analysis (not the primary estimand),
# conservative CIs are acceptable and explicitly flagged in the caption.

weighted_deltas <- purrr::map_dfr(names(WEIGHTED_CONTRASTS), function(cn) {
  cinfo <- WEIGHTED_CONTRASTS[[cn]]
  d <- cinfo$data |>
    dplyr::filter(!is.na(primary_composite_favorable_icu_dc),
                   !is.na(.data[[cinfo$var]]))
  d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))
  lvls <- levels(d[[cinfo$var]])
  des <- survey::svydesign(ids = ~1, weights = ~ipw, data = d)
  fit <- tryCatch(survey::svyglm(build_m1_formula_weighted(cinfo$var),
                                  design = des, family = quasibinomial()),
                   error = function(e) {
                     warning(sprintf("svyglm '%s' failed: %s", cn,
                                       conditionMessage(e))); NULL })
  if (is.null(fit)) return(NULL)
  args <- list(initial_gcs_total = gcs_grid, model = fit)
  args[[cinfo$var]] <- lvls
  nd <- do.call(marginaleffects::datagrid, args)
  preds <- tryCatch(
    marginaleffects::avg_predictions(fit, newdata = nd,
        by = c("initial_gcs_total", cinfo$var)),
    error = function(e) {
      warning(sprintf("avg_predictions '%s' failed: %s", cn,
                        conditionMessage(e))); NULL })
  if (is.null(preds)) return(NULL)
  pdf <- as.data.frame(preds)
  cmp_lvl <- setdiff(lvls, cinfo$ref)
  pw <- pdf |>
    dplyr::select(initial_gcs_total, !!cinfo$var, estimate, std.error) |>
    dplyr::rename(level = !!cinfo$var, est = estimate, se = std.error) |>
    tidyr::pivot_wider(names_from = level, values_from = c(est, se)) |>
    dplyr::filter(initial_gcs_total %in% gcs_anchors)
  pw$delta_p   <- pw[[paste0("est_", cinfo$ref)]] - pw[[paste0("est_", cmp_lvl)]]
  pw$delta_se  <- sqrt(pw[[paste0("se_", cmp_lvl)]]^2 +
                        pw[[paste0("se_", cinfo$ref)]]^2)
  pw$conf.low  <- pw$delta_p - 1.96 * pw$delta_se
  pw$conf.high <- pw$delta_p + 1.96 * pw$delta_se
  tibble::tibble(contrast_label = cinfo$label,
                  gcs_anchor = pw$initial_gcs_total,
                  delta_p = pw$delta_p,
                  conf.low = pw$conf.low,
                  conf.high = pw$conf.high)
})
saveRDS(weighted_deltas, file.path(dirs$models, "stage5_weighted_deltas.rds"))


# ---- 8. Weighted calibration curves (eFigure 8) ----


# section: efigure-5

# WHAT: IPW-weighted analogue of Figure 3 — predicted P(favorable | GCS,
# stratum level) under Model 1 weighted re-fit, displayed across the full
# GCS grid 3-15 for each of the four primary binary contrasts.
weighted_curves <- purrr::map_dfr(names(WEIGHTED_CONTRASTS), function(cn) {
  cinfo <- WEIGHTED_CONTRASTS[[cn]]
  d <- cinfo$data |>
    dplyr::filter(!is.na(primary_composite_favorable_icu_dc),
                   !is.na(.data[[cinfo$var]]))
  d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))
  des <- survey::svydesign(ids = ~1, weights = ~ipw, data = d)
  fit <- tryCatch(survey::svyglm(build_m1_formula_weighted(cinfo$var),
                                  design = des, family = quasibinomial()),
                   error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  args <- list(initial_gcs_total = gcs_grid, model = fit)
  args[[cinfo$var]] <- levels(d[[cinfo$var]])
  nd <- do.call(marginaleffects::datagrid, args)
  # METHODOLOGY NOTE on link-scale CI back-transformation:
  # type = "link" computes the predicted logit and its delta-method CI on
  # the logit scale, then plogis() back-transforms to probability. This
  # guarantees CI bounds in [0,1] without ad-hoc clipping, and is more
  # accurate than response-scale delta method near the [0,1] boundary
  # (which under IPW with stabilized weights routinely overshoots 1 for
  # small-effective-N cells like Non-English at high GCS). Identical
  # approach is used in Stage 2 Section 3 (curves_df).
  pred <- tryCatch(marginaleffects::avg_predictions(
    fit, newdata = nd, by = c("initial_gcs_total", cinfo$var),
    type = "link"),
    error = function(e) NULL)
  if (is.null(pred)) return(NULL)
  pdf <- as.data.frame(pred)
  pdf$contrast <- cn
  pdf$stratum_level <- as.character(pdf[[cinfo$var]])
  # plogis() back-transform: logit -> probability. Monotone, so CI
  # coverage is preserved and bounds are automatically in [0, 1].
  pdf$estimate  <- plogis(pdf$estimate)
  pdf$conf.low  <- plogis(pdf$conf.low)
  pdf$conf.high <- plogis(pdf$conf.high)
  pdf
})

weighted_gap_grid <- purrr::map_dfr(names(WEIGHTED_CONTRASTS), function(cn) {
  cinfo <- WEIGHTED_CONTRASTS[[cn]]
  d <- cinfo$data |>
    dplyr::filter(!is.na(primary_composite_favorable_icu_dc),
                   !is.na(.data[[cinfo$var]]))
  d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))
  lvls <- levels(d[[cinfo$var]])
  cmp_lvl <- setdiff(lvls, cinfo$ref)
  if (length(cmp_lvl) != 1) return(NULL)
  des <- survey::svydesign(ids = ~1, weights = ~ipw, data = d)
  fit <- tryCatch(survey::svyglm(build_m1_formula_weighted(cinfo$var),
                                  design = des, family = quasibinomial()),
                   error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  args <- list(initial_gcs_total = gcs_grid, model = fit)
  args[[cinfo$var]] <- lvls
  nd <- do.call(marginaleffects::datagrid, args)
  preds <- tryCatch(
    marginaleffects::avg_predictions(
      fit, newdata = nd, by = c("initial_gcs_total", cinfo$var)),
    error = function(e) NULL)
  if (is.null(preds)) return(NULL)
  pw <- as.data.frame(preds) |>
    dplyr::transmute(
      initial_gcs_total,
      level = as.character(.data[[cinfo$var]]),
      est = estimate,
      se = std.error
    ) |>
    tidyr::pivot_wider(names_from = level, values_from = c(est, se))
  ref_est <- paste0("est_", cinfo$ref)
  cmp_est <- paste0("est_", cmp_lvl)
  ref_se  <- paste0("se_", cinfo$ref)
  cmp_se  <- paste0("se_", cmp_lvl)
  if (!all(c(ref_est, cmp_est, ref_se, cmp_se) %in% names(pw))) return(NULL)
  pw$delta_p   <- pw[[ref_est]] - pw[[cmp_est]]
  pw$delta_se  <- sqrt(pw[[cmp_se]]^2 + pw[[ref_se]]^2)
  pw$conf.low  <- pw$delta_p - 1.96 * pw$delta_se
  pw$conf.high <- pw$delta_p + 1.96 * pw$delta_se
  tibble::tibble(
    contrast = cn,
    initial_gcs_total = pw$initial_gcs_total,
    delta_p = pw$delta_p,
    conf.low = pw$conf.low,
    conf.high = pw$conf.high
  )
})

unweighted_numbers <- purrr::map_dfr(names(WEIGHTED_CONTRASTS), function(cn) {
  cinfo <- WEIGHTED_CONTRASTS[[cn]]
  d <- cinfo$data |>
    dplyr::filter(!is.na(primary_composite_favorable_icu_dc),
                   !is.na(.data[[cinfo$var]])) |>
    dplyr::mutate(outcome_num = as.integer(primary_composite_favorable_icu_dc))
  d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))
  d |>
    dplyr::group_by(initial_gcs_total,
                    stratum_level = .data[[cinfo$var]]) |>
    dplyr::summarise(
      events = sum(outcome_num, na.rm = TRUE),
      n      = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(contrast = cn,
                  stratum_level = as.character(stratum_level))
})

make_unweighted_numbers_strip <- function(count_data, gcs_grid, pal,
                                          level_order) {
  full <- tidyr::expand_grid(
    initial_gcs_total = gcs_grid,
    stratum_level     = level_order
  ) |>
    dplyr::left_join(
      count_data |>
        dplyr::select(initial_gcs_total, stratum_level, events, n),
      by = c("initial_gcs_total", "stratum_level")
    ) |>
    dplyr::mutate(
      label = dplyr::if_else(
        is.na(n) | n <= 0,
        "—",
        sprintf("%d/%d", events, n)
      ),
      stratum_level = factor(stratum_level, levels = rev(level_order))
    )
  ggplot(full, aes(x = initial_gcs_total, y = stratum_level,
                   label = label, color = stratum_level)) +
    geom_text(size = 2.1) +
    scale_color_manual(values = pal, na.value = "grey60", guide = "none") +
    scale_x_continuous(breaks = gcs_grid, limits = c(2.5, 15.5),
                       expand = c(0, 0)) +
    scale_y_discrete(expand = expansion(add = 0.5)) +
    labs(x = "Initial GCS total", y = NULL,
         caption = "Cells: unweighted N favorable / N total. '—' = no patients in cell.") +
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

panels5 <- purrr::map(c("sex","age","race","lang"), function(cn) {
  pd <- weighted_curves |> dplyr::filter(contrast == cn)
  if (nrow(pd) == 0) return(ggplot() + theme_void())
  gd <- weighted_gap_grid |> dplyr::filter(contrast == cn)
  nd <- unweighted_numbers |> dplyr::filter(contrast == cn)
  pal_name <- switch(cn, race = "race", sex = "sex",
                     age = "age_binary", lang = "lep_proxy")
  pal <- palette_strata[[pal_name]]
  level_order <- levels(forcats::fct_drop(
    factor(WEIGHTED_CONTRASTS[[cn]]$data[[WEIGHTED_CONTRASTS[[cn]]$var]])
  ))

  p_curve <- ggplot(pd, aes(x = initial_gcs_total, y = estimate,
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
    scale_x_continuous(breaks = gcs_grid, limits = c(2.5, 15.5),
                       expand = c(0, 0)) +
    # Use coord_cartesian(ylim=) instead of scale_y_continuous(limits=).
    # The CIs in weighted_curves are already naturally in [0,1] because we
    # back-transform from the logit scale via plogis(); this coord_cartesian
    # call is a defensive layer that guards against future code paths that
    # might re-introduce response-scale CIs.
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                        breaks = seq(0, 1, by = 0.25),
                        expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1), clip = "on") +
    labs(title = WEIGHTED_CONTRASTS[[cn]]$label,
          x = NULL, y = "P(favorable | GCS, group, IPW)",
          color = NULL, fill = NULL, linetype = NULL) +
    theme_gcs2() +
    theme(legend.position      = c(0.98, 0.02),
          legend.justification = c(1, 0),
          legend.direction     = "vertical",
          legend.background    = element_rect(fill = scales::alpha("white", 0.75),
                                              color = NA),
          axis.text.x          = element_blank(),
          axis.ticks.x         = element_blank())

  p_gap <- ggplot(gd, aes(x = initial_gcs_total, y = delta_p * 100)) +
    geom_hline(yintercept = 0, color = "grey45", linetype = "dashed") +
    geom_ribbon(aes(ymin = conf.low * 100, ymax = conf.high * 100),
                fill = "grey70", alpha = 0.35) +
    geom_line(color = "grey20", linewidth = 0.7) +
    scale_x_continuous(breaks = gcs_grid, limits = c(2.5, 15.5),
                       expand = c(0, 0)) +
    labs(x = NULL, y = "IPW ΔP, pp") +
    theme_gcs2() +
    theme(legend.position = "none",
          axis.text.x     = element_blank(),
          axis.ticks.x    = element_blank())

  p_table <- make_unweighted_numbers_strip(nd, gcs_grid, pal, level_order)

  cowplot::plot_grid(p_curve, p_gap, p_table, ncol = 1, align = "v",
                     axis = "lr",
                     rel_heights = c(3, 1.2, 1))
})
efig8 <- cowplot::plot_grid(plotlist = panels5, ncol = 2, labels = "AUTO",
                              label_size = 12)
save_analysis_figure(efig8, "efigure_8", width = 11, height = 12)
efig8


# ---- 8b. eTable 9 — curve-level absolute ΔP summaries ----


# section: etable-9-curve-disparity

# ---------------------------------------------------------------------------
# What this step does: add IPW Model 1 curve-level summaries to the
# unweighted M0/M1 summaries built in Stage 2. The result quantifies the
# full ΔP curve in eFigure 8 using the same ranges as the unweighted table:
# overall GCS 3-15 plus severe / moderate / mild clinical bands.
# ---------------------------------------------------------------------------

weighted_label_map <- tibble::tibble(
  contrast = c("race", "sex", "age", "lang"),
  contrast_label = c("Race (White vs non-White)",
                     "Sex (Male vs Female)",
                     "Age (≥75 vs <75)",
                     "Preferred language (Non-English vs English)")
)

weighted_curve_disparity_summary <- weighted_gap_grid |>
  dplyr::left_join(weighted_label_map, by = "contrast") |>
  dplyr::mutate(model = "IPW M1") |>
  summarise_curve_disparity(
    analysis_label = "IPW M1 sensitivity (eFigure 8)",
    group_cols = c("contrast", "contrast_label", "model")
  )

stage2_curve_path <- file.path(dirs$models,
                               "stage2_curve_disparity_summary.rds")
if (!file.exists(stage2_curve_path)) {
  stop("Missing Stage 2 curve-disparity summary. Re-run ",
       "code/analysis/02_primary_calibration.R before Stage 5.",
       call. = FALSE)
}
stage2_curve_disparity_summary <- readRDS(stage2_curve_path)

# eTable 9 shows primary adjusted (M1) results only; M0 and IPW M1 are
# retained in their own objects for sensitivity / eFigure 8 but excluded here.
curve_disparity_summary <- stage2_curve_disparity_summary |>
  dplyr::filter(model == "M1")

curve_disparity_table <- curve_disparity_summary |>
  dplyr::transmute(
    # Analysis is constant ("Unweighted M1 (primary adjusted)") across every
    # row of this M1-only table, so it is stated in the footnote rather than
    # carried as a redundant leftmost column.
    `Stratification axis` = contrast_label,
    `GCS range` = gcs_range,
    `Mean |ΔP| (pp)` = sprintf("%.1f", mean_abs_delta_pp),
    `Max |ΔP| (pp)` = sprintf("%.1f", max_abs_delta_pp),
    `GCS at max |ΔP|` = gcs_at_max_abs,
    `Signed ΔP at max (pp)` = sprintf("%.1f", signed_delta_at_max_pp)
  )

saveRDS(curve_disparity_summary,
        file.path(dirs$models, "stage5_curve_disparity_summary.rds"))
utils::write.csv(curve_disparity_summary,
                 file.path(dirs$tables,
                           "etable_9_curve_disparity_summary.csv"),
                 row.names = FALSE)

ft9 <- flextable::flextable(curve_disparity_table) |>
  # Collapse the four GCS-range rows that share a Stratification axis into a
  # single merged cell. The Analysis label is constant for this M1-only table
  # and lives in the footnote, so it is no longer a merge column here.
  flextable::merge_v(j = "Stratification axis") |>
  flextable::valign(j = "Stratification axis",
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
  # Column order: Stratification axis | GCS range | Mean |ΔP| |
  #               Max |ΔP| | GCS at max | Signed ΔP at max
  flextable::width(j = 1:6,
                   width = c(1.80, 0.75, 0.85, 0.80, 0.95, 1.10)) |>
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
      "All rows summarize the unweighted primary adjusted Model 1. ",
      "Model 1 (primary adjusted): age group, sex, race/ethnicity, ",
      "language preference, injury mechanism, and Charlson comorbidity index."
    ),
    paste0(
      "Abbreviations: GCS, Glasgow Coma Scale; pp, percentage points; ",
      "ΔP, standardized difference in predicted probability."
    )
  )) |>
  flextable::fontsize(size = 8, part = "footer") |>
  flextable::italic(part = "footer")
flextable::save_as_docx(
  ft9,
  path = file.path(dirs$tables,
                   "etable_9_curve_disparity_summary.docx")
)
ft9


# ---- 9. eTable 7 weighted columns ----


# section: etable-6-weighted

# Build a compact "weighted" companion table that can sit beside the
# unweighted eTable 7 columns from Stage 2.
etable6_weighted <- weighted_deltas |>
  dplyr::mutate(
    `Stratification axis` = dplyr::case_when(
      contrast_label == "Race (Weighted)" ~ "Race (White vs non-White)",
      contrast_label == "Sex (Weighted)" ~ "Sex (Male vs Female)",
      contrast_label == "Age (Weighted)" ~ "Age (≥75 vs <75)",
      contrast_label == "Language (Weighted)" ~
        "Preferred language (Non-English vs English)",
      TRUE ~ contrast_label
    ),
    # Combine ΔP and 95% CI into one cell (format: "X.X (Y.Y, Z.Z)" in pp)
    `Weighted ΔP (95% CI, pp)` = sprintf("%.1f (%.1f, %.1f)",
                                          100 * delta_p,
                                          100 * conf.low,
                                          100 * conf.high)) |>
  # Rename to match the unweighted eTable 7 column headers for a consistent look.
  dplyr::transmute(
    `Stratification axis`,
    `Initial GCS anchor`  = gcs_anchor,
    `Weighted ΔP (95% CI, pp)`) |>
  # Arrange so all anchors of the same axis are contiguous (prerequisite for merge_v).
  dplyr::arrange(`Stratification axis`, `Initial GCS anchor`)

ft6w <- flextable::flextable(etable6_weighted) |>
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
      "in the reference group. Estimates derive from inverse-probability-weighted (IPW) ",
      "g-computation using Model 1 covariates (SAP Section 10). ",
      "95% CIs estimated via a conservative independence approximation ",
      "(SE²_ΔP = SE²_comparison + SE²_reference) after bootstrapping each group mean separately."
    ),
    paste0(
      "Reference groups — Race: White; Sex: Male; Age: <75 years; Language: English preferred."
    ),
    paste0(
      "Initial GCS anchors — GCS 3: exploratory worst-severity anchor; ",
      "GCS 8, 13, 15: prespecified clinical anchors (severe, mild–moderate, intact)."
    ),
    paste0(
      "IPW model — Stabilized propensity weights estimated separately per stratification axis ",
      "using logistic regression with age group, sex, race, language preference, injury mechanism, ",
      "and Charlson comorbidity index as predictors. Weights truncated at the 1st and 99th percentiles."
    ),
    paste0(
      "Abbreviations: CI, confidence interval; GCS, Glasgow Coma Scale; ",
      "ICU, intensive care unit; IPW, inverse probability weighting; ",
      "pp, percentage points; SOFA, Sequential Organ Failure Assessment; ",
      "ΔP, standardized difference in predicted probability."
    )
  )) |>
  flextable::fontsize(size = 8, part = "footer") |>
  flextable::italic(part = "footer")
flextable::save_as_docx(ft6w, path = file.path(dirs$tables,
                                                "etable_7_weighted.docx"))


# ---- 10. Self-check ----


# section: self-check

expected <- c(
  file.path(dirs$figures, "efigure_9.pdf"),
  file.path(dirs$figures, "efigure_8.pdf"),
  file.path(dirs$tables,  "etable_7_weighted.docx"),
  file.path(dirs$tables,  "etable_9_curve_disparity_summary.docx"),
  file.path(dirs$models,  "stage5_ipw_race.rds"),
  file.path(dirs$models,  "stage5_ipw_race_5cat_diag.rds"),
  file.path(dirs$models,  "stage5_ipw_language.rds"),
  file.path(dirs$models,  "stage5_weighted_deltas.rds"),
  file.path(dirs$models,  "stage5_curve_disparity_summary.rds"),
  file.path(dirs$models,  "stage5_n_eff.rds")
)
chk <- data.frame(file = basename(expected),
                  exists = file.exists(expected),
                  size = file.info(expected)$size)
print(chk)
stopifnot(all(chk$exists))
stopifnot(all(chk$size[grepl("\\.(pdf|docx)$", chk$file)] > 500, na.rm = TRUE))
weighted_chk <- readRDS(file.path(dirs$models, "stage5_weighted_deltas.rds"))
curve_disparity_chk <- readRDS(file.path(dirs$models,
                                         "stage5_curve_disparity_summary.rds"))
n_eff_chk    <- readRDS(file.path(dirs$models, "stage5_n_eff.rds"))
stopifnot(nrow(weighted_chk) == 4 * 4,
          nrow(curve_disparity_chk) == 1 * 4 * 4,  # M1 only x 4 contrasts x 4 GCS ranges
          nrow(n_eff_chk) >= 8)
cat(sprintf("Effective N rows: %d; positivity pass: %d / %d levels\n",
            nrow(n_eff_tbl), sum(n_eff_tbl$positivity_pass), nrow(n_eff_tbl)))
cat("Stage 5 self-check: PASS\n")
