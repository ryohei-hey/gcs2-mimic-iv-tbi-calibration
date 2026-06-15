# run_etable6_only.R
# Standalone script to regenerate etable_6.docx from saved RDS models.
# Run from the project root: Rscript code/analysis/run_etable6_only.R

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(forcats)
  library(arrow); library(rms); library(marginaleffects)
  library(flextable); library(officer); library(purrr)
})

here::i_am("code/analysis/run_etable6_only.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
source(here::here("code/analysis/R/theme_gcs2.R"))
set.seed(20260518)

dirs <- out_dirs()

# ---------------------------------------------------------------------------
# 1. Reconstruct strict_model_data
# ---------------------------------------------------------------------------
strict <- readRDS(file.path(dirs$models, "prep_strict_cohort.rds"))
strict_model_data <- strict |>
  dplyr::filter(!is.na(primary_composite_favorable_icu_dc)) |>
  dplyr::mutate(y = as.integer(primary_composite_favorable_icu_dc))

# ---------------------------------------------------------------------------
# 2. Contrast definitions (mirrors 02_primary_calibration.R)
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

gcs_grid <- 3:15

# ---------------------------------------------------------------------------
# 3. Reconstruct models list from saved RDS files + filtered data
# ---------------------------------------------------------------------------
models <- list()
for (cname in names(primary_contrasts)) {
  cinfo <- primary_contrasts[[cname]]
  d <- strict_model_data
  if (!is.null(cinfo$filter_expr)) d <- dplyr::filter(d, !!cinfo$filter_expr)
  d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))
  for (m in c("M0", "M1", "M2", "M3")) {
    key <- paste(cname, m, sep = "_")
    fit <- readRDS(file.path(dirs$models, paste0("stage2_", key, ".rds")))
    models[[key]] <- list(
      fit = fit, data = d, contrast = cname, model = m,
      knots_used = attr(fit, "knots_used"),
      label = cinfo$label
    )
  }
}
cat(sprintf("Models loaded: %d\n", length(models)))

# ---------------------------------------------------------------------------
# 4. LRT results
# ---------------------------------------------------------------------------
lrt_rows <- readRDS(file.path(dirs$models, "stage2_global_lrt.rds"))

# ---------------------------------------------------------------------------
# 5. Helper: counterfactual datagrid for anchor GCS values
# ---------------------------------------------------------------------------
make_anchor_datagrid <- function(fit, gcs_values) {
  marginaleffects::datagrid(
    initial_gcs_total = gcs_values,
    grid_type = "counterfactual",
    model = fit
  )
}

# ---------------------------------------------------------------------------
# 6. etable-7-full-gcs section (copied verbatim from 02_primary_calibration.R)
# ---------------------------------------------------------------------------

# Step A: primary binary contrasts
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
      warning(sprintf("eTable 6 primary contrast '%s' failed: %s", cname,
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

# Step B: exploratory full-category contrasts
exploratory_full <- purrr::map_dfr(list(
  list(var = "race_5cat",      filter = quote(!race_unknown),
       label = "Race / ethnicity (5-cat, exploratory)"),
  list(var = "age_group_4cat", filter = NULL,
       label = "Age group (4-cat, exploratory)")
), function(cinfo) {
  d <- strict_model_data
  if (!is.null(cinfo$filter)) d <- dplyr::filter(d, !!cinfo$filter)
  d[[cinfo$var]] <- forcats::fct_drop(factor(d[[cinfo$var]]))
  fit <- readRDS(file.path(dirs$models,
                           sprintf("stage2_exploratory_%s.rds", cinfo$var)))
  cmp <- tryCatch(
    marginaleffects::avg_comparisons(
      fit,
      variables = setNames(list("reference"), cinfo$var),
      newdata = make_anchor_datagrid(fit, gcs_grid),
      by = c("initial_gcs_total")),
    error = function(e) {
      warning(sprintf("eTable 6 exploratory contrast '%s' failed: %s",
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

# Exploratory full-category contrasts are retained as an analysis and saved to
# disk, but EXCLUDED from the published eTable 6 (decision 2026-05-29).
if (nrow(exploratory_full) > 0) {
  dir.create(dirs$data, recursive = TRUE, showWarnings = FALSE)
  saveRDS(exploratory_full,
          file.path(dirs$models, "stage2_exploratory_full_gcs_deltap.rds"))
  write.csv(exploratory_full,
            file.path(dirs$data, "etable7_exploratory_full_gcs_deltap.csv"),
            row.names = FALSE)
  cat(sprintf("Exploratory full-category ΔP results saved (%d rows) — excluded from table.\n",
              nrow(exploratory_full)))
}

# LRT p-values (binary contrasts only).
# Normalize ">=" → "≥" in RDS labels so join matches Unicode labels in script.
# The RDS was saved when the QMD used ASCII ">=" for the Age label.
lrt_m1_p <- lrt_rows |>
  dplyr::filter(model == "M1") |>
  dplyr::transmute(
    contrast_label = gsub(">=", "≥", contrast_label),
    LRT_p = dplyr::if_else(p_value < 0.001, "<0.001",
                           sprintf("%.3f", p_value))
  )

# Published eTable 6 = primary binary contrasts ONLY (exploratory rows omitted).
etable7_wide <- binary_full |>
  dplyr::left_join(lrt_m1_p, by = "contrast_label") |>
  dplyr::mutate(
    LRT_p    = dplyr::coalesce(LRT_p, "—"),
    cell_val = sprintf("%.1f (%.1f, %.1f)",
                       delta_p * 100, conf.low * 100, conf.high * 100),
    gcs_col  = factor(paste0("GCS ", initial_gcs_total),
                      levels = paste0("GCS ", 3:15))
  ) |>
  dplyr::select(contrast_label, gcs_col, cell_val, LRT_p) |>
  tidyr::pivot_wider(names_from = gcs_col, values_from = cell_val) |>
  dplyr::relocate(contrast_label,
                  dplyr::all_of(paste0("GCS ", 3:15)), LRT_p)

cat(sprintf("eTable 6 wide: %d rows x %d cols\n",
            nrow(etable7_wide), ncol(etable7_wide)))

gcs_labels <- setNames(as.list(as.character(3:15)), paste0("GCS ", 3:15))
ft7_col_labels <- c(
  list(
    contrast_label = "Stratification axis",
    LRT_p          = "Interaction\np-value"
  ),
  gcs_labels
)

ft7 <- flextable::flextable(etable7_wide) |>
  flextable::set_header_labels(values = ft7_col_labels) |>
  flextable::add_header_row(
    values    = c("",
                  "Severe (GCS 3–8)",
                  "Moderate (GCS 9–12)",
                  "Mild (GCS 13–15)",
                  ""),
    colwidths = c(1, 6, 4, 3, 1)
  ) |>
  flextable::theme_booktabs() |>
  flextable::bold(part = "header") |>
  flextable::fontsize(size = 6, part = "all") |>
  flextable::align(align = "center", part = "header") |>
  flextable::align(
    j     = c(paste0("GCS ", 3:15), "LRT_p"),
    align = "center", part = "body"
  ) |>
  flextable::align(
    j     = c("contrast_label"),
    align = "left", part = "body"
  ) |>
  flextable::bg(j = "LRT_p", bg = "#F5F5F5", part = "body") |>
  flextable::set_table_properties(width = 1, layout = "autofit")

ft7 <- ft7 |>
  flextable::add_footer_lines(values = c(
    "Cell values: ΔP (95% CI) in percentage points (pp). ΔP = standardized difference in predicted probability of the favorable outcome (alive at ICU discharge with GCS ≥13) between the index group and the reference group. Positive values indicate a higher predicted probability in the reference group. Estimates derive from g-computation (marginaleffects::avg_predictions()) with 95% CIs via the delta method.",
    "Reference groups — Race: White; Sex: Male; Age: <75 years; Language: English preferred.",
    "Model — All estimates use Model 1 (primary adjusted): age group, sex, race/ethnicity, language preference, injury mechanism, and Charlson comorbidity index. When the stratification variable coincides with a covariate, that covariate is excluded. This table reports the primary binary (confirmatory) contrasts; exploratory full-category contrasts (race/ethnicity 5-category, age 4-category) were analysed and are available on request but are not tabulated here.",
    "Interaction p-value: global GCS-by-stratum likelihood-ratio test. Wide confidence intervals may reflect sparse data (<50 patients in a stratum × GCS cell).",
    "Abbreviations: CI, confidence interval; GCS, Glasgow Coma Scale; ICU, intensive care unit; pp, percentage points; ΔP, standardized difference in predicted probability."
  )) |>
  flextable::fontsize(size = 7, part = "footer") |>
  flextable::italic(part = "footer") |>
  flextable::align(align = "left", part = "footer")

out_path <- file.path(dirs$tables, "etable_6.docx")
flextable::save_as_docx(ft7, path = out_path)
cat(sprintf("Saved: %s\n", out_path))
