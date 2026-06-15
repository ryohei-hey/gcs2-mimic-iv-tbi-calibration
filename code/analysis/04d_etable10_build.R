# =============================================================================
# code/analysis/04d_etable10_build.R
# Build eTable 10 (S10 code-status / WLST sensitivity) as docx files for the
# supplement, from the CSVs written by 04c. Produces:
#   output/tables/paper1/etable_10a_deltas.docx  (standardized adjusted delta-P)
#   output/tables/paper1/etable_10b_freq.docx    (treatment-limitation freq)
# Embedded into supplement.qmd via read_docx_table().
# =============================================================================
here::i_am("code/analysis/04d_etable10_build.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(flextable); library(officer)
})
dirs <- out_dirs()
tdir <- file.path(dirs$tables, "paper1")

deltas <- read.csv(file.path(tdir, "s10_codestatus_deltas.csv"),
                   check.names = FALSE, fileEncoding = "UTF-8")
freq   <- read.csv(file.path(tdir, "s10_codestatus_freq.csv"),
                   check.names = FALSE, fileEncoding = "UTF-8")

# --- 10A: delta-P wide (rows = analysis x contrast, cols = GCS anchors) ------
deltas$cell <- sprintf("%.1f (%.1f, %.1f)", deltas$dP_pp, deltas$lo_pp, deltas$hi_pp)
wide <- deltas |>
  dplyr::mutate(gcs = paste0("GCS ", gcs)) |>
  dplyr::select(sensitivity, contrast, gcs, cell) |>
  tidyr::pivot_wider(names_from = gcs, values_from = cell) |>
  dplyr::rename(Analysis = sensitivity, Contrast = contrast)

ft_a <- flextable::flextable(wide) |>
  flextable::merge_v(j = "Analysis") |>
  flextable::valign(j = "Analysis", valign = "top") |>
  flextable::autofit() |>
  flextable::add_footer_lines(values = c(
    "Standardized adjusted calibration gap (delta-P, percentage points; positive favors the reference group: male, <75 years, White, English) at each first ICU GCS anchor, with 95% CI, estimated by g-computation under Model 1.",
    "Primary M1 = primary adjusted model (no code-status handling). S10a = Model 1 additionally adjusted for a treatment limitation documented within 24 h of ICU admission. S10b = Model 1 re-estimated after excluding patients with any comfort-measures-only, do-not-resuscitate, or do-not-intubate order during the ICU stay. S10 is a post-hoc analysis (not prespecified). CI = confidence interval; GCS = Glasgow Coma Scale; ICU = intensive care unit."))
flextable::save_as_docx(ft_a, path = file.path(tdir, "etable_10a_deltas.docx"))

# --- 10B: limitation frequency by stratum -----------------------------------
freq2 <- freq |>
  dplyr::transmute(
    Stratum = dplyr::recode(stratum,
      age_binary_ge75 = "Age", sex = "Sex", severity = "Initial GCS band"),
    Level = level, `No.` = n,
    `Any code-status, %` = any_record_pct,
    `Any limitation (CMO/DNR/DNI), %` = limited_ever_pct,
    `Limitation at admission, %` = baseline_pct,
    `CMO ever, %` = cmo_ever_pct)

ft_b <- flextable::flextable(freq2) |>
  flextable::merge_v(j = "Stratum") |>
  flextable::valign(j = "Stratum", valign = "top") |>
  flextable::autofit() |>
  flextable::add_footer_lines(values = c(
    "Frequency of documented ICU code-status by stratum in the strict primary cohort (N = 1,105). A limitation is any comfort-measures-only (CMO), do-not-resuscitate (DNR), or do-not-intubate (DNI) order charted during the ICU stay; a limitation at admission is one first documented within 24 h of ICU admission. DNI = do not intubate; DNR = do not resuscitate; ICU = intensive care unit."))
flextable::save_as_docx(ft_b, path = file.path(tdir, "etable_10b_freq.docx"))

cat("Wrote etable_10a_deltas.docx and etable_10b_freq.docx\n")