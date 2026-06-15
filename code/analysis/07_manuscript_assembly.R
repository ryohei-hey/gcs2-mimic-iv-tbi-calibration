# GCS2.0 Paper 1 Analysis — Stage 7: Manuscript assembly


# ---- What this stage does ----

# Aggregates every figure / table / model artifact produced by Stages 0-6 into
# a single **index** (CSV), generates **Quarto include snippets** the user can
# paste into `manuscript.qmd` to embed each figure/table with its caption, and
# writes a **build report** summarizing the pipeline state.

# **Scope (per Ryohei 2026-05-18 decision)**: Results body text is authored by
# the user; this stage produces only the figure/table embedding scaffolding
# and the inventory.


# section: setup

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(arrow); library(purrr); library(readr)
})
here::i_am("code/analysis/07_manuscript_assembly.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
dirs <- out_dirs()


# ---- 1. Inventory all analysis-grade output artifacts ----


# section: inventory

# WHAT: walk output/figures and output/tables (excluding publication/
# subdirectory which is Stage 8 territory), record file paths + sizes +
# expected manuscript section.
inventory <- function(folder, pattern) {
  files <- list.files(folder, pattern = pattern, full.names = TRUE,
                      recursive = FALSE)
  tibble::tibble(
    filename = basename(files),
    path     = files,
    size_kb  = round(file.info(files)$size / 1024, 1),
    mtime    = file.info(files)$mtime
  )
}

fig_pdf <- inventory(dirs$figures, "\\.pdf$")
fig_png <- inventory(dirs$figures, "\\.png$")
tab_docx <- inventory(dirs$tables, "\\.docx$")
mdl_rds <- inventory(dirs$models, "\\.rds$")

# Assign manuscript section
ms_section <- function(fn) {
  dplyr::case_when(
    grepl("^figure_1",  fn) ~ "Results / Figure 1 (CONSORT)",
    grepl("^figure_2",  fn) ~ "Results / Figure 2 (Calibration, unadjusted)",
    grepl("^figure_3",  fn) ~ "Results / Figure 3 (Forest, adjusted ΔP)",
    grepl("^figure_4",  fn) ~ "Results / Figure 4 (State occupancy)",
    grepl("^table_1",   fn) ~ "Results / Table 1 (Baseline)",
    grepl("^table_2",   fn) ~ "Results / Table 2 (Outcomes)",
    grepl("^etable_2",  fn) ~ "Supplement / eTable 2 (Race-stratified baseline)",
    grepl("^etable_3",  fn) ~ "Supplement / eTable 3 (Sex-stratified baseline)",
    grepl("^etable_4",  fn) ~ "Supplement / eTable 4 (Age-stratified baseline)",
    grepl("^etable_5",  fn) ~ "Supplement / eTable 5 (Language-stratified baseline)",
    grepl("^etable_6_weighted", fn) ~ "Supplement / eTable 6B (IPW-weighted ΔP)",
    grepl("^etable_6",  fn) ~ "Supplement / eTable 6A (Unweighted ΔP)",
    grepl("^etable_7",  fn) ~ "Supplement / eTable 7 (Full GCS ΔP + LRT)",
    grepl("^etable_8",  fn) ~ "Supplement / eTable 8 (Sensitivity stack S1-S9)",
    grepl("^etable_9_curve_disparity_summary", fn) ~ "Supplement / eTable 9 (Curve-level absolute ΔP summaries)",
    grepl("^etable_9_curve_disparity_unweighted", fn) ~ "Internal QC / appendix (Unweighted eTable 9 component)",
    grepl("^efigure_1a_strata", fn) ~ "Supplement / eFigure 1A strata (3-bin transition heatmap by stratification axis)",
    grepl("^efigure_1b_strata", fn) ~ "Supplement / eFigure 1B strata (3-bin transition Sankey by stratification axis)",
    grepl("^efigure_1c_strata", fn) ~ "Supplement / eFigure 1C strata (Full transition heatmap by stratification axis)",
    grepl("^efigure_1d_strata", fn) ~ "Supplement / eFigure 1D strata (Full transition Sankey by stratification axis)",
    grepl("^efigure_1a", fn) ~ "Supplement / eFigure 1A (Overall 3-bin transition heatmap)",
    grepl("^efigure_1b", fn) ~ "Supplement / eFigure 1B (Overall 3-bin transition Sankey)",
    grepl("^efigure_1c", fn) ~ "Supplement / eFigure 1C (Overall full transition heatmap)",
    grepl("^efigure_1d", fn) ~ "Supplement / eFigure 1D (Overall full transition Sankey)",
    grepl("^efigure_2", fn) ~ "Supplement / eFigure 2 (Measurement vulnerability)",
    grepl("^efigure_3", fn) ~ "Supplement / eFigure 3 (Untestable handling)",
    grepl("^efigure_4", fn) ~ "Supplement / eFigure 4 (IPW diagnostics)",
    grepl("^efigure_5", fn) ~ "Supplement / eFigure 5 (IPW-weighted calibration)",
    grepl("^efigure_6_variant", fn) ~ "Supplement / eFigure 6 variant (Full-category exploratory calibration, model-only + N strip)",
    grepl("^efigure_6", fn) ~ "Supplement / eFigure 6 (Full-category exploratory calibration: race 5-cat + age 4-cat)",
    grepl("^efigure_7", fn) ~ "Supplement / eFigure 7 (Cohort attrition by stratification axis)",
    grepl("^efigure_8", fn) ~ "Supplement / eFigure 8 (6-state full occupancy)",
    grepl("^efigure_9", fn) ~ "Supplement / eFigure 9 (Overall non-stratified calibration)",
    TRUE                    ~ "Internal QC / other"
  )
}

artifact_index <- dplyr::bind_rows(
  fig_pdf  |> dplyr::mutate(kind = "figure_pdf"),
  fig_png  |> dplyr::mutate(kind = "figure_png"),
  tab_docx |> dplyr::mutate(kind = "table_docx"),
  mdl_rds  |> dplyr::mutate(kind = "model_rds")
) |>
  dplyr::mutate(section = ms_section(filename)) |>
  dplyr::arrange(kind, filename)

readr::write_csv(artifact_index,
  file.path(dirs$reports, "manuscript_artifacts_index.csv"))
cat(sprintf("Indexed %d artifacts.\n", nrow(artifact_index)))


# ---- 2. Generate manuscript include snippets ----


# section: manuscript-snippets

# WHAT: Quarto-friendly include lines the user can paste into manuscript.qmd.
# Each figure entry uses ![] markdown referencing the PDF artifact; each
# table entry uses include for the DOCX. Captions are placeholders pointing
# to the SAP section that defines them.
main_figs <- c("figure_1.pdf", "figure_2.pdf", "figure_3.pdf", "figure_4.pdf")
main_tables <- c("table_1.docx", "table_2.docx")
# Manuscript eFigures after the 2026-06 Descriptive->Inference renumber:
# eFigure 1A/1B are the by-stratum Sankey/heatmap; 1C/1D and the *_strata
# variants are no longer saved.
e_figs <- c("efigure_1a.pdf","efigure_1b.pdf",
             "efigure_2.pdf","efigure_3.pdf","efigure_4.pdf","efigure_5.pdf",
             "efigure_6.pdf","efigure_7.pdf","efigure_8.pdf","efigure_9.pdf",
             "efigure_10.pdf","efigure_11.pdf")
e_tables <- c("etable_1.docx",
               "etable_2.docx","etable_3.docx","etable_4.docx","etable_5.docx",
               "etable_6.docx","etable_7.docx","etable_7_weighted.docx",
               "etable_8.docx","etable_9_curve_disparity_summary.docx")

snippets <- character(0)
snippets <- c(snippets, "<!-- ============ MAIN FIGURES ============ -->")
for (f in main_figs) {
  snippets <- c(snippets,
    sprintf("![Caption to be drafted in Results body.](output/figures/%s){#fig-%s}",
             f, sub("\\.pdf$", "", f)),
    "")
}
snippets <- c(snippets, "<!-- ============ MAIN TABLES ============ -->")
for (t in main_tables) {
  snippets <- c(snippets,
    sprintf("Table: Caption to be drafted in Results body. {#tbl-%s}",
             sub("\\.docx$", "", t)),
    sprintf("(See `output/tables/%s` for full DOCX.)", t),
    "")
}
snippets <- c(snippets, "<!-- ============ SUPPLEMENT FIGURES ============ -->")
for (f in e_figs) {
  snippets <- c(snippets,
    sprintf("![Caption to be drafted.](output/figures/%s){#sfig-%s}",
             f, sub("\\.pdf$", "", f)),
    "")
}
snippets <- c(snippets, "<!-- ============ SUPPLEMENT TABLES ============ -->")
for (t in e_tables) {
  snippets <- c(snippets,
    sprintf("Supplementary Table: Caption to be drafted. {#stbl-%s}",
             sub("\\.docx$", "", t)),
    sprintf("(See `output/tables/%s`.)", t),
    "")
}

writeLines(snippets, file.path(dirs$reports,
                                "manuscript_include_snippets.md"))
cat(sprintf("Manuscript include snippets: %d lines\n", length(snippets)))


# ---- 3. Build report ----


# section: build-report

# WHAT: One-page markdown summary of the analysis pipeline state.
strict <- readRDS(file.path(dirs$models, "prep_strict_cohort.rds"))
cohort <- arrow::read_parquet(file.path(dirs$data, "gcs2_cohort.parquet"))

n_strict  <- nrow(strict)
n_liberal <- sum(cohort$cohort_member_liberal, na.rm = TRUE)
n_extended <- nrow(cohort)
n_models <- length(list.files(dirs$models, pattern = "\\.rds$"))
n_figs   <- length(list.files(dirs$figures, pattern = "\\.pdf$"))
n_tables <- length(list.files(dirs$tables, pattern = "\\.docx$"))

lrt <- readRDS(file.path(dirs$models, "stage2_global_lrt.rds"))
lrt_m1 <- lrt |> dplyr::filter(model == "M1")

report <- c(
  "# GCS2.0 Paper 1 — Analysis build report",
  paste("Generated:", Sys.time()),
  "",
  "## Cohort sizes",
  sprintf("- Strict primary cohort: %d", n_strict),
  sprintf("- Liberal cohort: %d", n_liberal),
  sprintf("- Extended (all eligible): %d", n_extended),
  "",
  "## Artifact counts",
  sprintf("- Fitted/intermediate RDS objects: %d", n_models),
  sprintf("- PDF figures (analysis grade): %d", n_figs),
  sprintf("- DOCX tables (analysis grade): %d", n_tables),
  "",
  "## Global interaction LRT (Model 1, primary hypothesis test per SAP 8.2)",
  paste0("- ", lrt_m1$contrast_label, ": chi-square = ",
          sprintf("%.2f", lrt_m1$chisq),
          ", df = ", lrt_m1$df,
          ", p = ", ifelse(lrt_m1$p_value < 0.001, "<0.001",
                            sprintf("%.3f", lrt_m1$p_value))),
  "",
  "## Manuscript assembly",
  "- `output/reports/manuscript_artifacts_index.csv`: complete inventory.",
  "- `output/reports/manuscript_include_snippets.md`: paste-ready include lines.",
  "- `output/reports/analysis_decisions_log.md`: Best Practice decisions log.",
  "",
  "## Next steps for the user",
  "1. Render `manuscript.qmd` with the include snippets in place.",
  "2. Draft Results body referencing figures/tables.",
  "3. If publication-grade exports are required, run Stage 8",
  "   (`08_publication_outputs.R`) which re-generates figures/tables per",
  "   the target journal spec (default: JAMA)."
)
writeLines(report, file.path(dirs$reports, "analysis_build_report.md"))
cat(paste(report[1:8], collapse = "\n"))


# ---- 4. Self-check ----


# section: self-check

expected <- c(
  file.path(dirs$reports, "manuscript_artifacts_index.csv"),
  file.path(dirs$reports, "manuscript_include_snippets.md"),
  file.path(dirs$reports, "analysis_build_report.md")
)
chk <- data.frame(file = basename(expected),
                  exists = file.exists(expected),
                  size = file.info(expected)$size)
print(chk)
stopifnot(all(chk$exists), all(chk$size > 200, na.rm = TRUE))
cat("Stage 7 self-check: PASS\n")
