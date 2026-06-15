# GCS2.0 Paper 1 Analysis — Stage 8: Publication-grade outputs (renumber + selection)


# ---- What this stage does ----

# This stage exports the submission-grade bundle for the manuscript. As of the
# 2026-06 full renumber, the upstream analysis scripts (01-06, 09) already emit
# the manuscript (Descriptive -> Inference) figure/table names directly, so this
# stage is a straight export + selection layer: it rebuilds Figure 3
# (calibration) and Figure 4 (forest) from the saved Stage 2 RDS at publication
# size, copies/rasterizes every other saved figure by its own name, copies the
# tables by their own name, and writes the result to output/figures/paper1/ and
# output/tables/paper1/. The manuscript, supplement, and interim report all read
# from those paper1/ folders. The authoritative figure/table list is in
# output/figures/paper1/README.md.
#
# Manuscript display set (names emitted by the analysis scripts):
#   figure_1 cohort flow | figure_2 state occupancy | figure_3 calibration |
#   figure_4 forest | efigure_1a 3-bin transition Sankey (overall) |
#   efigure_1b 3-bin transition Sankey (by stratum) | efigure_1c
#   full-resolution transition heatmap (overall) | efigure_1d
#   full-resolution transition heatmap (by stratum) |
#   efigure_2 five-state occupancy | efigure_3 measurement + Initial-GCS dist |
#   efigure_4 attrition | efigure_5 first ICU GCS timing |
#   efigure_6 overall calibration | efigure_7 full-category calibration |
#   efigure_8 IPW calibration | efigure_9 IPW balance | efigure_10 untestable |
#   efigure_11 component distribution.
#   Tables: table_1/2, etable_1-9 (etable_6 = full-GCS ΔP + LRT; etable_7 +
#   etable_7_weighted = unweighted vs IPW anchors).
#
# Every re-run appends to output/reports/publication_changelog.md.


# section: setup

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(forcats); library(ggplot2)
  library(arrow); library(scales); library(purrr); library(cowplot)
  library(flextable); library(officer)
  if (!requireNamespace("ragg", quietly = TRUE))
    stop("Package 'ragg' is required for 600 DPI TIFF/PNG export. install.packages('ragg').")
})
here::i_am("code/analysis/08_publication_outputs.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
source(here::here("code/analysis/R/theme_gcs2.R"))
source(here::here("code/analysis/R/publication_config.R"))
dirs <- out_dirs()

# Manuscript renumbered outputs live in paper1/ (NOT publication/, which keeps
# the old-numbered set used by the frozen interim report).
pub_dir_fig <- file.path(dirs$figures, "paper1")
pub_dir_tab <- file.path(dirs$tables, "paper1")
dir.create(pub_dir_fig, showWarnings = FALSE, recursive = TRUE)
dir.create(pub_dir_tab, showWarnings = FALSE, recursive = TRUE)

cat(sprintf("Target journal: %s (config version %s)\n",
            publication_config$target_journal,
            publication_config$config_version))
cat(sprintf("Publication DPI: TIFF=%d, PNG=%d\n",
            publication_config$dpi_tiff, publication_config$dpi_png))


# ---- 1. Helper: export a ggplot in all required formats ----


# section: exporter

safe_ggsave <- function(out_path, plot, ..., label = "") {
  tryCatch({ ggplot2::ggsave(out_path, plot, ...); TRUE },
            error = function(e) {
              message(sprintf("  %s %s FAILED: %s",
                               label, basename(out_path),
                               conditionMessage(e)))
              FALSE
            })
}

export_pub_figure <- function(plot, name, config = publication_config) {
  dims <- pub_figure_dims(name, config)
  plot_themed <- plot + theme_publication(config)
  base <- file.path(pub_dir_fig, name)
  formats <- config$output_formats$figures
  results <- list()
  if ("pdf" %in% formats)
    # cairo_pdf, not base pdf(): the base device's Latin1 encoding renders
    # "≥"/"≤"/"×" as the wrong glyph (e.g. "≥" -> "="). cairo embeds the font
    # and handles full Unicode. Matches save_analysis_figure().
    results$pdf  <- safe_ggsave(paste0(base,".pdf"), plot_themed,
                                  width = dims$width, height = dims$height,
                                  units = "in",
                                  device = if (isTRUE(capabilities("cairo")))
                                             grDevices::cairo_pdf else "pdf",
                                  label = name)
  if ("eps" %in% formats)
    results$eps  <- safe_ggsave(paste0(base,".eps"), plot_themed,
                                  width = dims$width, height = dims$height,
                                  units = "in", device = cairo_ps,
                                  fallback_resolution = config$dpi_tiff,
                                  label = name)
  if ("tiff" %in% formats)
    results$tiff <- safe_ggsave(paste0(base,".tiff"), plot_themed,
                                  width = dims$width, height = dims$height,
                                  units = "in", dpi = config$dpi_tiff,
                                  device = ragg::agg_tiff,
                                  scaling = 1, compression = "lzw",
                                  label = name)
  if ("png" %in% formats)
    results$png  <- safe_ggsave(paste0(base,".png"), plot_themed,
                                  width = dims$width, height = dims$height,
                                  units = "in", dpi = config$dpi_png,
                                  device = ragg::agg_png, scaling = 1,
                                  label = name)
  log_publication_change(name,
    sprintf("Exported %s x %s in: PDF=%s EPS=%s TIFF(%dDPI)=%s PNG(%dDPI)=%s",
             dims$width, dims$height,
             results$pdf %||% NA, results$eps %||% NA,
             config$dpi_tiff, results$tiff %||% NA,
             config$dpi_png,  results$png %||% NA), config)
  invisible(results)
}

show_pub_figure <- function(name, caption = NULL) {
  png_path <- file.path(pub_dir_fig, paste0(name, ".png"))
  if (!file.exists(png_path)) {
    cat("(", name, " PNG not yet generated)\n", sep = "")
    return(invisible(NULL))
  }
  cat(sprintf("Publication figure ready: %s\n", png_path))
  invisible(png_path)
}


# ---- 2. Rebuild Figure 3 (calibration) — from saved Stage 2 RDS ----


# section: figure-3-pub

# METHODOLOGY NOTE: the calibration money-shot (new Figure 3, formerly figure_2)
# is rebuilt from the saved Stage 2 curves so the publication figure is
# mathematically identical to the analysis figure; only the rendering changes.
curves_df <- readRDS(file.path(dirs$models, "stage2_curves_df.rds"))
deltas_df <- readRDS(file.path(dirs$models, "stage2_deltas_df.rds"))

curves_m0 <- curves_df |> dplyr::filter(model == "M0")
contrast_order <- c("sex","age","race","language")
contrast_labels <- c(
  race = "Race (White vs non-White)",
  sex  = "Sex (Male vs Female)",
  age  = "Age (≥75 vs <75)",
  language = "Preferred language (Non-English vs English)"
)

panels_f3 <- purrr::map(contrast_order, function(cname) {
  pd <- curves_m0 |> dplyr::filter(contrast == cname)
  pal_name <- switch(cname, race="race", sex="sex", age="age_binary", language="lep_proxy")
  pal <- palette_strata[[pal_name]]
  ggplot(pd, aes(x = initial_gcs_total, y = estimate,
                  color = stratum_level, fill = stratum_level,
                  linetype = stratum_level, shape = stratum_level)) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.18, color = NA) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 1.2) +
    scale_color_manual(values = pal, na.value = "grey60") +
    scale_fill_manual(values = pal, na.value = "grey60") +
    scale_x_continuous(breaks = c(3,6,9,12,15)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                        limits = c(0, 1)) +
    labs(title = contrast_labels[[cname]],
         x = "Initial GCS total",
         y = "P(favorable | GCS, group)",
         color = NULL, fill = NULL, linetype = NULL, shape = NULL) +
    theme_gcs2()
})
figure_3_pub <- cowplot::plot_grid(plotlist = panels_f3, ncol = 2,
                                    labels = "AUTO", label_size = 9)
export_pub_figure(figure_3_pub, "figure_3")
show_pub_figure("figure_3")


# ---- 3. Rebuild Figure 4 (calibration-gap forest) — from saved Stage 2 RDS ----


# section: figure-4-pub

forest_data <- deltas_df |>
  dplyr::mutate(
    contrast_label = factor(contrast_label,
       levels = c("Sex (Male vs Female)",
                  "Age (≥75 vs <75)",
                  "Race (White vs non-White)",
                  "Preferred language (Non-English vs English)")),
    model = factor(model, levels = c("M0","M1","M2","M3")),
    gcs_anchor = factor(gcs_anchor, levels = c(8L,13L,15L),
                         labels = paste("GCS", c(8,13,15))),
    row_id = gcs_anchor) |>
  dplyr::arrange(contrast_label, gcs_anchor, model) |>
  dplyr::mutate(row_id = forcats::fct_inorder(row_id))

figure_4_pub <- ggplot(forest_data,
       aes(x = delta_p * 100, y = row_id, color = model, shape = model)) +
  geom_vline(xintercept = 0, color = "grey50", linetype = "dashed") +
  geom_pointrange(aes(xmin = conf.low * 100, xmax = conf.high * 100),
                   position = position_dodge(width = 0.6), linewidth = 0.4,
                   size = 0.3) +
  scale_color_manual(values = palette_models) +
  scale_shape_manual(values = c(M0=16, M1=15, M2=17, M3=18)) +
  facet_grid(contrast_label ~ ., scales = "free_y", switch = "y",
             labeller = labeller(contrast_label = label_wrap_gen(width = 22))) +
  labs(x = paste0(
        "Standardized adjusted ΔP, percentage points (95% CI)\n",
        "← reference group (Female / <75 / non-White / English) more favorable\n",
        "    │    comparison group (Male / ≥75 / White / Non-English) more favorable →"),
        y = NULL, color = "Model", shape = "Model") +
  theme_gcs2() +
  theme(strip.text.y.left = element_text(angle = 0, hjust = 0),
        axis.title.x = element_text(lineheight = 1.15))
export_pub_figure(figure_4_pub, "figure_4")
show_pub_figure("figure_4")


# ---- 4. Copy / re-export remaining figures under the NEW numbering ----


# section: remaining-figures

# METHODOLOGY NOTE: every figure except the two rebuilt above is produced by an
# upstream stage as PDF + PNG only (no persisted ggplot RDS). To meet the
# journal's requirements we (a) copy the analysis-grade PDF (vector) untouched,
# (b) rasterize it via magick at 600 DPI for PNG and TIFF, and (c) convert it to
# vector EPS via Poppler's pdftops. EPS is needed because Neurocritical Care
# accepts TIFF/EPS but NOT PDF for figures; all formats are written under the NEW
# manuscript name.
copy_and_rasterize <- function(new_name, src_name = new_name,
                                dpi = publication_config$dpi_tiff) {
  src_pdf <- file.path(dirs$figures, paste0(src_name, ".pdf"))
  if (!file.exists(src_pdf)) {
    warning(sprintf("Source PDF missing for %s (from %s); skipping",
                    new_name, src_name))
    return(invisible(NULL))
  }
  dst_pdf <- file.path(pub_dir_fig, paste0(new_name, ".pdf"))
  file.copy(src_pdf, dst_pdf, overwrite = TRUE)
  log_publication_change(new_name,
    sprintf("Copied analysis-grade PDF (vector) from %s.pdf", src_name),
    publication_config)

  # EPS (vector) for submission. EPS/PostScript cannot carry alpha transparency,
  # so we convert with pdftops at the publication DPI (-r): pure line art (e.g.
  # the cohort-flow Figure 1) stays fully vector, while any transparency-flattened
  # layer is rasterized at `dpi` (600), matching the cairo_ps fallback_resolution
  # used for the rebuilt Figures 3-4. Skipped with a message (not an error) if
  # pdftops is absent, so PNG/TIFF export still proceeds.
  dst_eps <- file.path(pub_dir_fig, paste0(new_name, ".eps"))
  if (nzchar(Sys.which("pdftops"))) {
    ok_eps <- tryCatch(
      system2("pdftops",
              c("-eps", "-r", dpi, shQuote(src_pdf), shQuote(dst_eps)),
              stdout = FALSE, stderr = FALSE) == 0L,
      error = function(e) FALSE)
    log_publication_change(new_name,
      sprintf("Converted %s.pdf -> %s.eps (vector EPS, pdftops -r %d) = %s",
              src_name, new_name, dpi, ok_eps),
      publication_config)
  } else {
    message(sprintf(
      "pdftops not found -> skipping EPS for %s. Install Poppler (e.g. winget install oschwartz10612.Poppler).",
      new_name))
  }

  if (!requireNamespace("magick", quietly = TRUE) ||
      !requireNamespace("pdftools", quietly = TRUE)) {
    message(sprintf(
      "magick/pdftools missing -> skipping raster export for %s. install.packages(c('magick','pdftools')).",
      new_name))
    return(invisible(NULL))
  }
  img <- tryCatch(magick::image_read_pdf(src_pdf, density = dpi),
                   error = function(e) {
                     message(sprintf(
                       "magick::image_read_pdf failed for %s: %s",
                       new_name, conditionMessage(e)))
                     NULL
                   })
  if (!is.null(img)) {
    dst_png  <- file.path(pub_dir_fig, paste0(new_name, ".png"))
    dst_tiff <- file.path(pub_dir_fig, paste0(new_name, ".tiff"))
    magick::image_write(img, dst_png,  format = "png",  density = dpi)
    magick::image_write(img, dst_tiff, format = "tiff",
                         compression = "LZW", density = dpi)
    log_publication_change(new_name,
      sprintf("Rasterized %s.pdf -> %s PNG + TIFF at %d DPI (magick + pdftools, LZW)",
               src_name, new_name, dpi),
      publication_config)
  }
}

# Identity mapping: the analysis scripts now emit the manuscript (new-scheme)
# names directly (2026-06 renumber), so Stage 8 just copies/rasterizes each by
# its own name. Figures 3 and 4 (calibration, forest) are rebuilt above from RDS.
remaining <- c(
  "figure_1", "figure_2",
  "efigure_1a", "efigure_1b", "efigure_1c", "efigure_1d",
  "efigure_2", "efigure_3", "efigure_4", "efigure_5",
  "efigure_6", "efigure_7", "efigure_8", "efigure_9",
  "efigure_10", "efigure_11"
)
for (n in remaining) copy_and_rasterize(n)


# section: preview-all

for (n in c("figure_1","figure_2","figure_3","figure_4",
             "efigure_1a","efigure_1b","efigure_1c","efigure_1d",
             "efigure_2","efigure_3","efigure_4",
             "efigure_5","efigure_6","efigure_7","efigure_8","efigure_9",
             "efigure_10","efigure_11")) {
  cat(sprintf("\n### %s\n\n", n))
  png_path <- file.path(pub_dir_fig, paste0(n, ".png"))
  if (file.exists(png_path)) {
    rel <- file.path("..", "..", "output", "figures", "paper1",
                      paste0(n, ".png"))
    cat(sprintf("![%s — 600 DPI PNG preview](%s)\n\n", n, rel))
  } else {
    cat("_PNG not generated._\n\n")
  }
}


# ---- 5. Re-export tables under the NEW numbering (DOCX) ----


# section: export-tables

# Identity copy: the analysis scripts now emit the manuscript-numbered tables
# directly (the eTable 6<->7 swap is done at generation time in Stage 2 / Stage
# 5, 2026-06 renumber), so Stage 8 just copies each table by its own name.
table_files <- c(
  "table_1.docx", "table_2.docx",
  "etable_1.docx", "etable_2.docx", "etable_3.docx", "etable_4.docx",
  "etable_5.docx", "etable_6.docx", "etable_7.docx", "etable_7_weighted.docx",
  "etable_8.docx", "etable_9_curve_disparity_summary.docx",
  "etable_9_curve_disparity_unweighted.docx",
  # S11 clean-exam restriction selection-transparency table (Internal Review
  # 2026-06-08). Descriptive filename stem; final eTable number is assigned in
  # the supplement (currently eTable 11) jointly with the code-status outputs.
  "etable_s11_exclusion_by_stratum.docx"
)
for (tf in table_files) {
  src <- file.path(dirs$tables, tf)
  if (!file.exists(src)) {
    warning(sprintf("Skipping %s (source not found)", tf)); next
  }
  file.copy(src, file.path(pub_dir_tab, tf), overwrite = TRUE)
  log_publication_change(tf, "Copied DOCX to paper1/", publication_config)
}

# Captions file (NEW numbering).
captions_path <- file.path(pub_dir_fig, publication_config$captions_file)
captions_text <- c(
  "# Figure and Table captions (manuscript numbering)",
  paste("Target journal:", publication_config$target_journal),
  "",
  "## Main figures",
  "**Figure 1.** CONSORT-style cohort selection flow diagram; the complete first ICU GCS requirement is applied last (G10).",
  "**Figure 2.** Day 1-14 neurologic state occupancy by stratification axis (3-state collapse). Descriptive; no formal test.",
  "**Figure 3.** Calibration and calibration gap of the favorable composite outcome by Initial ICU GCS, four stratification axes (2x2). Points are observed cell proportions with Wilson 95% CIs (faint if n<10); curves are Model 0 spline-smoothed predictions with model-based (delta-method) 95% CIs. Panel D (preferred language) claims are restricted to documented preferred-language groups.",
  "**Figure 4.** Clinically anchored standardized adjusted ΔP at Initial GCS 8/13/15 (GCS 3 exploratory) across adjustment Models 0-3, four binary contrasts. Positive ΔP = reference group higher favorable-outcome probability. ΔP via g-computation.",
  "",
  "## Supplement",
  "**eFigure 1A.** Initial -> ICU-discharge GCS transition, 3-bin Sankey, overall cohort.",
  "**eFigure 1B.** Initial -> ICU-discharge GCS transition, 3-bin Sankey, by stratum.",
  "**eFigure 1C.** Initial -> ICU-discharge GCS transition, full-resolution heatmap, overall cohort.",
  "**eFigure 1D.** Initial -> ICU-discharge GCS transition, full-resolution heatmap, by stratum.",
  "**eFigure 2.** Day 1-14 five-state neurologic occupancy by stratum.",
  "**eFigure 3.** GCS measurement vulnerability (untestable-component proportions; panels A-D) and Initial GCS total distribution (panels E-H) by stratum.",
  "**eFigure 4.** Cohort attrition by stratification axis across gates G0-G10 (first-ICU-GCS gate last).",
  "**eFigure 5.** First ICU GCS charting time relative to ICU admission.",
  "**eFigure 6.** Overall (non-stratified) GCS calibration.",
  "**eFigure 7.** Full-category exploratory calibration: race 5-cat and age 4-cat under Model 1.",
  "**eFigure 8.** IPW-weighted calibration curves.",
  "**eFigure 9.** IPW propensity-score balance and weight diagnostics.",
  "**eFigure 10.** Untestable handling sensitivity (U+1 / Exclude / Multiple Imputation).",
  "**eFigure 11.** GCS component sub-score distribution by race/ethnicity and sex (optional).",
  "**Table 1 / eTables 2-5.** Baseline characteristics overall and stratified.",
  "**eTable 1.** ICD code lists for cohort definition (TBI inclusion, polytrauma strict/liberal).",
  "**eTable 6.** Standardized adjusted ΔP across the full GCS range + global interaction LRT p-values (primary hypothesis test).",
  "**eTable 7A/7B.** Standardized adjusted ΔP at GCS 3/8/13/15, unweighted (Models 0-3) and IPW-weighted.",
  "**eTable 8.** Sensitivity / subgroup analyses S1-S9.",
  "**eTable 9.** Cohort-mean reference calibration gaps."
)
writeLines(captions_text, captions_path)


# ---- 6. Self-check + final summary ----


# section: self-check

fig_files <- list.files(pub_dir_fig, pattern = "(pdf|eps|tiff|png)$",
                         full.names = TRUE)
tab_files <- list.files(pub_dir_tab, pattern = "(docx|rtf)$",
                         full.names = TRUE)
by_ext <- table(tools::file_ext(fig_files))
cat("Publication figure file counts by extension:\n")
print(by_ext)
cat(sprintf("\nTotal paper1 figure files: %d\n", length(fig_files)))
cat(sprintf("Total paper1 table files:  %d\n", length(tab_files)))

# Confirm the renumbered main set exists.
expected_main <- file.path(pub_dir_fig,
  c("figure_1.png","figure_2.png","figure_3.png","figure_4.png"))
stopifnot(all(file.exists(expected_main)))
stopifnot(length(fig_files) >= 10)
stopifnot(length(tab_files) >= 9)
cat("\nStage 8 self-check: PASS\n")
cat("Manuscript reads from output/figures/paper1/ and output/tables/paper1/.\n")

# ---------------------------------------------------------------------------
# DONE (2026-06-02): the Initial-GCS distribution (formerly the standalone
# efigure_10) is now built into the measurement vulnerability figure (old
# efigure_2 / new eFigure 3) by Stage 6 (06_measurement_vulnerability.R) as a
# bottom section (panels E-H). Re-running Stage 6 then Stage 8 propagates it to
# output/figures/paper1/efigure_3.
# ---------------------------------------------------------------------------
