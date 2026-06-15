# =============================================================================
# regen_figure_4.R
# Standalone helper to regenerate figure_4 (forest plot) after editing
# the row_id or caption in 02_primary_calibration.R §6, without
# re-running the 16 model fits.
#
# Loads the cached stage2_deltas_df.rds that 02_primary_calibration.R
# saves at the end of its §6 data-assembly block.
# Run with: Rscript code/analysis/R/regen_figure_4.R
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(forcats); library(ggplot2)
})

here::i_am("code/analysis/R/regen_figure_4.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
source(here::here("code/analysis/R/theme_gcs2.R"))

dirs <- out_dirs()

deltas_df  <- readRDS(file.path(dirs$models, "stage2_deltas_df.rds"))
gcs_anchors <- c(3L, 8L, 13L, 15L)

forest_data <- deltas_df |>
  dplyr::mutate(
    contrast_label = factor(contrast_label,
       levels = c("Sex (Male vs Female)",
                  "Age (≥75 vs <75)",
                  "Race (White vs non-White)",
                  "Preferred language (Non-English vs English)"),
       labels = c("Sex (Male (ref) vs Female)",
                  "Age (<75 (ref) vs ≥75)",
                  "Race (White (ref) vs non-White)",
                  "Language (English (ref) vs non-English)")),
    model = factor(model, levels = c("M0","M1","M2","M3")),
    gcs_anchor = factor(gcs_anchor, levels = gcs_anchors,
                        labels = paste("GCS", gcs_anchors)),
    # Why: facet strip already shows the contrast name; y-axis only needs GCS level
    row_id = gcs_anchor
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
       y = NULL, color = "Adjustment model", shape = "Adjustment model") +
  theme_gcs2() +
  theme(legend.position = "top",
        strip.placement = "outside",   # strata strip left of GCS axis labels
        strip.text.y.left = element_text(angle = 0, hjust = 0),
        axis.title.x = element_text(lineheight = 1.2))

save_analysis_figure(figure_4, "figure_4", width = 10, height = 9)

cat("figure_4 regenerated. Files in output/figures:\n")
for (ext in c("png", "pdf", "tiff")) {
  p <- file.path(dirs$figures, paste0("figure_4.", ext))
  if (file.exists(p)) cat("  ", p, "\n")
}
