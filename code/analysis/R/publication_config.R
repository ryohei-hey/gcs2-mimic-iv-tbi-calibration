# =============================================================================
# code/analysis/R/publication_config.R
# Journal-output configuration for Stage 8.
# =============================================================================

publication_config <- list(
  target_journal = "JAMA",
  config_version = "2026-05-19",
  dpi_tiff = 600,
  dpi_png = 600,
  captions_file = "figure_table_captions.md",
  output_formats = list(
    figures = c("pdf", "eps", "tiff", "png"),
    tables = c("docx")
  ),
  # Per-figure publication dimensions, keyed by the NEW (manuscript) figure
  # number after the 2026-06-02 Descriptive->Inference renumber:
  #   figure_2 = Day 1-14 state occupancy   (was figure_4)  -> 7.2 x 7.2
  #   figure_3 = calibration + gap (2x2)     (was figure_2)  -> 7.2 x 6.8
  #   figure_4 = calibration-gap forest      (was figure_3)  -> 7.2 x 6.8
  figure_dims = list(
    default = list(width = 7.2, height = 5.4),
    figure_2 = list(width = 7.2, height = 7.2),
    figure_3 = list(width = 7.2, height = 6.8),
    figure_4 = list(width = 7.2, height = 6.8)
  ),
  base_size = 8
)

pub_figure_dims <- function(name, config = publication_config) {
  config$figure_dims[[name]] %||% config$figure_dims$default
}

theme_publication <- function(config = publication_config) {
  ggplot2::theme(
    text = ggplot2::element_text(size = config$base_size),
    plot.title = ggplot2::element_text(size = config$base_size + 1),
    strip.text = ggplot2::element_text(size = config$base_size),
    legend.text = ggplot2::element_text(size = config$base_size - 1),
    legend.title = ggplot2::element_text(size = config$base_size - 1),
    axis.title = ggplot2::element_text(size = config$base_size),
    axis.text = ggplot2::element_text(size = config$base_size - 1)
  )
}

log_publication_change <- function(name, change, config = publication_config) {
  dirs <- out_dirs()
  path <- file.path(dirs$reports, "publication_changelog.md")
  if (!file.exists(path)) {
    writeLines(c(
      "# Publication Output Changelog",
      "",
      "| Time | Target journal | Config version | Artifact | Change |",
      "|---|---|---|---|---|"
    ), path)
  }
  row <- sprintf(
    "| %s | %s | %s | %s | %s |",
    format(Sys.time(), "%Y-%m-%d %H:%M"),
    config$target_journal,
    config$config_version,
    name,
    change
  )
  cat(row, "\n", file = path, append = TRUE)
}
