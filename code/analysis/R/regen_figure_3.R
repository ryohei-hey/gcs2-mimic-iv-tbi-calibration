# =============================================================================
# regen_figure_3.R
# Standalone helper to regenerate figure_3.png (main Figure 3) after editing
# §5 of 02_primary_calibration.R, without re-running the 16 model fits.
#
# Loads cached models from output/models/stage2_*_M*.rds, rebuilds the
# figure-3 (calibration) observed/gap data frames, and rebuilds §5 only.
# Run with: Rscript code/analysis/R/regen_figure_3.R
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(forcats)
  library(ggplot2); library(cowplot); library(scales)
  library(rms); library(marginaleffects)
  library(purrr); library(tibble)
})

here::i_am("code/analysis/R/regen_figure_3.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
source(here::here("code/analysis/R/theme_gcs2.R"))

dirs   <- out_dirs()
strict <- readRDS(file.path(dirs$models, "prep_strict_cohort.rds"))

strict_model_data <- strict |>
  dplyr::filter(!is.na(primary_composite_favorable_icu_dc)) |>
  dplyr::mutate(y = as.integer(primary_composite_favorable_icu_dc))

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
  for (m in c("M0","M1","M2","M3")) {
    fit <- readRDS(file.path(dirs$models, sprintf("stage2_%s_%s.rds", cname, m)))
    models[[paste(cname, m, sep = "_")]] <- list(
      fit = fit, data = d, contrast = cname, model = m,
      knots_used = attr(fit, "knots_used"), label = cinfo$label
    )
  }
}

gcs_grid <- 3:15

curves_df <- readRDS(file.path(dirs$models, "stage2_curves_df.rds"))
curves_m0 <- curves_df |> dplyr::filter(model == "M0")
contrast_order <- c("sex","age","race","language")

make_anchor_datagrid <- function(fit, gcs_values) {
  marginaleffects::datagrid(
    initial_gcs_total = gcs_values,
    grid_type = "counterfactual",
    model = fit
  )
}

# §5 data prep -----------------------------------------------------------------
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
    delta_p = est_cmp - est_ref,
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
      warning(sprintf("Figure 3 M0 gap failed for %s: %s", cname,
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

# KM-style "numbers at risk" strip helper (mirrors §5 of 02_primary_calibration.R).
make_numbers_strip <- function(obs_data, gcs_grid, pal) {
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
      label = dplyr::if_else(is.na(n), "—", sprintf("%d/%d", events, n)),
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

# §5: main Figure 3 ------------------------------------------------------------
panels <- purrr::map(contrast_order, function(cname) {
  panel_data <- curves_m0       |> dplyr::filter(contrast == cname)
  obs_data   <- figure2_observed |> dplyr::filter(contrast == cname)
  gap_data   <- figure2_gap_m0   |> dplyr::filter(contrast == cname)
  obs_gap    <- figure2_observed_gap |> dplyr::filter(contrast == cname)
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
    scale_x_continuous(breaks = gcs_grid, limits = c(2.5, 15.5)) +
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

figure_3 <- cowplot::plot_grid(plotlist = panels, ncol = 2, labels = "AUTO",
                                label_size = 12)

save_analysis_figure(figure_3, "figure_3", width = 11, height = 12)

cat("figure_3 regenerated. Files in output/figures/:\n")
for (ext in c("png","pdf","tiff")) {
  p <- file.path(dirs$figures, paste0("figure_3.", ext))
  cat(sprintf("  %s : exists=%s, size=%s bytes\n",
              p, file.exists(p),
              if (file.exists(p)) format(file.info(p)$size, big.mark = ",") else "NA"))
}
