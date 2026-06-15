# =============================================================================
# code/analysis/R/analysis_helpers.R
# Shared helpers for the GCS2.0 Paper 1 analysis pipeline.
# =============================================================================

`%||%` <- function(x, y) if (is.null(x)) y else x

# ---------------------------------------------------------------------------
# GCS_SPLINE_KNOTS: fixed restricted-cubic-spline knot locations for the
# initial GCS calibration curve.
#
# What: the four knots are pinned at the clinically meaningful GCS anchor
# values (3 = worst severity / coma; 8 = severe-vs-moderate boundary;
# 13 = moderate-vs-mild boundary; 15 = full neurological function), which are
# the same anchors at which ΔP is reported throughout the manuscript.
#
# Why fixed (not rms::rcs default quantile knots): the GCS distribution is
# heavily right-skewed (>=35% of the strict cohort score 15), so the default
# nk=4 quantile knots (5/35/65/95 pct) place the 65th and 95th knots both at
# GCS 15. rms silently merges the duplicate knot, collapsing the spline from 4
# to 3 effective knots (3 d.f. -> 2 d.f.) WITHOUT raising an error. That
# degeneracy is knife-edge sensitive to the exact share of GCS-15 patients and
# silently changed every spline-derived estimate (calibration curves, ΔP gaps,
# and the global GCS-by-stratum interaction LRT) between cohort regenerations.
# Pinning the knots removes the data dependence and guarantees a stable 3 d.f.
# interaction test, reproducible across cohort refreshes.
# ---------------------------------------------------------------------------
GCS_SPLINE_KNOTS <- c(3, 8, 13, 15)

out_dirs <- function(project_root = here::here()) {
  # Why here::here(): resolves project root from the .Rproj / .here anchor,
  # so analysis code runs identically in RStudio, VS Code, and Rscript
  # regardless of the current working directory.
  dirs <- list(
    root    = project_root,
    data    = file.path(project_root, "output", "data"),
    figures = file.path(project_root, "output", "figures"),
    tables  = file.path(project_root, "output", "tables"),
    models  = file.path(project_root, "output", "models"),
    reports = file.path(project_root, "output", "reports")
  )
  invisible(lapply(dirs[c("figures", "tables", "models", "reports")],
                   dir.create, recursive = TRUE, showWarnings = FALSE))
  dirs
}

filter_strict_cohort <- function(df) {
  dplyr::filter(df, cohort_member_strict == TRUE)
}

filter_liberal_cohort <- function(df) {
  dplyr::filter(df, cohort_member_liberal == TRUE)
}

fmt_pct <- function(x, accuracy = 0.1) {
  scales::percent(x, accuracy = accuracy)
}

fmt_n_pct <- function(n, denom, accuracy = 0.1) {
  sprintf("%s/%s (%s)", n, denom, scales::percent(n / denom, accuracy = accuracy))
}

fmt_median_iqr <- function(x, digits = 1) {
  q <- stats::quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
  sprintf(
    paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)"),
    q[2], q[1], q[3]
  )
}

log_analysis_decision <- function(stage, context, choice, rationale,
                                  user_action = "informational") {
  dirs <- out_dirs()
  path <- file.path(dirs$reports, "analysis_decisions_log.md")
  if (!file.exists(path)) {
    writeLines(c(
      "# GCS2.0 Paper 1 Analysis Decisions",
      "",
      "| Time | Stage | Context | Choice | Rationale | User action |",
      "|---|---|---|---|---|---|"
    ), path)
  }
  row <- sprintf(
    "| %s | %s | %s | %s | %s | %s |",
    format(Sys.time(), "%Y-%m-%d %H:%M"),
    stage, context, choice, rationale, user_action
  )
  cat(row, "\n", file = path, append = TRUE)
}

set_rms_datadist <- function(data) {
  dd <- rms::datadist(data)
  assign(".gcs2_datadist", dd, envir = .GlobalEnv)
  options(datadist = ".gcs2_datadist")
  invisible(dd)
}

# Rewrite any rcs(var, <spec>) term in `formula` to use an explicit knot
# vector. `knots` may be a single knot vector (e.g. c(3, 8, 13, 15)) or a
# scalar count. Handles both the integer-count form rcs(x, 4) emitted by
# build_formula() and a pre-existing explicit-vector form rcs(x, c(...)).
replace_rcs_knots <- function(formula, knots) {
  txt <- deparse1(formula)
  knotstr <- if (length(knots) == 1L) {
    as.character(as.integer(knots))
  } else {
    paste0("c(", paste(knots, collapse = ", "), ")")
  }
  # Replace an explicit vector spec first, then the bare-integer spec, so a
  # single call normalises either form to the requested knots.
  txt <- gsub("rcs\\(([^,]+),\\s*c\\([^)]*\\)\\)",
              sprintf("rcs(\\1, %s)", knotstr), txt)
  txt <- gsub("rcs\\(([^,]+),\\s*[0-9]+\\)",
              sprintf("rcs(\\1, %s)", knotstr), txt)
  stats::as.formula(txt, env = environment(formula))
}

# fit_lrm_safe(): fit rms::lrm, substituting fixed GCS spline knots.
# `knots` is a LIST of candidate knot vectors, tried in order; the first that
# fits is used. The default pins the primary 4-knot spec at GCS 3/8/13/15
# (see GCS_SPLINE_KNOTS) and falls back to a 3-knot spec only if the 4-knot
# fit errors. knots_used records the EFFECTIVE number of distinct spline knots
# present in the fitted basis (not merely the requested count) so a future
# silent quantile collapse can no longer go undetected.
fit_lrm_safe <- function(formula, data, knots = list(GCS_SPLINE_KNOTS, c(3, 8, 13))) {
  if (!is.list(knots)) knots <- list(knots)
  formulas <- list(formula)
  has_rcs  <- grepl("rcs\\(", deparse1(formula))
  if (has_rcs && length(knots) > 0) {
    formulas <- lapply(knots, function(k) replace_rcs_knots(formula, k))
  }

  last_error <- NULL
  for (i in seq_along(formulas)) {
    fml <- formulas[[i]]
    model_vars <- unique(all.vars(fml))
    missing_vars <- setdiff(model_vars, names(data))
    if (length(missing_vars) > 0) {
      stop("lrm fit failed: missing model variables: ",
           paste(missing_vars, collapse = ", "), call. = FALSE)
    }
    model_data <- data[, model_vars, drop = FALSE]
    set_rms_datadist(model_data)
    fit <- tryCatch(
      rms::lrm(fml, data = model_data, x = TRUE, y = TRUE, model = TRUE),
      error = function(e) {
        last_error <<- e
        NULL
      }
    )
    if (!is.null(fit)) {
      attr(fit, "knots_used") <- if (has_rcs) effective_rcs_knots(fit) else NA_integer_
      return(fit)
    }
  }
  stop("lrm fit failed: ", conditionMessage(last_error), call. = FALSE)
}

# Count the EFFECTIVE number of distinct spline knots in a fitted rms::lrm
# object by inspecting the GCS basis: an rcs term contributes (k - 1) columns
# (1 linear + (k - 2) nonlinear), so k = (#basis columns) + 1. Returns NA if no
# GCS spline term is present.
effective_rcs_knots <- function(fit) {
  nm <- names(stats::coef(fit))
  # main-effect spline columns: 'initial_gcs_total', "initial_gcs_total'", ...
  # (exclude interaction columns, which contain ' * ' or ':').
  main <- nm[grepl("initial_gcs_total", nm) & !grepl("\\*|:", nm)]
  if (length(main) == 0L) return(NA_integer_)
  length(main) + 1L
}

save_model <- function(fit, name, stage_label, dirs = out_dirs()) {
  path <- file.path(dirs$models, sprintf("%s_%s.rds", stage_label, name))
  saveRDS(fit, path)
  invisible(path)
}

save_analysis_figure <- function(plot, name, width, height,
                                 dirs = out_dirs(), dpi = 600) {
  # ---------------------------------------------------------------------------
  # What this does: export `plot` to PDF (vector), TIFF (raster, LZW), and PNG
  # (raster) under output/figures/. Raster outputs use ragg when available;
  # ragg gives crisper anti-aliased text and is the same engine used by
  # Stage 8 publication exports.
  # Why three formats at 600 DPI: journal Author Guidelines (JAMA / NEJM /
  # BMJ / Lancet) require >=300 DPI raster + vector source for figures.
  # 600 DPI is the JAMA default and is well above the >300 threshold, so
  # every analysis-stage figure is already submission-grade without a
  # separate Stage 8 export pass.
  # ---------------------------------------------------------------------------
  dir.create(dirs$figures, recursive = TRUE, showWarnings = FALSE)
  has_ragg <- requireNamespace("ragg", quietly = TRUE)

  pdf_path  <- file.path(dirs$figures, paste0(name, ".pdf"))
  tiff_path <- file.path(dirs$figures, paste0(name, ".tiff"))
  png_path  <- file.path(dirs$figures, paste0(name, ".png"))

  # PDF: vector, no DPI argument needed. Use cairo_pdf, NOT the base pdf()
  # device. Why: base pdf() defaults to a Helvetica/Latin1 encoding that has
  # no glyph for non-Latin1 characters, so "≥" silently renders as "=" (and
  # "≤", "×", "–" similarly mis-render) in the vector output — and because
  # Stage 8 rasterizes paper1/*.png + *.tiff FROM this PDF, the broken glyph
  # propagates into the manuscript-embedded PNGs too. cairo_pdf embeds the
  # system font and renders the full Unicode range correctly. Fall back to
  # "pdf" only if this R build was compiled without cairo.
  pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else "pdf"
  ggplot2::ggsave(pdf_path, plot, width = width, height = height,
                  units = "in", device = pdf_device)

  # TIFF: LZW compression keeps file size manageable while remaining lossless.
  ggplot2::ggsave(
    tiff_path, plot, width = width, height = height,
    units = "in", dpi = dpi,
    device = if (has_ragg) ragg::agg_tiff else "tiff",
    compression = "lzw"
  )

  # PNG: lossy-free compressed raster for inline preview + supplementary use.
  ggplot2::ggsave(
    png_path, plot, width = width, height = height,
    units = "in", dpi = dpi,
    device = if (has_ragg) ragg::agg_png else "png"
  )

  invisible(c(pdf = pdf_path, tiff = tiff_path, png = png_path))
}

wilson_ci <- function(x, n, conf.level = 0.95) {
  z <- stats::qnorm(1 - (1 - conf.level) / 2)
  p <- x / n
  denom <- 1 + z^2 / n
  centre <- (p + z^2 / (2 * n)) / denom
  half <- z * sqrt((p * (1 - p) + z^2 / (4 * n)) / n) / denom
  data.frame(
    conf.low = pmax(0, centre - half),
    conf.high = pmin(1, centre + half)
  )
}

summarise_curve_disparity <- function(delta_grid, analysis_label,
                                      gcs_col = "initial_gcs_total",
                                      delta_col = "delta_p",
                                      group_cols = c("contrast",
                                                     "contrast_label",
                                                     "model")) {
  # Summarize the magnitude of a signed reference-minus-comparison Delta P
  # curve over clinically meaningful GCS ranges. These summaries are
  # descriptive curve-level metrics; they do not carry inferential CIs.
  required <- c(gcs_col, delta_col)
  missing <- setdiff(required, names(delta_grid))
  if (length(missing) > 0) {
    stop("Curve-disparity summary missing required columns: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }

  df <- delta_grid |>
    dplyr::mutate(
      .gcs = as.integer(.data[[gcs_col]]),
      .delta_p = as.numeric(.data[[delta_col]])
    ) |>
    dplyr::filter(.gcs >= 3L, .gcs <= 15L,
                  is.finite(.gcs), is.finite(.delta_p))

  bands <- tibble::tibble(
    gcs_range = c("Overall 3-15", "Severe 3-8",
                  "Moderate 9-12", "Mild 13-15"),
    gcs_min = c(3L, 3L, 9L, 13L),
    gcs_max = c(15L, 8L, 12L, 15L)
  )
  present_group_cols <- intersect(group_cols, names(df))

  out <- dplyr::bind_rows(lapply(seq_len(nrow(bands)), function(i) {
    band <- bands[i, ]
    df |>
      dplyr::filter(.gcs >= band$gcs_min, .gcs <= band$gcs_max) |>
      dplyr::group_by(dplyr::across(dplyr::all_of(present_group_cols))) |>
      dplyr::arrange(.gcs, .by_group = TRUE) |>
      dplyr::summarise(
        n_gcs = dplyr::n_distinct(.gcs),
        mean_abs_delta_pp = mean(abs(.delta_p)) * 100,
        max_abs_delta_pp = max(abs(.delta_p)) * 100,
        gcs_at_max_abs = .gcs[which.max(abs(.delta_p))][1],
        signed_delta_at_max_pp = .delta_p[which.max(abs(.delta_p))][1] * 100,
        .groups = "drop"
      ) |>
      dplyr::mutate(
        analysis = analysis_label,
        gcs_range = band$gcs_range,
        .before = 1
      )
  }))

  out |>
    dplyr::mutate(
      gcs_range = factor(gcs_range, levels = bands$gcs_range)
    ) |>
    dplyr::arrange(dplyr::across(dplyr::any_of(c(
      "analysis", "contrast", "contrast_label", "model"
    ))), gcs_range) |>
    dplyr::mutate(gcs_range = as.character(gcs_range))
}
