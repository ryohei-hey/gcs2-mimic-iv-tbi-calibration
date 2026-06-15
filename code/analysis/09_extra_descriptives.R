# GCS2.0 Paper 1 — Stage 9: Extra descriptives (nice-to-have)


# ---- What this stage does ----

# Three supplementary descriptive figures that enrich the story told by the
# primary analysis but are not required for the paper's main claims. They
# address specific requests from the April 13 and May 19, 2026 team meetings.

# - **Initial GCS distribution** — bar chart of Initial GCS total (3-15)
#   across each of the four primary stratification axes (race / sex / age /
#   language). Answers Leo Celi's April-13 request: "Can you compare
#   side-by-side Blacks versus White versus Asian versus Hispanic?" Shows
#   whether the *severity mix* at presentation differs across groups — a
#   prerequisite for interpreting the calibration gaps in Figure 3. NOTE: this
#   is now merged into eFigure 3 (06_measurement_vulnerability.R, panels E-H)
#   and is NO LONGER saved as a standalone figure here.

# - **efigure_11** — among *testable* patients, the
#   distribution of Eye (1-4), Verbal (1-5), and Motor (1-6) sub-scores by
#   race and sex. Follows Marianna Leite's April-13 suggestion that "2-1-1 is
#   probably different from 1-2-1" — the same total GCS can represent
#   different neurological phenotypes across demographic groups.

# - **efigure_5** (formerly efigure_12) — histogram of
#   `initial_gcs_offset_from_intime_min` (minutes before / after ICU admission
#   the Initial GCS was charted), overall and by race. Validates the May-19
#   design decision to use first-ICU-GCS as proxy for the unmeasured ED GCS
#   by showing that the large majority of Initial GCS values fall within a
#   clinically plausible window around ICU admission time.


# section: setup

# What: load packages, source shared helpers, read strict cohort.
# Why strict cohort only: extra figures are companion pieces to the primary
# analysis in Stages 2-3, which also use the strict cohort.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(forcats); library(ggplot2)
  library(cowplot); library(arrow); library(scales); library(purrr)
})
here::i_am("code/analysis/09_extra_descriptives.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
source(here::here("code/analysis/R/theme_gcs2.R"))
set.seed(20260518)

dirs   <- out_dirs()
strict <- arrow::read_parquet(file.path(dirs$data, "gcs2_cohort.parquet")) |>
  dplyr::filter(cohort_member_strict)

cat(sprintf("Strict cohort: n = %d\n", nrow(strict)))


# ----

# ---- 1. Initial GCS distribution (now merged into eFigure 3; not saved) ----

# Show the frequency distribution of Initial GCS (3-15) separately for each
# level of the four primary stratification axes. Each panel is a grouped bar
# chart: x = GCS value, y = proportion within group, fill = stratum level.
# Using proportions (not counts) allows direct visual comparison even when
# group sizes differ markedly (e.g. small non-English cohort vs large English
# cohort).


# section: gcs-dist-data

# What: build the (stratum_type, stratum_value, gcs_total, pct) table
# driving all four panels.
# Why one helper: avoids copy-pasting the same group_by / count / mutate
# for each of the four axes, reducing the risk of inconsistent filter logic.

build_gcs_dist <- function(df, stratum_var, stratum_label,
                            drop_na = TRUE) {
  df_s <- df |>
    dplyr::select(
      stratum_value = dplyr::all_of(stratum_var),
      gcs_total     = initial_gcs_total
    ) |>
    dplyr::filter(!is.na(gcs_total))

  if (drop_na) df_s <- dplyr::filter(df_s, !is.na(stratum_value))

  df_s |>
    dplyr::count(stratum_value, gcs_total) |>
    dplyr::group_by(stratum_value) |>
    dplyr::mutate(
      pct    = n / sum(n),
      n_grp  = sum(n),
      # Label carries group size so readers can judge power of each bar.
      grp_label = sprintf("%s\n(n=%d)", stratum_value, unique(n_grp))
    ) |>
    dplyr::ungroup() |>
    dplyr::mutate(stratum_type = stratum_label)
}

gcs_dist_list <- list(
  build_gcs_dist(strict, "race_binary_white_vs_other", "Race"),
  build_gcs_dist(strict, "sex",               "Sex"),
  build_gcs_dist(strict, "age_binary_ge75",   "Age"),
  build_gcs_dist(strict, "lep_proxy",         "Preferred language")
)



# section: gcs-dist-panels

# What: build one ggplot panel per axis, then assemble into a 2x2 grid.
# Why 2x2: matches the panel structure used in Figure 2 and eFigure 6,
# so readers can cross-reference without re-orienting.

build_gcs_dist_panel <- function(d, title_str, palette) {
  ggplot(d,
    aes(x = factor(gcs_total), y = pct,
        fill = grp_label, color = grp_label)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7,
             alpha = 0.85) +
    scale_fill_manual(values  = unname(palette[seq_along(unique(d$grp_label))]),
                      name    = "") +
    scale_color_manual(values = unname(palette[seq_along(unique(d$grp_label))]),
                       name   = "") +
    scale_y_continuous(labels = percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.05))) +
    scale_x_discrete(breaks = as.character(3:15)) +
    labs(title = title_str,
         x = "Initial GCS total",
         y = "Proportion within group") +
    theme_gcs2() +
    theme(legend.position = "bottom",
          legend.text     = element_text(size = 8))
}

panels_dist <- list(
  build_gcs_dist_panel(
    gcs_dist_list[[1]], "Race",
    c("#BC3C29", "#0072B5")),   # [1] non-White=NEJM red, [2] White=NEJM blue
  build_gcs_dist_panel(
    gcs_dist_list[[2]], "Sex",
    c("#EE4C97", "#6F99AD")),   # [1] F=NEJM rose,        [2] M=NEJM slate
  build_gcs_dist_panel(
    gcs_dist_list[[3]], "Age",
    c("#20854E", "#E18727")),   # [1] <75=NEJM green,     [2] ≥75=NEJM amber
  build_gcs_dist_panel(
    gcs_dist_list[[4]], "Preferred language",
    c("#0072B5", "#7876B1"))    # [1] English=NEJM blue,  [2] Non-English=NEJM purple
)

extra_gcs_dist <- cowplot::plot_grid(
  plotlist = panels_dist,
  ncol = 2,
  labels = "AUTO",
  label_size = 11
)

# DROPPED as a standalone figure (2026-06 Descriptive->Inference renumber):
# the Initial GCS total distribution is now the bottom section (panels E-H) of
# the measurement vulnerability figure (eFigure 3, 06_measurement_vulnerability.R).
# The panels are still built above for ad-hoc inspection but are no longer saved
# as efigure_10. Do not re-enable without removing the duplicate in Stage 6.
# save_analysis_figure(extra_gcs_dist, "efigure_10", width = 12, height = 9)
extra_gcs_dist


# ----

# ---- 2. efigure_11 ----

# Among *testable* patients for each component, show the distribution of Eye
# (1-4), Verbal (1-5), and Motor (1-6) scores by race (binary) and sex.
# Filters out untestable observations per component — this is the complement
# of eFigure 2, which shows the untestable *rates*; here we look at the score
# *values* among those who were testable.

# All four stratification axes (Race / Sex / Age / Language) are shown.
# Panels are arranged in a 2 × 2 grid matching the layout used in Figure 2.


# section: component-data

# What: for each component (E / V / M), filter to testable rows, count by
# (stratum_value, component_score) and compute proportions within group.
# Why separate filters per component: a patient can be untestable for V
# (intubated) while still having a valid E and M score. Pooling untestable
# flags would incorrectly exclude valid E/M observations.

build_component_dist <- function(df, component_col,
                                 untestable_col, score_levels,
                                 stratum_var) {
  df |>
    dplyr::filter(!.data[[untestable_col]]) |>
    dplyr::select(
      stratum_value  = dplyr::all_of(stratum_var),
      component_score = dplyr::all_of(component_col)
    ) |>
    dplyr::filter(!is.na(stratum_value), !is.na(component_score)) |>
    dplyr::count(stratum_value, component_score) |>
    dplyr::group_by(stratum_value) |>
    dplyr::mutate(
      pct   = n / sum(n),
      n_grp = sum(n),
      grp_label = sprintf("%s\n(n=%d)", stratum_value, unique(n_grp))
    ) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      component_score = factor(component_score,
                               levels = score_levels)
    )
}

# Build all 6 = 3 components × 2 strata combinations.
spec <- tibble::tribble(
  ~component_col,         ~untestable_col,                 ~levels,   ~comp_label,
  "initial_gcs_eye",   "initial_gcs_eye_untestable",   1:4,        "Eye (1–4)",
  "initial_gcs_verbal","initial_gcs_verbal_untestable", 1:5,        "Verbal (1–5)",
  "initial_gcs_motor", "initial_gcs_motor_untestable",  1:6,        "Motor (1–6)"
)

strata_comp <- list(
  list(var = "race_binary_white_vs_other",
       palette = c("#BC3C29", "#0072B5"),   # non-White=red, White=blue
       axis_label = "Race"),
  list(var = "sex",
       palette = c("#EE4C97", "#6F99AD"),   # F=rose, M=slate
       axis_label = "Sex"),
  list(var = "age_binary_ge75",
       palette = c("#20854E", "#E18727"),   # <75=green, ≥75=amber
       axis_label = "Age"),
  list(var = "lep_proxy",
       palette = c("#0072B5", "#7876B1"),   # English=blue, Non-English=purple
       axis_label = "Preferred language")
)

comp_rows <- purrr::map_dfr(seq_len(nrow(spec)), function(i) {
  purrr::map_dfr(strata_comp, function(s) {
    build_component_dist(
      strict,
      spec$component_col[i],
      spec$untestable_col[i],
      spec$levels[[i]],
      s$var
    ) |>
      dplyr::mutate(
        comp_label   = spec$comp_label[i],
        stratum_axis = s$axis_label
      )
  })
})



# section: component-panels

# What: build one panel per stratum axis (Race / Sex).
# Within each panel, facet_wrap by comp_label (E / V / M).
# Why stratum_value (not grp_label) as fill aes: grp_label embeds the n of
# testable patients, which differs per component because intubation reduces
# testable Verbal n relative to Eye and Motor. Using grp_label would create
# 6 unique values (2 groups × 3 n-counts), exceeding the 2-colour palette.
# The n per component is shown via the facet strip label instead.

build_comp_panel <- function(d, palette, axis_title) {
  # Fix facet order to E → V → M (default alphabetical gives E → M → V).
  d <- d |>
    dplyr::mutate(comp_label = factor(comp_label,
                                      levels = c("Eye (1–4)", "Verbal (1–5)", "Motor (1–6)")))

  # Build facet labels that include testable n per (comp_label × stratum_value).
  n_labels <- d |>
    dplyr::group_by(comp_label, stratum_value) |>
    dplyr::summarise(n_testable = sum(n), .groups = "drop") |>
    dplyr::group_by(comp_label) |>
    dplyr::summarise(
      n_str = paste0(stratum_value, " n=", n_testable, collapse = ", "),
      .groups = "drop"
    )
  strip_lbl <- setNames(
    sprintf("%s\n(%s)", n_labels$comp_label, n_labels$n_str),
    n_labels$comp_label
  )

  ggplot(d,
    aes(x = component_score, y = pct,
        fill = stratum_value, color = stratum_value)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7,
             alpha = 0.85) +
    scale_fill_manual(values = unname(palette),
                      labels = unique(d$stratum_value),
                      name   = axis_title) +
    scale_color_manual(values = unname(palette),
                       labels = unique(d$stratum_value),
                       name   = axis_title) +
    scale_y_continuous(labels = percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Component score", y = "Proportion within group") +
    facet_wrap(~ comp_label, ncol = 1, scales = "free_x",
               labeller = labeller(comp_label = strip_lbl)) +
    theme_gcs2() +
    theme(legend.position = "bottom",
          legend.text     = element_text(size = 8),
          strip.text      = element_text(size = 8))
}

palettes_comp <- list(
  "Race"     = c("#BC3C29", "#0072B5"),   # non-White=red, White=blue
  "Sex"      = c("#EE4C97", "#6F99AD"),   # F=rose, M=slate
  "Age"      = c("#20854E", "#E18727"),   # <75=green, ≥75=amber
  "Preferred language" = c("#0072B5", "#7876B1")    # English=blue, Non-English=purple
)

comp_panels_race <- build_comp_panel(
  dplyr::filter(comp_rows, stratum_axis == "Race"),
  palettes_comp[["Race"]],
  axis_title = "Race"
)
comp_panels_sex <- build_comp_panel(
  dplyr::filter(comp_rows, stratum_axis == "Sex"),
  palettes_comp[["Sex"]],
  axis_title = "Sex"
)
comp_panels_age <- build_comp_panel(
  dplyr::filter(comp_rows, stratum_axis == "Age"),
  palettes_comp[["Age"]],
  axis_title = "Age"
)
comp_panels_lang <- build_comp_panel(
  dplyr::filter(comp_rows, stratum_axis == "Preferred language"),
  palettes_comp[["Preferred language"]],
  axis_title = "Preferred language"
)

extra_comp <- cowplot::plot_grid(
  comp_panels_race + ggtitle("Race"),
  comp_panels_sex  + ggtitle("Sex"),
  comp_panels_age  + ggtitle("Age"),
  comp_panels_lang + ggtitle("Preferred language"),
  ncol = 2,
  labels = c("A", "B", "C", "D"),
  label_size = 11
)

save_analysis_figure(extra_comp, "efigure_11",
                     width = 10, height = 12)
extra_comp


# ----

# ---- 3. efigure_5 (timing; formerly efigure_12) ----

# `initial_gcs_offset_from_intime_min` captures how many minutes before (−)
# or after (+) ICU admission the Initial GCS triplet was charted. A negative
# value means the GCS was recorded in the pre-ICU window (typically the ED);
# a positive value means charting occurred after the patient arrived in the
# ICU.

# This figure validates the May-19 design decision to treat the first ICU GCS
# as a proxy for the unmeasured ED GCS. If most values are within ±60 min of
# ICU admission, the proxy assumption is defensible; a long right tail would
# warrant discussion.

# Panel A — overall histogram (15-min bins, strict cohort).
# Panels B–E — boxplot of timing (median / IQR / whiskers / outliers) by race,
# sex, age, and language, to check whether the proxy validity assumption holds
# equally across all four stratification axes.


# section: timing-data

# What: derive timing in hours; flag the ±120-min extraction window boundary.
timing <- strict |>
  dplyr::mutate(
    offset_h = initial_gcs_offset_from_intime_min / 60,
    pre_icu  = offset_h < 0
  ) |>
  dplyr::filter(!is.na(offset_h))

cat(sprintf(
  "Initial GCS timing (strict cohort, n=%d)\n  Median %.1f min [IQR %.0f, %.0f]\n  Pre-ICU (<0): %.1f%%\n",
  nrow(timing),
  median(timing$initial_gcs_offset_from_intime_min, na.rm = TRUE),
  quantile(timing$initial_gcs_offset_from_intime_min, 0.25, na.rm = TRUE),
  quantile(timing$initial_gcs_offset_from_intime_min, 0.75, na.rm = TRUE),
  100 * mean(timing$pre_icu, na.rm = TRUE)
))



# section: timing-panel-a

# Panel A: histogram of offset in hours, 15-min bins.
# Vertical reference lines: 0 = ICU admission; ±2h = extraction window boundary.
# Why 15-min bins: granular enough to see the admission-time spike; coarse
# enough that low-count tails do not create noise.

p_hist <- ggplot(timing, aes(x = offset_h)) +
  geom_histogram(binwidth = 0.25, fill = "#0072B2", color = "white",
                 alpha = 0.85) +
  geom_vline(xintercept = 0,   linetype = "dashed", color = "grey40",
             linewidth = 0.6) +
  geom_vline(xintercept = c(-2, 2), linetype = "dotted", color = "#D55E00",
             linewidth = 0.5) +
  annotate("text", x = 0.05, y = Inf, hjust = 0, vjust = 1.4,
           label = "ICU admission", color = "grey40", size = 3) +
  annotate("text", x = 2.05, y = Inf, hjust = 0, vjust = 1.4,
           label = "±2h window\nboundary", color = "#D55E00", size = 3) +
  scale_x_continuous(
    breaks = seq(-2, 4, by = 0.5),
    labels = function(x) ifelse(x == round(x), sprintf("%gh", x), "")
  ) +
  labs(title = "A. Distribution of Initial GCS timing",
       x     = "Hours from ICU admission (negative = pre-ICU)",
       y     = "Number of patients") +
  theme_gcs2()



# section: timing-panels-be

# What: boxplot of timing by each of the four stratification axes.
# Why boxplot over pointrange: shows median, IQR, whiskers (1.5×IQR), and
# outliers in one glyph — gives a richer picture of the full distribution
# than median+IQR alone, making asymmetry and heavy tails immediately visible.
# Why all four axes: the proxy-validity assumption (first ICU GCS ≈ ED GCS)
# could be violated for any group if systematic charting-lag differences exist.
# Checking all four axes mirrors the stratification design of the main analysis.

# Helper: attach grp and grp_label (with per-group n) to the raw timing data
timing_prep_box <- function(data, grp_var) {
  data |>
    dplyr::filter(!is.na(.data[[grp_var]])) |>
    dplyr::mutate(grp = as.character(.data[[grp_var]])) |>
    dplyr::group_by(grp) |>
    dplyr::mutate(grp_label = sprintf("%s\n(n=%d)", grp, dplyr::n())) |>
    dplyr::ungroup()
}

# Helper: build a boxplot panel from raw per-patient data.
# fill = NA gives transparent boxes (no background color); group identity is
# conveyed entirely through the colored outline (color = grp). This matches
# the "no-fill" style the user prefers and keeps the figure uncluttered.
timing_boxplot <- function(df, title, palette) {
  ggplot(df, aes(x = grp_label,
                 y = initial_gcs_offset_from_intime_min,
                 color = grp)) +
    geom_boxplot(fill = NA,
                 outlier.size = 0.7, outlier.alpha = 0.4,
                 linewidth = 0.65) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40",
               linewidth = 0.5) +
    scale_color_manual(values = palette, guide = "none") +
    labs(title = title, x = NULL,
         y = "Minutes from ICU admission") +
    theme_gcs2()
}

# B. Race (White vs non-White)
p_race <- timing_boxplot(
  timing_prep_box(timing, "race_binary_white_vs_other"),
  title   = "B. By race",
  palette = palette_strata$race
)

# C. Sex (M vs F)
p_sex <- timing_boxplot(
  timing_prep_box(timing, "sex"),
  title   = "C. By sex",
  palette = palette_strata$sex
)

# D. Age binary (<75 vs ≥75)
p_age <- timing_boxplot(
  timing_prep_box(timing, "age_binary_ge75"),
  title   = "D. By age",
  palette = palette_strata$age_binary
)

# E. Language / LEP proxy (English preferred vs Non-English preferred)
p_lang <- timing_boxplot(
  timing_prep_box(timing, "lep_proxy"),
  title   = "E. By language",
  palette = palette_strata$lep_proxy
)



# section: timing-assemble

# Right column: B-E stacked vertically (share the same x-axis concept)
right_col <- cowplot::plot_grid(
  p_race, p_sex, p_age, p_lang,
  ncol = 1, align = "v"
)

# Full figure: histogram on left half, 4 boxplot panels stacked on right half
extra_timing <- cowplot::plot_grid(
  p_hist, right_col,
  ncol       = 2,
  rel_widths = c(1, 1)
)

save_analysis_figure(extra_timing, "efigure_5",
                     width = 14, height = 12)
extra_timing


# ----

# ---- 4. Output checklist ----


# section: checklist

# What: verify all three figures were written to disk with non-zero size.
# Why: catches rendering failures silently (e.g. geom errors that produce
# empty plots) before they propagate to the manuscript stage.
expected <- c(
  file.path(dirs$figures, "efigure_11.pdf"),
  file.path(dirs$figures, "efigure_11.png"),
  file.path(dirs$figures, "efigure_5.pdf"),
  file.path(dirs$figures, "efigure_5.png")
)
sizes <- file.info(expected)$size
chk <- data.frame(
  file   = basename(expected),
  size_kb = round(sizes / 1024, 1),
  ok     = !is.na(sizes) & sizes > 1000
)
cat("\nStage 9 output checklist:\n")
print(chk, row.names = FALSE)
if (!all(chk$ok)) stop("One or more Stage 9 outputs are missing or empty.")
