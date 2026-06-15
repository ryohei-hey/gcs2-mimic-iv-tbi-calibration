# GCS2.0 Paper 1 Analysis — Stage 3: State occupancy + transition heatmaps


# ---- What this stage does ----

# Visual descriptive companion to Stage 2 calibration analysis. Shows day-by-day
# **neurologic state occupancy** from ICU admission (Day 0) through Day 14,
# stratified by each
# primary binary contrast (race / sex / age / language). Also produces a
# **transition heatmap** comparing Initial GCS to ICU-discharge GCS so readers
# can see the joint distribution at the cohort's two key time points.

# **Why these are descriptive (no inference):** SAP Section 11 specifies these
# as visualization-only outputs. They do not feed into formal hypothesis tests.


# section: setup

# What this step does: load packages, helpers, and the landmark daily +
# cohort frames.
# Why: state occupancy depends on the landmark frame; transition heatmap
# depends on the cohort frame's Initial GCS + ICU-discharge GCS columns.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(forcats); library(ggplot2)
  library(cowplot); library(arrow); library(scales); library(purrr)
  # ggalluvial: ggplot2 extension for alluvial / Sankey-style flow diagrams.
  # Why this package: stays inside the ggplot2 ecosystem, so theme_gcs2() and
  # save_analysis_figure() (TIFF + PDF + PNG at 600 DPI) apply unchanged, and
  # it is CRAN-stable (unlike GitHub-only ggsankey). Used by eFigure 1B to
  # complement the eFigure 1A heatmap with a flow-style view of how patients
  # move from Initial GCS bins to ICU-discharge states.
  library(ggalluvial)
})
here::i_am("code/analysis/03_state_occupancy.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
source(here::here("code/analysis/R/theme_gcs2.R"))
set.seed(20260518)
dirs <- out_dirs()

cohort   <- arrow::read_parquet(file.path(dirs$data, "gcs2_cohort.parquet"))
landmark <- arrow::read_parquet(file.path(dirs$data, "gcs2_landmark_daily.parquet"))
strict   <- readRDS(file.path(dirs$models, "prep_strict_cohort.rds"))

# Subset landmark to strict-cohort stays.
strict_stays <- strict$stay_id
landmark_strict <- landmark |> dplyr::filter(stay_id %in% strict_stays)
cat(sprintf("Landmark rows for strict cohort: %d (expected %d * 14 = %d)\n",
            nrow(landmark_strict), nrow(strict), nrow(strict) * 14))


# ---- 1. Build 3-state collapsed occupancy per (stratum, day_n) ----


# section: build-state-occupancy

# ---------------------------------------------------------------------------
# What this step does: collapse the extracted 5-value neurologic_state into
# the 3 states SAP Section 11 calls for, then attach stratification covariates
# from the cohort frame and compute proportion in each state per day.
# Why: A 3-state collapse is more readable for the main Figure 2; the full
# 6-state view is in eFigure 2.
# 3-state mapping:
#   favorable_in_hospital   <- alive_gcs_13_15
#   unfavorable_in_hospital <- alive_gcs_3_12, no_record (still in hospital
#                              with bad or unobserved state)
#   out_of_cohort           <- dead, discharged_alive
# ---------------------------------------------------------------------------
state_3 <- function(s) {
  dplyr::case_when(
    s == "alive_gcs_13_15"           ~ "favorable_in_hospital",
    s %in% c("alive_gcs_3_12",
             "no_record")            ~ "unfavorable_in_hospital",
    s %in% c("dead", "discharged_alive",
             "discharged_alive_gcs_13_15",
             "discharged_alive_gcs_3_12") ~ "out_of_cohort",
    TRUE                             ~ NA_character_
  )
}

# Pull covariates from cohort and join. gcs_icu_discharge_total is added so
# that eFigure 2 can split the discharged_alive state into
# discharged_alive_gcs_13_15 vs discharged_alive_gcs_3_12 (favorable vs
# unfavorable discharge GCS). In the strict cohort discharge GCS is 100%
# captured, so the split is exhaustive and we do not need a missing bucket.
strat_lookup <- strict |>
  dplyr::select(stay_id,
                race_binary_white_vs_other, sex,
                age_binary_ge75, lep_proxy,
                race_unknown, language_unknown,
                gcs_icu_discharge_total)

landmark_aug <- landmark_strict |>
  dplyr::left_join(strat_lookup, by = "stay_id") |>
  dplyr::mutate(
    # 6-state: split discharged_alive by ICU-discharge GCS quality. Used by
    # eFigure 2 only; Figure 2's 3-state collapse keeps both subcategories
    # in out_of_cohort.
    neurologic_state_6 = dplyr::case_when(
      neurologic_state == "discharged_alive" & gcs_icu_discharge_total >= 13
        ~ "discharged_alive_gcs_13_15",
      neurologic_state == "discharged_alive" & gcs_icu_discharge_total <= 12
        ~ "discharged_alive_gcs_3_12",
      TRUE ~ neurologic_state
    ),
    state_3 = state_3(neurologic_state)
  )

# Sanity: every (stay, day_n) has a state. Also: no discharged_alive row
# should remain unsplit (strict cohort has 0% missing discharge GCS).
stopifnot(all(!is.na(landmark_aug$state_3)))
stopifnot(!any(landmark_aug$neurologic_state_6 == "discharged_alive"))


# ---- 1b. Day 0 — ICU-admission baseline from Initial GCS ----


# section: build-day0-baseline

# ---------------------------------------------------------------------------
# What this step does: prepend a Day 0 (day_n = 0) row per stay capturing the
# cohort's neurologic state AT ICU admission, derived from Initial GCS.
# Why: the landmark frame starts at Day 1 (intime + 24h), so the occupancy
# figure omitted the admission baseline. Anchoring each trajectory at Day 0
# shows the cohort's starting GCS composition before any attrition, so the
# day-by-day evolution can be read from t = 0.
# Why Initial GCS (not a separate Day 0 landmark pick): initial_gcs_total is
# the exact admission GCS used as Paper 1's exposure throughout, is 100%
# complete in the strict cohort, and needs no DB re-extraction — so Day 0 is
# exact and reproducible.
# State logic at admission: every strict-cohort patient is alive and in the
# ICU at intime, so the state is fully determined by Initial GCS. By
# construction there is no out_of_cohort (nobody has died or been discharged)
# and no no_record (the strict cohort requires a complete admission triplet):
#   favorable_in_hospital   <- initial GCS 13-15
#   unfavorable_in_hospital <- initial GCS 3-12
# (6-state counterpart for eFigure 2: alive_gcs_13_15 / alive_gcs_3_12.)
# ---------------------------------------------------------------------------
day0_aug <- strict |>
  dplyr::transmute(
    stay_id,
    day_n = 0L,
    race_binary_white_vs_other, sex, age_binary_ge75, lep_proxy,
    race_unknown, language_unknown, gcs_icu_discharge_total,
    state_3 = dplyr::if_else(initial_gcs_total >= 13,
                             "favorable_in_hospital",
                             "unfavorable_in_hospital"),
    neurologic_state_6 = dplyr::if_else(initial_gcs_total >= 13,
                                        "alive_gcs_13_15",
                                        "alive_gcs_3_12")
  )

# Prepend Day 0 to the per-day frame that feeds both Figure 2 (3-state) and
# eFigure 2 (6-state). bind_rows fills the landmark-only columns (landmark_time,
# charttime, ...) with NA for Day 0 rows; the panel builders use only day_n,
# the stratum columns, state_3 and neurologic_state_6, so the NAs are inert.
landmark_aug <- dplyr::bind_rows(day0_aug, landmark_aug)

# Sanity: one Day 0 row per strict stay, and no out_of_cohort at admission.
stopifnot(sum(landmark_aug$day_n == 0L) == nrow(strict))
stopifnot(!any(landmark_aug$day_n == 0L &
               landmark_aug$state_3 == "out_of_cohort"))


# ---- 2. Figure 2 — Day 0-14 state occupancy (3-state), 2×2 panel ----


# section: figure-4

# ---------------------------------------------------------------------------
# What this step does: stacked-area chart of state occupancy per day,
# faceted by primary binary stratum.
# Why: SAP Section 11 specifies this as Figure 2 for the manuscript main set.
# Within each panel: x-axis = Day 0-14 (Day 0 = ICU-admission baseline),
# y-axis = proportion of cohort, fill = state.
# ---------------------------------------------------------------------------
state_levels_3 <- c("favorable_in_hospital",
                    "unfavorable_in_hospital",
                    "out_of_cohort")

# Reader-friendly facet-strip labels (raw stratum value -> displayed label),
# shared by Figure 2 (3-state) and eFigure 2 (6-state) so the two stay in sync.
strip_labels <- list(
  race = c("White" = "White", "non-White" = "Non-White"),
  sex  = c("M" = "Male", "F" = "Female"),
  age  = c("<75" = "Age <75 years", "≥75" = "Age ≥75 years"),
  lang = c("English preferred"     = "English-preferred",
           "Non-English preferred" = "Non-English-preferred")
)

# level_labels: optional named character vector mapping raw stratum values
# (e.g. "M", "<75") to reader-friendly facet-strip labels (e.g. "Male",
# "Age <75 years"). Unmapped values are shown unchanged. Why a labeller (not
# fct_recode): it only renames the displayed strip text and leaves the
# underlying factor levels — and therefore the panel stacking order — intact.
build_panel <- function(df, stratum_var, exclude_unknown_var = NULL,
                        level_labels = NULL) {
  d <- df
  if (!is.null(exclude_unknown_var)) {
    d <- d |> dplyr::filter(!.data[[exclude_unknown_var]])
  }
  d <- d |>
    dplyr::filter(!is.na(.data[[stratum_var]])) |>
    dplyr::mutate(stratum_level = forcats::fct_drop(factor(.data[[stratum_var]]))) |>
    dplyr::count(stratum_level, day_n, state_3) |>
    # Fill in zero counts for (stratum, day, state) combinations that had no
    # patients. Why: dplyr::count() drops empty combinations, so geom_area()
    # would skip those points and draw a visual gap through the stacked
    # polygon. nesting(stratum_level, day_n) keeps the actually observed
    # (stratum, day) pairs and only completes the state dimension.
    tidyr::complete(tidyr::nesting(stratum_level, day_n),
                    state_3 = state_levels_3,
                    fill = list(n = 0)) |>
    dplyr::group_by(stratum_level, day_n) |>
    dplyr::mutate(prop = n / sum(n)) |>
    dplyr::ungroup() |>
    dplyr::mutate(state_3 = factor(state_3, levels = state_levels_3))

  ggplot(d, aes(x = day_n, y = prop, fill = state_3)) +
    # color = NA: no polygon outline. Why: a white outline (color = "white")
    # visibly overpaints the fill on steep slopes (e.g., the Sex=F panel where
    # alive_gcs_13_15 drops from ~58% on Day 1 to ~34% on Day 2), creating a
    # white band that reads as an unfilled region.
    geom_area(alpha = 0.85, color = NA) +
    facet_wrap(~ stratum_level, ncol = 1,
               labeller = if (is.null(level_labels)) ggplot2::label_value
                          else ggplot2::labeller(stratum_level = level_labels)) +
    scale_fill_manual(values = palette_states_3,
      labels = c("Favorable (alive + GCS 13-15)",
                 "Unfavorable in hospital (alive + GCS <13, or no record)",
                 "Out of cohort (dead / discharged alive)")) +
    # oob = scales::squish: clamp out-of-range values to [0, 1] instead of
    # dropping them. Why: per-(stratum, day) proportions sum to ~1.0 + 1e-9
    # from floating-point rounding, so the topmost stacked layer's ymax can
    # exceed 1.0 by ~1e-9. Without oob_squish, scale limits drop that row
    # entirely, leaving a hole at the top of the stack (e.g., Sex=F Day 1
    # alive_gcs_13_15 went missing because total prop = 1.000000001).
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       limits = c(0, 1),
                       oob = scales::squish) +
    # breaks include 0 so the ICU-admission baseline (Day 0) is labelled.
    scale_x_continuous(breaks = c(0, 1, 3, 7, 14)) +
    labs(x = "ICU day (0 = ICU admission)", y = "Proportion of cohort",
         fill = "State") +
    theme_gcs2() +
    # Legend placed inside each panel, bottom-right corner, to avoid a
    # separate legend row that crowds the plot area.
    theme(
      legend.position      = c(0.90, 0.01),
      legend.justification = c(1, 0),
      legend.direction     = "vertical",
      legend.background    = element_blank(),
      legend.text          = element_text(size = 8),
      legend.title         = element_text(size = 9, face = "bold"),
      legend.key.size      = unit(0.7, "lines"),
      legend.margin        = margin(4, 4, 4, 4)
    )
}

panel_race <- build_panel(landmark_aug, "race_binary_white_vs_other",
                           exclude_unknown_var = "race_unknown",
                           level_labels = strip_labels$race) +
              ggtitle("Race (White vs non-White)")
panel_sex  <- build_panel(landmark_aug, "sex",
                           level_labels = strip_labels$sex) +
              ggtitle("Sex (Male vs Female)")
panel_age  <- build_panel(landmark_aug, "age_binary_ge75",
                           level_labels = strip_labels$age) +
              ggtitle("Age (≥75 vs <75)")
panel_lang <- build_panel(landmark_aug, "lep_proxy",
                           exclude_unknown_var = "language_unknown",
                           level_labels = strip_labels$lang) +
              ggtitle("Preferred language (Non-English vs English)")

# Day 0-14 state occupancy = Figure 2 in the manuscript (Descriptive ->
# Inference renumber, 2026-06). Formerly figure_4.
figure_2 <- cowplot::plot_grid(panel_sex, panel_age, panel_race, panel_lang,
                                ncol = 2, labels = "AUTO", label_size = 12)
save_analysis_figure(figure_2, "figure_2", width = 12, height = 10)
figure_2


# ---- 3. eFigure 2 — Day 0-14 state occupancy (6-state full version) ----


# section: efigure-8

# What this step does: full 6-state version of Figure 2 for the supplement.
# Why: SAP eFigure 2 keeps the granular state breakdown; we further split
# discharged_alive by ICU-discharge GCS so reviewers can see whether the
# "out of cohort" fraction left the ICU with favorable (GCS 13-15) or
# unfavorable (GCS 3-12) neurologic status.
state_levels_6 <- c("alive_gcs_13_15",
                    "discharged_alive_gcs_13_15",
                    "alive_gcs_3_12",
                    "discharged_alive_gcs_3_12",
                    "dead",
                    "no_record")

build_panel_6 <- function(df, stratum_var, exclude_unknown_var = NULL,
                          level_labels = NULL) {
  d <- df
  if (!is.null(exclude_unknown_var)) {
    d <- d |> dplyr::filter(!.data[[exclude_unknown_var]])
  }
  d <- d |>
    dplyr::filter(!is.na(.data[[stratum_var]])) |>
    dplyr::mutate(stratum_level = forcats::fct_drop(factor(.data[[stratum_var]]))) |>
    dplyr::count(stratum_level, day_n, neurologic_state_6) |>
    # Fill in zero counts for (stratum, day, state) combinations that had no
    # patients. Why: dplyr::count() drops empty combinations, so geom_area()
    # would skip those points and create the visible white gaps in the
    # alive_gcs_13_15 ribbon. nesting(stratum_level, day_n) keeps observed
    # (stratum, day) pairs and only completes the state dimension.
    tidyr::complete(tidyr::nesting(stratum_level, day_n),
                    neurologic_state_6 = state_levels_6,
                    fill = list(n = 0)) |>
    dplyr::group_by(stratum_level, day_n) |>
    dplyr::mutate(prop = n / sum(n)) |>
    dplyr::ungroup() |>
    dplyr::mutate(state = factor(neurologic_state_6, levels = state_levels_6))

  ggplot(d, aes(x = day_n, y = prop, fill = state)) +
    # color = NA: no polygon outline. Why: a white outline (color = "white")
    # visibly overpaints the fill on steep slopes (e.g., the Sex=F panel where
    # alive_gcs_13_15 drops from ~58% on Day 1 to ~34% on Day 2), creating a
    # white band that reads as an unfilled region.
    geom_area(alpha = 0.85, color = NA) +
    facet_wrap(~ stratum_level, ncol = 1,
               labeller = if (is.null(level_labels)) ggplot2::label_value
                          else ggplot2::labeller(stratum_level = level_labels)) +
    scale_fill_manual(values = palette_states_6) +
    # oob = scales::squish: clamp out-of-range values to [0, 1] instead of
    # dropping them. Why: per-(stratum, day) proportions sum to ~1.0 + 1e-9
    # from floating-point rounding, so the topmost stacked layer's ymax can
    # exceed 1.0 by ~1e-9. Without oob_squish, scale limits drop that row
    # entirely, leaving a hole at the top of the stack (e.g., Sex=F Day 1
    # alive_gcs_13_15 went missing because total prop = 1.000000001).
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       limits = c(0, 1),
                       oob = scales::squish) +
    # breaks include 0 so the ICU-admission baseline (Day 0) is labelled.
    scale_x_continuous(breaks = c(0, 1, 3, 7, 14)) +
    labs(x = "ICU day (0 = ICU admission)", y = "Proportion of cohort",
         fill = "State") +
    theme_gcs2() +
    theme(legend.position = "bottom")
}

efig2 <- cowplot::plot_grid(
  build_panel_6(landmark_aug, "sex",
                level_labels = strip_labels$sex) + ggtitle("Sex"),
  build_panel_6(landmark_aug, "age_binary_ge75",
                level_labels = strip_labels$age) + ggtitle("Age"),
  build_panel_6(landmark_aug, "race_binary_white_vs_other", "race_unknown",
                level_labels = strip_labels$race) + ggtitle("Race"),
  build_panel_6(landmark_aug, "lep_proxy", "language_unknown",
                level_labels = strip_labels$lang) + ggtitle("Preferred language"),
  ncol = 2, labels = "AUTO", label_size = 12
)
save_analysis_figure(efig2, "efigure_2", width = 12, height = 10)
efig2


# ---- 4. Transition heatmap (3-bin), overall — DROPPED (build only, not saved) ----


# section: efigure-1a

# What this step does: 3-bin aggregated heatmap of Initial GCS by ICU
# discharge state, including ICU death as its own column. Survivors with
# missing discharge GCS are excluded from this transition heatmap and are
# reported in the outcome missingness sensitivity.
# Why: A quick visual of how the cohort's neurologic state evolved during the
# ICU stay. 3-bin (severe/moderate/mild) aggregation matches the Teasdale-
# Jennett clinical convention.
gcs_to_bin <- function(g) {
  dplyr::case_when(
    g <= 8           ~ "Severe (3-8)",
    g >= 9  & g <= 12 ~ "Moderate (9-12)",
    g >= 13          ~ "Mild (13-15)",
    TRUE             ~ NA_character_
  )
}

heatmap_data <- strict |>
  dplyr::filter(icu_expire_flag | !is.na(gcs_icu_discharge_total)) |>
  dplyr::transmute(
    initial_bin   = factor(gcs_to_bin(initial_gcs_total),
                            levels = c("Severe (3-8)","Moderate (9-12)","Mild (13-15)")),
    discharge_bin = factor(
      ifelse(icu_expire_flag, "Death", gcs_to_bin(gcs_icu_discharge_total)),
      levels = c("Death", "Severe (3-8)","Moderate (9-12)","Mild (13-15)")
    )
  ) |>
  dplyr::count(initial_bin, discharge_bin) |>
  dplyr::group_by(initial_bin) |>
  dplyr::mutate(row_prop = n / sum(n)) |>
  dplyr::ungroup()

efig1a <- ggplot(heatmap_data,
                  aes(x = discharge_bin, y = initial_bin,
                      fill = row_prop)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%d\n(%s)", n,
                                  scales::percent(row_prop, accuracy = 0.1))),
             size = 3.5, color = "black") +
  scale_fill_gradient(low = "#EBF4FC", high = "#0072B5",
                      labels = scales::percent_format(accuracy = 1)) +
  labs(x = "ICU discharge state",
       y = "Initial GCS (3-bin)",
       fill = "Row %",
       title = "Initial -> ICU-discharge GCS transition (3-bin aggregated)") +
  theme_gcs2()
# DROPPED (2026-06 renumber): overall (non-stratified) transition figures are
# not manuscript display items; only the by-stratum eFigure 1A/1B are saved.
# save_analysis_figure(efig1a, "efigure_1a", width = 7, height = 5)
efig1a


# ---- 5. Transition Sankey (3-bin), overall — DROPPED (build only, not saved) ----


# section: efigure-1b

# What this step does: render the same 3-bin Initial -> ICU-discharge
# transition as an alluvial (Sankey-style) flow diagram using ggalluvial.
# Why a Sankey complement: the heatmap in eFigure 1A makes row-percent
# comparisons easy but hides the *absolute volume* of each transition. A
# Sankey encodes count via flow thickness, so reviewers can see at a glance
# that, e.g., the Mild->Mild ribbon dominates the cohort while Severe->Death
# is a non-trivial flow. Same underlying counts, two complementary views.
#
# Statistical note: this is a descriptive visualization only (SAP Section
# 11). No inference, no smoothing. The flow widths are raw stay counts.

# Reuse heatmap_data (initial_bin x discharge_bin x n) built above. Drop
# the row-prop column; ggalluvial computes stratum totals from `n`.
#
# Why re-cast both axes to a *shared* factor with all 4 levels in the
# desired bottom-to-top order: ggalluvial's axis1/axis2 short form
# internally calls to_lodes_form(), which unions both axes' stratum values
# into a single column. During that union, per-axis factor levels are not
# preserved and ggalluvial falls back to alphabetical sort, so "Death"
# (alphabetically first) ends up at the top of the right-axis stack
# regardless of the original factor order. Casting both columns to the
# same factor with levels c("Death", "Severe", "Moderate", "Mild") fixes
# the order through to_lodes_form: with reverse = FALSE on the layers
# below, the last level (Mild) is rendered at the TOP and the first level
# (Death) at the bottom, matching the clinically natural reading order
# (best -> worst, top -> bottom).
common_levels <- c("Death",
                   "Severe (3-8)", "Moderate (9-12)", "Mild (13-15)")
sankey_data <- heatmap_data |>
  dplyr::select(initial_bin, discharge_bin, n) |>
  dplyr::mutate(
    initial_bin   = factor(as.character(initial_bin),   levels = common_levels),
    discharge_bin = factor(as.character(discharge_bin), levels = common_levels)
  )

# Palette: align with severity semantics in palette_states_5 (#009E73
# favorable green, #E69F00 unfavorable amber, #D55E00 severe orange).
# palette_states_5 itself maps "dead" to the same orange as Severe; here
# we override with dark grey so the Death stratum box on the right axis
# reads as visually distinct from the Severe band. Single shared palette
# for both alluvium ribbons (colored by initial_bin) and stratum boxes
# (colored by their own stratum value via after_stat below). Matches the
# eFigure 1D convention so 1B and 1D feel like a family.
palette_band <- palette_band   # from theme_gcs2.R: NEJM red/amber/green + near-black

efig1b <- ggplot(sankey_data,
                 aes(axis1 = initial_bin, axis2 = discharge_bin,
                     y = n)) +
  # geom_alluvium: the curved ribbons connecting strata. alpha < 1 so
  # overlapping ribbons remain distinguishable when many flows cross.
  # reverse = FALSE: stack strata so the *last* factor level (Mild) sits at
  # the TOP and the *first* (Death) sits at the bottom. Combined with the
  # shared `common_levels` cast above (Death -> Severe -> Moderate -> Mild),
  # this yields top-to-bottom order Mild, Moderate, Severe, Death -- the
  # clinically natural "best on top, worst at bottom" reading order.
  ggalluvial::geom_alluvium(aes(fill = initial_bin),
                            alpha = 0.75, width = 1/3,
                            knot.pos = 0.4,
                            reverse = FALSE) +
  # Color the stratum boxes by their own band (after_stat(stratum) carries
  # the stratum's factor value, which IS the band in the 3-bin form).
  # alpha = 1 makes the boxes fully opaque so they MASK the alluvium
  # ribbons that would otherwise bleed through the box face -- the ribbon
  # flow then visually "enters" and "exits" cleanly at the box edges.
  ggalluvial::geom_stratum(aes(fill = after_stat(stratum)),
                            alpha = 1, width = 1/3,
                            color = "grey40", linewidth = 0.4,
                            reverse = FALSE) +
  # Horizontal "value (N=##)" labels (matches eFigure 1D style). Per-
  # stratum text color: white for the Death box (dark grey background)
  # and dark grey for all other (light-coloured) boxes; scale_color_
  # identity below interprets the literal colour strings.
  geom_text(stat = ggalluvial::StatStratum,
            aes(label = sprintf("%s  (N=%d)",
                                 after_stat(stratum), after_stat(count)),
                color = ifelse(after_stat(stratum) == "Death",
                                "white", "grey10")),
            size = 3.2,
            reverse = FALSE) +
  scale_color_identity() +
  scale_x_discrete(limits = c("Initial GCS (3-bin)",
                              "ICU discharge state"),
                   expand = c(0.18, 0.18)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.04))) +
  # Single fill scale shared by ribbons (initial_bin) and boxes
  # (after_stat(stratum)). drop = FALSE forces the Death color into the
  # legend even though no ribbon originates at Death; breaks reorders the
  # legend best-to-worst for clinical reading.
  scale_fill_manual(values = palette_band,
                    breaks = c("Mild (13-15)", "Moderate (9-12)",
                                "Severe (3-8)", "Death"),
                    drop = FALSE) +
  labs(x = NULL, y = "Number of ICU stays",
       fill = "Severity band") +
  theme_gcs2() +
  theme(panel.grid.major.x = element_blank(),
        legend.position = "right")
# Overall (non-stratified) 3-bin transition Sankey = eFigure 1A in the
# manuscript (2026-06 re-add: the overall panel is shown before the matching
# by-stratum Sankey, eFigure 1B).
save_analysis_figure(efig1b, "efigure_1a", width = 8, height = 5)
efig1b


# ---- 6. Transition heatmap (full resolution), overall — DROPPED (build only) ----


# section: efigure-1c

# What this step does: full-resolution heatmap of Initial GCS by ICU
# discharge state using Death plus integer GCS values 3-15.
# Why: The 3-bin view in eFigure 1A trades resolution for legibility; eFigure
# 1C is the granular companion for reviewers who want to inspect the joint
# distribution at the unit-GCS level.
heatmap_full <- strict |>
  dplyr::filter(icu_expire_flag | !is.na(gcs_icu_discharge_total)) |>
  dplyr::mutate(
    discharge_state = ifelse(
      icu_expire_flag,
      "Death",
      as.character(as.integer(gcs_icu_discharge_total))
    ),
    discharge_state = factor(discharge_state, levels = c("Death", as.character(3:15)))
  ) |>
  dplyr::count(initial_gcs_total, discharge_state) |>
  dplyr::group_by(initial_gcs_total) |>
  dplyr::mutate(row_prop = n / sum(n)) |>
  dplyr::ungroup()

efig1c <- ggplot(heatmap_full,
                  aes(x = discharge_state,
                      y = initial_gcs_total,
                      fill = row_prop)) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_gradient(low = "#EBF4FC", high = "#0072B5",
                      limits = c(0, 1), na.value = "grey95",
                      labels = scales::percent_format(accuracy = 1)) +
  scale_y_continuous(breaks = 3:15) +
  labs(x = "ICU discharge state",
       y = "Initial GCS total",
       fill = "Row %") +
  theme_gcs2()
# Overall (non-stratified) full-resolution transition heatmap = eFigure 1C in
# the manuscript (2026-06 re-add: the overall panel is shown before the matching
# by-stratum heatmap, eFigure 1D).
save_analysis_figure(efig1c, "efigure_1c", width = 7, height = 6)
efig1c


# ---- 6b. Transition Sankey (full resolution), overall — DROPPED (build only) ----


# section: efigure-1d

# What this step does: render the same full-resolution (Death + GCS 3-15)
# Initial -> ICU-discharge transition as an alluvial (Sankey) flow diagram.
# Companion to eFigure 1C (heatmap, full resolution) and eFigure 1B (Sankey,
# 3-bin aggregated). Same underlying counts as eFigure 1C; flow widths
# encode absolute volume rather than row %.
#
# Why a full-resolution Sankey: at the unit-GCS grid the heatmap in eFigure
# 1C is visually sparse, with many near-empty cells that pull the eye away
# from the dominant transitions. A Sankey collapses that sparsity into ribbon
# thickness, so reviewers immediately see (i) the bulk of the cohort enters
# mild and exits mild, (ii) Severe-band admissions spread broadly across
# Death and the full GCS range, and (iii) mortality flow concentrates at the
# bottom of the initial-axis severity range.
#
# Visual design choices:
#   - Strata remain at unit-GCS resolution (3, 4, ..., 15) so the same
#     granularity as eFigure 1C is preserved.
#   - Ribbons are colored by the 3-band severity (Severe/Moderate/Mild) of
#     the *initial* GCS for visual coherence with eFigure 1B and so the 13
#     ribbons group into 3 clinically intuitive bands.
#
# Statistical note: descriptive visualization only (SAP Section 11). Flow
# widths are raw stay counts; no smoothing or inference.

# Build the alluvial in *lodes* form (one row per alluvium-per-axis) rather
# than the simpler axis1/axis2 shortcut. Why: with axis1/axis2 form, when
# the two axes have non-identical factor levels (here, "Death" exists only
# on the discharge axis), ggalluvial's per-axis stratum ordering can get
# inverted -- Death ends up at the TOP of the discharge axis instead of the
# BOTTOM. In lodes form both axes share a single combined stratum factor,
# so the explicit level order ("Death" first -> stacks at the BOTTOM with
# reverse = FALSE; "15" last -> stacks at the TOP) is honored on both axes.
sankey_lodes <- heatmap_full |>
  dplyr::mutate(
    alluvium_id = dplyr::row_number(),
    # Initial-side severity band: used to color the alluvium ribbons so a
    # reader can track where each starting severity ended up. Factor
    # carries 4 levels (including "Death") even though Death never appears
    # on the initial axis, so it can share the SAME fill scale as the
    # stratum-band aesthetic below.
    initial_band = factor(
      dplyr::case_when(
        initial_gcs_total >= 13 ~ "Mild (13-15)",
        initial_gcs_total >= 9  ~ "Moderate (9-12)",
        TRUE                    ~ "Severe (3-8)"
      ),
      levels = c("Severe (3-8)", "Moderate (9-12)", "Mild (13-15)", "Death")
    ),
    initial_lbl   = as.character(initial_gcs_total),
    discharge_lbl = as.character(discharge_state)
  ) |>
  tidyr::pivot_longer(
    cols = c(initial_lbl, discharge_lbl),
    names_to = "axis",
    values_to = "stratum"
  ) |>
  dplyr::mutate(
    axis = factor(axis,
                  levels = c("initial_lbl", "discharge_lbl"),
                  labels = c("Initial GCS total", "ICU discharge state")),
    # Single shared stratum factor with explicit level order. "Death" is
    # the FIRST level so it sits at the BOTTOM of the discharge axis
    # (clinically natural "worst outcome at the bottom"); GCS 3..15
    # ascending so GCS 15 is the LAST level and sits at the TOP. Same
    # convention as eFigure 1B (reverse = FALSE -> last factor level at
    # the top).
    stratum = factor(stratum,
                     levels = c("Death", as.character(3:15))),
    # Per-row severity band of the *current stratum*, used to fill the
    # stratum boxes so each box on the left/right rail is colored by the
    # severity range it covers (Mild = green, Moderate = amber, Severe =
    # orange, Death = dark grey). All rows that share a stratum value get
    # the same stratum_band, so StatStratum can aggregate without
    # producing NA fills.
    stratum_band = factor(
      dplyr::case_when(
        stratum == "Death"                       ~ "Death",
        as.integer(as.character(stratum)) >= 13  ~ "Mild (13-15)",
        as.integer(as.character(stratum)) >= 9   ~ "Moderate (9-12)",
        TRUE                                     ~ "Severe (3-8)"
      ),
      levels = c("Severe (3-8)", "Moderate (9-12)", "Mild (13-15)", "Death")
    )
  )

# Shared palette for alluvium ribbons AND stratum boxes. Reuses the
# eFigure 1B / palette_states_5 hues for clinical consistency (green =
# favorable, amber = moderate, orange = severe). Note that
# palette_states_5 itself maps "dead" to the same orange (#D55E00) as
# Severe; we override here with dark grey so Death is visually distinct
# from the Severe-band boxes/ribbons on the discharge axis.
palette_band <- palette_band   # from theme_gcs2.R: NEJM red/amber/green + near-black

efig1d <- ggplot(sankey_lodes,
                 aes(x = axis, stratum = stratum,
                     alluvium = alluvium_id,
                     y = n)) +
  # alpha < 1 so overlapping ribbons remain distinguishable (up to 13x14 =
  # 182 possible flows at full resolution). fill is mapped LOCALLY here
  # (not in the global aes() above) so that geom_stratum -- which aggregates
  # across alluvia -- doesn't inherit the aesthetic and produce a spurious
  # "NA" legend entry for the discharge-axis strata (e.g., "Death") whose
  # rows contain heterogeneous initial_band values.
  ggalluvial::geom_alluvium(aes(fill = initial_band),
                            alpha = 0.7, width = 1/5,
                            knot.pos = 0.4,
                            reverse = FALSE) +
  # Color the stratum boxes by their own severity band. alpha = 1 (fully
  # opaque) so the boxes MASK any alluvium ribbons that would otherwise
  # bleed through them -- the colored rail on each side is then a clean
  # solid block, and the ribbon flow visually "enters" and "exits" the
  # box edges instead of overlapping the box face.
  ggalluvial::geom_stratum(aes(fill = stratum_band),
                            alpha = 1, width = 1/5,
                            color = "grey40", linewidth = 0.3,
                            reverse = FALSE) +
  # Horizontal "value (N=##)" labels: keeping value and N on a single line
  # uses the stratum's horizontal space (which is bounded by the stratum
  # width, but text overflow is acceptable) instead of the scarce vertical
  # space inside thin small-N strata. Tiny strata (N < 10) are still
  # hidden because even a one-line label exceeds their stratum height.
  # Text color is mapped per-stratum so the Death box (dark grey at alpha
  # = 1) gets white text instead of the default dark grey -- without this,
  # the "Death (N=##)" label would be unreadable against its own box.
  geom_text(stat = ggalluvial::StatStratum,
            aes(label = dplyr::case_when(
                  after_stat(count) >= 10 ~
                    sprintf("%s  (N=%d)",
                             after_stat(stratum), after_stat(count)),
                  TRUE                    ~ ""
                ),
                color = ifelse(after_stat(stratum) == "Death",
                                "white", "grey10")),
            size = 2.6,
            reverse = FALSE) +
  scale_color_identity() +
  scale_x_discrete(expand = c(0.10, 0.10)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.04))) +
  # Single fill scale shared by ribbons (initial_band) and boxes
  # (stratum_band). drop = FALSE forces all 4 levels into the legend even
  # though "Death" never appears on the initial-band side; breaks reorders
  # the legend best-to-worst for clinical reading.
  scale_fill_manual(values = palette_band,
                    breaks = c("Mild (13-15)", "Moderate (9-12)",
                                "Severe (3-8)", "Death"),
                    drop = FALSE) +
  labs(x = NULL, y = "Number of ICU stays",
       fill = "Severity band",
       title = "Initial -> ICU-discharge GCS transition (Sankey, full resolution)") +
  theme_gcs2() +
  theme(panel.grid.major.x = element_blank(),
        legend.position = "right")
# DROPPED (2026-06 renumber): overall transition figure; not saved.
# save_analysis_figure(efig1d, "efigure_1d", width = 10, height = 11)
efig1d


# ---- 6c. Transition displays by stratum — SAVED: eFigure 1B (3-bin Sankey, by stratum) + eFigure 1D (full-res heatmap, by stratum) ----


# section: efigure-1-strata-helpers

# What this step does: build stratified companions to eFigure 1A-D. The
# original eFigure 1A-D remain the overall-cohort displays; these additional
# artifacts repeat the same transition visualizations across the four primary
# binary stratification axes (race / sex / age / language).
# Statistical note: descriptive visualization only. Row percentages in the
# heatmaps are computed within each stratum_level x initial-GCS row. Sankey
# flow widths use raw counts within each stratum facet.
transition_frame <- strict |>
  dplyr::filter(icu_expire_flag | !is.na(gcs_icu_discharge_total))

strata_specs <- list(
  list(var = "sex", exclude = NULL,
       title = "Sex (Male vs Female)"),
  list(var = "age_binary_ge75", exclude = NULL,
       title = "Age (≥75 vs <75)"),
  list(var = "race_binary_white_vs_other", exclude = "race_unknown",
       title = "Race (White vs non-White)"),
  list(var = "lep_proxy", exclude = "language_unknown",
       title = "Preferred language")
)

bin_levels <- c("Severe (3-8)", "Moderate (9-12)", "Mild (13-15)")
common_levels <- c("Death", bin_levels)
full_levels <- c("Death", as.character(3:15))

prepare_transition_stratum <- function(stratum_var, exclude_unknown_var = NULL) {
  d <- transition_frame
  if (!is.null(exclude_unknown_var)) {
    d <- d |> dplyr::filter(!.data[[exclude_unknown_var]])
  }
  d <- d |>
    dplyr::filter(!is.na(.data[[stratum_var]])) |>
    dplyr::mutate(
      stratum_level = forcats::fct_drop(factor(.data[[stratum_var]]))
    ) |>
    dplyr::add_count(stratum_level, name = "stratum_n")

  facet_levels <- d |>
    dplyr::distinct(stratum_level, stratum_n) |>
    dplyr::arrange(stratum_level) |>
    dplyr::mutate(stratum_facet = sprintf("%s (N=%d)",
                                          stratum_level, stratum_n)) |>
    dplyr::pull(stratum_facet)

  d |>
    dplyr::mutate(
      stratum_facet = factor(sprintf("%s (N=%d)",
                                     stratum_level, stratum_n),
                             levels = facet_levels)
    )
}

build_strat_heatmap_3 <- function(stratum_var, exclude_unknown_var, title) {
  d <- prepare_transition_stratum(stratum_var, exclude_unknown_var) |>
    dplyr::transmute(
      stratum_facet,
      initial_bin = factor(gcs_to_bin(initial_gcs_total),
                           levels = bin_levels),
      discharge_bin = factor(
        ifelse(icu_expire_flag, "Death", gcs_to_bin(gcs_icu_discharge_total)),
        levels = common_levels
      )
    ) |>
    dplyr::count(stratum_facet, initial_bin, discharge_bin) |>
    tidyr::complete(stratum_facet,
                    initial_bin = factor(bin_levels, levels = bin_levels),
                    discharge_bin = factor(common_levels,
                                           levels = common_levels),
                    fill = list(n = 0)) |>
    dplyr::group_by(stratum_facet, initial_bin) |>
    dplyr::mutate(
      row_total = sum(n),
      row_prop = dplyr::if_else(row_total > 0, n / row_total, NA_real_),
      cell_label = dplyr::if_else(
        row_total > 0,
        sprintf("%d\n(%s)", n, scales::percent(row_prop, accuracy = 1)),
        ""
      )
    ) |>
    dplyr::ungroup()

  ggplot(d, aes(x = discharge_bin, y = initial_bin, fill = row_prop)) +
    geom_tile(color = "white", linewidth = 0.45) +
    geom_text(aes(label = cell_label), size = 3.2, color = "black") +
    facet_wrap(~ stratum_facet, ncol = 1) +
    scale_fill_gradient(low = "#EBF4FC", high = "#0072B5",
                        limits = c(0, 1), na.value = "grey95",
                        labels = scales::percent_format(accuracy = 1)) +
    labs(x = "ICU discharge state",
         y = "Initial GCS (3-bin)",
         fill = "Row %",
         title = title) +
    theme_gcs2() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1),
          plot.title = element_text(size = 10))
}

build_strat_heatmap_full <- function(stratum_var, exclude_unknown_var, title) {
  d <- prepare_transition_stratum(stratum_var, exclude_unknown_var) |>
    dplyr::mutate(
      discharge_state = ifelse(
        icu_expire_flag,
        "Death",
        as.character(as.integer(gcs_icu_discharge_total))
      ),
      discharge_state = factor(discharge_state, levels = full_levels)
    ) |>
    dplyr::count(stratum_facet, initial_gcs_total, discharge_state) |>
    tidyr::complete(stratum_facet,
                    initial_gcs_total = 3:15,
                    discharge_state = factor(full_levels,
                                             levels = full_levels),
                    fill = list(n = 0)) |>
    dplyr::group_by(stratum_facet, initial_gcs_total) |>
    dplyr::mutate(
      row_total = sum(n),
      row_prop = dplyr::if_else(row_total > 0, n / row_total, NA_real_)
    ) |>
    dplyr::ungroup()

  ggplot(d, aes(x = discharge_state, y = initial_gcs_total,
                fill = row_prop)) +
    geom_tile(color = "white", linewidth = 0.2) +
    facet_wrap(~ stratum_facet, ncol = 1) +
    scale_fill_gradient(low = "#EBF4FC", high = "#0072B5",
                        limits = c(0, 1), na.value = "grey95",
                        labels = scales::percent_format(accuracy = 1)) +
    scale_y_continuous(breaks = 3:15) +
    labs(x = "ICU discharge state",
         y = "Initial GCS total",
         fill = "Row %",
         title = title) +
    theme_gcs2() +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 6),
          axis.text.y = element_text(size = 7),
          plot.title = element_text(size = 10))
}

build_strat_sankey_3 <- function(stratum_var, exclude_unknown_var, title) {
  d <- prepare_transition_stratum(stratum_var, exclude_unknown_var) |>
    dplyr::transmute(
      stratum_facet,
      initial_bin = factor(gcs_to_bin(initial_gcs_total),
                           levels = common_levels),
      discharge_bin = factor(
        ifelse(icu_expire_flag, "Death", gcs_to_bin(gcs_icu_discharge_total)),
        levels = common_levels
      )
    ) |>
    dplyr::count(stratum_facet, initial_bin, discharge_bin) |>
    dplyr::mutate(
      alluvium_id = paste(stratum_facet, dplyr::row_number(), sep = "_"),
      initial_band = factor(as.character(initial_bin),
                            levels = common_levels),
      initial_lbl = as.character(initial_bin),
      discharge_lbl = as.character(discharge_bin)
    ) |>
    tidyr::pivot_longer(cols = c(initial_lbl, discharge_lbl),
                        names_to = "axis", values_to = "stratum") |>
    dplyr::mutate(
      axis = factor(axis,
                    levels = c("initial_lbl", "discharge_lbl"),
                    labels = c("Initial GCS (3-bin)",
                               "ICU discharge state")),
      stratum = factor(stratum, levels = common_levels),
      stratum_band = factor(as.character(stratum),
                            levels = c(bin_levels, "Death"))
    )

  ggplot(d, aes(x = axis, stratum = stratum,
                alluvium = alluvium_id, y = n)) +
    ggalluvial::geom_alluvium(aes(fill = initial_band),
                              alpha = 0.70, width = 1/5,
                              knot.pos = 0.4, reverse = FALSE) +
    ggalluvial::geom_stratum(aes(fill = stratum_band),
                             alpha = 1, width = 1/5,
                             color = "grey40", linewidth = 0.3,
                             reverse = FALSE) +
    geom_text(stat = ggalluvial::StatStratum,
              aes(label = ifelse(
                    after_stat(count) > 0,
                    sprintf("%s  (N=%d)",
                            after_stat(stratum), after_stat(count)),
                    ""
                  ),
                  color = ifelse(after_stat(stratum) == "Death",
                                  "white", "grey10")),
              size = 2.05,
              reverse = FALSE) +
    facet_wrap(~ stratum_facet, ncol = 1, scales = "free_y") +
    scale_color_identity() +
    scale_x_discrete(expand = c(0.08, 0.08)) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.04))) +
    scale_fill_manual(values = palette_band,
                      breaks = c("Mild (13-15)", "Moderate (9-12)",
                                  "Severe (3-8)", "Death"),
                      drop = FALSE) +
    labs(x = NULL, y = "Number of ICU stays",
         fill = "Severity band",
         title = title) +
    theme_gcs2() +
    theme(panel.grid.major.x = element_blank(),
          plot.title = element_text(size = 10))
}

build_strat_sankey_full <- function(stratum_var, exclude_unknown_var, title) {
  d <- prepare_transition_stratum(stratum_var, exclude_unknown_var) |>
    dplyr::mutate(
      discharge_state = ifelse(
        icu_expire_flag,
        "Death",
        as.character(as.integer(gcs_icu_discharge_total))
      ),
      discharge_state = factor(discharge_state, levels = full_levels)
    ) |>
    dplyr::count(stratum_facet, initial_gcs_total, discharge_state) |>
    dplyr::mutate(
      alluvium_id = paste(stratum_facet, dplyr::row_number(), sep = "_"),
      initial_band = factor(
        dplyr::case_when(
          initial_gcs_total >= 13 ~ "Mild (13-15)",
          initial_gcs_total >= 9  ~ "Moderate (9-12)",
          TRUE                    ~ "Severe (3-8)"
        ),
        levels = c(bin_levels, "Death")
      ),
      initial_lbl = as.character(initial_gcs_total),
      discharge_lbl = as.character(discharge_state)
    ) |>
    tidyr::pivot_longer(cols = c(initial_lbl, discharge_lbl),
                        names_to = "axis", values_to = "stratum") |>
    dplyr::mutate(
      axis = factor(axis,
                    levels = c("initial_lbl", "discharge_lbl"),
                    labels = c("Initial GCS total",
                               "ICU discharge state")),
      stratum = factor(stratum, levels = full_levels),
      stratum_band = factor(
        dplyr::case_when(
          stratum == "Death"                      ~ "Death",
          as.integer(as.character(stratum)) >= 13 ~ "Mild (13-15)",
          as.integer(as.character(stratum)) >= 9  ~ "Moderate (9-12)",
          TRUE                                    ~ "Severe (3-8)"
        ),
        levels = c(bin_levels, "Death")
      )
    )

  ggplot(d, aes(x = axis, stratum = stratum,
                alluvium = alluvium_id, y = n)) +
    ggalluvial::geom_alluvium(aes(fill = initial_band),
                              alpha = 0.65, width = 1/6,
                              knot.pos = 0.4, reverse = FALSE) +
    ggalluvial::geom_stratum(aes(fill = stratum_band),
                             alpha = 1, width = 1/6,
                             color = "grey40", linewidth = 0.25,
                             reverse = FALSE) +
    geom_text(stat = ggalluvial::StatStratum,
              aes(label = ifelse(
                    after_stat(prop) >= 0.03,
                    sprintf("%s  (N=%d)",
                            after_stat(stratum), after_stat(count)),
                    ""
                  ),
                  color = ifelse(after_stat(stratum) == "Death",
                                  "white", "grey10")),
              size = 1.75,
              reverse = FALSE) +
    facet_wrap(~ stratum_facet, ncol = 1, scales = "free_y") +
    scale_color_identity() +
    scale_x_discrete(expand = expansion(mult = c(0.10, 0.28))) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.04))) +
    coord_cartesian(clip = "off") +
    scale_fill_manual(values = palette_band,
                      breaks = c("Mild (13-15)", "Moderate (9-12)",
                                  "Severe (3-8)", "Death"),
                      drop = FALSE) +
    labs(x = NULL, y = "Number of ICU stays",
         fill = "Severity band",
         title = title) +
    theme_gcs2() +
    theme(panel.grid.major.x = element_blank(),
          plot.title = element_text(size = 10),
          plot.margin = margin(t = 5, r = 10, b = 5, l = 5))
}

combine_strata_panels <- function(panels, legend_position = "bottom") {
  legend <- cowplot::get_legend(
    panels[[1]] +
      theme(legend.position = legend_position,
            legend.background = element_rect(fill = "white", color = NA),
            legend.box.background = element_rect(fill = "white", color = NA),
            plot.background = element_rect(fill = "white", color = NA))
  )
  body <- cowplot::plot_grid(
    plotlist = purrr::map(
      panels,
      ~ .x + theme(legend.position = "none",
                   plot.background = element_rect(fill = "white",
                                                  color = NA))
    ),
    ncol = 2, labels = "AUTO", label_size = 12
  )
  combined <- cowplot::plot_grid(body, legend, ncol = 1,
                                 rel_heights = c(1, 0.12))
  cowplot::ggdraw(combined) +
    theme(plot.background = element_rect(fill = "white", color = NA))
}



# section: efigure-1a-strata

efig1a_strata_panels <- purrr::map(strata_specs, function(s) {
  build_strat_heatmap_3(s$var, s$exclude, s$title)
})
efig1a_strata <- combine_strata_panels(efig1a_strata_panels)
# DROPPED (2026-06 renumber): the 3-bin transition HEATMAP is superseded by the
# Sankey (new eFigure 1A) and full-resolution heatmap (new eFigure 1B); not saved.
# save_analysis_figure(efig1a_strata, "efigure_1a_strata",
#                      width = 12, height = 10)
efig1a_strata



# section: efigure-1b-strata

efig1b_strata_panels <- purrr::map(strata_specs, function(s) {
  build_strat_sankey_3(s$var, s$exclude, s$title)
})
efig1b_strata <- combine_strata_panels(efig1b_strata_panels)
# 3-bin transition SANKEY by stratum = eFigure 1B in the manuscript
# (2026-06: the overall 3-bin Sankey is eFigure 1A; this by-stratum panel is 1B).
save_analysis_figure(efig1b_strata, "efigure_1b",
                     width = 13, height = 11)
efig1b_strata



# section: efigure-1c-strata

efig1c_strata_panels <- purrr::map(strata_specs, function(s) {
  build_strat_heatmap_full(s$var, s$exclude, s$title)
})
efig1c_strata <- combine_strata_panels(efig1c_strata_panels)
# Full-resolution transition HEATMAP by stratum = eFigure 1D in the manuscript
# (2026-06: the overall full-resolution heatmap is eFigure 1C; this by-stratum
# panel is 1D).
save_analysis_figure(efig1c_strata, "efigure_1d",
                     width = 12, height = 12)
efig1c_strata



# section: efigure-1d-strata

efig1d_strata_panels <- purrr::map(strata_specs, function(s) {
  build_strat_sankey_full(s$var, s$exclude, s$title)
})
efig1d_strata <- combine_strata_panels(efig1d_strata_panels)
# DROPPED (2026-06 renumber): the full-resolution transition SANKEY is superseded
# by the full-resolution heatmap (new eFigure 1B); not saved.
# save_analysis_figure(efig1d_strata, "efigure_1d_strata",
#                      width = 16, height = 16)
efig1d_strata


# ---- 7. Self-check ----


# section: self-check

# Saved outputs after the 2026-06 renumber: figure_2 (state occupancy),
# efigure_2 (5-state), and the two by-stratum transition figures eFigure 1A
# (3-bin Sankey) and eFigure 1B (full-resolution heatmap). Overall transition
# figures and the 3-bin-heatmap / full-Sankey strata variants are no longer saved.
expected <- c(
  file.path(dirs$figures, "figure_2.pdf"),
  file.path(dirs$figures, "figure_2.png"),
  file.path(dirs$figures, "efigure_2.pdf"),
  file.path(dirs$figures, "efigure_1a.pdf"),
  file.path(dirs$figures, "efigure_1a.png"),
  file.path(dirs$figures, "efigure_1b.pdf"),
  file.path(dirs$figures, "efigure_1b.png")
)
chk <- data.frame(file = basename(expected),
                  exists = file.exists(expected),
                  size = file.info(expected)$size)
print(chk)
stopifnot(all(chk$exists), all(chk$size > 1000, na.rm = TRUE))
cat("Stage 3 self-check: PASS\n")
