# =============================================================================
# code/analysis/R/theme_gcs2.R
# Shared visual theme and palettes for Paper 1 analysis figures.
# All palettes use ggsci::pal_nejm("default") as the source color vocabulary
# so every figure in the paper draws from the same 8-color foundation.
#
# NEJM 8-color reference (pal_nejm "default"):
#   #BC3C29 red    #0072B5 blue   #E18727 amber  #20854E green
#   #7876B1 purple #6F99AD slate  #FFDC91 yellow #EE4C97 rose
# =============================================================================

theme_gcs2 <- function(base_size = 10, base_family = "sans") {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "grey88", linewidth = 0.25),
      axis.title = ggplot2::element_text(color = "grey15"),
      axis.text = ggplot2::element_text(color = "grey20"),
      plot.title = ggplot2::element_text(face = "bold", color = "grey10"),
      plot.caption = ggplot2::element_text(color = "grey35", hjust = 0),
      strip.text = ggplot2::element_text(face = "bold", color = "grey10"),
      legend.title = ggplot2::element_text(face = "bold"),
      legend.key.height = grid::unit(0.35, "cm")
    )
}

# ---------------------------------------------------------------------------
# Stratification axes (4 demographic contrasts)
# Assignment rule: each axis gets a unique color pair; adjacent panels in a
# 2x2 layout share no colors. Race and Language share deep blue on the
# diagonal only — semantically coherent (White ≈ English preferred).
# ---------------------------------------------------------------------------
palette_strata <- list(
  race = c("White"           = "#0072B5",   # NEJM blue
           "non-White"       = "#BC3C29",   # NEJM red
           "Black"           = "#BC3C29",
           "Hispanic"        = "#20854E",   # NEJM green
           "Asian"           = "#7876B1",   # NEJM purple
           "Other"           = "#E18727",   # NEJM amber
           "Unknown"         = "#ADB6B6",
           "Unknown-Missing" = "#ADB6B6"),
  sex = c("M"      = "#6F99AD",             # NEJM slate blue
          "F"      = "#EE4C97",             # NEJM rose
          "Male"   = "#6F99AD",
          "Female" = "#EE4C97"),
  age_binary = c("<75"  = "#20854E",        # NEJM green
                 "≥75"  = "#E18727"),       # NEJM amber
  lep_proxy = c("English preferred"     = "#0072B5",   # NEJM blue
                "Non-English preferred" = "#7876B1",   # NEJM purple
                "Unknown-Missing"       = "#ADB6B6")
)

# ---------------------------------------------------------------------------
# Age 4-category palette (used in attrition trends and supplementary figures)
# Cool-to-warm progression mirrors increasing age/risk.
# ---------------------------------------------------------------------------
palette_age_4cat <- c(
  "18-44" = "#0072B5",   # NEJM blue
  "45-64" = "#20854E",   # NEJM green
  "65-74" = "#E18727",   # NEJM amber
  "≥75"   = "#BC3C29"    # NEJM red
)

# ---------------------------------------------------------------------------
# ICU state-occupancy palettes (3- and 5/6-state)
# Color semantics: green = favorable GCS, amber = intermediate, red = dead,
# blue = discharged alive, grey = no record / out of cohort.
# ---------------------------------------------------------------------------
palette_states_3 <- c(
  favorable_in_hospital   = "#20854E",   # NEJM green
  unfavorable_in_hospital = "#E18727",   # NEJM amber
  out_of_cohort           = "#ADB6B6"    # neutral grey
)

palette_states_5 <- c(
  alive_gcs_13_15  = "#20854E",          # NEJM green
  alive_gcs_3_12   = "#E18727",          # NEJM amber
  dead             = "#BC3C29",          # NEJM red
  discharged_alive = "#0072B5",          # NEJM blue
  no_record        = "#ADB6B6"           # grey
)

# 6-state palette: splits discharged_alive by ICU-discharge GCS quality.
# Both discharge sub-states use the blue family; slate (lighter) = favorable
# discharge GCS, deep blue (darker) = unfavorable discharge GCS.
palette_states_6 <- c(
  alive_gcs_13_15            = "#20854E",   # NEJM green
  discharged_alive_gcs_13_15 = "#6F99AD",   # NEJM slate (favorable discharge)
  alive_gcs_3_12             = "#E18727",   # NEJM amber
  discharged_alive_gcs_3_12  = "#0072B5",   # NEJM blue (unfavorable discharge)
  dead                       = "#BC3C29",   # NEJM red
  no_record                  = "#ADB6B6"    # grey
)

# GCS 3-bin severity bands (background annotation rectangles in calibration
# figures and Sankey diagrams). Very light tints derived from NEJM hues.
palette_band <- c(
  "Severe (3-8)"    = "#BC3C29",   # NEJM red
  "Moderate (9-12)" = "#E18727",   # NEJM amber
  "Mild (13-15)"    = "#20854E",   # NEJM green
  "Death"           = "#3A3A3A"    # near-black (distinct from all NEJM hues)
)

# Light background fills for GCS severity annotation rectangles (alpha ~0.12
# applied at the geom level keeps these unobtrusive behind calibration curves).
palette_band_bg <- c(
  "Severe (3-8)"    = "#FDEDEC",   # very light rose
  "Moderate (9-12)" = "#FEF9E7",   # very light amber
  "Mild (13-15)"    = "#EAFAF1"    # very light green
)

# ---------------------------------------------------------------------------
# Model adjustment levels (Figure 3 / forest plots)
# Grey = unadjusted baseline; colors increase in saturation with model depth.
# ---------------------------------------------------------------------------
palette_models <- c(
  "M0" = "#ADB6B6",   # neutral grey  — unadjusted
  "M1" = "#0072B5",   # NEJM blue     — demographics
  "M2" = "#20854E",   # NEJM green    — demographics + mechanism
  "M3" = "#BC3C29"    # NEJM red      — full model
)

# ---------------------------------------------------------------------------
# Measurement vulnerability / testability reasons (eFigure 2)
# ---------------------------------------------------------------------------
palette_testability <- c(
  testable         = "#0072B5",   # NEJM blue
  intubation       = "#BC3C29",   # NEJM red
  sedation_context = "#E18727",   # NEJM amber
  other            = "#7876B1"    # NEJM purple
)

# ---------------------------------------------------------------------------
# IPW covariate balance (eFigure 4 Love plots)
# Red = unbalanced (before weighting); blue = balanced (after IPW).
# ---------------------------------------------------------------------------
palette_ipw_balance <- c(
  before = "#BC3C29",   # NEJM red
  after  = "#0072B5"    # NEJM blue
)

# ---------------------------------------------------------------------------
# Sensitivity analysis strategies (eFigure 3)
# ---------------------------------------------------------------------------
palette_sensitivity_strategy <- c(
  "U+1 (primary)"       = "#0072B5",   # NEJM blue
  "Exclude untestable"  = "#E18727",   # NEJM amber
  "Multiple Imputation" = "#20854E"    # NEJM green
)
