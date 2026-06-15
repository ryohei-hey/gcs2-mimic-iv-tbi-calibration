# GCS2.0 Paper 1 Analysis — Stage 1: Cohort descriptives


# ---- What this stage does ----

# This stage produces the **descriptive backbone** of Paper 1: a CONSORT flow
# diagram showing how the analytic cohort was constructed, a single-column
# baseline characteristics table, and four stratified eTables (one per primary
# binary contrast). Standardised mean differences (SMD) accompany the stratified
# tables so reviewers can judge group comparability at a glance.

# **Why these outputs are descriptive only:** SAP Section 14 frames Table 1 / e-Tables 2-5
# as transparency tools, not inference tools. They show how strata differ before
# modelling so the reader can mentally assess whether the calibration gaps we
# find later are plausibly explained by case-mix.


# section: setup

# ---------------------------------------------------------------------------
# What this step does: load packages, sourcing helpers, set seed, read the
# strict-cohort frame Stage 0 prepared.
# Why: All four primary binary contrasts use the strict cohort. The liberal
# cohort is reserved for sensitivity analysis S8 (Stage 4).
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(forcats); library(stringr)
  library(arrow); library(ggplot2)
  library(gtsummary); library(gt); library(flextable); library(officer); library(rlang)
  library(DiagrammeR); library(DiagrammeRsvg)
})
here::i_am("code/analysis/01_cohort_descriptives.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
source(here::here("code/analysis/R/theme_gcs2.R"))
set.seed(20260518)

# What this step does: register the standard footnote-mark order so every
# Stage-1 table renders symbols in the canonical journal sequence.
# Why: AMA / NEJM expect "* dagger ddagger section || pilcrow" rather than
# numeric superscripts. Setting it once globally guarantees Table 1 and
# eTables 2-5 share the same notation (Skill: table1-generator).
gtsummary::set_gtsummary_theme(
  list(
    "as_gt-lst:addl_cmds" = list(
      gt = rlang::expr(
        gt::opt_footnote_marks(marks = c("*", "†", "‡", "§", "||", "¶"))
      )
    )
  )
)

# What this helper does: take a gtsummary table, convert to flextable with
# publication-ready formatting: Times New Roman 10pt, three-line border style
# (outer top/bottom rules + header-body divider), Word-side AutoFit, and an
# Abbreviations footer. Applied to all Stage-1 tables (Table 1, Table 2,
# eTables 2-5) for uniform appearance across the manuscript.
# Why three-line style: AMA/NEJM/Lancet convention; no internal vertical rules.
# Why 10pt: ICMJE recommends ≥8pt; 10pt gives comfortable readability at
# journal two-column width (≈8.5 cm) without excessive page consumption.
thin  <- officer::fp_border(width = 0.75)
thick <- officer::fp_border(width = 1.5)

# Remap flextable footnote reference marks from sequential integers to journal
# symbols (* † ‡ § || ¶). gtsummary 2.x generates integer ref_symbols during
# as_flex_table() conversion; they end up as superscript text chunks inside the
# header and footer content. We traverse those chunks post-conversion and
# replace txt "1"/"2"/... with the corresponding symbol string.
.remap_ft_fn_marks <- function(ft) {
  syms <- c("*", "†", "‡", "§", "||", "¶")
  for (part in c("header", "footer")) {
    cd <- ft[[part]]$content$data
    for (i in seq_len(nrow(cd))) {
      for (j in seq_len(ncol(cd))) {
        ch <- cd[[i, j]]
        if (is.null(ch) || nrow(ch) == 0L) next
        sup <- !is.na(ch$vertical.align) & ch$vertical.align == "superscript"
        if (!any(sup)) next
        nums <- suppressWarnings(as.integer(ch$txt[sup]))
        ok   <- !is.na(nums) & nums >= 1L & nums <= length(syms)
        ch$txt[sup][ok] <- syms[nums[ok]]
        ft[[part]]$content$data[[i, j]] <- ch
      }
    }
  }
  ft
}

save_baseline_docx <- function(tbl, path, abbreviations) {
  tbl |>
    gtsummary::as_flex_table() |>
    .remap_ft_fn_marks() |>
    flextable::fontsize(size = 10, part = "all") |>
    flextable::font(fontname = "Times New Roman", part = "all") |>
    flextable::align(align = "center", part = "header") |>
    flextable::align(j = 1, align = "left", part = "body") |>
    flextable::border_remove() |>
    flextable::hline_top(border = thick, part = "header") |>
    flextable::hline(i = 1, border = thin, part = "header") |>
    flextable::hline_bottom(border = thin, part = "header") |>
    flextable::hline_bottom(border = thick, part = "body") |>
    flextable::autofit() |>
    flextable::set_table_properties(layout = "autofit") |>
    flextable::add_footer_lines(abbreviations) |>
    flextable::fontsize(size = 9, part = "footer") |>
    flextable::save_as_docx(path = path)
}

dirs   <- out_dirs()
cohort <- arrow::read_parquet(file.path(dirs$data, "gcs2_cohort.parquet"))
strict <- readRDS(file.path(dirs$models, "prep_strict_cohort.rds"))
attr_df <- arrow::read_parquet(file.path(dirs$data, "attrition.parquet"))
attr_figure1 <- arrow::read_parquet(file.path(dirs$data, "attrition_figure1.parquet"))

stopifnot(nrow(strict) > 1000)
cat(sprintf("Strict cohort N: %d\n", nrow(strict)))


# ---- 1. Figure 1 — CONSORT flow diagram ----


# section: figure-1-consort

# ---------------------------------------------------------------------------
# What this step does: render a CONSORT-style flow chart of the cohort gates
# applied during cohort construction (G0-G10), using counts from
# attrition_figure1.parquet (overall subject-level flow, strict track).
# Why: CONSORT diagrams are the standard transparency tool for observational
# cohort construction. SAP Section 14 calls Figure 1 the "primary cohort
# accountability artifact". We use the *strict* track because Paper 1's
# main analysis is the strict cohort; a side note shows the liberal-only
# delta (patients rescued by the rib-relaxed proxy).
# ---------------------------------------------------------------------------
overall_attr <- attr_figure1 |>
  dplyr::filter(cohort_track == "strict") |>
  dplyr::arrange(gate_order)

competing_impact_path <- file.path(
  dirs$reports,
  "non_tbi_competing_cause_exclusion_impact.csv"
)
head_ais_impact_path <- file.path(
  dirs$reports,
  "head_ais_minimum_exclusion_impact.csv"
)
gcs_impact_path <- file.path(
  dirs$reports,
  "gcs_completeness_exclusion_impact.csv"
)
# Gate-order (b): append G8 (Head AIS) -> G9 (competing-cause) -> G10
# (Initial GCS, the final analytic gate) onto the G0-G7 screening flow.
if (file.exists(head_ais_impact_path)) {
  head_ais_impact <- read.csv(head_ais_impact_path,
                              stringsAsFactors = FALSE)
  strict_g8 <- head_ais_impact[head_ais_impact$cohort == "strict", ]
  if (nrow(strict_g8) == 1) {
    overall_attr <- dplyr::bind_rows(
      overall_attr,
      data.frame(
        cohort_track = "strict",
        gate = "G8",
        gate_order = max(overall_attr$gate_order, na.rm = TRUE) + 1,
        n = strict_g8$n_after_head_ais_minimum,
        # G8 fails for Head AIS 1 AND missing-severity stays; count both as the
        # exclusion (n_before - n_after), not only n_head_ais_1_excluded.
        n_lost_at_gate = strict_g8$n_before - strict_g8$n_after_head_ais_minimum
      )
    )
  }
}
if (file.exists(competing_impact_path)) {
  competing_impact <- read.csv(competing_impact_path, stringsAsFactors = FALSE)
  strict_g9 <- competing_impact[competing_impact$cohort == "strict", ]
  if (nrow(strict_g9) == 1) {
    overall_attr <- dplyr::bind_rows(
      overall_attr,
      data.frame(
        cohort_track = "strict",
        gate = "G9",
        gate_order = max(overall_attr$gate_order, na.rm = TRUE) + 1,
        n = strict_g9$n_after,
        n_lost_at_gate = strict_g9$n_excluded
      )
    )
  }
}
if (file.exists(gcs_impact_path)) {
  gcs_impact <- read.csv(gcs_impact_path, stringsAsFactors = FALSE)
  strict_g10 <- gcs_impact[gcs_impact$cohort == "strict", ]
  if (nrow(strict_g10) == 1) {
    overall_attr <- dplyr::bind_rows(
      overall_attr,
      data.frame(
        cohort_track = "strict",
        gate = "G10",
        gate_order = max(overall_attr$gate_order, na.rm = TRUE) + 1,
        n = strict_g10$n_after,
        n_lost_at_gate = strict_g10$n_gcs_missing
      )
    )
  }
}
overall_attr <- overall_attr |>
  dplyr::select(gate, n, n_lost_at_gate)

cat("Gate-by-gate strict-track attrition (CONSORT data):\n")
print(overall_attr)

# Gate labels (clinical-readable) per SAP Section 3 + CONSORT convention
gate_labels <- c(
  "G0" = "All MIMIC-IV hospital patients",
  "G1" = "Adults (age >= 18)",
  "G2" = "ED-route admission",
  "G3" = "TBI ICD diagnosis (any seq_num)",
  "G4" = "ICU stay present",
  "G5" = "ICU type in whitelist (TSICU/SICU/MICU/MICU-SICU/Neuro SICU/Neurology)",
  "G6" = "Polytrauma strict exclusion (extracranial AIS-equivalent ICD)",
  "G7" = "First TBI ICU stay per subject",
  "G8" = "Head AIS >=2 (ICDPIC-R approximate proxy)",
  "G9" = "No ED-only non-TBI competing cause among Head AIS 2",
  "G10" = "Initial GCS triplet recorded (intime +/-2h, +/-30min triplet)"
)

# Build the DiagrammeR graph by concatenating node + edge strings.
# CONSORT convention: the Exclude box for gate G_i represents patients lost
# *between* G_{i-1} and G_i, so the exclusion arrow must branch from the
# segment connecting those two main nodes (NOT from G_i itself). We achieve
# this by inserting an invisible point node m_i on the n_{i-1} -> n_i edge
# and routing the dashed exclusion arrow horizontally from m_i to x_i,
# locked to the same rank for clean left/right placement.
make_consort_graph <- function(attr_table, gate_labels) {
  nrows <- nrow(attr_table)
  nodes <- vector("character", nrows)
  excluded <- vector("character", nrows)
  midpoints <- vector("character", nrows)
  rank_lines <- character()

  for (i in seq_len(nrows)) {
    g <- attr_table$gate[i]
    lab <- gate_labels[[g]]
    nodes[i] <- sprintf(
      "n%d [label = '%s\\n%s (n=%d)']",
      i, g, lab, attr_table$n[i]
    )
    if (i > 1 && !is.na(attr_table$n_lost_at_gate[i]) &&
        attr_table$n_lost_at_gate[i] > 0) {
      excluded[i] <- sprintf(
        "x%d [label = 'Excluded at %s\\n(n=%d)', shape = box, style = 'rounded', fillcolor = 'white']",
        i, g, attr_table$n_lost_at_gate[i]
      )
      midpoints[i] <- sprintf(
        "m%d [shape = point, width = 0.01, height = 0.01, label = '']",
        i
      )
      rank_lines <- c(rank_lines,
                      sprintf("{ rank = same; m%d; x%d }", i, i))
    }
  }

  # Main vertical flow: route through m_i when gate i has an exclusion branch.
  main_edges <- character()
  for (i in seq_len(nrows - 1)) {
    next_i <- i + 1
    if (nzchar(midpoints[next_i])) {
      main_edges <- c(
        main_edges,
        sprintf("n%d -> m%d [arrowhead = none]", i, next_i),
        sprintf("m%d -> n%d", next_i, next_i)
      )
    } else {
      main_edges <- c(main_edges, sprintf("n%d -> n%d", i, next_i))
    }
  }

  exclusion_idx <- which(nzchar(excluded))
  excl_edges <- sprintf(
    "m%d -> x%d [arrowhead = vee, style = dashed, constraint = false]",
    exclusion_idx, exclusion_idx
  )

  excluded_nodes <- paste(excluded[nzchar(excluded)], collapse = "\n  ")
  midpoint_nodes <- paste(midpoints[nzchar(midpoints)], collapse = "\n  ")
  rank_block     <- paste(rank_lines, collapse = "\n  ")

  paste0(
    "digraph CONSORT {\n",
    "  rankdir = TB; nodesep = 0.4; ranksep = 0.5;\n",
    "  node [shape = box, style = 'rounded', fillcolor = 'white', ",
    "fontname = 'sans', fontsize = 10];\n  ",
    paste(nodes, collapse = "\n  "), "\n  ",
    midpoint_nodes, "\n  ",
    excluded_nodes, "\n  ",
    paste(main_edges, collapse = "\n  "), "\n  ",
    paste(excl_edges, collapse = "\n  "), "\n  ",
    rank_block, "\n",
    "}"
  )
}

consort_dot <- make_consort_graph(overall_attr, gate_labels)
# Defensive tryCatch: a malformed DOT string would crash the whole render;
# we surface a clear error message and store the .dot text for debugging.
consort_graph <- tryCatch(
  DiagrammeR::grViz(consort_dot),
  error = function(e) {
    writeLines(consort_dot, file.path(dirs$figures, "figure_1_consort_DEBUG.dot"))
    stop(sprintf("CONSORT graph rendering failed: %s\nDOT source saved to figure_1_consort_DEBUG.dot",
                 conditionMessage(e)), call. = FALSE)
  }
)

# Render to SVG then to PDF/PNG (DiagrammeR -> rsvg)
# Save the .dot source as a text artifact for archival.
dir.create(dirs$figures, showWarnings = FALSE, recursive = TRUE)
dot_path <- file.path(dirs$figures, "figure_1_consort.dot")
writeLines(consort_dot, dot_path)

# Use DiagrammeRsvg + rsvg if available for PDF/PNG; otherwise just save SVG.
svg_text <- DiagrammeRsvg::export_svg(consort_graph)
svg_path <- file.path(dirs$figures, "figure_1.svg")
writeLines(svg_text, svg_path)

# Try rsvg for PDF/PNG; if package missing, log and continue with SVG only.
pdf_ok <- tryCatch({
  if (requireNamespace("rsvg", quietly = TRUE)) {
    rsvg::rsvg_pdf(charToRaw(svg_text), file.path(dirs$figures, "figure_1.pdf"))
    rsvg::rsvg_png(charToRaw(svg_text), file.path(dirs$figures, "figure_1.png"),
                   width = 1400)
    TRUE
  } else FALSE
}, error = function(e) { message("rsvg failed: ", conditionMessage(e)); FALSE })

if (!pdf_ok) {
  log_analysis_decision(
    stage = "1",
    context = "Figure 1 PDF/PNG export skipped",
    choice = "SVG only (DiagrammeR -> .svg); install `rsvg` package for PDF/PNG",
    rationale = "rsvg dependency missing; SVG is web-friendly but journals expect PDF",
    user_action = "confirm"
  )
}

consort_graph


# The Figure 1 SVG/PDF/PNG files are saved to `output/figures/`.


# section: figure-1-cohort-side-note

# What this step does: compute the liberal-only delta (patients rescued by
# the rib-relaxed polytrauma definition) for a side note in the manuscript.
# Why: Strict and liberal cohorts differ ONLY at G6 polytrauma exclusion.
# Showing the delta transparently lets readers see the sensitivity envelope.
liberal_n  <- sum(cohort$cohort_member_liberal)
strict_n   <- sum(cohort$cohort_member_strict)
liberal_only <- liberal_n - strict_n
cat(sprintf("Cohort comparison: strict N=%d, liberal N=%d, liberal-only delta=%d\n",
            strict_n, liberal_n, liberal_only))


# ---- 1b. eFigure 4 — Cohort attrition by stratification axis ----


# section: efigure-7

# ---------------------------------------------------------------------------
# What this step does: 2x2 panel figure showing the % of patients retained
# at each CONSORT gate (G0..G10), per stratum value, for the four primary
# stratification axes (race / sex / age / language).
# Why (SAP §13.5, protocol/analysis_plan.qmd:677): the main CONSORT (Figure
# 1) shows overall flow only. Reviewers and equity stakeholders need to see
# whether attrition is *differential* across strata — e.g., do Non-English-
# preferred patients get filtered out at higher rates than English-preferred
# at the TBI-ICD gate (G3) or the Initial-GCS completeness gate (G10)? If
# the lines for two strata diverge across gates, that gate is differentially
# affecting that stratum. If they remain parallel (in % retained), attrition
# is non-differential for that axis.
#
# Why % retained rather than absolute n: absolute n is dominated by the
# baseline size of each stratum (White N >> Other), which obscures the
# *rate* of attrition. % retained normalizes to each stratum's own G0
# baseline and makes differential attrition immediately visible.
# ---------------------------------------------------------------------------

# Per SAP §3 (protocol/analysis_plan.qmd:184, 300-302, 713-717), Unknown /
# Missing strata are excluded from *inferential* race- / language-specific
# comparisons (Figures 3-4, eTable 6/7) but are kept in *descriptive and
# selection-bias diagnostics*. eFigure 4 is exactly such a diagnostic, so
# Unknown / Unknown-Missing strata are RETAINED here as separate (grey)
# lines. Dropping them would hide differential attrition in the
# information-missing subgroup itself — a known equity blind-spot.
strata_specs <- list(
  sex  = list(
    stratum_type = "sex",
    level_order  = c("M","F"),
    relabel      = NULL,
    palette      = c("M" = "#6F99AD", "F" = "#EE4C97"),
    panel_label  = "Sex"
  ),
  age  = list(
    stratum_type = "age_group_4cat",
    level_order  = c("18-44","45-64","65-74","≥75"),
    relabel      = NULL,
    palette      = c("18-44" = "#0072B5", "45-64" = "#20854E",
                     "65-74" = "#E18727", "≥75"   = "#BC3C29"),
    panel_label  = "Age group (4-cat)"
  ),
  race = list(
    stratum_type = "race_5cat",
    level_order  = c("White","Black","Hispanic","Asian","Other","Unknown"),
    relabel      = NULL,
    palette      = c("White"    = "#0072B5",
                     "Black"    = "#BC3C29",
                     "Hispanic" = "#20854E",
                     "Asian"    = "#7876B1",
                     "Other"    = "#E18727",
                     "Unknown"  = "#ADB6B6"),
    panel_label  = "Race / ethnicity (5-cat + Unknown)"
  ),
  lang = list(
    stratum_type = "lep_proxy",
    # The attrition.parquet stores language_unknown as the literal string
    # "NA" (not R's NA). Relabel for display so the grey line is read as
    # "Unknown-Missing" rather than as a missing-data artifact.
    level_order  = c("English preferred", "Non-English preferred",
                     "Unknown-Missing"),
    relabel      = c("NA" = "Unknown-Missing"),
    palette      = c("English preferred"     = "#0072B5",
                     "Non-English preferred" = "#7876B1",
                     "Unknown-Missing"       = "#ADB6B6"),
    panel_label  = "Preferred language (lep_proxy + Unknown-Missing)"
  )
)

# Gate labels follow the gate-(b) ordering in the SAP / extraction code.
# Why we hard-code them here: attrition.parquet stores only the gate
# identifier ("G0".."G10"); the human-readable definition belongs to the
# figure caption layer, not the data layer. Under ordering (b) the GCS gate
# is LAST (G10), after Head AIS (G8) and competing-cause (G9).
gate_labels <- c(
  G0 = "G0\nAll MIMIC-IV",
  G1 = "G1\nAdult",
  G2 = "G2\nED route",
  G3 = "G3\nTBI ICD",
  G4 = "G4\nICU",
  G5 = "G5\nICU type",
  G6 = "G6\nNo\npolytrauma",
  G7 = "G7\nFirst\nICU stay",
  G8 = "G8\nHead AIS\n>=2",
  G9 = "G9\nNo competing\ncause",
  G10 = "G10\nInitial GCS"
)
gate_order <- names(gate_labels)

build_attrition_panel <- function(spec, attr_long) {
  # Subset to this stratum axis, strict cohort track.
  d <- attr_long |>
    dplyr::filter(stratum_type == spec$stratum_type,
                  cohort_track == "strict")
  # Apply display relabel BEFORE computing baseline / factorising, so the
  # baseline-join key and the plotted factor levels agree (e.g., the
  # language panel needs the raw "NA" string mapped to "Unknown-Missing"
  # before any downstream operation).
  if (!is.null(spec$relabel)) {
    d <- d |>
      dplyr::mutate(stratum_value = dplyr::recode(stratum_value,
                                                  !!!spec$relabel))
  }

  # Compute per-stratum baseline (G0) and retention %.
  base_n <- d |>
    dplyr::filter(gate == "G0") |>
    dplyr::select(stratum_value, n_g0 = n)
  d <- d |>
    dplyr::left_join(base_n, by = "stratum_value")

  # Defensive assertion: every (stratum_value, post-G0 gate) row must have
  # a matching G0 baseline. Codex review flagged this — if the data
  # extraction schema ever omits a G0 row, the silent NA propagation
  # would produce a panel with invisible-but-not-removed lines.
  stopifnot(!anyNA(d$n_g0), all(d$n_g0 > 0))

  d <- d |>
    dplyr::mutate(
      pct_retained  = 100 * n / n_g0,
      gate          = factor(gate, levels = gate_order),
      stratum_value = factor(stratum_value, levels = spec$level_order)
    )

  ggplot(d, aes(x = gate, y = pct_retained,
                color = stratum_value, group = stratum_value)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.8) +
    scale_x_discrete(labels = gate_labels) +
    # Log10 y-scale: the TBI-ICD gate (G3) drops retention from ~100% to
    # ~5-15% (TBI is rare in MIMIC-IV), which compresses all post-G3
    # differential signal into the bottom 15% of a linear axis. Log10
    # spreads [1, 100]% across the full panel so divergence between strata
    # at the post-G3 gates (G6 polytrauma, G7 first-stay, G8 Head AIS,
    # G9 competing-cause, G10 Initial-GCS) becomes visible.
    # `oob = scales::oob_squish` keeps any retention < 1% visually pinned
    # to the 1% line rather than silently dropping the row (the same
    # bug we fixed in Stage 2 / Stage 5 calibration ribbons). Lower bound
    # 1% covers the smallest expected stratum-level retention at G10 in
    # this cohort; if a stratum ever drops below 1% it will render as a
    # squished tick on the bottom border, prompting investigation.
    scale_y_log10(labels = scales::percent_format(scale = 1,
                                                  accuracy = 1),
                  breaks = c(1, 2, 5, 10, 25, 50, 100),
                  limits = c(1, 100),
                  oob    = scales::oob_squish,
                  expand = c(0, 0)) +
    scale_color_manual(values = spec$palette, drop = FALSE) +
    labs(title = spec$panel_label,
         x = NULL, y = "% retained (vs G0 within stratum, log scale)",
         color = NULL) +
    theme_gcs2() +
    theme(legend.position = "bottom",
          plot.title      = element_text(size = 10),
          axis.text.x     = element_text(size = 7, lineheight = 0.85))
}

efig4_panels <- purrr::map(strata_specs, build_attrition_panel,
                            attr_long = attr_df)

# Cohort attrition by stratum = eFigure 4 in the manuscript (Descriptive ->
# Inference renumber, 2026-06). Formerly efigure_7.
efigure_4 <- cowplot::plot_grid(plotlist = efig4_panels,
                                 ncol = 2, labels = "AUTO",
                                 label_size = 12)

save_analysis_figure(efigure_4, "efigure_4", width = 14, height = 9)
efigure_4


# > **eFigure 4 reading guide.** Each panel reports the percentage of
# > patients still in the candidate cohort at each CONSORT gate, *relative
# > to that stratum's own baseline (G0)*. If two lines remain parallel
# > across the gate sequence, attrition is non-differential for that axis.
# > If they diverge — for example, if Non-English-preferred drops faster
# > than English-preferred between G2 (ED route) and G3 (TBI ICD) — that
# > gate is removing patients at different rates by stratum and warrants
# > scrutiny for selection bias.
# >
# > **Unknown / Unknown-Missing strata are shown** (grey lines) on the
# > race and language panels. They are excluded from *inferential* race-
# > and language-specific comparisons (Figures 2-3, eTable 6/7) per SAP
# > §3, but kept in this *selection-bias diagnostic* because differential
# > attrition *within the information-missing subgroup* is itself an
# > equity finding (e.g., if Unknown drops much faster than known strata
# > at G3, it suggests systematic chart-completeness bias correlated
# > with TBI diagnosis coding). Source data:
# > `output/data/attrition.parquet`; gate definitions:
# > protocol/dataextraction_plan.md lines 253-261.

# ---- 2. Table 1 — Baseline characteristics (single column) ----


# section: table-1

# ---------------------------------------------------------------------------
# What this step does: produce the single-column Table 1 covering
# demographics, exposure (Initial GCS), trauma severity, comorbidities,
# treatment context, and key endpoints.
# Why: SAP Section 14 specifies Table 1 as a cohort-wide summary; stratified
# versions follow as eTable 2-5 (per Section 14.2).
# Tool: gtsummary::tbl_summary handles continuous (median[IQR]) vs categorical
# (n[%]) automatically and produces DOCX-ready output via flextable.
# ---------------------------------------------------------------------------
format_age_group_4cat <- function(x) {
  factor(
    dplyr::recode(as.character(x), ">=75" = "≥75"),
    levels = c("18-44", "45-64", "65-74", "≥75")
  )
}

format_language_3cat <- function(x) {
  factor(
    dplyr::recode(
      as.character(x),
      "Unknown-Missing" = "Unknown/missing",
      .default = as.character(x)
    ),
    levels = c("English preferred", "Non-English preferred", "Unknown/missing")
  )
}

yes_no_factor <- function(x) {
  factor(x, levels = c(FALSE, TRUE), labels = c("No", "Yes"))
}

# Build the shared baseline variable set used by Table 1 and eTables 2-5.
# Stratified eTables remove only their own stratification axis from this set.
build_stage1_baseline_data <- function(df) {
  df |>
    dplyr::transmute(
      # Demographics
      `Age, years` = age,
      `Age group, n (%)` = format_age_group_4cat(age_group_4cat),
      `Male, n (%)` = factor(sex, levels = c("M", "F"),
                             labels = c("Male", "Female")),
      `Race/ethnicity, n (%)` = factor(
        race_5cat,
        levels = c("White", "Black", "Hispanic", "Asian", "Other", "Unknown")
      ),
      `Documented preferred language, n (%)` = format_language_3cat(language_3cat),
      `Insurance, n (%)` = factor(insurance),
      # Exposure
      `Initial GCS total (3-15)` = initial_gcs_total,
      `Initial GCS eye (1-4)`    = initial_gcs_eye,
      `Initial GCS verbal (1-5)` = initial_gcs_verbal,
      `Initial GCS motor (1-6)`  = initial_gcs_motor,
      `Initial GCS has untestable component, n (%)` =
        yes_no_factor(initial_gcs_has_untestable),
      # Trauma severity (descriptive only per SAP)
      # IMPORTANT (Paper 1 terminology rule): head AIS / ISS / NISS here are
      # ICDPIC-R *approximate computational proxies*, NOT chart-adjudicated AIS.
      # The variable labels include "ICDPIC-R approximate proxy" so manuscript
      # reviewers can see the distinction at a glance.
      `Mechanism, n (%)` = factor(mechanism, levels = c("Blunt", "Penetrating")),
      `Head AIS max (ICDPIC-R approximate proxy)` = head_ais_max,
      `ISS (ICDPIC-R approximate proxy)`          = iss,
      `NISS (ICDPIC-R approximate proxy)`         = niss,
      # Comorbidity / pre-injury
      `Charlson comorbidity index` = charlson_index,
      `ICD-coded dementia history, n (%)` =
        yes_no_factor(icd_coded_dementia_history),
      `Anticoagulant at admission (home oral), n (%)` =
        yes_no_factor(anticoagulant_at_admission),
      `Antiplatelet at admission, n (%)` =
        yes_no_factor(antiplatelet_at_admission),
      # Acute physiology
      `SOFA-no-GCS (first 24h, 0-20)` = sofa_no_gcs,
      `ED+first-ICU-hour hypoxia, n (%)` = yes_no_factor(ed_hypoxia_flag),
      `ED+first-ICU-hour hypotension, n (%)` = yes_no_factor(ed_hypotension_flag),
      # Intubation context at the Initial GCS measurement. This row is tied to
      # the GCS measurement itself, so it aligns with the "Initial GCS has
      # untestable component" row when untestability is entirely airway-related
      # (as in the current cohort: verbal `No Response-ETT`).
      `Intubated at Initial GCS, n (%)` = yes_no_factor(
        !is.na(initial_gcs_untestable_reason) &
          initial_gcs_untestable_reason == "intubation"
      ),
      `Sedation context at Initial GCS, n (%)` =
        yes_no_factor(sedation_context_at_initial_gcs),
      `Analgesic context at Initial GCS, n (%)` =
        yes_no_factor(analgesic_context_at_initial_gcs),
      # ICD-coded seizure proxy (optional descriptive)
      `ICD-coded seizure proxy, n (%)` =
        yes_no_factor(icd_coded_seizure_proxy)
      # Outcomes are reported in Table 2 (stratified by prespecified binary
      # contrasts), not here, following the convention that Table 1 is a
      # pre-treatment baseline summary only.
    )
}

table1_data <- build_stage1_baseline_data(strict)

# Binary Yes/No indicators: declared once, then handed to tbl_summary as
# dichotomous so only the "Yes" row is rendered (No / Male-baseline counts
# are recoverable as N - n_shown). A global table footnote tells the reader
# that the n shown is the Yes count.
binary_yes_vars <- c(
  "Initial GCS has untestable component, n (%)",
  "ICD-coded dementia history, n (%)",
  "Anticoagulant at admission (home oral), n (%)",
  "Antiplatelet at admission, n (%)",
  "ED+first-ICU-hour hypoxia, n (%)",
  "ED+first-ICU-hour hypotension, n (%)",
  "Intubated at Initial GCS, n (%)",
  "Sedation context at Initial GCS, n (%)",
  "Analgesic context at Initial GCS, n (%)",
  "ICD-coded seizure proxy, n (%)"
)

table1 <- gtsummary::tbl_summary(
  data = table1_data,
  missing = "no",
  digits = list(
    gtsummary::all_continuous()  ~ c(1, 1),
    gtsummary::all_categorical() ~ c(0, 1)
  ),
  # Continuous: median (IQR) only — matches eTable 2-5 presentation. We use
  # median rather than mean (SD) because ICU data (LOS, SOFA, ISS) are
  # right-skewed; min/max is dropped per Paper 1 presentation choice.
  # Binary indicators: collapsed to one row each (Sex = Male; all Yes/No
  # flags = Yes). Journal-table convention; the suppressed level is
  # recoverable from the n shown vs the column N.
  type = list(
    `Male, n (%)`               ~ "dichotomous",
    dplyr::all_of(binary_yes_vars) ~ "dichotomous"
  ),
  value = list(
    `Male, n (%)`               ~ "Male",
    dplyr::all_of(binary_yes_vars) ~ "Yes"
  ),
  statistic = list(
    gtsummary::all_continuous()  ~ "{median} ({p25}, {p75})",
    gtsummary::all_categorical() ~ "{n} ({p}%)"
  )
) |>
  gtsummary::add_n(statistic = "{N_nonmiss} / {N_obs} ({p_nonmiss}%)") |>
  gtsummary::modify_header(label ~ "**Variable**",
                           stat_0 ~ "**n = {N}**") |>
  gtsummary::modify_footnote(
    gtsummary::all_stat_cols() ~ paste(
      "Continuous variables are median (Q1, Q3); categorical variables are",
      "n (%), unless otherwise indicated."
    )
  ) |>
  gtsummary::bold_labels()

save_baseline_docx(
  table1,
  path = file.path(dirs$tables, "table_1.docx"),
  abbreviations = c(
    # Race/ethnicity composition note (review F8): the "Other" group is the
    # largest non-White subgroup, so its composition is spelled out here.
    paste0(
      "Race and ethnicity were obtained from the hospital admission record and ",
      "grouped using US Census-style categories. The Other group comprises ",
      "Portuguese, South American, American Indian or Alaska Native, Native ",
      "Hawaiian or Other Pacific Islander, and multiple race or ethnicity; ",
      "Portuguese and South American are recorded separately from Hispanic or ",
      "Latino in the source data and were not reclassified as Hispanic. ",
      "Unknown or missing race and ethnicity (Unknown, Unable to obtain, ",
      "Patient declined to answer, or blank) were excluded from race-specific ",
      "inference."
    ),
    paste0(
      "Abbreviations: AIS, Abbreviated Injury Scale (ICDPIC-R approximate proxy); ",
      "ED, emergency department; GCS, Glasgow Coma Scale; ICU, intensive care unit; ",
      "ICD, International Classification of Diseases; ",
      "ICDPIC-R, ICD Programs for Injury Categorization in R; ",
      "IQR, interquartile range; ",
      "ISS, Injury Severity Score (ICDPIC-R approximate proxy); ",
      "NISS, New Injury Severity Score (ICDPIC-R approximate proxy); ",
      "SOFA, Sequential Organ Failure Assessment (excluding GCS component)."
    )
  )
)
cat("Table 1 written:", file.path(dirs$tables, "table_1.docx"), "\n")

table1


# **"Documented preferred language" definition.** Patient's preferred spoken
# language as recorded in the MIMIC-IV `admissions.language` field at the index
# hospital admission. Recoded into three categories: *English preferred*
# (`language == "English"`), *Non-English preferred* (any non-English language
# on record — used as the limited-English-proficiency [LEP] proxy in Paper 1),
# and *Unknown/missing* (field blank, `"?"`, or `"Other"`). The English vs
# Non-English contrast is one of the four primary binary stratification axes
# in SAP Section 3; language-specific inference excludes the *Unknown/missing*
# stratum.

# **"Initial GCS has untestable component" definition.** Indicator that at
# least one of the three Initial GCS components (eye / verbal / motor) was
# recorded as untestable / not assessable within the Initial GCS measurement
# window (ICU `intime ± 2h`, with the three components observed within ± 30 min
# of each other). The most common driver is intubation, which renders the
# verbal component untestable (chart-event values such as `"1T"`); other
# contributors include periorbital swelling or dressings (eye untestable) and
# pharmacologic paralysis or severe limb injury (motor untestable). This flag
# is descriptive metadata only — not a regression covariate — and untestable
# component values are propagated as `NA` rather than imputed to 1, so that
# component-level analyses (eye / verbal / motor sub-scores) do not inflate
# the bottom of the scale.

# **"Mechanism (Blunt / Penetrating)" definition.** Injury mechanism for the
# index hospitalisation, derived from ICD-10-CM external-cause-of-injury codes
# (chapter V01–Y98) on the index admission and classified via the ICDPIC-R
# mechanism module — the same toolchain used to compute the head-AIS / ISS /
# NISS proxies above, so the Mechanism row is internally consistent with the
# trauma-severity rows. ICDPIC-R's fine-grained mechanism categories are
# collapsed into the binary contrast as follows: *Penetrating* = firearm
# injuries, stab / cut / pierce injuries, and other penetrating mechanisms;
# *Blunt* = motor-vehicle traffic, falls, struck-by / struck-against, assault
# by blunt object, machinery, and other blunt mechanisms. Patients without
# any external-cause code on the index admission, or with only an unspecified
# mechanism code, are classified as missing (excluded from n shown) and
# are *not* defaulted to *Blunt*. Mechanism is descriptive metadata only and
# does not enter the primary regression models (SAP Section 5).

# **"Intubated at Initial GCS" definition.** Binary indicator that the Initial
# GCS verbal component was documented as untestable because of an endotracheal
# tube / airway context. Operationally, this is
# `initial_gcs_untestable_reason == "intubation"` after applying the raw-text
# dictionary for GCS verbal values such as `"No Response-ETT"`, `"ETT"`,
# `"ET/Trach"`, tracheostomy, and intubation-related expressions. This Table 1
# row is deliberately tied to the Initial GCS measurement context, so it should
# match `Initial GCS has untestable component` when all untestable components
# are airway-related.

# This measurement-context row is distinct from the separate
# `intubation_timing_category` variable, which summarizes invasive mechanical
# ventilation episode timing for robustness models and may differ because
# ventilator intervals can lag or extend beyond the exact GCS charttime.
# Non-invasive ventilation (NIV / BiPAP / CPAP) and high-flow nasal cannula
# alone are not counted as intubation evidence for this row.

# **"Sedation context at Initial GCS" definition.** Point-in-time indicator
# (*not* a ± window) that the Initial GCS measurement was taken while the
# patient was actively receiving a continuous **sedative** infusion in the
# ICU. The flag is `TRUE` iff `initial_gcs_charttime` falls strictly inside
# an active infusion interval (`starttime ≤ charttime ≤ endtime`) recorded
# in `icu_inputevents` for one of the continuous-sedative itemids resolved
# in `setup_resolved_itemids.parquet` (group `sedation_analgesia_icu`,
# `in_icu_continuous_list = TRUE`, `drug_subclass = "sedative"`). Sedatives
# in the list are: propofol, midazolam (Versed), dexmedetomidine (Precedex),
# and ketamine (Ketalar). Continuous analgesics (fentanyl, hydromorphone,
# morphine) are *not* counted here — they are reported separately as
# `Analgesic context at Initial GCS` because continuous analgesia is
# routinely given to non-intubated patients (PCA), and pooling the two would
# otherwise produce the clinically nonsensical pattern of more "sedated"
# patients than intubated ones. Bolus / one-time doses outside
# `[starttime, endtime]` windows are not captured; ED-side sedation prior
# to ICU admission is captured separately by `ed_sedative_analgesic_exposure`.
# This flag is descriptive metadata only.

# **"Analgesic context at Initial GCS" definition.** Companion indicator to
# the sedation flag above, with identical point-in-time logic but applied to
# the **analgesic** subclass of the ICU-continuous list: fentanyl
# (Sublimaze), hydromorphone (Dilaudid), and morphine. `TRUE` iff
# `initial_gcs_charttime` falls inside an active analgesic-infusion
# interval (`starttime ≤ charttime ≤ endtime`) in `icu_inputevents`. Most
# commonly fired by patient-controlled or background-rate continuous opioid
# infusions for traumatic pain (rib fractures, surgical sites). A patient
# can be flagged TRUE on this row while remaining non-intubated and
# non-deeply-sedated; conversely an intubated patient typically fires on
# both `Sedation context` and `Analgesic context`. Reported as descriptive
# metadata only — it tells the reader whether the Initial GCS was assessed
# on a patient with active opioid analgesia (pain-suppressed but not
# necessarily consciousness-suppressed).

# ---- 2b. Table 2 — Outcomes stratified by primary binary contrasts ----


# section: table-2

# ---------------------------------------------------------------------------
# What this step does: produce Table 2 showing primary and secondary outcomes
# (ICU LOS, ICU mortality, hospital mortality, 30-day mortality, 1-year
# mortality, primary composite favorable outcome, ICU discharge GCS) stratified
# by the four prespecified binary contrasts using tbl_merge().
# Why outcomes are here, not Table 1: Modern clinical research convention
# keeps Table 1 as a pre-treatment baseline summary only; outcomes belong in
# a dedicated table so readers can separately assess case-mix (Table 1) and
# outcome distributions (Table 2). SAP Section 14 now reflects this split.
# Structure: 5-column merge — Overall | Race | Sex | Age | Language.
#   Race excludes race_unknown; Language excludes language_unknown (per SAP
#   §3 "Unknown/missing excluded from stratum-specific inference").
# ---------------------------------------------------------------------------

# Helper: build a single-stratum outcome tbl_summary (no by= for overall).
# binary outcomes: dichotomous "Yes" only; primary composite: full 2-level
# categorical; continuous (LOS, ICU discharge GCS): median (IQR).
make_outcome_tbl <- function(df, by_col = NULL, caption = NULL) {
  outcome_binary_vars <- c(
    "ICU mortality, n (%)",
    "Hospital mortality, n (%)",
    "30-day mortality, n (%)",
    "1-year mortality, n (%)"
  )
  args <- list(
    data    = df,
    missing = "ifany",
    missing_text = "Missing",
    statistic = list(
      gtsummary::all_continuous()  ~ "{median} ({p25}, {p75})",
      gtsummary::all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      gtsummary::all_continuous()  ~ c(1, 1),
      gtsummary::all_categorical() ~ c(0, 1)
    ),
    type  = list(dplyr::all_of(outcome_binary_vars) ~ "dichotomous"),
    value = list(dplyr::all_of(outcome_binary_vars) ~ "Yes")
  )
  if (!is.null(by_col)) args$by <- rlang::sym(by_col)
  tbl <- do.call(gtsummary::tbl_summary, args)
  if (!is.null(caption)) {
    tbl <- tbl |> gtsummary::modify_caption(caption)
  }
  tbl |> gtsummary::bold_labels()
}

# Shared outcome variable set for all columns.
outcome_vars <- list(
  `ICU length of stay, days`  = rlang::expr(icu_los_days),
  `Hospital length of stay, days` = rlang::expr(hospital_los_days),
  `ICU mortality, n (%)`      = rlang::expr(factor(icu_expire_flag,
                                          levels = c(FALSE, TRUE),
                                          labels = c("No", "Yes"))),
  `Hospital mortality, n (%)`  = rlang::expr(factor(hospital_expire_flag,
                                           levels = c(FALSE, TRUE),
                                           labels = c("No", "Yes"))),
  `30-day mortality, n (%)`    = rlang::expr(factor(dod_30d,
                                           levels = c(FALSE, TRUE),
                                           labels = c("No", "Yes"))),
  `1-year mortality, n (%)`    = rlang::expr(factor(dod_1y,
                                           levels = c(FALSE, TRUE),
                                           labels = c("No", "Yes"))),
  `Primary composite favorable at ICU discharge, n (%)` = rlang::expr(
    factor(primary_composite_favorable_icu_dc,
           levels = c(FALSE, TRUE),
           labels = c("Unfavorable / died", "Favorable (alive + GCS 13-15)"))),
  `ICU discharge GCS total (3-15)` = rlang::expr(gcs_icu_discharge_total)
)

prep_outcome_df <- function(base_df, extra_col = NULL) {
  df <- base_df |> dplyr::transmute(!!!outcome_vars)
  if (!is.null(extra_col)) {
    df <- dplyr::bind_cols(
      dplyr::select(base_df, dplyr::all_of(extra_col)),
      df
    )
  }
  df
}

# Overall column
tbl2_overall <- make_outcome_tbl(prep_outcome_df(strict)) |>
  gtsummary::modify_header(label ~ "**Variable**",
                           stat_0 ~ "**Overall**\nn = {N}")

# Race: White vs Non-White (race_unknown excluded)
race_df <- strict |>
  dplyr::filter(!race_unknown) |>
  prep_outcome_df(extra_col = "race_binary_white_vs_other") |>
  dplyr::mutate(race_binary_white_vs_other =
    forcats::fct_drop(race_binary_white_vs_other))

tbl2_race <- make_outcome_tbl(race_df, by_col = "race_binary_white_vs_other") |>
  gtsummary::modify_header(label ~ "**Variable**",
                           gtsummary::all_stat_cols() ~ "**{level}**\nn = {n}")

# Sex: Male vs Female (recode M/F to full labels for display)
sex_df <- strict |>
  dplyr::mutate(sex = forcats::fct_recode(sex, "Male" = "M", "Female" = "F")) |>
  prep_outcome_df(extra_col = "sex")
tbl2_sex <- make_outcome_tbl(sex_df, by_col = "sex") |>
  gtsummary::modify_header(label ~ "**Variable**",
                           gtsummary::all_stat_cols() ~ "**{level}**\nn = {n}")

# Age: < 75 vs ≥75 (recode ASCII label from legacy RDS until parquet is regenerated)
age_df <- strict |>
  dplyr::mutate(age_binary_ge75 = forcats::fct_recode(age_binary_ge75, "≥75" = ">=75")) |>
  prep_outcome_df(extra_col = "age_binary_ge75")
tbl2_age <- make_outcome_tbl(age_df, by_col = "age_binary_ge75") |>
  gtsummary::modify_header(label ~ "**Variable**",
                           gtsummary::all_stat_cols() ~ "**{level}**\nn = {n}")

# Language: English vs Non-English (language_unknown excluded)
lang_df <- strict |>
  dplyr::filter(!language_unknown) |>
  prep_outcome_df(extra_col = "lep_proxy") |>
  dplyr::mutate(lep_proxy = forcats::fct_drop(lep_proxy))

tbl2_lang <- make_outcome_tbl(lang_df, by_col = "lep_proxy") |>
  gtsummary::modify_header(label ~ "**Variable**",
                           gtsummary::all_stat_cols() ~ "**{level}**\nn = {n}")

# Merge all five into one wide table with spanners.
table2 <- gtsummary::tbl_merge(
  tbls        = list(tbl2_overall, tbl2_sex, tbl2_age, tbl2_race, tbl2_lang),
  tab_spanner = c(NA_character_,
                  "**Sex**",
                  "**Age**",
                  "**Race/ethnicity**",
                  "**Language preference**")
) |>
  gtsummary::modify_footnote(
    gtsummary::all_stat_cols() ~ paste(
      "Continuous variables are median (Q1, Q3); categorical variables are",
      "n (%), unless otherwise indicated. Missing rows show counts."
    )
  )

save_baseline_docx(
  table2,
  path = file.path(dirs$tables, "table_2.docx"),
  abbreviations = paste0(
    "Abbreviations: GCS, Glasgow Coma Scale; ICU, intensive care unit; ",
    "IQR, interquartile range; LOS, length of stay."
  )
)
cat("Table 2 written:", file.path(dirs$tables, "table_2.docx"), "\n")

table2


# ---- 3. eTables 2-5 — Baseline characteristics stratified by primary binary contrast ----


# section: etable-helper

# ---------------------------------------------------------------------------
# What this step does: factor out the stratified-Table-1 (eTable) logic so
# we can call it once per primary binary contrast.
# Why: SAP Section 14.2 specifies one stratified eTable per primary binary
# contrast (race / sex / age / language), each with SMD between groups.
# DRY pattern keeps the four eTables structurally identical and follows the
# Skill table1-generator template (add_overall -> add_n -> add_difference
# everything ~ "smd" -> modify_column_hide(conf.low) -> modify_header SMD ->
# Word AutoFit docx).
# Stat note: continuous variables use median (IQR) rather than the Skill
# default mean (SD) because ICU outcomes (LOS, SOFA, ISS) are right-skewed.
# ---------------------------------------------------------------------------
build_etable_smd <- function(prepared_data, by_col, caption = NULL,
                             docx_path, abbreviations) {
  by_sym <- rlang::sym(by_col)
  etable_yes_vars <- intersect(binary_yes_vars, names(prepared_data))
  tbl <- gtsummary::tbl_summary(
    data = prepared_data,
    by = !!by_sym,
    missing = "no",
    statistic = list(
      gtsummary::all_continuous()  ~ "{median} ({p25}, {p75})",
      gtsummary::all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      gtsummary::all_continuous()  ~ c(1, 1),
      gtsummary::all_categorical() ~ c(0, 1)
    ),
    type = list(
      dplyr::any_of(c("Male, n (%)", binary_yes_vars)) ~ "dichotomous"
    ),
    value = list(
      dplyr::any_of("Male, n (%)") ~ "Male",
      dplyr::any_of(etable_yes_vars) ~ "Yes"
    )
  ) |>
    gtsummary::add_overall() |>
    gtsummary::add_n(statistic = "{N_nonmiss} / {N_obs} ({p_nonmiss}%)") |>
    gtsummary::add_difference(gtsummary::everything() ~ "smd") |>
    gtsummary::modify_column_hide(columns = "conf.low") |>
    gtsummary::remove_abbreviation() |>
    gtsummary::modify_header(
      label                       ~ "**Variable**",
      gtsummary::all_stat_cols()  ~ "**{level}**\nn = {n}",
      estimate                    ~ "**SMD**"
    ) |>
    gtsummary::bold_labels() |>
    gtsummary::modify_footnote(
      gtsummary::all_stat_cols() ~ paste(
        "Continuous variables are median (Q1, Q3); categorical variables are",
        "n (%), unless otherwise indicated."
      ),
      estimate ~ "Standardized mean difference (SMD)."
    )

  if (!is.null(caption)) {
    tbl <- tbl |> gtsummary::modify_caption(caption)
  }

  save_baseline_docx(tbl, path = docx_path, abbreviations = abbreviations)
  tbl
}

# Common abbreviations footer for eTables 2-5 (they share the same analytic
# context variables; only the stratification axis differs).
etable_abbreviations <- paste(
  "Abbreviations: AIS, Abbreviated Injury Scale (ICDPIC-R approximate proxy);",
  "ED, emergency department;",
  "GCS, Glasgow Coma Scale;",
  "ICU, intensive care unit;",
  "ICD, International Classification of Diseases;",
  "ICDPIC-R, ICD Programs for Injury Categorization in R;",
  "IQR, interquartile range;",
  "ISS, Injury Severity Score (ICDPIC-R approximate proxy);",
  "NISS, New Injury Severity Score (ICDPIC-R approximate proxy);",
  "SMD, standardized mean difference;",
  "SOFA, Sequential Organ Failure Assessment (excluding GCS component)."
)



# section: etable-4-race

# eTable 4: stratified by White vs non-White (primary confirmatory contrast)
# Excludes patients with race_unknown == TRUE (per SAP: "race-specific
# inference excludes Unknown/missing").
# NOTE: eTables 2-5 all share the same set of analytic-context variables for
# transparency and inter-stratum comparability (SAP Section 14.2). The only
# difference is which stratification axis is the column header and which
# strata are excluded for "Unknown/missing" handling.
etable2_base <- strict |>
  dplyr::filter(!race_unknown) |>
  dplyr::mutate(race_binary_white_vs_other =
                  forcats::fct_drop(race_binary_white_vs_other))

etable2_data <- dplyr::bind_cols(
  dplyr::select(etable2_base, race_binary_white_vs_other),
  build_stage1_baseline_data(etable2_base)
) |>
  dplyr::select(-`Race/ethnicity, n (%)`)

etable2 <- build_etable_smd(
  prepared_data = etable2_data,
  by_col        = "race_binary_white_vs_other",
  caption       = NULL,
  docx_path     = file.path(dirs$tables, "etable_4.docx"),
  abbreviations = c(
    "Patients with unknown or missing race/ethnicity are excluded.",
    etable_abbreviations
  )
)
etable2



# section: etable-2-sex

# eTable 2: stratified by Sex (Male vs Female)
etable3_base <- strict |>
  dplyr::mutate(sex_stratum =
                  forcats::fct_recode(sex, "Male" = "M", "Female" = "F"))

etable3_data <- dplyr::bind_cols(
  dplyr::select(etable3_base, sex_stratum),
  build_stage1_baseline_data(etable3_base)
) |>
  dplyr::select(-`Male, n (%)`)

etable3 <- build_etable_smd(
  prepared_data = etable3_data,
  by_col        = "sex_stratum",
  caption       = NULL,
  docx_path     = file.path(dirs$tables, "etable_2.docx"),
  abbreviations = etable_abbreviations
)
etable3



# section: etable-3-age

# eTable 3: stratified by Age (≥75 vs <75)
etable4_base <- strict |>
  dplyr::mutate(age_binary_ge75 = forcats::fct_recode(age_binary_ge75, "≥75" = ">=75")) |>
  dplyr::select(dplyr::everything())

etable4_data <- dplyr::bind_cols(
  dplyr::select(etable4_base, age_binary_ge75),
  build_stage1_baseline_data(etable4_base)
) |>
  dplyr::select(-`Age, years`, -`Age group, n (%)`)

etable4 <- build_etable_smd(
  prepared_data = etable4_data,
  by_col        = "age_binary_ge75",
  caption       = NULL,
  docx_path     = file.path(dirs$tables, "etable_3.docx"),
  abbreviations = etable_abbreviations
)
etable4



# section: etable-5-language

# eTable 5: stratified by documented language (English vs Non-English preferred)
# Excludes Unknown/missing per SAP: "language-specific inference excludes Unknown".
etable5_base <- strict |>
  dplyr::filter(!language_unknown) |>
  dplyr::mutate(lep_proxy = forcats::fct_drop(lep_proxy))

etable5_data <- dplyr::bind_cols(
  dplyr::select(etable5_base, lep_proxy),
  build_stage1_baseline_data(etable5_base)
) |>
  dplyr::select(-`Documented preferred language, n (%)`)

etable5 <- build_etable_smd(
  prepared_data = etable5_data,
  by_col        = "lep_proxy",
  caption       = NULL,
  docx_path     = file.path(dirs$tables, "etable_5.docx"),
  abbreviations = c(
    "Patients with unknown or missing language are excluded.",
    etable_abbreviations
  )
)
etable5



# section: etable-s11-exclusion

# eTable (S11 clean-exam exclusion, selection transparency): who is dropped by
# the S11 sensitivity (exclude intubated / sedated / on continuous NMB at first
# ICU GCS), and how the excluded subset differs from the retained subset.
# The exclusion is differential across strata (sedation / intubation / NMB
# practice is not random), so S11 must be read as conditional on a non-random,
# stratum-imbalanced subset. This table makes the selection explicit:
#   - composition: the four stratification axes appear as rows, so the Excluded
#     vs Retained columns show which strata are preferentially dropped;
#   - magnitude: the SMD column quantifies how different the two subsets are.
# A per-stratum exclusion-rate line (P[excluded | stratum]) is added as a note.
# NOTE (numbering): the final eTable number is assigned jointly with the
# code-status / WLST eTable in the master revision plan; the descriptive
# filename stem avoids a premature collision with etable_N.docx.
strict <- strict |>
  dplyr::mutate(
    clean_exam_excluded = factor(
      dplyr::if_else(
        initial_gcs_intubated | initial_gcs_sedated | initial_gcs_nmb,
        "Excluded", "Retained"),
      levels = c("Retained", "Excluded"))
  )

# Per-stratum exclusion rates for the footnote (base R for robustness).
excl_rate_lines <- function(d) {
  axes <- c(Sex = "sex", Age = "age_binary_ge75",
            Race = "race_binary_white_vs_other", Language = "lep_proxy")
  out <- character(0)
  for (axis in names(axes)) {
    x  <- d[[axes[[axis]]]]
    ex <- d$clean_exam_excluded == "Excluded"
    keep <- !is.na(x); x <- x[keep]; ex <- ex[keep]
    lvls <- levels(factor(x))
    parts <- vapply(lvls, function(L) {
      n <- sum(x == L); e <- sum(ex[x == L])
      pct <- if (n > 0) sprintf("%.1f%%", 100 * e / n) else "N/A"
      sprintf("%s %d/%d (%s)", L, e, n, pct)
    }, character(1))
    out <- c(out, sprintf("%s: %s", axis, paste(parts, collapse = "; ")))
  }
  out
}
etable_s11_strata_note <- paste0(
  "Excluded by stratum [n excluded / N (%)] — ",
  paste(excl_rate_lines(strict), collapse = " | "), "."
)
cat(etable_s11_strata_note, "\n")

etable_s11_data <- dplyr::bind_cols(
  dplyr::select(strict, clean_exam_excluded),
  build_stage1_baseline_data(strict)
)

etable_s11 <- build_etable_smd(
  prepared_data = etable_s11_data,
  by_col        = "clean_exam_excluded",
  caption       = NULL,
  docx_path     = file.path(dirs$tables, "etable_s11_exclusion_by_stratum.docx"),
  abbreviations = c(
    paste0(
      "S11 clean-exam sensitivity. 'Excluded' = intubated, on a continuous ",
      "sedative infusion, or on continuous neuromuscular blockade at the first ",
      "ICU GCS charttime; 'Retained' = none of these. The excluded subset is ",
      "non-random and differential across strata; S11 estimates are therefore ",
      "conditional on the retained (pharmacologically / airway-unaltered) subset ",
      "and are not extrapolated to the full cohort."
    ),
    etable_s11_strata_note,
    etable_abbreviations
  )
)
etable_s11


# ---- 4. Self-check ----


# section: self-check

# What this step does: verify all Stage-1 table/figure outputs exist and have non-zero size.
# Why: Stages 2-7 chain off of Table 1 / eTable 2-5 narratively; a silent
# failure here would cascade.
expected_outputs <- c(
  file.path(dirs$tables, "table_1.docx"),
  file.path(dirs$tables, "table_2.docx"),
  file.path(dirs$tables, "etable_2.docx"),
  file.path(dirs$tables, "etable_3.docx"),
  file.path(dirs$tables, "etable_4.docx"),
  file.path(dirs$tables, "etable_5.docx"),
  file.path(dirs$tables, "etable_s11_exclusion_by_stratum.docx"),
  file.path(dirs$figures, "figure_1.svg"),
  file.path(dirs$figures, "efigure_4.pdf"),
  file.path(dirs$figures, "efigure_4.png")
)
sizes <- file.info(expected_outputs)$size
chk <- data.frame(file = basename(expected_outputs),
                  exists = !is.na(sizes), size_bytes = sizes)
print(chk)
stopifnot(all(chk$exists), all(chk$size_bytes > 100, na.rm = TRUE))
cat("Stage 1 self-check: PASS\n")


# ---- 5. Summary ----


# section: summary

cat(sprintf("Strict cohort N: %d\n", nrow(strict)))
cat(sprintf("Liberal-only N: %d (rescued by rib-relaxed polytrauma)\n", liberal_only))
cat(sprintf("Primary composite favorable: %s\n",
            fmt_n_pct(sum(strict$primary_composite_favorable_icu_dc, na.rm = TRUE),
                      nrow(strict))))
cat(sprintf("Hospital mortality: %s\n",
            fmt_n_pct(sum(strict$hospital_expire_flag), nrow(strict))))
cat("Outputs: Figure 1 (SVG", if (pdf_ok) "+ PDF + PNG", "), Table 1-2 + eTable 2-5\n")
