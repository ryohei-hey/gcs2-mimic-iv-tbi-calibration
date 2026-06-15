# =============================================================================
# code/data_extraction/R/helpers.R
# Utility functions for the GCS2.0 extraction pipeline.
# =============================================================================
# Purpose:
#   Reusable, side-effect-free utilities used across Stages 1-5. These
#   functions are intentionally written so that they can be unit-tested in
#   isolation (each one takes plain R data frames or vectors as input and
#   does not touch the database directly).
#
# Authority:
#   - docs/brainstorming/paper1_concept.md  (cohort + clinical specification)
#   - protocol/dataextraction_plan.md       (implementation specification)
#
# Sections:
#   1. Stratification axis recoding (race / age / sex / language)
#   2. Window / time helpers
#   3. GCS / untestable / communication-context classifiers
#   4. Complete-triplet pool (same-charttime OR ±30 min synthesis)
#   5. LOCF for landmark daily
#   6. Landmark favorable derivation
#
# Style:
#   - Use `pkg::fn()` inline rather than `library(pkg)` to avoid env pollution.
#   - Required packages: dplyr, lubridate, zoo (for LOCF), DBI, duckdb.
# =============================================================================


# -----------------------------------------------------------------------------
# 1. Stratification axis recoding
#    paper1_concept.md Section 5 (4 sensitive attributes)
# -----------------------------------------------------------------------------

#' Recode `admissions.race` (MIMIC-IV raw) into 5-category + Unknown.
#'
#' MIMIC-IV uppercase race strings observed (2026-05-18 DB inspect):
#'   WHITE*    -> "White"     (WHITE, WHITE - OTHER EUROPEAN, WHITE - RUSSIAN,
#'                              WHITE - EASTERN EUROPEAN, WHITE - BRAZILIAN)
#'   BLACK*    -> "Black"     (BLACK/AFRICAN AMERICAN, BLACK/CAPE VERDEAN,
#'                              BLACK/CARIBBEAN ISLAND, BLACK/AFRICAN)
#'   HISPANIC* -> "Hispanic"  (HISPANIC OR LATINO, HISPANIC/LATINO - *)
#'   ASIAN*    -> "Asian"     (ASIAN, ASIAN - CHINESE, ASIAN - ASIAN INDIAN,
#'                              ASIAN - KOREAN, ASIAN - SOUTH EAST ASIAN)
#'   UNKNOWN / UNABLE TO OBTAIN / PATIENT DECLINED TO ANSWER -> "Unknown"
#'   everything else (OTHER, PORTUGUESE, SOUTH AMERICAN, AMERICAN INDIAN/ALASKA NATIVE,
#'     MULTIPLE RACE/ETHNICITY, NATIVE HAWAIIAN OR OTHER PACIFIC ISLANDER) -> "Other"
#'
#' Note: PORTUGUESE and SOUTH AMERICAN are kept in "Other" per US-census-style
#' classification (Portuguese is not Hispanic; MIMIC keeps SOUTH AMERICAN separate
#' from HISPANIC/LATINO). Discuss in Methods footnote.
#'
#' @param race Raw character vector from `hosp_admissions.race`.
#' @return Character vector ∈ {"White", "Black", "Hispanic", "Asian", "Other", "Unknown"}.
recode_race_5cat <- function(race) {
  r <- toupper(trimws(race))
  dplyr::case_when(
    is.na(r) | r == ""                                  ~ "Unknown",
    r %in% c("UNKNOWN", "UNABLE TO OBTAIN",
             "PATIENT DECLINED TO ANSWER")              ~ "Unknown",
    grepl("^WHITE",    r)                               ~ "White",
    grepl("^BLACK",    r)                               ~ "Black",
    grepl("^HISPANIC", r)                               ~ "Hispanic",
    grepl("^ASIAN",    r)                               ~ "Asian",
    TRUE                                                ~ "Other"
  )
}

#' Binary race recode: White vs non-White, with Unknown -> NA.
#'
#' paper1_concept.md primary binary contrast (Confirmatory tier):
#' "Race = White vs non-White (within known race/ethnicity; Unknown-Missing excluded)"
#'
#' @param race_5cat Output of `recode_race_5cat()`.
#' @return Character vector ∈ {"White", "non-White", NA}.
recode_race_binary_white_vs_other <- function(race_5cat) {
  dplyr::case_when(
    race_5cat == "White"   ~ "White",
    race_5cat == "Unknown" ~ NA_character_,
    TRUE                   ~ "non-White"
  )
}

#' Flag for Unknown / Missing race (for `race_unknown` column).
recode_race_unknown <- function(race_5cat) race_5cat == "Unknown"

#' Age group recode (paper1_concept.md Section 5): 18-44 / 45-64 / 65-74 / ≥75.
#'
#' Returns an *ordered* factor for downstream regression / stratification.
recode_age_group_4cat <- function(age) {
  cut(
    age,
    breaks = c(-Inf, 44.5, 64.5, 74.5, Inf),
    labels = c("18-44", "45-64", "65-74", "≥75"),
    right  = TRUE,
    ordered_result = TRUE
  )
}

#' Binary age recode: ≥75 vs <75.
#' paper1_concept.md primary binary contrast: "Age = ≥75 vs <75".
recode_age_binary_ge75 <- function(age) {
  factor(ifelse(age >= 75, "≥75", "<75"), levels = c("<75", "≥75"))
}

#' 3-category language recode: English / Non-English / Unknown-Missing.
#'
#' MIMIC-IV `admissions.language` is mixed-case (e.g., "English", "Spanish", "Other", NA).
#' protocol/dataextraction_plan.md L508/L516 operational definition:
#'   - "ENGLISH" (case-insensitive)                          -> "English preferred"
#'   - any other known nonmissing value                      -> "Non-English preferred"
#'   - NA / "" / "?" / "UNKNOWN" / "UNABLE TO OBTAIN"
#'     / "PATIENT DECLINED" / "PATIENT DECLINED TO ANSWER"   -> "Unknown-Missing"
#'
#' @param language Raw character vector from `hosp_admissions.language`.
#' @return Character vector ∈ {"English preferred", "Non-English preferred", "Unknown-Missing"}.
recode_language_3cat <- function(language) {
  l <- toupper(trimws(language))
  dplyr::case_when(
    is.na(l) | l %in% c("", "?", "UNKNOWN",
                        "UNABLE TO OBTAIN",
                        "PATIENT DECLINED",
                        "PATIENT DECLINED TO ANSWER")    ~ "Unknown-Missing",
    l == "ENGLISH"                                       ~ "English preferred",
    TRUE                                                  ~ "Non-English preferred"
  )
}

#' Flag for Unknown / Missing language.
#'
#' @return Logical vector; TRUE when `recode_language_3cat()` -> "Unknown-Missing".
recode_language_unknown <- function(language) {
  recode_language_3cat(language) == "Unknown-Missing"
}

#' LEP proxy recode: documented Non-English preferred indicator within known language.
#'
#' protocol/dataextraction_plan.md L517: within known language values,
#' `lep_proxy` is a Non-English preferred indicator; for Unknown-Missing
#' language it is set to NA (missing).
#'
#' @param language Raw character vector from `hosp_admissions.language`.
#' @return Character vector ∈ {"English preferred", "Non-English preferred", NA}.
recode_lep_proxy <- function(language) {
  three <- recode_language_3cat(language)
  dplyr::if_else(three == "Unknown-Missing", NA_character_, three)
}


# -----------------------------------------------------------------------------
# 2. Window / time helpers
# -----------------------------------------------------------------------------

#' Check if `charttime` is within ±half_width_minutes of `anchor`.
#'
#' Vectorized over `charttime` (and `anchor` if vector).
within_window <- function(charttime, anchor, half_width_minutes) {
  diff_min <- as.numeric(difftime(charttime, anchor, units = "mins"))
  !is.na(diff_min) & abs(diff_min) <= half_width_minutes
}

#' Day landmark time generator.
#'
#' paper1_concept.md: landmark Day k = `icustays.intime + k * 24h`.
#' Window for matching = ±12h non-overlapping.
landmark_time <- function(intime, day_n) {
  intime + lubridate::dhours(24 * day_n)
}


# -----------------------------------------------------------------------------
# 3. GCS / untestable / communication context classifiers
# -----------------------------------------------------------------------------

#' Detect intubation / tracheostomy indicator embedded in GCS value text.
#'
#' MIMIC-IV `chartevents.value` for itemid 223900 (Verbal) carries the literal
#' text `'No Response-ETT'` (~785k rows) and `'1.0 ET/Trach'` (legacy MIMIC-III
#' style; rare in MIMIC-IV but kept for safety). protocol/dataextraction_plan.md
#' L299 dictionary: 'No Response-ETT', '1.0 ET/Trach', 'ETT', 'ET/Trach',
#' 'trach', 'intubat*'.
#'
#' @return Logical vector; TRUE indicates the text encodes intubation/trach.
is_intubation_value_text <- function(value_text) {
  v <- toupper(trimws(value_text))
  !is.na(v) & grepl(
    "(\\bETT\\b|ET[ /-]?TRACH|TRACH(EOSTOMY)?|NO RESPONSE[- ]?ETT|INTUBAT)",
    v
  )
}

#' Detect generic untestable indicator embedded in any GCS value text.
#'
#' protocol/dataextraction_plan.md L300 dictionary (case-insensitive):
#'   "not able to score", "unable", "unable to assess", "cannot assess",
#'   "not assessed", "UTA", "patient unable", "other/remarks".
#' Used by Stage 2 to mark a component as untestable independent of intubation.
#'
#' @return Logical vector; TRUE indicates the text encodes "untestable".
is_untestable_value_text <- function(value_text) {
  v <- toupper(trimws(value_text))
  !is.na(v) & grepl(
    paste0(
      "NOT ABLE TO SCORE|",
      "UNABLE TO ASSESS|CANNOT ASSESS|NOT ASSESSED|",
      "PATIENT UNABLE|\\bUNABLE\\b|",
      "\\bUTA\\b|",
      "OTHER/REMARKS"
    ),
    v
  )
}

#' Classify untestable_reason for a GCS measurement (Fix 7, 3-value scheme).
#'
#' protocol/dataextraction_plan.md L290 / L303:
#'   untestable_reason ∈ {'intubation', 'sedation_context', 'other'}.
#' Priority: intubation > sedation_context > other.
#' Returns NA when `has_untestable = FALSE` (i.e., the measurement is testable).
#'
#' @param intubated_at_time Logical: ventilation derived (InvasiveVent) at charttime
#'                          OR raw value text matches `is_intubation_value_text()`.
#' @param sedated_at_time   Logical: continuous sedation / analgesia active at charttime.
#' @param has_untestable    Logical: at least one of E/V/M was untestable.
#' @return Character ∈ {"intubation", "sedation_context", "other", NA}.
classify_untestable_reason <- function(intubated_at_time, sedated_at_time, has_untestable) {
  dplyr::case_when(
    !has_untestable     ~ NA_character_,
    intubated_at_time   ~ "intubation",
    sedated_at_time     ~ "sedation_context",
    TRUE                ~ "other"
  )
}

#' Classify communication_context (Fix 7, descriptive only).
#'
#' Priority: documented_aphasia > language_proxy > none.
#' This column is *descriptive* — it does NOT feed into untestable_reason.
#'
#' @param documented_aphasia      Logical: raw chart text confirms aphasia (e.g., notes).
#' @param language_proxy_active   Logical: `lep_proxy == "Non-English preferred"`
#'                                AND verbal score is None/low at this measurement.
#' @return Character ∈ {"documented_aphasia", "language_proxy", "none"}.
classify_communication_context <- function(documented_aphasia, language_proxy_active) {
  dplyr::case_when(
    documented_aphasia      ~ "documented_aphasia",
    language_proxy_active   ~ "language_proxy",
    TRUE                    ~ "none"
  )
}

#' 5-state neurologic state classifier for landmark daily.
#'
#' paper1_concept.md: state occupancy = alive_gcs_13_15 / alive_gcs_3_12 /
#' dead / discharged_alive / no_record.
#'
#' @param observed          Logical (row is observed).
#' @param gcs_total         Integer GCS total (NA if not observed).
#' @param unobserved_reason Character (NA if observed).
#' @return Character ∈ the 5-value set above.
classify_neurologic_state <- function(observed, gcs_total, unobserved_reason) {
  dplyr::case_when(
    observed & gcs_total >= 13                          ~ "alive_gcs_13_15",
    observed & gcs_total <  13                          ~ "alive_gcs_3_12",
    !observed & unobserved_reason == "died"             ~ "dead",
    !observed & unobserved_reason == "discharged_alive" ~ "discharged_alive",
    !observed & unobserved_reason == "no_record"        ~ "no_record",
    TRUE                                                ~ NA_character_
  )
}


# -----------------------------------------------------------------------------
# 4. Complete-triplet pool (same-charttime OR ±30 min synthesis)
# -----------------------------------------------------------------------------

#' Build a pool of "complete GCS triplets" honouring the ±30 min spec.
#'
#' Stage 1 (cohort gate G8) and Stage 2 (Initial GCS) accept a complete triplet
#' if either (a) E/V/M are charted at the same `charttime`, or (b) the three
#' components are charted within a `span_min`-minute window (default 30 min)
#' anchored to one E row. Stage 3 originally only used (a), which silently
#' dropped landmark / ICU-discharge / max-GCS candidates whose components were
#' a few minutes apart. This helper produces the same pool used by Stage 1/2,
#' so downstream Stage 3 derivations stay consistent with the cohort spec.
#'
#' Pool semantics:
#'   - Same-charttime triplets are taken verbatim from `gcs_serial`.
#'   - For each E row that is NOT part of a same-charttime triplet, we look
#'     across the entire stay for the V row and M row closest in time. If the
#'     maximum span across {E, V, M} is ≤ `span_min`, we synthesize one
#'     triplet row anchored at the earliest of the three timestamps
#'     (matching Stage 2's `find_initial_triplet()` convention).
#'   - When a synthesized row collides with a same-charttime row at the same
#'     `(stay_id, charttime)`, the same-charttime row wins.
#'   - `untestable_reason` is preserved verbatim for same-charttime rows. For
#'     synthesized rows, the component-level intubation / sedation context is
#'     not perfectly defined (the three flags may differ across the three
#'     source rows), so we set `untestable_reason = "other"` whenever any
#'     component is untestable and NA otherwise. Stage 3 outputs do not write
#'     `untestable_reason` to disk, so this approximation is harmless for the
#'     published schema; analyses that care about untestable subtyping should
#'     use the `gcs2_serial.parquet` row-level reason instead.
#'
#' @param gcs_serial Tibble/data.frame with columns
#'   `stay_id`, `charttime`, `gcs_eye`, `gcs_verbal`, `gcs_motor`, `gcs_total`,
#'   `gcs_eye_untestable`, `gcs_verbal_untestable`, `gcs_motor_untestable`,
#'   `gcs_has_untestable`, `untestable_reason`.
#' @param span_min Integer span tolerance in minutes (default 30L).
#' @return Tibble with the same column set plus `triplet_mode`
#'   ∈ {"same_charttime", "30min_span"}.
build_complete_triplet_pool <- function(gcs_serial, span_min = 30L) {
  span_sec <- as.numeric(span_min) * 60

  same_time <- gcs_serial |>
    dplyr::filter(!is.na(.data$gcs_eye) & !is.na(.data$gcs_verbal) &
                  !is.na(.data$gcs_motor)) |>
    dplyr::transmute(
      stay_id, charttime,
      gcs_eye, gcs_verbal, gcs_motor, gcs_total,
      gcs_eye_untestable, gcs_verbal_untestable, gcs_motor_untestable,
      gcs_has_untestable, untestable_reason,
      triplet_mode = "same_charttime"
    )

  eye <- gcs_serial |>
    dplyr::filter(!is.na(.data$gcs_eye)) |>
    dplyr::transmute(stay_id, te = charttime,
                     gcs_eye, gcs_eye_untestable)
  verbal <- gcs_serial |>
    dplyr::filter(!is.na(.data$gcs_verbal)) |>
    dplyr::transmute(stay_id, tv = charttime,
                     gcs_verbal, gcs_verbal_untestable)
  motor <- gcs_serial |>
    dplyr::filter(!is.na(.data$gcs_motor)) |>
    dplyr::transmute(stay_id, tm = charttime,
                     gcs_motor, gcs_motor_untestable)

  if (nrow(eye) == 0 || nrow(verbal) == 0 || nrow(motor) == 0) {
    return(same_time)
  }

  # Exhaustive ±span search anchored at each E row.
  #
  # The earlier per-E "nearest V then nearest M" heuristic missed combinations
  # where the nearest M (relative to E) gave a total span >span_min but a
  # slightly farther M still gave span ≤span_min. To match the protocol's
  # spec exactly we keep ALL (V, M) candidates within ±span_min of E, compute
  # the full E/V/M span, drop rows with span >span_min, and then pick the
  # triplet with the smallest span per E (ties broken by closer V, then M).
  ev <- eye |>
    dplyr::inner_join(verbal, by = "stay_id",
                      relationship = "many-to-many") |>
    dplyr::mutate(dv_sec = abs(as.numeric(tv - te, units = "secs"))) |>
    dplyr::filter(.data$dv_sec <= span_sec)

  evm <- ev |>
    dplyr::inner_join(motor, by = "stay_id",
                      relationship = "many-to-many") |>
    dplyr::mutate(
      dm_sec         = abs(as.numeric(tm - te, units = "secs")),
      t_min          = pmin(te, tv, tm),
      t_max          = pmax(te, tv, tm),
      span_sec_total = as.numeric(t_max - t_min, units = "secs")
    ) |>
    dplyr::filter(.data$dm_sec <= span_sec,
                  .data$span_sec_total <= span_sec) |>
    dplyr::group_by(stay_id, te) |>
    dplyr::arrange(.data$span_sec_total, .data$dv_sec, .data$dm_sec,
                   .by_group = TRUE) |>
    dplyr::slice_head(n = 1) |>
    dplyr::ungroup() |>
    dplyr::transmute(
      stay_id,
      charttime = t_min,
      gcs_eye, gcs_verbal, gcs_motor,
      gcs_total = as.integer(gcs_eye + gcs_verbal + gcs_motor),
      gcs_eye_untestable, gcs_verbal_untestable, gcs_motor_untestable,
      gcs_has_untestable = gcs_eye_untestable | gcs_verbal_untestable |
                            gcs_motor_untestable,
      untestable_reason  = dplyr::if_else(
        gcs_eye_untestable | gcs_verbal_untestable | gcs_motor_untestable,
        "other", NA_character_
      ),
      triplet_mode = "30min_span"
    )

  dplyr::bind_rows(same_time, evm) |>
    dplyr::mutate(.is_synth = .data$triplet_mode != "same_charttime") |>
    dplyr::arrange(stay_id, charttime, .data$.is_synth) |>
    dplyr::group_by(stay_id, charttime) |>
    dplyr::slice_head(n = 1) |>
    dplyr::ungroup() |>
    dplyr::select(-.is_synth)
}


# -----------------------------------------------------------------------------
# 5. LOCF for landmark daily (Fix 3 / S4 sensitivity)
# -----------------------------------------------------------------------------

#' Apply LOCF within each stay for landmark-daily GCS rows.
#'
#' For each `stay_id`, walks `day_n` ascending. For rows where
#'   `observed = FALSE` AND `unobserved_reason == "no_record"`,
#' copy the GCS from the previous observed row (within the same stay).
#' Rows with `unobserved_reason ∈ {"discharged_alive", "died"}` are left NA
#' (post-event LOCF is meaningless).
#'
#' Adds these columns to the input:
#'   `gcs_eye_locf`, `gcs_verbal_locf`, `gcs_motor_locf`, `gcs_total_locf`,
#'   `locf_source_charttime`, `locf_imputed`.
#'
#' @param df A tibble/data.frame with at least:
#'   `stay_id`, `day_n`, `observed`, `unobserved_reason`,
#'   `gcs_eye`, `gcs_verbal`, `gcs_motor`, `gcs_total`, `charttime`.
#'   Need NOT be pre-sorted.
#' @return df with LOCF columns appended.
apply_locf_landmark <- function(df) {
  na_dt <- lubridate::as_datetime(NA)
  df |>
    dplyr::group_by(stay_id) |>
    dplyr::arrange(day_n, .by_group = TRUE) |>
    dplyr::mutate(
      # LOCF source vector: observed values only, else NA → na.locf carries forward
      gcs_eye_locf    = zoo::na.locf(dplyr::if_else(observed, gcs_eye,    NA_integer_),  na.rm = FALSE),
      gcs_verbal_locf = zoo::na.locf(dplyr::if_else(observed, gcs_verbal, NA_integer_),  na.rm = FALSE),
      gcs_motor_locf  = zoo::na.locf(dplyr::if_else(observed, gcs_motor,  NA_integer_),  na.rm = FALSE),
      gcs_total_locf  = zoo::na.locf(dplyr::if_else(observed, gcs_total,  NA_integer_),  na.rm = FALSE),
      locf_source_charttime = zoo::na.locf(
        dplyr::if_else(observed, charttime, na_dt),
        na.rm = FALSE
      ),
      # Mask out rows ineligible for LOCF (post-event: discharged_alive / died)
      .eligible = observed | (!is.na(unobserved_reason) & unobserved_reason == "no_record"),
      gcs_eye_locf          = dplyr::if_else(.eligible, gcs_eye_locf,    NA_integer_),
      gcs_verbal_locf       = dplyr::if_else(.eligible, gcs_verbal_locf, NA_integer_),
      gcs_motor_locf        = dplyr::if_else(.eligible, gcs_motor_locf,  NA_integer_),
      gcs_total_locf        = dplyr::if_else(.eligible, gcs_total_locf,  NA_integer_),
      locf_source_charttime = dplyr::if_else(.eligible, locf_source_charttime, na_dt),
      locf_imputed          = !observed & !is.na(gcs_total_locf)
    ) |>
    dplyr::select(-.eligible) |>
    dplyr::ungroup()
}


# -----------------------------------------------------------------------------
# 6. Landmark favorable derivation (Fix 3: _main / _locf × threshold 13 / 15)
# -----------------------------------------------------------------------------

#' Compute landmark favorable status under one of 4 specifications.
#'
#' paper1_concept.md primary composite: alive AND GCS_total >= threshold (default 13).
#' Four specifications combine (main vs locf) × (threshold 13 vs 15):
#'   _main:        observed -> gcs_total; discharged_alive -> last_pre_discharge total;
#'                 no_record -> NA
#'   _locf:        observed -> gcs_total; discharged_alive -> last_pre_discharge total;
#'                 no_record -> gcs_total_locf
#'
#' Caller pre-computes per-row `gcs_total`, `gcs_total_locf`, `last_pre_discharge_total`,
#' `unobserved_reason`. Function returns the binary favorable column.
#'
#' @param mode      One of "main", "locf".
#' @param threshold Integer threshold (default 13; 15 for S2 sensitivity).
#' @return Logical vector (NA where input is insufficient).
compute_favorable_at_landmark <- function(
  observed,
  unobserved_reason,
  gcs_total,
  gcs_total_locf,
  last_pre_discharge_total,
  mode      = c("main", "locf"),
  threshold = 13L
) {
  mode <- match.arg(mode)
  total <- dplyr::case_when(
    observed                                              ~ gcs_total,
    unobserved_reason == "discharged_alive"               ~ last_pre_discharge_total,
    unobserved_reason == "died"                           ~ NA_integer_,  # dead is unfavorable but encoded separately via observed=FALSE+died
    unobserved_reason == "no_record" & mode == "locf"     ~ gcs_total_locf,
    TRUE                                                   ~ NA_integer_
  )
  # alive AND total >= threshold; "died" -> FALSE (unfavorable); no_record _main -> NA
  alive_and_meets <- !is.na(total) & total >= threshold
  is_dead         <- !is.na(unobserved_reason) & unobserved_reason == "died"
  dplyr::case_when(
    is_dead          ~ FALSE,
    alive_and_meets  ~ TRUE,
    !is.na(total)    ~ FALSE,
    TRUE             ~ NA
  )
}
