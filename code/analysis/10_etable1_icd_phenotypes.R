# GCS2.0 Paper 1 Analysis — Stage 10: eTable 1 ICD phenotype definitions


# PURPOSE
# =======
# Generates eTable 1 (SAP Section 16.2): ICD code lists and phenotype definitions
# used to build the TBI cohort. All codes are drawn directly from
# `code/data_extraction/R/codelists.R`, which is the single source of truth
# for ICD codes and itemids in the GCS2.0 pipeline.

# The table covers eight phenotype groups in the order they appear in the
# analysis pipeline:
#   1. TBI diagnosis (cohort inclusion G3)
#   2. Polytrauma exclusion — strict primary (G6 strict)
#   3. Polytrauma exclusion — liberal sensitivity (G6 liberal)
#   4. Penetrating mechanism classification (Stage 4)
#   5. ICD-coded dementia history (Table 1 descriptive)
#   6. ICD-coded seizure proxy (optional descriptive)
#   7. Head AIS minimum severity and non-TBI competing cause of impaired consciousness (G8-G9 exclusions)
#   8. ICU type whitelist (G5)

# ICD codes are displayed in standard dot-notation for readability, matching the
# MIMIC-IV dotless convention note in codelists.R.

# OUTPUT
# ======
#   output/tables/etable_1.docx


# section: setup

# What: load libraries, resolve project root, register helpers
# Why: here::here() anchors to the .Rproj root so this runs from any
#   working directory (RStudio, Rscript, batch R)
suppressPackageStartupMessages({
  library(dplyr)
  library(flextable)
  library(officer)
})
here::i_am("code/analysis/10_etable1_icd_phenotypes.R")
source(here::here("code/analysis/R/analysis_helpers.R"))
dirs <- out_dirs()


# ---- eTable 1 — ICD code lists and phenotype definitions ----


# section: build-etable1

# What: define the reference table content row-by-row, then build as flextable
# Why: eTable 1 is a structured reference table, not a statistical summary,
#   so it is constructed directly rather than via gtsummary. Flextable
#   supports section-header rows (merged + shaded) needed for clarity.
#
# Terminology rules (SAP Section 18 / memory):
#   - Polytrauma exclusion: "AIS-equivalent ICD proxy", "extracranial AIS ≥3
#     equivalent", "strict primary / liberal sensitivity"
#   - NOT "We calculated AIS from ICD codes"
#   - Patient attributes: "Stratification axes / Sensitive attributes"

# ── Section header marker ─────────────────────────────────────────────────
# Rows with is_section_header == TRUE are styled as merged heading rows.
SECTION <- TRUE
BODY    <- FALSE

rows <- tribble(
  ~is_section_header, ~phenotype,                  ~purpose,
  ~icd9,              ~icd10,                      ~note,

  # ── 1. TBI inclusion ────────────────────────────────────────────────────
  SECTION, "TBI diagnosis (cohort inclusion)", "",
  "", "", "CDC/NCHS TBI morbidity surveillance code groups; any sequence number in hosp_diagnoses_icd or ed_diagnosis",

  BODY, "Skull fracture / skull-facial fracture subgroups", "Cohort inclusion (G3)",
  "800, 801, 803, 804",
  "S02.0, S02.1, S02.8X, S02.80, S02.81, S02.82, S02.91",
  "ICD-9 802 facial fracture codes are not used for cohort entry. ICD-10 excludes S02.83-, S02.84-, and S02.85- orbital wall/orbital fracture codes.",

  BODY, "Intracranial injury",      "Cohort inclusion (G3)",
  "850–853, 854.0–854.1",
  "S06.*",
  "ICD-10-CM S/T injury codes require 7th character A, B, or missing.",

  BODY, "Optic pathway / skull crushing / abuse-related TBI", "Cohort inclusion (G3)",
  "950.1–950.3, 959.01, 995.55",
  "S04.02–S04.04, S07.1, T74.4",
  "S09.90 is not used for cohort entry; it is tracked separately in CDC/NCHS proposed nonfatal TBI indicators.",

  # ── 2. Polytrauma exclusion — strict (primary) ───────────────────────────
  SECTION, "Polytrauma exclusion — strict (primary)", "",
  "", "", "Extracranial AIS-equivalent ICD proxy; not chart-adjudicated AIS. Patients with any code below are excluded from the primary cohort (G6 strict).",

  BODY, "Chest: ≥3 rib fractures (closed)",   "G6 exclusion (strict)",
  "807.03–807.09",
  "S22.41–S22.43",
  "3+ ribs closed fracture; AIS ≥3 equivalent",

  BODY, "Chest: rib fractures (open); flail chest",  "G6 exclusion (strict)",
  "807.1, 807.4",
  "S22.5",
  "Multiple ribs open / flail chest",

  BODY, "Chest: pneumo-/hemothorax",           "G6 exclusion (strict)",
  "860.0–860.5",
  "S27.0–S27.2",
  "Spans AIS 3–4; not relaxed in liberal definition per protocol",

  BODY, "Chest: heart and great-vessel injury","G6 exclusion (strict)",
  "861.*, 901.0–901.3",
  "S26.*, S25.0–S25.4",
  "",

  BODY, "Abdomen",                             "G6 exclusion (strict)",
  "863–868, 902",
  "S36.*, S37.0–S37.3, S35.*",
  "GI tract, solid organs, pelvic organs, abdominal/pelvic vessels",

  BODY, "Pelvis (ring disruption)",            "G6 exclusion (strict)",
  "808.1, 808.3, 808.5, 808.9",
  "S32.1–S32.5, S32.8",
  "Open, unstable, or major pelvic fracture",

  BODY, "Spinal cord injury",                  "G6 exclusion (strict)",
  "806.*, 952.*",
  "S14.0–S14.1, S24.0–S24.1, S34.0–S34.1",
  "Cord injury with or without vertebral fracture",

  BODY, "Extremity: amputation",               "G6 exclusion (strict)",
  "887.*, 897.*",
  "S48, S58, S68, S78, S88, S98",
  "Upper and lower limb amputation",

  BODY, "Extremity: major vascular injury",    "G6 exclusion (strict)",
  "904.*",
  "S45, S55, S65, S75, S85, S95",
  "Extremity great-vessel injury",

  # ── 3. Polytrauma exclusion — liberal (sensitivity) ──────────────────────
  SECTION, "Polytrauma exclusion — liberal sensitivity (rib-relaxed AIS proxy)", "",
  "", "", "Identical to strict except that 3–6 closed rib fracture codes (AIS 3 equivalent) are removed from the exclusion list, allowing those patients to remain in the liberal cohort. All other regions and chest codes (flail, pneumo-/hemothorax, heart, vessels) are unchanged from strict.",

  BODY, "Chest: rib codes relaxed (3–6 ribs, closed)",  "Codes dropped vs strict",
  "807.03–807.06 (dropped)",
  "S22.41 (dropped)",
  "These codes are present in the strict exclusion list but absent from liberal; patients with only these codes remain in the liberal cohort",

  BODY, "All other regions",                   "Same as strict",
  "See strict rows above",
  "See strict rows above",
  "Abdomen, pelvis, spine/cord, extremity, chest (non-rib) codes identical to strict",

  # ── 4. Penetrating mechanism ────────────────────────────────────────────
  SECTION, "Penetrating mechanism classification", "",
  "", "", "A patient is classified as Penetrating if any of the codes below are present in hosp_diagnoses_icd for the index admission. All others are Blunt (default).",

  BODY, "Firearm — external cause",            "Mechanism (penetrating)",
  "E955.0–E955.4, E965.0–E965.4, E985.0–E985.4",
  "W32–W34, X72–X74, X93–X95, Y22–Y24",
  "",

  BODY, "Sharp/stab — external cause",         "Mechanism (penetrating)",
  "E956, E966, E986",
  "X78–X79, X99, Y28–Y29",
  "",

  BODY, "Open intracranial wound",             "Mechanism (penetrating)",
  "851.1*, 852.1*, 853.1*, 854.1*",
  "S06.* co-occurring with S01.*",
  "ICD-10 detected by requiring both S06.* and S01.* in the same admission; no single-code rule is sufficient",

  # ── 5. Dementia history ──────────────────────────────────────────────────
  SECTION, "ICD-coded dementia history (descriptive covariate)", "",
  "", "", "Index-hospitalization ICD proxy. Not pre-injury-adjudicated. Reported as 'ICD-coded dementia history' in text and tables.",

  BODY, "Dementia syndromes",                  "Table 1 descriptive",
  "290.*, 294.1, 331.0–331.2",
  "F00–F03, G30, G31.0, G31.1, G31.83",
  "Alzheimer's, vascular, frontotemporal, Lewy body, other dementia; G31.84 (mild cognitive impairment) not included",

  # ── 6. Seizure proxy ────────────────────────────────────────────────────
  SECTION, "ICD-coded seizure proxy (optional descriptive)", "",
  "", "", "Index-hospital ICD proxy. Onset timing cannot be determined from ICD codes alone. Reported as 'ICD-coded seizure proxy' if included.",

  BODY, "Seizure / convulsions",               "Optional descriptive",
  "780.39, 345.*",
  "R56.*, G40.*, F44.5",
  "780.39 = other convulsions; 345.* = epilepsy; F44.5 = dissociative (psychogenic) seizures",

  # ── 7. Head AIS minimum severity + non-TBI competing cause ──────────────
  SECTION, "Head AIS minimum severity and non-TBI competing cause of impaired consciousness (G8-G9 exclusions)", "",
  "", "", "G8 excludes Head AIS 1 by the ICDPIC-R approximate proxy. G9 applies ED diagnoses only, any ED seq_num, among remaining Head AIS 2 stays. Hospital diagnoses are not used for G9. Seizure, convulsion, and epilepsy codes are intentionally excluded because they may be TBI consequences.",

  BODY, "Head AIS 1", "G8 exclusion",
  "ICDPIC-R approximate Head AIS = 1",
  "ICDPIC-R approximate Head AIS = 1",
  "Minor head-injury proxy; excluded from the ICU TBI analytic cohort after Head AIS derivation",

  BODY, "Alcohol-related intoxication/withdrawal/toxicity", "G9 exclusion",
  "291.*, 303.0*, 305.0*, 980.*",
  "F10.12*, F10.22*, F10.23*, F10.92*, F10.93*, T51*",
  "ICD-10 T51 requires active/initial encounter when a 7th character is present",

  BODY, "Glycemic, endocrine, electrolyte, uremic, and encephalopathy causes", "G9 exclusion",
  "250.1*, 250.2*, 250.3*, 251.0-251.2, 275.42, 276.0-276.2, 348.1, 348.30, 348.31, 348.39, 586, 790.29, 242.91, 255.41",
  "E08/E09/E10/E11/E13 .0/.1/.65, E16.0-E16.2, E83.52, E87.0-E87.2, G92*, G93.1, G93.4*, N19, R73.9, E03.5, E05.5, E27.2",
  "Renal failure is represented conservatively by ICD-9 586 and ICD-10 N19",

  BODY, "Drug poisoning", "G9 exclusion",
  "960-979",
  "T36-T50 with poisoning intent character 1-4",
  "ICD-10 poisoning codes require active/initial encounter when a 7th character is present",

  BODY, "Hypoxia, respiratory failure, and aspiration pneumonitis", "G9 exclusion",
  "507.0, 518.51, 518.81, 518.82, 518.84",
  "J96.0*, J96.2*, J69.0, R09.02",
  "",

  BODY, "Sepsis, shock, and hypotension", "G9 exclusion",
  "038.*, 995.91, 995.92, 785.5*, 458.9",
  "A40.*, A41.*, R65.2*, R57.*, I95.9",
  "",

  BODY, "Nontraumatic cerebrovascular event or malignant brain tumor", "G9 exclusion",
  "430, 431, 432.*, 433.*1, 434.*1, 436, 191.*, 198.3",
  "I60.*, I61.*, I62.*, I63.*, I64, C71.*, C79.31",
  "ICD-9 433/434 require fifth digit 1, indicating infarction",

  # ── 8. ICU type whitelist ────────────────────────────────────────────────
  SECTION, "ICU type whitelist (cohort eligibility, G5)", "",
  "", "", "first_careunit values from icu_icustays eligible for cohort inclusion. Validated against the live MIMIC-IV 3.1 database (2026-05-18). Values are exact strings from the database.",

  BODY, "Trauma SICU (TSICU)",                 "G5 whitelist",
  "—", "—", "~10,474 stays",
  BODY, "Surgical ICU (SICU)",                 "G5 whitelist",
  "—", "—", "~13,009 stays",
  BODY, "Medical ICU (MICU)",                  "G5 whitelist",
  "—", "—", "~20,703 stays",
  BODY, "Medical/Surgical ICU (MICU/SICU)",    "G5 whitelist",
  "—", "—", "~15,449 stays; combined unit fulfilling both MICU and SICU functions",
  BODY, "Neuro Surgical ICU (Neuro SICU)",     "G5 whitelist",
  "—", "—", "~1,751 stays"
)

# Convert tibble: ensure all character columns
rows <- rows |> mutate(across(everything(), as.character))



# section: format-etable1

# What: build flextable with section-header rows merged across all columns,
#   body rows styled in 9pt Times New Roman, autofit Word column widths,
#   and a footnote with abbreviations.
# Why: matches the formatting conventions of eTable 2-5 and follows the
#   table1-generator skill template.
# Methodology note: flextable::merge_h() + bg() give the merged grey-shaded
#   section headers; autofit() + set_table_properties() trigger Word AutoFit.

col_names <- c("phenotype", "purpose", "icd9", "icd10", "note")
display_headers <- c(
  "Phenotype / Item",
  "Use in Analysis",
  "ICD-9-CM",
  "ICD-10-CM",
  "Notes"
)

# Separate section-header rows from body rows
body_rows    <- rows |> filter(is_section_header == "FALSE") |>
  select(all_of(col_names))
section_rows <- rows |> filter(is_section_header == "TRUE")

# Build display data frame: interleave section headers with body rows.
# We track the order by row index in the original `rows` tibble.
rows_indexed <- rows |> mutate(.row_idx = row_number())

# Build flextable input: add a marker column `is_hdr`
display_df <- rows_indexed |>
  select(is_section_header, all_of(col_names)) |>
  rename(is_hdr = is_section_header)

# For section-header rows, collapse all content into phenotype and blank others
display_df <- display_df |>
  mutate(
    purpose = if_else(is_hdr == "TRUE", "", purpose),
    icd9    = if_else(is_hdr == "TRUE", "", icd9),
    icd10   = if_else(is_hdr == "TRUE", "", icd10),
    note    = if_else(is_hdr == "TRUE", note, note)  # keep notes for section rows
  )

# ── Build the flextable ───────────────────────────────────────────────────
hdr_row_indices <- which(display_df$is_hdr == "TRUE")

ft_data <- display_df |> select(all_of(col_names))

ft <- flextable(ft_data) |>
  set_header_labels(
    phenotype = "Phenotype / Item",
    purpose   = "Use in Analysis",
    icd9      = "ICD-9-CM",
    icd10     = "ICD-10-CM",
    note      = "Notes"
  )

# Section header rows: merge all cells, shade grey, bold
for (i in hdr_row_indices) {
  ft <- ft |>
    merge_at(i = i, j = 1:5, part = "body") |>
    bg(i = i, bg = "#D9D9D9", part = "body") |>
    bold(i = i, part = "body") |>
    fontsize(i = i, size = 9, part = "body")
}

# Global body formatting
ft <- ft |>
  font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 9, part = "body") |>
  fontsize(size = 9, part = "header") |>
  bold(part = "header") |>
  align(j = 1, align = "left",   part = "body") |>
  align(j = 2, align = "left",   part = "body") |>
  align(j = 3, align = "left",   part = "body") |>
  align(j = 4, align = "left",   part = "body") |>
  align(j = 5, align = "left",   part = "body") |>
  align(align = "left",          part = "header") |>
  autofit() |>
  set_table_properties(layout = "autofit") |>
  add_footer_lines(paste0(
    "Abbreviations: AIS = Abbreviated Injury Scale (used here as an ICD-based proxy, not chart-adjudicated); ",
    "CDC = Centers for Disease Control and Prevention; ",
    "ED = Emergency Department; ",
    "GCS = Glasgow Coma Scale; ",
    "G3–G10 = cohort gate numbers (see Methods); ",
    "ICU = Intensive Care Unit; ",
    "ICD = International Classification of Diseases; ",
    "MICU = Medical Intensive Care Unit; ",
    "SICU = Surgical ICU; ",
    "TBI = Traumatic Brain Injury; ",
    "TSICU = Trauma Surgical ICU. ",
    "ICD codes follow MIMIC-IV dotless storage convention in the database; ",
    "standard dot-notation is used here for readability. ",
    "Polytrauma exclusion codes are an AIS-equivalent ICD proxy and are not equivalent to chart-adjudicated AIS scores."
  ))

ft



# section: save-etable1

# What: save eTable 1 as DOCX to output/tables/etable_1.docx
# Why: matches the output convention for eTables 2-9 (all saved to
#   output/tables/ as .docx for journal submission).
out_path <- file.path(dirs$tables, "etable_1.docx")
flextable::save_as_docx(ft, path = out_path)
cat("Saved:", out_path, "\n")
cat("Rows in table:", nrow(ft_data), "\n")



# section: update-artifacts-index

# What: append eTable 1 to the manuscript artifacts index so the assembly
#   scripts (07_manuscript_assembly.R, 08_publication_outputs.R) track it.
# Why: manuscript_artifacts_index.csv is the authoritative list of all
#   output files; omitting eTable 1 would leave it untracked.
index_path <- file.path(dirs$reports, "manuscript_artifacts_index.csv")

if (file.exists(index_path)) {
  idx <- read.csv(index_path, stringsAsFactors = FALSE)

  # Remove any prior eTable 1 row to avoid duplicates on re-run
  idx <- idx[!grepl("etable_1\\.docx", idx$filename), ]

  new_row <- data.frame(
    filename = "etable_1.docx",
    path     = normalizePath(out_path, mustWork = FALSE),
    size_kb  = round(file.size(out_path) / 1024, 1),
    mtime    = format(file.mtime(out_path), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    kind     = "table_docx",
    section  = "Supplement / eTable 1 (ICD code lists and phenotype definitions)",
    stringsAsFactors = FALSE
  )
  idx <- rbind(new_row, idx)
  write.csv(idx, index_path, row.names = FALSE, quote = TRUE)
  cat("Updated artifacts index:", index_path, "\n")
}



# section: self-check

# What: verify the expected output file exists
stopifnot(file.exists(file.path(dirs$tables, "etable_1.docx")))
cat("Self-check passed: etable_1.docx exists\n")
