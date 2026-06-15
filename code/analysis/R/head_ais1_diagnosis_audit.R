# Audit all diagnosis codes for Head AIS 1 cases excluded by the final
# Head AIS minimum-severity gate.
# Run from project root:
#   Rscript code/analysis/R/head_ais1_diagnosis_audit.R

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
  library(dplyr)
  library(arrow)
  library(readr)
})

project_root <- normalizePath(getwd(), mustWork = TRUE)

if (!nzchar(Sys.getenv("MIMIC_DUCKDB_PATH", unset = ""))) {
  renv_path <- file.path("code", "data_extraction", ".Renviron")
  if (file.exists(renv_path)) readRenviron(renv_path)
}

source(file.path("code", "data_extraction", "R", "db.R"))
source(file.path("code", "data_extraction", "R", "codelists.R"))

out_data_dir <- file.path("output", "data")
out_reports_dir <- file.path("output", "reports")
dir.create(out_reports_dir, showWarnings = FALSE, recursive = TRUE)

head_ais1_path <- file.path(out_reports_dir, "head_ais1_excluded_cases.csv")
if (!file.exists(head_ais1_path)) {
  stop(
    "Missing ", head_ais1_path,
    ". Re-render code/data_extraction/05_assemble.qmd first.",
    call. = FALSE
  )
}
head_ais1 <- readr::read_csv(head_ais1_path, show_col_types = FALSE) |>
  dplyr::select(
    subject_id, hadm_id, stay_id,
    first_careunit,
    initial_gcs_total,
    initial_gcs_intubated,
    intubation_timing_category,
    hospital_expire_flag,
    tbi_icd_codes
  ) |>
  dplyr::mutate(
    ed_hypoxia_flag = NA,
    ed_hypotension_flag = NA,
    sofa_no_gcs = NA_real_,
    icu_los_days = NA_real_
  ) |>
  dplyr::arrange(hadm_id)

stopifnot(nrow(head_ais1) > 0)
hadm_sql <- paste(head_ais1$hadm_id, collapse = ",")

con <- connect_mimic()
on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

tbi_clause_hosp <- tbi_icd_clause("d.icd_code", "d.icd_version")
tbi_clause_ed <- tbi_icd_clause("ed.icd_code", "ed.icd_version")
competing_clause_hosp <- non_tbi_competing_cause_icd_clause("d.icd_code", "d.icd_version")
competing_clause_ed <- non_tbi_competing_cause_icd_clause("ed.icd_code", "ed.icd_version")

hosp_dx <- DBI::dbGetQuery(con, sprintf("
  SELECT
    'hospital' AS diagnosis_source,
    d.subject_id,
    d.hadm_id,
    NULL::INTEGER AS ed_stay_id,
    d.seq_num,
    d.icd_version,
    d.icd_code,
    COALESCE(dd.long_title, '') AS diagnosis_title,
    CASE WHEN %s THEN TRUE ELSE FALSE END AS matches_tbi_entry_definition,
    CASE WHEN %s THEN TRUE ELSE FALSE END AS matches_non_tbi_competing_cause_definition
  FROM hosp_diagnoses_icd d
  LEFT JOIN hosp_d_icd_diagnoses dd
    ON d.icd_code = dd.icd_code
   AND d.icd_version = dd.icd_version
  WHERE d.hadm_id IN (%s)
  ORDER BY d.hadm_id, d.seq_num, d.icd_version, d.icd_code
", tbi_clause_hosp, competing_clause_hosp, hadm_sql))

ed_dx <- DBI::dbGetQuery(con, sprintf("
  SELECT
    'ed' AS diagnosis_source,
    e.subject_id,
    e.hadm_id,
    e.stay_id AS ed_stay_id,
    ed.seq_num,
    ed.icd_version,
    ed.icd_code,
    COALESCE(ed.icd_title, '') AS diagnosis_title,
    CASE WHEN %s THEN TRUE ELSE FALSE END AS matches_tbi_entry_definition,
    CASE WHEN %s THEN TRUE ELSE FALSE END AS matches_non_tbi_competing_cause_definition
  FROM ed_diagnosis ed
  INNER JOIN ed_edstays e
    ON ed.stay_id = e.stay_id
  WHERE e.hadm_id IN (%s)
  ORDER BY e.hadm_id, ed.seq_num, ed.icd_version, ed.icd_code
", tbi_clause_ed, competing_clause_ed, hadm_sql))

all_dx <- dplyr::bind_rows(hosp_dx, ed_dx) |>
  dplyr::left_join(head_ais1, by = c("subject_id", "hadm_id")) |>
  dplyr::arrange(hadm_id, diagnosis_source, seq_num, icd_version, icd_code) |>
  dplyr::relocate(
    subject_id, hadm_id, stay_id, first_careunit,
    initial_gcs_total, initial_gcs_intubated, intubation_timing_category,
    ed_hypoxia_flag, ed_hypotension_flag, sofa_no_gcs, icu_los_days,
    hospital_expire_flag,
    diagnosis_source, ed_stay_id, seq_num, icd_version, icd_code,
    diagnosis_title, matches_tbi_entry_definition,
    matches_non_tbi_competing_cause_definition
  )

collapse_unique <- function(x) {
  x <- sort(unique(stats::na.omit(as.character(x))))
  if (length(x) == 0) NA_character_ else paste(x, collapse = "; ")
}

case_summary <- all_dx |>
  dplyr::mutate(
    code_title = paste0(
      diagnosis_source, " seq ", seq_num, ": ",
      icd_code, " (ICD-", icd_version, ") ",
      diagnosis_title
    )
  ) |>
  dplyr::group_by(
    subject_id, hadm_id, stay_id, first_careunit,
    initial_gcs_total, initial_gcs_intubated, intubation_timing_category,
    ed_hypoxia_flag, ed_hypotension_flag, sofa_no_gcs, icu_los_days,
    hospital_expire_flag
  ) |>
  dplyr::summarise(
    n_hospital_dx = sum(diagnosis_source == "hospital"),
    n_ed_dx = sum(diagnosis_source == "ed"),
    tbi_entry_codes = collapse_unique(icd_code[matches_tbi_entry_definition]),
    ed_non_tbi_competing_codes = collapse_unique(
      icd_code[matches_non_tbi_competing_cause_definition &
                 diagnosis_source == "ed"]
    ),
    hospital_non_tbi_competing_codes = collapse_unique(
      icd_code[matches_non_tbi_competing_cause_definition &
                 diagnosis_source == "hospital"]
    ),
    all_diagnosis_codes = collapse_unique(code_title),
    .groups = "drop"
  ) |>
  dplyr::arrange(hadm_id)

readr::write_csv(
  all_dx,
  file.path(out_reports_dir, "head_ais1_excluded_all_diagnosis_codes_long.csv")
)
readr::write_csv(
  case_summary,
  file.path(out_reports_dir, "head_ais1_excluded_diagnosis_case_summary.csv")
)

md_path <- file.path(out_reports_dir, "head_ais1_excluded_all_diagnosis_codes.md")
md_lines <- c(
  "# Head AIS 1 cases excluded by final Head AIS minimum-severity gate: all diagnosis codes",
  "",
  "Source tables: `hosp_diagnoses_icd` with `hosp_d_icd_diagnoses`, and linked `ed_diagnosis` via `ed_edstays`.",
  "The `matches_tbi_entry_definition` marker uses the CDC/NCHS TBI cohort-entry clause from `codelists.R`.",
  ""
)
for (hid in unique(case_summary$hadm_id)) {
  cs <- case_summary[case_summary$hadm_id == hid, , drop = FALSE]
  dx <- all_dx[all_dx$hadm_id == hid, , drop = FALSE]
  md_lines <- c(
    md_lines,
    sprintf("## hadm_id %s / stay_id %s", cs$hadm_id, cs$stay_id),
    sprintf("- subject_id: %s", cs$subject_id),
    sprintf("- first_careunit: %s", cs$first_careunit),
    sprintf("- initial_gcs_total: %s", cs$initial_gcs_total),
    sprintf("- initial_gcs_intubated: %s", cs$initial_gcs_intubated),
    sprintf("- intubation_timing_category: %s", cs$intubation_timing_category),
    sprintf("- ED hypoxia / hypotension: %s / %s", cs$ed_hypoxia_flag, cs$ed_hypotension_flag),
    sprintf("- SOFA-no-GCS: %s", cs$sofa_no_gcs),
    sprintf("- ICU LOS days: %.2f", cs$icu_los_days),
    sprintf("- TBI-entry code(s): %s", cs$tbi_entry_codes),
    "",
    "| source | seq | ICD | code | TBI entry | non-TBI competing | title |",
    "|---|---:|---:|---|---|---|---|"
  )
  for (i in seq_len(nrow(dx))) {
    md_lines <- c(
      md_lines,
      sprintf(
        "| %s | %s | %s | `%s` | %s | %s | %s |",
        dx$diagnosis_source[i],
        dx$seq_num[i],
        dx$icd_version[i],
        dx$icd_code[i],
        dx$matches_tbi_entry_definition[i],
        dx$matches_non_tbi_competing_cause_definition[i],
        gsub("\\|", "/", dx$diagnosis_title[i])
      )
    )
  }
  md_lines <- c(md_lines, "")
}
writeLines(md_lines, md_path)

cat("Excluded Head AIS 1 cases:", nrow(head_ais1), "\n")
cat("Diagnosis rows:", nrow(all_dx), "\n")
cat("Wrote:\n")
cat(" - ", file.path(out_reports_dir, "head_ais1_excluded_all_diagnosis_codes_long.csv"), "\n", sep = "")
cat(" - ", file.path(out_reports_dir, "head_ais1_excluded_diagnosis_case_summary.csv"), "\n", sep = "")
cat(" - ", md_path, "\n", sep = "")
