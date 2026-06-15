---
title: "GCS2.0 Paper 1 — Codebook for Shared Analytic Dataset"
authors: "Ryohei Yamamoto (GCS2.0 team)"
version: "v0.1 (2026-05-26) — aligned with extraction v0.2"
mimic_iv_version: "MIMIC-IV v3.1"
mimic_iv_ed_version: "MIMIC-IV-ED v2.2"
source_principles: "docs/data_extraction/data_structure_principles.md"
sap: "protocol/analysis_plan.qmd"
---

# GCS2.0 Paper 1 — Codebook for Shared Analytic Dataset

## 0. How to use this codebook

This codebook documents every column in the Parquet artifacts distributed in
`output/data/`. It is the **single reference** co-authors should consult before
running any re-analysis, descriptive table, or sensitivity analysis. Columns are
grouped semantically (Identifiers → Time anchors → Stratification axes → Cohort
flags → Exposure → Outcomes → Covariates → Descriptive → Provenance).

### Conventions used throughout

- **Type** — Arrow logical type as stored in the Parquet file (`double`,
  `int32`, `bool`, `string`, `timestamp[us, tz=UTC]`, `list<string>`).
- **Missing convention** — How the column encodes "unknown / not applicable".
  Some columns use `NA`; some use the literal string `"Unknown-Missing"`; some
  use a paired `_missing` flag (e.g. `sofa_resp` + `sofa_resp_missing`).
- **Use in Paper 1** — `primary` (analytic), `descriptive` (Table 1 / eTable
  only), `qc` (internal verification only, not for the manuscript),
  `stratification axis` (subgroup analysis), `provenance` (audit), `excluded`
  (intentionally not used).
- **Source** — MIMIC-IV / MIMIC-IV-ED table that the column ultimately derives
  from. See `code/data_extraction/` for the SQL.

### DUA reminder

The Parquet files distributed alongside this codebook contain **patient-level
MIMIC-IV records**. Every recipient must have a current PhysioNet credentialed
account and a signed MIMIC-IV DUA. Do not redistribute, post to cloud services
without controlled access, or commit to public Git repositories.

---

## Files in `output/data/`

| File | Granularity | Rows × Cols (approx) | Role |
|---|---|---|---|
| **gcs2_cohort.parquet** | 1 row = 1 patient × 1 hospitalization | ~3,500 × 175 | **Main analytic table** for Paper 1 |
| gcs2_landmark_daily.parquet | 1 row = 1 stay × 1 landmark day (1..14) | ~3,500 × 14 × 23 | Day 1-14 daily GCS / state — Figure 4, eFigure 8, Day 3/7/14 outcomes |
| gcs2_serial.parquet | 1 row = 1 GCS measurement | many | Serial GCS for measurement-vulnerability analyses |
| cohort_ids.parquet | 1 row = 1 candidate stay | wider than analytic cohort | Pre-gate identifier table; trace upstream attrition |
| attrition.parquet | 1 row = 1 gate × stratum | small | Attrition counts per inclusion gate, stratified |
| attrition_figure1.parquet | 1 row = 1 gate (CONSORT view) | small | Figure 1 CONSORT-style flow |
| measurement_vulnerability.parquet | 1 row = stratum × component × status | small | eFigure 2 (untestable patterns by stratum) |
| covariates_cohort.parquet | 1 row = 1 stay | ~3,500 × 67 | Stage-4 covariate sub-table (subset of `gcs2_cohort`) |
| outcomes_cohort.parquet | 1 row = 1 stay | ~3,500 × 34 | Stage-3 outcome sub-table (subset of `gcs2_cohort`) |
| initial_gcs_cohort.parquet | 1 row = 1 stay | ~3,500 × 23 | Stage-2 initial GCS sub-table (subset of `gcs2_cohort`) |
| icu_discharge_gcs_offset_qc.parquet | 1 row = 1 stay | ~3,500 × 11 | QC: ICU-discharge GCS offset from `outtime` |
| setup_resolved_itemids.parquet | 1 row = 1 itemid | small | Provenance: which MIMIC-IV itemids resolved to which concepts |

> **Most co-authors only need `gcs2_cohort.parquet` + `gcs2_landmark_daily.parquet`.**
> The other files are intermediates retained for audit and sensitivity analyses.

---

# 1. `gcs2_cohort.parquet` — Main analytic table

Granularity: **1 row = 1 patient × 1 hospitalization × 1 ICU stay** (first
qualifying ICU stay per `hadm_id` after Gate 7).

## 1.1 Identifiers

| Column | Type | Definition | Source | Use |
|---|---|---|---|---|
| `subject_id` | double | MIMIC-IV patient identifier. | `mimiciv_hosp.patients` | primary |
| `hadm_id` | double | MIMIC-IV hospitalization identifier. | `mimiciv_hosp.admissions` | primary |
| `stay_id` | double | MIMIC-IV ICU stay identifier (= first qualifying ICU stay per `hadm_id`). | `mimiciv_icu.icustays` | primary |

## 1.2 Time anchors (UTC)

All timestamps are stored as `timestamp[us, tz=UTC]`. MIMIC-IV calendar dates are
shifted per the public-release deidentification scheme; only *relative* time
within a patient is interpretable.

| Column | Type | Definition | Source | Use |
|---|---|---|---|---|
| `ed_intime` | timestamp | ED arrival time. | `mimiciv_ed.edstays` | qc |
| `ed_outtime` | timestamp | ED discharge / transfer-out time. | `mimiciv_ed.edstays` | qc |
| `admittime` | timestamp | Hospital admission time. | `mimiciv_hosp.admissions` | qc / provenance |
| `dischtime` | timestamp | Hospital discharge time. | `mimiciv_hosp.admissions` | qc |
| `intime` | timestamp | **ICU admission time** — anchor for `initial_gcs` (±2h) and landmark days (intime + day_n × 24h). | `mimiciv_icu.icustays` | primary (anchor) |
| `outtime` | timestamp | ICU discharge time — anchor for `gcs_icu_discharge_*`. | `mimiciv_icu.icustays` | primary (anchor) |
| `icu_los_days` | double | ICU length of stay (`outtime - intime`) in fractional days. | derived | descriptive |
| `intubation_time` | timestamp | First-in-stay invasive-ventilation initiation time. `NA` if no invasive vent. | derived (`procedureevents` + vent settings) | descriptive |

## 1.3 Demographics & Stratification axes (Paper 1 subgroup axes)

| Column | Type | Values / Definition | Missing convention | Source | Use |
|---|---|---|---|---|---|
| `age` | double | `patients.anchor_age`. **Top-coded at 91** (any patient with `anchor_age = 91` is ≥ 91; exact age above top-coding is **not recoverable**). | never missing | `mimiciv_hosp.patients` | primary, stratification axis |
| `age_topcoded_91` | bool | `TRUE` if `age == 91` (i.e., top-coded). | never missing | derived | qc |
| `age_group_4cat` | string | `"18-44"` / `"45-64"` / `"65-74"` / `">=75"`. Top-coded 91+ falls in `">=75"`. | never missing | derived | stratification axis |
| `age_binary_ge75` | string | `"<75"` / `">=75"`. | never missing | derived | stratification axis |
| `sex` | string | `"M"` / `"F"`. Reference = `"M"`. | never missing in adult cohort | `patients.gender` | stratification axis |
| `race` | string | Raw `admissions.race` value (high cardinality, e.g. `"WHITE - OTHER EUROPEAN"`). | raw values include `"UNKNOWN"` / `"UNABLE TO OBTAIN"` / `""` | `admissions.race` | provenance (do not use raw in models) |
| `race_5cat` | string | `"White"` / `"Black"` / `"Hispanic"` / `"Asian"` / `"Other"` / `"Unknown-Missing"`. Reference = `"White"`. | `"Unknown-Missing"` collects `"UNKNOWN"`, `"UNABLE TO OBTAIN"`, `"PATIENT DECLINED"`, blank, NA. | derived from `race` | stratification axis (exploratory full 5-cat) |
| `race_unknown` | bool | `TRUE` if `race_5cat == "Unknown-Missing"`. | never missing | derived | qc / sensitivity (drop-unknown) |
| `race_binary_white_vs_other` | string | `"White"` / `"non-White"` / `NA` (when `race_unknown`). Reference = `"White"`. | `NA` when race is `"Unknown-Missing"` | derived | stratification axis (confirmatory contrast) |
| `language` | string | Raw `admissions.language` (e.g. `"ENGLISH"`, `"SPANISH"`, `"?"`). | raw values include `"?"` / NULL / blank | `admissions.language` | provenance |
| `language_3cat` | string | `"English preferred"` / `"Non-English preferred"` / `"Unknown-Missing"`. Reference = `"English preferred"`. | `"Unknown-Missing"` collects `"?"`, NULL, blank, `"UNKNOWN"`, etc. | derived | stratification axis |
| `language_unknown` | bool | `TRUE` if `language_3cat == "Unknown-Missing"`. | never missing | derived | qc / sensitivity |
| `lep_proxy` | string | `"English preferred"` / `"Non-English preferred"` / `NA` (when unknown). **LEP = limited English proficiency proxy** (documented preferred language, not measured English proficiency). | `NA` when language is `"Unknown-Missing"` | derived | stratification axis (binary contrast) |
| `insurance` | string | Raw `admissions.insurance` (e.g. `"Medicare"`, `"Medicaid"`, `"Private"`, `"Other"`). | rarely missing | `admissions.insurance` | descriptive (optional SES proxy) |

## 1.4 TBI definition & cohort flags

| Column | Type | Values / Definition | Source | Use |
|---|---|---|---|---|
| `tbi_icd_codes` | list\<string\> | ICD codes (any position) at index hospitalization that satisfied the CDC TBI surveillance case definition. | `diagnoses_icd` | provenance |
| `tbi_source` | string | Which dx position drove eligibility. Values: `"primary"` (rank-1 ICD), `"any"` (rank≥2 only). | derived | descriptive (eTable robustness) |
| `mechanism` | string | `"Blunt"` / `"Penetrating"` / `"Unknown"`. Derived from external-cause ICD codes and open-skull TBI codes. Reference = `"Blunt"`. | `diagnoses_icd` (E-codes / ICD-10 V/W/X/Y; S01/S06 open) | primary / Model 1 covariate / Step 5 subgroup |
| `polytrauma_strict` | bool | `TRUE` if AIS≥3-equivalent ICD proxy in any extracranial body region (chest, abdomen, pelvis, spine, extremity). **Strict exclusion path** for primary cohort. | `diagnoses_icd` + AIS-equivalent code list | excluded from strict cohort |
| `polytrauma_liberal` | bool | `TRUE` if AIS≥4-equivalent ICD proxy (more restrictive cut → fewer exclusions). **Liberal sensitivity path**. | same | excluded from liberal cohort |
| `polytrauma_chest` / `_abdomen` / `_pelvis` / `_spine` / `_extremity` | bool | Per-region AIS-equivalent ICD proxy. | `diagnoses_icd` | descriptive (eTable 1) |
| `cohort_member_strict` | bool | `TRUE` if patient passes **all 8 inclusion gates** including **strict polytrauma exclusion**. **Primary analytic cohort.** | derived | primary (cohort filter) |
| `cohort_member_liberal` | bool | `TRUE` if passes gates with **liberal polytrauma exclusion**. `strict ⊂ liberal`. | derived | sensitivity cohort |
| `first_careunit` | string | First ICU `first_careunit`. Values: `"TSICU"` / `"Neuro ICU"` / `"SICU"` / `"MICU"` (CCU / CSRU already excluded by Gate 5). | `icustays.first_careunit` | descriptive |

> **Terminology note**: throughout, do not call the AIS-equivalent ICD proxy
> "AIS calculated from ICD". The correct phrasing is "AIS-equivalent ICD proxy"
> / "extracranial AIS ≥3 相当". See
> [feedback_ais_proxy_terminology](../memory/feedback_ais_proxy_terminology.md).

## 1.5 Primary exposure — Initial (= First ICU) GCS

Anchor: `intime ± 2h`. Set rule: same-charttime complete E/V/M preferred; else
nearest-to-`intime` triplet within ±30 min.

| Column | Type | Values / Definition | Missing | Use |
|---|---|---|---|---|
| `initial_gcs_eye` | double (1–4) | Eye component. Untestable encoded as 1 (Menon U+1). | NA if no triplet found within ±2h ±30 min | primary exposure |
| `initial_gcs_verbal` | double (1–5) | Verbal component. | same | primary exposure |
| `initial_gcs_motor` | double (1–6) | Motor component. | same | primary exposure |
| `initial_gcs_total` | int32 (3–15) | E + V + M (untestable U → 1 per Menon Table 1). | NA if any component missing | **primary exposure (continuous; modelled with RCS)** |
| `initial_gcs_eye_untestable` | bool | `TRUE` if eye component was untestable (raw text indicated U-equivalent). | never missing on cohort | sensitivity (eFigure 3) |
| `initial_gcs_verbal_untestable` | bool | `TRUE` if verbal untestable (e.g. `"No Response-ETT"`, `"1.0 ET/Trach"`). | same | sensitivity |
| `initial_gcs_motor_untestable` | bool | `TRUE` if motor untestable. | same | sensitivity |
| `initial_gcs_has_untestable` | bool | `TRUE` if any of E/V/M untestable. | never missing | descriptive / sensitivity |
| `initial_gcs_untestable_reason` | string | 3-value category among `"intubation"` / `"sedation_context"` / `"other"`, or `"testable"` if no component untestable. | never missing | eFigure 2 reason breakdown |
| `initial_gcs_communication_context` | string | `"documented_aphasia"` / `"language_proxy"` / `"none"`. Held **separately from untestable** (Menon Rule 2). | never missing | descriptive |
| `initial_gcs_charttime` | timestamp | charttime of the selected triplet. | NA if no triplet | provenance |
| `initial_gcs_offset_from_intime_min` | double | `(initial_gcs_charttime − intime)` in **minutes**. By construction within ±120. | NA if no triplet | qc |
| `initial_gcs_intubated` | bool | `TRUE` if invasive ventilation active within ±30 min of `initial_gcs_charttime`. | never missing | Model 3 covariate input |
| `initial_gcs_sedated` | bool | `TRUE` if sedation infusion / dispense active near initial GCS. | never missing | Model 3 covariate input |
| `initial_gcs_after_ed_outtime` | bool | `TRUE` if `initial_gcs_charttime ≥ ed_outtime` (sanity: initial GCS should be in-ICU). | never missing | qc |
| `initial_gcs_eye_value_text` | string | Raw `chartevents.value` text for eye (kept for untestable-reason parsing audit). | may be NA | provenance |
| `initial_gcs_verbal_value_text` | string | Raw verbal text. | same | provenance |
| `initial_gcs_motor_value_text` | string | Raw motor text. | same | provenance |

## 1.6 Pupillary reactivity (descriptive only)

Held **separately from GCS** per Menon Rule 3. **Not in main analytic pipeline.**

| Column | Type | Definition | Missing | Use |
|---|---|---|---|---|
| `pupil_left_reactive_first` | bool | First charted pupillary reactivity (left), ICU intime ±2h. Binary present-vs-absent reflex parsed from text: `TRUE` = reactive (raw `Brisk` **or** `Sluggish`), `FALSE` = `Non-reactive`/fixed. Sluggish is counted as reactive. | NA if not charted in early ICU | descriptive |
| `pupil_right_reactive_first` | bool | Same (right). | NA | descriptive |
| `pupil_left_size_mm_first` | double | First charted pupil size in mm (left), parsed from the bedside text item (`'3mm'`→3; `'Pinpoint'`→1; `'Fully Dilated'`→8; `'Surgical'`→NA). MIMIC-IV stores bedside pupil size as text (`valuenum` is NULL), so it is parsed from `value`. | NA (incl. Surgical / not charted) | descriptive |
| `pupil_right_size_mm_first` | double | Same (right). | NA | descriptive |
| `pupil_left_size_cat_first` | string | Raw bedside pupil-size category (left), e.g. `"3mm"` / `"Pinpoint"` / `"Surgical"` / `"Fully Dilated"`. Preserves states not represented in the numeric mm column. | NA if not charted | descriptive |
| `pupil_right_size_cat_first` | string | Same (right). | NA | descriptive |
| `pupil_size_surgical_first` | bool | `TRUE` if either eye's first charted pupil size was `"Surgical"` (surgically altered pupil; numeric mm set to NA). | FALSE if neither eye Surgical | descriptive |

## 1.7 Outcomes

### 1.7.1 ICU discharge GCS

Anchor: `outtime` (nearest pre-discharge GCS triplet). Used for the primary
composite.

| Column | Type | Definition | Missing | Use |
|---|---|---|---|---|
| `gcs_icu_discharge_eye` / `_verbal` / `_motor` | double | E/V/M components of the closest-to-`outtime` complete triplet. | NA if survivor has no complete pre-discharge triplet | primary outcome input |
| `gcs_icu_discharge_total` | int32 (3–15) | Sum. | NA if any component missing | **primary outcome input** |
| `gcs_icu_discharge_charttime` | timestamp | charttime of the selected discharge triplet. | NA | provenance |
| `gcs_eye_last_pre_discharge` / `_verbal_` / `_motor_` / `_total_last_pre_discharge` | double / int32 | Last GCS observed at any time before `outtime` (may be incomplete). Used as fallback when discharge triplet is missing. | NA if no GCS recorded during ICU stay | sensitivity / LOCF input |
| `gcs_icu_discharge_missing` | bool | `TRUE` if survivor lacks complete pre-discharge triplet. | never missing | qc / sensitivity recode |

### 1.7.2 Primary composite & landmark outcomes

| Column | Type | Definition | Missing | Use |
|---|---|---|---|---|
| `primary_composite_favorable_icu_dc` | bool / NA | `TRUE` if **alive at ICU discharge AND `gcs_icu_discharge_total ∈ [13,15]`**; `FALSE` if died in ICU OR `gcs_icu_discharge_total ∈ [3,12]`; `NA` if survivor with missing discharge triplet. **Paper 1 primary outcome.** | `NA` allowed | **primary outcome** |
| `primary_composite_favorable_icu_dc_missing_unfav` | bool | Same as above but **survivor-missing → FALSE** (i.e. recoded unfavorable). Pre-registered sensitivity. | never missing | sensitivity |
| `primary_composite_strict_full_recovery` | bool / NA | `TRUE` if alive at discharge AND `gcs_icu_discharge_total == 15`; otherwise FALSE; NA if survivor-missing. | `NA` allowed | sensitivity |
| `favorable_day_3_main` / `_7_main` / `_14_main` | bool / NA | Day 3 / 7 / 14 landmark favorable. `TRUE` if `neurologic_state == "alive_GCS_13_15"`; `FALSE` if `alive_GCS_3_12` or `dead`; **for `discharged_alive` falls back to last pre-discharge GCS**; `NA` for `no_record`. | `NA` allowed | secondary outcome (headline) |
| `favorable_day_3_locf` / `_7_locf` / `_14_locf` | bool | Same as `_main` but with LOCF imputation for `no_record` states (from `gcs2_landmark_daily.gcs_total_locf`). | rarely NA | sensitivity |
| `favorable_day_*_main_strict15` / `_locf_strict15` | bool / NA | `_main` / `_locf` series re-thresholded at **GCS = 15 only** (stricter favorable). | same as parent series | sensitivity |

### 1.7.3 Other outcome components

| Column | Type | Definition | Missing | Use |
|---|---|---|---|---|
| `gcs_max_during_icu` | int32 (3–15) | Maximum GCS Total observed at any time during ICU stay (recovery ceiling). | NA if no GCS recorded | descriptive |
| `icu_expire_flag` | bool | Died during ICU stay (`outtime ≥ deathtime`). | never missing | primary outcome component |
| `hospital_expire_flag` | bool | `admissions.hospital_expire_flag`. | never missing | secondary outcome |
| `dod_30d` | bool | Death within 30 days of `admittime` per `patients.dod`. | never missing (NA→FALSE) | secondary outcome |
| `dod_1y` | bool | Death within 365 days of `admittime`. | same caveat as `dod_30d` | secondary outcome |

> **MIMIC-IV mortality follow-up caveat**: public MIMIC has no per-patient
> censoring date, so `dod_30d` / `dod_1y` are *recorded* mortality, not
> fully-adjudicated follow-up. Patients alive at the public censoring date with
> `dod = NA` are coded `FALSE`.

## 1.8 Case-mix covariates (Models 1–3 / IPW PS inputs)

> **Terminology**: these are **case-mix covariates**, not "confounders". Paper 1
> is a fairness calibration audit, not causal inference. Patient attributes
> (race / sex / age / language) are **stratification axes**, not effect
> modifiers. See [feedback_terminology_no_effect_modifier](../memory/feedback_terminology_no_effect_modifier.md).

### 1.8.1 Comorbidity

| Column | Type | Definition | Missing | Use |
|---|---|---|---|---|
| `charlson_index` | double | Charlson Comorbidity Index from index-hospitalization `diagnoses_icd` via Quan ICD-9/10 mapping. **Not age-adjusted.** Phrased as "ICD-coded comorbidity proxy" — POA flags are not available in MIMIC. | never missing (0 if no qualifying codes) | Model 1 / IPW PS / Table 1 |

### 1.8.2 SOFA-no-GCS (first 24h ICU, 0–20)

Five organ systems excluding CNS. Re-built from raw `chartevents` /
`labevents` / `inputevents` / `outputevents`; cross-checked against
`mimiciv_derived.first_day_sofa`.

| Column | Type | Range | Definition | Missing flag |
|---|---|---|---|---|
| `sofa_no_gcs` | int32 | 0–20 | Sum of the 5 components below. | `sofa_no_gcs_n_missing` |
| `sofa_resp` | int32 | 0–4 | Respiratory (PaO2/FiO2). | `sofa_resp_missing` |
| `sofa_coag` | int32 | 0–4 | Coagulation (platelets). | `sofa_coag_missing` |
| `sofa_liver` | int32 | 0–4 | Liver (bilirubin). | `sofa_liver_missing` |
| `sofa_cv` | int32 | 0–4 | Cardiovascular (MAP / vasopressor dose). | `sofa_cv_missing` |
| `sofa_renal` | int32 | 0–4 | Renal (creatinine / urine output). | `sofa_renal_missing` |
| `sofa_*_missing` | bool | — | `TRUE` if that component's raw inputs were unavailable. Missing component scored as 0 for the total. | — |
| `sofa_no_gcs_n_missing` | int32 | 0–5 | Number of components with `_missing = TRUE`. | — |

Use: **Model 2 / IPW PS / Table 1**. Step 5 sensitivity drops patients with
`sofa_no_gcs_n_missing >= 2`.

### 1.8.3 Measurement context at Initial GCS

| Column | Type | Definition | Use |
|---|---|---|---|
| `sedation_context_at_initial_gcs` | bool | Sedation infusion / recent dispense active at `initial_gcs_charttime`. | Model 3 / IPW PS |
| `analgesic_context_at_initial_gcs` | bool | Same for analgesic. | Model 3 / IPW PS |
| `ed_sedative_analgesic_exposure` | bool | ED pyxis dispense of sedative / analgesic at any point during ED stay. **Dispense proxy, not confirmed administration.** | descriptive |
| `early_icu_sedation_analgesia_flag` | bool | Sedation / analgesia exposure in first 24h ICU (post-`initial_gcs`). | eFigure 2 reason breakdown (not a Model 3 covariate) |
| `sedation_duration_icu_h` | double | Cumulative hours of sedation infusion in ICU. | descriptive |

### 1.8.4 Intubation context

| Column | Type | Definition | Use |
|---|---|---|---|
| `intubation_time` | timestamp | First in-stay invasive-vent initiation (NA if none). | descriptive |
| `intubation_timing_category` | string | `"already_intubated_at_icu_admission"` / `"new_in_icu"` / `"no_invasive_vent_evidence"`. Reference = `"no_invasive_vent_evidence"`. | **Model 3 / IPW PS** |
| `intubation_duration_icu_h` | double | Cumulative hours of invasive ventilation in ICU. | descriptive |

### 1.8.5 ED physiology (descriptive only)

**Not** in Models 1–3 / IPW PS. Used in Table 1 / eTables only.

| Column | Type | Definition | Missing | Use |
|---|---|---|---|---|
| `ed_hypoxia_flag` | bool | `TRUE` if any ED SpO2 < 90%. Missing ED vitals → `FALSE` is **NOT** assumed; `NA` upstream is preserved via `ed_hypoxia_source`. | (see source col) | descriptive |
| `ed_hypotension_flag` | bool | `TRUE` if any ED SBP < 90 mmHg. | same | descriptive |
| `spo2_min_ed` | double | Minimum ED SpO2 (raw value). | NA if no ED SpO2 recorded | descriptive |
| `sbp_min_ed` | double | Minimum ED SBP (raw value). | NA if no ED SBP recorded | descriptive |
| `ed_hypoxia_source` | string | Provenance: `"ed_vitalsign"` / `"missing_ed_vitals"` / etc. | — | qc |
| `ed_hypotension_source` | string | Same for SBP. | — | qc |

## 1.9 Pre-injury / pre-admission characteristics (descriptive only)

| Column | Type | Definition | Use |
|---|---|---|---|
| `anticoagulant_at_admission` | bool | Any anticoagulant on `mimic_ed.medrecon` (preferred) or first-24h `prescriptions` (fallback). | Table 1 |
| `antiplatelet_at_admission` | bool | Same for antiplatelet. | Table 1 |
| `anticoag_parenteral_at_admission` | bool | Sub-category (heparin / LMWH / fondaparinux). | Table 1 |
| `anticoag_warfarin` | bool | Warfarin sub-flag. | Table 1 |
| `anticoag_doac` | bool | DOAC sub-flag (apixaban / rivaroxaban / dabigatran / edoxaban). | Table 1 |
| `antiplatelet_aspirin` | bool | Aspirin sub-flag. | Table 1 |
| `antiplatelet_p2y12` | bool | P2Y12 inhibitor sub-flag (clopidogrel / prasugrel / ticagrelor). | Table 1 |
| `icd_coded_dementia_history` | bool | Index hospitalization ICD-coded dementia (ICD-10 F00-F03 / G30; ICD-9 290.x / 331.0). POA not available → "history proxy". | Table 1 |
| `icd_coded_seizure_proxy` | bool | Index hospitalization seizure-related ICD (post-traumatic seizure proxy). AED exposure alone does **not** count (prophylaxis is common). | Table 1 |

## 1.10 ICDPIC-R AIS / ISS (descriptive only — **excluded from regression**)

Held for Table 1 / eTable 2–5 description. **Not** in Models 1–3 / IPW PS to
avoid over-adjustment by parallel severity indicators.

| Column | Type | Definition |
|---|---|---|
| `head_ais_max` | double | ICDPIC-R `sev_1` (head AIS, max severity). |
| `iss` | double | ICDPIC-R Injury Severity Score (`riss`). |
| `niss` | double | ICDPIC-R New Injury Severity Score. |
| `max_extracranial_ais` | double | `max(sev_2..sev_5)` from ICDPIC-R (= max AIS in non-head regions). |
| `ais_chest` / `_abdomen` / `_pelvis` / `_spine` / `_extremity` | double | Per-region AIS from ICDPIC-R. |

## 1.11 ICU treatment intensity / process-of-care (descriptive only — **NOT covariate**)

SAP §5.7. Time-varying treatments delivered during the index ICU stay, ascertained
**ever/never**. They lie on the GCS→outcome pathway (**mediators**) and are **not**
entered in Models 1–3 / IPW PS; their purpose is describing **differential treatment
intensity across strata** at comparable Initial GCS. Procedures / prescriptions are
linked by `hadm_id`; ICU-module events by `stay_id`. Missing (no record) → `FALSE`.

| Column | Type | Definition | Source | Use |
|---|---|---|---|---|
| `cranial_neurosurgery` | bool | Any craniotomy / craniectomy on the index hospitalization. | `procedures_icd` (ICD-9-PCS 01.23–01.59, 02.02; ICD-10-PCS 00N0/00C0/0093–0097) + `hcpcsevents` CPT (sparse) | descriptive |
| `decompressive_craniectomy` | bool | Labeled subtype (ICD-10-PCS 00N0 Release Brain; ICD-9-PCS 01.25). ⊆ `cranial_neurosurgery`. | `procedures_icd` | descriptive |
| `icp_monitor` | bool | ICP monitoring / neuromonitoring (catheter / bolt / Camino / PbtO2 / EVD) or a recorded ICP value. | `procedures_icd` (01.10/02.21/00H032Z) + `procedureevents` (226124/226474/226475/229518/229521/229519/229520) + `chartevents` (220765/227989) | descriptive |
| `pbto2_monitor` | bool | Brain tissue oxygen monitor (labeled low-frequency subtype). | `procedureevents` 229521 | descriptive |
| `evd_drain` | bool | External / intraventricular drain. | `procedureevents` 226475/229519/229520 + `procedures_icd` 02.21 | descriptive |
| `tracheostomy_icu` | bool | Tracheostomy during the index stay (separate from `intubation_timing_category`). | `procedures_icd` (31.1/31.2x; 0B11) + `procedureevents` 225448/226237 | descriptive |
| `mannitol` | bool | Mannitol administration. | `inputevents` (227531/22098x) + `prescriptions` | descriptive |
| `hypertonic_saline` | bool | 3% / 23.4% NaCl (inhaled / nebulized 3% excluded). | `inputevents` 225161/228341 + `prescriptions` | descriptive |
| `hyperosmolar_therapy` | bool | `mannitol` OR `hypertonic_saline`. | derived | descriptive |
| `neuromuscular_blockade` | bool | Continuous NMB infusion (cisatracurium / vecuronium / rocuronium; rate not null). | `inputevents` 221555/222062/229233 | descriptive |
| `barbiturate_infusion` | bool | Pentobarbital (tier-3 refractory-ICH marker; low frequency). | `inputevents` 225156 | descriptive |
| `antiseizure_med` | bool | Levetiracetam or phenytoin / fosphenytoin. Treatment-side companion to `icd_coded_seizure_proxy`; not confirmed seizure. | `prescriptions` + `inputevents` 228316/227690 | descriptive |
| `temperature_management_device` | bool | Device-based active cooling (Arctic Sun / Alsius / cooling blanket / cold-saline; intravascular catheter). Fan / ice-packs / none excluded. **TTM of any indication — not therapeutic hypothermia.** | `chartevents` 224106 (device values) / 227627–227634 + `procedureevents` 229517 | descriptive |
| `anticoag_reversal` | bool | PCC (Kcentra) or vitamin K (phytonadione). | `prescriptions` | descriptive |
| `systemic_corticosteroid` | bool | Systemic dexamethasone (ophthalmic / topical excluded). Off-guideline-care marker. | `prescriptions` | descriptive |
| `any_cranial_neurosurgical_intervention` | bool | `cranial_neurosurgery` ∪ `icp_monitor` ∪ `evd_drain`. | derived | descriptive (stratified-table primary) |
| `any_ich_directed_medical_therapy` | bool | `hyperosmolar_therapy` ∪ `neuromuscular_blockade` ∪ `barbiturate_infusion`. NMB / barbiturate are not ICP-specific (escalating-care markers). | derived | descriptive (stratified-table primary) |
| `any_antiseizure_med` | bool | = `antiseizure_med`. | derived | descriptive (stratified-table primary) |

## 1.12 Provenance

| Column | Type | Definition |
|---|---|---|
| `mimic_iv_version` | string | E.g. `"v3.1"`. |
| `mimic_iv_ed_version` | string | E.g. `"v2.2"`. |
| `extraction_datetime` | string | ISO timestamp of the build run. |
| `codelists_hash` | string | SHA of the code-lists file (TBI / polytrauma / AIS-equivalent ICD codes). |
| `sql_hash` | string | SHA of the SQL / extraction code. |
| `reference_sql_commit_hash` | string | Git commit hash for the reference SQL repo. |

---

# 2. `gcs2_landmark_daily.parquet`

Granularity: 1 row = 1 stay × 1 landmark day (`day_n ∈ 1..14`). Anchor:
`intime + day_n × 24h`, window ±12h, closest-to-landmark measurement.

| Column | Type | Definition |
|---|---|---|
| `subject_id` / `hadm_id` / `stay_id` | double | Identifiers (link to `gcs2_cohort`). |
| `day_n` | int32 (1–14) | Landmark day. |
| `landmark_time` | timestamp | `intime + day_n × 24h`. |
| `gcs_eye` / `_verbal` / `_motor` / `gcs_total` | double / int32 | Observed GCS at landmark (NA if `observed = FALSE`). |
| `gcs_eye_untestable` / `_verbal_` / `_motor_` / `gcs_has_untestable` | bool | Untestable flags for that landmark's observation. |
| `charttime` | timestamp | Actual charttime of the selected measurement (NA if `observed = FALSE`). |
| `observed` | bool | `TRUE` if a GCS measurement was found within ±12h of `landmark_time`. |
| `unobserved_reason` | string | If `observed = FALSE`: `"dead"` / `"discharged_alive"` / `"no_record"`. |
| `neurologic_state` | string | **5-value state** (per Menon Rule 8): `"alive_GCS_13_15"` / `"alive_GCS_3_12"` / `"dead"` / `"discharged_alive"` / `"no_record"`. **Drives Figure 4 / eFigure 8 state-occupancy plots and the Day 3/7/14 favorable outcomes.** |
| `gcs_eye_locf` / `_verbal_` / `_motor_` / `gcs_total_locf` | double / int32 | LOCF-imputed values when `observed = FALSE` and patient is in-hospital alive (`no_record` state). |
| `locf_source_charttime` | timestamp | charttime of the source measurement used for LOCF. |
| `locf_imputed` | bool | `TRUE` if this row's GCS came from LOCF (not the observation window). |

> **Convention** — `discharged_alive` rows have `observed = FALSE` but are
> **not** missing; the patient simply left the ICU before the landmark.
> Favorable / unfavorable assignment for these rows uses the last pre-discharge
> GCS in `gcs2_cohort` (`gcs_total_last_pre_discharge`), not LOCF.

---

# 3. `gcs2_serial.parquet`

Granularity: 1 row = 1 GCS measurement. Base table for landmark selection and
measurement-vulnerability analyses.

| Column | Type | Definition |
|---|---|---|
| `subject_id` / `hadm_id` / `stay_id` | double | Identifiers. |
| `charttime` | timestamp | Measurement time. |
| `gcs_eye` / `_verbal` / `_motor` / `gcs_total` | double / int32 | Component scores (untestable encoded as 1 per Menon U+1). |
| `gcs_eye_value_text` / `_verbal_` / `_motor_` | string | Raw `chartevents.value` text for the component. **Used for untestable-reason parsing audit and manual clinician validation (~200-case sample).** |
| `gcs_eye_untestable` / `_verbal_` / `_motor_` / `gcs_has_untestable` | bool | Untestable flags. |
| `untestable_reason` | string | 3-value: `"intubation"` / `"sedation_context"` / `"other"` / `"testable"`. |
| `communication_context` | string | `"documented_aphasia"` / `"language_proxy"` / `"none"`. |
| `intubated_at_time` | bool | Invasive ventilation active at this charttime (±30 min). |
| `sedated_at_time` | bool | Sedation infusion / dispense active at this charttime. |
| `analgesic_at_time` | bool | Analgesic exposure at this charttime. |
| `location` | string | `"ED"` / `"Ward"` / `"ICU"` — where the measurement was taken. |

---

# 4. `cohort_ids.parquet`

Granularity: 1 row = 1 candidate stay **before** post-Gate-7 filtering. Includes
gate-by-gate boolean flags. Useful for reconstructing the attrition tree
independently.

Identifiers, time anchors, demographics, polytrauma, and `mechanism_pre`
(pre-cohort mechanism) columns mirror `gcs2_cohort`. The distinctive columns:

| Column | Type | Definition |
|---|---|---|
| `gate_g1_adult` | bool | Age ≥ 18. |
| `gate_g2_ed_route` | bool | Hospitalization had an ED record (`mimic_ed.edstays`). |
| `gate_g3_tbi_icd` | bool | Met CDC TBI ICD case definition at index hospitalization. |
| `gate_g4_icu` | bool | Admitted to any ICU (`icustays` present). |
| `gate_g5_icu_type` | bool | First ICU `first_careunit ∈ {TSICU, Neuro ICU, SICU, MICU}` (CCU / CSRU excluded). |
| `gate_g6_polytrauma_strict` | bool | Did **not** trigger strict-polytrauma exclusion. |
| `gate_g6_polytrauma_liberal` | bool | Did **not** trigger liberal-polytrauma exclusion. |
| `gate_g7_first_stay` | bool | First admission per `subject_id` AND first ICU stay per `hadm_id`. |
| `gate_g8_initial_gcs` | bool | Initial GCS triplet successfully extracted within `intime ± 2h`. |
| `mechanism_pre` | string | Mechanism prior to cohort filtering (may include patients later excluded). |

---

# 5. `attrition.parquet` and `attrition_figure1.parquet`

Long-format tables of inclusion-gate attrition.

`attrition.parquet`:

| Column | Type | Definition |
|---|---|---|
| `gate` | string | Gate name (G1..G8 plus aggregated). |
| `cohort_track` | string | `"strict"` / `"liberal"`. |
| `stratum_type` | string | `"overall"` / `"race_5cat"` / `"sex"` / `"age_group_4cat"` / `"language_3cat"`. |
| `stratum_value` | string | Stratum value (e.g. `"White"`, `"M"`, `"18-44"`). |
| `n` | int32 | N remaining after this gate. |
| `n_lost_at_gate` | int32 | N excluded at this gate. |

`attrition_figure1.parquet` is the CONSORT-flow-ready variant (one row per gate
in display order, with `gate_label` ready for the figure).

---

# 6. `measurement_vulnerability.parquet`

Long-format counts for eFigure 2 (untestable / missing GCS patterns by stratum).

| Column | Type | Definition |
|---|---|---|
| `stratum_type` | string | `"race"` / `"sex"` / `"age"` / `"language"`. |
| `stratum_value` | string | Stratum value. |
| `gcs_component` | string | `"eye"` / `"verbal"` / `"motor"` / `"total"`. |
| `component_status` | string | `"testable"` / `"untestable"` / `"missing"`. |
| `untestable_reason` | string | `"intubation"` / `"sedation_context"` / `"other"` / `"testable"` / `"any"`. |
| `n` | int32 | Count in this cell. |
| `n_total` | int32 | Denominator (stratum total). |
| `pct` | double | `n / n_total × 100`. |

---

# 7. `covariates_cohort.parquet` / `outcomes_cohort.parquet` / `initial_gcs_cohort.parquet`

These are **stage sub-tables** retained for QC and per-stage reproducibility.
Every column in these three files also appears in `gcs2_cohort.parquet` with
**identical semantics** — refer to Section 1 above.

Differences from the unified table:

- `initial_gcs_cohort.parquet` includes `initial_gcs_analgesic` (per-charttime
  analgesic flag at initial GCS — same semantics as
  `analgesic_context_at_initial_gcs` in the merged table) and
  `initial_triplet_mode` (`"same_charttime_complete"` /
  `"reconstructed_within_30min"`).
- `covariates_cohort.parquet` does not include outcome columns.
- `outcomes_cohort.parquet` does not include covariate columns.

---

# 8. `icu_discharge_gcs_offset_qc.parquet`

QC table — confirms `gcs_icu_discharge_charttime` falls in a sensible window
relative to `outtime`.

| Column | Type | Definition |
|---|---|---|
| `outtime` | timestamp | ICU discharge time. |
| `gcs_icu_discharge_offset_from_outtime_min` | double | `outtime − gcs_icu_discharge_charttime` in minutes. Positive ⇒ measurement before discharge. |
| `gcs_icu_discharge_offset_from_outtime_h` | double | Same in hours. |
| (component columns) | — | Same as in `gcs2_cohort.parquet`. |

---

# 9. `setup_resolved_itemids.parquet`

Provenance table — which MIMIC-IV `itemid` resolved to which extraction concept,
captured at extraction time.

| Column | Type | Definition |
|---|---|---|
| `category` | string | Concept category (e.g. `"gcs"`, `"sedation"`, `"vasopressor"`). |
| `itemid` | double | MIMIC-IV `chartevents.itemid` / `inputevents.itemid` / etc. |
| `label` | string | MIMIC-IV `d_items.label`. |
| `group` | string | Sub-group within `category`. |
| `in_icu_continuous_list` | bool | Used for ICU continuous infusion detection. |
| `in_ed_pyxis_list` | bool | Used for ED pyxis dispense detection. |
| `drug_subclass` | string | For drug itemids: subclass (e.g. `"propofol"`, `"midazolam"`). |
| `resolved_at` | string | Timestamp of resolution. |
| `mimic_db_mtime` | string | mtime of the source MIMIC DuckDB at resolution time. |
| `mimic_db_size_bytes` | double | Size of the source DuckDB. |

---

# 10. Things this dataset does **not** contain

To save co-authors a fruitless search, the following are **deliberately
omitted** (see `data_structure_principles.md` for the reasoning):

- **ED-arrival GCS / ED-discharge GCS** — not present in MIMIC-IV-ED v2.2's
  `triage` / `vitalsign` tables. First ICU GCS is the only structurally
  available time-zero anchor.
- **Pre-intubation GCS** — Paper 1 v0.2 does not use it; Paper 2 may revisit.
- **LoC duration / PTA duration** — only in unstructured notes; not extracted
  in v0.2 (Limitations Theme A).
- **GOS-E / GOSE / functional outcome** — not in MIMIC-IV.
- **Best resuscitated GCS** — Menon explicitly deprecates this concept.
- **POA (Present-on-Admission) flags** — not available in MIMIC-IV; affects
  `charlson_index`, `icd_coded_dementia_history`, and `icd_coded_seizure_proxy`
  (all labelled as "proxy" / "history proxy" accordingly).
- **Chart-adjudicated AIS** — `head_ais_max`, `iss`, `niss`, per-region AIS are
  **ICDPIC-R derived**, not chart-adjudicated. See AIS proxy terminology rule.
- **Trauma activation / field GCS / ambulance arrival GCS** — not in MIMIC-IV.

---

# 11. Reproducibility quick-start for co-authors

```r
library(arrow)
library(dplyr)

cohort   <- arrow::read_parquet("output/data/gcs2_cohort.parquet")
landmark <- arrow::read_parquet("output/data/gcs2_landmark_daily.parquet")

# Primary cohort = strict
strict <- cohort |> filter(cohort_member_strict)

# Primary exposure × primary outcome
strict |>
  count(initial_gcs_total, primary_composite_favorable_icu_dc) |>
  arrange(initial_gcs_total)

# Day 3 / 7 / 14 landmark favorable, by race
strict |>
  group_by(race_5cat) |>
  summarise(
    n           = n(),
    fav_d3      = mean(favorable_day_3_main,  na.rm = TRUE),
    fav_d7      = mean(favorable_day_7_main,  na.rm = TRUE),
    fav_d14     = mean(favorable_day_14_main, na.rm = TRUE),
  )
```

To reproduce the full analytic pipeline, run `code/analysis/00_analysis_setup.qmd`
first; it loads the above Parquet files, pins factor reference levels per SAP §6,
and saves `output/models/prep_strict_cohort.rds` for downstream stages.

---

# 12. Versioning

| Codebook version | Date | Aligned with |
|---|---|---|
| v0.1 | 2026-05-26 | extraction v0.2; Paper 1 concept v0.2; SAP `analysis_plan.qmd` |

When the extraction is re-run (e.g. SQL change, MIMIC-IV upgrade), bump
`extraction_datetime` and `sql_hash` in the Parquet provenance columns and
issue a v0.2 codebook with a changelog entry here.
