# =============================================================================
# code/data_extraction/R/codelists.R
# GCS2.0 single source of truth for ICD codes, drug name patterns, itemids
# =============================================================================
# Authority:
#   - docs/brainstorming/paper1_concept.md  (cohort + clinical specification)
#   - code/data_extraction/reference_sql/mimic-code/  (itemid canonical sources)
#
# Vendor commit: 57069783095e7770e66ea97da264c0200078ddbf  (2025-11-10, vendored 2026-05-18)
#
# MIMIC-IV storage conventions:
#   - `diagnoses_icd.icd_code` is DOTLESS  (e.g., ICD-9 800.4 -> '8004', ICD-10 S06.5 -> 'S065')
#   - `icd_version` distinguishes ICD-9 (9) vs ICD-10 (10)
#   - `chartevents.itemid` / `inputevents.itemid` / `outputevents.itemid` are INT
#
# Pattern matching strategy:
#   - ICD prefix vectors below are used as SQL `LIKE 'prefix%'`
#   - Drug name patterns are used as `LOWER(name) LIKE '%pattern%'`
#
# Terminology rules (paper1_concept.md / memory):
#   - Use "AIS-equivalent ICD proxy", "extracranial AIS >= 3 equivalent",
#     and "strict primary / liberal sensitivity" when describing polytrauma
#     in text. We are NOT chart-adjudicating AIS — these codelists are an
#     ICD proxy designed to approximate AIS >= 3, never a calculated AIS.
#   - Patient attributes (race, sex, age, language proxy) are
#     "Stratification axes / Sensitive attributes", NOT "effect modifiers"
#     — Paper 1 does not estimate causal effects.
# =============================================================================


# -----------------------------------------------------------------------------
# 1. TBI cohort entry -- CDC/NCHS TBI surveillance case definition
#    Sources:
#      - CDC TBI morbidity surveillance ICD-9-CM code groups
#      - CDC/NCHS proposed nonfatal TBI ICD-10-CM definition
#    ICD-10-CM S/T codes are restricted to active treatment/initial encounter
#    records: 7th character A, B, or missing.
# -----------------------------------------------------------------------------
tbi_icd9_prefixes <- c(
  "800", "801", "803", "804",          # skull fracture
  "850", "851", "852", "853", "8540", "8541", # intracranial injury
  "9501", "9502", "9503",              # optic nerve/pathway injury
  "95901",                             # unspecified head injury
  "99555"                              # shaken infant syndrome
)

tbi_icd10_prefixes <- c(
  "S020", "S021",                         # fracture of skull
  "S028X", "S0280", "S0281", "S0282",     # other specified skull/facial fractures
  "S0291",                                # unspecified fracture of skull
  "S0402", "S0403", "S0404",              # optic chiasm/pathway/visual cortex injury
  "S06",                                  # intracranial injury
  "S071",                                 # crushing injury of skull
  "T744"                                  # shaken infant syndrome
)


# -----------------------------------------------------------------------------
# 2. Polytrauma exclusion -- AIS-equivalent ICD proxy
#    Source: paper1_concept.md Section 2
# -----------------------------------------------------------------------------

# 2a. Chest
#   paper1_concept.md: 3+ rib fractures, flail chest, pneumo/hemothorax,
#                      cardiopulmonary injury, great-vessel injury
#   ICD-9 : 807.03-807.09, 807.1, 807.4, 860.0-860.5, 861.x, 901.0-901.3
#   ICD-10: S22.41-S22.43, S22.5, S27.0-S27.2, S26.x, S25.0-S25.4
polytrauma_chest_icd9_strict <- c(
  "80703", "80704", "80705", "80706", "80707", "80708", "80709",  # multiple ribs closed (3+) (807.03-807.09)
  "8071",   # multiple ribs open (807.1.*)
  "8074",   # flail chest (807.4.*)
  "8600", "8601", "8602", "8603", "8604", "8605",                  # pneumo/hemothorax (860.0-860.5)
  "861",    # heart/pulmonary injury (861.x)
  "9010", "9011", "9012", "9013"                                   # thoracic great vessels (901.0-901.3 per paper1_concept.md L84)
)
polytrauma_chest_icd10_strict <- c(
  "S2241", "S2242", "S2243",                # multiple rib fractures (S22.41-.43)
  "S225",                                    # flail chest (S22.5)
  "S270", "S271", "S272",                    # pneumo/hemothorax (S27.0-.2)
  "S26",                                     # heart injury (S26.x)
  "S250", "S251", "S252", "S253", "S254"     # thoracic vessels (S25.0-.4)
)

# 2b. Abdomen
#   paper1_concept.md: liver / spleen / kidney / pancreas / intestine /
#                      intra-abdominal great-vessel injury
#   ICD-9 : 863.x, 864.x, 865.x, 866.x, 867.x, 868.x, 902.x
#   ICD-10: S36.x, S37.0-S37.3, S35.x
polytrauma_abdomen_icd9_strict <- c(
  "863", "864", "865", "866", "867", "868",  # GI tract, liver, spleen, kidney, pelvic organs
  "902"                                       # abdominal/pelvic vessels
)
polytrauma_abdomen_icd10_strict <- c(
  "S36",                              # intra-abdominal organs
  "S370", "S371", "S372", "S373",     # kidney/ureter/bladder/urethra (S37.0-.3)
  "S35"                               # abdominal vessels (S35.x)
)

# 2c. Pelvis
#   paper1_concept.md: pelvic-ring disruption (open / unstable / with hemorrhage)
#   ICD-9 : 808.1, 808.3, 808.5x, 808.9
#   ICD-10: S32.1-S32.5, S32.8
polytrauma_pelvis_icd9_strict <- c(
  "8081", "8083", "8085", "8089"
)
polytrauma_pelvis_icd10_strict <- c(
  "S321", "S322", "S323", "S324", "S325",
  "S328"
)

# 2d. Spine / spinal cord
#   paper1_concept.md: spinal-cord injury (whether or not vertebral
#                      fracture is present)
#   ICD-9 : 806.x, 952.x
#   ICD-10: S14.0-S14.1, S24.0-S24.1, S34.0-S34.1
polytrauma_spine_icd9_strict <- c("806", "952")
polytrauma_spine_icd10_strict <- c(
  "S140", "S141",  # cervical cord
  "S240", "S241",  # thoracic cord
  "S340", "S341"   # lumbar cord
)

# 2e. Extremity
#   paper1_concept.md: open fracture + great-vessel / nerve injury,
#                      amputation, multiple long-bone fractures
#   ICD-9 : 887.x, 897.x, 904.x
#   ICD-10: S48, S58, S68, S78, S88, S98 (amputation),
#           S45, S55, S65, S75, S85, S95 (large vessel)
polytrauma_extremity_icd9_strict <- c(
  "887",  # upper limb amputation
  "897",  # lower limb amputation
  "904"   # extremity great vessels
)
polytrauma_extremity_icd10_strict <- c(
  "S48", "S58", "S68", "S78", "S88", "S98",  # amputation
  "S45", "S55", "S65", "S75", "S85", "S95"   # large vessel injury
)

# Convenience: combined strict list across all regions
polytrauma_all_icd9_strict <- c(
  polytrauma_chest_icd9_strict,
  polytrauma_abdomen_icd9_strict,
  polytrauma_pelvis_icd9_strict,
  polytrauma_spine_icd9_strict,
  polytrauma_extremity_icd9_strict
)
polytrauma_all_icd10_strict <- c(
  polytrauma_chest_icd10_strict,
  polytrauma_abdomen_icd10_strict,
  polytrauma_pelvis_icd10_strict,
  polytrauma_spine_icd10_strict,
  polytrauma_extremity_icd10_strict
)

# -----------------------------------------------------------------------------
# 2f. LIBERAL polytrauma (rib-relaxed AIS proxy)
#
# CAVEAT: Methods text MUST NOT say "pure AIS-4-plus". Per paper1_concept.md
#   L94-96 the implementation only **relaxes the chest rib-fracture codes
#   that correspond to AIS 3 (3-6 ribs)** while keeping everything else
#   (e.g., pneumo/hemothorax 860.0-860.5 / S27.0-S27.2, which spans
#   AIS 3-4) identical to strict. Liberal is therefore best described as a
#   **rib-relaxed AIS proxy**, not a strict AIS-4-plus definition.
#
# Source: paper1_concept.md L94-96
#   "Chest (ribs): exclude only 7+ rib fractures (AIS 4 equivalent);
#    3-6 ribs (AIS 3 equivalent) stay in the cohort.
#    ICD-9: 807.07-807.09 / ICD-10: S22.42-S22.43
#    (Other regions — abdomen, pelvis, spine/cord, extremity — match strict.)"
#
# Implementation:
#   - Chest: strict minus rib-fracture codes that correspond to AIS 3 (3-6 ribs)
#       ICD-9  drop: 80703, 80704, 80705, 80706
#       ICD-10 drop: S2241 (right-side multiple ribs, approximating 3-6 ribs)
#   - Chest flail / open / hemothorax / heart / vessel codes remain in liberal
#     (pneumo/hemothorax 860.0-860.5 / S27.0-S27.2 spans AIS 3-4, but
#      paper1_concept.md L96 says do NOT relax anything other than ribs)
#   - The other four regions (abdomen / pelvis / spine-cord / extremity)
#     keep their full strict code set in the liberal track too
# -----------------------------------------------------------------------------

# Chest: strict minus AIS-3-equivalent rib codes
polytrauma_chest_icd9_liberal <- c(
  # 807.03-807.06 (3-6 ribs closed; AIS 3 equivalent) -> DROPPED -> stays in cohort (rib-relaxed)
  "80707", "80708", "80709",                          # 7+ ribs closed (AIS 4)
  "8071",                                             # multi-rib open (AIS 4)
  "8074",                                             # flail chest (AIS 4)
  "8600", "8601", "8602", "8603", "8604", "8605",     # pneumo/hemothorax (AIS 3-4, NOT relaxed)
  "861",                                              # heart/pulmonary injury (AIS 4-5)
  "9010", "9011", "9012", "9013"                      # thoracic great vessels (AIS 4-5)
)
polytrauma_chest_icd10_liberal <- c(
  # S22.41 (right-side multiple ribs; AIS-3-equivalent proxy) -> DROPPED -> stays in cohort (rib-relaxed)
  "S2242", "S2243",                                   # left + bilateral multiple ribs (AIS 4)
  "S225",                                             # flail chest (AIS 4)
  "S270", "S271", "S272",                             # pneumo/hemothorax (AIS 3-4, NOT relaxed)
  "S26",                                              # heart injury (AIS 4-5)
  "S250", "S251", "S252", "S253", "S254"              # thoracic vessels (AIS 4-5)
)

# Other body regions: liberal = strict (paper1_concept.md L96
# "other regions match strict")
polytrauma_abdomen_icd9_liberal    <- polytrauma_abdomen_icd9_strict
polytrauma_abdomen_icd10_liberal   <- polytrauma_abdomen_icd10_strict
polytrauma_pelvis_icd9_liberal     <- polytrauma_pelvis_icd9_strict
polytrauma_pelvis_icd10_liberal    <- polytrauma_pelvis_icd10_strict
polytrauma_spine_icd9_liberal      <- polytrauma_spine_icd9_strict
polytrauma_spine_icd10_liberal     <- polytrauma_spine_icd10_strict
polytrauma_extremity_icd9_liberal  <- polytrauma_extremity_icd9_strict
polytrauma_extremity_icd10_liberal <- polytrauma_extremity_icd10_strict

# Convenience: combined liberal list across all regions
polytrauma_all_icd9_liberal <- c(
  polytrauma_chest_icd9_liberal,
  polytrauma_abdomen_icd9_liberal,
  polytrauma_pelvis_icd9_liberal,
  polytrauma_spine_icd9_liberal,
  polytrauma_extremity_icd9_liberal
)
polytrauma_all_icd10_liberal <- c(
  polytrauma_chest_icd10_liberal,
  polytrauma_abdomen_icd10_liberal,
  polytrauma_pelvis_icd10_liberal,
  polytrauma_spine_icd10_liberal,
  polytrauma_extremity_icd10_liberal
)


# -----------------------------------------------------------------------------
# 3. Mechanism (Penetrating vs Blunt)
#    Source: paper1_concept.md Section 9
#    Penetrating = either
#      (a) external-cause E-code = firearm/sharp, OR
#      (b) open intracranial wound code
#    All else -> Blunt (default)
# -----------------------------------------------------------------------------

# 3a. External-cause (firearm / sharp) E-codes
#     ICD-9 : E955.0-.4, E965.0-.4, E985.0-.4 (firearm); E956, E966, E986 (sharp)
mechanism_penetrating_ecodes_icd9 <- c(
  # firearm
  "E9550", "E9551", "E9552", "E9553", "E9554",
  "E9650", "E9651", "E9652", "E9653", "E9654",
  "E9850", "E9851", "E9852", "E9853", "E9854",
  # sharp
  "E956", "E966", "E986"
)

#   ICD-10: W32-W34, X72-X74, X93-X95, Y22-Y24 (firearm);
#           X78-X79, X99, Y28-Y29 (sharp)
mechanism_penetrating_ecodes_icd10 <- c(
  # firearm
  "W32", "W33", "W34",
  "X72", "X73", "X74",
  "X93", "X94", "X95",
  "Y22", "Y23", "Y24",
  # sharp
  "X78", "X79",
  "X99",
  "Y28", "Y29"
)

# 3b. Open intracranial wound codes
#   ICD-9: 851.1x, 852.1x, 853.1x, 854.1x  (4th digit = '1' means "with open wound")
mechanism_penetrating_open_icd9 <- c("8511", "8521", "8531", "8541")

#   ICD-10: penetrating intracranial injury is detected by S06.* + S01.*
#   co-occurrence (cannot be matched with a single code). Stage 1 and Stage 4
#   SQL handles this separately by joining `hosp_diagnoses_icd` to itself on
#   `hadm_id` and requiring both S06.x AND S01.x in the same admission.
mechanism_penetrating_open_icd10_co_S06 <- "S06"
mechanism_penetrating_open_icd10_co_S01 <- "S01"


# -----------------------------------------------------------------------------
# 3c. Early post-traumatic seizure proxy (optional descriptive, Stage 4)
#     Source: protocol/dataextraction_plan.md L484
#     CAVEAT: ICD codes do not pin down the onset time, so this is an
#     **index-hospital seizure history proxy**, NOT confirmed evidence of
#     early-onset seizure. Used only as an optional descriptive flag;
#     `missing` MUST stay NA — do NOT coerce to FALSE.
# -----------------------------------------------------------------------------
seizure_icd9_prefixes <- c(
  "78039",  # 780.39 - other convulsions
  "345"     # 345.x  - epilepsy and recurrent seizures
)
seizure_icd10_prefixes <- c(
  "R56",    # R56.x  - convulsions
  "G40",    # G40.x  - epilepsy
  "F445"    # F44.5  - dissociative convulsions (psychogenic / non-epileptic)
)


# -----------------------------------------------------------------------------
# 4. Dementia history (Table 1 descriptive)
#    Source: paper1_concept.md / data_structure_principles.md Rule 7
# -----------------------------------------------------------------------------
dementia_icd9_prefixes <- c(
  "290",                  # senile/presenile/vascular/arteriosclerotic dementia
  "2941",                 # dementia in conditions classified elsewhere (294.1)
  "3310", "3311", "3312"  # Alzheimer's, frontotemporal, senile degeneration of brain
)
dementia_icd10_prefixes <- c(
  "F00", "F01", "F02", "F03",   # F0x dementia syndromes
  "G30",                         # Alzheimer's
  "G310",                        # G31.0  - frontotemporal degeneration (Pick's)
  "G311",                        # G31.1  - senile degeneration of brain
  "G3183"                        # G31.83 - dementia with Lewy bodies
  #   (G31.84 = mild cognitive impairment; not included by current paper1 spec)
)


# -----------------------------------------------------------------------------
# 4b. Non-TBI competing causes of impaired consciousness
#
# Used only as an ED-diagnosis exclusion after Head AIS has been derived.
# The final cohort first excludes Head AIS 1; this list is then applied to
# remaining Head AIS 2 stays with any matching ED diagnosis.
#
# Hospital diagnosis codes are intentionally not used because they may reflect
# in-hospital complications or downstream consequences. Seizure / convulsion /
# epilepsy codes are intentionally excluded because they may be consequences of
# TBI rather than competing non-TBI causes.
# -----------------------------------------------------------------------------
non_tbi_competing_icd9_exact <- c(
  # Anoxic/hypoxic brain injury and encephalopathy
  "3481", "34830", "34831", "34839",
  # Acute stroke / nontraumatic intracranial hemorrhage
  "430", "431", "436",
  # Hypoglycemia, hyperglycemia, DKA/HHS-related coma, electrolytes
  "2510", "2511", "2512", "79029",
  "27542", "2760", "2761", "2762",
  # Uremia / renal failure proxy
  "586",
  # Hypoxia / respiratory failure / aspiration pneumonitis
  "5070", "51851", "51881", "51882", "51884",
  # Sepsis / shock / hypotension
  "4589", "99591", "99592",
  # Malignant brain tumor / brain metastasis
  "1983"
)

non_tbi_competing_icd9_prefixes <- c(
  "432",                         # other nontraumatic intracranial hemorrhage
  "2501", "2502", "2503",        # DKA, HHS, diabetes with coma
  "291", "3030", "3050", "980",  # alcohol intoxication/withdrawal/toxicity
  sprintf("%03d", 960:979),       # drug poisoning
  "038", "7855",                 # sepsis, shock
  "191"                          # malignant brain tumor
)

non_tbi_competing_icd9_stroke_infarct_prefixes <- c("433", "434")

non_tbi_competing_icd9_endocrine_prefixes <- c(
  "24291", # thyrotoxic crisis/storm
  "25541"  # adrenal crisis proxy
)

non_tbi_competing_icd10_prefixes <- c(
  # Anoxic/hypoxic brain injury and encephalopathy
  "G931", "G92", "G934",
  # Acute stroke / nontraumatic intracranial hemorrhage
  "I60", "I61", "I62", "I63", "I64",
  # HHS / DKA
  "E080", "E090", "E100", "E110", "E130",
  "E081", "E091", "E101", "E111", "E131",
  # Hyperglycemia
  "E0865", "E0965", "E1065", "E1165", "E1365", "R739",
  # Hypoglycemia
  "E160", "E161", "E162",
  # Sodium, acidosis, hypercalcemia
  "E870", "E871", "E872", "E8352",
  # Uremia / renal failure proxy
  "N19",
  # Endocrine crisis / endocrine encephalopathy proxies
  "E035", "E055", "E272",
  # Alcohol intoxication/withdrawal
  "F1012", "F1022", "F1023", "F1092", "F1093",
  # Sepsis / shock / hypotension
  "A40", "A41", "R652", "R57", "I959",
  # Hypoxia / respiratory failure / aspiration pneumonitis
  "R0902", "J960", "J962", "J690",
  # Malignant brain tumor / brain metastasis
  "C71", "C7931"
)

non_tbi_competing_icd10_alcohol_toxicity_prefixes <- c("T51")
non_tbi_competing_icd10_drug_poisoning_prefixes <- sprintf("T%02d", 36:50)


# -----------------------------------------------------------------------------
# 4c. ICU treatment / process-of-care PROCEDURE codes (SAP analysis_plan.qmd §5.7)
#     Descriptive, time-varying process-of-care variables (NOT baseline
#     confounders / model covariates). Feasibility confirmed against the
#     canonical MIMIC-IV DuckDB
#     (code/data_extraction/feasibility_tbi_treatments*.py).
#
#     PROCEDURE codes are matched against `hosp_procedures_icd`
#     (ICD-9-PCS / ICD-10-PCS, dotless) via icd_versioned_clause()/icd_in_clause(),
#     and CPT/HCPCS against `hosp_hcpcsevents.hcpcs_cd` via icd_in_clause().
#     ICD-9-PCS codes are EXACT (icd_in_clause); ICD-10-PCS are PREFIXES
#     (icd_like_clause), because PCS 7-character codes vary by approach/device.
# -----------------------------------------------------------------------------

# Cranial neurosurgery (craniotomy / craniectomy / hematoma evacuation, incl.
# elevation of depressed skull-fracture fragments)
cranial_surgery_pcs9_exact <- c(
  "0123", "0124", "0125", "0126", "0128", "0131", "0139",
  "0151", "0153", "0159",
  "0202"   # elevation of depressed skull fracture fragments
)
cranial_surgery_pcs10_prefixes <- c(
  "00N0",  # Release Brain (decompressive craniectomy)
  "00C0",  # Extirpation of matter from Brain (clot/hematoma evacuation)
  "0093", "0094", "0095", "0096", "0097"  # Drainage of intracranial spaces
)
# CPT/HCPCS craniotomy/craniectomy (supplementary; sparse capture in MIMIC)
cranial_surgery_hcpcs <- c(
  "61304", "61305", "61312", "61313", "61314", "61315",
  "61322", "61323", "61340", "61343"
)

# Decompressive craniectomy (labeled subtype of cranial surgery)
decompressive_craniectomy_pcs9_exact     <- c("0125")
decompressive_craniectomy_pcs10_prefixes <- c("00N0")

# Intracranial pressure monitoring / neuromonitoring (procedure side; the ICU
# `procedureevents` itemids live in section 6i)
icp_monitor_pcs9_exact  <- c("0110", "0221")   # ICP monitoring; EVD insertion
# Insertion of MONITORING device into brain / cerebral ventricle (open + percutaneous).
# Exact codes (NOT a 00H0 prefix): prefix would wrongly capture neurostimulator
# leads (00H0*MZ) and infusion devices (00H6*3Z), which are not ICP monitors.
icp_monitor_pcs10_exact <- c(
  "00H002Z", "00H032Z",   # monitoring device into Brain (open / percutaneous)
  "00H602Z", "00H632Z"    # monitoring device into Cerebral Ventricle (open / percutaneous)
)

# Tracheostomy
tracheostomy_pcs9_exact     <- c("311", "3121", "3129")
tracheostomy_pcs10_prefixes <- c("0B11")


# -----------------------------------------------------------------------------
# 5. Drug name patterns -- string match against drug-name fields
#    Match strategy: LOWER(col) LIKE '%pattern%'
#    Sources: hosp_prescriptions.drug, ed_medrecon.name
#    NOTE: aggressive matching. Validate hit set in 00_setup.qmd against
#          `SELECT DISTINCT drug FROM hosp_prescriptions WHERE LOWER(drug) LIKE '%xxx%'`.
# -----------------------------------------------------------------------------

# Anticoagulants
# Split by clinical-use context (Finding 4 review, 2026-05-18):
#   home-oral : true "taken before admission" candidates. Reliable home-anticoag
#              signal when seen in ed_medrecon or hosp_prescriptions within
#              admittime ± 24h.
#   parenteral: heparin / LMWH / fondaparinux. Often inpatient DVT prophylaxis
#              or therapeutic — by itself NOT a reliable "home med" indicator.
#              Tracked as a separate column.

# (i) Home / pre-hospital oral anticoagulants (Stage 4 anticoagulant_at_admission primary)
anticoag_warfarin <- c("warfarin", "coumadin", "jantoven")
anticoag_doac <- c(
  "dabigatran",  "pradaxa",
  "rivaroxaban", "xarelto",
  "apixaban",    "eliquis",
  "edoxaban",    "savaysa", "lixiana"
)
anticoag_home_oral <- c(anticoag_warfarin, anticoag_doac)

# (ii) Parenteral anticoagulants (heparin / LMWH / fondaparinux)
#   Refined 2026-05-18 based on hosp_prescriptions inspect (M4):
#   - True therapeutic / prophylactic anticoag: heparin (alone), heparin sodium,
#     heparin (hemodialysis|IABP|Impella|desensitization), enoxaparin*, dalteparin*,
#     fondaparinux*. Use `anticoag_parenteral_match_regex` for SQL.
#   - Exclude line maintenance: 'flush', 'dwell', 'priming' substrings.
anticoag_parenteral <- c(
  "heparin",            # broad match; combined with exclude regex
  "enoxaparin", "lovenox",
  "dalteparin", "fragmin",
  "fondaparinux", "arixtra"
)
# Exclusion regex for line maintenance / circuit priming (case-insensitive)
anticoag_parenteral_exclude_regex <- "flush|dwell|priming"

# Legacy aggregate (deprecated; prefer `anticoag_home_oral` / `anticoag_parenteral`).
# Kept for any descriptive table that needs a single "any anticoag" flag.
anticoag_heparin_lmwh <- anticoag_parenteral
anticoag_all <- c(anticoag_home_oral, anticoag_parenteral)

# Antiplatelets
antiplatelet_aspirin <- c("aspirin", "acetylsalicylic")
antiplatelet_p2y12 <- c(
  "clopidogrel", "plavix",
  "prasugrel",   "effient",
  "ticagrelor",  "brilinta"
)
antiplatelet_all <- c(antiplatelet_aspirin, antiplatelet_p2y12)

# Sedation / analgesia drug seeds. Used by Stage 2 (`untestable_reason`
# classification) and Stage 4 (treatment context covariates).
# Source: protocol/dataextraction_plan.md L194 (10 agents)
#
# Split by data source / clinical context (Finding 2 review, 2026-05-18):
#   (i) ICU continuous infusion — typically given as a continuous IV drip in
#       the ICU. Used by Stage 2 `sedated_at_time` / Stage 4 ICU sedation
#       duration / Model 3 covariate. Lorazepam / diazepam / etomidate are
#       intentionally NOT in this list:
#         - lorazepam / diazepam are mainly ED-seizure-management bolus drugs,
#           and intermittent in the ICU (not continuous)
#         - etomidate is an RSI induction agent for intubation (single shot),
#           never used as a continuous infusion
#   (ii) ED Pyxis dispense — bolus + continuous, all agents.
#       Used by Stage 4 `ed_sedative_analgesic_exposure` flag via
#       `mimic_ed.pyxis.name` string match. This is a *dispense* signal, not
#       confirmed administration — treatment-context metadata only.

# (i) ICU continuous sedation / analgesia infusion seed list — SPLIT into
# sedative vs analgesic so downstream code can flag them separately.
# Rationale: continuous analgesia (fentanyl/morphine/hydromorphone PCA) is
# routinely used in *non-intubated* TBI patients for pain control. Mixing
# analgesics into a single "sedation" flag leads to a clinically nonsensical
# situation where # sedated > # intubated at Initial GCS. The downstream
# `sedation_context_at_initial_gcs` flag is therefore built from the
# sedative-only list, and a parallel `analgesic_context_at_initial_gcs`
# flag is built from the analgesic-only list.
sedative_icu_continuous_names <- c(
  "propofol",
  "midazolam",       "versed",
  "dexmedetomidine", "precedex",
  "ketamine",        "ketalar"
)
analgesic_icu_continuous_names <- c(
  "fentanyl",        "sublimaze",
  "hydromorphone",   "dilaudid",
  "morphine"
)
# Combined list retained for setup-stage itemid resolution (every drug in
# either list must resolve to >= 1 inputevents itemid). Drug-subclass
# tagging happens in 00_setup.qmd.
sedation_icu_continuous_names <- c(
  sedative_icu_continuous_names,
  analgesic_icu_continuous_names
)

# (ii) ED Pyxis sedation / analgesia exposure seed list (bolus + continuous)
sedation_ed_pyxis_names <- c(
  # Sedatives
  "propofol",
  "midazolam",       "versed",
  "lorazepam",       "ativan",          # ED seizure mgmt
  "diazepam",        "valium",          # ED seizure mgmt
  "ketamine",        "ketalar",
  "etomidate",       "amidate",         # RSI induction
  "dexmedetomidine", "precedex",
  # Analgesics
  "fentanyl",        "sublimaze",
  "hydromorphone",   "dilaudid",
  "morphine"
)

# Union (used for `00_setup.qmd` icu_d_items.label search seed and overall descriptive)
sedation_analgesia_names <- unique(c(sedation_icu_continuous_names, sedation_ed_pyxis_names))

# Backward-compat alias (deprecated; migrate callers to explicit ICU / ED variants)
sedation_continuous_names <- sedation_icu_continuous_names


# ICU treatment / process-of-care prescription seeds (SAP analysis_plan.qmd §5.7)
# Matched against hosp_prescriptions.drug via drug_like_clause(); the ICU
# inputevents / procedureevents / chartevents itemids live in section 6i.

# Antiseizure medication (treatment-side companion to the ICD seizure proxy;
# AED exposure alone is NOT interpreted as confirmed post-traumatic seizure)
antiseizure_names <- c(
  "levetiracetam", "keppra",
  "phenytoin", "fosphenytoin", "dilantin", "cerebyx"
)

# Anticoagulation reversal (reported alongside anticoagulant/antiplatelet status)
anticoag_reversal_names <- c(
  "prothrombin complex", "kcentra",
  "phytonadione", "vitamin k"
)

# Systemic corticosteroid (descriptive off-guideline-care marker). Exclude
# ophthalmic / topical / otic formulations so the flag reflects systemic use.
systemic_steroid_names <- c("dexamethasone")
systemic_steroid_exclude_regex <- "ophth|tobramycin|cipro|oint|cream|otic|topical"

# Hyperosmolar therapy prescription seeds (broader supporting source alongside
# the ICU inputevents itemids in 6i; catches ward / intermittent administration).
# Split so mannitol vs hypertonic saline can be flagged separately.
mannitol_rx_names          <- c("mannitol")
hypertonic_saline_rx_names <- c("sodium chloride 3", "hypertonic", "23.4")
# Exclude INHALED / NEBULIZED 3% saline (mucus clearance, NOT cerebral
# hyperosmolar therapy) from the hypertonic-saline flag.
hypertonic_saline_exclude_regex <- "inhal|nebu"


# -----------------------------------------------------------------------------
# 6. itemids -- confirmed from vendor SQL
#    Source: code/data_extraction/reference_sql/mimic-code/mimic-iv/concepts_duckdb/
# -----------------------------------------------------------------------------

## 6a. GCS components (chartevents)
##    Source: measurement/gcs.sql
itemid_gcs_eye    <- 220739L  # Eye (valuenum 1-4)
itemid_gcs_verbal <- 223900L  # Verbal (1-5); value text 'No Response-ETT' = intubation flag
itemid_gcs_motor  <- 223901L  # Motor (1-6)
itemid_gcs_all    <- c(itemid_gcs_eye, itemid_gcs_verbal, itemid_gcs_motor)


## 6b. Vital signs (chartevents)
##    Source: measurement/vitalsign.sql
itemid_hr        <- 220045L
itemid_sbp_inv   <- c(220050L, 225309L)   # arterial line SBP
itemid_sbp_ni    <- 220179L               # NIBP SBP
itemid_sbp_all   <- c(itemid_sbp_inv, itemid_sbp_ni)
itemid_dbp_inv   <- c(220051L, 225310L)
itemid_dbp_ni    <- 220180L
itemid_dbp_all   <- c(itemid_dbp_inv, itemid_dbp_ni)
itemid_mbp_inv   <- c(220052L, 225312L)
itemid_mbp_ni    <- 220181L
itemid_mbp_all   <- c(itemid_mbp_inv, itemid_mbp_ni)
itemid_spo2      <- 220277L
itemid_resp_rate <- c(220210L, 224690L)
itemid_temp_f    <- 223761L
itemid_temp_c    <- 223762L


## 6c. Ventilator settings (chartevents)
##    Source: measurement/ventilator_setting.sql
itemid_fio2_chart <- 223835L
itemid_peep       <- c(220339L, 224700L)
itemid_vent_setting_all <- c(
  224688L, 224689L, 224690L, 224687L, 224685L, 224684L, 224686L, 224696L,
  220339L, 224700L, 223835L, 223849L, 229314L, 223848L, 224691L
)
## ventilator_mode itemid (string value carrying mode name)
itemid_vent_mode  <- 223849L
itemid_vent_mode_hamilton <- 229314L


## 6d. Vasopressors (inputevents)
##    Source: medication/{norepinephrine,epinephrine,dopamine,dobutamine,vasopressin,phenylephrine}.sql
itemid_vp_norepinephrine <- 221906L
itemid_vp_epinephrine    <- 221289L
itemid_vp_dopamine       <- 221662L
itemid_vp_dobutamine     <- 221653L
itemid_vp_vasopressin    <- 222315L
itemid_vp_phenylephrine  <- 221749L
itemid_vp_all <- c(
  itemid_vp_norepinephrine, itemid_vp_epinephrine, itemid_vp_dopamine,
  itemid_vp_dobutamine, itemid_vp_vasopressin, itemid_vp_phenylephrine
)


## 6e. Labs (labevents)
##    Source: measurement/{chemistry,complete_blood_count,enzyme,bg}.sql
itemid_lab_creatinine     <- 50912L
itemid_lab_platelet       <- 51265L
itemid_lab_bilirubin_tot  <- 50885L
itemid_lab_pao2           <- 50821L
itemid_lab_fio2_lab       <- 50816L
itemid_lab_specimen_type  <- 52033L     # value 'ART.' = arterial sample


## 6f. Urine output (outputevents)
##    Source: measurement/urine_output.sql
itemid_urine_output_all <- c(
  226559L, 226560L, 226561L, 226584L, 226563L, 226564L, 226565L, 226567L,
  226557L, 226558L,
  227488L,  # GU Irrigant Volume In  (sign reversed to negative in pipeline)
  227489L   # GU Irrigant/Urine Volume Out
)


## 6g. Pupil (chartevents) -- NOT in MIT-LCP concepts; populate from icu_d_items
##     Search labels matching:
##       LOWER(label) LIKE '%pupil%response%left%'  -> itemid_pupil_response_left
##       LOWER(label) LIKE '%pupil%response%right%' -> itemid_pupil_response_right
##       LOWER(label) LIKE '%pupil%size%left%'      -> itemid_pupil_size_left
##       LOWER(label) LIKE '%pupil%size%right%'     -> itemid_pupil_size_right
##     Resolved dynamically in 00_setup.qmd and written to setup_resolved_itemids.parquet.
itemid_pupil_response_left  <- NA_integer_   # resolved in 00_setup
itemid_pupil_response_right <- NA_integer_   # resolved in 00_setup
itemid_pupil_size_left      <- NA_integer_   # resolved in 00_setup
itemid_pupil_size_right     <- NA_integer_   # resolved in 00_setup


## 6h. Sedation / intubation -- to be resolved in 00_setup.qmd
##     Strategy:
##       (i) Intubation start/end is derived from the MIT-LCP `ventilation` table
##           (built from ventilator_setting + oxygen_delivery), filtered to
##           ventilation_status = 'InvasiveVent'. There is no single procedure itemid.
##       (ii) Continuous sedation / analgesia: query inputevents for itemids whose
##            icu_d_items.label matches `sedation_analgesia_names` (LIKE).
##            Populate placeholders in 00_setup.qmd.
itemid_sedation_propofol         <- NA_integer_   # resolved in 00_setup
itemid_sedation_midazolam        <- NA_integer_   # resolved in 00_setup
itemid_sedation_lorazepam        <- NA_integer_   # resolved in 00_setup
itemid_sedation_diazepam         <- NA_integer_   # resolved in 00_setup
itemid_sedation_ketamine         <- NA_integer_   # resolved in 00_setup
itemid_sedation_etomidate        <- NA_integer_   # resolved in 00_setup
itemid_sedation_dexmedetomidine  <- NA_integer_   # resolved in 00_setup
itemid_analgesia_fentanyl        <- NA_integer_   # resolved in 00_setup
itemid_analgesia_hydromorphone   <- NA_integer_   # resolved in 00_setup
itemid_analgesia_morphine        <- NA_integer_   # resolved in 00_setup


## 6i. ICU treatment / process-of-care itemids (SAP analysis_plan.qmd §5.7)
##     Confirmed against the live DB (feasibility_tbi_treatments*.py, 2026-06-05).
##     NOTE: register these in the 00_setup.qmd verify_itemid_labels() drift check.

# procedureevents (linked by stay_id)
itemid_pe_icp_catheter      <- 226124L  # ICP Catheter
itemid_pe_icp_bolt          <- 226474L  # ICP Bolt Inserted
itemid_pe_intravent_drain   <- 226475L  # Intraventricular Drain Inserted
itemid_pe_icp_camino        <- 229518L  # ICP - Camino
itemid_pe_pbto2             <- 229521L  # ICP - PbtO2 (brain tissue oxygen)
itemid_pe_evd               <- c(229519L, 229520L)  # EVD #1 / #2
itemid_pe_icp_monitor_all   <- c(itemid_pe_icp_catheter, itemid_pe_icp_bolt,
                                 itemid_pe_intravent_drain, itemid_pe_icp_camino,
                                 itemid_pe_pbto2, itemid_pe_evd)
itemid_pe_trach_perc        <- 225448L  # Percutaneous Tracheostomy
itemid_pe_trach_open        <- 226237L  # Open Tracheostomy
itemid_pe_trach_all         <- c(itemid_pe_trach_perc, itemid_pe_trach_open)
itemid_pe_cooling_catheter  <- 229517L  # Multi Lumen Cooling Catheter

# inputevents (linked by stay_id)
itemid_ie_mannitol          <- c(227531L, 220988L, 220989L, 220990L, 220991L, 220992L)
itemid_ie_hypertonic_saline <- c(225161L, 228341L)  # NaCl 3% / 23.4%
itemid_ie_pentobarbital     <- 225156L
itemid_nmb                  <- c(221555L, 222062L, 229233L)  # cisatracurium / vecuronium / rocuronium
itemid_ie_levetiracetam     <- 228316L
itemid_ie_fosphenytoin      <- 227690L

# chartevents (linked by stay_id)
itemid_ce_cooling_device_type <- 224106L  # "Cooling Device" (value names the device type)
itemid_ce_arctic_sun          <- c(227627L, 227628L, 227632L, 227634L)  # Arctic Sun temps (charted only while in use)
# Device-based TTM values for itemid 224106. 'Fan' / 'Ice Packs' / 'None' / '---'
# are excluded so the flag reflects a cooling DEVICE, not basic fever measures.
# (Cooling Device Status 225052 'On' is intentionally NOT used: it does not name
#  the device type and would re-include fan / ice-pack 'On' states.)
cooling_device_active_values  <- c("Arctic Sun", "Alsius", "Cooling Blanket", "Cold Saline Infusion")
itemid_ce_icp                 <- c(220765L, 227989L)  # measured Intra Cranial Pressure


# -----------------------------------------------------------------------------
# 7. ICU type whitelist  (validated against the live DB 2026-05-18)
#    Source: paper1_concept.md G5 + actual `icu_icustays.first_careunit` values
#
# Decision log (Ryohei 2026-05-18 review):
#   INCLUDE — 5 units, ~61,386 stays total
#     - 'Trauma SICU (TSICU)'                                 — 10,474 stays
#     - 'Surgical Intensive Care Unit (SICU)'                 — 13,009
#     - 'Medical Intensive Care Unit (MICU)'                  — 20,703
#     - 'Medical/Surgical Intensive Care Unit (MICU/SICU)'    — 15,449
#         The combined MICU/SICU unit is included because it serves both MICU
#         and SICU functions as a full ICU, satisfying paper1_concept.md G5's
#         MICU and SICU criteria simultaneously.
#     - 'Neuro Surgical Intensive Care Unit (Neuro SICU)'     —  1,751
#
#   EXCLUDE — per paper1_concept.md G5 / Ryohei review
#     - 'Coronary Care Unit (CCU)'                            — 10,775 (cardiac-specialty)
#     - 'Cardiac Vascular Intensive Care Unit (CVICU)'        — 14,771 (cardiovascular-specialty)
#     - 'Neuro Intermediate'                                  —  5,776
#         Stepdown unit — excluded. paper1_concept.md lists only "Neuro ICU";
#         stepdown is methodologically distinct from acute-care ICU.
#     - 'Neuro Stepdown'                                      —  1,421 (same reason)
#     - 'PACU'                                                —    122 (post-anesthesia transient stay)
#     - 'Surgery/Vascular/Intermediate'                       —    145 (stepdown)
#     - 'Intensive Care Unit (ICU)' (unspecified)             —     33 (ambiguous)
#     - other small categories (Medicine / Surgery/Trauma / Med/Surg / ...) ~30
# -----------------------------------------------------------------------------
icu_type_whitelist <- c(
  "Trauma SICU (TSICU)",
  "Surgical Intensive Care Unit (SICU)",
  "Medical Intensive Care Unit (MICU)",
  "Medical/Surgical Intensive Care Unit (MICU/SICU)",
  "Neuro Surgical Intensive Care Unit (Neuro SICU)",
  "Neurology"   # Added 2026-05-18 Ryohei review: neuro-specialized ward; 1 stay in DB but methodologically consistent with Neuro SICU
)

# Explicitly excluded units (for documentation/QC use, NOT for filtering)
icu_type_excluded_stepdown <- c(
  "Neuro Intermediate",
  "Neuro Stepdown",
  "Surgery/Vascular/Intermediate"
)
icu_type_excluded_cardiac <- c(
  "Coronary Care Unit (CCU)",
  "Cardiac Vascular Intensive Care Unit (CVICU)"
)


# -----------------------------------------------------------------------------
# 8. SQL clause helpers
# -----------------------------------------------------------------------------

#' Build a SQL OR-clause of LIKE prefix matches.
#' @param col      Column name (e.g., "icd_code")
#' @param prefixes Character vector of prefixes
#' @return SQL fragment: "(col LIKE 'p1%' OR col LIKE 'p2%' ...)" or "FALSE" if empty
icd_like_clause <- function(col, prefixes) {
  if (length(prefixes) == 0) return("FALSE")
  parts <- sprintf("%s LIKE '%s%%'", col, prefixes)
  paste0("(", paste(parts, collapse = " OR "), ")")
}

#' Build a SQL IN-clause of exact ICD code matches.
#' @param col   Column name (e.g., "icd_code")
#' @param codes Character vector of exact dotless ICD codes
#' @return SQL fragment: "col IN ('c1', 'c2', ...)" or "FALSE" if empty
icd_in_clause <- function(col, codes) {
  if (length(codes) == 0) return("FALSE")
  paste0(col, " IN (", paste(sprintf("'%s'", codes), collapse = ", "), ")")
}

#' Build a SQL clause matching ICD-9 OR ICD-10 prefixes with version filter.
#' @return SQL fragment combining both versions
icd_versioned_clause <- function(
  col_code = "icd_code", col_version = "icd_version",
  icd9_prefixes = character(0), icd10_prefixes = character(0)
) {
  parts <- c()
  if (length(icd9_prefixes) > 0) {
    parts <- c(parts, sprintf(
      "(%s = 9 AND %s)",
      col_version, icd_like_clause(col_code, icd9_prefixes)
    ))
  }
  if (length(icd10_prefixes) > 0) {
    parts <- c(parts, sprintf(
      "(%s = 10 AND %s)",
      col_version, icd_like_clause(col_code, icd10_prefixes)
    ))
  }
  if (length(parts) == 0) return("FALSE")
  paste0("(", paste(parts, collapse = " OR "), ")")
}

#' Build an ICD-10-CM active-treatment / initial-encounter clause.
#'
#' CDC/NCHS nonfatal TBI surveillance includes ICD-10-CM diagnosis codes only
#' when the 7th character is A, B, or missing. MIMIC-IV stores dotless codes,
#' so the encounter character is position 7 when present.
icd10_active_treatment_clause <- function(col_code = "icd_code") {
  sprintf("(LENGTH(%s) < 7 OR SUBSTR(%s, 7, 1) IN ('A', 'B'))",
          col_code, col_code)
}

#' Build the CDC/NCHS TBI cohort-entry ICD clause.
#'
#' Use this instead of `icd_versioned_clause()` for TBI inclusion, because the
#' ICD-10-CM definition needs an encounter-character restriction.
tbi_icd_clause <- function(col_code = "icd_code", col_version = "icd_version") {
  parts <- c(
    sprintf("(%s = 9 AND %s)",
            col_version, icd_like_clause(col_code, tbi_icd9_prefixes)),
    sprintf("(%s = 10 AND %s AND %s)",
            col_version,
            icd_like_clause(col_code, tbi_icd10_prefixes),
            icd10_active_treatment_clause(col_code))
  )
  paste0("(", paste(parts, collapse = " OR "), ")")
}

#' Build an ICD-10-CM active poisoning / toxic-effect clause.
#'
#' For ICD-10-CM T36-T50 poisoning codes, the intent character is stored at
#' position 6 in MIMIC-IV dotless codes (e.g., T402X1A). Keep poisoning intent
#' codes 1-4 and require active/initial encounter when a 7th character exists.
icd10_poisoning_active_clause <- function(col_code = "icd_code", prefixes) {
  sprintf("(%s AND LENGTH(%s) >= 6 AND SUBSTR(%s, 6, 1) IN ('1', '2', '3', '4') AND %s)",
          icd_like_clause(col_code, prefixes),
          col_code,
          col_code,
          icd10_active_treatment_clause(col_code))
}

#' Build the ED-only non-TBI competing-cause ICD clause.
#'
#' This clause defines candidate diagnoses that can plausibly explain impaired
#' consciousness independently of TBI. It is intended to be combined with
#' Head AIS 2 and ED-diagnosis linkage after the Head AIS 1 exclusion; do not
#' apply it to hospital diagnoses. Seizure / convulsion / epilepsy codes are
#' intentionally absent.
non_tbi_competing_cause_icd_clause <- function(
  col_code = "icd_code", col_version = "icd_version"
) {
  icd9_stroke_infarct <- paste(
    sprintf(
      "(%s LIKE '%s%%' AND LENGTH(%s) >= 5 AND SUBSTR(%s, 5, 1) = '1')",
      col_code,
      non_tbi_competing_icd9_stroke_infarct_prefixes,
      col_code,
      col_code
    ),
    collapse = " OR "
  )

  icd9_parts <- c(
    icd_in_clause(col_code, non_tbi_competing_icd9_exact),
    icd_like_clause(col_code, non_tbi_competing_icd9_prefixes),
    paste0("(", icd9_stroke_infarct, ")"),
    icd_like_clause(col_code, non_tbi_competing_icd9_endocrine_prefixes)
  )

  icd10_alcohol_toxicity <- sprintf(
    "(%s AND %s)",
    icd_like_clause(col_code, non_tbi_competing_icd10_alcohol_toxicity_prefixes),
    icd10_active_treatment_clause(col_code)
  )

  icd10_parts <- c(
    icd_like_clause(col_code, non_tbi_competing_icd10_prefixes),
    icd10_alcohol_toxicity,
    icd10_poisoning_active_clause(
      col_code,
      non_tbi_competing_icd10_drug_poisoning_prefixes
    )
  )

  paste0(
    "((",
    col_version,
    " = 9 AND (",
    paste(icd9_parts, collapse = " OR "),
    ")) OR (",
    col_version,
    " = 10 AND (",
    paste(icd10_parts, collapse = " OR "),
    ")))"
  )
}

#' Build LOWER(col) LIKE '%pattern%' OR ... clause for drug-name matching.
drug_like_clause <- function(col, patterns) {
  if (length(patterns) == 0) return("FALSE")
  parts <- sprintf("LOWER(%s) LIKE '%%%s%%'", col, tolower(patterns))
  paste0("(", paste(parts, collapse = " OR "), ")")
}


# -----------------------------------------------------------------------------
# 9. Provenance metadata (printed by 00_setup.qmd for audit)
# -----------------------------------------------------------------------------
codelists_meta <- list(
  authored          = "2026-05-18",
  paper1_concept_md = "docs/brainstorming/paper1_concept.md",
  vendor_ref_commit = "57069783095e7770e66ea97da264c0200078ddbf",
  vendor_ref_date   = "2025-11-10",
  notes = paste(
    "ICD codes follow MIMIC-IV dotless convention.",
    "itemids confirmed against MIT-LCP/mimic-code concepts_duckdb (vendored).",
    "Polytrauma liberal is rib-relaxed AIS proxy (not a pure AIS-4-plus definition;",
    "pneumo/hemothorax 860.0-860.5 / S27.0-S27.2 kept per paper1_concept.md L96).",
    "Sedation / analgesia drugs split into ICU continuous (7 agents) and",
    "ED Pyxis (10 agents incl. lorazepam / diazepam / etomidate).",
    "Anticoagulants split into home-oral (warfarin + DOAC) and parenteral (heparin / LMWH).",
    "Seizure proxy ICD added (R56.x / G40.x / F44.5 / 780.39 / 345.x; optional descriptive).",
    "Non-TBI competing-cause ICD list added for ED-only Head AIS 2 exclusion after Head AIS 1 is excluded; seizure codes intentionally excluded.",
    "Dynamic items: pupil itemids and sedation itemids are resolved at 00_setup.qmd run time.",
    "SAP §5.7 ICU treatment intensity / process-of-care added (2026-06-05): cranial surgery,",
    "ICP monitor/EVD, tracheostomy, hyperosmolar therapy, NMB, barbiturate, antiseizure med,",
    "temperature-management device, anticoagulation reversal, steroid + 3 composites.",
    "Descriptive / time-varying process-of-care — NOT baseline confounders or model covariates.",
    "Procedure/itemid/drug seeds confirmed via feasibility_tbi_treatments*.py."
  )
)
