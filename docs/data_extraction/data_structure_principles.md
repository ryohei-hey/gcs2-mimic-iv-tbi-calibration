---
title: "GCS2.0 — Data Structure & Extraction Principles"
authors: "Ryohei Yamamoto with the GCS2.0 team"
date: 2026-05-18
status: Draft v0.2 (aligned with Paper 1 concept v0.2; pre-extraction; pre-OSF registration)
source_paper: |
  Menon DK, Silverberg ND, Ferguson AR, et al.
  Clinical Assessment on Days 1-14 for the Characterization of Traumatic Brain Injury:
  Recommendations from the 2024 NINDS TBI Classification and Nomenclature Initiative
  Clinical/Symptoms Working Group.
  J Neurotrauma 2025;42(13-14):1038-1055.
  PMID: 40393504. DOI: 10.1089/neu.2024.0577
companion_doc: |
  Paper 1 concept sheet (First ICU GCS differential calibration in TBI):
  ../brainstorming/paper1_concept.md
---

# GCS2.0 — Data Structure & Extraction Principles

## Purpose

This document defines the **data structure principles** and **MIMIC-IV extraction rules** that underpin Paper 1 (First ICU GCS differential calibration in TBI) and Paper 2 (GCS is not a single number) of the GCS2.0 project. It is anchored in the **NINDS Clinical/Symptoms Working Group recommendations (Menon et al. 2025)**, which represent the current expert consensus on how TBI clinical data should be characterized.

The intent is to:

1. Make sure our extracted dataset is **compatible with the 2024 NINDS CBI-M framework** so reviewers cannot dismiss us for using an outdated schema.
2. Provide a **single source of truth** for SQL design — the cohort SQL is implemented directly on MIMIC-IV BigQuery; legacy R code is cross-referenced where applicable, so the extracted cohort is fully reproducible.
3. **Lock the design decisions** that Paper 1 concept sheet (v0.2) finalized, so SQL implementation, OSF pre-registration, and manuscript drafting can proceed from a single canonical schema.

---

## English 1-Page Summary

**Why this document exists.** The 2024 NINDS TBI Classification and Nomenclature Initiative (Menon et al., J Neurotrauma 2025) lays out specific recommendations for how GCS and surrounding clinical data should be recorded. Several of these recommendations directly determine the shape of the table we extract from MIMIC-IV. This document records the GCS2.0 extraction schema as finalized for Paper 1 (concept v0.2).

**Eight data-structure rules adopted.**

1. Store **GCS as four columns** — eye, verbal, motor, total — never as a single "GCS sum" only. Required for Paper 2 (component pattern analysis) and supported by Teasdale 2014's principle that *"individual patients are best described by the three components; the derived total coma score should be used to characterise groups."*
2. **Mark untestable components with a `U` suffix**, scored as 1 for the sum (Menon Table 1). Implementation: one integer column + one boolean `_untestable` column per component, **plus an explicit 3-value reason category** (`intubation` / `sedation_context` / `other`) so eFigure 2 (vulnerability plot) and eFigure 3 (handling sensitivity) can break down untestability by source. Documented non-English preferred language and aphasia are retained as separate communication-context flags, not as `untestable_reason` categories.
3. **Record pupillary reactivity separately from GCS** (left and right). Do **not** pre-compute GCS-Pupils. Pupillary fields are *optional / descriptive* for Paper 1 (not in the main analytic pipeline), but extracted when available.
4. **Use First ICU GCS as the single time-zero anchor** (`icustays.intime ± 2h` window). MIMIC-IV-ED has **no structured GCS column** in `triage` or `vitalsign`, so neither ED-arrival nor ED-discharge GCS is available; First ICU GCS is the only structurally available anchor. No exposure-timing sensitivity is run (no earlier anchor exists). The IMPACT time-substitution scheme cannot be implemented in MIMIC-IV.
5. Do **not** use the "best resuscitated GCS" concept — Menon explicitly notes it is no longer relevant to modern pre-hospital practice.
6. **Drop the dedicated `gcs_pre_intubation` column.** Paper 1's current analysis plan does not use a pre-intubation GCS anchor; extracting it adds extraction complexity without analytical use. (Future Paper 2 may revisit; the dataset can be re-extracted then.)
7. Capture the **case-mix covariate set** (NOT framed as "confounders" — Paper 1 is a fairness calibration audit, not causal inference). Variables: age, sex, race/ethnicity, documented preferred language (LEP proxy), mechanism, Charlson Comorbidity Index, **SOFA-no-GCS (first 24h ICU, 5 organ systems excluding CNS)**, sedation context at Initial GCS, intubation. **Head AIS / ISS / body-region AIS via ICDPIC-R are descriptive-only** (Table 1 / eTables) and explicitly excluded from regression / IPW covariate sets due to logical overlap with Initial GCS (over-adjustment by parallel severity indicator). Intoxication, anticoagulants/antiplatelets, ICD-coded dementia history, and post-traumatic seizure proxy are recorded for Table 1 description.
8. Store **Day 1-14 daily landmark GCS** in a dedicated sub-table `gcs2_landmark_daily`, **anchored to ICU intime** (`icustays.intime + day_n × 24h`, not ED arrival, to ensure outcome windows never precede the First ICU GCS exposure), ± 12h non-overlapping window, closest-to-landmark measurement. Paper 1 reports **Day 3 / 7 / 14** as headline secondary outcomes; the remaining 11 days are reserved for the Day 1-14 state occupancy plot (Figure 4). The schema stores a **5-value `state`** per landmark: `alive_GCS_13_15` / `alive_GCS_3_12` / `dead` / `discharged_alive` / `no_record`.

**Cohort definition (locked in Paper 1 concept v0.2).**

- TBI ICD diagnosis (CDC surveillance case definition) + ED entry (MIMIC-IV-ED record) + ICU admission to **TSICU / Neuro ICU / SICU / MICU** (CCU / CSRU excluded) + adult (≥18) + first admission per `subject_id` + first ICU stay per `hadm_id` + polytrauma exclusion via AIS-equivalent ICD proxy (strict primary / liberal sensitivity) + First ICU GCS recorded (`icustays.intime ± 2h`).
- Expected N ≈ 3,000-3,500 after exclusions.

---

# 日本語詳細

## 1. 上位原則 (Menon 2025 ベース)

論文の core message:

> The GCS remains central to TBI characterization but **must include detailed scoring of eye, verbal, and motor components, with identification of confounding factors and clear documentation of non-assessable components**.

GCS2.0 はこの原則をデータ抽出の段階から守ることで、Paper 1 / 2 のすべての解析を一貫した dataset で実行できるようにする。

**用語注記**: Menon 2025 は "confounding factors" の語を使うが、本研究 (Paper 1) は **fairness calibration audit** であり causal inference の枠組みではない。本 document では Menon の "confounding factors" を **case-mix covariates / 共変量** として翻訳・運用し、causal-inference の confounder 概念には依拠しない (Paper 1 concept Step 4 用語注記を参照)。

## 2. 8 つのデータ構造ルール

### Rule 1: GCS は 4 カラムで保持

**根拠**: Menon 2025 line 70, Teasdale 2014 ("component for individuals, total for groups").

**設計**:
```sql
gcs_eye        INT,   -- 1-4
gcs_verbal     INT,   -- 1-5
gcs_motor      INT,   -- 1-6
gcs_total      INT    -- 3-15 (E+V+M)
```

**MIMIC-IV からの取得**: `mimiciv_derived.gcs` テーブルに `gcs_motor`, `gcs_verbal`, `gcs_eyes`, `gcs` がすべて入っている (チーム内で確認済み)。raw chartevents からは itemid 220739 (Eye), 223900 (Verbal), 223901 (Motor) を集約。

**注意**: derived table の定義 (intubated 患者の verbal をどう扱っているか) を SQL レベルで確認する必要がある — 後述の Rule 2 と整合させる。

---

### Rule 2: 評価不能 component は "U" suffix で記録

**根拠**: Menon 2025 line 97, Table 1 注 b. 例: 鎮静・挿管患者 → `GCS 3U`, `M(U) V(U) E(U)`.

**設計**:
```sql
gcs_eye               INT,    -- score (1-4); untestable は 1 を入れる
gcs_eye_untestable    BOOL,
gcs_verbal            INT,
gcs_verbal_untestable BOOL,
gcs_motor             INT,
gcs_motor_untestable  BOOL,
gcs_total             INT,    -- E+V+M
gcs_has_untestable    BOOL    -- いずれか1つでも untestable なら TRUE
```

**MIMIC-IV からの取得**:
- 挿管中: derived invasive ventilation intervals を primary とし、`procedureevents` の itemid (Endotracheal intubation), `ventilator_setting`, GCS verbal ETT text を supporting evidence として判定
- 鎮静 / 鎮痛 context: ICU `inputevents` の active infusion / administration と ED pyxis dispense proxy から判定 (propofol, midazolam, lorazepam, diazepam, ketamine, etomidate, dexmedetomidine, fentanyl, hydromorphone, morphine)
- chartevents で verbal が記録不能フラグ (`"None"`, `"No Response-ETT"`, `"1.0 ET/Trach"` 等) → `gcs_verbal_untestable = TRUE`

**運用**:
- 主解析: untestable component は 1 扱い → sum score に算入 (Menon Table 1 推奨)
- 感度解析 1: untestable を含む患者を除外
- 感度解析 2: untestable component を **欠測**として multiple imputation

---

### Rule 3: 瞳孔反応は GCS と分離して保持

**根拠**: Menon 2025 line 85.
> "record these separately from the GCS, rather than as a combined GCS-P score."

**設計**:
```sql
pupil_left_reactive   BOOL,  -- TRUE = reactive (Brisk or Sluggish), FALSE = Non-reactive/fixed, NULL = not assessed (Sluggish counted as reactive; binary present-vs-absent)
pupil_right_reactive  BOOL,
pupil_left_size_mm    NUMERIC,
pupil_right_size_mm   NUMERIC
```

**MIMIC-IV からの取得**: `chartevents` の itemid (`Pupil Response Left`, `Pupil Response Right`, `Pupil Size Left` 224733, `Pupil Size Right` 223907) — **テキスト値**(`valuenum` は NULL)なので enum 化 / パースが必要。サイズは `'3mm'`→3、`Pinpoint`→1、`Fully Dilated`→8、`Surgical`→NA にパースし、原カテゴリと surgical フラグを別途保持。数値 pupillometer 項目 (230103/230105, mm) は全 MIMIC で ~3,600 行のみのため primary には使わない。

**注意**: 自動 pupillometry は MIMIC-IV では限定的。pupillometer のデータがある患者と manual assessment の患者を分ける `pupil_assessment_method` カラムも検討。

---

### Rule 4: Time-zero は **First ICU GCS** 単一 anchor (確定)

**根拠 (実装制約)**: MIMIC-IV-ED v2.2 の `triage` テーブルには `temperature / heartrate / resprate / o2sat / sbp / dbp / pain / acuity / chiefcomplaint` のみが記録され、**GCS カラムは存在しない**。`vitalsign` テーブルにも GCS は無い。`diagnosis` / `medrecon` / `pyxis` も該当なし。したがって **ED-arrival GCS / ED-discharge GCS いずれも MIMIC-IV では構造化データとしては取得不能**。Menon 2025 の IMPACT time-substitution scheme は本データセットでは実装できない。

**確定した運用**: Paper 1 は **First ICU GCS** (`icustays.intime ± 2h` window の `chartevents` 初回セット) を **single time-zero anchor** とする。Exposure timing の sensitivity は実施しない (より早期の anchor が存在しないため)。

**設計**:
```sql
-- First ICU GCS (= primary exposure)
gcs_first_icu_eye, gcs_first_icu_verbal, gcs_first_icu_motor, gcs_first_icu_total INT,
gcs_first_icu_eye_untestable, ..._verbal_untestable, ..._motor_untestable BOOL,
gcs_first_icu_*_reason TEXT,        -- intubation / sedation_context / other
gcs_first_icu_communication_context TEXT, -- documented_aphasia / language_proxy / none
gcs_first_icu_charttime TIMESTAMP,
gcs_first_icu_set_complete BOOL,    -- E/V/M 3 component が ±30 分 window で揃ったか

-- ICU discharge GCS (= primary outcome 構成要素)
gcs_icu_discharge_eye, ..._total INT,
gcs_icu_discharge_charttime TIMESTAMP,

-- Last observed GCS (sensitivity 用)
gcs_last_observed_eye, ..._total INT,
gcs_last_observed_charttime TIMESTAMP
```

**Set 化 rule (Paper 1 E 節と同期)**: 同一 `charttime` の complete E/V/M set を優先。complete set が無い場合、`icustays.intime` に最も近い component を組み合わせた **±30 分以内の triplet** を採用。±30 分以内に 3 component が揃わない場合は `gcs_first_icu_set_complete = FALSE` として incomplete / missing GCS set 扱い。

**取得対象から外す GCS column**: 旧 schema にあった `gcs_ed_first_*` / `gcs_ed_discharge_*` / `gcs_pre_intubation_*` は本 v0.2 では **抽出対象から削除**。理由は (a) ED GCS が MIMIC-IV-ED に存在しない、(b) pre-intubation GCS は現行解析方針で用いないため (Rule 6 参照)。

**Limitations 上の意味**: 実臨床で GCS が判断に使われる場面は pre-hospital triage / ED 評価 / ICU 入室時と複数段階あり、特に trauma center triage (field GCS) や挿管適応判断 (ED GCS) は本研究の anchor より早期。本研究の差分シグナルが ED triage 段階の意思決定にどれだけ転移するかは外部検証が必要 (Paper 1 Limitations Theme C 参照)。

---

### Rule 5: "Best resuscitated GCS" は使わない

**根拠**: Menon 2025 line 89.
> "the concept of 'best resuscitated' GCS is not relevant to modern pre-hospital practice"

**実装**: 旧 R code に `best_resuscitated_gcs` のような変数があれば deprecate。pre-hospital GCS も信頼性が低いため、主解析には含めない。

---

### Rule 6: 挿管直前 GCS は **本 v0.2 では抽出対象から外す** (Paper 2 で再検討)

**Paper 1 v0.2 の判断**: 当初は Menon 2025 line 95 に従って `gcs_pre_intubation_*` 専用カラムを保持する方針だったが、**Paper 1 の現行解析方針 (First ICU GCS を single time-zero anchor とする) では pre-intubation GCS を用いる場面が無い**。挿管セッション後の untestable verbal は Rule 2 の Untestable フラグ + reason category (`reason = intubation`) で十分に区別できるため、専用 column の抽出コストに対して analytical use case が乏しい。

**したがって**: `gcs_pre_intubation_*` columns は **本 v0.2 では schema から削除**。

**Future Paper 2 で再検討する場面**:
- 「挿管前後で同じ Total GCS の意味が変わるか」という component-pattern question
- 挿管セッションが GCS measurement に与える影響を直接定量化する subgroup analysis

これらの設問が Paper 2 で active になった時点で、本 schema を v0.3 として再拡張し、`procedureevents` の挿管 charttime と `chartevents` の直前 GCS を引く logic を追加する。

**参考 (元の Menon 推奨)**: 
> "the CSWG concluded that it might be best to record the last GCS before intubation, which integrates the effect of neuroworsening." (Menon 2025 line 95)

Menon の推奨自体は妥当だが、本研究は ICU 入室時を anchor とするため pre-intubation GCS の analytical value が限定的であり、抽出コストを削減する判断を取った。

---

### Rule 7: Case-mix covariate set を extract (用語は covariate; confounder ではない)

**根拠**: Menon 2025 Table 1 の "Expanded clinical characterization" セクションを参考にしつつ、Paper 1 の **fairness calibration audit** 枠組みに合わせて運用。Menon の "confounding factors" は本研究では **case-mix covariates** として翻訳する (本 document 用語注記参照)。

**Paper 1 における各変数の使われ方** (Model 0-3 / IPW PS / descriptive の区別):

| カテゴリ | 変数 | MIMIC-IV テーブル / 取得方法 | Paper 1 での用途 |
|---|---|---|---|
| **GCS measurement context** | 挿管 (flag + timing category) | derived invasive ventilation intervals, `procedureevents`, `chartevents` (vent settings / GCS verbal ETT text) | Model 3 / IPW PS / Table 1 / Untestable reason categorization. Pre-arrival vs in-ED intubation は structured data では安定に分離せず、ICU 入室時点で invasive ventilation active なら `already_intubated_at_icu_admission` とする |
| | Sedation / analgesia context at Initial GCS (First ICU GCS 測定時点近傍) | `mimic_ed.pyxis`, `inputevents`, `prescriptions`; `mimic_ed.medrecon` 補助 | Model 3 / IPW PS / Table 1. ED pyxis は dispense proxy であり confirmed administration ではない |
| | Early ICU sedation (First ICU GCS 後 first 24h) | `inputevents`, `prescriptions`, `chartevents` | eFigure 2 reason breakdown / sensitivity metadata (主要 covariate には用いない) |
| | 中毒 (alcohol / drugs) | `labevents` (ethanol level), notes (toxicology screen) | Optional descriptive (Table 1 に余裕があれば併記) |
| | ED hypoxia (記述) | `mimic_ed.vitalsign` during ED stay | **Table 1 / eTable 2-5 の記述のみ**. Any ED SpO2 <90%; minimum ED SpO2 retained; missing ED vitals are missing, not normal |
| | ED hypotension (記述) | `mimic_ed.vitalsign` during ED stay | **Table 1 / eTable 2-5 の記述のみ**. Any ED SBP <90 mmHg; minimum ED SBP retained; missing ED vitals are missing, not normal |
| **Non-neurologic acute physiology** | **SOFA-no-GCS (first 24h ICU, 0-20)** | `chartevents` (vital signs / FiO2) + `labevents` (PaO2 / platelets / bilirubin / creatinine) + `inputevents` (vasopressor doses) + `outputevents` (urine output) から 5 成分を再構築。`derived.first_day_sofa` も cross-check に用いる | **Model 2 covariate (non-neurologic physiology robustness check) + IPW PS covariate + Table 1** |
| **Injury characterization** | 外傷機序 (blunt / penetrating) | ICD 外因コード + 開放性頭蓋内損傷コード | Model 1 / IPW PS / Table 1 / Step 5 subgroup |
| | Head AIS / ISS / NISS / 部位別 AIS / Berlin polytrauma indicator | ICDPIC-R (TQIP-trained mapping) | **Table 1 / eTable 2-5 の記述変数のみ** — Initial GCS と severity の論理重複により regression / IPW PS の covariate には投入しない (over-adjustment 回避) |
| | Polytrauma 除外フラグ (strict / liberal) | 別途 prespecified ICD code groups (Paper 1 P 節 / eTable 1) | Cohort inclusion / exclusion (descriptive 変数ではない) |
| | Post-traumatic seizure (early, optional) | seizure ICD / timestamped EEG or seizure-care metadata if available | Optional descriptive / sensitivity metadata (Table 1 必須ではない). Primary optional window is 7 days from ED arrival; AED exposure alone is not counted as seizure because prophylaxis is common |
| **ICU treatment intensity / process-of-care (SAP §5.7)** | Cranial neurosurgery (+ decompressive craniectomy subtype) / ICP monitoring・neuromonitoring (+ PbtO2) / EVD / tracheostomy | `procedures_icd` (ICD-9/10-PCS) + `hcpcsevents` (CPT) + `procedureevents` + `chartevents` | **記述のみ / 層別 treatment-intensity 用**。index ICU stay の ever/never。time-varying process-of-care であり GCS→outcome の **mediator** — Models 1-3 / IPW PS には投入しない (baseline confounder ではない) |
| | Hyperosmolar therapy (mannitol / hypertonic saline) / continuous NMB / barbiturate / antiseizure med / temperature-management device / anticoagulation reversal / systemic corticosteroid | `inputevents` + `chartevents` + `prescriptions` | 同上 (記述のみ)。TTM device は any-indication の active cooling であり therapeutic hypothermia とは呼ばない; antiseizure は seizure proxy の治療側 companion; steroid は off-guideline-care marker |
| | Composites: `any_cranial_neurosurgical_intervention` / `any_ich_directed_medical_therapy` / `any_antiseizure_med` | 上記個別変数の OR | **層別 treatment-intensity の primary measure**(個別変数は overall 記述)。sparse-cell 回避のため composite を主指標化 |
| **Pre-existing characteristics** | age / age category | `patients.anchor_age` (`91` is top-coded as >=91) | Model 1 / IPW PS / Stratification axis (Age 軸) / Table 1. `anchor_age = 91` is included in the >=75 category; exact age above the top-coding threshold is not recovered |
| | Charlson Comorbidity Index | index hospitalization `diagnoses_icd` から Quan ICD-9/10 mapping で派生 (`comorbidity` derived) | Model 1 / IPW PS / Table 1. Age-adjusted score にはしない。POA / prior look-back 不在のため "ICD-coded comorbidity proxy" と表記 |
| | anticoagulants / antiplatelets at admission | primary = `mimic_ed.medrecon`; fallback = first 24h `prescriptions` | Table 1 (記述のみ). medrecon は home medication source、prescription fallback は at-admission proxy として区別 |
| | ICD-coded dementia history | index hospitalization `diagnoses_icd` (ICD-10 F00-F03 / G30; ICD-9 290.x / 331.0) | Table 1 (記述のみ; POA / prior look-back 不在のため "pre-injury" と断言せず history proxy 表記) |
| **Outcomes / mortality** | mortality (ICU / hospital / recorded 30d / recorded 1y) | `admissions.hospital_expire_flag` / `deathtime`, `patients.dod` | Primary composite outcome 構成要素 / 副次 outcome / Table 1. 30d / 1y は `admittime` 起点の recorded mortality とする。Public MIMIC には個別 censoring date がないため complete adjudicated follow-up とは解釈しない |
| | LoC, PTA | notes のみ | **取得不能 (Limitations 行き)** |
| **Demographics (Paper 1 stratification axes)** | Race / Ethnicity | index admission `admissions.race` (White / Black / Hispanic / Asian / Other / Unknown-Missing) | Stratification axis (confirmatory binary contrast = White vs non-White / exploratory full-category). Unknown / Unable to obtain / Patient declined / blank / missing are Unknown-Missing and excluded from race-specific inference |
| | Sex | `patients.gender` | Stratification axis (Male vs Female) |
| | Documented preferred language (LEP proxy) | `admissions.language` (English preferred / Non-English preferred / Unknown-Missing) | Stratification axis (proxy-defined groups; measured English proficiency ではない). `ENGLISH` is English preferred, known non-English values are Non-English preferred, and `?` / NULL / blank / Unknown / Unable to obtain / Patient declined values are Unknown-Missing and excluded from language-specific inference |
| | Insurance (SES proxy, optional) | `admissions.insurance` | Optional descriptive (Table 1 に余裕があれば併記) |

**用語の運用**:
- Models 1-3 や IPW で投入される変数は **共変量 / covariate / case-mix variable** と呼ぶ。"Confounder" / "交絡" は本研究の estimand には対応しないため原則使わない。
- Head AIS / ISS / 部位別 AIS / NISS / Berlin indicator は **descriptive variable** であり、Models 1-3 にも IPW PS にも投入しない (Paper 1 Step 4 over-adjustment 議論参照)。
- ICU treatment intensity / process-of-care 変数 (SAP §5.7) は **descriptive / time-varying な process-of-care (mediator)** であり、covariate でも confounder でもない。Models 1-3 / IPW PS には投入せず、層別の treatment-intensity 記述にのみ用いる。
- "Non-neurologic acute physiology" の調整は SOFA-no-GCS で行う (severity の anatomic 並列指標である Head AIS とは分離)。

**MIMIC で取れない変数**: PTA、LoC、SES の詳細 (education / employment)、mechanism of injury の詳細 (administrative ICD 由来 proxy のみ取得可能)、chart-adjudicated AIS、AAST 臓器損傷 grade、POA (Present-on-Admission) フラグ、GOSE / GOS-E。
→ これらは Paper 1 Limitations の Theme A / B / C で明示。Note mining (LLM 抽出) は本 v0.2 では実施せず、Future direction として位置づける。

---

### Rule 8: Day 1-14 daily landmark GCS を専用副テーブルで保持 (anchor は ICU intime; 報告は Day 3 / 7 / 14)

**根拠**: Menon 2025 論文タイトル *"Clinical Assessment on Days 1-14 for the Characterization of TBI"* — Day 1-14 の経時的 characterization が枠組みの中核。

**抽出方針**: **データは Day 1 から Day 14 まで 14 点すべて** を `gcs2_landmark_daily` 副テーブルに格納し、Paper 1 本文では **Day 3 / 7 / 14 の 3 点を headline として報告**、残り 11 日は **state occupancy plot (Figure 4 / eFigure 8)** で使用する。

**時間アンカーの確定 (Paper 1 v0.2 と整合)**: **ICU 入室時刻 (`icustays.intime`) + day_n × 24h** を anchor として使う。当初は ED arrival + day_n × 24h を採用していたが、Primary exposure である First ICU GCS が `icustays.intime ± 2h` で定義されるため、**ED arrival anchor だと Day 1 window が First ICU GCS measurement より前 (= exposure 前) になりうる**症例が生じる (ED 滞在が長い場合)。Exposure → outcome の時間順序を保証するため、ICU intime anchor に変更した。

**設計** (副テーブル `gcs2_landmark_daily`、1 行 = 1 患者 × 1 landmark day):
```sql
subject_id, hadm_id, stay_id,
day_n              INT,        -- 1..14
landmark_time      TIMESTAMP,  -- icustays.intime + day_n * 24h
gcs_eye, gcs_verbal, gcs_motor, gcs_total INT,
gcs_eye_untestable, gcs_verbal_untestable, gcs_motor_untestable BOOL,
gcs_*_reason TEXT,             -- intubation / sedation_context / other
communication_context TEXT,    -- documented_aphasia / language_proxy / none
gcs_has_untestable BOOL,
charttime          TIMESTAMP,
state              TEXT        -- 5 値: 'alive_GCS_13_15' / 'alive_GCS_3_12'
                               --       / 'dead' / 'discharged_alive' / 'no_record'
```

**MIMIC-IV からの取得 ロジック**:
1. **時間アンカー**: `icustays.intime` + `day_n * 24h` (day_n = 1..14)
2. 各 landmark **± 12h window** 内で、`gcs2_gcs_serial` から **landmark 時刻に時間差が最も小さい** GCS 測定を 1 件選択
3. **`state` (5 値) を以下のロジックで設定** (Paper 1 Outcome 副次節と同期):
   - landmark 時刻 ≥ `patients.dod` → `'dead'`
   - landmark 時刻 ≥ `icustays.outtime` かつ patient alive (death なし) → `'discharged_alive'` (ICU 退室後で生存退院済み)
   - 在院中 (`icustays.intime ≤ landmark_time < icustays.outtime` かつ alive) かつ window 内に GCS measurement あり:
     - GCS Total 13-15 → `'alive_GCS_13_15'`
     - GCS Total 3-12 → `'alive_GCS_3_12'`
   - 在院中 かつ window 内に GCS measurement なし → `'no_record'`
4. **Untestable 処理は Rule 2 と同一** (Menon U+1)

**Window 設計の根拠**: ± 12h は daily landmark が overlap なく接する境界値 (詳細は前版と同じ)。

**解析時の運用** (Paper 1 v0.2 と同期):
- **Paper 1 headline (Day 3 / 7 / 14 favorable status)**: `WHERE day_n IN (3, 7, 14)` で filter。Favorable / unfavorable 判定は以下:
  - `state = 'alive_GCS_13_15'` → favorable
  - `state ∈ {'alive_GCS_3_12', 'dead'}` → unfavorable
  - `state = 'discharged_alive'` → **退院前 / ICU 退室前 last observed GCS** で favorable / unfavorable を判定 (Paper 1 Outcome 副次節参照)
  - `state = 'no_record'` → primary は missing、sensitivity で直前 GCS による LOCF
- **State occupancy plot (Figure 4 / eFigure 8)**: `WHERE day_n BETWEEN 1 AND 14` で全 14 点を使用
  - Figure 4 (本文 3-state collapsed version): `alive_GCS_13_15` → "Favorable in-hospital"、`{alive_GCS_3_12, no_record}` → "Unfavorable in-hospital"、`{dead, discharged_alive}` → "Out-of-cohort" (2-tone shading で dead と discharged_alive を視覚区別)
  - eFigure 8 (5-state full version): 5 状態をそのまま提示
- Paper 1 では **層別軸 × landmark の observed proportion を併記** し、informative missingness を可視化

**変更点 (v0.1 からの主要変更)**:
- 時間 anchor: `ED arrival + day_n × 24h` → `ICU intime + day_n × 24h`
- 旧 `observed BOOL` + `unobserved_reason TEXT` (3 値) → 新 `state TEXT` (5 値、observed と unobserved を統合した state classification)
- 観察された 2 状態 (`alive_GCS_13_15` / `alive_GCS_3_12`) を state classification に取り込むことで、Figure 4 / eFigure 8 の stacked plot を直接 derive 可能に

**注意**: 14 日分の全 landmark を保持しても 1 患者あたり最大 14 行で軽量。`gcs2_landmark_daily` は `gcs2_cohort` を膨らませないための分離設計。

---

## 3. 提案 dataset schema (extraction v0.2 — Paper 1 concept v0.2 と整合)

主テーブル `gcs2_cohort` (1行 = 1 患者 = 1 hospitalization):

```sql
-- Identifiers
subject_id, hadm_id, stay_id,

-- Time anchors (Paper 1 収集項目 §1)
ed_intime TIMESTAMP,                 -- mimic_ed.edstays.intime (Day landmark anchor ではない; ED 経由確認 / 内部 QC 用)
ed_outtime TIMESTAMP,                -- mimic_ed.edstays.outtime (内部 QC のみ; 論文 figures には表示しない)
admittime TIMESTAMP, dischtime TIMESTAMP,
icu_intime TIMESTAMP, icu_outtime TIMESTAMP,
intubation_time TIMESTAMP,           -- 挿管 charttime (procedureevents)
death_time TIMESTAMP,                -- admissions.deathtime / patients.dod

-- Stratification axes (Paper 1 収集項目 §2; Paper 1 中心)
race TEXT,                           -- White / Black / Hispanic / Asian / Other / Unknown-Missing
sex TEXT,                            -- Male / Female
age INT,                             -- patients.anchor_age, top-coded 91 = >=91
age_topcoded_91 BOOL,
age_category TEXT,                   -- 18-44 / 45-64 / 65-74 / >=75
language TEXT,                       -- admissions.language
language_category TEXT,              -- English preferred / Non-English preferred / Unknown-Missing
language_unknown BOOL,
lep_proxy_non_english BOOL,          -- known documented preferred language = non-English (LEP proxy); missing if language_unknown
insurance TEXT,                      -- optional (SES proxy, descriptive)

-- TBI 診断とコホート定義 (収集項目 §4)
tbi_icd_codes ARRAY<TEXT>,           -- CDC TBI surveillance case definition に該当した ICD codes
polytrauma_strict_exclude BOOL,      -- extracranial AIS ≥3 相当 (primary exclusion)
polytrauma_liberal_exclude BOOL,     -- extracranial AIS ≥4 相当 (sensitivity exclusion)
mechanism TEXT,                      -- 'blunt' / 'penetrating'
icu_type TEXT,                       -- TSICU / Neuro ICU / SICU / MICU (CCU/CSRU は除外済)

-- Primary exposure: First ICU GCS (Rule 4, 収集項目 §3)
gcs_first_icu_eye INT, gcs_first_icu_verbal INT, gcs_first_icu_motor INT, gcs_first_icu_total INT,
gcs_first_icu_eye_untestable BOOL, gcs_first_icu_verbal_untestable BOOL, gcs_first_icu_motor_untestable BOOL,
gcs_first_icu_eye_reason TEXT, gcs_first_icu_verbal_reason TEXT, gcs_first_icu_motor_reason TEXT,
                                      -- 'intubation' / 'sedation_context' / 'other' / NULL
gcs_first_icu_communication_context TEXT,
                                      -- 'documented_aphasia' / 'language_proxy' / 'none' / NULL
gcs_first_icu_set_complete BOOL,     -- E/V/M が ±30 分 window で揃ったか
gcs_first_icu_charttime TIMESTAMP,

-- Pupillary (Rule 3; optional descriptive for Paper 1)
pupil_left_reactive_first BOOL, pupil_right_reactive_first BOOL,
pupil_left_size_mm_first NUMERIC, pupil_right_size_mm_first NUMERIC,  -- parsed from bedside text ('3mm'->3, Pinpoint->1, Fully Dilated->8, Surgical->NA)
pupil_left_size_cat_first TEXT, pupil_right_size_cat_first TEXT,      -- raw bedside category preserved
pupil_size_surgical_first BOOL,                                       -- either eye charted 'Surgical'

-- Outcomes (Paper 1 収集項目 §7)
gcs_icu_discharge_eye INT, ..., gcs_icu_discharge_total INT,
gcs_icu_discharge_charttime TIMESTAMP,
gcs_icu_discharge_missing BOOL,      -- ICU 生存退室で complete pre-discharge triplet がない場合 TRUE
gcs_last_observed_eye INT, ..., gcs_last_observed_total INT,
gcs_last_observed_charttime TIMESTAMP,
gcs_max_during_icu INT,              -- ICU 在室中 max Total GCS (recovery ceiling, descriptive)
favorable_primary BOOL,              -- TRUE 生存 AND ICU discharge GCS 13-15; FALSE death or GCS<=12; missing if survivor lacks discharge GCS
favorable_primary_missing_unfav BOOL,-- sensitivity: survivor without discharge GCS を unfavorable として再コード
favorable_sensitivity_gcs15 BOOL,    -- 生存 AND ICU discharge GCS 15 のみ (Step 5 sensitivity; discharge GCS missing は missing)
icu_los_days NUMERIC,
icu_mortality BOOL, hospital_mortality BOOL, dod_30d BOOL, dod_1y BOOL,

-- Case-mix covariates (Rule 7; covariate, not "confounder")
charlson_index INT,                  -- ICD-coded comorbidity proxy

-- SOFA-no-GCS (first 24h ICU, 0-20): 5 organ system 合計; CNS 除外
sofa_no_gcs_total INT,
sofa_respiratory INT, sofa_coagulation INT, sofa_liver INT,
sofa_cardiovascular INT, sofa_renal INT,
sofa_*_missing BOOL,                 -- component missing flag (Step 5 sensitivity 用)

-- 治療 / 測定文脈 (Model 3)
sedation_context_at_initial_gcs BOOL,     -- First ICU GCS 測定時点近傍の鎮静/鎮痛 context
ed_sedative_analgesic_exposure BOOL,      -- ED pyxis dispense proxy; confirmed administration ではない
early_icu_sedation_analgesia_flag BOOL,   -- First ICU GCS 後 first 24h の鎮静/鎮痛 exposure (Model 3 covariate には用いない; eFigure 2 reason breakdown 用)
intubation_flag BOOL,                     -- 機械的人工換気の開始/存在 (時刻は intubation_time)
intubation_timing_category TEXT,          -- already_intubated_at_icu_admission / new_in_icu / no_invasive_vent_evidence

-- Descriptive variables (記述のみ; analytical covariate には用いない)
ed_hypoxia_flag BOOL,                -- ED SpO2 <90% anytime during ED stay — Table 1 / eTable のみ
ed_hypotension_flag BOOL,            -- ED SBP <90 anytime during ED stay — Table 1 / eTable のみ
spo2_min_ed NUMERIC,
sbp_min_ed NUMERIC,
anticoagulant_at_admission BOOL, antiplatelet_at_admission BOOL,
icd_coded_dementia_history BOOL,     -- POA 不在のため "pre-injury" 断言せず ICD-coded history proxy
post_traumatic_seizure_proxy BOOL,   -- optional descriptive
intoxication_flag BOOL,              -- optional descriptive (alcohol / drugs)

-- ICU treatment intensity / process-of-care (SAP §5.7; descriptive, time-varying;
--   NOT covariate / NOT IPW PS — mediator of GCS->outcome. Index ICU stay ever/never.)
cranial_neurosurgery BOOL, decompressive_craniectomy BOOL,
icp_monitor BOOL, pbto2_monitor BOOL, evd_drain BOOL, tracheostomy_icu BOOL,
mannitol BOOL, hypertonic_saline BOOL, hyperosmolar_therapy BOOL,
neuromuscular_blockade BOOL, barbiturate_infusion BOOL, antiseizure_med BOOL,
temperature_management_device BOOL,  -- active cooling device, any indication (NOT therapeutic hypothermia)
anticoag_reversal BOOL, systemic_corticosteroid BOOL,
any_cranial_neurosurgical_intervention BOOL,  -- composite (stratified-table primary)
any_ich_directed_medical_therapy BOOL,        -- composite (stratified-table primary)
any_antiseizure_med BOOL,                      -- composite (stratified-table primary)

-- ICDPIC-R 派生 (記述専用; covariate には用いない)
head_ais_max INT,                    -- ICDPIC-R sev_1
iss INT, niss INT,                   -- riss, niss
max_extracranial_ais INT,            -- max(sev_2..sev_5)
ais_face INT, ais_chest INT, ais_abdomen INT, ais_extremity INT,
berlin_polytrauma_indicator BOOL,    -- AIS ≥3 が 2 部位以上
icdpicr_method TEXT, icdpicr_version TEXT,

-- Provenance
mimic_version TEXT,                  -- e.g. 'MIMIC-IV v3.1 / MIMIC-IV-ED v2.2'
extraction_datetime TIMESTAMP,
sql_hash TEXT
```

副テーブル `gcs2_gcs_serial` (1行 = 1 GCS 測定, longitudinal 解析用; Day landmark 抽出と untestable handling sensitivity の base table):

```sql
subject_id, hadm_id, stay_id, charttime,
gcs_eye INT, gcs_verbal INT, gcs_motor INT, gcs_total INT,
gcs_eye_untestable BOOL, gcs_verbal_untestable BOOL, gcs_motor_untestable BOOL,
gcs_eye_reason TEXT, gcs_verbal_reason TEXT, gcs_motor_reason TEXT,
gcs_set_complete BOOL,
location TEXT,                       -- 'ED' / 'Ward' / 'ICU'
on_sedation BOOL, on_ventilation BOOL,
hours_from_icu_intime NUMERIC,       -- ICU intime からの経過時間 (Day landmark 検索の base)
raw_value_eye TEXT, raw_value_verbal TEXT, raw_value_motor TEXT
                                      -- chartevents.value の raw text (untestable reason parsing のため保持; manual validation にも使う)
```

副テーブル `gcs2_landmark_daily` (Rule 8; 1行 = 1 患者 × 1 landmark day, day_n = 1..14):

```sql
subject_id, hadm_id, stay_id,
day_n INT,                           -- 1..14
landmark_time TIMESTAMP,             -- icu_intime + day_n * 24h
gcs_eye INT, gcs_verbal INT, gcs_motor INT, gcs_total INT,
gcs_eye_untestable BOOL, gcs_verbal_untestable BOOL, gcs_motor_untestable BOOL,
gcs_*_reason TEXT,
gcs_has_untestable BOOL,
charttime TIMESTAMP,
state TEXT                           -- 'alive_GCS_13_15' / 'alive_GCS_3_12'
                                      --  / 'dead' / 'discharged_alive' / 'no_record'
```

- 抽出ロジック: `gcs2_gcs_serial` から ± 12h window で landmark 時刻に最も近い 1 件を選択 (詳細は Rule 8)
- Paper 1 本文 Day 3 / 7 / 14 headline: `WHERE day_n IN (3, 7, 14)` + `state` から favorable / unfavorable を導出
- State occupancy plot (Figure 4 / eFigure 8): `WHERE day_n BETWEEN 1 AND 14` で全 14 点を使用

---

## 4. Decisions locked in v0.2 (Paper 1 concept v0.2 と整合)

以下はすべて Paper 1 concept v0.2 で確定済み:

1. **Time-zero**: **First ICU GCS 単一 anchor** (ED-arrival / ED-discharge GCS は MIMIC-IV-ED に存在しないため実装不可)。Sensitivity は実施しない。
2. **Untestable handling**: **Menon U+1 が primary**; 除外と multiple imputation は Step 5 sensitivity (eFigure 3) で並置。Reason category は `intubation` / `sedation_context` / `other` の 3 値として `chartevents.value` と measurement context から抽出する。Documented non-English preferred language / aphasia は reason ではなく communication-context flag として別保持する。
3. **Pediatric 除外**: **age ≥ 18 で除外** (Paper 1 P 節)。
4. **Note mining (LoC / PTA / mechanism 詳細 / SES)**: **Paper 1 v0.2 では実施しない**。Limitations Theme A / B / C で明示。Future direction として LLM-based note mining を pilot 化する余地あり。
5. **MIMIC-3 cohort**: 本 dataset は **MIMIC-IV v3.1 + MIMIC-IV-ED v2.2 のみで完結**。MIMIC-3 replicate は scope 外。

## 5. 残る運用判断 (extraction 実装フェーズで決定)

抽出 SQL 着手後に決まる adaptive parameters:

1. **Restricted cubic spline の degrees of freedom** (Paper 1 Step 3): cohort 抽出後の effective sample size を見て確定。OSF pre-registration では framework は確定、df は data-informed parameter として disclosure。
2. **IPW common support truncation の thresholds** (1st / 99th percentile が default): stabilized weight 分布を見て extreme weight が残る場合は further restriction を検討。
3. **SOFA-no-GCS component missingness handling**: missingness が大きい component (例えば bilirubin missing >30%) があれば missing indicator / complete-case の選択を再評価 (Step 5 sensitivity の一部)。
4. **Race 5 群 IPW の positivity 不良時の binary collapse**: White vs non-White binary IPW を補助として提示するか、5 群 IPW を exploratory にとどめるかは抽出後判断。

---

## 6. Next Actions

| # | Action | Owner | Status / Due |
|---|---|---|---|
| 1 | `gcs2_cohort` / `gcs2_gcs_serial` / `gcs2_landmark_daily` schema を SQL で実装 | Ryohei | 進行中 |
| 2 | SOFA-no-GCS 5 成分の `chartevents` / `labevents` / `inputevents` / `outputevents` 抽出 logic を確立し、`derived.first_day_sofa` との cross-check を実施 | Ryohei | SQL 実装の一部 |
| 3 | Untestable reason categorization の `chartevents.value` text parsing dictionary を仕上げ、~200 件の manual clinician validation を実施 | Ryohei | 抽出後 |
| 4 | 旧 R 解析 code との対応表を作成 (新 schema への migration map) | (assigned) | SQL 実装後 |
| 5 | OSF pre-registration (analysis framework + adaptive parameter disclosure rules) | Ryohei | データ抽出**前** |

---

## References

- Menon DK, Silverberg ND, Ferguson AR, et al. Clinical Assessment on Days 1-14 for the Characterization of Traumatic Brain Injury: Recommendations from the 2024 NINDS Traumatic Brain Injury Classification and Nomenclature Initiative Clinical/Symptoms Working Group. *J Neurotrauma* 2025;42(13-14):1038-1055. PMID 40393504. DOI: 10.1089/neu.2024.0577
- Teasdale G, Maas A, Lecky F, Manley G, Stocchetti N, Murray G. The Glasgow Coma Scale at 40 years: standing the test of time. *Lancet Neurol* 2014;13(8):844-54. PMID 25030516. DOI: 10.1016/S1474-4422(14)70120-6
- Steyerberg EW et al. Predicting outcome after traumatic brain injury: development and international validation of prognostic scores based on admission characteristics (IMPACT model). *PLoS Med* 2008;5(8):e165. PMID 18684008. DOI: 10.1371/journal.pmed.0050165
- Johnson AEW, ..., Celi LA, Mark RG. MIMIC-IV, a freely accessible electronic health record dataset. *Sci Data* 2023;10:1. PMID 36596836. DOI: 10.1038/s41597-022-01899-x
