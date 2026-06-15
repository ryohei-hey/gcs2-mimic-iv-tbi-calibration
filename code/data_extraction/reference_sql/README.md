# reference_sql/ — MIT-LCP/mimic-code vendor

本ディレクトリは公式 MIMIC code repository (`https://github.com/MIT-LCP/mimic-code`) の vendored copy。GCS2.0 抽出パイプラインの SQL を書く際の **公式 derivation を出発点として参照する** ためにここに置く。

## 出典・バージョン

| 項目 | 値 |
|---|---|
| Source | https://github.com/MIT-LCP/mimic-code |
| Commit hash | `57069783095e7770e66ea97da264c0200078ddbf` |
| Commit message | "Merge pull request #1947 from MIT-LCP/alistair/fix_derived_build" |
| Commit date | 2025-11-10 09:54:41 -0500 |
| Vendored on | 2026-05-18 |
| License | MIT (LICENSE ファイル参照) |

## 採用範囲 (vendor 対象)

| Path | 採用理由 | 注記 |
|---|---|---|
| `mimic-code/mimic-iv/concepts/` | BigQuery flavor (公式オリジナル、最新更新が先に入る) | 必要に応じて parity check に使用 |
| `mimic-code/mimic-iv/concepts_duckdb/` | **DuckDB flavor (本プロジェクトで主に参照)** | 方言変換不要 |
| `mimic-code/mimic-iv-ed/README.md` | ED モジュールの説明のみ (concepts なし) | reference 用に薄く保持 |
| `mimic-code/LICENSE` | MIT License (再配布条件) | 必須 |
| `mimic-code/README.md` | 上位 README | reference 用 |
| `mimic-code/styleguide.md` | SQL スタイルガイド | 本プロジェクト SQL 執筆時の参考 |

## 削除した範囲 (vendor 対象外)

| Path | 削除理由 |
|---|---|
| `mimic-iii/` | MIMIC-III は対象外 (本プロジェクトは MIMIC-IV のみ) |
| `mimic-iv-cxr/` / `mimic-iv-note/` / `mimic-iv-waveforms/` | 画像/ノート/波形モジュールは GCS 解析で使わない |
| `src/` | Python ヘルパー (mimic_utils)。R + DuckDB 環境では不要 |
| `mimic-iv/buildmimic/` | データロードスクリプト (BigQuery / Postgres / DuckDB)。すでに mimic.duckdb が構築済み |
| `mimic-iv/notebooks/` | チュートリアル系。本プロジェクトには不要 |
| `mimic-iv/mapping/` | ICD9→10 などの concept_map (>700KB)。必要になれば公式 repo から再取得 |
| `mimic-iv/tests/` | 公式テスト |
| `mimic-iv/concepts_postgres/` | Postgres 方言。DuckDB 方言で十分 |
| `mimic-iv-ed/buildmimic/` | ED データロードスクリプト (既にロード済み) |
| `.git/`, `.github/`, `.gitattributes`, `.gitignore`, `.sqlfluff`, `.travis.yml`, `ISSUE_TEMPLATE.md`, `pyproject.toml`, `README_mimic_utils.md` | リポジトリ管理用ファイル |

## Stage 別の参照 SQL マップ

`protocol/dataextraction_plan.md` 「参照 SQL の vendor (MIT-LCP/mimic-code)」セクションを **本 vendor 後に発見した正しいパスで上書き** したものを以下に示す。**`concepts_duckdb/` を優先**し、なければ `concepts/` (BigQuery) を参照する。

| Stage | 採用 SQL (DuckDB 優先) | 用途 / 改変ポイント |
|---|---|---|
| Stage 2 (GCS) | `mimic-iv/concepts_duckdb/measurement/gcs.sql` | GCS derivation (E/V/M itemid 抽出 + intubation flag)。**改変**: ±2h window + ±30min triplet 化、untestable_reason 4 カテゴリ |
| Stage 2 (補助) | `mimic-iv/concepts_duckdb/firstday/first_day_gcs.sql` | "first day GCS lowest" の取り方。**採用しない** (time-zero が異なる) — 差分のロジックを学ぶ用 |
| Stage 4 (Charlson) | `mimic-iv/concepts_duckdb/comorbidity/charlson.sql` | Quan mapping。R 側 `comorbidity::comorbidity()` 採用予定。SQL 結果との一致確認用 |
| Stage 4 (SOFA) | `mimic-iv/concepts_duckdb/score/sofa.sql` + `mimic-iv/concepts_duckdb/firstday/first_day_sofa.sql` | **改変**: CNS component 除外 (sofa_no_gcs) |
| Stage 4 (BG / PaO2) | `mimic-iv/concepts_duckdb/measurement/bg.sql` | 動脈血ガス由来 PaO2 |
| Stage 4 (Vasopressor) | `mimic-iv/concepts_duckdb/medication/vasoactive_agent.sql` + `mimic-iv/concepts_duckdb/medication/norepinephrine_equivalent_dose.sql` | 血管作動薬 itemid + 用量 |
| Stage 4 (挿管 / 人工呼吸) | `mimic-iv/concepts_duckdb/treatment/ventilation.sql` + `mimic-iv/concepts_duckdb/measurement/ventilator_setting.sql` | 挿管時刻、人工呼吸期間 |
| Stage 4 (Demographics) | `mimic-iv/concepts_duckdb/demographics/icustay_detail.sql` | ICU stay 単位の age/gender/race の取り方 |
| Stage 4 (尿量) | `mimic-iv/concepts_duckdb/measurement/urine_output.sql` | SOFA renal 補助 |
| Stage 4 (年齢) | `mimic-iv/concepts_duckdb/demographics/age.sql` | anchor_age + admission 時年齢の計算 |

**plan ファイルの古いパス記述 (例: `concepts/score/gcs.sql`) は誤りで、正しくは `concepts_duckdb/measurement/gcs.sql`。** これは vendor 後に発見された差異で、`protocol/dataextraction_plan.md` 次回更新時に修正予定。

## itemid を抽出する元ファイル (codelists.R に焼き込み)

| itemid 種別 | 抽出元 SQL |
|---|---|
| GCS components | `concepts_duckdb/measurement/gcs.sql` |
| Vasopressor (各薬剤別) | `concepts_duckdb/medication/{norepinephrine,epinephrine,dopamine,dobutamine,vasopressin,phenylephrine}.sql` |
| Ventilation / 挿管 | `concepts_duckdb/treatment/ventilation.sql` |
| Ventilator settings | `concepts_duckdb/measurement/ventilator_setting.sql` |
| Pupil response | 公式 SQL に含まれない → `icu_d_items` から動的取得して codelists.R に焼き込み |
| Sedation (propofol/midazolam/dexmedetomidine) | 公式 SQL に含まれない (個別薬剤 SQL なし) → `icu_d_items` から動的取得 |

## 運用ルール

1. **読み取り専用扱い**: 本ディレクトリ配下のファイルは `code/data_extraction/*.qmd` 内では **改変しない**。SQL を改変する必要があれば、`.qmd` 内に新規 SQL chunk を書き、冒頭コメントで vendor SQL からの差分を明示する。
2. **更新タイミング**: 公式 repo を pull し直すのは "MIMIC のメジャー更新" または "本プロジェクトで派生 SQL に明示的不具合発見" 時のみ。日常的に追従しない (再現性確保)。
3. **更新手順** (将来用):
   ```sh
   cd code/data_extraction/reference_sql/
   rm -rf mimic-code/
   git clone --depth 1 https://github.com/MIT-LCP/mimic-code.git
   # 上記「削除した範囲」を再適用
   # 本 README の commit hash と vendored on 日付を更新
   ```
4. **派生 SQL からの参照コメント** (各 `.qmd` chunk 冒頭に書く):
   ```r
   # 本 chunk の SQL は
   #   code/data_extraction/reference_sql/mimic-code/mimic-iv/concepts_duckdb/measurement/gcs.sql
   # を出発点とする (commit 57069783095e..., vendored 2026-05-18)
   # 改変箇所:
   #   1) ±2h window + ±30min triplet 化 (paper1_concept.md G7 規格)
   #   2) untestable_reason 4 カテゴリ追加 (paper1_concept.md Rule 2)
   ```

## ライセンス遵守

MIT-LCP/mimic-code は MIT License。`mimic-code/LICENSE` をディレクトリ内に保持。本プロジェクトの最終成果物 (manuscript / output) で SQL ロジックを公式 derivation 由来であることを明示することが推奨される (Methods 注記)。
