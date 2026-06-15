# =============================================================================
# code/data_extraction/R/db.R
# DBI / duckdb connection helpers for the GCS2.0 extraction pipeline.
# =============================================================================
# Purpose:
#   Centralize how the pipeline opens, audits, and inspects the local
#   MIMIC-IV DuckDB file. Three guarantees that the rest of the pipeline
#   relies on:
#     1. The connection is ALWAYS opened read_only = TRUE — MIMIC-derived
#        data must never be modified by this extraction.
#     2. The DB path is resolved through a single function (`mimic_db_path()`)
#        so reproducing the pipeline on a new machine requires changing
#        exactly one environment variable.
#     3. `mimic_db_audit()` captures (size, mtime) BEFORE Stage 0 starts and
#        AFTER Stage 5 finishes. Stage 5 `stopifnot()`s the two snapshots
#        are byte-identical — this is the proof that the run was read-only.
#
# Reproduction:
#   Set MIMIC_DUCKDB_PATH to the local DuckDB file before rendering. The
#   `connect_mimic()` helper falls back to `options(gcs2.mimic_db_path)` and
#   then to `data/mimic.duckdb` relative to the project root.
# =============================================================================


#' Path to the authoritative MIMIC-IV DuckDB.
#'
#' Resolution order:
#' 1. Explicit function argument to `connect_mimic()` / `mimic_db_audit()`.
#' 2. `MIMIC_DUCKDB_PATH` environment variable.
#' 3. R option `gcs2.mimic_db_path`.
#' 4. `data/mimic.duckdb` relative to the project root.
#'
#' @return Character scalar path.
mimic_db_path <- function() {
  env_path <- Sys.getenv("MIMIC_DUCKDB_PATH", unset = "")
  if (nzchar(env_path)) {
    return(normalizePath(env_path, mustWork = FALSE))
  }

  opt_path <- getOption("gcs2.mimic_db_path", NULL)
  if (!is.null(opt_path) && nzchar(opt_path)) {
    return(normalizePath(opt_path, mustWork = FALSE))
  }

  normalizePath(file.path("data", "mimic.duckdb"), mustWork = FALSE)
}


#' Open a read-only connection to the authoritative MIMIC-IV DuckDB.
#'
#' Always opens read_only = TRUE. Caller is responsible for
#' `DBI::dbDisconnect(con, shutdown = TRUE)`.
#'
#' @param path Path to the DuckDB file. Defaults to `mimic_db_path`.
#' @return A DBI connection.
connect_mimic <- function(path = mimic_db_path()) {
  if (!file.exists(path)) {
    stop(
      sprintf("MIMIC DuckDB not found at: %s", path),
      "\nSet MIMIC_DUCKDB_PATH to the local MIMIC DuckDB file before rendering.",
      call. = FALSE
    )
  }
  DBI::dbConnect(duckdb::duckdb(), dbdir = path, read_only = TRUE)
}


#' Capture file metadata for the authoritative DB (QC audit).
#'
#' Use in `00_setup.qmd` *before* extraction and in `05_assemble.qmd` *after* to
#' verify the DB has not been modified (read-only audit). Compare `size_bytes`
#' and `mtime` across the two snapshots.
#'
#' @return A named list with path, size, and mtime.
mimic_db_audit <- function(path = mimic_db_path()) {
  info <- file.info(path)
  list(
    path       = path,
    exists     = !is.na(info$size),
    size_bytes = info$size,
    size_gb    = round(info$size / 1024 ^ 3, 2),
    mtime      = info$mtime,
    captured_at = Sys.time()
  )
}


#' Row counts for the main tables (QC summary in 00_setup.qmd).
#'
#' @param con DBI connection (e.g., from `connect_mimic()`).
#' @param tables Character vector of table names. Defaults to the GCS2.0 use set.
#' @return data.frame with columns `table`, `n_rows`. `NA` for tables that fail.
mimic_table_row_counts <- function(con, tables = NULL) {
  if (is.null(tables)) {
    tables <- c(
      "hosp_admissions", "hosp_patients", "hosp_diagnoses_icd",
      "hosp_d_icd_diagnoses", "hosp_labevents", "hosp_prescriptions",
      "icu_icustays", "icu_chartevents", "icu_inputevents",
      "icu_outputevents", "icu_procedureevents", "icu_d_items",
      "ed_edstays", "ed_diagnosis", "ed_triage", "ed_vitalsign",
      "ed_pyxis", "ed_medrecon"
    )
  }
  n_rows <- vapply(tables, function(tbl) {
    sql <- sprintf("SELECT COUNT(*) AS n FROM %s", tbl)
    tryCatch(
      as.integer(DBI::dbGetQuery(con, sql)$n),
      error = function(e) NA_integer_
    )
  }, integer(1))
  data.frame(table = tables, n_rows = n_rows, stringsAsFactors = FALSE)
}


#' Confirm vendor-derived itemids match labels in `icu_d_items` (drift check).
#'
#' Pass a named list of itemid -> expected label substring (case-insensitive).
#' Returns a data.frame with one row per itemid and a `match` boolean.
#'
#' @examples
#' \dontrun{
#'   verify_itemid_labels(con, list(
#'     `220739` = "eye opening",
#'     `223900` = "verbal response",
#'     `223901` = "motor response"
#'   ))
#' }
verify_itemid_labels <- function(con, expectations) {
  itemids <- as.integer(names(expectations))
  sql <- sprintf(
    "SELECT itemid, label, linksto FROM icu_d_items WHERE itemid IN (%s)",
    paste(itemids, collapse = ",")
  )
  found <- DBI::dbGetQuery(con, sql)
  out <- data.frame(
    itemid           = itemids,
    expected_substr  = unname(unlist(expectations)),
    db_label         = NA_character_,
    db_linksto       = NA_character_,
    match            = FALSE,
    stringsAsFactors = FALSE
  )
  for (i in seq_along(itemids)) {
    hit <- found[found$itemid == itemids[i], , drop = FALSE]
    if (nrow(hit) == 1L) {
      out$db_label[i]   <- hit$label
      out$db_linksto[i] <- hit$linksto
      out$match[i] <- grepl(
        expectations[[i]], hit$label,
        ignore.case = TRUE, fixed = FALSE
      )
    }
  }
  out
}
