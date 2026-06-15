# =============================================================================
# code/analysis/R/read_docx_table.R
# Shared helper: read the first table from a pre-generated DOCX file and return
# a flextable, preserving multi-row (spanner) headers and footer footnotes.
#
# What this does: gtsummary/flextable write Table 1, Table 2 and the eTables to
# .docx with bold runs, multi-row headers (tbl_merge spanners), and footnote
# footer rows. To embed those finished tables inside a Quarto manuscript without
# re-running the analysis, we parse the .docx back into a flextable here.
# Why a shared file: manuscript.qmd and supplement.qmd both need it; keeping one
# definition avoids drift. (The interim report keeps its own inline copy and is
# intentionally left untouched as a frozen snapshot.)
#
# In-cell rich formatting: docx_summary() returns plain cell text only, which
# flattens within-cell bold (gtsummary variable labels) and superscript footnote
# markers. read_docx_cell_runs() recovers those runs straight from the raw
# word/document.xml via xml2, and read_docx_table() re-applies them with
# flextable::compose(). This is layered defensively: if xml2 is unavailable, the
# parse fails, or a cell's recovered text does not match the text-only value
# (e.g. a merge we did not model), that cell silently keeps the text-only
# rendering, so the table can never end up garbled or mis-aligned.
# =============================================================================

suppressPackageStartupMessages({
  library(officer)
  library(flextable)
})

# Recover per-cell run formatting (bold / italic / super- & subscript) that
# docx_summary() discards. Returns a nested list rich[[row]][[col]] where each
# element is a data.frame of runs (text, bold, italic, superscript, subscript),
# with `col` the 1-based logical column (gridSpan-expanded) so it lines up with
# docx_summary()'s cell_id. Returns NULL on any problem so callers fall back to
# the text-only path.
read_docx_cell_runs <- function(path, table_index = 1) {
  if (!requireNamespace("xml2", quietly = TRUE)) return(NULL)
  tryCatch({
    tmp <- tempfile()
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
    utils::unzip(path, files = "word/document.xml", exdir = tmp)
    doc <- xml2::read_xml(file.path(tmp, "word", "document.xml"))
    ns  <- xml2::xml_ns(doc)
    tbls <- xml2::xml_find_all(doc, ".//w:tbl", ns)
    if (length(tbls) < table_index) return(NULL)
    rows <- xml2::xml_find_all(tbls[[table_index]], "./w:tr", ns)

    toggle_on <- function(rpr, tag) {
      if (is.na(rpr)) return(FALSE)
      e <- xml2::xml_find_first(rpr, paste0("./w:", tag), ns)
      if (is.na(e)) return(FALSE)
      v <- xml2::xml_attr(e, "val")
      is.na(v) || !(v %in% c("false", "0", "none"))   # bare <w:b/> = on
    }

    rich <- list()
    for (ri in seq_along(rows)) {
      tcs <- xml2::xml_find_all(rows[[ri]], "./w:tc", ns)
      col <- 1L
      rowruns <- list()
      for (tc in tcs) {
        gs   <- xml2::xml_find_first(tc, "./w:tcPr/w:gridSpan", ns)
        span <- if (!is.na(gs)) suppressWarnings(as.integer(xml2::xml_attr(gs, "val"))) else 1L
        if (is.na(span) || span < 1L) span <- 1L
        runs  <- xml2::xml_find_all(tc, ".//w:r", ns)
        parts <- lapply(runs, function(r) {
          t   <- xml2::xml_find_first(r, "./w:t", ns)
          rpr <- xml2::xml_find_first(r, "./w:rPr", ns)
          va  <- if (!is.na(rpr)) {
            e <- xml2::xml_find_first(rpr, "./w:vertAlign", ns)
            if (!is.na(e)) xml2::xml_attr(e, "val") else NA_character_
          } else NA_character_
          data.frame(
            text        = if (!is.na(t)) xml2::xml_text(t) else "",
            bold        = toggle_on(rpr, "b"),
            italic      = toggle_on(rpr, "i"),
            superscript = !is.na(va) && va == "superscript",
            subscript   = !is.na(va) && va == "subscript",
            stringsAsFactors = FALSE
          )
        })
        cell_df <- if (length(parts)) do.call(rbind, parts) else
          data.frame(text = "", bold = FALSE, italic = FALSE,
                     superscript = FALSE, subscript = FALSE,
                     stringsAsFactors = FALSE)
        rowruns[[as.character(col)]] <- cell_df
        col <- col + span
      }
      rich[[as.character(ri)]] <- rowruns
    }
    rich
  }, error = function(e) NULL)
}

read_docx_table <- function(path, caption = NULL) {
  doc  <- read_docx(path)
  ct   <- docx_summary(doc)
  cells <- ct[ct$content_type == "table cell", ]
  if (nrow(cells) == 0) return(NULL)

  tbl_id <- unique(cells$doc_index)[1]
  cells  <- cells[cells$doc_index == tbl_id, ]
  n_row  <- max(cells$row_id)
  n_col  <- max(cells$cell_id)

  # A footer/footnote row is a single cell spanning the full table width.
  is_footer_row <- function(row_cells, nc) {
    row_cells <- row_cells[order(row_cells$cell_id), ]
    first_cell <- row_cells[1, ]
    if (is.na(first_cell$col_span) || first_cell$col_span < nc) return(FALSE)
    if (nrow(row_cells) == 1) return(TRUE)
    trailing <- row_cells[-1, , drop = FALSE]
    all((is.na(trailing$text) | trailing$text == "") &
        (is.na(trailing$col_span) | trailing$col_span == 0))
  }

  footer_rows <- integer(0); footer_text <- character(0)
  for (r in seq_len(n_row)) {
    row_cells <- cells[cells$row_id == r, ]
    if (is_footer_row(row_cells, n_col)) {
      footer_rows <- c(footer_rows, r)
      txt <- row_cells$text[1]
      if (!is.na(txt) && nzchar(txt)) footer_text <- c(footer_text, txt)
    }
  }

  hdr_rows <- sort(unique(cells$row_id[cells$is_header == TRUE]))
  if (length(hdr_rows) == 0) hdr_rows <- 1L
  body_row_ids <- setdiff(seq_len(n_row), c(hdr_rows, footer_rows))

  # Use the LAST header row for column labels. tbl_merge() produces a two-row
  # header (spanner row then column-label row); using the last row keeps the
  # real column labels (Race/ethnicity, Sex, Age, Language) intact.
  last_hdr <- max(hdr_rows)
  col_label_cells <- cells[cells$row_id == last_hdr, ]
  hdr <- rep("", n_col)
  for (i in seq_len(nrow(col_label_cells))) {
    txt <- col_label_cells$text[i]
    if (!is.na(txt) && nzchar(txt)) {
      # docx_summary() strips <w:br/> and the leading whitespace of the next
      # run, collapsing "Level\n N = 682" -> "LevelN = 682"; restore the space.
      txt <- gsub("([^[:space:]])([nN] = [0-9,]+)", "\\1 \\2", txt)
      hdr[col_label_cells$cell_id[i]] <- txt
    }
  }

  # Reconstruct the spanner row when the header has multiple rows.
  spanner_info <- NULL
  if (length(hdr_rows) > 1) {
    span_rid   <- hdr_rows[length(hdr_rows) - 1]
    span_cells <- cells[cells$row_id == span_rid, ]
    span_cells <- span_cells[!is.na(span_cells$col_span) & span_cells$col_span >= 1L, ]
    span_cells <- span_cells[order(span_cells$cell_id), ]
    if (nrow(span_cells) > 0 && sum(span_cells$col_span) == n_col) {
      spanner_info <- list(
        values    = ifelse(is.na(span_cells$text), "", span_cells$text),
        colwidths = as.integer(span_cells$col_span)
      )
    }
  }

  if (length(body_row_ids) == 0) return(NULL)
  mat <- matrix("", nrow = length(body_row_ids), ncol = n_col)
  for (i in seq_along(body_row_ids)) {
    row_cells <- cells[cells$row_id == body_row_ids[i], ]
    for (j in seq_len(nrow(row_cells))) {
      txt <- row_cells$text[j]
      if (!is.na(txt)) mat[i, row_cells$cell_id[j]] <- txt
    }
  }

  df <- as.data.frame(mat, stringsAsFactors = FALSE)
  make_unique <- function(x) {
    x[is.na(x) | x == ""] <- "col"
    ave(x, x, FUN = function(z) if (length(z) == 1) z else paste0(z, "_", seq_along(z)))
  }
  display_hdr <- hdr
  names(df)   <- make_unique(hdr)

  ft <- flextable(df) |>
    set_header_labels(values = setNames(display_hdr, names(df)))

  if (!is.null(spanner_info)) {
    ft <- ft |>
      add_header_row(values = spanner_info$values, colwidths = spanner_info$colwidths,
                     top = TRUE)
  }

  ft <- ft |>
    theme_booktabs() |>
    fontsize(size = 9, part = "body") |>
    fontsize(size = 10, part = "header") |>
    font(fontname = "Times New Roman", part = "all") |>
    bold(part = "header") |>
    align(align = "center", part = "header") |>
    align(align = "left", j = 1, part = "all") |>
    valign(valign = "top", part = "all") |>
    padding(padding = 3, part = "all") |>
    set_table_properties(width = 1, layout = "autofit")

  if (ncol(df) > 1) ft <- ft |> align(align = "center", j = 2:ncol(df), part = "all")

  # Re-apply within-cell run formatting (bold / italic / super- & subscript) that
  # docx_summary() flattened. Applied only where the recovered run text matches
  # the text-only cell value, so a cell can never be mis-placed or corrupted; any
  # mismatch (or a missing xml2) just leaves that cell as plain text.
  rich <- read_docx_cell_runs(path, table_index = 1)
  if (!is.null(rich)) {
    ft <- tryCatch({
      for (bi in seq_along(body_row_ids)) {
        cellmap <- rich[[as.character(body_row_ids[bi])]]
        if (is.null(cellmap)) next
        for (cc in names(cellmap)) {
          j <- suppressWarnings(as.integer(cc))
          if (is.na(j) || j < 1L || j > n_col) next
          runs <- cellmap[[cc]]
          runs <- runs[!is.na(runs$text) & nzchar(runs$text), , drop = FALSE]
          if (nrow(runs) == 0) next
          # Safety guard: only rewrite the cell if the concatenated run text is
          # identical to the text-only value flextable already holds.
          if (trimws(paste0(runs$text, collapse = "")) != trimws(mat[bi, j])) next
          if (!any(runs$bold | runs$italic | runs$superscript | runs$subscript)) next
          chunks <- lapply(seq_len(nrow(runs)), function(k) {
            as_chunk(runs$text[k], props = fp_text_default(
              bold   = runs$bold[k],
              italic = runs$italic[k],
              vertical.align = if (runs$superscript[k]) "superscript"
                               else if (runs$subscript[k]) "subscript" else "baseline",
              font.family = "Times New Roman", font.size = 9))
          })
          ft <- flextable::compose(ft, i = bi, j = j, part = "body",
                                   value = do.call(as_paragraph, chunks))
        }
      }
      ft
    }, error = function(e) ft)
  }

  if (!is.null(caption)) {
    ft <- ft |> set_caption(
      caption = as_paragraph(
        as_chunk(caption, props = fp_text_default(bold = TRUE, font.family = "Times New Roman"))
      ),
      word_stylename = "Table Caption"
    )
  }
  if (length(footer_text) > 0) {
    ft <- ft |>
      add_footer_lines(values = footer_text) |>
      merge_h(part = "footer") |>
      fontsize(size = 8, part = "footer") |>
      italic(part = "footer") |>
      align(align = "left", part = "footer")
  }
  ft
}
