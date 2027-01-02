#!/usr/bin/env Rscript
# Component stress test of the production projection finalizer. Replays a
# marked synthetic grouping fixture into a private temporary SQLite table;
# does not run Peptide generation or a WGS workflow. No patient data.
# Usage: INPUT.sqlite EMPTY_OUTPUT_DIR [MAX_ROWS [OUTLIER_PADDING_BYTES]]
# The optional outlier changes only the temporary synthetic copy, never input.
args <- commandArgs(TRUE)
if (!length(args) %in% 2:4) stop("Expected INPUT.sqlite EMPTY_OUTPUT_DIR [MAX_ROWS [OUTLIER_PADDING_BYTES]]")
library(Neoantimon2)
ns <- asNamespace("Neoantimon2")
input <- normalizePath(args[[1L]], mustWork = TRUE)
root <- normalizePath(args[[2L]], mustWork = TRUE)
if (length(list.files(root, all.files = TRUE, no.. = TRUE))) stop("Output directory must be empty")
limit <- if (length(args) >= 3L) suppressWarnings(as.numeric(args[[3L]])) else Inf
if (length(limit) != 1L || is.na(limit) || limit < 1 || limit != floor(limit)) stop("Invalid row limit")
outlier_padding <- if (length(args) == 4L) suppressWarnings(as.numeric(args[[4L]])) else 0
if (length(outlier_padding) != 1L || !is.finite(outlier_padding) || outlier_padding < 0 ||
    outlier_padding != floor(outlier_padding) || outlier_padding > .Machine$integer.max)
  stop("Invalid synthetic outlier size")
dir.create(file.path(root, "intermediate"))
project <- list(path = root)
db <- DBI::dbConnect(RSQLite::SQLite(), file.path(root, "scratch.sqlite"))
on.exit(DBI::dbDisconnect(db), add = TRUE)
DBI::dbGetQuery(db, "PRAGMA journal_mode=MEMORY")
DBI::dbExecute(db, "PRAGMA temp_store=FILE")
DBI::dbExecute(db, "PRAGMA cache_size=-32768")
DBI::dbExecute(db, "PRAGMA temp.cache_size=-32768")
# URI mode=ro prevents modifying the input, including on an accidental write.
uri <- paste0("file:", utils::URLencode(input, reserved = FALSE), "?mode=ro")
DBI::dbExecute(db, "ATTACH DATABASE ? AS source", params = list(uri))
if (DBI::dbGetQuery(db, "PRAGMA source.application_id")[[1L]][[1L]] != 1313165129)
  stop("Synthetic fixture marker required")
DBI::dbExecute(db, paste("CREATE TEMP TABLE grouping_pending",
  "(id TEXT NOT NULL, grp TEXT NOT NULL, seq TEXT, projection BLOB NOT NULL,",
  "payload_bytes INTEGER NOT NULL CHECK(payload_bytes >= 0))"))
cursor <- NULL
copied <- max_projection <- max_keys <- 0
started <- proc.time()
repeat {
  page <- DBI::dbGetQuery(db, paste("SELECT grp,id,length(projection) AS n FROM source.grouping_projection",
    if (length(cursor)) "WHERE (grp,id)>(?,?)" else "", "ORDER BY grp,id LIMIT ?"),
    params = c(cursor, list(as.integer(min(4096, limit - copied)))))
  if (!nrow(page)) break
  upper <- list(page$grp[[nrow(page)]], page$id[[nrow(page)]])
  inserted <- ns$peptide_store_transaction(db, DBI::dbExecute(db, paste(
    "INSERT INTO grouping_pending SELECT id,grp,seq,projection,",
    "length(projection) + coalesce(length(CAST(seq AS BLOB)),0) FROM source.grouping_projection WHERE",
    if (length(cursor)) "(grp,id)>(?,?) AND" else "", "(grp,id)<=(?,?) ORDER BY grp,id"),
    params = c(cursor, upper)))
  if (inserted != nrow(page)) stop("Synthetic source inventory mismatch")
  max_projection <- max(max_projection, page$n)
  max_keys <- max(max_keys, nchar(page$grp, type = "bytes") + nchar(page$id, type = "bytes"))
  copied <- copied + inserted
  cursor <- upper
  if (copied %% 131072 == 0) {
    cat("setup_records", copied, "elapsed", (proc.time() - started)[["elapsed"]], "\n")
    flush(stdout())
  }
  if (copied >= limit) break
}
if (!copied) stop("Empty synthetic projection fixture")
outlier <- NULL
if (outlier_padding > 0) {
  row <- DBI::dbGetQuery(db, paste("SELECT rowid,id,grp,seq,projection",
    "FROM grouping_pending ORDER BY rowid LIMIT 1"))
  value <- unserialize(row$projection[[1L]])
  value$phase_conditions <- c(value$phase_conditions,
    list(list(synthetic_padding = strrep("A", as.integer(outlier_padding)))))
  blob <- serialize(value, NULL)
  seq_bytes <- if (is.na(row$seq[[1L]])) 0 else nchar(row$seq[[1L]], type = "bytes")
  DBI::dbExecute(db, "UPDATE grouping_pending SET projection=?,payload_bytes=? WHERE rowid=?",
    params = list(list(blob), length(blob) + seq_bytes, row$rowid[[1L]]))
  max_projection <- max(max_projection, length(blob))
  outlier <- list(id = row$id[[1L]], grp = row$grp[[1L]], blob = blob)
  cat("synthetic_outlier_payload_bytes", length(blob), "\n")
}
Sys.setenv(NEO_WORKFLOW_PROGRESS = "1")
result <- ns$peptide_finalize_grouping_projection(db, project, 8 * 1024^2, max_projection, max_keys)
if (result$projection_records != copied) stop("Finalized projection inventory mismatch")
if (!is.null(outlier) && length(outlier$blob) > 8 * 1024^2 && result$projection_oversized_records < 1)
  stop("Oversized synthetic record was not recorded")
bad_sql <- paste("SELECT count(*) AS n FROM grouping_projection p",
  "LEFT JOIN source.grouping_projection s ON s.grp=p.grp AND s.id=p.id",
  "WHERE (s.id IS NULL OR p.seq IS NOT s.seq OR p.projection IS NOT s.projection)",
  if (!is.null(outlier)) "AND NOT (p.grp=? AND p.id=?)" else "")
bad <- if (is.null(outlier)) DBI::dbGetQuery(db, bad_sql)$n[[1L]] else
  DBI::dbGetQuery(db, bad_sql, params = list(outlier$grp, outlier$id))$n[[1L]]
if (bad != 0) stop("Projection content mismatch")
if (!is.null(outlier)) {
  row <- DBI::dbGetQuery(db, "SELECT projection FROM grouping_projection WHERE grp=? AND id=?",
    params = list(outlier$grp, outlier$id))
  if (nrow(row) != 1L || !identical(row$projection[[1L]], outlier$blob))
    stop("Synthetic outlier content mismatch")
}
cat("projection_finalize_records", copied, "batches", result$projection_batches,
  "batch_records", result$projection_batch_records, "max_projection_bytes", max_projection,
  "max_key_bytes", max_keys, "oversized_records", result$projection_oversized_records,
  "comparison", "MATCH", "\n")
