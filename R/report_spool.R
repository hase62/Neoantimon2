# Keep column kinds and sort keys after the projection pass. A one-way
# producer spools records to disk; resident input can replay rows by ordinal.
report_spool_rows <- function(produce, required, path, format, replay = NULL,
                              batch_size = NULL) {
  spool <- if (is.null(replay)) tempfile(".report-rows-", tmpdir = dirname(path))
  writer <- if (!is.null(spool)) file(spool, "wb")
  reader <- NULL
  on.exit({
    if (!is.null(writer)) close(writer)
    if (!is.null(reader)) close(reader)
    if (!is.null(spool)) unlink(spool)
  }, add = TRUE)
  keys <- report_sort_fields(c("sample_id", "event_domain", "event_id", "scope_id",
    "peptide_sequence", "candidate_id", "origin_id", "analysis_id", "prediction_record_id"))
  kinds <- list()
  fields <- required
  offsets <- list()
  sort_parts <- list()
  batch <- vector("list", if (is.null(batch_size)) 512L else batch_size)
  used <- 0L
  row_count <- 0L
  started <- proc.time()

  flush_rows <- function() {
    if (!used) return(invisible(NULL))
    rows <- batch[seq_len(used)]
    present <- external_fields(rows, character())
    fields <<- union(fields, present)
    for (field in present) {
      values <- lapply(rows, `[[`, field)
      if (all(vapply(values, is.null, TRUE))) next
      kind <- report_column_kind(values, field)
      old <- kinds[[field]]
      kinds[[field]] <<- if (is.null(old) || identical(old, kind)) kind else
        if (any(c(old, kind) %in% c("list", "raw"))) "list" else "character"
    }
    part <- length(sort_parts) + 1L
    if (!is.null(writer)) offsets[[part]] <<- vapply(rows, function(row) {
      pos <- seek(writer, where = NA_real_, rw = "write")
      serialize(row, writer, version = 3L)
      pos
    }, 0)
    row_count <<- row_count + used
    sort_parts[[part]] <<- lapply(keys, function(field) {
      values <- lapply(rows, `[[`, field)
      kind <- report_column_kind(values, field)
      if (kind %in% c("list", "raw")) rep(NA_character_, used) else
        as.character(report_column(values, kind))
    })
    run_progress(getOption("Neoantimon2.report_progress"), "report_projection_spool",
      "UPDATE", started, list(table = basename(path), part = part, rows = used,
        scratch_bytes = if (!is.null(writer)) seek(writer, where = NA_real_, rw = "write")))
    used <<- 0L
    invisible(NULL)
  }

  produce(function(row) {
    used <<- used + 1L
    batch[[used]] <<- row
    if (used == length(batch)) flush_rows()
    invisible(NULL)
  })
  flush_rows()
  if (!is.null(writer)) {
    close(writer)
    writer <- NULL
    reader <- file(spool, "rb")
    offsets <- unlist(offsets, use.names = FALSE)
  }
  fields <- sort(fields, method = "radix")
  column_kinds <- stats::setNames(vapply(fields, function(field) {
    if (is.null(kinds[[field]])) "character" else kinds[[field]]
  }, ""), fields)
  sort_by <- report_sort_fields(fields)
  order <- seq_len(row_count)
  if (length(order) && length(sort_by) &&
      !any(column_kinds[sort_by] %in% c("list", "raw"))) {
    sort_columns <- lapply(match(sort_by, keys), function(i)
      unlist(lapply(sort_parts, `[[`, i), use.names = FALSE))
    order <- do.call(base::order, c(sort_columns, list(method = "radix", na.last = TRUE)))
  }
  rm(sort_parts)
  report_write_batches(row_count, column_kinds, function(indices) {
    rows <- if (!is.null(replay)) replay(order[indices]) else
      lapply(order[indices], function(i) {
        seek(reader, offsets[[i]], origin = "start", rw = "read")
        unserialize(reader)
      })
    stats::setNames(lapply(fields, function(field)
      report_column(lapply(rows, `[[`, field), column_kinds[[field]])), fields)
  }, path, format, batch_size = batch_size)
}
