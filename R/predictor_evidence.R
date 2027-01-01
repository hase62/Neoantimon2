# Internal versioned sidecar contract. Frozen T002 snapshot tables are not
# broadened or repurposed for multi-provider raw prediction rows.
predictor_validation_membership <- function(ids, disk = FALSE) {
  if (!disk) {
    keys <- unlist(ids, use.names = FALSE)
    member <- external_value_index(keys, as.list(rep(TRUE, length(keys))))
    return(list(prepare = function(rows) invisible(NULL),
      has = function(id) length(id) == 1L && !is.na(id) && nzchar(id) && !is.null(member[[id]]),
      close = function() invisible(NULL)))
  }
  path <- tempfile("prediction-members-", fileext = ".sqlite")
  db <- predictor_store_db(path, write = TRUE)
  ready <- FALSE
  close <- function() {
    if (DBI::dbIsValid(db)) DBI::dbDisconnect(db)
    unlink(c(path, paste0(path, "-journal")))
    invisible(NULL)
  }
  on.exit(if (!ready) close())
  DBI::dbExecute(db, "PRAGMA synchronous=OFF")
  DBI::dbExecute(db, "CREATE TABLE members (id TEXT PRIMARY KEY) WITHOUT ROWID")
  DBI::dbWithTransaction(db, {
    statement <- DBI::dbSendStatement(db, "INSERT OR IGNORE INTO members (id) VALUES (?)")
    tryCatch({
      if (length(ids)) for (first in seq.int(1L, length(ids), by = 4096L)) {
        keys <- unlist(ids[seq.int(first, min(first + 4095L, length(ids)))], use.names = FALSE)
        if (!length(keys)) next
        if (!is.character(keys) || anyNA(keys) || any(!nzchar(keys)))
          stop("Invalid prediction candidate identity")
        DBI::dbBind(statement, list(keys))
      }
    }, finally = DBI::dbClearResult(statement))
  })
  member <- new.env(hash = TRUE, parent = emptyenv())
  prepare <- function(rows) {
    keys <- unique(vapply(rows, function(row) {
      id <- row$candidate_id
      if (is.character(id) && length(id) == 1L && !is.na(id) && nzchar(id)) id else ""
    }, ""))
    keys <- keys[nzchar(keys)]
    found <- character()
    if (length(keys)) for (first in seq.int(1L, length(keys), by = 256L)) {
      slice <- keys[seq.int(first, min(first + 255L, length(keys)))]
      marks <- paste(rep("?", length(slice)), collapse = ",")
      page <- DBI::dbGetQuery(db, paste0("SELECT id FROM members WHERE id IN (", marks, ")"),
        params = as.list(slice))
      found <- c(found, page$id)
    }
    member <<- external_value_index(found, as.list(rep(TRUE, length(found))))
    invisible(NULL)
  }
  ready <- TRUE
  list(prepare = prepare,
    has = function(id) length(id) == 1L && !is.na(id) && nzchar(id) && !is.null(member[[id]]),
    close = close)
}

predictor_validate_result <- function(result) {
  scalar_text(result$run_id,"prediction run_id")
  scalar_text(result$provider,"prediction provider")
  scalar_text(result$task,"prediction task")
  if (!identical(result$evidence_schema_version,predictor_evidence_schema_version()))
    stop("Unsupported prediction evidence schema version")
  if (!identical(result$adapter_version,predictor_adapter_version()))
    stop("Unsupported prediction adapter version")
  fields <- c("evidence", "core_evidence", "statuses")
  present <- if (inherits(result, "neo_prediction_store")) all(fields %in% names(result$store$counts))
    else all(vapply(result[fields], is.list, TRUE))
  if (!present || !is.list(result$raw_artifacts))
    stop("Prediction result arrays required")
  if (inherits(result, "neo_prediction_store") &&
      identical(result$store$version, "neo_prediction_sqlite_v2")) {
    link_db <- predictor_store_db(result$store$path)
    on.exit(DBI::dbDisconnect(link_db), add = TRUE)
    predictor_link_validate(link_db, result$store$link_sets, result$store$links)
  }
  membership <- predictor_validation_membership(result$candidate_ids,
    disk = inherits(result, "neo_prediction_store") && length(result$candidate_ids) > 100000L)
  on.exit(membership$close(), add = TRUE)
  has_candidate <- membership$has
  required <- c("run_id","analysis_context","sample_id","peptide_id","candidate_id",
    "presenter","external_allele","task","predictor","predictor_version",
    "model_version","model_version_status","metric","raw_score","percentile_rank",
    "score_direction","unit","status","message","raw_output_ref","raw_row_index",
    "predictor_column","adapter_version","evidence_schema_version")
  tasks <- peptide_prediction_tasks()
  prediction_visit(result, "evidence", function(rows) {
    membership$prepare(rows)
    for (row in rows) {
      if (!all(required %in% names(row))) stop("Incomplete prediction evidence row")
      if (!has_candidate(row$candidate_id) || !identical(row$run_id,result$run_id) ||
          !identical(row$predictor,result$provider) || row$status!="evaluated")
        stop("Prediction evidence identity mismatch")
      if (!is.numeric(row$raw_score) || length(row$raw_score)!=1L ||
          !is.finite(row$raw_score)) stop("Prediction score must be finite")
      if (!row$score_direction %in% c("lower_is_better","higher_is_better"))
        stop("Prediction score direction required")
      if (!row$task %in% tasks) stop("Unknown prediction task")
      if (!is.null(row$percentile_rank) && (!is.numeric(row$percentile_rank) ||
          row$percentile_rank<0 || row$percentile_rank>100)) stop("Invalid prediction percentile")
      scalar_text(row$raw_output_ref,"raw output reference")
      if (!is.integer(row$raw_row_index) || row$raw_row_index<1L)
        stop("Invalid raw output row index")
      if (!identical(row$adapter_version,result$adapter_version) ||
          !identical(row$evidence_schema_version,result$evidence_schema_version))
        stop("Prediction row version mismatch")
    }
  }, resolve_links = FALSE)
  prediction_visit(result, "core_evidence", function(rows) {
    membership$prepare(rows)
    for (core in rows) {
      if (!has_candidate(core$candidate_id) || !identical(core$run_id,result$run_id))
        stop("Core evidence identity mismatch")
      if (!core$status %in% c("evaluated","unresolved_mapping"))
        stop("Invalid core evidence status")
      if (!core$core_mapping_status %in% c("mapped","unresolved") ||
          !core$epitope_key_status %in% c("derived","deferred_orientation","unavailable") ||
          !core$binding_orientation %in% c("forward","reverse","unknown"))
        stop("Invalid core mapping or identity status")
      if (core$core_mapping_status=="mapped") {
        if (core$status!="evaluated" || is.null(core$binding_core_start) ||
            !is.integer(core$binding_core_start) || core$binding_core_start<1L ||
            core$binding_orientation=="unknown") stop("Mapped core coordinate required")
        if (core$binding_orientation=="forward" &&
            (core$epitope_key_status!="derived" || is.null(core$epitope_key)))
          stop("Forward core identity required")
        if (core$binding_orientation=="reverse" &&
            (core$epitope_key_status!="deferred_orientation" || !is.null(core$epitope_key)))
          stop("Reverse core identity must be deferred")
      } else if (core$status!="unresolved_mapping" ||
          !is.null(core$binding_core_start) || !is.null(core$epitope_key) ||
          core$epitope_key_status!="unavailable")
        stop("Unresolved core cannot have coordinate or epitope key")
      scalar_text(core$raw_output_ref,"core raw output reference")
    }
  })
  prediction_visit(result, "statuses", function(rows) {
    membership$prepare(rows)
    for (status in rows) {
      if (!status$status %in% c("unsupported","unavailable","failed"))
        stop("Invalid prediction status")
      scalar_text(status$reason,"prediction status reason")
      if (!is.null(status$candidate_id) && !has_candidate(status$candidate_id))
        stop("Status candidate identity mismatch")
    }
  })
  if (inherits(result, "neo_prediction_store")) prediction_visit(result, "snv_pairs", function(rows) {
    membership$prepare(rows)
    for (row in rows) if (!has_candidate(row$candidate_id) ||
        !identical(row$prediction_run_id, result$run_id) ||
        !row$status %in% c("SUCCESS", "PARTIAL_SUCCESS", "UNSUPPORTED", "FAILED", "NOT_EVALUABLE"))
      stop("Invalid prediction WT pair identity or status")
  })
  invisible(TRUE)
}
