# Standard CLI reports retain a Candidate identity index and only project the
# public Native columns for the current output page.
report_native_view_allowed <- function(project, snapshot) {
  core <- snapshot$neoantigen_results
  candidates <- if (inherits(core, "neo_peptide_store")) core$index$counts[["candidates"]] else length(core)
  if (!inherits(snapshot$peptide_origins, "neo_peptide_store") ||
      max(candidates, runtime_origin_count(snapshot$peptide_origins)) < 10000L ||
      !runtime_indexed_origins_allowed(project) || length(long_read_inputs(project))) return(FALSE)
  fields <- runtime_contract(snapshot)$tables$neoantigen_results$fields
  !any(vapply(fields, `[[`, "", "name") %in% c("policy_version", "rank_status",
    "rank_within_sample_class", "primary_prediction_status", "priority_origin_id"))
}

report_candidate_summary <- function(snapshot, source) {
  core <- snapshot$neoantigen_results
  project <- function(rows) data.frame(candidate_id = vapply(rows, `[[`, "", "candidate_id"),
    hla_class = vapply(rows, `[[`, "", "hla_class"))
  if (inherits(core, "neo_peptide_store")) {
    size <- core$index$counts[["candidates"]]
    table <- data.frame(candidate_id = character(size), hla_class = character(size))
    position <- 0L
    peptide_candidate_pages(core)(function(rows) {
      at <- position + seq_along(rows)
      page <- project(rows)
      table$candidate_id[at] <<- page$candidate_id
      table$hla_class[at] <<- page$hla_class
      position <<- position + length(rows)
    })
  } else table <- project(core)
  extra <- project(source$candidates)
  result <- rbind(table, extra[!extra$candidate_id %in% table$candidate_id, , drop = FALSE])
  rownames(result) <- NULL
  result
}

report_native_view <- function(project, snapshot, source, raw, runs) {
  core <- snapshot$neoantigen_results
  indexed <- inherits(core, "neo_peptide_store")
  extra <- source_candidates_with_prediction(project, source, runs)
  ids <- function(rows) vapply(rows, `[[`, "", "candidate_id")
  core_index <- if (!indexed) external_group_index(ids(core))
  extra_index <- external_group_index(ids(extra))
  contract <- runtime_contract(snapshot)
  evidence <- if (!is.null(raw)) input_display_reader(raw)
  ready <- FALSE
  on.exit(if (!ready && !is.null(evidence)) evidence$close())
  # One-row batches with no Core Candidate still need the same VAF column
  # as the full public table when some other Candidate has Core evidence.
  display <- !is.null(evidence) && (if (indexed) core$index$counts[["candidates"]] else length(core)) > 0L
  positions <- function(index, ids)
    unlist(lapply(ids, function(id) external_index_get(index, id)), use.names = FALSE)
  fetch <- function(keys) {
    rows <- if (indexed) runtime_candidate_select(core, keys) else core[positions(core_index, keys)]
    if (display && length(rows))
      rows <- with_peptide_store(snapshot$peptide_origins, function(db)
        input_display_indexed_batches(rows,
          function(ids) runtime_origin_lookup(db, ids, c("origin_id", "source_event_ids")), evidence$get))
    frame <- results_core_frame(rows, contract, display)
    if (!is.null(source))
      frame <- source_results_merge(frame, source, extra[positions(extra_index, keys)])
    if (anyDuplicated(frame$candidate_id) || !setequal(keys, frame$candidate_id))
      stop("Native report Candidate inventory mismatch")
    report_rows(frame[match(keys, frame$candidate_id), , drop = FALSE])
  }
  display_batch <- function(rows, get_origin) {
    if (is.null(evidence)) return(rows)
    ids <- unique(unlist(lapply(rows, `[[`, "origin_ids"), use.names = FALSE))
    input_display_candidates(rows, get_origin(ids), evidence$get)
  }
  ready <- TRUE
  structure(list(fetch = fetch, display = display_batch,
    close = function() if (!is.null(evidence)) evidence$close(),
    summary = function() report_candidate_summary(snapshot, source)), class = "neo_report_native_view")
}
