# A comparison query uses the existing predictor adapter. Its ID is never
# materialized as a biological candidate.
predictor_comparison_query <- function(candidate, sequence, id, origins) {
  candidate <- candidate[c("analysis_context", "sample_id", "mhc_key", "hla_class",
    "species", "hla_allele", "hla_alpha", "hla_beta")]
  candidate$candidate_id <- id
  candidate$sample_peptide_id <- id
  candidate$ligand_sequence <- sequence
  candidate$origin_ids <- as.list(origins)
  candidate
}

predictor_somatic_snv_ids <- function(events) {
  snvs <- vapply(events, function(e) identical(e$event_role, "somatic") &&
    identical(e$event_type, "SNV"), TRUE)
  vapply(events[snvs], `[[`, "", "event_id")
}

snv_pair_plan <- function(candidates, origins, events, task, spool = NULL, tick = NULL,
                          stream_queries = FALSE, candidate_links = NULL) {
  if (stream_queries && is.null(spool)) stop("Indexed WT queries require a comparison spool")
  if (!is.null(candidate_links) && !is.function(candidate_links))
    stop("Candidate link visitor must be a function")
  class <- if (startsWith(task, "mhc2_")) "II" else "I"
  by_origin <- if (!is.function(origins)) external_value_index(vapply(origins, `[[`, "", "origin_id"), origins)
  snv_ids <- if (is.character(events)) events else predictor_somatic_snv_ids(events)
  is_snv <- external_value_index(snv_ids, rep(list(TRUE), length(snv_ids)))
  query_templates <- new.env(hash = TRUE, parent = emptyenv())
  query_order <- list()
  pairs <- list()
  emitted <- 0
  if (!is.null(spool)) {
    writer <- snv_plan_writer(spool, wgs_memory_budget(), stream_queries)
    on.exit(writer$close())
    put <- writer$put
  } else put <- function(pair) pairs[[length(pairs) + 1L]] <<- pair
  append_pair <- function(candidate, oid, origin) {
    ids <- unlist(origin$phase_causal_event_ids)
    if (!length(ids)) ids <- unlist(origin$source_event_ids)
    if (!length(ids)) return(invisible(NULL))
    snvs <- ids[vapply(ids, function(id) isTRUE(is_snv[[id]]), TRUE)]
    if (!length(snvs)) return(invisible(NULL))
    wt <- origin$wt_peptide_sequence
    mutant <- candidate$ligand_sequence
    no_call <- isTRUE(origin$wt_comparison_status %in% c("GERMLINE_CALLABILITY_GAP", "GERMLINE_ALLELE_UNRESOLVED"))
    reason <- if (no_call) origin$wt_comparison_status else
      if (length(ids) != 1L) "COMPOUND_SOMATIC_ORIGIN" else
      if (!isTRUE(peptide_phase_resolved(origin$peptide_phase_status)))
        "PEPTIDE_PHASE_UNRESOLVED" else
      if (is.null(wt) || nchar(wt) != nchar(mutant) || identical(wt, mutant))
        "NO_DISTINCT_EQUAL_LENGTH_WT" else NULL
    query_id <- NULL
    if (is.null(reason)) {
      query_id <- paste0("snv-wt:", infra_hash(list(context = candidate$analysis_context,
        sample = candidate$sample_id, sequence = wt, hla = candidate$mhc_key)))
      if (stream_queries) {
        writer$add_query(query_id, predictor_comparison_query(candidate, wt, query_id, character()))
      } else if (is.null(query_templates[[query_id]])) {
        query_templates[[query_id]] <- predictor_comparison_query(candidate, wt, query_id, character())
        if (!is.null(spool)) query_order[[length(query_order) + 1L]] <<- query_id
      }
    }
    put(list(candidate_id = candidate$candidate_id,
      origin_id = oid, sample_id = candidate$sample_id, mhc_key = candidate$mhc_key,
      somatic_event_ids = as.list(ids), mutant_sequence = mutant,
      wild_type_sequence = wt, wild_type_query_id = query_id,
      wild_type_basis = if (no_call) NULL else if (length(origin$germline_context_ids))
        "PATIENT_NORMAL_RECONSTRUCTION" else "REFERENCE_BASED_NORMAL",
      wild_type_source = origin$normal_sequence_ref,
      germline_context_ids = origin$germline_context_ids,
      wild_type_mapping = origin$wt_comparison_status, reason = reason))
    emitted <<- emitted + 1
    if (!is.null(tick) && emitted %% 128L == 0L) tick(emitted, list(pairs = emitted))
  }
  predictor_visit_candidate_input(candidates, function(rows) {
    rows <- Filter(function(c) c$hla_class == class, rows)
    if (is.null(candidate_links) && any(vapply(rows, function(c)
        isTRUE(attr(c, "neo_linked_origins")), TRUE)))
      stop("Linked Candidate requires an Origin link visitor")
    if (!is.null(candidate_links)) {
      for (candidate in rows) {
        if (!isTRUE(attr(candidate, "neo_linked_origins"))) {
          ids <- candidate$origin_ids
          if (length(ids)) for (first in seq.int(1L, length(ids), by = 256L)) {
            part <- unlist(ids[seq.int(first, min(first + 255L, length(ids)))], use.names = FALSE)
            found <- if (is.function(origins)) origins(part) else by_origin
            for (oid in part) append_pair(candidate, oid, found[[oid]])
          }
          next
        }
        expected <- predictor_candidate_link_count(candidate)
        if (!is.numeric(expected) || length(expected) != 1L || !is.finite(expected) ||
            expected < 0 || expected != floor(expected) || length(candidate$origin_ids))
          stop("Invalid linked Candidate inventory")
        seen <- 0
        previous <- NULL
        candidate_links(candidate, function(ids) {
          if (!is.character(ids) || anyNA(ids) || any(!nzchar(ids)) || length(ids) > 256L ||
              anyDuplicated(ids) || !identical(ids, sort(ids, method = "radix")))
            stop("Invalid Candidate/Origin link page")
          if (!length(ids)) return(invisible(NULL))
          boundary <- c(previous, ids[[1L]])
          if (anyDuplicated(boundary) || !identical(boundary, sort(boundary, method = "radix")))
            stop("Candidate/Origin link pages are not strictly ordered")
          found <- if (is.function(origins)) origins(ids) else by_origin
          for (oid in ids) {
            origin <- found[[oid]]
            if (is.null(origin) || !identical(origin$origin_id, oid)) stop("Candidate Origin is missing or mismatched")
            append_pair(candidate, oid, origin)
          }
          seen <<- seen + length(ids)
          previous <<- ids[[length(ids)]]
        })
        if (seen != expected) stop("Candidate/Origin link count mismatch")
      }
    } else if (is.function(origins)) {
      for (start in seq_len(ceiling(length(rows) / 64L))) {
        first <- (start - 1L) * 64L + 1L
        page <- rows[seq.int(first, min(first + 63L, length(rows)))]
        ids <- lapply(page, `[[`, "origin_ids")
        small <- sum(lengths(ids)) <= 256L
        if (small) found <- origins(unique(unlist(ids, use.names = FALSE)))
        for (i in seq_along(page)) {
          if (small) {
            for (oid in ids[[i]]) append_pair(page[[i]], oid, found[[oid]])
          } else if (length(ids[[i]])) {
            for (j in seq.int(1L, length(ids[[i]]), by = 256L)) {
              part <- unlist(ids[[i]][seq.int(j, min(j + 255L, length(ids[[i]])))], use.names = FALSE)
              found <- origins(part)
              for (oid in part) append_pair(page[[i]], oid, found[[oid]])
            }
          }
        }
      }
    } else for (candidate in rows)
      for (oid in unlist(candidate$origin_ids, use.names = FALSE))
        append_pair(candidate, oid, by_origin[[oid]])
  })
  if (!is.null(spool)) {
    # WT query templates are private to the adapter. Their Origin link is
    # recorded on every pair, not repeated on the temporary score rows used
    # to compare the pair. Those score rows are never published.
    saved <- writer$finish()
    queries <- if (stream_queries) snv_plan_query_input(saved) else
      lapply(query_order, function(id) query_templates[[id]])
    return(list(pairs = saved, queries = queries))
  }
  valid <- Filter(function(pair) !is.null(pair$wild_type_query_id), pairs)
  query_ids <- vapply(valid, `[[`, "", "wild_type_query_id")
  groups <- split(vapply(valid, `[[`, "", "origin_id"), factor(query_ids, levels = unique(query_ids)))
  queries <- lapply(names(groups), function(id) {
    query <- query_templates[[id]]
    query$origin_ids <- as.list(sort(unique(groups[[id]]), method = "radix"))
    query
  })
  list(pairs = pairs, queries = queries)
}

snv_pair_evidence <- function(pairs, result, get = NULL, put = NULL) {
  if (is.null(get)) {
    if (inherits(pairs, "neo_snv_plan_spool")) {
      query_ids <- new.env(hash = TRUE, parent = emptyenv())
      snv_plan_visit(pairs, function(pair) if (is.null(pair$reason)) {
        query_ids[[pair$candidate_id]] <- TRUE
        query_ids[[pair$wild_type_query_id]] <- TRUE
      })
      requested <- ls(query_ids, all.names = TRUE, sorted = FALSE)
    } else {
      comparable <- which(vapply(pairs, function(p) is.null(p$reason), TRUE))
      requested <- unique(c(vapply(pairs[comparable], `[[`, "", "candidate_id"),
        vapply(pairs[comparable], `[[`, "", "wild_type_query_id")))
    }
    index <- function(rows) {
      if (!length(requested)) return(new.env(parent = emptyenv()))
      keys <- vapply(rows, function(row) {
        if (is.null(row$candidate_id)) "" else row$candidate_id
      }, "")
      keep <- keys %in% requested
      groups <- split(rows[keep], keys[keep])
      external_value_index(names(groups), groups)
    }
    by_query <- index(result$evidence)
    by_status <- index(result$statuses)
    get <- function(field, id) if (field == "evidence") by_query[[id]] else by_status[[id]]
  }
  visited <- new.env(hash = TRUE, parent = emptyenv())
  cache_count <- 0L
  expected <- c("BA_nM", "BA_rank", if (result$provider %in% c("netmhcpan", "netmhciipan"))
    c("EL_score", "EL_rank"))
  read_side <- function(query_id) {
    if (!is.null(visited[[query_id]])) return(visited[[query_id]])
    scores <- Filter(function(row) row$metric %in% expected, get("evidence", query_id))
    metrics <- vapply(scores, `[[`, "", "metric")
    statuses <- get("statuses", query_id)
    reasons <- unique(vapply(statuses, `[[`, "", "reason"))
    state <- if (all(expected %in% metrics) && !length(reasons)) "SUCCESS" else
      if (length(scores)) "PARTIAL_SUCCESS" else
      if (any(vapply(statuses, function(s) s$status == "unsupported", TRUE)))
        "UNSUPPORTED" else "FAILED"
    if (state != "SUCCESS" && !length(reasons))
      reasons <- "REQUIRED_SCORE_MISSING"
    info <- list(status = state, reasons = as.list(reasons), scores = lapply(scores, function(row)
      row[c("metric", "unit", "task", "raw_score", "raw_output_ref",
            "raw_row_index", "predictor_column")]))
    if (!is.null(put) && cache_count >= 1024L) {
      visited <<- new.env(hash = TRUE, parent = emptyenv())
      cache_count <<- 0L
    }
    visited[[query_id]] <- info
    cache_count <<- cache_count + 1L
    info
  }
  compare <- function(pair) {
    pair$prediction_run_id <- result$run_id
    pair$provider <- result$provider
    pair$task <- result$task
    pair$predictor_version <- result$predictor_version
    pair$model_version <- result$model_version
    if (!is.null(pair$reason)) {
      pair$status <- "NOT_EVALUABLE"
      return(pair)
    }
    mutant <- read_side(pair$candidate_id)
    wt <- read_side(pair$wild_type_query_id)
    pair$status <- if (mutant$status == "SUCCESS" && wt$status == "SUCCESS") "SUCCESS" else
      if (length(mutant$scores) || length(wt$scores)) "PARTIAL_SUCCESS" else
      if (mutant$status == "UNSUPPORTED" || wt$status == "UNSUPPORTED") "UNSUPPORTED" else "FAILED"
    for (side in c("mutant", "wild_type")) {
      value <- if (side == "mutant") mutant else wt
      pair[[paste0(side, "_status")]] <- value$status
      pair[[paste0(side, "_reasons")]] <- value$reasons
      pair[[paste0(side, "_evidence")]] <- value$scores
      for (row in value$scores)
        pair[[paste0(side, "_", row$metric)]] <- row$raw_score
    }
    pair
  }
  if (!is.null(put)) {
    snv_plan_visit(pairs, function(pair) put("snv_pairs", compare(pair)))
    return(invisible(NULL))
  }
  if (!inherits(pairs, "neo_snv_plan_spool")) return(lapply(pairs, compare))
  rows <- vector("list", snv_plan_count(pairs))
  i <- 0
  snv_plan_visit(pairs, function(pair) {
    i <<- i + 1
    rows[[i]] <<- compare(pair)
  })
  rows
}
