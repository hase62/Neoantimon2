predictor_pair_key <- function(allele, sequence)
  paste(toupper(gsub("[:*_-]", "", allele)), sequence, sep = "\037")

predictor_prepare <- function(candidates, provider, task, capability = predictor_capability(provider)) {
  if (!is.list(candidates)) stop("Candidates must have unique canonical IDs")
  ids <- vapply(candidates, `[[`, "", "candidate_id")
  if (anyDuplicated(ids))
    stop("Candidates must have unique canonical IDs")
  if (!task %in% peptide_prediction_tasks()) stop("Unknown biological prediction task")
  statuses <- list(); ready <- list()
  if (length(candidates)) candidates <- candidates[order(ids, method = "radix")]
  alleles <- rep(NA_character_, length(candidates))
  allowed <- strsplit(capability$alphabet, "", fixed = TRUE)[[1L]]
  for (i in seq_along(candidates)) {
    candidate <- candidates[[i]]
    peptide_sequence_validate(candidate$ligand_sequence)
    state <- predictor_candidate_status(candidate, capability, provider, task, allowed)
    if (state$status == "ready") {
      alleles[[i]] <- state$external_allele
    } else statuses[[length(statuses) + 1L]] <- c(list(candidate_id = candidate$candidate_id,
      peptide_id = candidate$sample_peptide_id, presenter = candidate$mhc_key,
      provider = provider, task = task), state)
  }
  # One external row per distinct allele/sequence pair. Biological duplicates
  # remain distinct and are fanned out by candidate_id after parsing.
  eligible <- which(!is.na(alleles))
  seqs <- vapply(candidates[eligible], `[[`, "", "ligand_sequence")
  if (length(eligible)) {
    pairs <- predictor_pair_key(alleles[eligible], seqs)
    # Numeric access by group avoids probing the entire named reverse map
    # once for each unique allele/peptide. Preserve radix key ordering.
    keys <- sort(unique(pairs), method = "radix")
    groups <- split(seq_along(pairs), factor(pairs, levels = keys))
    queries <- lapply(seq_along(groups), function(i) {
      group <- groups[[i]]
      first <- group[[1L]]
      list(pair_key = keys[[i]], allele = alleles[[eligible[[first]]]],
        peptide = seqs[[first]],
        candidate_ids = as.list(vapply(candidates[eligible[group]], `[[`, "", "candidate_id")))
    })
    ready <- lapply(groups, function(group) candidates[eligible[group]])
  } else queries <- list()
  batches <- split(queries, vapply(queries, `[[`, "", "allele"))
  list(provider = provider, task = task, capability = capability, candidates = candidates,
    statuses = statuses, queries = queries, batches = batches, reverse_map = ready)
}

predictor_input <- function(prepared, allele) {
  queries <- prepared$batches[[allele]]
  if (is.null(queries) || !length(queries)) stop("Unknown predictor batch")
  if (prepared$provider == "mhcflurry") {
    # MHCflurry accepts an allele/peptide CSV and returns those two columns.
    return(c("allele,peptide", vapply(queries, function(q)
      paste(q$allele, q$peptide, sep = ","), "")))
  }
  vapply(queries, `[[`, "", "peptide")
}

predictor_command <- function(prepared, allele, input_path, output_path = NULL) {
  provider <- prepared$provider
  if (provider == "fixture") return(list(executable = NULL, args = character(),
    input_path = input_path, output_path = output_path, allele = allele))
  path <- prepared$capability$executable_path
  if (is.null(path)) stop("Predictor executable unavailable")
  args <- if (provider == "netmhcpan") c("-p", shQuote(input_path), "-a", shQuote(allele), "-BA") else
    if (provider == "netmhciipan") c("-f", shQuote(input_path), "-inptype", "1", "-a", shQuote(allele), "-BA") else
      c(shQuote(input_path), "--out", shQuote(output_path))
  list(executable = path, args = args, input_path = input_path,
    output_path = output_path, allele = allele)
}

predictor_parse_text <- function(text, provider, path = FALSE, on_row = NULL, on_problem = NULL) {
  if (provider == "mhcflurry") {
    parsed <- tryCatch(if (path) utils::read.csv(file = text, check.names = FALSE,
      stringsAsFactors = FALSE) else utils::read.csv(text = text, check.names = FALSE,
      stringsAsFactors = FALSE), error = function(e) NULL)
    if (is.null(parsed) || !all(c("allele", "peptide") %in% names(parsed)))
      return(list(rows = list(), problems = list("malformed_header")))
    return(list(rows = lapply(seq_len(nrow(parsed)), function(i) as.list(parsed[i,,drop=FALSE])),
      problems = list()))
  }
  if (path) {
    connection <- file(text, "rt")
    on.exit(close(connection))
  }
  header <- NULL; rows <- list(); problems <- list()
  if (is.null(on_problem)) on_problem <- function(reason) problems[[length(problems) + 1L]] <<- reason
  row_number <- 0L
  repeat {
    lines <- if (path) readLines(connection, n = 4096L, warn = FALSE) else
      strsplit(text, "\n", fixed = TRUE)[[1L]]
    if (!length(lines)) break
    for (line in lines) {
      line <- trimws(line)
      if (!nzchar(line) || startsWith(line, "#") || grepl("^-{4,}$", line)) next
      words <- strsplit(line, "[[:space:]]+")[[1L]]
      if (length(words) >= 4L && words[[1L]] == "Pos" && words[[2L]] %in% c("HLA", "MHC") &&
          words[[3L]] == "Peptide") { header <- words; next }
      if (!grepl("^[0-9]+$", words[[1L]])) next
      if (!is.null(header) && utils::tail(header,1L)=="BindLevel" &&
          length(words)==length(header)+1L &&
          words[[length(words)-1L]]=="<=" && words[[length(words)]] %in% c("SB","WB"))
        words <- c(utils::head(words,-2L),paste(utils::tail(words,2L),collapse=" "))
      if (is.null(header) || length(words) < length(header) - 1L ||
          length(words) > length(header) || length(words) < 4L) {
        on_problem("malformed_row"); next
      }
      if (length(words) == length(header)-1L && utils::tail(header,1L) == "BindLevel")
        words <- c(words, "NA")
      if (length(words) != length(header)) {
        on_problem("malformed_row"); next
      }
      row <- stats::setNames(as.list(words),header)
      row_number <- row_number + 1L
      if (is.null(on_row)) rows[[row_number]] <- row else on_row(row, row_number)
    }
    if (!path) break
  }
  if (is.null(header)) on_problem("malformed_header")
  list(rows = rows, problems = problems)
}

predictor_metric_specs <- function(provider, hla_class = NULL) {
  if (provider == "mhcflurry") return(list(
    mhcflurry_affinity = list(metric = "BA_nM", task = "mhc1_binding", direction = "lower_is_better", unit = "nM"),
    mhcflurry_affinity_percentile = list(metric = "BA_rank", task = "mhc1_binding", direction = "lower_is_better", unit = "percent"),
    mhcflurry_presentation_score = list(metric = "presentation_score", task = "mhc1_presentation", direction = "higher_is_better", unit = "unitless"),
    mhcflurry_presentation_percentile = list(metric = "presentation_percentile", task = "mhc1_presentation", direction = "lower_is_better", unit = "percent")))
  class_i <- provider=="netmhcpan" || identical(hla_class,"I")
  binding <- if (class_i) "mhc1_binding" else "mhc2_binding"
  presentation <- if (class_i) "mhc1_presentation" else "mhc2_presentation"
  list(`Affinity(nM)` = list(metric="BA_nM", task=binding, direction="lower_is_better", unit="nM"),
    `Aff(nM)` = list(metric="BA_nM", task=binding, direction="lower_is_better", unit="nM"),
    `%Rank_BA` = list(metric="BA_rank", task=binding, direction="lower_is_better", unit="percent"),
    Score_BA = list(metric="BA_log_score", task=binding, direction="higher_is_better", unit="unitless"),
    Score_EL = list(metric="EL_score", task=presentation, direction="higher_is_better", unit="unitless"),
    `%Rank_EL` = list(metric="EL_rank", task=presentation, direction="lower_is_better", unit="percent"),
    Rnk_EL = list(metric="EL_rank", task="mhc1_presentation", direction="lower_is_better", unit="percent"))
}

predictor_core <- function(row, candidate, provider, predictor_version, model_version, run_id) {
  if (!provider %in% c("netmhciipan","fixture") || is.null(row$Core) || is.null(row$Of) ||
      identical(row$Core,"NA")) return(NULL)
  core <- row$Core; off <- suppressWarnings(as.integer(row$Of))
  inverted <- identical(row$Inverted, "1")
  orientation <- if (inverted) "reverse" else if (is.null(row$Inverted) ||
    identical(row$Inverted,"0")) "forward" else "unknown"
  ligand <- candidate$ligand_sequence
  core_length <- nchar(core); ligand_length <- nchar(ligand)
  start <- if (is.na(off) || off < 0L || orientation=="unknown" ||
    !grepl("^[ACDEFGHIKLMNPQRSTVWYU]+$",core)) NULL else
    if (inverted) ligand_length-off-core_length+1L else off+1L
  mapped <- !is.null(start) && start >= 1L && start+core_length-1L <= ligand_length &&
    identical(substring(ligand,start,start+core_length-1L),
      if (inverted) paste(rev(strsplit(core,"",fixed=TRUE)[[1L]]),collapse="") else core)
  if (!mapped) start <- NULL
  key <- if (mapped && !inverted) biological_id("epitope_key", list(species = candidate$species,
    hla_class = "II", binding_core = core, mhc_key = candidate$mhc_key), peptide_contract()) else NULL
  list(candidate_id = candidate$candidate_id, presenter = candidate$mhc_key,
    binding_core = core, binding_core_start = start,
    binding_orientation = orientation, raw_inverted = row$Inverted,
    status = if (mapped) "evaluated" else "unresolved_mapping",
    core_mapping_status = if (mapped) "mapped" else "unresolved",
    epitope_key_status = if (!mapped) "unavailable" else
      if (inverted) "deferred_orientation" else "derived", epitope_key = key,
    predictor = provider, predictor_version = predictor_version,
    model_version = model_version, run_id = run_id, raw_offset = row$Of)
}

predictor_normalize <- function(prepared, raw_by_allele, run_id, raw_refs, model_version = NULL,
                                raw_paths = FALSE, put = NULL) {
  provider <- prepared$provider; cap <- prepared$capability
  fields <- c("evidence", "core_evidence", "statuses")
  resident <- is.null(put)
  rows <- stats::setNames(vector("list", length(fields)), fields)
  if (resident) put <- function(field, row, section = 0L)
    rows[[field]][[length(rows[[field]]) + 1L]] <<- row
  db <- NULL
  if (!is.null(prepared$query_store)) {
    db <- predictor_store_db(prepared$query_store$path)
    on.exit(DBI::dbDisconnect(db))
  }
  reader <- predictor_normalization_reader(prepared, db)
  reader$statuses(function(row) put("statuses", row))
  section <- 0L
  metrics_by_class <- lapply(c(I = "I", II = "II"), function(class)
    predictor_metric_specs(provider, class))
  for (batch in names(prepared$batches)) {
    section <- section + 2L
    status <- function(row) put("statuses", row, section)
    allele <- predictor_batch_allele(prepared, batch)
    raw <- if (is.function(raw_by_allele)) raw_by_allele(batch) else raw_by_allele[[batch]]
    if (is.null(raw)) {
      reader$queries(batch, function(pair) reader$candidates(pair, function(candidate)
        status(list(candidate_id=candidate$candidate_id, status="failed",
          reason="execution_failure", provider=provider, task=prepared$task))), missing = FALSE)
      next
    }
    status_base <- length(rows$statuses)
    row_allele <- function(row) if (provider == "mhcflurry") row$allele else if (provider == "netmhcpan")
      if (is.null(row$HLA)) row$MHC else row$HLA else row$MHC
    row_key <- function(row) predictor_pair_key(row_allele(row),
      if (provider == "mhcflurry") row$peptide else row$Peptide)
    add_row <- function(row, row_number, pair = row_key(row)) {
      a <- row_allele(row)
      state <- reader$state(pair, batch, allele)
      if (!state$member || state$seen) {
        status(list(candidate_id=NULL, status="failed",
          reason=if (state$seen) "duplicate_output_row" else "unmapped_output_row",
          provider=provider, task=prepared$task, batch_allele=allele))
        return(invisible(NULL))
      }
      reader$mark(pair)
      reader$candidates(pair, function(candidate) {
        linked <- isTRUE(attr(candidate, "neo_linked_origins"))
        if (linked && resident) {
          # Full-object callers explicitly request materialization. Indexed
          # runtime instead transfers these links directly between stores.
          ids <- list()
          reader$links(candidate$candidate_id, function(page) ids <<- c(ids, as.list(page)))
          if (length(ids) != predictor_candidate_link_count(candidate)) stop("Prediction Candidate link count mismatch")
          candidate$origin_ids <- ids
          linked <- FALSE
        }
        metrics <- metrics_by_class[[candidate$hla_class]]
        emitted <- FALSE
        for (column in intersect(names(row),names(metrics))) {
          spec <- metrics[[column]]
          # A single run may emit BA and EL; both are retained as separate
          # typed evidence, regardless of the requested primary task.
          score <- suppressWarnings(as.numeric(row[[column]]))
          if (!length(score) || !is.finite(score)) {
            status(list(candidate_id=candidate$candidate_id,
              status="failed",reason=if (row[[column]] %in% c("NA","NaN",""))
                "metric_unavailable" else "malformed_score",provider=provider,
              task=spec$task,predictor_column=column))
            next
          }
          if (spec$unit == "percent" && (score < 0 || score > 100)) {
            status(list(candidate_id=candidate$candidate_id,
              status="failed",reason="malformed_score",provider=provider,task=spec$task))
            next
          }
          emitted <- TRUE
          evidence <- list(run_id=run_id,
            analysis_context=candidate$analysis_context, sample_id=candidate$sample_id,
            peptide_id=candidate$sample_peptide_id,
            biological_peptide_ids=candidate$origin_ids,
            candidate_id=candidate$candidate_id,
            presenter=candidate$mhc_key, external_allele=a, task=spec$task,
            predictor=provider, predictor_version=cap$predictor_version,
            model_version=model_version,
            model_version_status=cap$model_version_status,
            metric=spec$metric, raw_score=score,
            percentile_rank=if (spec$unit == "percent") score else NULL,
            score_direction=spec$direction, unit=spec$unit, status="evaluated",
            message=NULL, raw_output_ref=raw_refs[[batch]],
            raw_row_index=as.integer(row_number), predictor_column=column,
            adapter_version=predictor_adapter_version(),
            evidence_schema_version=predictor_evidence_schema_version())
          if (linked) put("evidence", evidence, link_source = list(count = predictor_candidate_link_count(candidate),
            visit = function(accept) reader$links(candidate$candidate_id, accept))) else
            put("evidence", evidence)
        }
        if (!emitted) status(list(candidate_id=candidate$candidate_id,
          status="failed",reason="malformed_output",provider=provider,task=prepared$task))
        core <- predictor_core(row,candidate,provider,cap$predictor_version,model_version,run_id)
        if (!is.null(core)) {
          core$raw_output_ref <- raw_refs[[batch]]
          core$raw_row_index <- as.integer(row_number)
          put("core_evidence", core)
        }
      })
    }
    parser_status <- function(reason) list(candidate_id = NULL, status = "failed",
      reason = reason, provider = provider, task = prepared$task, batch_allele = allele)
    write_problem <- function(reason) put("statuses", parser_status(reason), section - 1L)
    accept_row <- add_row
    if (!is.null(reader$prefetch)) {
      buffer <- vector("list", 128L)
      filled <- 0L
      flush_rows <- function() {
        if (!filled) return(invisible(NULL))
        page <- buffer[seq_len(filled)]
        keys <- vapply(page, function(item) row_key(item$row), "")
        reader$prefetch(keys, batch, allele)
        for (i in seq_along(page)) add_row(page[[i]]$row, page[[i]]$number, keys[[i]])
        buffer[seq_len(filled)] <<- list(NULL)
        filled <<- 0L
      }
      accept_row <- function(row, number) {
        filled <<- filled + 1L
        buffer[[filled]] <<- list(row = row, number = number)
        if (filled == length(buffer)) flush_rows()
      }
    }
    parsed <- predictor_parse_text(raw, provider, path = raw_paths,
      on_row = if (provider != "mhcflurry") accept_row,
      on_problem = if (!resident) write_problem)
    for (i in seq_along(parsed$rows)) accept_row(parsed$rows[[i]], i)
    if (!is.null(reader$prefetch)) flush_rows()
    if (length(parsed$problems)) {
      if (resident) rows$statuses <- append(rows$statuses, lapply(parsed$problems, parser_status), after = status_base)
      else for (problem in parsed$problems) write_problem(problem)
    }
    reader$queries(batch, function(pair) reader$candidates(pair, function(candidate)
      status(list(candidate_id=candidate$candidate_id,
        status="failed",reason="missing_output_row",provider=provider,task=prepared$task))), missing = TRUE)
  }
  if (resident) lapply(rows, function(x) if (is.null(x)) list() else x) else invisible(NULL)
}
