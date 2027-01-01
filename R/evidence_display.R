# Read-only measurement projection. Never used for grading or native ranking.
input_display_projector <- function(origins, event_evidence) {
  get_origin <- if (is.function(origins)) origins else {
    oi <- external_group_index(vapply(origins, `[[`, "", "origin_id"))
    function(id) {
      at <- external_index_get(oi, id)
      if (length(at) == 1L) origins[[at]]
    }
  }
  get_event <- if (is.function(event_evidence)) event_evidence else {
    ei <- external_group_index(vapply(event_evidence, `[[`, "", "event_id"))
    function(id) {
      at <- external_index_get(ei, id)
      if (length(at) == 1L) event_evidence[[at]]
    }
  }
  origin_path <- function(id) {
    origin <- get_origin(id)
    if (is.null(origin))
      return(list(path = list(origin_id = id, status = "origin_unavailable", events = list(), vaf = NULL)))
    ids <- as.character(unlist(origin$source_event_ids))
    evidence <- lapply(ids, get_event)
    obs <- unname(Map(function(eid, e) list(event_id = eid, evidence_id = e$evidence_id,
      observation = e$tumor), ids, evidence))
    value <- if (length(obs) == 1L) obs[[1L]]$observation$vaf else NULL
    list(path = list(origin_id = id, source_event_ids = as.list(ids), events = obs, vaf = value,
      status = if (length(ids) > 1L) "multiple_events" else if (is.null(value)) "unavailable" else "observed"),
      samples = unique(lapply(Filter(Negate(is.null), evidence), `[[`, "sample_id")))
  }
  function(rows) {
    paths_by_origin <- new.env(hash = TRUE, parent = emptyenv())
    remaining <- 4 * 1024^2
    lapply(rows, function(row) {
      paths <- lapply(unlist(row$origin_ids), function(id) {
        entry <- paths_by_origin[[id]]
        if (is.null(entry)) {
          entry <- origin_path(id)
          bytes <- as.numeric(utils::object.size(entry))
          if (bytes > remaining) {
            paths_by_origin <<- new.env(hash = TRUE, parent = emptyenv())
            remaining <<- 4 * 1024^2
          }
          if (bytes <= remaining) {
            paths_by_origin[[id]] <<- entry
            remaining <<- remaining - bytes
          }
        }
        if (length(entry$samples) && !all(vapply(entry$samples, identical, TRUE, row$sample_id)))
          stop("Display evidence sample mismatch")
        entry$path
      })
      selected <- row$priority_origin_id
      at <- if(is.null(selected)) integer() else which(vapply(paths,function(x)identical(x$origin_id,selected),TRUE))
      chosen <- if(length(at)==1L) paths[at] else paths
      values <- lapply(chosen,`[[`,"vaf")
      valid <- length(values)>0L && all(vapply(values,function(x)
        is.numeric(x) && length(x)==1L && is.finite(x) && x>=0 && x<=1,TRUE))
      same <- valid && length(unique(unlist(values)))==1L
      # No max/mean or missing-as-zero. A frozen selected Origin may define the
      # scalar; otherwise every linked Origin must have a single agreeing value.
      row["tumor_vaf"] <- list(if(same) values[[1L]] else NULL)
      row$dna_vaf_display <- list(status=if(same) "observed" else if(valid) "conflicting_origins" else "unavailable_or_ambiguous",
        policy=if(length(at)==1L) "frozen_selected_origin" else "all_origins_require_agreement",
        selected_origin_id=selected,origin_observations=paths)
      row
    })
  }
}

input_display_candidates <- function(rows, origins, event_evidence)
  input_display_projector(origins, event_evidence)(rows)

input_display_rows <- function(project, rows, origins, raw = input_evidence_open(project)) {
  if(is.null(raw)) return(rows) # Preserve compatible older persisted projects.
  evidence <- input_display_reader(raw)
  on.exit(evidence$close(), add = TRUE)
  if (inherits(origins, "neo_peptide_store")) return(with_peptide_store(origins, function(db)
    input_display_indexed_batches(rows, function(ids) runtime_origin_lookup(db, ids, c("origin_id", "source_event_ids")), evidence$get)))
  input_display_candidates(rows,origins,evidence$get)
}

input_display_reader <- function(raw) evidence_getter(raw, "event_evidence", "event_id",
  c("sample_id", "evidence_id", "tumor"))

input_display_indexed_batches <- function(rows, get, event_evidence) {
  if (!length(rows)) return(list())
  result <- vector("list", length(rows))
  for (start in seq.int(1L, length(rows), by = 128L)) {
    indices <- seq.int(start, min(start + 127L, length(rows)))
    batch <- rows[indices]
    ids <- unique(unlist(lapply(batch, `[[`, "origin_ids"), use.names = FALSE))
    result[indices] <- input_display_candidates(batch, get(ids), event_evidence)
  }
  result
}
