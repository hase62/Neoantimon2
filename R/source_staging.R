# The staged checkpoint path is experimental; some downstream consumers still
# materialize the full Source graph.
source_staging_mode <- function() {
  mode <- Sys.getenv("NEO_SOURCE_STORAGE", unset = "auto")
  if (!mode %in% c("auto", "sqlite-v1")) stop("Invalid NEO_SOURCE_STORAGE")
  mode
}

source_extension_stage_internal <- function(project, directory, bundle = reference_bundle(project,
  retain_indexes = TRUE), bnd = NULL, germline_rows = list(), germline_audit = list(),
  prior_self = NULL) {
  link <- Sys.readlink(directory)
  if (file.exists(directory) || dir.exists(directory) || (!is.na(link) && nzchar(link)))
    stop("Source staging directory already exists")
  if (!dir.create(directory, recursive = FALSE)) stop("Could not create Source staging directory")
  hypothesis_path <- file.path(directory, "hypotheses.sqlite")
  origin_path <- file.path(directory, "origins.sqlite")
  self_path <- file.path(directory, "self.sqlite")
  candidate_path <- file.path(directory, "candidates.sqlite")
  hypothesis_writer <- source_hypothesis_writer(hypothesis_path)
  on.exit(hypothesis_writer$close(), add = TRUE)
  origin_writer <- source_record_writer(origin_path)
  on.exit(origin_writer$close(), add = TRUE)
  ingestion <- source_extension_construct(project, bundle = bundle, bnd = bnd,
    germline_rows = germline_rows, germline_audit = germline_audit,
    prior_self = prior_self, put_hypothesis = hypothesis_writer$add,
    .record_sink = origin_writer$add)
  if (!inherits(ingestion, "neo_source_ingestion")) stop("Invalid Source ingestion")
  hypothesis <- source_hypothesis_open(hypothesis_writer$finish(), project, pending = hypothesis_path)
  hypothesis_checksum <- external_sha(hypothesis_path)
  origins <- source_record_open(origin_writer$finish(), pending = origin_path)
  source_record_validate(origins)
  resource <- Filter(function(x) x$logical_name == "reference.protein_fasta", project$resources)
  reference <- if (length(resource)) resource[[1L]]$resolved_path else NULL
  self <- source_self_build(origins, self_path, reference, identity_records(resource),
    prior = prior_self, sec_encoding = "LITERAL_U")
  candidates <- source_self_with(self, function(db) source_candidate_build(project, origins,
    function(sequence) source_self_get(db, sequence), candidate_path))
  source_candidate_validate(candidates, origins)
  metadata <- unclass(ingestion)
  metadata$origin_count <- metadata$hypothesis_count <- NULL
  metadata$hypotheses <- hypothesis
  # The existing validator checks metadata and hypotheses. The Origin and
  # Candidate schemas and every link were checked above by paged validators.
  source_validate_extension(c(metadata, list(origins = list(), candidates = list())), project)
  if (!identical(external_sha(hypothesis_path), hypothesis_checksum))
    stop("Source hypothesis staging checksum mismatch")
  structure(list(metadata = metadata, origins = origins, self = self,
    candidates = candidates, hypothesis_checksum = hypothesis_checksum),
    class = "neo_source_staged_extension")
}

# A private, immutable directory envelope for the four staged Source stores.
# It is not yet a runtime checkpoint: the caller must register the returned
# inventory checksum and every file in the run checkpoint before reuse.
source_staged_publish <- function(staged, destination) {
  if (!inherits(staged, "neo_source_staged_extension")) stop("Invalid Source staging")
  paths <- c(hypotheses = staged$metadata$hypotheses$path,
    origins = staged$origins$path, self = staged$self$path,
    candidates = staged$candidates$path)
  expected <- c("hypotheses.sqlite", "origins.sqlite", "self.sqlite", "candidates.sqlite")
  if (length(paths) != 4L || anyNA(paths) || !identical(unname(basename(paths)), expected))
    stop("Invalid Source staging paths")
  link <- Sys.readlink(destination)
  if (file.exists(destination) || dir.exists(destination) || (!is.na(link) && nzchar(link)))
    stop("Source destination already exists")
  parent <- normalizePath(dirname(paths[[1L]]), mustWork = TRUE)
  if (any(vapply(paths, function(path) {
    link <- Sys.readlink(path)
    !file.exists(path) || dir.exists(path) || (!is.na(link) && nzchar(link)) ||
      !identical(normalizePath(dirname(path), mustWork = TRUE), parent)
  }, TRUE))) stop("Invalid Source staging files")
  if (!identical(normalizePath(dirname(destination), mustWork = TRUE), dirname(parent)))
    stop("Source staging and destination must be siblings")
  checksums <- vapply(paths, external_sha, "")
  if (!identical(unname(checksums), c(staged$hypothesis_checksum, staged$origins$checksum,
      staged$self$checksum, staged$candidates$checksum))) stop("Source staging checksum mismatch")
  source_record_validate(staged$origins)
  source_self_with(staged$self, function(db) invisible(NULL))
  source_candidate_validate(staged$candidates, staged$origins)
  inventory <- staged
  inventory$metadata$hypotheses$path <- NULL
  inventory$origins$path <- inventory$self$path <- inventory$candidates$path <- NULL
  inventory$files <- as.list(checksums)
  inventory$format <- "neo_source_staged_v1"
  manifest <- file.path(parent, "inventory.rds")
  if (file.exists(manifest)) stop("Source staging inventory already exists")
  tmp <- tempfile("source-inventory-", tmpdir = parent)
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  saveRDS(inventory, tmp, version = 3L)
  if (!file.rename(tmp, manifest)) stop("Could not write Source staging inventory")
  published <- FALSE
  on.exit(if (!published && file.exists(manifest)) unlink(manifest), add = TRUE)
  checksum <- external_sha(manifest)
  if (!file.rename(parent, destination)) stop("Could not publish Source staging directory")
  published <- TRUE
  list(path = destination, inventory_sha256 = checksum)
}

source_staged_open <- function(project, directory, inventory_sha256) {
  scalar_text(inventory_sha256, "Source inventory checksum")
  if (!grepl("^[a-f0-9]{64}$", inventory_sha256)) stop("Invalid Source inventory checksum")
  link <- Sys.readlink(directory)
  if (!dir.exists(directory) || (!is.na(link) && nzchar(link))) stop("Source directory missing or unsafe")
  names <- c(hypotheses = "hypotheses.sqlite", origins = "origins.sqlite",
    self = "self.sqlite", candidates = "candidates.sqlite")
  manifest <- file.path(directory, "inventory.rds")
  files <- c(manifest, file.path(directory, names))
  if (any(vapply(files, function(path) {
    link <- Sys.readlink(path)
    !file.exists(path) || dir.exists(path) || (!is.na(link) && nzchar(link))
  }, TRUE)) || !identical(external_sha(manifest), inventory_sha256))
    stop("Source inventory missing, unsafe or checksum mismatch")
  x <- readRDS(manifest)
  if (!inherits(x, "neo_source_staged_extension") || !identical(x$format, "neo_source_staged_v1") ||
      !identical(names(x$files), names(names)) ||
      !identical(unname(unlist(x$files)), unname(vapply(files[-1L], external_sha, ""))) ||
      !identical(unname(unlist(x$files)), c(x$hypothesis_checksum, x$origins$checksum,
        x$self$checksum, x$candidates$checksum)))
    stop("Source staged file inventory mismatch")
  x$metadata$hypotheses <- source_hypothesis_open(x$metadata$hypotheses, project,
    pending = file.path(directory, names[["hypotheses"]]))
  x$origins <- source_record_open(x$origins, pending = file.path(directory, names[["origins"]]))
  x$self$path <- file.path(directory, names[["self"]])
  x$candidates$path <- file.path(directory, names[["candidates"]])
  source_record_validate(x$origins)
  source_self_validate(x$self)
  source_candidate_validate(x$candidates, x$origins)
  source_validate_extension(c(x$metadata, list(origins = list(), candidates = list())), project)
  x
}

# Compatibility helper for callers explicitly requesting the complete result.
# This deliberately allocates the full result and is not the bounded CLI path.
source_staged_materialize <- function(staged, materialize_hypotheses = TRUE,
                                      report_projection = FALSE) {
  if (!inherits(staged, "neo_source_staged_extension")) stop("Invalid Source staging")
  count <- staged$origins$count
  origins <- if (report_projection) list() else vector("list", count)
  if (report_projection) peptides <- structure(list(store = staged$origins),
    class = "neo_source_peptide_view") else {
    peptides <- vector("list", count)
    seen <- 0
    source_record_visit(staged$origins, function(o, p, ordinal) {
      positions <- seen + seq_along(o)
      origins[positions] <<- o
      peptides[positions] <<- p
      seen <<- seen + length(o)
    })
    if (seen != count) stop("Source Origin materialization count mismatch")
  }
  # The streamed report consumes candidate fields, not the per-sequence self
  # inventory. source_staged_open() already validates every self payload.
  self <- if (report_projection) list() else source_self_with(staged$self, function(db) {
    result <- vector("list", staged$self$count)
    keys <- character(staged$self$count)
    query <- DBI::dbSendQuery(db, "SELECT seq, payload FROM self ORDER BY seq")
    on.exit(DBI::dbClearResult(query))
    used <- 0
    repeat {
      page <- DBI::dbFetch(query, n = 256L)
      if (!nrow(page)) break
      positions <- used + seq_len(nrow(page))
      keys[positions] <- page$seq
      result[positions] <- lapply(as.list(page$payload), unserialize)
      used <- used + nrow(page)
    }
    if (used != staged$self$count) stop("Source self materialization count mismatch")
    stats::setNames(result, keys)
  })
  metadata <- staged$metadata
  if (materialize_hypotheses) metadata$hypotheses <- source_hypothesis_collect(metadata$hypotheses)
  result <- c(metadata, list(origins = origins, peptides = peptides,
    candidates = source_candidate_materialize(staged$candidates), self_matches = self))
  if (report_projection) attr(result, "neo_source_origin_store") <- staged$origins
  result
}
