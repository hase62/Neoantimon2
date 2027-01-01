# Internal integration exercise, not a checkpoint or a completed Source
# extension. Runtime publication is intentionally disabled until all consumers
# can visit the stores without materializing the full graph.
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
