# Repository CLI. Sources no user code and writes local, private outputs.
args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "scripts/neoantimon2 bootstrap [--install-deps]",
  "scripts/neoantimon2 demo-config CONFIG.yaml",
  "scripts/neoantimon2 prepare CONFIG.yaml [--download]",
  "scripts/neoantimon2 preflight|run|reopen CONFIG.yaml",
  "scripts/neoantimon2 resume-report CONFIG.yaml",
  "scripts/neoantimon2 retry-predictions CONFIG.yaml ATTEMPT [FROM_ATTEMPT]",
  "somatic_sv_vcf: SAVANA or Severus 1.5/1.7 paired BND; bind the tumor column.",
  "Predict mode evaluates eligible SNV WT pairs; see report/snv_prediction_pairs.tsv.",
  "Set report.format to tsv-gzip in the YAML to write a lossless compressed standard report.",
  "See docs/user/standard-workflow.md for the YAML, statuses and examples.", sep = "\n")
if (!length(args) || identical(args, "--help")) {
  cat(usage, "\n")
  quit(status = 0L)
}
action <- args[[1L]]
download <- length(args) == 3L && action == "prepare" && args[[3L]] == "--download"
retry <- action == "retry-predictions" && length(args) %in% c(3L, 4L)
if ((!download && !retry && length(args) != 2L) ||
    !action %in% c("demo-config", "prepare", "preflight", "run", "reopen", "resume-report", "retry-predictions") ||
    (action == "retry-predictions" && !retry)) stop(usage)
lib <- Sys.getenv("NEO_WORKFLOW_R_LIB")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
checkout <- Sys.getenv("NEO_WORKFLOW_CHECKOUT")
if (nzchar(checkout)) {
  marker <- file.path(lib, "Neoantimon2", "setup", "workflow-source.txt")
  installed <- if (file.exists(marker)) readLines(marker, n = 1L, warn = FALSE) else character()
  if (!identical(installed, checkout))
    stop("NEO_WORKFLOW_R_LIB does not contain Core from this checkout: ", lib,
      ". Run scripts/neoantimon2 bootstrap for this checkout.", call. = FALSE)
}
suppressPackageStartupMessages(library(Neoantimon2))
if (nzchar(lib) && nzchar(checkout) && !identical(
    normalizePath(find.package("Neoantimon2"), mustWork = TRUE),
    normalizePath(file.path(lib, "Neoantimon2"), mustWork = TRUE)))
  stop("Neoantimon2 loaded from a different R library; check NEO_WORKFLOW_R_LIB", call. = FALSE)
internal <- function(name) getFromNamespace(name, "Neoantimon2")
keys <- internal("strict_keys")
path_at <- internal("resolve_path")
write_json <- internal("atomic_json")
sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
Sys.umask("077")
config_path <- path_at(args[[2L]])
worker <- Sys.getenv("NEO_WORKFLOW_WORKER", "single")
handoff <- Sys.getenv("NEO_WORKFLOW_HANDOFF")
if (!identical(worker, "single") && (!identical(action, "run") ||
    !worker %in% c("science", "export", "report") || !nzchar(handoff)))
  stop("Invalid workflow worker invocation")
config_sha <- if (worker != "single") sha(config_path)

if (action == "demo-config") {
  if (file.exists(config_path)) stop("Configuration exists: ", config_path)
  local <- new.env()
  sys.source(system.file("examples", "first-real-run.R", package = "Neoantimon2"), envir = local)
  fixture <- local$first_real_run_example(file.path(dirname(config_path), "synthetic-work"))
  demo <- list(work_dir = fixture$config$paths$run_root, mode = "sequence_only",
    samples = lapply(seq_len(nrow(fixture$samples)), function(i) as.list(fixture$samples[i, ])),
    hla = fixture$hla, inputs = fixture$inputs, synthetic = TRUE,
    core = list(resources = fixture$config$resources, peptides = fixture$config$peptides,
      scientific = fixture$config$scientific))
  dir.create(dirname(config_path), recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(demo, config_path, fileEncoding = "UTF-8")
  cat(config_path, "\n")
  quit(status = 0L)
}

declaration <- yaml::read_yaml(config_path, eval.expr = FALSE)
internal("reject_duplicate_keys")(declaration)
keys(declaration, c("work_dir", "mode", "samples", "hla", "inputs", "core",
  "reference", "predictors", "synthetic", "report"), "standard workflow")
if (!is.null(declaration$report)) keys(declaration$report, "format", "standard workflow report")
report_format <- internal("report_format")(declaration$report$format)
internal("scalar_text")(declaration$work_dir, "work_dir")
work <- path_at(declaration$work_dir, dirname(config_path))
if (internal("inside_git_worktree")(work))
  stop("work_dir resolves inside a Git worktree: ", work, call. = FALSE)
if (action %in% c("reopen", "resume-report", "retry-predictions") && !dir.exists(file.path(work, "project"))) {
  message("An existing project is required for ", action, ": ", work)
  quit(status = 3L)
}
if (!dir.exists(work) && !dir.create(work, recursive = TRUE))
  stop("Cannot create work_dir at ", work, call. = FALSE)
project_path <- file.path(work, "project")
report_path <- file.path(work, "report")
if (file.exists(report_path) && !dir.exists(project_path))
  stop("work_dir contains report without its project: ", report_path, call. = FALSE)
mode <- declaration$mode
if (!identical(mode, "predict") && !identical(mode, "sequence_only"))
  stop("Declare mode as predict or sequence_only")
if (!is.null(declaration$synthetic))
  internal("setup_flag")(declaration$synthetic, "synthetic")
synthetic <- isTRUE(declaration$synthetic)
relative <- function(p) if (is.null(p)) NULL else path_at(p, dirname(config_path))
version <- as.character(packageVersion("Neoantimon2"))
source_record <- system.file("setup", "workflow-source.txt", package = "Neoantimon2")
provenance <- list(package_version = version, public_api = sort(getNamespaceExports("Neoantimon2")),
  package_source = if (nzchar(source_record)) as.list(readLines(source_record)) else NULL,
  R = R.version.string, os = as.list(Sys.info()[c("sysname", "release", "machine")]),
  platform = R.version$platform, synthetic = synthetic)

status <- function(state, ...) {
  record <- c(list(status = state, action = action, environment = provenance), list(...))
  if (is.null(record$run_processes)) record$run_processes <- NULL
  write_json(record, file.path(work, paste0("status-", action, ".json")))
  cat(jsonlite::toJSON(record, auto_unbox = TRUE, null = "null", pretty = TRUE), "\n")
}

config_core <- declaration$core
if (is.null(config_core)) config_core <- list()
if (!is.null(config_core$predictors)) stop("Declare standard predictors in predictors")
if (!is.null(config_core$paths)) stop("Use work_dir and YAML-relative input or resource paths")
resources <- config_core$resources
config_core$resources <- NULL

reference_configuration <- function(acquire = FALSE) {
  r <- declaration$reference
  bound <- lapply(resources, function(spec) {
    spec$path <- relative(spec$path)
    spec
  })
  scope <- NULL
  if (!is.null(r)) {
    keys(r, c("cache", "genome_fasta", "genome_fai", "allow_missing_aux_contigs"), "reference")
    cache <- if (is.null(r$cache)) file.path(work, "references") else relative(r$cache)
    use_genome <- is.null(r$genome_fasta) && is.null(bound$reference.genome_fasta)
    selected <- c(if (use_genome) "genome", "gencode", "mane")
    catalog <- internal("setup_catalog")()
    existing <- vapply(selected, function(id) {
      roles <- Filter(function(f) !is.null(f$role), catalog$resources[[id]]$files)
      all(paste0("reference.", vapply(roles, `[[`, "", "role")) %in% names(bound))
    }, TRUE)
    if (!dir.exists(cache) && acquire && !dir.create(cache, recursive = TRUE)) stop("Cannot create reference cache")
    if (!dir.exists(cache) && action == "prepare" && !dir.create(cache, recursive = TRUE))
      stop("Cannot create reference cache")
    needed <- selected[!existing]
    if (length(needed)) {
      checked <- neo_check_resources(resources = needed, dest = cache)
      if (!checked$ok && acquire) checked <- neo_download_resources(resources = needed,
        dest = cache, overwrite = FALSE)
      for (role in setdiff(names(checked$resources), names(bound)))
        bound[[role]] <- checked$resources[[role]]
    }
    if (!is.null(r$genome_fasta)) {
      if (synthetic) stop("Use core.resources for the synthetic fixture")
      genome <- relative(r$genome_fasta)
      if (!file.exists(genome)) stop("Declared genome FASTA missing")
      fai_path <- relative(r$genome_fai)
      if (is.null(fai_path)) {
        alongside <- paste0(genome, ".fai")
        if (file.exists(alongside)) fai_path <- alongside else {
          fai_path <- file.path(cache, paste0("genome-", sha(genome), ".fai"))
          if (!file.exists(fai_path)) {
            if (action != "prepare") stop("Run prepare to index the declared genome")
            samtools <- Sys.which("samtools")
            if (!nzchar(samtools)) stop("samtools is required to generate the FAI")
            staged <- tempfile(".genome-", tmpdir = cache, fileext = ".fai")
            on.exit(unlink(staged), add = TRUE)
            probe <- internal("setup_command")(samtools, c("faidx", "--fai-idx", staged, genome), 1800)
            if (probe$status != 0L || !file.exists(staged)) stop("samtools faidx failed: ",
              paste(probe$output, collapse = "\n"))
            if (!file.rename(staged, fai_path)) stop("Cannot publish generated FAI")
          }
        }
      }
      canonical <- c(248956422,242193529,198295559,190214555,181538259,170805979,
        159345973,145138636,138394717,133797422,135086622,133275309,114364328,
        107043718,101991189,90338345,83257441,80373285,58617616,64444167,46709983,
        50818468,156040895,57227415,16569)
      names(canonical) <- paste0("chr", c(1:22, "X", "Y", "M"))
      fai <- internal("setup_genome_check")(genome, fai_path, canonical)
      bound$reference.genome_fasta <- list(path = genome, required = TRUE,
        version = "GRCh38.p14", source = "User-supplied canonical GRCh38 coordinates")
      bound$reference.genome_fai <- list(path = fai_path, required = TRUE,
        version = "GRCh38.p14", source = "Index for user-supplied GRCh38 FASTA")
      if (isTRUE(r$allow_missing_aux_contigs) && !is.null(bound$reference.annotation_gtf)) {
        scope <- internal("setup_scope_gtf")(bound$reference.annotation_gtf$path, fai, work)
        bound$reference.annotation_gtf$path <- scope$path
        bound$reference.annotation_gtf$checksum <- list(algorithm = "sha256", scope = "file",
          value = scope$sha256)
      }
    }
  }
  list(resources = bound, scope = scope)
}

provider_requests <- function() {
  entries <- declaration$predictors
  if (mode == "sequence_only") {
    if (length(entries)) stop("Remove predictors when using sequence_only mode")
    return(list())
  }
  if (!length(entries) || is.null(names(entries))) stop("Declare at least one named predictor")
  default_versions <- c(netmhcpan = "4.2f", netmhciipan = "4.3k")
  lapply(names(entries), function(provider) {
    entry <- entries[[provider]]
    installation <- NULL
    keys(entry, c("archive", "models_archive", "models_sha256", "executable",
      "model_path", "version", "task", "options"), "workflow predictor")
    if (!provider %in% c(names(default_versions), "mhcflurry")) stop("Unsupported workflow predictor")
    expected <- if (is.null(entry$version)) unname(default_versions[provider]) else entry$version
    if (provider == "mhcflurry" && (length(expected) != 1L || is.na(expected) ||
        !grepl("^2[.][0-9]+[.][0-9]+", expected)))
      stop("Declare the installed MHCflurry 2.x version")
    if (is.null(entry$archive) == is.null(entry$executable))
      stop("Declare one archive or installed executable for ", provider)
    if (!is.null(entry$archive)) {
      if (provider == "mhcflurry") stop("Configure MHCflurry with an existing executable and model_path")
      python <- Sys.which("python3")
      if (!nzchar(python)) stop("python3 is required for DTU installation")
      argv <- c(system.file("setup", "install_dtu.py", package = "Neoantimon2"),
        provider, expected, relative(entry$archive), file.path(work, "predictors"))
      if (action != "prepare") argv <- c(argv, "--existing-only")
      if (!is.null(entry$models_archive)) {
        if (is.null(entry$models_sha256)) stop("Declare separate model archive SHA256")
        argv <- c(argv, "--models", relative(entry$models_archive),
          "--models-sha256", entry$models_sha256)
      }
      install <- workflow_stage("cli_predictor_archive_check",
        internal("setup_command")(python, argv, 1800))
      if (install$status != 0L) stop("Predictor setup failed: ", paste(install$output, collapse = "\n"))
      receipt <- jsonlite::fromJSON(paste(install$output, collapse = "\n"))
      entry$executable <- receipt$executable
      entry$model_path <- receipt$model_path
      installation <- receipt
    }
    if (is.null(entry$model_path) || !dir.exists(relative(entry$model_path)))
      stop("Declare the installed model_path for ", provider)
    task <- if (!is.null(entry$task)) entry$task else if (provider == "netmhciipan")
      "mhc2_presentation" else "mhc1_presentation"
    options <- entry$options
    if (is.null(options$snv_pairs)) options$snv_pairs <- TRUE
    list(request = list(provider = provider, task = task, executable = relative(entry$executable),
      model_path = relative(entry$model_path), options = options), version = expected,
      installation = installation)
  })
}

make_config <- function(references, providers) {
  if (is.null(config_core$scientific))
    config_core$scientific <- list(genome_assembly = "GRCh38.p14")
  if (length(config_core$somatic_evidence$sources))
    config_core$somatic_evidence$sources <- lapply(config_core$somatic_evidence$sources, function(s) {
      s$path <- relative(s$path)
      s
    })
  if (is.null(config_core$checksum)) config_core$checksum <- "sha256"
  do.call(neo_config, c(config_core, list(paths = list(run_root = work,
    input_root = dirname(config_path), data_root = file.path(work, "data")), resources = references$resources,
    predictors = lapply(providers, `[[`, "request"), env = character())))
}

input_declarations <- function() {
  inputs <- lapply(declaration$inputs, function(x) {
    x$path <- relative(x$path)
    x
  })
  primary <- c("somatic_vcf", "somatic_sv_vcf", "transcript_scan", "nucleic_acid_fragment")
  if (!length(inputs) || !any(vapply(inputs, function(i) i$input_role %in% primary, TRUE)))
    stop("Declare a somatic VCF, paired breakend VCF, transcript scan or nucleic-acid fragment")
  for (input in inputs) {
    if (input$input_role %in% c("somatic_sv_vcf", "transcript_scan", "nucleic_acid_fragment"))
      internal("scalar_text")(input$version, paste("version for", input$input_id))
  }
  inputs
}

declare_project <- function(config, path = NULL) {
  if (!length(declaration$samples)) stop("Declare samples and patient identity")
  neo_project(samples = declaration$samples, hla = lapply(declaration$hla, unlist),
    inputs = input_declarations(), config = config, path = path)
}

check_hla <- function(project, providers) {
  if (mode != "predict") return(invisible(NULL))
  classes <- unique(vapply(providers, function(p) if (startsWith(p$request$task, "mhc2_"))
    "II" else "I", ""))
  for (patient in unique(vapply(project$samples, `[[`, "", "patient_id"))) {
    entries <- unlist(project$hla[[patient]])
    parsed <- internal("peptide_presenters")(entries)
    complete <- Filter(function(a) a$status == "RESOLVED", parsed)
    found <- vapply(complete, `[[`, "", "hla_class")
    if (!all(classes %in% found) || length(complete) != length(parsed))
      stop("Missing or unresolved explicitly declared HLA for a requested class")
  }
}

expected_metrics <- internal("predictor_required_metrics")

check_predictors <- function(config, providers, smoke) {
  if (!length(providers)) return(list())
  details <- neo_check_predictors(config, smoke_test = smoke, run_root = work, timeout = 90)$details
  for (i in seq_along(details)) {
    item <- details[[i]]
    if (!isTRUE(item$capability$available) ||
        !identical(item$capability$predictor_version, providers[[i]]$version))
      stop("Predictor unavailable or version mismatch: ", item$provider, " (", item$status, ")")
    if (smoke) {
      if (!isTRUE(item$smoke_test$success)) {
        reasons <- unique(vapply(item$smoke_test$statuses, `[[`, "", "reason"))
        stop("Predictor smoke failed: ", item$provider,
          if (length(reasons)) paste0(" (", paste(reasons, collapse = ", "), ")"),
          if (!is.null(item$smoke_test$message)) paste0(" (", item$smoke_test$message, ")"))
      }
      runs <- list.dirs(item$smoke_test$artifact_root, recursive = FALSE, full.names = TRUE)
      result <- internal("predictor_read_run")(dirname(runs[[1L]]), basename(runs[[1L]]))
      metrics <- vapply(result$evidence, `[[`, "", "metric")
      if (!all(expected_metrics(item$provider, item$task) %in% metrics))
        stop("Predictor smoke is missing required score channels: ", item$provider)
    }
  }
  lapply(seq_along(details), function(i) {
    item <- details[[i]]
    list(provider = item$provider, task = item$task,
      version = item$capability$predictor_version, status = item$status,
      executable_sha256 = item$capability$executable_checksum,
      installation = providers[[i]]$installation, smoke_path = item$smoke_test$artifact_root)
  })
}

prediction_coverage_run <- function(run) {
  project <- internal("prediction_columns")
  evidence <- project(run, "evidence", c("candidate_id", "metric"))
  statuses <- project(run, "statuses", c("candidate_id", "status", "reason"))
  list(provider = run$provider, task = run$task,
    ids = evidence$candidate_id, metrics = evidence$metric,
    statuses = statuses$status, status_ids = statuses$candidate_id, reasons = statuses$reason,
    pairs = project(run, "snv_pairs", "status")$status,
    pairs_recorded = internal("prediction_has")(run, "snv_pairs"))
}

prediction_coverage_saved <- function(project) {
  root <- internal("predictor_artifact_root")(project)
  ids <- if (dir.exists(root)) sort(list.dirs(root, recursive = FALSE, full.names = FALSE), method = "radix")
    else character()
  stats::setNames(lapply(ids, function(id)
    prediction_coverage_run(internal("predictor_read_run")(root, id, indexed = TRUE))), ids)
}

prediction_summary <- function(project, results, stored = NULL, compact = FALSE) {
  requests <- project$config$predictors
  if (!length(requests)) return(list(status = "NOT_REQUESTED", requests = list(),
    snv_pairs = list(status = "NOT_REQUESTED")))
  if (!nrow(results)) return(list(status = "NO_CANDIDATES", requests = list(),
    snv_pairs = list(status = "NO_CANDIDATES")))
  if (is.null(stored)) stored <- prediction_coverage_saved(project)
  else if (!compact) stored <- lapply(stored, prediction_coverage_run)
  detail <- lapply(requests, function(request) {
    ii <- startsWith(request$task, "mhc2_")
    ids <- results$candidate_id[results$hla_class == if (ii) "II" else "I"]
    matching <- Filter(function(run) run$provider == request$provider &&
      run$task == request$task, stored)
    expected <- expected_metrics(request$provider, request$task)
    field <- function(name) unlist(lapply(matching, `[[`, name), use.names = FALSE)
    evidence_ids <- field("ids")
    metrics <- field("metrics")
    full <- Reduce(function(eligible, metric) intersect(eligible, evidence_ids[metrics == metric]),
      expected, init = ids)
    status_ids <- field("status_ids")
    selected <- !nzchar(status_ids) | status_ids %in% ids
    reasons <- table(field("reasons")[selected])
    states <- field("statuses")[selected]
    state <- if (!length(ids)) "NO_CANDIDATES" else if (length(full) == length(ids) &&
      !any(states %in% c("failed", "unsupported", "unavailable"))) "SUCCESS" else
      if (length(full) || length(evidence_ids)) "PARTIAL_SUCCESS" else
      if (length(states) && all(states == "unsupported")) "UNSUPPORTED" else "FAILED"
    list(provider = request$provider, task = request$task, status = state, candidates = length(ids),
      with_all_required_metrics = length(full), required_metrics = as.list(expected),
      reasons = as.list(reasons), prediction_run_ids = as.list(names(matching)))
  })
  states <- unique(vapply(detail, `[[`, "", "status"))
  evaluated <- setdiff(states, "NO_CANDIDATES")
  overall <- if (!length(evaluated)) "NO_CANDIDATES" else if (length(evaluated) == 1L)
    evaluated[[1L]] else if (any(evaluated %in% c("SUCCESS", "PARTIAL_SUCCESS")))
      "PARTIAL_SUCCESS" else "FAILED"
  pairs <- unlist(lapply(stored, `[[`, "pairs"), use.names = FALSE)
  pair_states <- table(pairs)
  pairs_disabled <- all(vapply(requests, function(request)
    identical(request$options$snv_pairs, FALSE), TRUE))
  pair_status <- if (pairs_disabled) "NOT_REQUESTED" else
    if (!any(vapply(stored, function(run) run$pairs_recorded, TRUE)))
    "NOT_RECORDED" else if (!length(pairs)) "NO_SNV_ORIGINS" else
    if (any(names(pair_states) %in% c("FAILED", "UNSUPPORTED", "PARTIAL_SUCCESS")))
      "INCOMPLETE" else if ("SUCCESS" %in% names(pair_states)) "SUCCESS" else "NOT_EVALUABLE"
  if (overall == "SUCCESS" && pair_status == "INCOMPLETE") overall <- "PARTIAL_SUCCESS"
  list(status = overall, requests = detail,
    snv_pairs = list(status = pair_status, counts = as.list(pair_states)))
}

phase <- "INPUT_INSUFFICIENT"
germline_import <- NULL
cli_progress <- if (internal("run_progress_enabled")())
  file.path(work, paste0("cli-progress-", Sys.getpid(), ".jsonl"))
workflow_stage <- function(stage, code)
  internal("run_progress_stage")(NULL, stage, code, path = cli_progress)
options(Neoantimon2.report_progress = cli_progress, Neoantimon2.predictor_progress = cli_progress)
workflow_report_run <- function(project, run) {
  size <- function(value) list(run_id = value$run_id, run_object_bytes = as.numeric(utils::object.size(value)))
  run <- internal("run_progress_stage")(NULL, "cli_report_prediction_read", run,
    path = cli_progress, detail = size)
  internal("run_progress_stage")(NULL, "cli_report_prediction_projection",
    internal("predictor_report_view")(project, run), path = cli_progress, detail = size)
}
finish_workflow <- function(project, snapshot,
                            stored = workflow_stage("cli_saved_predictions",
                              internal("somatic_prediction_runs")(project,
                                function(run) workflow_report_run(project, run), indexed = TRUE)), compact = FALSE,
                            run_processes = NULL) {
  generate <- action %in% c("run", "resume-report")
  large <- internal("runtime_event_count")(snapshot$events) >= 10000L ||
    internal("runtime_origin_count")(snapshot$peptide_origins) >= 10000L
  raw <- if (generate && (!dir.exists(report_path) || !file.exists(file.path(work, "example-explanation.json"))))
    workflow_stage("cli_report_input_evidence", internal("input_evidence_open")(project))
  native <- NULL
  generated <- NULL
  summary_candidates <- NULL
  indexed_report <- generate && internal("report_native_view_allowed")(project, snapshot)
  if (generate && !dir.exists(report_path)) {
    if (large) gc()
    if (!indexed_report)
      native <- workflow_stage("cli_report_native_projection",
        internal("results_from_snapshot")(project, snapshot, raw = raw, runs = stored))
    if (large) gc()
    result <- workflow_stage("cli_reporting", internal("report_bundle")(project, dir = report_path,
      snapshot = snapshot, raw = raw, native = native, runs = stored, return_tables = FALSE,
      format = report_format))
    generated <- result$manifest
    summary_candidates <- result$candidate_summary
  }
  report <- if (dir.exists(report_path)) workflow_stage("cli_report_validation", {
    manifest <- if (is.null(generated)) jsonlite::read_json(file.path(report_path, "manifest.json")) else generated
    identity <- manifest
    identity$report_id <- NULL
    if (!identical(manifest$contract, internal("report_version")()) ||
        !identical(manifest$project_run_id, project$run_id) ||
        !identical(manifest$project_analysis_id, project$analysis_id) ||
        !identical(manifest$source_manifest$sha256, sha(internal("manifest_file")(project$path))) ||
        !identical(manifest$report_id, paste0("report-bundle:", internal("report_hash")(identity))))
      stop("Report provenance or identity mismatch")
    internal("report_check_storage")(manifest, report_format)
    # The generator verified the staged table bytes before the atomic rename.
    # Independent reopen and existing-report paths still verify all files.
    if (is.null(generated)) internal("external_verify_files")(report_path, manifest$tables)
    manifest
  }) else if (action == "reopen") {
    stop("Published report is missing; use resume-report after checking the checkpoints")
  }
  counts <- workflow_stage("cli_result_summary", {
    extensions <- length(internal("source_inputs")(project)) ||
      length(internal("long_read_inputs")(project)) ||
      !is.null(internal("longitudinal_settings")(project))
    if (compact) {
      source <- internal("source_read")(project)
      long_read <- internal("long_read_read")(project)
      rows <- c(snapshot$neoantigen_results, source$candidates, long_read$candidates)
      ids <- vapply(rows, `[[`, "", "candidate_id")
      keep <- !duplicated(ids)
      candidates <- data.frame(candidate_id = ids[keep],
        hla_class = vapply(rows[keep], `[[`, "", "hla_class"))
      list(candidates = candidates, origins = sum(unlist(snapshot$peptide_origins)) +
        length(source$origins) + length(long_read$origins))
    } else {
      if (indexed_report && is.null(summary_candidates))
        summary_candidates <- internal("report_candidate_summary")(snapshot, internal("source_read")(project))
      if (is.null(native) && extensions && !indexed_report)
        native <- internal("results_from_snapshot")(project, snapshot, runs = stored)
      candidates <- if (!is.null(summary_candidates)) summary_candidates else
        if (!is.null(native)) native[c("candidate_id", "hla_class")] else
        data.frame(candidate_id = vapply(snapshot$neoantigen_results, `[[`, "", "candidate_id"),
          hla_class = vapply(snapshot$neoantigen_results, `[[`, "", "hla_class"))
      origins <- internal("runtime_origin_count")(snapshot$peptide_origins)
      if (extensions) origins <- origins + length(internal("source_read")(project)$origins) +
        length(internal("long_read_read")(project)$origins)
      list(candidates = candidates, origins = origins)
    }
  })
  count <- nrow(counts$candidates)
  if (generate && count) {
    explanation_path <- file.path(work, "example-explanation.json")
    if (!file.exists(explanation_path)) workflow_stage("cli_example_explanation", {
      id <- counts$candidates$candidate_id[[1L]]
      explanation <- if (internal("allo_enabled")(project))
        neo_explain(project, candidate_id = id) else
        internal("neo_explain_core")(project, candidate_id = id,
          snapshot = snapshot, inputs = raw, runs = stored)
      write_json(unclass(explanation), explanation_path)
    })
  }
  retried <- if (retry) internal("prediction_retry")(project, args[[3L]],
    if (length(args) == 4L) args[[4L]], indexed = TRUE) else NULL
  prediction <- workflow_stage("cli_prediction_coverage",
    prediction_summary(project, counts$candidates, if (retry) retried else stored, compact = compact))
  retry_receipt <- if (retry) list(attempt = args[[3L]],
    path = file.path(project_path, "intermediate", "prediction-retries", args[[3L]]),
    batches_reused = sum(vapply(retried, function(r) sum(vapply(r$commands,
      function(x) !is.null(x$reused_from_run_id), TRUE)), 0L))) else NULL
  state <- if (!count && counts$origins && !length(project$hla))
    "SEQUENCE_ONLY" else if (!count) "NO_CANDIDATES" else prediction$status
  workflow_stage("cli_finalization", status(state, candidates = count, origins = counts$origins,
    prediction = prediction, result_validation = "VERIFIED",
    report_id = report$report_id, report_validation = if (!is.null(report)) "VERIFIED" else "MISSING",
    peptide_scope = internal("peptide_scope_summary")(internal("peptide_policy")(project$config$peptides)),
    retry_receipt = retry_receipt, run_processes = run_processes,
    somatic_vcf_import = internal("somatic_vcf_stage_read")(project),
    germline_import = internal("germline_vcf_audit_summary")(internal("germline_stage_read")(project)),
    project = project$path, report = if (!is.null(report)) report_path else NULL))
  if (state %in% c("FAILED", "PARTIAL_SUCCESS", "UNSUPPORTED")) 4L else 0L
}
save_science_receipt <- function(project, completed) {
  manifest <- internal("read_manifest")(project$path)
  records <- Filter(function(cp) identical(cp$step_id, "pipeline"), manifest$checkpoints)
  if (manifest$status != "COMPLETED" || length(records) != 1L || records[[1L]]$status != "COMPLETED")
    stop("Validated scientific checkpoint is missing")
  receipt <- list(version = 1L, project = project, config_sha256 = config_sha,
    manifest_sha256 = sha(internal("manifest_file")(project$path)),
    snapshot_sha256 = records[[1L]]$output_records[[1L]]$checksum$value,
    check_priority = completed, processes = list(science = Sys.getpid()))
  internal("event_atomic_rds")(receipt, handoff)
}

finish_run_worker <- function() {
  receipt <- readRDS(handoff)
  project <- receipt$project
  expected <- if (worker == "export") "science" else c("science", "export")
  if (!identical(receipt$version, 1L) || !inherits(project, "neo_project") ||
      !identical(project$path, project_path) || !identical(config_sha, receipt$config_sha256) ||
      !identical(names(receipt$processes), expected)) stop("Workflow handoff does not match this run")
  internal("with_pipeline_writer")(project, function() {
    manifest_file <- internal("manifest_file")(project$path)
    if (!identical(sha(manifest_file), receipt$manifest_sha256))
      stop("Project manifest changed between workflow workers")
    export_manifest <- file.path(project$path, "results", "export_bundle", "manifest.json")
    if (worker == "report" && (!file.exists(export_manifest) ||
        !identical(sha(export_manifest), receipt$export_manifest_sha256)))
      stop("Interoperability export changed between workflow workers")
    index_events <- (worker == "export" && !file.exists(export_manifest)) ||
      (worker == "report" && !dir.exists(report_path))
    export_events <- if (index_events && internal("runtime_indexed_origins_allowed")(project))
      internal("external_event_store")(report = worker == "report")
    if (!is.null(export_events)) on.exit(export_events$close(), add = TRUE)
    snapshot <- workflow_stage("cli_committed_snapshot", internal("read_runtime_snapshot")(project,
      progress_path = internal("run_progress_path")(project), indexed = TRUE,
      validated_sha256 = receipt$snapshot_sha256, stream_candidates = worker == "export",
      export_events = export_events, stream_report = worker == "report"))
    receipt$processes[[worker]] <- Sys.getpid()
    if (worker == "report") return(finish_workflow(project, snapshot, run_processes = receipt$processes))
    internal("run_progress_stage")(project, "result_optional_postrun",
      internal("runtime_postrun")(project, snapshot, receipt$check_priority))
    internal("run_progress_stage")(project, "result_interoperability_export",
      internal("export_bundle")(project, snapshot = snapshot, return_graph = FALSE))
    receipt$manifest_sha256 <- sha(manifest_file)
    receipt$export_manifest_sha256 <- sha(export_manifest)
    internal("event_atomic_rds")(receipt, handoff)
    0L
  })
}

tryCatch({
  memory_budget <- internal("wgs_memory_budget")()
  options(Neoantimon2.record_batch = memory_budget$record_batch)
  internal("run_progress")(cli_progress, "memory_budget", "SELECTED", proc.time(), memory_budget)
  if (worker %in% c("export", "report")) {
    phase <- "EXECUTION_FAILED"
    quit(status = finish_run_worker())
  }
  if (!action %in% c("reopen", "resume-report", "retry-predictions")) {
    refs <- workflow_stage("cli_reference_configuration", reference_configuration(download))
    providers <- provider_requests()
    config <- make_config(refs, providers)
    validation_start <- proc.time()
    refs_check <- workflow_stage("cli_reference_validation",
      internal("setup_check_config")(config, checksum = TRUE,
        validate_reference = action %in% c("prepare", "preflight"),
        retain_bundle = action == "preflight", validation_cache = file.path(work, "reference-validation"),
        progress = function(stage)
          internal("run_progress")(cli_progress, "cli_reference_validation", "UPDATE",
            validation_start, list(reference_step = stage))))
    if (!refs_check$ok) stop("Reference validation failed: ",
      paste(c(refs_check$files$message[nzchar(refs_check$files$message)],
        if (refs_check$reference_validation$status == "FAILED")
          refs_check$reference_validation$message), collapse = "\n"))
    existing <- dir.exists(project_path)
    if (action != "prepare" && existing) {
      saved <- internal("read_manifest")(project_path)$config$predictors
      if (!identical(internal("infra_hash")(saved), internal("infra_hash")(config$predictors)))
        stop("Predictor declarations changed; use a new work_dir or reopen the saved run")
    }
    if (action != "prepare") {
      project <- workflow_stage("cli_project_binding",
        declare_project(config, if (existing) project_path else NULL))
      check_hla(project, providers)
    }
    checks <- workflow_stage("cli_predictor_checks", check_predictors(config, providers, smoke = action == "prepare"))
    if (action != "prepare" && !existing)
      project <- internal("initialize_run")(project, project_path)
    if (action == "preflight") {
      bundle <- attr(refs_check$reference_validation, "bundle")
      validation_identities <- bundle$resources
      bound <- stats::setNames(project$resources, vapply(project$resources, `[[`, "", "logical_name"))
      if (!all(vapply(validation_identities, function(x) identical(x, bound[[x$logical_name]]), TRUE)))
        stop("Reference changed between preflight validation and project binding")
      scope <- internal("preflight_event_scope")(project, bundle)
      germline_import <- scope$germline_import
      status("READY", event_count = length(scope$events),
        peptide_scope = internal("peptide_scope_summary")(internal("peptide_policy")(config$peptides)),
        germline_import = germline_import,
        somatic_vcf_import = scope$somatic_vcf_import,
        bnd_statuses = as.list(table(vapply(scope$bnd, `[[`, "", "observed_status"))),
        input_bindings = project$inputs, reference_scope = refs$scope, predictors = checks)
      quit(status = 0L)
    }
    if (action == "prepare") {
      status("READY", reference_scope = refs$scope, reference = refs_check,
        peptide_scope = internal("peptide_scope_summary")(internal("peptide_policy")(config$peptides)),
        predictors = checks)
      quit(status = 0L)
    }
    phase <- "EXECUTION_FAILED"
    if (worker == "science") {
      internal("run_runtime")(project, indexed = TRUE, finish_science = save_science_receipt)
      quit(status = 0L)
    }
    exit_code <- NULL
    internal("run_runtime")(project, finish = function(project, snapshot) {
      exit_code <<- finish_workflow(project, snapshot)
      invisible(project)
    }, indexed = TRUE)
    quit(status = exit_code)
  } else if (action == "resume-report") {
    phase <- "EXECUTION_FAILED"
    refs <- workflow_stage("cli_recovery_reference_configuration", reference_configuration())
    providers <- provider_requests()
    config <- make_config(refs, providers)
    saved <- internal("read_manifest")(project_path)$config$predictors
    if (!identical(internal("infra_hash")(saved), internal("infra_hash")(config$predictors)))
      stop("Predictor declarations changed; report recovery requires the original configuration")
    project <- workflow_stage("cli_recovery_project_binding", declare_project(config, project_path))
    check_hla(project, providers)
    exit_code <- internal("resume_report_pipeline")(project,
      lapply(providers, `[[`, "version"), finish_workflow,
      project_run = function(run) workflow_report_run(project, run), indexed = TRUE)
    quit(status = exit_code)
  } else {
    phase <- "EXECUTION_FAILED"
    # Bind the copy's run root without changing the saved scientific or
    # resource declarations. Their original identities still have to verify.
    saved <- internal("read_manifest")(project_path)$config
    saved$paths$run_root <- work
    config <- do.call(neo_config, c(internal("native_allo_restore_pinned_config")(saved),
      list(env = character())))
    project <- neo_project(path = project_path, config = config)
    if (retry) {
      providers <- provider_requests()
      requested <- internal("predictor_policy")(lapply(providers, `[[`, "request"))
      if (!identical(internal("infra_hash")(requested), internal("infra_hash")(project$config$predictors)))
        stop("Predictor declarations changed; use a new work_dir for a different provider or model")
      refs <- reference_configuration()
      project <- declare_project(make_config(refs, providers), project_path)
      check_predictors(project$config, providers, smoke = FALSE)
    }
  }
  compact <- identical(action, "reopen") && internal("runtime_indexed_origins_allowed")(project)
  snapshot <- workflow_stage("cli_reopen_snapshot", internal("read_runtime_snapshot")(project,
    progress_path = internal("run_progress_path")(project), compact = compact))
  if (compact) {
    stored <- workflow_stage("cli_saved_prediction_projection", prediction_coverage_saved(project))
    quit(status = finish_workflow(project, snapshot, stored, compact = TRUE))
  }
  quit(status = finish_workflow(project, snapshot))
}, error = function(e) {
  status(phase, error = conditionMessage(e), germline_import = germline_import)
  quit(status = if (phase == "INPUT_INSUFFICIENT") 2L else 3L)
})
