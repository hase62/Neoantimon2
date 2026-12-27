utc_now <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%OS6Z", tz = "UTC")

atomic_json <- function(value, path, before_rename = NULL, fast = FALSE, fragments = NULL) {
  if (!dir.exists(dirname(path))) stop("Metadata parent directory missing")
  tmp <- tempfile(".metadata-", tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  # Small metadata keeps its existing byte representation. Large nested result
  # graphs must not be assembled into one R string (limited to 2^31-1 bytes).
  # Both routes write only a sibling temporary file and validate before commit.
  if (!is.null(fragments) || as.numeric(utils::object.size(value)) > 64 * 1024^2) {
    con <- file(tmp, open = "wb")
    # The writer checks each JSON leaf and emits the container punctuation.
    # Re-parsing the whole file here can exceed both parser and memory limits.
    tryCatch({
      json_write_chunks(value, con, verify = TRUE, fast = fast && json_pretty_compatible(),
        fragments = fragments)
      writeBin(as.raw(10L), con)
      flush(con)
    }, finally = close(con))
  } else {
    json <- jsonlite::toJSON(value, auto_unbox = TRUE, null = "null", digits = NA, pretty = TRUE)
    con <- file(tmp, open = "wb")
    tryCatch({writeBin(charToRaw(paste0(enc2utf8(json), "\n")), con); flush(con)}, finally = close(con))
    jsonlite::read_json(tmp)
  }
  if (!is.null(before_rename)) before_rename(tmp, path)
  if (!file.rename(tmp, path)) stop("Atomic metadata rename failed; old destination retained")
  invisible(path)
}

inside_git_worktree <- function(path) {
  ancestor <- path
  repeat {
    marker <- file.path(ancestor, ".git")
    # A Git directory has a HEAD even before its first commit. A .git file
    # may instead point to the metadata for a linked worktree or submodule.
    if (file.exists(marker) && (!dir.exists(marker) || file.exists(file.path(marker, "HEAD"))))
      return(TRUE)
    parent <- dirname(ancestor)
    if (parent == ancestor) return(FALSE)
    ancestor <- parent
  }
}

check_run_location <- function(path, config) {
  path <- resolve_path(path)
  root <- resolve_path(config$paths$run_root)
  if (!within_path(path, root) || identical(path, root)) stop("Run path must be strictly inside run_root")
  forbidden <- c(config$paths$data_root, config$paths$repository)
  for (p in forbidden) if (!is.null(p)) {
    p <- resolve_path(p)
    if (within_path(path, p) || within_path(p, path)) stop("Run path overlaps data/repository")
  }
  if (inside_git_worktree(path)) stop("Runtime output inside repository is forbidden")
  path
}

run_lock_identity <- local({
  cached <- NULL
  function() {
    pid <- Sys.getpid()
    if (!is.null(cached) && identical(cached$pid, pid)) return(cached)
    system <- Sys.info()
    context <- NULL
    if (identical(system[["sysname"]], "Linux")) {
      boot <- tryCatch(readLines("/proc/sys/kernel/random/boot_id", n = 1L, warn = FALSE),
        error = function(e) character())
      namespace <- Sys.readlink("/proc/self/ns/pid")
      if (length(boot) == 1L && grepl("^[[:xdigit:]-]+$", boot) &&
          !is.na(namespace) && grepl("^pid:", namespace))
        context <- paste(boot, namespace, sep = "/")
    } else if (identical(system[["sysname"]], "Darwin")) {
      sysctl <- Sys.which("sysctl")
      boot <- if (nzchar(sysctl)) tryCatch(suppressWarnings(system2(sysctl,
        c("-n", "kern.bootsessionuuid"), stdout = TRUE, stderr = FALSE)),
        error = function(e) character()) else character()
      if (length(boot) == 1L && grepl("^[[:xdigit:]-]+$", boot))
        context <- boot
    }
    cached <- list(pid = pid, host = system[["nodename"]], user = system[["effective_user"]],
      system = system[["sysname"]], context = context)
    cached
  }
})

run_lock_owner_dead <- function(owner, self) {
  if (is.null(self$context) || is.null(owner) ||
      !identical(owner[c("host", "user", "system", "context")],
        self[c("host", "user", "system", "context")]) ||
      !is.numeric(owner$pid) || length(owner$pid) != 1L ||
      is.na(owner$pid) || !is.finite(owner$pid) || owner$pid <= 0L ||
      owner$pid >= .Machine$integer.max || owner$pid != trunc(owner$pid))
    return(FALSE)
  pid <- as.integer(owner$pid)
  # Check in the same boot and PID namespace. Cross-host ownership cannot
  # be inferred from an advisory lock on a different client.
  if (identical(self$system, "Linux")) return(!file.exists(file.path("/proc", pid)))
  identical(tryCatch(tools::pskill(pid, signal = 0L),
    error = function(e) NA), FALSE)
}

with_advisory_run_lock <- function(path, name, action) {
  root <- resolve_path(path)
  file <- file.path(root, name)
  if (dir.exists(file) || !identical(resolve_path(file), file))
    stop("Unsafe run lock path")
  lock <- filelock::lock(file, exclusive = TRUE, timeout = 0)
  if (is.null(lock)) stop("Run is locked by another process")
  on.exit(filelock::unlock(lock))
  # Some shared filesystem clients do not propagate advisory locks. A
  # shared, atomic mkdir also guards writes. Never reap a remote receipt.
  guard <- paste0(file, ".guard")
  owner_path <- file.path(guard, "owner.json")
  if (!identical(resolve_path(guard), guard)) stop("Unsafe run lock guard path")
  self <- run_lock_identity()
  if (!dir.create(guard, mode = "0700", showWarnings = FALSE)) {
    owner <- tryCatch(jsonlite::read_json(owner_path), error = function(e) NULL)
    if (!run_lock_owner_dead(owner, self))
      stop("Run is locked by another process or by a remote or unverified writer receipt")
    if (unlink(guard, recursive = TRUE) != 0L ||
        !dir.create(guard, mode = "0700", showWarnings = FALSE))
      stop("Run is locked by another process")
  }
  on.exit(unlink(guard, recursive = TRUE), add = TRUE, after = FALSE)
  atomic_json(self, owner_path)
  action()
}

with_run_lock <- function(path, action) {
  if (dir.exists(file.path(path, ".metadata-lock")))
    stop("Run is locked by legacy metadata; inspect the previous writer before recovery")
  with_advisory_run_lock(path, ".metadata-lock-v2", action)
}

with_pipeline_writer <- function(project, action) {
  check_run_location(project$path, project$config)
  with_advisory_run_lock(project$path, ".pipeline-writer-lock", function() {
    manifest <- read_manifest(project$path)
    if (manifest$status == "COMPLETED") return(action())
    owner_path <- file.path(project$path, "manifest", "writer.json")
    if (!identical(resolve_path(owner_path), owner_path))
      stop("Unsafe run writer receipt path")
    running <- vapply(manifest$checkpoints, function(x) x$status == "RUNNING", TRUE)
    if (manifest$status == "RUNNING" || any(running)) {
      previous <- if (file.exists(owner_path)) jsonlite::read_json(owner_path)
      if (is.null(previous) || !identical(previous$run_id, project$run_id))
        stop("Unfinished run has no matching writer receipt; inspect the previous execution before resuming")
      mutate_manifest(project, function(m) {
        if (m$status == "RUNNING") m$status <- "INTERRUPTED"
        for (i in which(running)) {
          m$checkpoints[[i]]$status <- "FAILED"
          m$checkpoints[[i]]$error <- list(code = "INTERRUPTED_WRITER")
        }
        m
      })
    }
    owner <- list(run_id = project$run_id, pid = Sys.getpid(), host = Sys.info()[["nodename"]],
      scheduler_job_id = Sys.getenv(c("JOB_ID", "SLURM_JOB_ID", "PBS_JOBID"), unset = ""),
      started_at = utc_now())
    atomic_json(owner, owner_path)
    action()
  })
}

seal_manifest <- function(m) {
  m$metadata_digest <- NULL
  m$metadata_digest <- infra_hash(m)
  m
}
manifest_file <- function(path) file.path(path, "manifest", "run.json")
write_manifest <- function(m, path) {
  validate_manifest(m)
  atomic_json(seal_manifest(m), manifest_file(path))
}
validate_manifest <- function(m) {
  required <- c("manifest_version", "checkpoint_version", "config_contract_version", "run_manifest", "run_id",
    "project_id", "created_at", "updated_at", "status", "config", "config_fingerprint", "input_fingerprint",
    "samples", "hla", "input_records", "resource_records", "checksum_policy", "platform", "git_commit", "checkpoints")
  strict_keys(m, c(required, "metadata_digest"), "execution manifest")
  if (length(setdiff(required, names(m)))) stop("Incomplete execution manifest")
  for (n in c("manifest_version", "checkpoint_version", "config_contract_version"))
    if (!identical(m[[n]], infra_version())) stop("Unsupported manifest/schema version")
  validate_table(list(m$run_manifest), "run_manifest")
  for (n in c("run_id", "project_id", "created_at", "updated_at", "config_fingerprint", "input_fingerprint")) scalar_text(m[[n]], n)
  if (!grepl("^run-[a-f0-9]{32}$", m$run_id)) stop("Invalid run_id")
  if (!m$status %in% c("INITIALIZED", "RUNNING", "COMPLETED", "FAILED", "INTERRUPTED")) stop("Invalid run status")
  if (!is.list(m$checkpoints) || !is.null(names(m$checkpoints))) stop("Invalid checkpoints")
  for (cp in m$checkpoints) validate_checkpoint(cp)
  if (anyDuplicated(vapply(m$checkpoints, `[[`, "", "step_id"))) stop("Duplicate checkpoint")
  invisible(TRUE)
}
read_manifest <- function(path) {
  file <- manifest_file(path)
  if (!file.exists(file)) stop("Run manifest missing")
  m <- jsonlite::read_json(file)
  validate_manifest(m)
  if (is.null(m$metadata_digest) || !identical(m$metadata_digest, seal_manifest(m)$metadata_digest))
    stop("Manifest integrity mismatch")
  m
}

initialize_run <- function(p, path = NULL) {
  # tempfile's process-unique component plus clock/PID produces execution identity,
  # without touching scientific identity or the user's RNG state.
  id <- paste0("run-", substr(infra_hash(list(utc_now(), as.numeric(Sys.getpid()), tempfile())), 1, 32))
  if (is.null(path)) path <- file.path(p$config$paths$run_root, id)
  path <- check_run_location(resolve_path(path, p$config$paths$run_root), p$config)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (!dir.create(path, showWarnings = FALSE)) stop("Run directory already exists; refusing overwrite")
  p$path <- resolve_path(path); p$run_id <- id
  with_run_lock(p$path, function() {
    for (d in c("manifest", "logs", "checkpoints", "intermediate", "cache", "results"))
      if (!dir.create(file.path(p$path, d))) stop("Cannot initialize run directory")
    c <- schema_contract()
    ready <- Filter(function(r) isTRUE(r$integrity$exists) && !is.null(r$version) && !is.null(r$checksum), p$resources)
    biological <- list(schema_version = c$schema_version, id_schema_version = c$id_schema_version,
      analysis_id = p$analysis_id, package_version = as.character(utils::packageVersion("Neoantimon2")),
      fixture_kind = p$fixture_kind, analysis_contexts = p$analysis_context, predictions = list(),
      resources = lapply(ready, function(r) list(resource_id = if (is.null(r$resource_id)) r$logical_name else r$resource_id,
        release = r$version, checksum = paste0("sha256:", r$checksum$value))), allo_policy = NULL,
      output_schema_versions = list(events = c$schema_version, peptide_origins = c$schema_version,
        neoantigen_results = c$schema_version, multisample_summary = c$schema_version), uncertainty = list())
    git <- NULL
    repo <- p$config$paths$repository
    if (!is.null(repo) && dir.exists(file.path(repo, ".git")) && nzchar(Sys.which("git"))) {
      result <- suppressWarnings(system2("git", c("-C", shQuote(repo), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE))
      if (length(result) == 1L && grepl("^[a-f0-9]{40,64}$", result)) git <- result
    }
    now <- utc_now()
    m <- list(manifest_version = infra_version(), checkpoint_version = infra_version(),
      config_contract_version = infra_version(), run_manifest = biological, run_id = id,
      project_id = p$project_id, created_at = now, updated_at = now, status = "INITIALIZED",
      config = unclass(p$config), config_fingerprint = p$config_fingerprint, input_fingerprint = p$input_fingerprint,
      samples = p$samples, hla = p$hla, input_records = p$inputs, resource_records = p$resources,
      checksum_policy = list(mode = p$config$checksum, declared = "sha256/file; verified only in sha256 mode",
        directory = "metadata is entry-only; recursive checksum unsupported"),
      platform = list(R = R.version.string, platform = R.version$platform, os = .Platform$OS.type),
      git_commit = git, checkpoints = list())
    write_manifest(m, p$path)
  })
  p
}

resume_project <- function(path, samples = NULL, hla = NULL, reference = NULL,
                           config = NULL, analysis_context = NULL, inputs = NULL) {
  initial <- read_manifest(path)
  initial_config <- if (is.null(config)) do.call(neo_config, c(native_allo_restore_pinned_config(initial$config), list(env = character()))) else config
  check_run_location(path, initial_config)
  with_run_lock(path, function() {
    m <- read_manifest(path)
    stored_config <- do.call(neo_config, c(native_allo_restore_pinned_config(m$config), list(env = character())))
    if (is.null(config)) config <- stored_config
    check_run_location(path, config)
    for (d in c("manifest", "logs", "checkpoints", "intermediate", "cache", "results")) {
      target <- resolve_path(file.path(path, d))
      if (!dir.exists(target) || !within_path(target, path)) stop("Unsafe/missing run subdirectory")
    }
    if (is.null(samples)) samples <- m$samples
    if (is.null(hla) && !is.null(m$hla)) hla <- lapply(m$hla, unlist)
    if (is.null(analysis_context)) analysis_context <- m$run_manifest$analysis_contexts
    if (is.null(inputs)) inputs <- lapply(m$input_records, function(r) c(list(input_id = r$input_id,
      input_role = r$input_role, sample_id = r$sample_id, path = r$declared_path, checksum = r$integrity$declared, version = r$version),
      r[intersect(c("vcf_sample_id", "binding_reason"), names(r))]))
    p <- neo_project(samples = samples, hla = hla, reference = reference, config = config,
      project_id = m$project_id, analysis_context = analysis_context, inputs = inputs,
      fixture_kind = m$run_manifest$fixture_kind)
    if (!identical(infra_hash(p$config$allo), infra_hash(stored_config$allo)))
      stop("Resume allo configuration mismatch")
    if (!identical(infra_hash(p$config$indirect_hla), infra_hash(stored_config$indirect_hla)))
      stop("Resume indirect HLA configuration mismatch")
    if (!identical(infra_hash(p$config$allo_native_evidence), infra_hash(stored_config$allo_native_evidence)))
      stop("Resume native allo evidence configuration mismatch")
    if (!identical(p$analysis_id, m$run_manifest$analysis_id) ||
        !identical(p$config_fingerprint, m$config_fingerprint) ||
        !identical(p$input_fingerprint, m$input_fingerprint)) stop("Resume identity/fingerprint mismatch")
    # Even portable content declarations do not permit silent external path substitution.
    if (!identical(infra_hash(p$inputs), infra_hash(m$input_records)) ||
        !identical(infra_hash(p$resources), infra_hash(m$resource_records))) stop("Resume path/integrity mismatch")
    p$path <- path; p$run_id <- m$run_id
    p
  })
}

mutate_manifest <- function(project, mutate) {
  if (is.null(project$path)) stop("Run is not initialized")
  check_run_location(project$path, project$config)
  for (d in c("manifest", "checkpoints"))
    if (!within_path(resolve_path(file.path(project$path, d)), resolve_path(project$path))) stop("Unsafe metadata directory")
  with_run_lock(project$path, function() {
    m <- read_manifest(project$path)
    if (!identical(m$run_id, project$run_id) || !identical(m$run_manifest$analysis_id, project$analysis_id)) stop("Stale project identity")
    m <- mutate(m)
    m$updated_at <- utc_now()
    write_manifest(m, project$path)
    invisible(m)
  })
}
update_run_status <- function(project, status) {
  scalar_text(status, "status")
  transitions <- list(INITIALIZED = c("RUNNING", "FAILED", "INTERRUPTED"),
    RUNNING = c("COMPLETED", "FAILED", "INTERRUPTED"), FAILED = "RUNNING", INTERRUPTED = "RUNNING", COMPLETED = character())
  mutate_manifest(project, function(m) {
    if (!status %in% transitions[[m$status]]) stop("Invalid run status transition")
    if (status == "COMPLETED" && any(vapply(m$checkpoints, function(cp) cp$status != "COMPLETED", TRUE)))
      stop("Incomplete checkpoints")
    m$status <- status
    m
  })
}
