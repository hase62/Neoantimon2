run_progress_enabled <- function() identical(Sys.getenv("NEO_WORKFLOW_PROGRESS"), "1")

run_progress_path <- function(project) {
  if (!run_progress_enabled() || is.null(project$path)) return(NULL)
  file.path(project$path, "intermediate", paste0("progress-", Sys.getpid(), ".jsonl"))
}

run_progress <- function(path, stage, status, started, detail = list()) {
  if (is.null(path)) return(invisible(NULL))
  elapsed <- proc.time() - started
  ps <- unname(Sys.which("ps"))
  rss <- if (nzchar(ps)) tryCatch(
    suppressWarnings(as.numeric(trimws(system2(ps, c("-o", "rss=", "-p", Sys.getpid()),
      stdout = TRUE, stderr = FALSE)))), error = function(e) numeric()) else numeric()
  linux_fields <- function(path, keys) {
    lines <- tryCatch(readLines(path, warn = FALSE), error = function(e) character())
    selected <- grep(paste0("^(", paste(keys, collapse = "|"), "):"), lines, value = TRUE)
    values <- suppressWarnings(as.numeric(sub("^.*?:[[:space:]]*([0-9]+).*", "\\1", selected)))
    stats::setNames(as.list(values), sub(":.*", "", selected))
  }
  process <- if (identical(Sys.info()[["sysname"]], "Linux")) list(
    process_peak_rss_kib = linux_fields("/proc/self/status", "VmHWM")$VmHWM,
    process_io = linux_fields("/proc/self/io", c("read_bytes", "write_bytes", "syscr", "syscw")))
  row <- c(list(schema_version = 2L, timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    stage = stage, status = status, elapsed_sec = unname(elapsed[["elapsed"]]),
    cpu_sec = unname(sum(elapsed[c("user.self", "sys.self")])),
    rss_kib = if (length(rss) == 1L && is.finite(rss)) rss else NULL), process, detail)
  cat(jsonlite::toJSON(row, auto_unbox = TRUE, null = "null"), "\n", sep = "", file = path, append = TRUE)
  invisible(NULL)
}

run_progress_stage <- function(project, stage, code, path = run_progress_path(project), detail = list()) {
  if (is.null(path)) return(force(code))
  started <- proc.time()
  if (!is.function(detail)) run_progress(path, stage, "STARTED", started, detail)
  else run_progress(path, stage, "STARTED", started)
  status <- "FAILED"
  on.exit(try(run_progress(path, stage, status, started, if (!is.function(detail)) detail else
    if (status == "COMPLETED") detail(result) else list()), silent = TRUE), add = TRUE)
  result <- force(code)
  status <- "COMPLETED"
  result
}
