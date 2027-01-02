run_progress_enabled <- function() identical(Sys.getenv("NEO_WORKFLOW_PROGRESS"), "1")

run_progress_path <- function(project) {
  if (!run_progress_enabled() || is.null(project$path)) return(NULL)
  file.path(project$path, "intermediate", paste0("progress-", Sys.getpid(), ".jsonl"))
}

run_progress <- function(path, stage, status, started, detail = list()) {
  if (is.null(path)) return(invisible(NULL))
  elapsed <- proc.time() - started
  memory <- .Call(neo_process_memory)
  linux_fields <- function(path, keys) {
    lines <- tryCatch(readLines(path, warn = FALSE), error = function(e) character())
    selected <- grep(paste0("^(", paste(keys, collapse = "|"), "):"), lines, value = TRUE)
    values <- suppressWarnings(as.numeric(sub("^.*?:[[:space:]]*([0-9]+).*", "\\1", selected)))
    stats::setNames(as.list(values), sub(":.*", "", selected))
  }
  process <- list(process_peak_rss_kib = if (is.finite(memory[[2L]])) memory[[2L]])
  if (identical(Sys.info()[["sysname"]], "Linux")) {
    linux_memory <- linux_fields("/proc/self/status", c("VmRSS", "VmHWM", "VmSize", "VmPeak"))
    if (!is.null(linux_memory$VmRSS)) memory[[1L]] <- linux_memory$VmRSS
    if (!is.null(linux_memory$VmHWM)) process$process_peak_rss_kib <- linux_memory$VmHWM
    process$process_vmsize_kib <- linux_memory$VmSize
    process$process_vmpeak_kib <- linux_memory$VmPeak
    process$process_io <- linux_fields("/proc/self/io", c("read_bytes", "write_bytes", "rchar", "wchar", "syscr", "syscw"))
  }
  row <- c(list(schema_version = 2L, timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    stage = stage, status = status, elapsed_sec = unname(elapsed[["elapsed"]]),
    cpu_sec = unname(sum(elapsed[c("user.self", "sys.self")])),
    rss_kib = if (is.finite(memory[[1L]])) memory[[1L]] else NULL), process, detail)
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

# Use cheap iteration counts to avoid a clock read on every inner iteration.
run_progress_tick <- function(project, stage, interval = 45) {
  path <- run_progress_path(project)
  if (is.null(path)) return(function(i, detail) invisible(NULL))
  started <- proc.time()
  last <- started[["elapsed"]]
  function(i, detail) {
    if (i %% 128L != 0L) return(invisible(NULL))
    now <- proc.time()[["elapsed"]]
    if ((now - last) < interval) return(invisible(NULL))
    run_progress(path, stage, "UPDATE", started, detail)
    last <<- now
    invisible(NULL)
  }
}
