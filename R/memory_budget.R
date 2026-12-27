# A planning limit, separate from measured RSS and from scheduler enforcement.
wgs_memory_budget <- function() {
  proc_lines <- function(path, n = -1L)
    suppressWarnings(tryCatch(readLines(path, n = n, warn = FALSE), error = function(e) character()))
  read_number <- function(path) {
    value <- suppressWarnings(as.numeric(proc_lines(path, n = 1L)))
    if (length(value) != 1L || !is.finite(value) || value <= 0 || value >= 2^60)
      return(NA_real_)
    value
  }
  limits <- numeric()
  if (identical(Sys.info()[["sysname"]], "Linux")) {
    membership <- proc_lines("/proc/self/cgroup")
    mounts <- strsplit(proc_lines("/proc/self/mountinfo"), " ", fixed = TRUE)
    for (entry in strsplit(membership, ":", fixed = TRUE)) {
      if (length(entry) != 3L) next
      unified <- identical(entry[[2L]], "")
      if (!unified && !"memory" %in% strsplit(entry[[2L]], ",", fixed = TRUE)[[1L]]) next
      for (mount in mounts) {
        sep <- match("-", mount)
        if (is.na(sep) || length(mount) < sep + 3L || sep < 6L ||
            mount[[sep + 1L]] != (if (unified) "cgroup2" else "cgroup")) next
        if (!unified && !"memory" %in% strsplit(mount[[sep + 3L]], ",", fixed = TRUE)[[1L]]) next
        prefix <- mount[[4L]]
        point <- mount[[5L]]
        group <- entry[[3L]]
        path <- if (group == prefix || group == "/") point else if (prefix == "/")
          paste0(point, group) else if (startsWith(group, paste0(prefix, "/")))
          paste0(point, substring(group, nchar(prefix) + 1L)) else point
        field <- if (unified) "memory.max" else "memory.limit_in_bytes"
        while (identical(path, point) || startsWith(path, paste0(point, "/"))) {
          limits <- c(limits, read_number(file.path(path, field)))
          if (identical(path, point)) break
          path <- dirname(path)
        }
      }
    }
  }
  cgroup <- if (any(is.finite(limits))) min(limits, na.rm = TRUE) else NULL
  configured <- Sys.getenv("NEO_WGS_MEMORY_MIB")
  requested <- if (nzchar(configured)) suppressWarnings(as.numeric(configured)) else NULL
  if (length(requested) && (!is.finite(requested) || requested < 256 ||
      requested != floor(requested))) stop("NEO_WGS_MEMORY_MIB must be an integer >= 256")
  budget <- min(c(if (is.null(requested) && is.null(cgroup)) 8192 else requested, cgroup / 1024^2))
  list(planning_mib = budget, requested_mib = requested, cgroup_limit_bytes = cgroup,
    record_batch = as.integer(max(256, min(4096, floor(budget / 2)))),
    byte_batch = max(8, min(64, floor(budget / 128))) * 1024^2)
}
