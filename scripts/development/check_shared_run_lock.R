#!/usr/bin/env Rscript
# Run against an empty, disposable directory on the target shared filesystem.
args <- commandArgs(TRUE)
if (length(args) != 2L || !args[[1L]] %in% c("hold", "contend", "release", "recover", "recover-owner"))
  stop("Usage: check_shared_run_lock.R hold|contend|release|recover|recover-owner DIRECTORY")
root <- normalizePath(args[[2L]], mustWork = TRUE)
receipt <- file.path(root, "lock-probe-holder.json")
blocked <- file.path(root, "lock-probe-contender.json")
release <- file.path(root, "lock-probe-release.json")
host <- unname(Sys.info()[["nodename"]])
identity <- list(host = host, pid = Sys.getpid())
lock <- function(action) Neoantimon2:::with_advisory_run_lock(root, "lock-probe.lock", action)

if (args[[1L]] == "hold") {
  if (length(list.files(root, all.files = TRUE, no.. = TRUE)))
    stop("Use a new empty shared directory")
  lock(function() {
    Neoantimon2:::atomic_json(identity, receipt)
    cat("LOCK_HELD ", host, " ", Sys.getpid(), "\n", sep = "")
    flush.console()
    deadline <- Sys.time() + 180
    while (!file.exists(release) && Sys.time() < deadline) Sys.sleep(0.2)
    if (!file.exists(release)) stop("Holder timed out; use a fresh directory")
    if (!identical(jsonlite::read_json(release)$holder, identity))
      stop("Release does not match the probe holder")
    cat("LOCK_RELEASED ", host, "\n", sep = "")
  })
} else {
  owner <- jsonlite::read_json(receipt)
  if (args[[1L]] != "recover-owner" && identical(owner$host, host))
    stop("Use a different host or a separate runtime host namespace for the contender")
  if (args[[1L]] == "recover-owner" && !identical(owner$host, host))
    stop("Owner-side recovery must use the original host")
  if (args[[1L]] == "contend") {
    rejected <- tryCatch(lock(function() FALSE), error = function(e) {
      if (!startsWith(conditionMessage(e), "Run is locked by another process")) stop(e)
      TRUE
    })
    if (!rejected) stop("UNSAFE: contender acquired a held lock")
    Neoantimon2:::atomic_json(c(identity, list(holder = owner)), blocked)
    cat("CONTENDER_REJECTED ", host, "\n", sep = "")
  } else {
    prior <- jsonlite::read_json(blocked)
    if (!identical(prior$holder, owner) ||
        (args[[1L]] != "recover-owner" && !identical(prior$host, host)))
      stop("Recovery must follow a verified rejection from this host")
    if (args[[1L]] == "release") {
      Neoantimon2:::atomic_json(list(holder = owner), release)
      cat("LOCK_RELEASE_REQUESTED ", host, "\n", sep = "")
      quit(status = 0L)
    }
    lock(function() {
      Neoantimon2:::atomic_json(c(identity, list(holder = owner)), file.path(root, "lock-probe-recovery.json"))
      cat("LOCK_REACQUIRED ", host, "\n", sep = "")
    })
  }
}
