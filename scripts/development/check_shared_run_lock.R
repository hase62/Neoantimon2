#!/usr/bin/env Rscript
# Run against an empty, disposable directory on the target shared filesystem.
args <- commandArgs(TRUE)
if (length(args) != 2L || !args[[1L]] %in% c("hold", "contend", "recover"))
  stop("Usage: check_shared_run_lock.R hold|contend|recover DIRECTORY")
root <- normalizePath(args[[2L]], mustWork = TRUE)
receipt <- file.path(root, "lock-probe-holder.json")
blocked <- file.path(root, "lock-probe-contender.json")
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
    Sys.sleep(180)
    stop("Holder timed out; repeat the crash test in a fresh directory")
  })
} else {
  owner <- jsonlite::read_json(receipt)
  if (identical(owner$host, host))
    stop("Use a different host or a separate runtime host namespace for the contender")
  if (args[[1L]] == "contend") {
    rejected <- tryCatch(lock(function() FALSE), error = function(e) {
      if (!identical(conditionMessage(e), "Run is locked by another process")) stop(e)
      TRUE
    })
    if (!rejected) stop("UNSAFE: contender acquired a held lock")
    Neoantimon2:::atomic_json(c(identity, list(holder = owner)), blocked)
    cat("CONTENDER_REJECTED ", host, "\n", sep = "")
  } else {
    prior <- jsonlite::read_json(blocked)
    if (!identical(prior$holder, owner) || !identical(prior$host, host))
      stop("Recovery must follow a verified rejection from this host")
    lock(function() {
      Neoantimon2:::atomic_json(c(identity, list(holder = owner)), file.path(root, "lock-probe-recovery.json"))
      cat("LOCK_REACQUIRED ", host, "\n", sep = "")
    })
  }
}
