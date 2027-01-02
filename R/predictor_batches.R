predictor_batch_allele <- function(prepared, batch) {
  if (is.null(prepared$logical_alleles)) batch else prepared$logical_alleles[[batch]]
}

predictor_batch_limit <- function(prepared, fixture_raw) {
  # Cap the vendor workload only for the release with tested score and rank
  # equivalence. Fixture outputs, other versions and providers stay intact.
  if (!is.null(fixture_raw) || prepared$provider != "netmhcpan" ||
      !identical(prepared$capability$predictor_version, "4.2f")) return(NULL)
  override <- Sys.getenv("NEO_PREDICTION_BATCH_QUERIES")
  if (nzchar(override)) {
    size <- suppressWarnings(as.numeric(override))
    if (!is.finite(size) || size < 0 || size > 1000000 || size != floor(size))
      stop("NEO_PREDICTION_BATCH_QUERIES must be an integer from 0 to 1000000")
    if (size == 0) return(NULL)
    return(as.integer(size))
  }
  budget <- wgs_memory_budget()
  current <- .Call(neo_process_memory)[[1L]] / 1024
  headroom <- min(budget$planning_mib - (if (is.finite(current)) current else 0),
    budget$cgroup_resident_headroom_mib)
  # A planning heuristic. The executable's model and allocator have a fixed
  # cost and the OS or scheduler remains responsible for the hard limit.
  as.integer(max(1000, min(10000, floor(headroom - 1024))))
}

predictor_batch_counts <- function(prepared) {
  if (is.null(prepared$query_store)) lengths(prepared$batches) else
    vapply(prepared$batches, `[[`, 0, "count")
}

predictor_physical_plan <- function(prepared, limit) {
  counts <- predictor_batch_counts(prepared)
  if (is.null(limit) || !any(counts > limit)) return(prepared)
  batches <- list()
  alleles <- character()
  for (allele in names(prepared$batches)) {
    queries <- prepared$batches[[allele]]
    n <- counts[[allele]]
    start <- seq.int(1L, n, by = limit)
    for (i in seq_along(start)) {
      key <- if (length(start) == 1L) allele else paste0(allele, "/", i)
      end <- min(n, start[[i]] + limit - 1L)
      batches[[key]] <- if (is.null(prepared$query_store)) queries[seq.int(start[[i]], end)] else
        list(first = start[[i]], count = end - start[[i]] + 1L)
      alleles[[key]] <- allele
    }
  }
  prepared$batches <- batches
  prepared$logical_alleles <- alleles
  prepared
}
