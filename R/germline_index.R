germline_index_file <- function(input) {
  paths <- paste0(input$resolved_path, c(".tbi", ".csi"))
  available <- paths[file.exists(paths)]
  if (length(available) > 1L)
    stop("Both TBI and CSI are present for input ", input$input_id, "; select one verified index")
  if (length(available)) available[[1L]] else NULL
}

germline_index_identity <- function(project) {
  inputs <- Filter(function(x) x$input_role == "germline_vcf", project$inputs)
  found <- lapply(inputs, function(input) {
    path <- germline_index_file(input)
    if (!is.null(path)) list(input_id = input$input_id, path = path,
      sha256 = digest::digest(file = path, algo = "sha256", serialize = FALSE))
  })
  Filter(Negate(is.null), found)
}

germline_index_query <- function(input, plan) {
  index <- germline_index_file(input)
  if (is.null(index)) return(NULL)
  tabix <- unname(Sys.which("tabix"))
  if (!nzchar(tabix)) stop("An indexed germline VCF requires tabix in PATH for input ", input$input_id)
  signature <- readBin(input$resolved_path, "raw", n = 12L)
  gzip <- length(signature) >= 12L && identical(as.integer(signature[1:3]), c(31L,139L,8L))
  # BGZF requires a gzip extra field. Tabix validates the complete format.
  if (!gzip || !bitwAnd(as.integer(signature[[4L]]), 4L))
    stop("Invalid BGZF stream for index of input ", input$input_id)
  bed <- plan$query
  if (is.null(bed)) bed <- germline_query_ranges(c(plan$windows, plan$anchors))
  receipt <- c(list(index = basename(index)), bed$summary)
  rows <- new.env(hash = TRUE, parent = emptyenv())
  target_file <- tempfile("germline-regions-", fileext = ".bed")
  result_file <- tempfile("germline-query-")
  errors <- tempfile("germline-query-errors-")
  on.exit(unlink(c(target_file, result_file, errors)))
  flags <- "-l"
  if (nrow(bed$regions)) {
    regions <- bed$regions
    # BED needs decimal integers even for large round coordinates, which
    # write.table() can render in scientific notation.
    writeLines(sprintf("%s\t%.0f\t%.0f", regions$contig, regions$start - 1, regions$end),
      target_file, useBytes = TRUE)
    flags <- c("-R", shQuote(target_file))
  }
  started <- proc.time()[["elapsed"]]
  rc <- suppressWarnings(system2(tabix, c(flags,
    shQuote(input$resolved_path)), stdout = result_file, stderr = errors))
  if (rc != 0L)
    stop("Tabix overlap query failed for input ", input$input_id, "; verify BGZF and TBI/CSI")
  receipt$tabix_seconds <- proc.time()[["elapsed"]] - started
  receipt$returned_rows <- 0
  receipt$distinct_raw_records <- 0
  receipt$result_bytes <- unname(file.size(result_file))
  if (!nrow(bed$regions)) return(list(rows = rows, receipt = receipt))
  con <- file(result_file, open = "rt")
  on.exit(close(con), add = TRUE, after = FALSE)
  started <- proc.time()[["elapsed"]]
  repeat {
    lines <- readLines(con, 10000L, warn = FALSE)
    if (!length(lines)) break
    receipt$returned_rows <- receipt$returned_rows + length(lines)
    for (line in unique(lines)) rows[[germline_record_hash(line)]] <- TRUE
  }
  receipt$query_read_hash_seconds <- proc.time()[["elapsed"]] - started
  receipt$distinct_raw_records <- length(rows)
  list(rows = rows, receipt = receipt)
}

germline_record_hash <- function(line)
  digest::digest(line, algo = "sha256", serialize = FALSE)
