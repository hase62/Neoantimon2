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
  targets <- c(plan$windows, plan$anchors)
  receipt <- list(index = basename(index), query_intervals = length(targets))
  rows <- new.env(hash = TRUE, parent = emptyenv())
  target_file <- tempfile("germline-regions-", fileext = ".bed")
  result_file <- tempfile("germline-query-")
  errors <- tempfile("germline-query-errors-")
  on.exit(unlink(c(target_file, result_file, errors)))
  flags <- "-l"
  if (length(targets)) {
    bed <- do.call(rbind, lapply(targets, function(x)
      data.frame(contig = x$contig, begin = x$start - 1, end = x$end)))
    bed <- unique(bed)
    bed <- bed[order(bed$contig, bed$begin, bed$end, method = "radix"), , drop = FALSE]
    utils::write.table(bed, target_file, quote = FALSE, sep = "\t", row.names = FALSE,
      col.names = FALSE)
    flags <- c("-R", shQuote(target_file))
  }
  rc <- suppressWarnings(system2(tabix, c(flags,
    shQuote(input$resolved_path)), stdout = result_file, stderr = errors))
  if (rc != 0L)
    stop("Tabix overlap query failed for input ", input$input_id, "; verify BGZF and TBI/CSI")
  if (!length(targets)) return(list(rows = rows, receipt = receipt))
  con <- file(result_file, open = "rt")
  on.exit(close(con), add = TRUE, after = FALSE)
  repeat {
    lines <- readLines(con, 10000L, warn = FALSE)
    if (!length(lines)) break
    for (line in lines) rows[[germline_record_hash(line)]] <- TRUE
  }
  receipt$distinct_raw_records <- length(rows)
  list(rows = rows, receipt = receipt)
}

germline_record_hash <- function(line)
  digest::digest(line, algo = "sha256", serialize = FALSE)
