# Stream plain list containers while delegating every leaf's JSON semantics to
# jsonlite. This changes whitespace for large files, never scientific values.
json_write_chunks <- function(value, con, leaf_bytes = 8 * 1024^2, verify = FALSE) {
  emit <- function(text) writeBin(charToRaw(enc2utf8(text)), con)
  encode <- function(x) {
    text <- jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", digits = NA, pretty = TRUE)
    if (verify && !jsonlite::validate(text)) stop("Invalid JSON serialization")
    text
  }
  plain <- is.list(value) && !is.object(value) && is.null(dim(value))
  if (!plain || !length(value) || as.numeric(utils::object.size(value)) <= leaf_bytes) {
    emit(as.character(encode(value)))
    return(invisible(NULL))
  }
  labels <- names(value)
  object <- !is.null(labels)
  if (!object && length(value) > 16L) {
    emit("[\n")
    first <- TRUE
    write_slice <- function(rows) {
      if (length(rows) > 1L && as.numeric(utils::object.size(rows)) > leaf_bytes) {
        mid <- length(rows) %/% 2L
        write_slice(rows[seq_len(mid)])
        write_slice(rows[seq.int(mid + 1L, length(rows))])
      } else {
        if (!first) emit(",\n")
        first <<- FALSE
        text <- as.character(encode(rows))
        emit(substr(text, 2L, nchar(text) - 1L))
      }
    }
    for (start in seq.int(1L, length(value), by = 512L))
      write_slice(value[seq.int(start, min(start + 511L, length(value)))])
    emit("\n]")
    return(invisible(NULL))
  }
  emit(if (object) "{\n" else "[\n")
  for (i in seq_along(value)) {
    if (i > 1L) emit(",\n")
    if (object) {
      label <- labels[[i]]
      # jsonlite uses one-based positions for unnamed members of named lists.
      if (is.na(label) || !nzchar(label)) label <- as.character(i)
      emit(as.character(jsonlite::toJSON(label, auto_unbox = TRUE)))
      emit(": ")
    }
    json_write_chunks(value[[i]], con, leaf_bytes, verify)
  }
  emit(if (object) "\n}" else "\n]")
  invisible(NULL)
}

# Read an envelope made of named arrays of records and a few small scalar or
# object fields. The bytes fed to jsonlite are bounded by the batch target
# plus one indivisible record. Keep decoded rows, not the input character
# strings or one parser tree for the complete file.
json_read_records <- function(path, array_fields = NULL, progress = function(...) NULL,
                              validate_manifest = function(...) NULL) {
  reader <- .Call(neo_json_open, path)
  on.exit(.Call(neo_json_close, reader))
  next_token <- function(value = FALSE) .Call(neo_json_next, reader, value)
  require_token <- function(token, expected) {
    if (!identical(token, expected)) stop("Invalid JSON record stream: expected ", expected)
  }
  parse <- function(text) jsonlite::fromJSON(text, simplifyVector = FALSE)
  read_array <- function(field) {
    batches <- list()
    rows <- character(512L)
    n <- bytes <- total <- 0
    record <- next_token(TRUE)
    if (identical(record, "]")) return(list())
    repeat {
      if (is.null(record) || !startsWith(record, "{"))
        stop("Invalid JSON record in ", field)
      n <- n + 1L
      rows[[n]] <- record
      bytes <- bytes + nchar(record, type = "bytes")
      end <- identical(delimiter <- next_token(), "]")
      if (end || n == length(rows) || bytes >= 4 * 1024^2) {
        batches[[length(batches) + 1L]] <- parse(paste0("[", paste(rows[seq_len(n)],
          collapse = ","), "]"))
        total <- total + n
        if (end || length(batches) %% 64L == 0L) progress(field, total)
        n <- bytes <- 0
      }
      if (end) break
      require_token(delimiter, ",")
      record <- next_token(TRUE)
    }
    unlist(batches, recursive = FALSE, use.names = FALSE)
  }
  if (is.null(array_fields)) {
    require_token(next_token(), "[")
    result <- read_array("records")
  } else {
    require_token(next_token(), "{")
    result <- list()
    repeat {
      key <- next_token(TRUE)
      if (is.null(key) || !startsWith(key, '"')) stop("Invalid JSON envelope key")
      field <- parse(key)
      if (field %in% names(result)) stop("Duplicate JSON envelope key: ", field)
      require_token(next_token(), ":")
      result[field] <- list(if (field %in% array_fields) {
        require_token(next_token(), "[")
        read_array(field)
      } else {
        if (field != "run_manifest") stop("Unknown runtime snapshot field: ", field)
        manifest <- parse(next_token(TRUE))
        validate_manifest(manifest)
        manifest
      })
      delimiter <- next_token()
      if (identical(delimiter, "}")) break
      require_token(delimiter, ",")
    }
  }
  if (!is.null(next_token())) stop("Trailing bytes after JSON record stream")
  result
}

# Equivalent to the existing jsonlite round trip, without joining a whole graph
# into one character string. Parent list shape and order are retained.
json_plain_chunks <- function(value, leaf_bytes = 8 * 1024^2) {
  plain <- is.list(value) && !is.object(value) && is.null(dim(value))
  if (!plain || !length(value) || as.numeric(utils::object.size(value)) <= leaf_bytes)
    return(jsonlite::fromJSON(jsonlite::toJSON(value, auto_unbox = TRUE,
      null = "null", digits = NA), simplifyVector = FALSE))
  labels <- names(value)
  if (is.null(labels) && length(value) > 16L) {
    size <- min(512L, ceiling(length(value) / 2))
    slices <- seq.int(1L, length(value), by = size)
    return(unlist(lapply(slices, function(start)
      json_plain_chunks(value[seq.int(start, min(start + size - 1L, length(value)))], leaf_bytes)),
      recursive = FALSE, use.names = FALSE))
  }
  out <- lapply(value, json_plain_chunks, leaf_bytes = leaf_bytes)
  if (!is.null(labels)) {
    missing <- is.na(labels) | !nzchar(labels)
    labels[missing] <- as.character(which(missing))
    names(out) <- labels
  }
  out
}
