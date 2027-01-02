json_pretty_legacy <- function(value) {
  as.character(jsonlite::toJSON(value, auto_unbox = TRUE, null = "null", digits = NA, pretty = TRUE))
}

json_pretty_leaf <- function(value) {
  encode_numbers <- function(numbers) .Call(neo_json_array_cells,
    as.character(jsonlite::toJSON(numbers, null = "null", digits = NA, na = "string")),
    length(numbers))
  .Call(neo_pretty_json, value, encode_numbers)
}

# Check the jsonlite conventions for plain lists and vectors before using the
# specialized writer. Other classes and encodings continue through jsonlite.
json_pretty_compatible <- function() {
  probe <- list(object = list(text = c("</tag>", "x/y", "\\n", "\"", "\n", "\u0001", NA),
    double = c(-0, pi, 1e-08, .Machine$double.eps, NA, NaN, Inf, -Inf),
    integer = c(1L, NA_integer_), logical = c(TRUE, FALSE, NA)),
    unnamed = list(1L, NULL), scalar = "x", empty = list(),
    empty_object = stats::setNames(list(), character()), empty_vector = numeric())
  identical(json_pretty_leaf(probe), json_pretty_legacy(probe))
}

# Retain the legacy streaming layout and cap the size of each encoded string.
# Plain ASCII leaves can use the specialized encoder, with jsonlite fallback.
json_write_chunks <- function(value, con, leaf_bytes = 8 * 1024^2, verify = FALSE,
                              fast = FALSE, fragments = NULL) {
  emit <- function(text) {
    text <- enc2utf8(text)
    # writeChar does not have portable length semantics for multibyte text.
    # Avoid raw conversion for ASCII and emit multibyte chunks as raw bytes.
    bytes <- nchar(text, type = "bytes")
    if (fast && bytes == nchar(text, type = "chars"))
      writeChar(text, con, nchars = bytes, eos = NULL, useBytes = TRUE)
    else writeBin(charToRaw(text), con)
  }
  encode <- function(x) {
    text <- if (fast) json_pretty_leaf(x)
    if (is.null(text)) text <- json_pretty_legacy(x)
    if (verify && !jsonlite::validate(text)) stop("Invalid JSON serialization")
    text
  }
  if (is.function(fragments)) return(fragments(emit, encode, leaf_bytes))
  if (inherits(fragments, "neo_json_array_fragment")) {
    if (fragments$count > 16L)
      return(json_write_array_batches(fragments$visit, emit, encode, leaf_bytes))
    # Small arrays with very large members use the same recursive formatting
    # as an ordinary list, without loading every member together.
    first <- TRUE
    emit("[\n")
    fragments$visit(function(rows) for (row in rows) {
      if (!first) emit(",\n")
      first <<- FALSE
      json_write_chunks(row, con, leaf_bytes, verify, fast)
    })
    emit("\n]")
    return(invisible(NULL))
  }
  plain <- is.list(value) && !is.object(value) && is.null(dim(value))
  if (is.null(fragments) &&
      (!plain || !length(value) || as.numeric(utils::object.size(value)) <= leaf_bytes)) {
    emit(encode(value))
    return(invisible(NULL))
  }
  labels <- names(value)
  object <- !is.null(labels)
  if (!object && length(value) > 16L) {
    return(json_write_array_batches(function(accept) accept(value), emit, encode, leaf_bytes))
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
    fragment <- if (!is.null(fragments)) fragments[[labels[[i]]]]
    json_write_chunks(value[[i]], con, leaf_bytes, verify, fast, fragment)
  }
  emit(if (object) "\n}" else "\n]")
  invisible(NULL)
}

# Keep the original 512-row boundaries across incoming checkpoint parts, then
# apply the original size-based split to each group for byte-compatible JSON.
json_write_array_batches <- function(visit, emit, encode, leaf_bytes) {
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
      text <- encode(rows)
      emit(substr(text, 2L, nchar(text) - 1L))
    }
  }
  tail_rows <- list()
  visit(function(rows) {
    if (!length(rows)) return(invisible(NULL))
    for (start in seq.int(1L, length(rows), by = 512L)) {
      end <- min(start + 511L, length(rows))
      group <- c(tail_rows, rows[seq.int(start, end)])
      if (length(group) >= 512L) {
        write_slice(group[seq_len(512L)])
        tail_rows <<- group[-seq_len(512L)]
      } else tail_rows <<- group
    }
  })
  if (length(tail_rows)) write_slice(tail_rows)
  emit("\n]")
  invisible(NULL)
}

# Read an envelope made of named arrays of records and a few small scalar or
# object fields. The bytes fed to jsonlite are bounded by the batch target
# plus one indivisible record. Keep decoded rows, not the input character
# strings or one parser tree for the complete file.
json_read_records <- function(path, array_fields = NULL, progress = function(...) NULL,
                              validate_manifest = function(...) NULL,
                              project_records = NULL) {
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
    n <- bytes <- total <- batch <- 0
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
        decoded <- parse(paste0("[", paste(rows[seq_len(n)], collapse = ","), "]"))
        part <- if (is.null(project_records)) decoded else project_records(field, decoded)
        if (length(part)) batches[[length(batches) + 1L]] <- part
        batch <- batch + 1L
        total <- total + n
        if (end || batch %% 64L == 0L) progress(field, total)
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
