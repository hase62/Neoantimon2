# Apply a projection as records are encoded, without a second list of records.
canonical_projection <- function(records, project) {
  structure(list(records = records, project = project), class = "neo_canonical_projection")
}

canonical_array_stream <- function(visit) {
  structure(list(visit = visit), class = "neo_canonical_array_stream")
}

canonical_write <- function(x, path, infra = FALSE) {
  encode <- if (infra) infra_canonical_bytes else canonical_bytes

  write_value <- function(value, out, root = FALSE) {
    projected <- inherits(value, "neo_canonical_projection")
    streamed <- inherits(value, "neo_canonical_array_stream")
    if (!projected && !streamed && (!is.list(value) ||
        (!root && utils::object.size(value) < 256 * 1024))) {
      writeBin(charToRaw(encode(value)), out)
      return(invisible(NULL))
    }
    records <- if (projected) value$records else if (!streamed) value
    keys <- if (!is.null(names(records))) canonical_object_keys(names(records))
    order <- if (is.null(keys)) seq_along(records) else keys$order
    tag <- if (is.null(keys)) "A" else "O"

    # The prefix needs the exact encoded size. Spool the container payload
    # before emitting it. Memory holds one record and one bounded buffer.
    spool <- tempfile("neo-canonical-")
    on.exit(unlink(spool), add = TRUE)
    payload <- file(spool, "w+b")
    on.exit(close(payload), add = TRUE, after = FALSE)
    buffer <- character(256L)
    count <- 0L
    bytes <- 0
    flush_buffer <- function() {
      if (count) writeBin(charToRaw(paste0(buffer[seq_len(count)], collapse = "")), payload)
      count <<- 0L
      bytes <<- 0
    }
    append <- function(piece) {
      size <- nchar(piece, type = "bytes")
      if (count == length(buffer) || bytes + size > 1024^2) flush_buffer()
      if (size > 1024^2) writeBin(charToRaw(piece), payload) else {
        count <<- count + 1L
        buffer[[count]] <<- piece
        bytes <<- bytes + size
      }
    }
    append_record <- function(record) {
      if (inherits(record, c("neo_canonical_projection", "neo_canonical_array_stream")) ||
          (is.list(record) && utils::object.size(record) >= 256 * 1024)) {
        flush_buffer()
        write_value(record, payload)
      } else append(encode(record))
    }
    if (streamed) value$visit(append_record) else for (i in order) {
      if (!is.null(keys)) append(encode(keys$names[[i]]))
      record <- records[[i]]
      append_record(if (projected) value$project(record) else record)
    }
    flush_buffer()
    flush(payload)
    size <- file.size(spool)
    writeBin(charToRaw(paste0(tag, sprintf("%.0f", size), ":")), out)
    seek(payload, 0, origin = "start", rw = "read")
    repeat {
      block <- readBin(payload, "raw", n = 1024^2)
      if (!length(block)) break
      writeBin(block, out)
    }
    invisible(NULL)
  }

  out <- file(path, "wb")
  on.exit(close(out), add = TRUE)
  write_value(x, out, root = TRUE)
  invisible(path)
}

infra_stream_hash <- function(x) {
  path <- tempfile("neo-identity-")
  on.exit(unlink(path))
  canonical_write(x, path, infra = TRUE)
  digest::digest(file = path, algo = "sha256", serialize = FALSE)
}
