# Temporary assertion storage for the large Phase projection. This is not a
# checkpoint: only the validated Phase output is durable. An R API requesting
# all Events still receives the same ordinary R records.
phase_assertion_should_spool <- function(rows) {
  mode <- Sys.getenv("NEO_PHASE_ASSERTION_STORAGE", unset = "auto")
  if (!mode %in% c("auto", "sqlite", "memory"))
    stop("NEO_PHASE_ASSERTION_STORAGE must be auto, sqlite or memory")
  if (mode == "sqlite") return(length(rows) > 0L)
  if (mode == "memory") return(FALSE)
  if (length(rows) <= 16L) return(FALSE)
  threshold <- min(512 * 1024^2, max(64 * 1024^2, 8 * wgs_memory_budget()$byte_batch))
  as.numeric(utils::object.size(rows)) > threshold
}

phase_assertion_close <- function(store) {
  if (!inherits(store, "neo_phase_assertions")) return(invisible(NULL))
  if (!is.null(store$db) && DBI::dbIsValid(store$db)) DBI::dbDisconnect(store$db)
  store$db <- NULL
  store$page <- NULL
  if (!is.null(store$path)) unlink(store$path)
  store$path <- NULL
  invisible(NULL)
}

phase_assertion_spool <- function(rows, tick) {
  path <- tempfile("neo-phase-assertions-", fileext = ".sqlite")
  store <- new.env(parent = emptyenv())
  class(store) <- "neo_phase_assertions"
  store$path <- path
  store$db <- NULL
  store$page <- NULL
  store$count <- length(rows)
  done <- FALSE
  on.exit(if (!done) phase_assertion_close(store), add = TRUE)
  reg.finalizer(store, phase_assertion_close, onexit = TRUE)
  store$db <- DBI::dbConnect(RSQLite::SQLite(), path)
  DBI::dbExecute(store$db, "PRAGMA cache_size=-8192")
  DBI::dbExecute(store$db, "PRAGMA temp_store=FILE")
  # This file is disposable and never a completed checkpoint. A failed stage
  # recomputes it before committing the validated Phase JSON.
  DBI::dbExecute(store$db, "PRAGMA synchronous=OFF")
  DBI::dbGetQuery(store$db, "PRAGMA journal_mode=MEMORY")
  DBI::dbExecute(store$db, "CREATE TABLE assertions (ordinal INTEGER PRIMARY KEY, payload BLOB NOT NULL)")
  total <- 0
  store$byte_limit <- min(4 * 1024^2, max(65536, wgs_memory_budget()$byte_batch / 8))
  ordinals <- integer()
  values <- list()
  bytes <- 0
  flush <- function() {
    if (!length(ordinals)) return(invisible(NULL))
    DBI::dbWithTransaction(store$db, DBI::dbAppendTable(store$db, "assertions",
      data.frame(ordinal = ordinals, payload = I(values))))
    ordinals <<- integer()
    values <<- list()
    bytes <<- 0
    invisible(NULL)
  }
  for (i in seq_along(rows)) {
    a <- phase_event_assertions(rows[[i]])
    total <- total + length(a)
    tick(i, list(events_processed = i, assertions = total))
    payload <- serialize(a, NULL, version = 3L)
    if (length(ordinals) && (length(ordinals) >= 128L || bytes + length(payload) > store$byte_limit))
      flush()
    ordinals <- c(ordinals, i)
    values[[length(values) + 1L]] <- payload
    bytes <- bytes + length(payload)
  }
  flush()
  store$total <- total
  done <- TRUE
  store
}

phase_assertion_get <- function(assertions, i) {
  if (!inherits(assertions, "neo_phase_assertions")) return(assertions[[i]])
  if (length(i) != 1L || is.na(i) || i < 1L || i > assertions$count || i != floor(i))
    stop("Invalid Phase assertion ordinal")
  page <- assertions$page
  if (is.null(page) || i < page$first || i > page$last) {
    sizes <- DBI::dbGetQuery(assertions$db, paste("SELECT ordinal, length(payload) AS bytes",
      "FROM assertions WHERE ordinal >= ? ORDER BY ordinal LIMIT 128"), params = list(i))
    if (!nrow(sizes) || sizes$ordinal[[1L]] != i || anyNA(sizes$bytes) || any(sizes$bytes < 1))
      stop("Invalid Phase assertion inventory")
    end <- 1L
    bytes <- sizes$bytes[[1L]]
    while (end < nrow(sizes) && bytes + sizes$bytes[[end + 1L]] <= assertions$byte_limit) {
      end <- end + 1L
      bytes <- bytes + sizes$bytes[[end]]
    }
    last <- sizes$ordinal[[end]]
    data <- DBI::dbGetQuery(assertions$db, paste("SELECT ordinal, payload FROM assertions",
      "WHERE ordinal >= ? AND ordinal <= ? ORDER BY ordinal"), params = list(i, last))
    if (!identical(as.integer(data$ordinal), seq.int(as.integer(i), as.integer(last))) ||
        !identical(as.double(lengths(data$payload)), as.double(sizes$bytes[seq_len(end)])))
      stop("Invalid Phase assertion page")
    page <- list(first = i, last = last, values = lapply(as.list(data$payload), unserialize))
    assertions$page <- page
  }
  page$values[[i - page$first + 1L]]
}

phase_assertion_subset <- function(assertions, indices) {
  if (is.null(assertions)) return(NULL)
  if (!inherits(assertions, "neo_phase_assertions")) return(assertions[indices])
  lapply(indices, function(i) phase_assertion_get(assertions, i))
}
