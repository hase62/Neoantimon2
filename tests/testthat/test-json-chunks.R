test_that("chunked JSON preserves nested jsonlite value semantics", {
  values <- list(NULL, list(), structure(list(), names=character()),
    list(a=1L, 2, absent=NULL, missing=NA_real_, zero=0, fraction=0.123456789012345),
    list(text="quote \" slash \\ newline\n日本語", logical=c(TRUE,FALSE,NA),
      numeric=c(0,NA,Inf,-Inf,NaN), one=list("x"), empty=character()),
    setNames(list(1,2,3),c(NA,"","x")),
    list(frame=data.frame(x=c(1,NA),y=c("a","b")), matrix=matrix(1:4,2),
      date=as.Date("2026-10-30"), raw=as.raw(0:3)),
    list(events=rep(list(list(id="event", evidence=list(vaf=.2, counts=NULL))), 10),
      origins=list(list(source_event_ids=list("event")))))
  for (value in values) {
    expected <- jsonlite::fromJSON(jsonlite::toJSON(value,auto_unbox=TRUE,
      null="null",digits=NA,pretty=TRUE),simplifyVector=FALSE)
    f <- tempfile();con <- file(f,"wb")
    Neoantimon2:::json_write_chunks(value,con,leaf_bytes=1)
    close(con)
    expect_identical(jsonlite::read_json(f),expected)
    expect_identical(Neoantimon2:::json_plain_chunks(value,leaf_bytes=1),expected)
    unlink(f)
  }
})

test_that("large atomic JSON retains validation and old destination on failure", {
  f <- tempfile();on.exit(unlink(f))
  Neoantimon2:::atomic_json(list(old=TRUE),f)
  # Repeated strings keep the fixture cheap while object.size selects streaming.
  value <- rep(list(list(payload=paste(rep("x",8192),collapse=""), vaf=.2)),9000)
  expect_gt(as.numeric(object.size(value)),64*1024^2)
  expect_error(Neoantimon2:::atomic_json(value, f,
    before_rename = function(...) stop("injected"), fast = TRUE), "injected")
  expect_identical(jsonlite::read_json(f),list(old=TRUE))
  Neoantimon2:::atomic_json(value, f, fast = TRUE)
  expect_identical(jsonlite::read_json(f),value)
  expect_identical(Neoantimon2:::external_plain(value),value)
})

test_that("specialized JSON leaves match jsonlite bytes", {
  ns <- asNamespace("Neoantimon2")
  value <- list(text = c(vapply(1:127, intToUtf8, ""), "</script>", "a/b", NA),
    numeric = c(-0, pi, .Machine$double.eps, .Machine$double.xmin,
      .Machine$double.xmax, 1.2e-295, 0.999999999999999, NA, NaN, Inf, -Inf),
    integer = c(-2147483647L, NA_integer_, 2L),
    nested = list(list(optional = NULL, counts = c(1, 2)), c(NA, TRUE, FALSE)),
    empty = list(list(), structure(list(), names = character()), character()))
  expect_type(ns$json_pretty_leaf(value), "character")
  expect_identical(ns$json_pretty_leaf(value), ns$json_pretty_legacy(value))
  for (special in list("日本語", as.Date("2026-12-26"), I(1), matrix(1:4, 2),
      data.frame(id = "sample"), setNames(list(1, 2), c("x", "x")),
      setNames(list(1, 2), c(NA, "")))) {
    expect_null(ns$json_pretty_leaf(list(special)))
  }
})

test_that("specialized and fallback leaves share the legacy chunk layout", {
  ns <- asNamespace("Neoantimon2")
  rows <- lapply(seq_len(530L), function(i)
    list(id = i, seq = "ACDEF", score = i / 31L, pairs = list(c(1L, 2L), NULL)))
  rows[[410]]$note <- paste0(intToUtf8(c(26085L, 26412L, 35486L)), " </tag>")
  value <- list(candidates = rows, events = list(list(event = "record")), extra = NULL)
  encode <- function(fast) {
    path <- tempfile()
    on.exit(unlink(path))
    con <- file(path, "wb")
    tryCatch(ns$json_write_chunks(value, con, leaf_bytes = 30000L, verify = TRUE, fast = fast),
      finally = close(con))
    bytes <- readBin(path, "raw", file.info(path)$size)
    expect_true(jsonlite::validate(rawToChar(bytes)))
    bytes
  }
  expect_identical(encode(TRUE), encode(FALSE))
})
