test_that("release checks trust stable numeric versions only", {
  skip_if_not_installed("jsonlite")
  parse <- function(body, status = 200L)
    FastSC:::.fastsc_latest_release(list(status_code = status, content = charToRaw(body)))
  good <- '{"tag_name":"v4.0.10","draft":false,"prerelease":false}'
  expect_identical(parse(good), "4.0.10")
  expect_null(parse(good, 403L))
  expect_null(parse(good, 503L))
  expect_null(parse("offline"))
  expect_null(parse('{"tag_name":"v4.0.10"}'))
  expect_null(parse(sub('"draft":false', '"draft":true', good, fixed = TRUE)))
  expect_null(parse(sub('"prerelease":false', '"prerelease":true', good, fixed = TRUE)))
  expect_null(parse(sub("v4.0.10", "v4.0.10-rc.1", good, fixed = TRUE)))
  expect_null(parse(sub("v4.0.10", "other", good, fixed = TRUE)))
})

test_that("a newer stable version is announced at most once per cache window", {
  cache <- tempfile("fastsc-release-")
  on.exit(unlink(cache))
  requests <- 0L
  fetch <- function(done, active) {
    requests <<- requests + 1L
    done("4.0.10")
  }
  check <- function(version, enabled = TRUE)
    FastSC:::.fastsc_start_update(version, cache, function() enabled, fetch)
  expect_silent(check("4.0.2", FALSE))
  expect_identical(requests, 0L)
  expect_silent(check("4.0.10"))
  expect_silent(check("4.0.11"))
  expect_identical(requests, 1L)
  expect_message(check("4.0.2"), "FastSC.*4[.]0[.]2.*4[.]0[.]10")
  expect_silent(check("4.0.2"))
  expect_identical(requests, 1L)
  expect_true(FastSC:::.fastsc_cached_release(cache)$seen)
  expect_null(FastSC:::.fastsc_cached_release(cache, file.mtime(cache) + 86401))
  writeLines("corrupt", cache)
  expect_message(check("4.0.2"), "FastSC")
  expect_identical(requests, 2L)
})

test_that("missing results and stale callbacks leave analyses alone", {
  cache <- tempfile("fastsc-release-")
  on.exit(unlink(cache))
  active <- TRUE
  check <- function(request)
    FastSC:::.fastsc_start_update("4.0.2", cache, function() active, request)
  expect_silent(check(function(done, active) done(NULL)))
  expect_false(file.exists(cache))
  late <- NULL
  expect_silent(check(function(done, active) late <<- done))
  active <- FALSE
  expect_silent(late("4.0.3"))
  expect_false(file.exists(cache))
  before <- getOption("fastsc.check_updates")
  on.exit(options(fastsc.check_updates = before), add = TRUE)
  options(fastsc.check_updates = FALSE)
  expect_false(FastSC:::.fastsc_updates_enabled())
  expect_silent(FastSC:::.fastsc_schedule_update())
  if (!interactive()) {
    options(fastsc.check_updates = TRUE)
    expect_false(FastSC:::.fastsc_updates_enabled())
  }
})
