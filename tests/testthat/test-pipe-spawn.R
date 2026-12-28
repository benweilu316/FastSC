test_that("Unix RDS pipes round-trip through gzip with literal file arguments", {
  skip_on_os("windows")
  gzip <- unname(Sys.which("gzip"))
  skip_if(!nzchar(gzip), "gzip is unavailable")
  path <- tempfile("pipe round trip ", fileext = ".rds")
  on.exit(unlink(path), add = TRUE)

  # Cross the 4 MiB pipe buffer boundary without depending on random data.
  value <- list(label = "pipe", bytes = raw(4 * 1024^2 + 17L))
  value$bytes[length(value$bytes)] <- as.raw(137L)
  FastSC:::fast_write_pipe_rds_cpp(value, gzip, "-c", path)
  expect_identical(base::readRDS(path), value)
  expect_identical(
    FastSC:::fast_read_pipe_rds_cpp(gzip, c("-dc", path), path), value
  )
})

test_that("Missing Unix codecs leave the original RDS and no temporary files", {
  skip_on_os("windows")
  folder <- tempfile("spawn-failure-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  path <- file.path(folder, "original.rds")
  missing_codec <- file.path(folder, "no-such-codec")
  base::saveRDS("original", path)
  expect_error(FastSC:::fast_write_pipe_rds_cpp("new", missing_codec, "-c", path))
  expect_error(FastSC:::fast_read_pipe_rds_cpp(missing_codec, c("-dc", path), path))
  expect_identical(base::readRDS(path), "original")
  expect_identical(list.files(folder, all.files = TRUE, no.. = TRUE), "original.rds")
})

test_that("A valid RDS payload does not hide a failing Unix decompressor", {
  skip_on_os("windows")
  sh <- unname(Sys.which("sh"))
  skip_if(!nzchar(sh) || !nzchar(Sys.which("cat")), "POSIX sh and cat are required")
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  base::saveRDS(1:5, path, compress = FALSE)
  args <- c("-c", 'cat "$1"; exit 9', "reader", path)
  expect_error(FastSC:::fast_read_pipe_rds_cpp(sh, args, path), "exited with code 9")
})
