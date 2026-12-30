test_that("PE counting is opt-in and kept separate from stock STAR", {
  opts <- list(sample_id="toy", r1="R1.fq", r2="R2.fq", genome_dir="index",
               whitelist="barcodes", out_dir="fresh", dry_run=TRUE)
  dr <- function() do.call(fastsc_starsolo, opts)
  expect_true("10x_5p_r2" %in% dr()$args)
  expect_false("--pe-mate-rescue" %in% dr()$args)
  opts$pe_mate_rescue <- TRUE
  expect_error(dr(), "10x_5p_pe")
  opts$chemistry <- "10x_5p_pe"
  opts$star_bin <- ""
  expect_error(dr(), "star_bin")
  opts$star_bin <- "with spaces/engine"
  expect_true(all(c("--pe-mate-rescue", opts$star_bin) %in% dr()$args))
  opts$pe_mate_rescue <- NA
  expect_error(dr(), "TRUE or FALSE")
  opts$pe_mate_rescue <- c(TRUE, FALSE)
  expect_error(dr(), "TRUE or FALSE")
  opts$pe_mate_rescue <- TRUE
  opts$features <- "Gene"
  expect_error(dr(), "GeneFull_Ex50pAS")
  opts$pe_mate_rescue <- FALSE
  expect_false("--pe-mate-rescue" %in% dr()$args)
  for (f in c("star-2.7.11b-pe.patch", "rebuild.sh", "STAR-LICENSE.txt"))
    expect_true(nzchar(system.file("patches", f, package="FastSC")))
})
test_that("the PE wrapper fails closed for a mismatched engine", {
  skip_if_not(identical(Sys.info()[["sysname"]], "Linux"))
  td <- tempfile("enginecheck")
  dir.create(td)
  script <- system.file("scripts", "fastsc_align.sh", package="FastSC")
  fake <- file.path(td, "old")
  writeLines(c("#!/bin/sh", "# FASTSC_PE_MATE_RESCUE", "echo 2.7.11b"), fake)
  Sys.chmod(fake, "0755")
  out <- file.path(td, "out")
  args <- c(script, "--id", "toy", "--r1", "r1", "--r2", "r2", "--genome", "idx",
            "--whitelist", "wl", "--outdir", out, "--chemistry", "10x_5p_pe",
            "--star-bin", fake, "--pe-mate-rescue")
  rc <- system2("bash", shQuote(args), stdout=FALSE, stderr=FALSE)
  expect_identical(rc, 2L)
  expect_false(dir.exists(out))
})
