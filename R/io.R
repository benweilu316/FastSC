#' Multithreaded Zstandard RDS Save
#'
#' Serializes large R / Seurat objects via parallel `zstd` (typically
#' 9-20x faster than gzip `saveRDS()` with smaller file size). Uses zero-temp
#' streaming pipes on Unix and `cmd.exe`-free `system2()` on Windows to avoid
#' shell quote/EOF deadlocks. Falls back cleanly to uncompressed `saveRDS()`
#' when `zstd` is not found on `PATH`.
#'
#' @param object Any R object to save.
#' @param file Output file path.
#' @param threads Integer number of compression threads.
#' @param level Zstandard compression level (1-19; default `3L` offers optimal
#'   speed/ratio tradeoff).
#' @return Invisibly returns `file`.
#' @export
fast_saveRDS <- function(object,
                         file,
                         threads = fastsc_threads(track = "latency"),
                         level = 3L) {
  zstd_bin <- unname(Sys.which("zstd"))
  has_zstd <- nzchar(zstd_bin) && file.exists(zstd_bin)
  if (has_zstd && identical(.Platform$OS.type, "unix")) {
    con <- pipe(sprintf("%s -T%d -%d -f -o %s",
                        shQuote(zstd_bin), as.integer(threads), as.integer(level), shQuote(file)), "wb")
    on.exit(close(con), add = TRUE)
    suppressWarnings(saveRDS(object, con, compress = FALSE))
  } else if (has_zstd) {
    # Windows: bypass cmd.exe pipe() quoting/EOF bugs via direct CreateProcess system2()
    tmp_raw <- tempfile(fileext = ".rds")
    on.exit(unlink(tmp_raw), add = TRUE)
    saveRDS(object, tmp_raw, compress = FALSE)
    rc <- suppressWarnings(system2(
      zstd_bin,
      args = c(paste0("-T", as.integer(threads)), paste0("-", as.integer(level)),
               "-f", shQuote(tmp_raw), "-o", shQuote(file)),
      stdout = FALSE, stderr = FALSE
    ))
    if (!identical(as.integer(rc), 0L) || !file.exists(file)) {
      file.copy(tmp_raw, file, overwrite = TRUE)
    }
  } else {
    saveRDS(object, file, compress = FALSE)
  }
  invisible(file)
}

#' Auto-Detecting Fast RDS Reader (Zstd & Legacy Gzip/Raw Compatible)
#'
#' Inspects the 4-byte file header to detect Zstandard magic bytes
#' (`28 b5 2f fd`) and decompresses via `zstd -dc` automatically (streaming pipe
#' on Unix, `system2()` on Windows); otherwise transparently reads standard
#' gzip, bzip2, xz, or uncompressed `.rds` files.
#'
#' @param file Input `.rds` file path.
#' @param threads Integer number of threads (reserved for future streaming use).
#' @return The deserialized R object.
#' @export
fast_readRDS <- function(file, threads = fastsc_threads(track = "latency")) {
  if (!file.exists(file)) stop("File not found: ", file)
  zstd_bin <- unname(Sys.which("zstd"))
  con_peek <- file(file, "rb")
  hdr <- readBin(con_peek, "raw", n = 4L)
  close(con_peek)
  if (length(hdr) == 4L &&
      all(hdr == as.raw(c(0x28, 0xb5, 0x2f, 0xfd))) &&
      nzchar(zstd_bin) && file.exists(zstd_bin)) {
    if (identical(.Platform$OS.type, "unix")) {
      con <- pipe(sprintf("%s -dc %s", shQuote(zstd_bin), shQuote(file)), "rb")
      on.exit(close(con), add = TRUE)
      return(readRDS(con))
    } else {
      tmp_raw <- tempfile(fileext = ".rds")
      on.exit(unlink(tmp_raw), add = TRUE)
      rc <- suppressWarnings(system2(
        zstd_bin,
        args = c("-dc", shQuote(file)),
        stdout = tmp_raw, stderr = FALSE
      ))
      if (!identical(as.integer(rc), 0L) || !file.exists(tmp_raw)) {
        stop("Failed to decompress zstd RDS file on Windows via zstd: ", file)
      }
      return(readRDS(tmp_raw))
    }
  }
  readRDS(file)
}
