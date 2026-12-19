#' Ultra-Fast Multithreaded RDS Save (40-Core Zero-Copy Slab-Parallel FSCR v2)
#'
#' Serializes large R / Seurat objects at extreme speed with three formats:
#' * `format = "fastsc"` (default): Native C++17 **FSCR v2** engine. Extracts
#'   large non-object atomic vectors (`>= 1 MiB`, such as `dgCMatrix` `@i`/`@x`,
#'   `scale.data`, and PCA/Harmony embeddings) zero-copy into a slab table so
#'   R's single-threaded `R_Serialize()` runs on `< 1%` of the object skeleton,
#'   while all large vectors are compressed **directly from R heap memory** in
#'   parallel across up to 40 cores with Zstandard (or portable zlib fallback).
#'   Preserves every R / Seurat v4/v5 / S4 / Assay5 object bit-exact
#'   (`identical(orig, loaded) == TRUE`).
#' * `format = "zstd"`: Single-stream `zstd -T` pipe wrapping standard RDS
#'   (readable via `fast_readRDS()` or `zstd -dc file.rds | ...`).
#' * `format = "rds"`: Standard uncompressed base `saveRDS()`.
#'
#' @param object Any R / Seurat / SingleCellExperiment object to save.
#' @param file Output file path.
#' @param threads Integer number of compression threads.
#' @param level Compression level (1-19 for Zstd; default `3L` gives best
#'   speed/ratio tradeoff, `1L` maximizes raw throughput).
#' @param format Serialization container: `"fastsc"` (default, 40-core zero-copy
#'   parallel read + write), `"zstd"` (legacy single-stream zstd RDS), or `"rds"`.
#' @param slab_min_bytes Minimum vector byte size eligible for zero-copy parallel
#'   slab extraction in `"fastsc"` mode (default `1048576`, i.e., 1 MiB).
#' @return Invisibly returns `file`.
#' @export
fast_saveRDS <- function(object,
                         file,
                         threads = fastsc_threads(track = "latency"),
                         level = 3L,
                         format = c("fastsc", "gzip", "zstd", "rds"),
                         slab_min_bytes = 1048576) {
  format <- match.arg(format)
  file <- path.expand(file)
  if (identical(format, "fastsc")) {
    fast_save_fscr_cpp(
      obj            = object,
      file           = file,
      level          = as.integer(level),
      n_threads      = as.integer(threads),
      slab_min_bytes = as.numeric(slab_min_bytes)
    )
    return(invisible(file))
  }
  if (identical(format, "gzip")) {
    if (!dir.exists(dirname(file))) {
      stop("Output directory does not exist: ", dirname(file))
    }
    if (identical(.Platform$OS.type, "unix")) {
      pigz_bin  <- unname(Sys.which("pigz"))
      igzip_bin <- unname(Sys.which("igzip"))
      comp_cmd <- if (nzchar(pigz_bin) && file.exists(pigz_bin)) {
        sprintf("%s -c -p %d -1 > %s", shQuote(pigz_bin), max(1L, min(8L, as.integer(threads))), shQuote(file))
      } else if (nzchar(igzip_bin) && file.exists(igzip_bin)) {
        sprintf("%s -c -1 > %s", shQuote(igzip_bin), shQuote(file))
      } else {
        ""
      }
      if (nzchar(comp_cmd)) {
        con <- pipe(comp_cmd, "wb")
        on.exit(close(con), add = TRUE)
        suppressWarnings(base::saveRDS(object, con, compress = FALSE))
        return(invisible(file))
      }
    }
    base::saveRDS(object, file, compress = "gzip")
    return(invisible(file))
  }
  if (identical(format, "rds")) {
    base::saveRDS(object, file, compress = FALSE)
    return(invisible(file))
  }

  zstd_bin <- unname(Sys.which("zstd"))
  has_zstd <- nzchar(zstd_bin) && file.exists(zstd_bin)
  if (has_zstd && identical(.Platform$OS.type, "unix")) {
    con <- pipe(sprintf("%s -T%d -%d -f -o %s",
                        shQuote(zstd_bin), as.integer(threads), as.integer(level), shQuote(file)), "wb")
    on.exit(close(con), add = TRUE)
    suppressWarnings(base::saveRDS(object, con, compress = FALSE))
  } else if (has_zstd) {
    tmp_raw <- tempfile(fileext = ".rds")
    on.exit(unlink(tmp_raw), add = TRUE)
    base::saveRDS(object, tmp_raw, compress = FALSE)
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
    base::saveRDS(object, file, compress = FALSE)
  }
  invisible(file)
}

#' Auto-Detecting Ultra-Fast RDS Reader (FSCR v2/v1, Legacy Gzip via igzip/pigz, Zstd & Raw)
#'
#' Inspects the 4-byte file header to select the fastest exact reader:
#' 1. `"FSCR"` (`46 53 43 52`): Native C++17 **FSCR v2** (40-core direct-to-R-heap
#'    parallel decompression + zero intermediate slab buffer + parallel page
#'    faulting) and full backwards compatibility with **FSCR v1** files.
#' 2. Legacy Zstd (`28 b5 2f fd`): Streaming `zstd -dc` decompression.
#' 3. Legacy Gzip (`1f 8b`, **all existing `.rds` files saved by base R!**):
#'    On Unix, automatically streams through **`igzip -dc`** (Intel ISA-L SIMD)
#'    or **`pigz -dc`** when installed (faster with zero file re-saving!).
#' 4. Uncompressed / bzip2 / xz: Transparent fallback to `base::readRDS()`.
#'
#' @param file Input `.rds` (or `.fscr`) file path.
#' @param threads Integer number of decompression threads for `"FSCR"` files.
#' @return The exact deserialized R object.
#' @export
fast_readRDS <- function(file, threads = fastsc_threads(track = "latency")) {
  file <- path.expand(file)
  if (!file.exists(file)) stop("File not found: ", file)
  con_peek <- file(file, "rb")
  hdr <- readBin(con_peek, "raw", n = 4L)
  close(con_peek)

  # 1. FastSC native 40-core block/slab-parallel binary RDS ("FSCR" v1 & v2)
  if (length(hdr) == 4L &&
      all(hdr == as.raw(c(0x46, 0x53, 0x43, 0x52)))) {
    return(fast_read_fscr_cpp(file, n_threads = as.integer(threads)))
  }

  # 2. Legacy single-stream Zstandard RDS (28 b5 2f fd)
  if (length(hdr) == 4L &&
      all(hdr == as.raw(c(0x28, 0xb5, 0x2f, 0xfd)))) {
    zstd_bin <- unname(Sys.which("zstd"))
    if (nzchar(zstd_bin) && file.exists(zstd_bin)) {
      if (identical(.Platform$OS.type, "unix")) {
        con <- pipe(sprintf("%s -dc %s", shQuote(zstd_bin), shQuote(file)), "rb")
        on.exit(close(con), add = TRUE)
        return(base::readRDS(con))
      } else {
        tmp_raw <- tempfile(fileext = ".rds")
        on.exit(unlink(tmp_raw), add = TRUE)
        rc <- suppressWarnings(system2(
          zstd_bin, args = c("-dc", shQuote(file)), stdout = tmp_raw, stderr = FALSE
        ))
        if (!identical(as.integer(rc), 0L) || !file.exists(tmp_raw)) {
          stop("Failed to decompress zstd RDS file on Windows via zstd: ", file)
        }
        return(base::readRDS(tmp_raw))
      }
    }
  }

  # 3. Legacy Gzip RDS (1f 8b) -> accelerate ALL existing base-R .rds files via igzip / pigz!
  if (length(hdr) >= 2L &&
      hdr[1L] == as.raw(0x1f) && hdr[2L] == as.raw(0x8b) &&
      identical(.Platform$OS.type, "unix")) {
    igzip_bin <- unname(Sys.which("igzip"))
    pigz_bin  <- unname(Sys.which("pigz"))
    decomp_cmd <- if (nzchar(igzip_bin) && file.exists(igzip_bin)) {
      sprintf("%s -dc %s", shQuote(igzip_bin), shQuote(file))
    } else if (nzchar(pigz_bin) && file.exists(pigz_bin)) {
      sprintf("%s -dc -p 2 %s", shQuote(pigz_bin), shQuote(file))
    } else {
      ""
    }
    if (nzchar(decomp_cmd)) {
      con <- pipe(decomp_cmd, "rb")
      on.exit(close(con), add = TRUE)
      return(base::readRDS(con))
    }
  }

  base::readRDS(file)
}
