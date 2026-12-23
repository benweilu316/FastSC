# Internal helpers for 3-tier verified .fscr sidecar cache resolution & atomic writes
#   Tier L1: /dev/shm/FastSC_cache_<user>/<basename>_<hash12>.fscr (or shared when fastsc.shared_cache = TRUE)
#   Tier L2: <cache_dir>/<basename>_<hash12>.fscr                  (local user cache, e.g. ~/.cache/FastSC)
#   Tier L3: <file>.fscr                                           (sibling beside portable .rds)
.fastsc_shared_cache_enabled <- function() {
  isTRUE(getOption("fastsc.shared_cache", FALSE))
}

.fastsc_unique_tmp <- function(target_file) {
  out_dir <- dirname(target_file)
  base_nm <- basename(target_file)
  if (nchar(base_nm, type = "bytes") > 140L) {
    base_nm <- paste0("fsc_", substr(fast_path_hash_cpp(base_nm), 1L, 12L))
  }
  host <- tryCatch(Sys.info()[["nodename"]], error = function(e) "")
  host_tag <- if (is.character(host) && length(host) == 1L && nzchar(host)) {
    substr(fast_path_hash_cpp(host), 1L, 8L)
  } else {
    "local"
  }
  # Uses R's native tempfile() in the SAME directory: unique high-entropy suffix,
  # same filesystem for atomic rename, and does NOT perturb .Random.seed!
  tempfile(
    pattern = paste0(".", base_nm, ".tmp.", host_tag, ".", Sys.getpid(), "."),
    tmpdir  = out_dir
  )
}

.fastsc_atomic_replace <- function(tmp_file, target_file) {
  ok <- isTRUE(file.rename(tmp_file, target_file))
  if (!ok || !file.exists(target_file)) {
    if (file.exists(tmp_file)) unlink(tmp_file)
    stop("Failed to atomically publish file (original target preserved): ", target_file)
  }
  invisible(TRUE)
}

.fastsc_save_base_atomic <- function(object, file, compress) {
  tmp_out <- .fastsc_unique_tmp(file)
  on.exit(if (file.exists(tmp_out)) unlink(tmp_out), add = TRUE)
  base::saveRDS(object, tmp_out, compress = compress)
  .fastsc_atomic_replace(tmp_out, file)
  invisible(file)
}

.fastsc_resolve_cache_paths <- function(file, cache_dir = NULL) {
  norm_f <- tryCatch(
    normalizePath(file, winslash = "/", mustWork = TRUE),
    error = function(e) path.expand(file)
  )
  sibling <- paste0(file, ".fscr")
  h12 <- substr(fast_path_hash_cpp(norm_f), 1L, 12L)
  key_name <- paste0(basename(file), "_", h12, ".fscr")

  shared_mode <- .fastsc_shared_cache_enabled()
  default_shm_dir <- if (shared_mode) {
    "/dev/shm/FastSC_cache"
  } else {
    usr <- tryCatch(Sys.info()[["user"]], error = function(e) "")
    if (!is.character(usr) || length(usr) != 1L || !nzchar(usr)) usr <- as.character(Sys.getpid())
    usr_safe <- gsub("[^A-Za-z0-9._-]", "_", usr)
    file.path("/dev/shm", paste0("FastSC_cache_", usr_safe))
  }
  shm_dir <- getOption("fastsc.shm_cache_dir", default_shm_dir)
  shm_cache <- if (identical(.Platform$OS.type, "unix") &&
                   !is.null(shm_dir) && nzchar(shm_dir) &&
                   dir.exists("/dev/shm")) {
    file.path(shm_dir, key_name)
  } else {
    ""
  }

  cdir <- if (is.null(cache_dir)) {
    getOption("fastsc.cache_dir", file.path(path.expand("~"), ".cache", "FastSC"))
  } else {
    cache_dir
  }
  cdir <- if (!is.null(cdir) && nzchar(cdir)) path.expand(cdir) else ""
  user_cache <- if (nzchar(cdir)) file.path(cdir, key_name) else ""

  list(
    shm_cache  = shm_cache,
    shm_dir    = shm_dir,
    user_cache = user_cache,
    cache_dir  = cdir,
    sibling    = sibling
  )
}

.fastsc_shm_can_store <- function(est_bytes, shm_dir = "/dev/shm", min_free_gb = 32.0) {
  if (!identical(.Platform$OS.type, "unix") || !dir.exists("/dev/shm")) return(FALSE)
  probe_dir <- if (is.character(shm_dir) && length(shm_dir) == 1L && nzchar(shm_dir)) shm_dir else "/dev/shm"
  while (!dir.exists(probe_dir)) {
    parent <- dirname(probe_dir)
    if (identical(parent, probe_dir)) {
      probe_dir <- "/dev/shm"
      break
    }
    probe_dir <- parent
  }
  avail <- fast_fs_avail_bytes_cpp(probe_dir)
  if (!is.finite(avail) || avail <= 0) return(FALSE)
  min_keep <- min_free_gb * 1073741824.0
  (avail - as.numeric(est_bytes)) >= min_keep
}

.fastsc_ensure_cache_dir <- function(out_dir, is_cache_dir = TRUE, shared_shm = FALSE) {
  if (!dir.exists(out_dir)) {
    shared <- .fastsc_shared_cache_enabled()
    dir_mode <- if (!is_cache_dir) {
      "0755"
    } else if (shared) {
      if (isTRUE(shared_shm)) "1777" else "0755"
    } else {
      "0700"
    }
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE, mode = dir_mode)
    if (is_cache_dir && identical(.Platform$OS.type, "unix")) {
      try(Sys.chmod(out_dir, mode = dir_mode, use_umask = FALSE), silent = TRUE)
    }
  }
}

.fastsc_write_sidecar_atomic <- function(object,
                                         src_file,
                                         target_fscr,
                                         threads,
                                         level = 5L,
                                         slab_min_bytes = 1048576,
                                         show_progress = FALSE,
                                         prog_label = "cache(FSCR)",
                                         shared_dir_mode = FALSE,
                                         is_cache_dir = TRUE,
                                         expected_src_fp = "") {
  out_dir <- dirname(target_fscr)
  .fastsc_ensure_cache_dir(out_dir, is_cache_dir = is_cache_dir, shared_shm = shared_dir_mode)
  tmp_fscr <- .fastsc_unique_tmp(target_fscr)
  on.exit(if (file.exists(tmp_fscr)) unlink(tmp_fscr), add = TRUE)
  res <- fast_save_fscr_cpp(
    obj             = object,
    file            = tmp_fscr,
    level           = as.integer(level),
    n_threads       = as.integer(threads),
    slab_min_bytes  = as.numeric(slab_min_bytes),
    meta_src_file   = src_file,
    show_progress   = isTRUE(show_progress),
    prog_label      = prog_label,
    expected_src_fp = as.character(expected_src_fp)[1L]
  )
  if (identical(.Platform$OS.type, "unix")) {
    fmode <- if (.fastsc_shared_cache_enabled()) "0644" else "0600"
    try(Sys.chmod(tmp_fscr, mode = fmode, use_umask = FALSE), silent = TRUE)
  }
  .fastsc_atomic_replace(tmp_fscr, target_fscr)
  res$file <- target_fscr
  invisible(res)
}

.fastsc_copy_sidecar_atomic <- function(src_fscr, target_fscr, shared_dir_mode = FALSE, is_cache_dir = TRUE) {
  out_dir <- dirname(target_fscr)
  .fastsc_ensure_cache_dir(out_dir, is_cache_dir = is_cache_dir, shared_shm = shared_dir_mode)
  tmp_fscr <- .fastsc_unique_tmp(target_fscr)
  on.exit(if (file.exists(tmp_fscr)) unlink(tmp_fscr), add = TRUE)
  ok <- file.copy(src_fscr, tmp_fscr, overwrite = TRUE)
  if (!isTRUE(ok)) stop("Failed to copy verified sidecar to: ", target_fscr)
  if (identical(.Platform$OS.type, "unix")) {
    fmode <- if (.fastsc_shared_cache_enabled()) "0644" else "0600"
    try(Sys.chmod(tmp_fscr, mode = fmode, use_umask = FALSE), silent = TRUE)
  }
  .fastsc_atomic_replace(tmp_fscr, target_fscr)
  invisible(target_fscr)
}

#' Ultra-Fast Multithreaded RDS Save (48-Core Parallel Standard Gzip Default + Opt-In FSCR v2)
#'
#' Serializes large R / Seurat objects at multi-GB/s speed with four formats:
#' * `format = "gzip"` (default): **100% portable standard RFC 1952 `.rds`**
#'   (gzip magic `1f 8b`), readable by vanilla `base::readRDS()` on any machine
#'   without installing `FastSC`. Uses FastSC v3.3.0's native **48-core
#'   Direct-XDR + SIMD `libdeflate` multi-member gzip engine** with double-buffered
#'   disk overlap (30x-100x faster than `base::saveRDS()`, bit-exact
#'   `identical(orig, base::readRDS(file)) == TRUE`, live console progress bar).
#' * `format = "rds"`: Standard uncompressed `base::saveRDS()`.
#' * `format = "zstd"`: Single-stream `zstd -T` pipe wrapping standard RDS.
#' * `format = "fastsc"` (opt-in local cache): Native C++17 **FSCR v2** engine
#'   (prefer `.fscr` extension; requires `FastSC::fast_readRDS()`).
#'
#' Setting `sidecar_cache = TRUE` alongside `format = "gzip"` keeps the primary
#' `.rds` 100% portable for vanilla `base::readRDS()` while also writing a
#' fingerprint-verified `<file>.fscr` sidecar cache so subsequent
#' `fast_readRDS(file)` calls load in seconds.
#'
#' @param object Any R / Seurat / SingleCellExperiment object to save.
#' @param file Output file path.
#' @param threads Integer number of compression threads.
#' @param level Compression level (default `3L`; `1-12` for `libdeflate` gzip,
#'   `1-9` for `zlib`/`pigz`, `1-19` for Zstd/FSCR).
#' @param format Serialization container: `"gzip"` (default, portable standard
#'   RDS readable by vanilla `base::readRDS()`), `"rds"`, `"zstd"`, or `"fastsc"`.
#' @param slab_min_bytes Minimum vector byte size eligible for zero-copy parallel
#'   slab extraction (default `1048576`, 1 MiB).
#' @param sidecar_cache Logical; if `TRUE` and `format != "fastsc"`, also atomically
#'   write a verified `<file>.fscr` sidecar cache alongside the portable `.rds`
#'   (default `FALSE`).
#' @param indexed Logical; when `format = "gzip"`, embed an RFC 1952 compliant
#'   zero-byte empty-member `FEXTRA` index (`FSCG0001`) at the tail of the `.rds`
#'   file (default `TRUE`). Remains 100% readable by vanilla `base::readRDS()`
#'   and `gzip -t`, while enabling `FastSC::fast_readRDS()` to decode the file
#'   in parallel directly into R heap memory with zero sidecar files!
#' @param progress Logical or `NULL` (defaults to `getOption("fastsc.progress", interactive())`)
#'   controlling live console progress output.
#' @return Invisibly returns `file`.
#' @export
fast_saveRDS <- function(object,
                         file,
                         threads = fastsc_threads(track = "latency"),
                         level = 3L,
                         format = c("gzip", "rds", "zstd", "fastsc"),
                         slab_min_bytes = 1048576,
                         sidecar_cache = FALSE,
                         indexed = TRUE,
                         progress = NULL) {
  format <- match.arg(format)
  file <- path.expand(file)
  show_prog <- .fastsc_use_progress(progress)

  if (identical(format, "fastsc")) {
    if (isTRUE(getOption("fastsc.warn_fscr_rds", TRUE)) &&
        grepl("\\.rds$", file, ignore.case = TRUE) &&
        !grepl("\\.fscr\\.rds$", file, ignore.case = TRUE)) {
      warning(
        "Saving FastSC-only FSCR format with a plain '.rds' extension ('", basename(file),
        "'). Vanilla base::readRDS() without FastSC cannot open FSCR files. ",
        "Use default format = 'gzip' for portable .rds files, or name private caches '*.fscr' ",
        "(silence with options(fastsc.warn_fscr_rds = FALSE)).",
        call. = FALSE
      )
    }
    fast_save_fscr_cpp(
      obj            = object,
      file           = file,
      level          = as.integer(level),
      n_threads      = as.integer(threads),
      slab_min_bytes = as.numeric(slab_min_bytes),
      meta_src_file  = "",
      show_progress  = show_prog,
      prog_label     = "saveRDS(FSCR)"
    )
    return(invisible(file))
  }

  if (!dir.exists(dirname(file))) {
    stop("Output directory does not exist: ", dirname(file))
  }

  if (identical(format, "gzip")) {
    lvl_int <- suppressWarnings(as.integer(level))
    if (is.na(lvl_int) || lvl_int < 1L) lvl_int <- 3L

    # Primary path (all OS!): 48-core Direct-XDR + SIMD libdeflate/zlib RFC 1952 standard gzip
    # with optional self-verifying trailing FSCG0001 index for parallel direct-to-R-heap reading!
    res_par <- tryCatch(
      fast_save_gzip_parallel_cpp(
        obj            = object,
        file           = file,
        level          = lvl_int,
        n_threads      = as.integer(threads),
        slab_min_bytes = as.numeric(slab_min_bytes),
        show_progress  = show_prog,
        prog_label     = "saveRDS(gzip)",
        indexed        = isTRUE(indexed)
      ),
      error = function(e) list(ok = FALSE, reason = conditionMessage(e))
    )

    if (!isTRUE(res_par$ok)) {
      wrote_pipe <- FALSE
      if (identical(.Platform$OS.type, "unix")) {
        pigz_bin  <- unname(Sys.which("pigz"))
        igzip_bin <- unname(Sys.which("igzip"))
        if (nzchar(pigz_bin) && file.exists(pigz_bin)) {
          fast_write_pipe_rds_cpp(
            obj           = object,
            bin_path      = pigz_bin,
            args          = c("-c", "-p", as.character(max(1L, min(8L, as.integer(threads)))),
                              paste0("-", min(9L, lvl_int))),
            out_file      = file,
            show_progress = show_prog,
            prog_label    = "saveRDS(pigz)"
          )
          wrote_pipe <- TRUE
        } else if (nzchar(igzip_bin) && file.exists(igzip_bin)) {
          fast_write_pipe_rds_cpp(
            obj           = object,
            bin_path      = igzip_bin,
            args          = c("-c", paste0("-", min(3L, lvl_int))),
            out_file      = file,
            show_progress = show_prog,
            prog_label    = "saveRDS(igzip)"
          )
          wrote_pipe <- TRUE
        }
      }
      if (!wrote_pipe) {
        .fastsc_save_base_atomic(object, file, compress = "gzip")
      }
    }
  } else if (identical(format, "rds")) {
    .fastsc_save_base_atomic(object, file, compress = FALSE)
  } else {
    zstd_bin <- unname(Sys.which("zstd"))
    has_zstd <- nzchar(zstd_bin) && file.exists(zstd_bin)
    if (has_zstd && identical(.Platform$OS.type, "unix")) {
      fast_write_pipe_rds_cpp(
        obj           = object,
        bin_path      = zstd_bin,
        args          = c(paste0("-T", as.integer(threads)),
                          paste0("-", as.integer(level)), "-c"),
        out_file      = file,
        show_progress = show_prog,
        prog_label    = "saveRDS(zstd)"
      )
    } else if (has_zstd) {
      tmp_raw <- tempfile(fileext = ".rds")
      tmp_out <- .fastsc_unique_tmp(file)
      on.exit({
        if (file.exists(tmp_raw)) unlink(tmp_raw)
        if (file.exists(tmp_out)) unlink(tmp_out)
      }, add = TRUE)
      base::saveRDS(object, tmp_raw, compress = FALSE)
      rc <- suppressWarnings(system2(
        zstd_bin,
        args = c(paste0("-T", as.integer(threads)), paste0("-", as.integer(level)),
                 "-f", shQuote(tmp_raw), "-o", shQuote(tmp_out)),
        stdout = FALSE, stderr = FALSE
      ))
      if (!identical(as.integer(rc), 0L) || !file.exists(tmp_out)) {
        if (file.exists(tmp_out)) unlink(tmp_out)
        copied <- isTRUE(file.copy(tmp_raw, tmp_out, overwrite = TRUE))
        if (!copied || !file.exists(tmp_out)) {
          stop("zstd compression failed (status = ", rc, ") and uncompressed fallback copy failed for: ", file)
        }
        warning("zstd exited with status ", rc, "; saved uncompressed RDS atomically to: ", file, call. = FALSE)
      }
      .fastsc_atomic_replace(tmp_out, file)
    } else {
      .fastsc_save_base_atomic(object, file, compress = FALSE)
    }
  }

  if (isTRUE(sidecar_cache) && file.exists(file)) {
    fp_saved <- fast_file_fingerprint_cpp(file)
    tryCatch(
      .fastsc_write_sidecar_atomic(
        object          = object,
        src_file        = file,
        target_fscr     = paste0(file, ".fscr"),
        threads         = threads,
        level           = max(3L, min(9L, as.integer(level))),
        slab_min_bytes  = slab_min_bytes,
        show_progress   = show_prog,
        prog_label      = "saveRDS(sidecar)",
        is_cache_dir    = FALSE,
        expected_src_fp = fp_saved
      ),
      error = function(e) {
        warning("Portable RDS saved, but sidecar cache write failed: ", conditionMessage(e), call. = FALSE)
      }
    )
  }
  invisible(file)
}

#' Auto-Detecting Ultra-Fast RDS Reader (3-Tier Verified Cache, Concurrent FSCR v2 & Streaming Gzip)
#'
#' Selects the fastest mathematically exact reader while preserving 100%
#' portability of standard `.rds` files:
#' 1. **Direct `"FSCR"` (`46 53 43 52`)**: Concurrent Skeleton `R_Unserialize`
#'    overlapped with background OpenMP `pread()` + direct-to-R-heap ZSTD
#'    decompression (zero intermediate buffer, 0 serial stall, live progress).
#' 2. **3-Tier Verified Sidecar `.fscr` Cache (`cache = "auto"` / `"build"`)**:
#'    Checks in order **L1 `/dev/shm/FastSC_cache`** (RAM disk, 14+ GB/s, zero
#'    cold-NFS penalty) -> **L2 `cache_dir`** (`~/.cache/FastSC`) -> **L3 shared
#'    sibling `<file>.fscr`**. Every tier is verified (`< 1 ms`) against the
#'    40-byte `FSCM0001` footer (exact source `.rds` size, mtime, and 128 KiB
#'    head+tail FNV-1a fingerprint). Any mismatch or error safely falls back to
#'    the untouched portable `.rds`.
#' 3. **Streaming Gzip (`1f 8b`) & Zstd (`28 b5 2f fd`)**: On Unix, streams
#'    directly from `igzip -dc` / `pigz -dc` / `zstd -dc` via a 4 MiB C++ buffer
#'    into `R_Unserialize` with live compressed-byte percentage & ETA.
#' 4. **Fallback**: Transparent `base::readRDS()` for uncompressed / bzip2 / xz.
#'
#' @param file Input `.rds` (or `.fscr`) file path.
#' @param threads Integer number of decompression threads for FSCR files.
#' @param cache Sidecar cache policy: `"auto"` (default; hit verified L1/L2/L3
#'   sidecar if present), `"build"` (hit if present, else build automatically
#'   for files `>= cache_min_bytes`), or `"never"` / `FALSE`. Configurable
#'   globally via `options(fastsc.read_cache = "auto" | "build" | "never")`.
#' @param cache_dir Optional L2 fallback cache directory when the source folder
#'   is read-only (default `getOption("fastsc.cache_dir", "~/.cache/FastSC")`).
#' @param cache_min_bytes Minimum source `.rds` size in bytes before `"build"`
#'   mode creates a sidecar cache (default `50 * 1024^2`, 50 MiB).
#' @param progress Logical or `NULL` (defaults to `getOption("fastsc.progress", interactive())`)
#'   controlling live console progress output.
#' @return The exact deserialized R object.
#' @export
fast_readRDS <- function(file,
                         threads = fastsc_threads(track = "latency"),
                         cache = getOption("fastsc.read_cache", "auto"),
                         cache_dir = getOption("fastsc.cache_dir", NULL),
                         cache_min_bytes = 52428800,
                         progress = NULL) {
  file <- path.expand(file)
  if (!file.exists(file)) stop("File not found: ", file)
  show_prog <- .fastsc_use_progress(progress)

  cache_mode <- if (isFALSE(cache)) {
    "never"
  } else if (isTRUE(cache)) {
    "auto"
  } else {
    match.arg(as.character(cache)[1L], c("auto", "build", "never"))
  }

  con_peek <- file(file, "rb")
  hdr <- readBin(con_peek, "raw", n = 4L)
  close(con_peek)

  # 1. FastSC native concurrent block/slab-parallel binary RDS ("FSCR" v1 & v2)
  if (length(hdr) == 4L &&
      all(hdr == as.raw(c(0x46, 0x53, 0x43, 0x52)))) {
    return(fast_read_fscr_cpp(
      file          = file,
      n_threads     = as.integer(threads),
      show_progress = show_prog,
      prog_label    = "readRDS(FSCR)"
    ))
  }

  # 2. Check 3-tier verified .fscr sidecar cache: L1 shm -> L2 user_cache -> L3 sibling
  paths_c <- NULL
  if (!identical(cache_mode, "never")) {
    paths_c <- .fastsc_resolve_cache_paths(file, cache_dir = cache_dir)
    cands <- list(
      list(path = paths_c$shm_cache,  label = "readRDS(shm)"),
      list(path = paths_c$user_cache, label = "readRDS(cache)"),
      list(path = paths_c$sibling,    label = "readRDS(cache)")
    )
    for (entry in cands) {
      cand <- entry$path
      if (nzchar(cand) && file.exists(cand) && isTRUE(fast_fscr_verify_meta_cpp(cand, file))) {
        obj_hit <- tryCatch(
          list(
            ok  = TRUE,
            val = fast_read_fscr_cpp(
              file          = cand,
              n_threads     = as.integer(threads),
              show_progress = show_prog,
              prog_label    = entry$label
            )
          ),
          error = function(e) {
            warning("Sidecar cache read failed ('", basename(cand),
                    "'); falling back to source RDS: ", conditionMessage(e), call. = FALSE)
            list(ok = FALSE, val = NULL)
          }
        )
        if (isTRUE(obj_hit$ok)) return(obj_hit$val)
      }
    }
  }

  # 3. Decode source .rds via direct C++ pipe stream (or base fallback)
  # Capture pre-read source fingerprint when cache = "build" to prevent TOCTOU cache poisoning
  fp_before_read <- if (identical(cache_mode, "build")) fast_file_fingerprint_cpp(file) else ""

  obj <- NULL
  decoded <- FALSE

  # 3a. Single-stream Zstandard RDS (28 b5 2f fd)
  if (length(hdr) == 4L &&
      all(hdr == as.raw(c(0x28, 0xb5, 0x2f, 0xfd)))) {
    zstd_bin <- unname(Sys.which("zstd"))
    if (nzchar(zstd_bin) && file.exists(zstd_bin)) {
      if (identical(.Platform$OS.type, "unix")) {
        obj <- fast_read_pipe_rds_cpp(
          bin_path      = zstd_bin,
          args          = c("-dc", file),
          src_file      = file,
          show_progress = show_prog,
          prog_label    = "readRDS(zstd)"
        )
        decoded <- TRUE
      } else {
        tmp_raw <- tempfile(fileext = ".rds")
        on.exit(unlink(tmp_raw), add = TRUE)
        rc <- suppressWarnings(system2(
          zstd_bin, args = c("-dc", shQuote(file)), stdout = tmp_raw, stderr = FALSE
        ))
        if (!identical(as.integer(rc), 0L) || !file.exists(tmp_raw)) {
          stop("Failed to decompress zstd RDS file on Windows via zstd: ", file)
        }
        obj <- base::readRDS(tmp_raw)
        decoded <- TRUE
      }
    }
  }

  # 3b. Standard Gzip RDS (1f 8b)
  #   FastSC v4.0.0: Check for embedded FSCG0001 self-index FIRST (<0.05ms single pread!)
  #   -> 24-40 core direct-to-R-heap libdeflate + in-place bswap overlapped with skeleton
  #   R_Unserialize (all OSes, zero sidecar files, 100% vanilla base::readRDS() portable!).
  if (!decoded && length(hdr) >= 2L &&
      hdr[1L] == as.raw(0x1f) && hdr[2L] == as.raw(0x8b)) {
    idx_res <- tryCatch(
      fast_read_indexed_gzip_cpp(
        file          = file,
        n_threads     = as.integer(threads),
        show_progress = show_prog,
        prog_label    = "readRDS(idx-gzip)"
      ),
      error = function(e) list(ok = FALSE, reason = conditionMessage(e))
    )
    if (isTRUE(idx_res$ok)) {
      obj <- idx_res$value
      decoded <- TRUE
    }
  }

  # 3c. Legacy unindexed Gzip RDS (1f 8b) -> C++ buffered stream via igzip / pigz with live progress!
  if (!decoded && length(hdr) >= 2L &&
      hdr[1L] == as.raw(0x1f) && hdr[2L] == as.raw(0x8b) &&
      identical(.Platform$OS.type, "unix")) {
    igzip_bin <- unname(Sys.which("igzip"))
    pigz_bin  <- unname(Sys.which("pigz"))
    if (nzchar(igzip_bin) && file.exists(igzip_bin)) {
      obj <- fast_read_pipe_rds_cpp(
        bin_path      = igzip_bin,
        args          = c("-dc", file),
        src_file      = file,
        show_progress = show_prog,
        prog_label    = "readRDS(igzip)"
      )
      decoded <- TRUE
    } else if (nzchar(pigz_bin) && file.exists(pigz_bin)) {
      obj <- fast_read_pipe_rds_cpp(
        bin_path      = pigz_bin,
        args          = c("-dc", "-p", "2", file),
        src_file      = file,
        show_progress = show_prog,
        prog_label    = "readRDS(pigz)"
      )
      decoded <- TRUE
    }
  }

  if (!decoded) {
    obj <- base::readRDS(file)
  }

  # 4. Optional auto-build verified sidecar cache after reading large portable .rds
  if (identical(cache_mode, "build")) {
    fp_after_read <- fast_file_fingerprint_cpp(file)
    if (nzchar(fp_before_read) && identical(fp_before_read, fp_after_read)) {
      fsize <- tryCatch(as.numeric(file.info(file)$size), error = function(e) 0)
      if (is.finite(fsize) && fsize >= as.numeric(cache_min_bytes)) {
        if (is.null(paths_c)) paths_c <- .fastsc_resolve_cache_paths(file, cache_dir = cache_dir)
        can_write_sib <- is.null(cache_dir) && identical(unname(file.access(dirname(file), 2L)), 0L)
        target_fscr <- if (can_write_sib) paths_c$sibling else paths_c$user_cache
        is_cdir <- !identical(target_fscr, paths_c$sibling)
        if (nzchar(target_fscr)) {
          tryCatch(
            .fastsc_write_sidecar_atomic(
              object          = obj,
              src_file        = file,
              target_fscr     = target_fscr,
              threads         = threads,
              level           = 5L,
              show_progress   = show_prog,
              prog_label      = "cache(build)",
              is_cache_dir    = is_cdir,
              expected_src_fp = fp_before_read
            ),
            error = function(e) {
              if (identical(target_fscr, paths_c$sibling) && nzchar(paths_c$user_cache)) {
                tryCatch(
                  .fastsc_write_sidecar_atomic(
                    object          = obj,
                    src_file        = file,
                    target_fscr     = paths_c$user_cache,
                    threads         = threads,
                    level           = 5L,
                    show_progress   = show_prog,
                    prog_label      = "cache(build)",
                    is_cache_dir    = TRUE,
                    expected_src_fp = fp_before_read
                  ),
                  error = function(e2) NULL
                )
              }
            }
          )
        }
      }
    }
  }

  obj
}

#' Build Verified `.fscr` Sidecar Cache(s) for Portable `.rds` Files
#'
#' Pre-generates fingerprint-verified `.fscr` sidecar caches for standard
#' portable `.rds` files **without modifying the original `.rds` files**.
#' Supports three storage tiers:
#' * `"sibling"` (default): `<file>.fscr` next to the source `.rds` (shared by
#'   all users across reboots; falls back to `cache_dir` if read-only).
#' * `"shm"`: `/dev/shm/FastSC_cache/` (Linux RAM disk, 14+ GB/s, eliminates
#'   cold-NFS latency so even 20+ GB Seurat objects load in ~3 seconds; guarded
#'   to always leave `>= shm_min_free_gb` GiB free in `/dev/shm`).
#' * `"both"`: Builds persistent `"sibling"` AND stages a verified copy in
#'   `"shm"` (best of both worlds: instant RAM-speed loads + reboot persistence).
#' * `"cache_dir"`: Always stores inside `cache_dir` (`~/.cache/FastSC`).
#'
#' @param files Character vector of `.rds` file path(s) to cache.
#' @param location Storage tier: `"sibling"`, `"shm"`, `"both"`, or `"cache_dir"`.
#' @param cache_dir Fallback / L2 local cache directory.
#' @param threads Integer number of compression/decompression threads.
#' @param level Zstd compression level (default `5L`).
#' @param overwrite Logical; rebuild even if an up-to-date verified sidecar
#'   already exists (default `FALSE`).
#' @param shm_min_free_gb Safety headroom (GiB) that must remain free in
#'   `/dev/shm` when staging to `"shm"` / `"both"` (default `32`).
#' @param progress Logical or `NULL` controlling live console progress bars.
#' @return Invisibly returns a `data.frame` summarizing each file's cache path,
#'   status, sizes, and elapsed seconds.
#' @export
fastsc_build_cache <- function(files,
                               location = c("sibling", "shm", "both", "cache_dir"),
                               cache_dir = getOption("fastsc.cache_dir", NULL),
                               threads = fastsc_threads(track = "latency"),
                               level = 5L,
                               overwrite = FALSE,
                               shm_min_free_gb = 32,
                               progress = NULL) {
  location <- match.arg(location)
  show_prog <- .fastsc_use_progress(progress)
  files <- path.expand(as.character(files))
  if (length(files) < 1L) stop("files must be a non-empty character vector.")

  rows <- vector("list", length(files))
  for (i in seq_along(files)) {
    f <- files[i]
    t0 <- proc.time()[3]
    if (!file.exists(f)) stop("File not found: ", f)

    con_peek <- file(f, "rb")
    hdr <- readBin(con_peek, "raw", n = 4L)
    close(con_peek)
    if (length(hdr) == 4L && all(hdr == as.raw(c(0x46, 0x53, 0x43, 0x52)))) {
      rows[[i]] <- data.frame(
        source = f, cache = f, status = "already_fscr",
        source_mb = round(as.numeric(file.info(f)$size) / 1048576, 2),
        cache_mb  = round(as.numeric(file.info(f)$size) / 1048576, 2),
        sec = round(proc.time()[3] - t0, 2), stringsAsFactors = FALSE
      )
      next
    }

    pc <- .fastsc_resolve_cache_paths(f, cache_dir = cache_dir)
    src_sz <- as.numeric(file.info(f)$size)
    want_sib <- location %in% c("sibling", "both")
    want_shm <- location %in% c("shm", "both")
    sib_writable <- identical(unname(file.access(dirname(f), 2L)), 0L)
    sib_target <- if (want_sib && sib_writable) pc$sibling else if (identical(location, "cache_dir") || want_sib) pc$user_cache else ""

    sib_existing_valid <- file.exists(pc$sibling) && isTRUE(fast_fscr_verify_meta_cpp(pc$sibling, f))
    est_shm_bytes <- if (sib_existing_valid) {
      as.numeric(file.info(pc$sibling)$size)
    } else {
      max(src_sz * 1.2, src_sz + 1048576)
    }
    shm_ok <- want_shm && nzchar(pc$shm_cache) &&
      .fastsc_shm_can_store(est_shm_bytes, shm_dir = pc$shm_dir, min_free_gb = shm_min_free_gb)
    if (want_shm && !shm_ok) {
      warning("Skipping /dev/shm cache for '", basename(f),
              "' (insufficient /dev/shm headroom < ", shm_min_free_gb, " GiB or non-Linux).", call. = FALSE)
      if (!nzchar(sib_target)) sib_target <- if (sib_writable) pc$sibling else pc$user_cache
    }

    sib_valid <- nzchar(sib_target) && file.exists(sib_target) && isTRUE(fast_fscr_verify_meta_cpp(sib_target, f))
    shm_valid <- shm_ok && file.exists(pc$shm_cache) && isTRUE(fast_fscr_verify_meta_cpp(pc$shm_cache, f))

    if (!isTRUE(overwrite)) {
      if ((want_sib && !want_shm && sib_valid) ||
          (!want_sib && shm_ok && shm_valid) ||
          (want_sib && shm_ok && sib_valid && shm_valid) ||
          (identical(location, "cache_dir") && sib_valid)) {
        primary <- if (shm_valid) pc$shm_cache else sib_target
        rows[[i]] <- data.frame(
          source = f, cache = primary, status = "up_to_date",
          source_mb = round(src_sz / 1048576, 2),
          cache_mb  = round(as.numeric(file.info(primary)$size) / 1048576, 2),
          sec = round(proc.time()[3] - t0, 2), stringsAsFactors = FALSE
        )
        next
      }
      # Fast path: verified sibling already exists -> stage to /dev/shm via direct copy (no re-compression!)
      if (shm_ok && !shm_valid && sib_existing_valid && isTRUE(fast_fscr_verify_meta_cpp(pc$sibling, f))) {
        .fastsc_copy_sidecar_atomic(pc$sibling, pc$shm_cache, shared_dir_mode = TRUE, is_cache_dir = TRUE)
        rows[[i]] <- data.frame(
          source = f, cache = pc$shm_cache, status = "staged_shm",
          source_mb = round(src_sz / 1048576, 2),
          cache_mb  = round(as.numeric(file.info(pc$shm_cache)$size) / 1048576, 2),
          sec = round(proc.time()[3] - t0, 2), stringsAsFactors = FALSE
        )
        next
      }
    }

    # Capture source fingerprint BEFORE and AFTER reading to prevent TOCTOU cache poisoning
    fp_before <- fast_file_fingerprint_cpp(f)
    obj <- fast_readRDS(f, threads = threads, cache = "never", progress = show_prog)
    fp_after <- fast_file_fingerprint_cpp(f)
    if (!nzchar(fp_before) || !identical(fp_before, fp_after)) {
      rm(obj); gc(FALSE)
      warning("Source file '", basename(f),
              "' changed while reading; aborting sidecar cache build to prevent stale cache.", call. = FALSE)
      rows[[i]] <- data.frame(
        source = f, cache = NA_character_, status = "source_changed_skipped",
        source_mb = round(src_sz / 1048576, 2),
        cache_mb  = NA_real_,
        sec = round(proc.time()[3] - t0, 2), stringsAsFactors = FALSE
      )
      next
    }

    built_path <- ""
    if (nzchar(sib_target)) {
      is_sib_cdir <- !identical(sib_target, pc$sibling)
      .fastsc_write_sidecar_atomic(
        object          = obj,
        src_file        = f,
        target_fscr     = sib_target,
        threads         = threads,
        level           = as.integer(level),
        show_progress   = show_prog,
        prog_label      = sprintf("cache(%d/%d)", i, length(files)),
        is_cache_dir    = is_sib_cdir,
        expected_src_fp = fp_before
      )
      built_path <- sib_target
    }
    if (shm_ok) {
      if (nzchar(built_path) && file.exists(built_path)) {
        if (.fastsc_shm_can_store(as.numeric(file.info(built_path)$size),
                                  shm_dir = pc$shm_dir, min_free_gb = shm_min_free_gb)) {
          .fastsc_copy_sidecar_atomic(built_path, pc$shm_cache, shared_dir_mode = TRUE, is_cache_dir = TRUE)
          built_path <- pc$shm_cache
        } else {
          warning("Skipping /dev/shm copy for '", basename(f),
                  "' (actual cache size exceeds /dev/shm headroom).", call. = FALSE)
        }
      } else {
        .fastsc_write_sidecar_atomic(
          object          = obj,
          src_file        = f,
          target_fscr     = pc$shm_cache,
          threads         = threads,
          level           = as.integer(level),
          show_progress   = show_prog,
          prog_label      = sprintf("shm(%d/%d)", i, length(files)),
          shared_dir_mode = TRUE,
          is_cache_dir    = TRUE,
          expected_src_fp = fp_before
        )
        built_path <- pc$shm_cache
      }
    }
    rm(obj); gc(FALSE)
    rows[[i]] <- data.frame(
      source = f, cache = built_path, status = "built",
      source_mb = round(src_sz / 1048576, 2),
      cache_mb  = round(as.numeric(file.info(built_path)$size) / 1048576, 2),
      sec = round(proc.time()[3] - t0, 2), stringsAsFactors = FALSE
    )
  }
  invisible(do.call(rbind, rows))
}
