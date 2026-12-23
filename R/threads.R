# Internal helper: detect effective available core cap respecting container cgroup quotas,
# job scheduler allocations, and OMP_THREAD_LIMIT (P1-03)
.fastsc_detect_core_limit <- function() {
  logical_cores <- tryCatch(parallel::detectCores(logical = TRUE), error = function(e) 4L)
  if (is.na(logical_cores) || logical_cores < 1L) logical_cores <- 4L
  lim <- as.integer(logical_cores)

  # Respect OpenMP and HPC scheduler CPU allocations
  for (ev in c("OMP_THREAD_LIMIT", "SLURM_CPUS_PER_TASK", "PBS_NCPUS", "LSB_DJOB_NUMPROC")) {
    val <- suppressWarnings(as.integer(Sys.getenv(ev, "")))
    if (!is.na(val) && val >= 1L) {
      lim <- min(lim, val)
    }
  }

  # Respect Linux cgroup v2 (/sys/fs/cgroup/cpu.max) and v1 CPU quota limits
  if (.Platform$OS.type == "unix") {
    cg2 <- "/sys/fs/cgroup/cpu.max"
    if (file.exists(cg2)) {
      q <- tryCatch({
        parts <- strsplit(trimws(readLines(cg2, n = 1L, warn = FALSE)), "\\s+")[[1L]]
        if (length(parts) >= 2L && !identical(parts[1L], "max")) {
          quota <- as.numeric(parts[1L])
          period <- as.numeric(parts[2L])
          if (is.finite(quota) && is.finite(period) && quota > 0 && period > 0) {
            max(1L, as.integer(floor(quota / period)))
          } else NA_integer_
        } else NA_integer_
      }, error = function(e) NA_integer_)
      if (!is.na(q) && q >= 1L) lim <- min(lim, q)
    } else {
      qf <- "/sys/fs/cgroup/cpu/cpu.cfs_quota_us"
      pf <- "/sys/fs/cgroup/cpu/cpu.cfs_period_us"
      if (file.exists(qf) && file.exists(pf)) {
        q <- tryCatch({
          quota <- as.numeric(readLines(qf, n = 1L, warn = FALSE))
          period <- as.numeric(readLines(pf, n = 1L, warn = FALSE))
          if (is.finite(quota) && is.finite(period) && quota > 0 && period > 0) {
            max(1L, as.integer(floor(quota / period)))
          } else NA_integer_
        }, error = function(e) NA_integer_)
        if (!is.na(q) && q >= 1L) lim <- min(lim, q)
      }
    }
  }
  max(1L, as.integer(lim))
}

# Internal helpers: query & restore live BLAS / OpenMP / RcppParallel thread state (P1-02)
.fastsc_get_blas_threads <- function() {
  tryCatch({
    val <- RhpcBLASctl::blas_get_num_procs()
    if (is.null(val) || length(val) == 0L || is.na(val[1L])) NA_integer_ else as.integer(val[1L])
  }, error = function(e) NA_integer_)
}

.fastsc_get_omp_threads <- function() {
  tryCatch({
    val <- RhpcBLASctl::omp_get_max_threads()
    if (is.null(val) || length(val) == 0L || is.na(val[1L])) NA_integer_ else as.integer(val[1L])
  }, error = function(e) NA_integer_)
}

.fastsc_snapshot_thread_state <- function() {
  rcpp_env <- Sys.getenv("RCPP_PARALLEL_NUM_THREADS", unset = NA_character_)
  list(
    blas_threads = .fastsc_get_blas_threads(),
    omp_threads  = .fastsc_get_omp_threads(),
    rcpp_env     = rcpp_env,
    opt_threads  = getOption("fastsc.threads", NULL)
  )
}

.fastsc_restore_thread_state <- function(snap) {
  if (is.null(snap) || !is.list(snap)) return(invisible(NULL))
  if (!is.null(snap$blas_threads) && !is.na(snap$blas_threads) && snap$blas_threads >= 1L) {
    try(RhpcBLASctl::blas_set_num_threads(as.integer(snap$blas_threads)), silent = TRUE)
  }
  if (!is.null(snap$omp_threads) && !is.na(snap$omp_threads) && snap$omp_threads >= 1L) {
    try(RhpcBLASctl::omp_set_num_threads(as.integer(snap$omp_threads)), silent = TRUE)
  }
  if (requireNamespace("RcppParallel", quietly = TRUE)) {
    if (is.na(snap$rcpp_env) || !nzchar(snap$rcpp_env)) {
      try(Sys.unsetenv("RCPP_PARALLEL_NUM_THREADS"), silent = TRUE)
      try(RcppParallel::setThreadOptions(numThreads = "auto"), silent = TRUE)
    } else {
      n_rp <- suppressWarnings(as.integer(snap$rcpp_env))
      if (!is.na(n_rp) && n_rp >= 1L) {
        try(RcppParallel::setThreadOptions(numThreads = n_rp), silent = TRUE)
      }
    }
  }
  options(fastsc.threads = snap$opt_threads)
  invisible(NULL)
}

#' Detect Adaptive Default Thread Count
#'
#' Determines an optimal OpenMP thread budget from available logical cores,
#' container/scheduler quotas (`OMP_THREAD_LIMIT`, `SLURM_CPUS_PER_TASK`,
#' cgroup CPU quotas), and current system 1-minute load average. Reserves small
#' headroom for OS tasks without oversubscribing small-core containers.
#'
#' @param max_threads Optional hard upper cap. Defaults to `NULL` (auto).
#' @return Integer thread count (`>= 1L`).
#' @export
fastsc_default_threads <- function(max_threads = NULL) {
  avail_cores <- .fastsc_detect_core_limit()
  env_th <- suppressWarnings(as.integer(Sys.getenv("FASTSC_THREADS", "")))

  if (!is.na(env_th) && env_th >= 1L) {
    th <- min(avail_cores, env_th)
  } else {
    load1 <- 0
    if (file.exists("/proc/loadavg")) {
      load1 <- tryCatch(
        as.numeric(strsplit(readLines("/proc/loadavg", n = 1L, warn = FALSE), " ")[[1L]][1L]),
        error = function(e) 0
      )
      if (!is.finite(load1)) load1 <- 0
    }
    headroom <- if (avail_cores >= 32L) 4L else if (avail_cores >= 8L) 2L else if (avail_cores >= 4L) 1L else 0L
    cap <- if (avail_cores <= 2L) avail_cores else max(1L, as.integer(floor(avail_cores * 0.85)))
    avail <- as.integer(floor(avail_cores - load1 - headroom))
    floor_min <- min(2L, avail_cores)
    th <- max(floor_min, min(cap, avail))
    th <- min(avail_cores, th)
  }
  if (!is.null(max_threads)) th <- min(th, as.integer(max_threads))
  max(1L, as.integer(th))
}

#' Configure FastSC Split-Track Threading
#'
#' Sets the active OpenMP thread count while locking BLAS (OpenBLAS/MKL) to
#' `1L` by default to prevent OpenMP + BLAS thread oversubscription deadlocks
#' (e.g., `stats::loess()` / `daxpy` contention on multi-socket servers).
#'
#' @param threads Integer number of OpenMP threads, or `NULL` for adaptive
#'   detection via [fastsc_default_threads()].
#' @param blas_threads Integer BLAS thread count (strongly recommended `1L`).
#' @return Invisibly returns the configured OpenMP thread count.
#' @export
fastsc_set_threads <- function(threads = NULL, blas_threads = 1L) {
  core_lim <- .fastsc_detect_core_limit()
  if (is.null(threads)) threads <- fastsc_default_threads()
  threads <- max(1L, min(core_lim, as.integer(threads)))
  blas_threads <- max(1L, as.integer(blas_threads))

  try(RhpcBLASctl::blas_set_num_threads(blas_threads), silent = TRUE)
  try(RhpcBLASctl::omp_set_num_threads(threads), silent = TRUE)
  if (requireNamespace("RcppParallel", quietly = TRUE)) {
    try(RcppParallel::setThreadOptions(numThreads = threads), silent = TRUE)
  }
  options(fastsc.threads = threads)
  invisible(threads)
}

#' Get Active FastSC Thread Count
#'
#' @param threads Optional user override.
#' @param track Workload profile: `"latency"` (KNN, SNN, Wilcoxon, UCell,
#'   Pseudobulk, LISI, UMAP, zstd — scales well across SMT logical cores) or
#'   `"compute"` (AVX-512 dense reduction kernels such as SVD/PCA and FastHarmony2
#'   where capping to physical cores avoids FMA port and cache contention).
#' @param n_cells Reserved optional cell count metadata.
#' @return Integer thread count.
#' @export
fastsc_threads <- function(threads = NULL,
                           track = c("latency", "compute"),
                           n_cells = NULL) {
  track <- match.arg(track)
  core_lim <- .fastsc_detect_core_limit()
  if (is.null(threads)) {
    th <- getOption("fastsc.threads", NULL)
    if (is.null(th)) {
      th <- fastsc_default_threads()
    } else {
      th <- max(1L, min(core_lim, as.integer(th)))
    }
  } else {
    th <- max(1L, min(core_lim, as.integer(threads)))
  }
  if (identical(track, "compute")) {
    phys <- tryCatch(RhpcBLASctl::get_num_cores(), error = function(e) th)
    if (!is.na(phys) && phys >= 1L) {
      th <- min(th, as.integer(phys))
    }
  }
  max(1L, as.integer(th))
}

#' Enable or Disable FastSC Live Console Progress Bars
#'
#' Globally toggles FastSC's lock-free C++17/OpenMP console progress bars across
#' all I/O (`fast_readRDS`, `fast_saveRDS`, `fastsc_build_cache`) and core
#' analysis engines (`fastsc_find_all_markers`, `fastsc_find_markers`,
#' `fastsc_gene_cor`, `fastsc_score_genes`, `fastsc_pseudobulk`,
#' `fastsc_norm_hvg_pca`, `fastsc_harmony`, `fastsc_doublet`, etc.).
#'
#' By default, progress bars are automatically enabled in interactive sessions
#' (such as RStudio Console or an interactive terminal) and disabled in
#' non-interactive batch runs unless explicitly turned on via
#' `fastsc_set_progress(TRUE)` or `options(fastsc.progress = TRUE)`.
#'
#' @param enabled Logical (`TRUE`/`FALSE`), or `NULL` to restore automatic
#'   `interactive()` detection.
#' @return Invisibly returns the active logical progress setting.
#' @export
fastsc_set_progress <- function(enabled = TRUE) {
  if (is.null(enabled)) {
    options(fastsc.progress = NULL)
    return(invisible(interactive()))
  }
  val <- isTRUE(enabled)
  options(fastsc.progress = val)
  invisible(val)
}

# Internal helper: resolve effective progress-bar flag
.fastsc_use_progress <- function(progress = NULL) {
  if (!is.null(progress)) return(isTRUE(progress))
  opt <- getOption("fastsc.progress", NULL)
  if (!is.null(opt)) return(isTRUE(opt))
  interactive()
}
