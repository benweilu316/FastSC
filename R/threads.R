#' Detect Adaptive Default Thread Count
#'
#' Determines an optimal OpenMP thread budget from available logical cores and
#' current system 1-minute load average. Reserves a small headroom for OS tasks
#' while utilizing up to ~85% of logical CPUs when the machine is idle.
#'
#' @param max_threads Optional hard upper cap. Defaults to `NULL` (auto).
#' @return Integer thread count (`>= 1L`).
#' @export
fastsc_default_threads <- function(max_threads = NULL) {
  env_th <- suppressWarnings(as.integer(Sys.getenv("FASTSC_THREADS", "")))
  logical_cores <- tryCatch(parallel::detectCores(logical = TRUE), error = function(e) 4L)
  if (is.na(logical_cores) || logical_cores < 1L) logical_cores <- 4L

  if (!is.na(env_th) && env_th >= 1L) {
    th <- min(logical_cores, env_th)
  } else {
    load1 <- 0
    if (file.exists("/proc/loadavg")) {
      load1 <- tryCatch(
        as.numeric(strsplit(readLines("/proc/loadavg", n = 1L, warn = FALSE), " ")[[1L]][1L]),
        error = function(e) 0
      )
      if (!is.finite(load1)) load1 <- 0
    }
    headroom <- if (logical_cores >= 32L) 4L else if (logical_cores >= 8L) 2L else 1L
    cap <- max(1L, as.integer(floor(logical_cores * 0.85)))
    avail <- as.integer(floor(logical_cores - load1 - headroom))
    th <- max(min(4L, logical_cores), min(cap, avail))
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
  if (is.null(threads)) threads <- fastsc_default_threads()
  threads <- max(1L, as.integer(threads))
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
#' @param n_cells Reserved optional cell count metadata (currently `"compute"`
#'   caps strictly to physical cores across all dataset sizes based on dual-socket
#'   scaling benchmarks).
#' @return Integer thread count.
#' @export
fastsc_threads <- function(threads = NULL,
                           track = c("latency", "compute"),
                           n_cells = NULL) {
  track <- match.arg(track)
  if (is.null(threads)) {
    th <- getOption("fastsc.threads", NULL)
    if (is.null(th)) th <- fastsc_set_threads(NULL)
  } else {
    th <- max(1L, as.integer(threads))
  }
  if (identical(track, "compute")) {
    phys <- tryCatch(RhpcBLASctl::get_num_cores(), error = function(e) th)
    if (!is.na(phys) && phys >= 1L) {
      th <- min(th, as.integer(phys))
    }
  }
  max(1L, as.integer(th))
}
