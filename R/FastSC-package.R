#' FastSC: High-Performance Zero-Dense Single-Cell RNA-seq Engine
#'
#' @description
#' FastSC provides mathematically exact, multi-threaded C++17/OpenMP kernels
#' for atlas-scale single-cell RNA-seq workflows without dense matrix coercion
#' or 32-bit sparse layer collapse.
#'
#' @keywords internal
#' @useDynLib FastSC, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom Matrix colSums
#' @importFrom methods as
"_PACKAGE"

#' Initialize FastSC Threading Environment
#'
#' Convenience initializer that configures OpenMP threads and locks BLAS to a
#' single thread to prevent OpenMP + OpenBLAS thread-pool contention.
#'
#' @param threads Optional integer number of OpenMP threads. If `NULL`, uses
#'   adaptive load-aware scheduling via [fastsc_default_threads()].
#' @param recompile Ignored for compiled package builds; kept for backward
#'   compatibility with legacy script loaders.
#' @return Invisibly returns the active integer thread count.
#' @export
fastsc_init <- function(threads = NULL, recompile = FALSE) {
  .fastsc_schedule_update()
  invisible(fastsc_set_threads(threads = threads))
}
