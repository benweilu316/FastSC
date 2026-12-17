#' Fast Parallel scIB Local Inverse Simpson's Index (iLISI / cLISI)
#'
#' Computes exact Gaussian perplexity-matched Local Inverse Simpson's Index
#' (Korsunsky et al. 2019; Luecken et al. 2022 scIB) in parallel C++/OpenMP.
#' Use with batch labels for **iLISI** (higher = better batch mixing) and with
#' cell-type labels for **cLISI** (closer to `1.0` = better biological purity).
#'
#' @param emb Numeric embedding matrix (`N x D`), e.g. PCA or Harmony embeddings.
#' @param meta_data Data frame of cell metadata (`nrow == N`), or a single label vector.
#' @param label_colnames Character vector of column names in `meta_data` to score.
#' @param perplexity Target Gaussian neighborhood perplexity (default `30.0`).
#' @param knn Optional precomputed `list(idx = ..., dist = ...)` from `RcppHNSW::hnsw_knn`
#'   (avoids recomputing KNN).
#' @param threads Optional OpenMP thread count.
#' @return A `data.frame` with one numeric column per label (`nrow == N`).
#' @export
fastsc_lisi <- function(emb,
                        meta_data,
                        label_colnames = NULL,
                        perplexity = 30.0,
                        knn = NULL,
                        threads = NULL) {
  if (!is.matrix(emb)) emb <- as.matrix(emb)
  storage.mode(emb) <- "double"
  N <- nrow(emb)
  th <- fastsc_threads(threads, track = "latency", n_cells = N)

  if (is.null(label_colnames)) {
    if (is.data.frame(meta_data)) {
      label_colnames <- base::colnames(meta_data)
    } else {
      meta_data <- data.frame(label = meta_data, stringsAsFactors = FALSE)
      label_colnames <- "label"
    }
  }
  if (!is.data.frame(meta_data) || nrow(meta_data) != N) {
    stop("meta_data must be a data.frame with nrow == nrow(emb).")
  }

  k_use <- min(max(as.integer(ceiling(3.0 * perplexity)) + 1L, 16L), N)
  if (is.null(knn)) {
    knn <- RcppHNSW::hnsw_knn(
      X = emb, k = k_use, distance = "euclidean",
      M = 16L, ef_construction = 200L, ef = max(100L, k_use),
      n_threads = th, verbose = FALSE
    )
  }

  out <- list()
  for (col in label_colnames) {
    if (!(col %in% base::colnames(meta_data))) stop("Column not found in meta_data: ", col)
    f <- factor(meta_data[[col]])
    lid <- as.integer(f)
    lid[is.na(lid)] <- 0L
    out[[col]] <- fast_lisi_cpp(
      knn_idx    = knn$idx,
      knn_dist   = knn$dist,
      label_id1  = lid,
      n_labels   = max(1L, nlevels(f)),
      perplexity = as.numeric(perplexity),
      n_threads  = th
    )
  }
  df <- as.data.frame(out, stringsAsFactors = FALSE)
  rn <- base::rownames(emb)
  if (!is.null(rn) && !anyDuplicated(rn)) base::rownames(df) <- rn
  df
}

#' Compute Exact Cell Statistical Leverage Scores from PCA Embeddings
#'
#' Given PCA embeddings (`E = V * Sigma`) and component standard deviations
#' (`stdev = Sigma / sqrt(N - 1)`), computes each cell's exact statistical
#' leverage score `l_j = ||V_j||_2^2` in `O(N * D)` time. Higher scores identify
#' rare cell types and transcriptionally distinct states.
#'
#' @param emb Numeric PCA embeddings matrix (`N x D`).
#' @param stdev Optional numeric vector of PC standard deviations (length `D`);
#'   if `NULL`, estimated directly from column L2 norms of `emb`.
#' @return Named numeric vector of exact leverage scores (summing to `D`).
#' @export
fastsc_leverage_scores <- function(emb, stdev = NULL) {
  if (!is.matrix(emb)) emb <- as.matrix(emb)
  N <- nrow(emb)
  if (is.null(stdev)) {
    col_ss <- colSums(emb^2)
    col_ss[col_ss <= 1e-24] <- 1.0
    lev <- rowSums(sweep(emb^2, 2L, col_ss, "/"))
  } else {
    s2 <- (as.numeric(stdev)^2) * max(1.0, N - 1.0)
    s2[s2 <= 1e-24] <- 1.0
    lev <- rowSums(sweep(emb^2, 2L, s2, "/"))
  }
  names(lev) <- base::rownames(emb)
  lev
}
