#' Fast Parallel scIB Local Inverse Simpson's Index (iLISI / cLISI)
#'
#' Computes exact Gaussian perplexity-matched Local Inverse Simpson's Index
#' (Korsunsky et al. 2019; Luecken et al. 2022 scIB) in parallel C++/OpenMP.
#' Shares a single perplexity bisection across multiple labels with identical
#' non-NA neighborhood masks, strictly aligns `meta_data` by cell names when
#' present, and returns `NA` for cells with no valid labeled neighbors.
#'
#' @param emb Numeric embedding matrix (`N x D`), e.g. PCA or Harmony embeddings.
#' @param meta_data Data frame of cell metadata (`nrow == N`, aligned by cell
#'   rownames when explicit rownames are present), or a single label vector.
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
  if (N < 2L) stop("emb must contain at least 2 cells.")
  if (!is.numeric(perplexity) || length(perplexity) != 1L || !is.finite(perplexity) || perplexity <= 1.0) {
    stop("perplexity must be a single finite number > 1.")
  }
  cells <- base::rownames(emb)
  th <- fastsc_threads(threads, track = "latency", n_cells = N)

  # Strict cell-name alignment (P0-02)
  if (is.null(label_colnames)) {
    if (is.data.frame(meta_data)) {
      meta_data <- .fastsc_align_cells(meta_data, cells = cells, name = "meta_data")
      label_colnames <- base::colnames(meta_data)
    } else {
      vec_aligned <- .fastsc_align_cells(meta_data, cells = cells, name = "meta_data")
      meta_data <- data.frame(label = vec_aligned, stringsAsFactors = FALSE)
      if (!is.null(cells) && !anyDuplicated(cells)) base::rownames(meta_data) <- cells
      label_colnames <- "label"
    }
  } else {
    if (!is.data.frame(meta_data)) {
      stop("meta_data must be a data.frame when label_colnames is specified.")
    }
    meta_data <- .fastsc_align_cells(meta_data, cells = cells, name = "meta_data")
  }
  if (!is.data.frame(meta_data) || nrow(meta_data) != N) {
    stop("meta_data must be a data.frame with nrow == nrow(emb).")
  }
  miss <- base::setdiff(label_colnames, base::colnames(meta_data))
  if (length(miss) > 0L) stop("Column(s) not found in meta_data: ", paste(miss, collapse = ", "))
  M <- length(label_colnames)
  if (M < 1L) stop("label_colnames must contain at least one column name.")

  k_use <- min(max(as.integer(ceiling(3.0 * perplexity)) + 1L, 16L), N)
  if (is.null(knn)) {
    knn <- RcppHNSW::hnsw_knn(
      X = emb, k = k_use, distance = "euclidean",
      M = 16L, ef_construction = 200L, ef = max(100L, k_use),
      n_threads = th, verbose = FALSE
    )
  } else {
    if (!is.list(knn) || is.null(knn$idx) || is.null(knn$dist)) {
      stop("knn must be a list with 'idx' and 'dist' matrices.")
    }
    if (!is.matrix(knn$idx)) knn$idx <- as.matrix(knn$idx)
    if (!is.matrix(knn$dist)) knn$dist <- as.matrix(knn$dist)
    storage.mode(knn$idx) <- "integer"
    storage.mode(knn$dist) <- "double"
    if (nrow(knn$idx) != N || nrow(knn$dist) != N || ncol(knn$idx) != ncol(knn$dist)) {
      stop("knn$idx and knn$dist dimensions must match nrow(emb) and each other.")
    }
  }

  label_mat <- matrix(0L, nrow = N, ncol = M)
  n_labels_vec <- integer(M)
  for (m in seq_len(M)) {
    f <- factor(meta_data[[label_colnames[m]]])
    lid <- as.integer(f)
    lid[is.na(lid)] <- 0L
    label_mat[, m] <- lid
    n_labels_vec[m] <- max(1L, nlevels(f))
  }

  if (M == 1L) {
    v <- fast_lisi_cpp(
      knn_idx    = knn$idx,
      knn_dist   = knn$dist,
      label_id1  = label_mat[, 1L],
      n_labels   = n_labels_vec[1L],
      perplexity = as.numeric(perplexity),
      n_threads  = th
    )
    df <- stats::setNames(data.frame(v, stringsAsFactors = FALSE), label_colnames)
  } else {
    mat_out <- fast_lisi_multi_cpp(
      knn_idx      = knn$idx,
      knn_dist     = knn$dist,
      label_mat1   = label_mat,
      n_labels_vec = n_labels_vec,
      perplexity   = as.numeric(perplexity),
      n_threads    = th
    )
    base::colnames(mat_out) <- label_colnames
    df <- as.data.frame(mat_out, stringsAsFactors = FALSE)
  }
  if (!is.null(cells) && !anyDuplicated(cells)) base::rownames(df) <- cells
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
  storage.mode(emb) <- "double"
  N <- nrow(emb)
  D <- ncol(emb)
  if (N < 1L || D < 1L) stop("emb must be a non-empty numeric matrix.")
  if (is.null(stdev)) {
    col_ss <- colSums(emb^2)
    col_ss[col_ss <= 1e-24] <- 1.0
    lev <- rowSums(sweep(emb^2, 2L, col_ss, "/"))
  } else {
    stdev <- as.numeric(stdev)
    if (length(stdev) != D || any(!is.finite(stdev)) || any(stdev < 0)) {
      stop("stdev must be a finite non-negative numeric vector of length ncol(emb).")
    }
    s2 <- (stdev^2) * max(1.0, N - 1.0)
    s2[s2 <= 1e-24] <- 1.0
    lev <- rowSums(sweep(emb^2, 2L, s2, "/"))
  }
  names(lev) <- base::rownames(emb)
  lev
}
