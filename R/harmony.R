#' Native OpenMP Schur-Complement FastHarmony2 Batch Integration
#'
#' Ultra-fast, mathematically exact C++17/OpenMP implementation of Harmony2
#' batch integration (Korsunsky et al. 2019; Harmony2 dynamic regularization).
#' Eliminates `O(B^3)` dense ridge matrix inversions via a closed-form `O(B)`
#' Schur-complement solver for single-variable integration (and pure-C++
#' Cholesky with unified pre-solve batch pruning for multi-covariate integration),
#' with zero external OpenBLAS calls and zero thread-pool contention.
#'
#' @param data_mat Numeric matrix of cell embeddings (`N x D`), e.g. PCA.
#' @param meta_data Data frame of cell metadata (`nrow == N`, strictly aligned
#'   by cell rownames when explicit rownames are present), or a batch vector
#'   when `vars_use` is `NULL`.
#' @param vars_use Character vector of one or more batch variable names in
#'   `meta_data`.
#' @param nclust Number of soft clusters (`NULL` uses Harmony heuristic
#'   `min(max(10, round(N / 30)), 100)`).
#' @param theta Diversity clustering penalty (scalar or length `length(vars_use)`,
#'   default `2.0`).
#' @param sigma Soft-clustering entropy width (must be finite and `> 0`, default `0.1`).
#' @param alpha Harmony2 dynamic per-cluster-per-batch ridge scaling factor
#'   (`lambda_kb = max(lambda_min, alpha * E_kb)`, default `0.2`).
#' @param lambda Optional fixed ridge penalty (scalar or length `length(vars_use)`;
#'   values `> 0` override `alpha` with fixed ridge regularization, values `<= 0`
#'   use Harmony2 dynamic regularization).
#' @param lambda_min Lower numerical floor for dynamic ridge regularization (default `1e-4`).
#' @param tau Protection against over-clustering small datasets (default `0.0`).
#' @param block_size Fraction of cells updated per E-step block (default `0.05`).
#' @param batch_prop_cutoff Harmony2 automatic batch pruning cutoff (default `1e-5`).
#' @param max_iter_harmony Maximum outer Harmony EM iterations (default `10L`).
#' @param max_iter_cluster Maximum inner clustering iterations per EM round (default `4L`).
#' @param eps_cluster Relative convergence tolerance for inner clustering (default `1e-3`).
#' @param eps_harmony Relative convergence tolerance for outer EM loop (default `1e-4`).
#' @param threads Optional OpenMP thread count.
#' @param seed Random seed (default `42L`).
#' @param progress Logical or `NULL` controlling live console progress output.
#' @return A numeric matrix of batch-corrected embeddings (`N x D`) with
#'   attributes `n_iter` and `obj_history`.
#' @export
fastsc_harmony <- function(data_mat,
                           meta_data,
                           vars_use = NULL,
                           nclust = NULL,
                           theta = 2.0,
                           sigma = 0.1,
                           alpha = 0.2,
                           lambda = -1.0,
                           lambda_min = 1e-4,
                           tau = 0.0,
                           block_size = 0.05,
                           batch_prop_cutoff = 1e-5,
                           max_iter_harmony = 10L,
                           max_iter_cluster = 4L,
                           eps_cluster = 1e-3,
                           eps_harmony = 1e-4,
                           threads = NULL,
                           seed = 42L,
                           progress = NULL) {
  if (!is.matrix(data_mat)) data_mat <- as.matrix(data_mat)
  storage.mode(data_mat) <- "double"
  N <- nrow(data_mat)
  D <- ncol(data_mat)
  if (N < 2L || D < 1L) stop("data_mat must have >= 2 cells and >= 1 dimension.")
  cells <- base::rownames(data_mat)

  # Strict parameter validation (P1-21)
  if (!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) || sigma <= 0) {
    stop("sigma must be a single finite number > 0.")
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha < 0) {
    stop("alpha must be a single finite number >= 0.")
  }
  if (!is.numeric(lambda_min) || length(lambda_min) != 1L || !is.finite(lambda_min) || lambda_min <= 0) {
    stop("lambda_min must be a single finite number > 0.")
  }
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau < 0) {
    stop("tau must be a single finite number >= 0.")
  }
  if (!is.numeric(block_size) || length(block_size) != 1L || !is.finite(block_size) || block_size <= 0 || block_size > 1) {
    stop("block_size must be a single finite number in (0, 1].")
  }
  if (!is.numeric(batch_prop_cutoff) || length(batch_prop_cutoff) != 1L || !is.finite(batch_prop_cutoff) ||
      batch_prop_cutoff < 0 || batch_prop_cutoff >= 1) {
    stop("batch_prop_cutoff must be a single finite number in [0, 1).")
  }
  if (!is.numeric(max_iter_harmony) || length(max_iter_harmony) != 1L || !is.finite(max_iter_harmony) || max_iter_harmony < 0) {
    stop("max_iter_harmony must be a finite integer >= 0.")
  }
  if (!is.numeric(max_iter_cluster) || length(max_iter_cluster) != 1L || !is.finite(max_iter_cluster) || max_iter_cluster < 1) {
    stop("max_iter_cluster must be a finite integer >= 1.")
  }
  if (!is.numeric(eps_cluster) || length(eps_cluster) != 1L || !is.finite(eps_cluster) ||
      !is.numeric(eps_harmony) || length(eps_harmony) != 1L || !is.finite(eps_harmony)) {
    stop("eps_cluster and eps_harmony must be single finite numbers.")
  }

  # Strict cell-name alignment for meta_data (P0-02)
  if (is.null(vars_use)) {
    if (is.data.frame(meta_data)) {
      meta_data <- .fastsc_align_cells(meta_data, cells = cells, name = "meta_data")
      vars_use <- base::colnames(meta_data)
    } else {
      vec_aligned <- .fastsc_align_cells(meta_data, cells = cells, name = "meta_data")
      meta_data <- data.frame(batch = vec_aligned, stringsAsFactors = FALSE)
      if (!is.null(cells) && !anyDuplicated(cells)) base::rownames(meta_data) <- cells
      vars_use <- "batch"
    }
  } else {
    if (!is.data.frame(meta_data)) {
      stop("meta_data must be a data.frame when vars_use is provided.")
    }
    meta_data <- .fastsc_align_cells(meta_data, cells = cells, name = "meta_data")
  }
  if (!is.data.frame(meta_data) || nrow(meta_data) != N) {
    stop("meta_data must be a data.frame with nrow == nrow(data_mat).")
  }
  miss <- base::setdiff(vars_use, base::colnames(meta_data))
  if (length(miss) > 0L) stop("Batch variable(s) missing from meta_data: ", paste(miss, collapse = ", "))

  M <- length(vars_use)
  if (M < 1L) stop("vars_use must contain at least one variable name.")

  theta_vec <- if (length(theta) == 1L) rep(as.numeric(theta), M) else as.numeric(theta)
  if (length(theta_vec) != M || any(!is.finite(theta_vec)) || any(theta_vec < 0)) {
    stop("theta must be finite >= 0 with length 1 or length(vars_use).")
  }
  if (is.null(lambda)) lambda <- -1.0
  lambda_vec <- if (length(lambda) == 1L) rep(as.numeric(lambda), M) else as.numeric(lambda)
  if (length(lambda_vec) != M || any(!is.finite(lambda_vec))) {
    stop("lambda must be finite with length 1 or length(vars_use).")
  }

  batch_mat <- matrix(0L, nrow = N, ncol = M)
  n_levels <- integer(M)
  for (m in seq_len(M)) {
    v <- meta_data[[vars_use[m]]]
    if (any(is.na(v))) stop("Batch variable '", vars_use[m], "' contains NA values.")
    f <- factor(v)
    batch_mat[, m] <- as.integer(f)
    n_levels[m] <- nlevels(f)
  }

  # Drop uninformative 1-level constant covariates before entering solver (P0-20)
  keep_vars <- which(n_levels > 1L)
  if (length(keep_vars) == 0L) {
    out <- data_mat
    base::rownames(out) <- cells
    base::colnames(out) <- paste0("harmony_", seq_len(D))
    attr(out, "n_iter") <- 0L
    attr(out, "obj_history") <- numeric(0)
    return(out)
  }
  if (length(keep_vars) < M) {
    batch_mat  <- batch_mat[, keep_vars, drop = FALSE]
    n_levels   <- n_levels[keep_vars]
    theta_vec  <- theta_vec[keep_vars]
    lambda_vec <- lambda_vec[keep_vars]
  }

  if (is.null(nclust)) {
    nclust <- min(max(10L, as.integer(round(N / 30))), 100L)
  }
  if (!is.numeric(nclust) || length(nclust) != 1L || !is.finite(nclust) || nclust < 1) {
    stop("nclust must be a positive finite integer.")
  }
  nclust <- max(2L, min(as.integer(nclust), N - 1L))
  th <- fastsc_threads(threads, track = "compute", n_cells = N)

  res <- fast_harmony_cpp(
    Z_in              = data_mat,
    batch_mat         = batch_mat,
    n_levels          = as.integer(n_levels),
    theta_vec         = theta_vec,
    nclust            = nclust,
    sigma             = as.numeric(sigma),
    alpha             = as.numeric(alpha),
    lambda_fixed      = as.numeric(lambda_vec[1L]),
    lambda_min        = as.numeric(lambda_min),
    tau               = as.numeric(tau),
    block_size        = as.numeric(block_size),
    batch_prop_cutoff = as.numeric(batch_prop_cutoff),
    max_iter_harmony  = as.integer(max_iter_harmony),
    max_iter_cluster  = as.integer(max_iter_cluster),
    eps_cluster       = as.numeric(eps_cluster),
    eps_harmony       = as.numeric(eps_harmony),
    n_threads         = th,
    seed              = as.integer(seed),
    show_progress     = .fastsc_use_progress(progress),
    lambda_vec        = lambda_vec
  )

  emb <- res$embeddings
  base::rownames(emb) <- cells
  base::colnames(emb) <- paste0("harmony_", seq_len(D))
  attr(emb, "n_iter") <- res$n_iter
  attr(emb, "obj_history") <- res$obj_history
  emb
}

#' Leverage-Score Weighted Sketch-Projected Harmony (For Multi-Million Atlases)
#'
#' For ultra-large atlases (e.g., 3M-20M cells), integrates a stratified
#' leverage-score-weighted sketch (preserving rare cell states) using native
#' [fastsc_harmony()], then smoothly projects per-batch cluster correction
#' vectors onto all cells.
#'
#' @param emb_pca Numeric matrix (`N x D`) of PCA embeddings.
#' @param batch_vec Batch vector of length `N`.
#' @param leverage_scores Optional non-negative cell leverage scores (e.g. from
#'   [fastsc_norm_hvg_pca()]) to preferentially retain rare populations in the sketch.
#' @param sketch_n Target sketch cell count (default `150000L`).
#' @param nclust Number of soft clusters (default `100L`).
#' @param max_iter Maximum Harmony iterations (default `10L`).
#' @param threads Optional OpenMP thread count.
#' @param seed Random seed.
#' @return A list with `embeddings`, `sec`, and `sketch_n`.
#' @export
fastsc_sketch_harmony <- function(emb_pca,
                                  batch_vec,
                                  leverage_scores = NULL,
                                  sketch_n = 150000L,
                                  nclust = 100L,
                                  max_iter = 10L,
                                  threads = NULL,
                                  seed = 42L) {
  if (!is.matrix(emb_pca)) emb_pca <- as.matrix(emb_pca)
  storage.mode(emb_pca) <- "double"
  N <- nrow(emb_pca)
  D <- ncol(emb_pca)
  cells <- base::rownames(emb_pca)

  batch_vec <- .fastsc_align_cells(batch_vec, cells = cells, name = "batch_vec")
  if (any(is.na(batch_vec))) stop("batch_vec contains NA values.")
  if (!is.null(leverage_scores)) {
    leverage_scores <- .fastsc_align_cells(leverage_scores, cells = cells, name = "leverage_scores")
  }

  th <- fastsc_threads(threads, track = "latency", n_cells = N)
  t0 <- proc.time()[3]
  b_fac <- factor(batch_vec)
  batches <- levels(b_fac)
  B <- length(batches)
  if (B <= 1L) {
    Z_out <- emb_pca
    base::rownames(Z_out) <- cells
    base::colnames(Z_out) <- paste0("harmony_", seq_len(D))
    return(list(embeddings = Z_out, sec = proc.time()[3] - t0, sketch_n = N))
  }

  set.seed(seed)
  per_b <- max(50L, as.integer(ceiling(sketch_n / B)))
  idx_by_b <- split(seq_len(N), b_fac)
  s_idx <- base::sort(unlist(lapply(idx_by_b, function(ii) {
    if (length(ii) <= per_b) {
      ii
    } else if (!is.null(leverage_scores)) {
      w <- pmax(as.numeric(leverage_scores[ii]), 1e-8)
      w[!is.finite(w)] <- 1e-8
      w <- 0.5 * (w / sum(w)) + 0.5 / length(ii)
      sample(ii, per_b, replace = FALSE, prob = w)
    } else {
      sample(ii, per_b, replace = FALSE)
    }
  }), use.names = FALSE))

  Z_s <- emb_pca[s_idx, , drop = FALSE]
  meta_s <- data.frame(batch = b_fac[s_idx])
  if (!is.null(cells) && !anyDuplicated(cells)) base::rownames(meta_s) <- cells[s_idx]
  H_s <- fastsc_harmony(
    data_mat = Z_s, meta_data = meta_s, vars_use = "batch",
    nclust = min(as.integer(nclust), max(2L, nrow(Z_s) - 1L)),
    max_iter_harmony = as.integer(max_iter), threads = th, seed = seed
  )

  Delta_s <- H_s - Z_s
  Z_s_norm <- Z_s / pmax(sqrt(rowSums(Z_s^2)), 1e-8)
  n_uniq_s <- nrow(unique(Z_s_norm))
  k_km <- max(1L, min(as.integer(nclust), nrow(Z_s_norm) - 1L, n_uniq_s))
  km <- stats::kmeans(Z_s_norm, centers = k_km, iter.max = 20L, nstart = 1L)
  C_cent <- km$centers
  C_cent <- C_cent / pmax(sqrt(rowSums(C_cent^2)), 1e-8)

  K <- nrow(C_cent)
  cl_s <- km$cluster
  shift_map <- vector("list", B)
  global_cl_shift <- matrix(0, nrow = K, ncol = D)
  for (k in seq_len(K)) {
    ik <- which(cl_s == k)
    if (length(ik) > 0L) global_cl_shift[k, ] <- colMeans(Delta_s[ik, , drop = FALSE])
  }
  b_int_s <- as.integer(b_fac[s_idx])
  for (b in seq_len(B)) {
    mat_b <- global_cl_shift
    ib <- which(b_int_s == b)
    if (length(ib) > 0L) {
      for (k in unique(cl_s[ib])) {
        ikb <- ib[cl_s[ib] == k]
        n_kb <- length(ikb)
        w <- n_kb / (n_kb + 5.0)
        mat_b[k, ] <- w * colMeans(Delta_s[ikb, , drop = FALSE]) + (1.0 - w) * global_cl_shift[k, ]
      }
    }
    shift_map[[b]] <- mat_b
  }

  Z_out <- emb_pca
  b_int_all <- as.integer(b_fac)
  sigma <- 0.1
  blk <- 50000L
  for (i0 in seq(1L, N, by = blk)) {
    i1 <- min(N, i0 + blk - 1L)
    Zb <- emb_pca[i0:i1, , drop = FALSE]
    Zn <- Zb / pmax(sqrt(rowSums(Zb^2)), 1e-8)
    sim <- Zn %*% t(C_cent)
    logits <- (2.0 * (sim - 1.0)) / sigma
    logits <- logits - apply(logits, 1L, max)
    W <- exp(logits)
    W <- W / rowSums(W)
    bb <- b_int_all[i0:i1]
    for (b in unique(bb)) {
      loc <- which(bb == b)
      Z_out[i0 - 1L + loc, ] <- Zb[loc, , drop = FALSE] + W[loc, , drop = FALSE] %*% shift_map[[b]]
    }
  }
  base::rownames(Z_out) <- cells
  base::colnames(Z_out) <- paste0("harmony_", seq_len(D))
  list(embeddings = Z_out, sec = proc.time()[3] - t0, sketch_n = length(s_idx))
}
