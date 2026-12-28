test_that("P0-01/P0-02/P0-03: extract.R strict gene-row alignment, explicit missing assay error & named cell alignment", {
  skip_if_not_installed("Matrix")
  set.seed(3311)

  # 1. P0-01: Raw multi-layer list with reversed/permuted gene rows must produce identical results
  G <- 60L; N <- 80L
  cnt <- Matrix::Matrix(matrix(stats::rpois(G * N, lambda = 2.0), nrow = G, ncol = N), sparse = TRUE)
  cnt[1:15, 1:40] <- stats::rpois(15L * 40L, lambda = 12.0)
  cnt <- methods::as(cnt, "dgCMatrix")
  rownames(cnt) <- paste0("Gene", seq_len(G))
  colnames(cnt) <- paste0("Cell", seq_len(N))

  l1 <- cnt[, 1:40]
  l2 <- cnt[, 41:80]
  l2_rev <- l2[rev(rownames(l2)), , drop = FALSE]

  p_orig <- fastsc_norm_hvg_pca(list(l1, l2), mode = "lognorm", n_hvg = 40L, npcs = 8L, threads = 2L, seed = 42L)
  p_perm <- fastsc_norm_hvg_pca(list(l1, l2_rev), mode = "lognorm", n_hvg = 40L, npcs = 8L, threads = 2L, seed = 42L)
  expect_identical(p_orig$hvg, p_perm$hvg)
  expect_equal(p_orig$cell_umi, p_perm$cell_umi, tolerance = 1e-12)
  expect_lt(max(abs(abs(p_orig$embeddings) - abs(p_perm$embeddings))), 1e-6)

  # Mixed named & unnamed layers must error rather than silently misalign
  l2_noname <- l2
  rownames(l2_noname) <- NULL
  expect_error(fastsc_get_counts_list(list(l1, l2_noname)), "Mixed named and unnamed")

  # 2. P0-03: Explicitly requesting a non-existent assay ("RAN") must stop() instead of substituting RNA
  if (requireNamespace("SeuratObject", quietly = TRUE)) {
    so <- SeuratObject::CreateSeuratObject(counts = cnt)
    expect_error(fastsc_get_counts_list(so, assay = "RAN"), "not found")
    expect_error(fastsc_norm_hvg_pca(so, assay = "RAN", threads = 2L), "not found")
    # Default assay = NULL auto-selects RNA cleanly
    cl_auto <- fastsc_get_counts_list(so)
    expect_identical(attr(cl_auto, "assay"), "RNA")
  }

  # 3. P0-02: Shuffled named metadata / covariates produce identical Harmony, LISI & FWL-PCA results
  cov_mat <- cbind(cov1 = stats::rnorm(N), cov2 = stats::runif(N))
  rownames(cov_mat) <- colnames(cnt)
  perm_cells <- sample(colnames(cnt))
  p_cov1 <- fastsc_norm_hvg_pca(cnt, mode = "lognorm", vars.to.regress = cov_mat,
                                n_hvg = 40L, npcs = 8L, threads = 2L, seed = 42L)
  p_cov2 <- fastsc_norm_hvg_pca(cnt, mode = "lognorm", vars.to.regress = cov_mat[perm_cells, , drop = FALSE],
                                n_hvg = 40L, npcs = 8L, threads = 2L, seed = 42L)
  expect_equal(p_cov1$embeddings, p_cov2$embeddings, tolerance = 1e-6)

  # Missing cell names in named covariate matrix must error
  cov_bad <- cov_mat
  rownames(cov_bad)[1L] <- "NONEXISTENT_CELL"
  expect_error(fastsc_norm_hvg_pca(cnt, mode = "lognorm", vars.to.regress = cov_bad, threads = 2L), "missing")
})

test_that("P0-18 & P0-04: SCT exact unique-UMI baseline gives 0 residual variance on theoretical zero-variance matrix & rejects NaN/negatives", {
  skip_if_not_installed("Matrix")

  # Exact 3000-cell counterexample from independent audit:
  # Every cell satisfies count_{g,j} == p_g * UMI_j exactly -> true Pearson residual is identically 0!
  u <- c(100, 1000000, rep(c(11500, 11600), 1499L))
  N <- length(u)
  m_dense <- rbind(0.01 * u, 0.99 * u)
  m_sp <- methods::as(Matrix::Matrix(m_dense, sparse = TRUE), "dgCMatrix")
  rownames(m_sp) <- c("ZeroVar1", "ZeroVar2")
  colnames(m_sp) <- paste0("C", seq_len(N))

  clip_val <- min(sqrt(N / 30.0), 30.0)
  rv <- FastSC:::fast_multilayer_sct_resvar_cpp(
    counts_list = list(m_sp),
    cell_umi    = as.numeric(u),
    gene_umi    = as.numeric(Matrix::rowSums(m_sp)),
    theta       = c(100.0, 100.0),
    clip_val    = clip_val,
    n_threads   = 2L
  )
  expect_equal(rv$res_var, c(0.0, 0.0), tolerance = 1e-12)
  expect_equal(rv$res_mean, c(0.0, 0.0), tolerance = 1e-12)

  # Preserve small real deviations, including on platforms where long
  # double has the same precision as double. Keep row and column totals.
  perturbed <- m_dense
  perturbed[, 3:4] <- perturbed[, 3:4] + matrix(c(1, -1, -1, 1), 2)
  mu <- outer(rowSums(perturbed) / sum(u), u)
  residual <- (perturbed - mu) / sqrt(mu + mu^2 / 100)
  for (threads in c(1L, 2L)) {
    ans <- FastSC:::fast_multilayer_sct_resvar_cpp(
      list(methods::as(perturbed, "dgCMatrix")), u, rowSums(perturbed),
      c(100, 100), clip_val, threads)
    expect_true(all(ans$res_var > 0))
    expect_lt(max(abs(ans$res_var - apply(residual, 1, stats::var))), 1e-12)
  }

  # P0-04: NaN / negative counts must raise explicit error (no NaN->int UB)
  m_nan <- m_sp[, 1:20]
  m_nan@x[1L] <- NaN
  expect_error(FastSC:::fast_multilayer_stats_cpp(list(m_nan), n_threads = 2L), "non-finite")
  expect_error(
    FastSC:::fast_multilayer_sct_resvar_cpp(list(m_nan), rep(100, 20), c(10, 10), c(100, 100), 10.0, 2L),
    "non-finite"
  )
  m_neg <- m_sp[, 1:20]
  m_neg@x[1L] <- -1.0
  expect_error(FastSC:::fast_multilayer_stats_cpp(list(m_neg), n_threads = 2L), "negative")
})

test_that("P1-01 & P1-17: PCA N < L (oversample > N) Householder QR fallback & double-precision FWL near-collinear guard", {
  skip_if_not_installed("Matrix")
  set.seed(3312)

  # N = 20, H = 100, npcs = 10, oversample = 30 -> old L = 40 > N = 20 caused CholeskyQR2 blow-up
  G <- 100L; N <- 20L
  cnt <- Matrix::Matrix(matrix(stats::rpois(G * N, lambda = 3.0), nrow = G, ncol = N), sparse = TRUE)
  cnt[1:20, 1:10] <- stats::rpois(20L * 10L, lambda = 15.0)
  cnt <- methods::as(cnt, "dgCMatrix")
  rownames(cnt) <- paste0("G", seq_len(G))
  colnames(cnt) <- paste0("C", seq_len(N))

  st <- FastSC:::fast_multilayer_stats_cpp(list(cnt), n_threads = 2L)
  hvg_idx <- which(st$log_var > 0)
  res <- FastSC:::fast_zero_dense_pca_cpp(
    counts_list = list(cnt),
    hvg_idx1    = as.integer(hvg_idx),
    cell_umi    = st$cell_umi,
    mode        = 0L,
    param1      = st$log_mean[hvg_idx],
    param2      = sqrt(st$log_var[hvg_idx]),
    res_mean    = numeric(length(hvg_idx)),
    npcs        = 10L,
    oversample  = 30L,
    q_iter      = 3L,
    n_threads   = 2L,
    seed        = 42L
  )
  expect_equal(dim(res$embeddings), c(N, 10L))
  expect_true(all(is.finite(res$embeddings)))
  expect_true(all(is.finite(res$loadings)))
  expect_true(all(is.finite(res$leverage_score)))
  expect_lt(max(abs(res$embeddings)), 1e4)
  # Loadings must remain orthonormal (Q^T Q == I) without 1e7 jitter amplification
  gram_l <- crossprod(res$loadings)
  expect_lt(max(abs(gram_l - diag(10L))), 1e-4)

  # P1-17: Gene perfectly explained by covariate must not blow up via float cancellation
  cov_exact <- rep(c(0.0, 1.0), each = N / 2L)
  cnt_col <- cnt
  cnt_col[1L, ] <- ifelse(cov_exact == 1.0, 50L, 0L)
  # Equalize column sums roughly so Gene 1 lognorm is near-collinear with cov_exact
  p_fwl <- fastsc_norm_hvg_pca(cnt_col, mode = "lognorm", vars.to.regress = cov_exact,
                               n_hvg = 80L, npcs = 5L, threads = 2L, seed = 42L)
  expect_true(all(is.finite(p_fwl$embeddings)))
  expect_lt(max(abs(stats::cor(p_fwl$embeddings, cov_exact))), 1e-4)
})

test_that("P0-20, P0-21 & P1-21: Harmony constant-covariate pruning invariance, empty-cluster safety & aligned meta_data", {
  set.seed(3313)

  # P0-20 exact counterexample: 10 cells, batch A (9 cells at 1), batch B (1 cell at 11),
  # nclust = 2, theta = 0, lambda = 1, batch_prop_cutoff = 0.2
  Z_ce <- matrix(c(rep(1.0, 9L), 11.0), nrow = 10L, ncol = 1L)
  rownames(Z_ce) <- paste0("C", seq_len(10L))
  meta_ce <- data.frame(
    batch = c(rep("A", 9L), "B"),
    const_col = rep("CONST", 10L),
    row.names = rownames(Z_ce),
    stringsAsFactors = FALSE
  )

  h_single <- fastsc_harmony(
    Z_ce, meta_ce, vars_use = "batch",
    nclust = 2L, theta = 0.0, lambda = 1.0, batch_prop_cutoff = 0.2,
    max_iter_harmony = 1L, max_iter_cluster = 1L, threads = 2L, seed = 42L
  )
  h_with_const <- fastsc_harmony(
    Z_ce, meta_ce, vars_use = c("batch", "const_col"),
    nclust = 2L, theta = c(0.0, 0.0), lambda = c(1.0, 1.0), batch_prop_cutoff = 0.2,
    max_iter_harmony = 1L, max_iter_cluster = 1L, threads = 2L, seed = 42L
  )
  expect_equal(as.numeric(h_single), as.numeric(h_with_const), tolerance = 1e-6)
  # Pruned rare batch B must not shift majority batch A away from 1.0
  expect_equal(as.numeric(h_single[1:9, 1L]), rep(1.0, 9L), tolerance = 1e-5)

  # P0-02: Shuffled named meta_data must yield identical Harmony embeddings
  N <- 120L; D <- 8L
  Z <- matrix(stats::rnorm(N * D), nrow = N, ncol = D)
  rownames(Z) <- paste0("Cell_", seq_len(N))
  meta <- data.frame(
    batch = rep(c("B1", "B2", "B3"), length.out = N),
    tech  = rep(c("T1", "T2"), each = N / 2L),
    row.names = rownames(Z),
    stringsAsFactors = FALSE
  )
  perm <- sample(rownames(Z))
  h1 <- fastsc_harmony(Z, meta, vars_use = "batch", nclust = 6L, max_iter_harmony = 4L, threads = 2L, seed = 42L)
  h2 <- fastsc_harmony(Z, meta[perm, , drop = FALSE], vars_use = "batch",
                       nclust = 6L, max_iter_harmony = 4L, threads = 2L, seed = 42L)
  expect_equal(h1, h2, tolerance = 1e-6)

  # Vector lambda & multi-covariate pruning + empty-cluster stress (tiny sigma -> sharp assignment)
  h_multi <- fastsc_harmony(
    Z, meta, vars_use = c("batch", "tech"),
    nclust = 25L, sigma = 0.005, lambda = c(0.5, 2.0), batch_prop_cutoff = 0.25,
    max_iter_harmony = 3L, threads = 2L, seed = 42L
  )
  expect_equal(dim(h_multi), c(N, D))
  expect_true(all(is.finite(h_multi)))

  # Invalid sigma <= 0 must error
  expect_error(fastsc_harmony(Z, meta, vars_use = "batch", sigma = 0, threads = 2L), "sigma")
  expect_error(fastsc_harmony(Z, meta, vars_use = "batch", sigma = -0.1, threads = 2L), "sigma")
})

test_that("P1-22, P1-23 & P1-24: LISI NA neighbors, multi-label parity, SNN safety & exact Seurat GroupSingletons", {
  skip_if_not_installed("Matrix")
  set.seed(3314)

  # 1. P1-23: LISI with all-NA neighbors / all-NA labels must return NA_real_ (never 1.0!)
  knn_na <- list(
    idx  = matrix(NA_integer_, nrow = 5L, ncol = 4L),
    dist = matrix(0.5, nrow = 5L, ncol = 4L)
  )
  l_na <- FastSC:::fast_lisi_cpp(knn_na$idx, knn_na$dist, rep(1L, 5L), n_labels = 2L, perplexity = 2.0, n_threads = 2L)
  expect_true(all(is.na(l_na)))

  # 2. Multi-label fastsc_lisi (fast_lisi_multi_cpp) matches single-label fast_lisi_cpp identically
  N <- 150L; D <- 6L
  Z <- matrix(stats::rnorm(N * D), nrow = N, ncol = D)
  rownames(Z) <- paste0("LC", seq_len(N))
  meta <- data.frame(
    batch = rep(c("B1", "B2", "B3"), each = 50L),
    ctype = rep(c("T", "B", "M"), times = 50L),
    sparse_lbl = ifelse(seq_len(N) <= 10L, NA_character_, rep(c("X", "Y"), length.out = N)),
    row.names = rownames(Z),
    stringsAsFactors = FALSE
  )
  knn_obj <- RcppHNSW::hnsw_knn(Z, k = 25L, distance = "euclidean", n_threads = 2L, verbose = FALSE)
  lisi_multi <- fastsc_lisi(Z, meta, c("batch", "ctype", "sparse_lbl"), perplexity = 10.0, knn = knn_obj, threads = 2L)
  lisi_b <- fastsc_lisi(Z, meta, "batch", perplexity = 10.0, knn = knn_obj, threads = 2L)
  lisi_c <- fastsc_lisi(Z, meta, "ctype", perplexity = 10.0, knn = knn_obj, threads = 2L)
  lisi_s <- fastsc_lisi(Z, meta, "sparse_lbl", perplexity = 10.0, knn = knn_obj, threads = 2L)
  expect_equal(lisi_multi$batch, lisi_b$batch, tolerance = 1e-12)
  expect_equal(lisi_multi$ctype, lisi_c$ctype, tolerance = 1e-12)
  expect_equal(lisi_multi$sparse_lbl, lisi_s$sparse_lbl, tolerance = 1e-12)

  # Shuffled named meta_data in fastsc_lisi produces identical aligned scores
  perm <- sample(rownames(Z))
  lisi_shuf <- fastsc_lisi(Z, meta[perm, , drop = FALSE], c("batch", "ctype"), perplexity = 10.0, knn = knn_obj, threads = 2L)
  expect_equal(lisi_shuf$batch, lisi_multi$batch, tolerance = 1e-12)
  expect_equal(lisi_shuf$ctype, lisi_multi$ctype, tolerance = 1e-12)

  # 3. P1-22: SNN handles NA_INTEGER & duplicate neighbor indices without UB or wrong denominator
  k_dup <- matrix(c(
    1L, 2L, 2L, NA_integer_,
    2L, 1L, 1L, NA_integer_,
    3L, 4L, 4L, NA_integer_,
    4L, 3L, 3L, NA_integer_
  ), nrow = 4L, ncol = 4L, byrow = TRUE)
  snn_dup <- FastSC:::fast_snn_from_knn_cpp(k_dup, prune_snn = 0.0, n_threads = 2L)
  # Cells 1 & 2 share {1, 2} -> true dedup degree = 2, shared = 2 -> Jaccard = 2 / (2+2-2) = 1.0
  expect_true(length(snn_dup$weight) >= 2L)
  expect_equal(max(snn_dup$weight), 1.0, tolerance = 1e-12)

  # 4. P1-24: Exact Seurat 5.4.0 GroupSingletons average-connectivity counterexample!
  # Cluster 0 (big): size 100, total weight to singleton = 2.0 -> avg conn = 2 / 100 = 0.02
  # Cluster 1 (small): size 5, total weight to singleton = 1.0 -> avg conn = 1 / 5   = 0.20 (MUST WIN!)
  n_tot <- 106L
  cl_init <- c(rep(0L, 100L), rep(1L, 5L), 2L)
  # Symmetric SNN connecting cell 106 to cells 1 & 2 (weight 1 each) and cell 101 (weight 1)
  ii <- c(1L, 2L, 101L, 106L, 106L, 106L)
  jj <- c(106L, 106L, 106L, 1L, 2L, 101L)
  xx <- rep(1.0, length(ii))
  snn_sym <- Matrix::sparseMatrix(i = ii, j = jj, x = xx, dims = c(n_tot, n_tot))
  snn_sym <- methods::as(snn_sym, "dgCMatrix")

  cl_merged <- FastSC:::fast_group_singletons_cpp(snn_sym, cl_init, seed = 0L, relabel = FALSE)
  expect_identical(cl_merged[106L], 1L)

  # Upper-triangle-only SNN must give the exact same result
  snn_up <- Matrix::sparseMatrix(i = c(1L, 2L, 101L), j = c(106L, 106L, 106L),
                                 x = c(1.0, 1.0, 1.0), dims = c(n_tot, n_tot))
  cl_merged_up <- FastSC:::fast_group_singletons_cpp(methods::as(snn_up, "dgCMatrix"), cl_init, seed = 0L, relabel = FALSE)
  expect_identical(cl_merged_up[106L], 1L)
})

test_that("P0-19, P0-22, P1-02, P1-03 & Drop-In guards: full-matrix fingerprint, RunPCA fallback, saveRDS(ascii=NA), thread restoration", {
  skip_if_not_installed("Matrix")
  set.seed(3315)

  # 1. P0-22: Full-matrix fingerprint catches mutation at row 2, col 1 (missed by old 17-row sampler!)
  X <- matrix(stats::rnorm(100L * 10L), nrow = 100L, ncol = 10L)
  rownames(X) <- paste0("C", seq_len(100L))
  fp1 <- FastSC:::.fastsc_mat_fingerprint(X)
  X_mut <- X
  X_mut[2L, 1L] <- X_mut[2L, 1L] + 1e-6
  fp2 <- FastSC:::.fastsc_mat_fingerprint(X_mut)
  expect_false(identical(fp1, fp2))

  X_rn <- X
  rownames(X_rn)[50L] <- "C50_RENAMED"
  fp3 <- FastSC:::.fastsc_mat_fingerprint(X_rn)
  expect_false(identical(fp1, fp3))

  # 2. P1-03: fastsc_default_threads() respects OMP_THREAD_LIMIT
  old_omp_lim <- Sys.getenv("OMP_THREAD_LIMIT", unset = NA_character_)
  on.exit({
    if (is.na(old_omp_lim)) Sys.unsetenv("OMP_THREAD_LIMIT") else Sys.setenv(OMP_THREAD_LIMIT = old_omp_lim)
  }, add = TRUE)
  Sys.setenv(OMP_THREAD_LIMIT = "2")
  expect_lte(fastsc_default_threads(), 2L)
  if (is.na(old_omp_lim)) Sys.unsetenv("OMP_THREAD_LIMIT") else Sys.setenv(OMP_THREAD_LIMIT = old_omp_lim)

  # 3. P1-02: fastsc_activate() -> fastsc_deactivate() restores prior thread options & BLAS state
  old_opt_th <- getOption("fastsc.threads", NULL)
  on.exit(options(fastsc.threads = old_opt_th), add = TRUE)
  options(fastsc.threads = 3L)
  fastsc_activate(threads = 2L, verbose = FALSE)
  on.exit(fastsc_deactivate(verbose = FALSE), add = TRUE)
  st <- fastsc_status()
  expect_true("blas_threads" %in% names(st))
  expect_equal(getOption("fastsc.threads"), 2L)

  # 4. RunHarmony(data_mat = ...) works cleanly when `object` is omitted & supports vector lambda
  N_h <- 80L; D_h <- 6L
  Z_h <- matrix(stats::rnorm(N_h * D_h), nrow = N_h, ncol = D_h)
  rownames(Z_h) <- paste0("HC", seq_len(N_h))
  md_h <- data.frame(
    b1 = rep(c("A", "B"), each = N_h / 2L),
    b2 = rep(c("X", "Y"), times = N_h / 2L),
    row.names = rownames(Z_h),
    stringsAsFactors = FALSE
  )
  user_env <- new.env(parent = globalenv())
  user_env$Z_h <- Z_h
  user_env$md_h <- md_h
  h_drop <- evalq(RunHarmony(data_mat = Z_h, meta_data = md_h, vars_use = c("b1", "b2"),
                             lambda = c(0.5, 1.5), max_iter = 2L), envir = user_env)
  expect_equal(dim(h_drop), c(N_h, D_h))
  expect_true(all(is.finite(h_drop)))

  # 5. saveRDS(ascii = NA, compress = TRUE) rejects fast binary XDR path and falls back to base::saveRDS
  tf_na <- tempfile(fileext = ".rds")
  on.exit(unlink(tf_na), add = TRUE)
  user_env$tf_na <- tf_na
  user_env$x_small <- list(a = 1:5)
  # Some R releases accept NA to request hex ASCII. Others reject it.
  # Compare the same call with base R on the running interpreter.
  tf_base <- tempfile(fileext = ".rds")
  on.exit(unlink(tf_base), add = TRUE)
  reference <- tryCatch(base::saveRDS(user_env$x_small, tf_base, ascii = NA,
                                      compress = TRUE), error = identity)
  wrapped <- tryCatch(evalq(saveRDS(x_small, tf_na, ascii = NA, compress = TRUE),
                            envir = user_env), error = identity)
  if (inherits(reference, "error")) {
    expect_identical(class(wrapped), class(reference))
    expect_identical(conditionMessage(wrapped), conditionMessage(reference))
  } else {
    expect_identical(wrapped, reference)
    expect_identical(base::readRDS(tf_na), user_env$x_small)
    con_gz <- gzfile(tf_na, "rb")
    first_line <- tryCatch(readLines(con_gz, n = 1L, warn = FALSE),
                           finally = close(con_gz))
    expect_identical(first_line, "A")
  }
  # A supported text request must still be readable on both kinds of R.
  evalq(saveRDS(x_small, tf_na, ascii = TRUE, compress = TRUE), envir = user_env)
  expect_identical(base::readRDS(tf_na), user_env$x_small)
  con_gz <- gzfile(tf_na, "rb")
  expect_identical(tryCatch(readLines(con_gz, n = 1L, warn = FALSE),
                            finally = close(con_gz)), "A")

  # 6. Seurat drop-in guards: RunPCA tiny-N fallback (never returns NULL!),
  #    .fastsc_is_std_lognorm_assay without NormalizeData history, and multi-assay AggregateExpression
  if (requireNamespace("SeuratObject", quietly = TRUE) && requireNamespace("Seurat", quietly = TRUE)) {
    # Tiny N = 8 object triggers N < 10L inside RunPCA fast path -> MUST fall back to Seurat::RunPCA, NOT return NULL!
    cnt_sm <- Matrix::Matrix(matrix(stats::rpois(40L * 8L, lambda = 4.0), nrow = 40L, ncol = 8L), sparse = TRUE)
    cnt_sm <- methods::as(cnt_sm, "dgCMatrix")
    rownames(cnt_sm) <- paste0("G", seq_len(40L))
    colnames(cnt_sm) <- paste0("C", seq_len(8L))
    so_sm <- SeuratObject::CreateSeuratObject(counts = cnt_sm)
    # Without NormalizeData history, .fastsc_is_std_lognorm_assay MUST be FALSE
    expect_false(FastSC:::.fastsc_is_std_lognorm_assay(so_sm, "RNA"))
    so_sm <- Seurat::NormalizeData(so_sm, verbose = FALSE)
    expect_true(FastSC:::.fastsc_is_std_lognorm_assay(so_sm, "RNA"))
    so_sm <- Seurat::FindVariableFeatures(so_sm, nfeatures = 20L, verbose = FALSE)
    so_sm <- Seurat::ScaleData(so_sm, verbose = FALSE)

    user_env$so_sm <- so_sm
    so_pca <- evalq(RunPCA(so_sm, npcs = 3L, verbose = FALSE), envir = user_env)
    expect_true(inherits(so_pca, "Seurat"))
    expect_true("pca" %in% SeuratObject::Reductions(so_pca))

    # P0-19: ScaleData(vars.to.regress=..., scale.max=1) must fall back to Seurat::RunPCA
    # so non-commutative clip-order semantics match native Seurat exactly
    cnt_vtr <- Matrix::Matrix(matrix(stats::rpois(50L * 24L, lambda = 5.0), nrow = 50L, ncol = 24L), sparse = TRUE)
    cnt_vtr <- methods::as(cnt_vtr, "dgCMatrix")
    rownames(cnt_vtr) <- paste0("VG", seq_len(50L))
    colnames(cnt_vtr) <- paste0("VC", seq_len(24L))
    so_vtr <- SeuratObject::CreateSeuratObject(
      counts = cnt_vtr,
      meta.data = data.frame(cov = rep(c(0, 1), each = 12L), row.names = colnames(cnt_vtr))
    )
    so_vtr <- Seurat::NormalizeData(so_vtr, verbose = FALSE)
    so_vtr <- Seurat::FindVariableFeatures(so_vtr, nfeatures = 30L, verbose = FALSE)
    so_vtr <- Seurat::ScaleData(so_vtr, vars.to.regress = "cov", scale.max = 1.0, verbose = FALSE)
    so_vtr_ref <- Seurat::RunPCA(so_vtr, npcs = 5L, verbose = FALSE)
    user_env$so_vtr <- so_vtr
    so_vtr_drop <- evalq(RunPCA(so_vtr, npcs = 5L, verbose = FALSE), envir = user_env)
    expect_equal(
      abs(SeuratObject::Embeddings(so_vtr_drop, "pca")),
      abs(SeuratObject::Embeddings(so_vtr_ref, "pca")),
      tolerance = 1e-6
    )

    # Multi-assay object with assays = NULL in AggregateExpression must fall back & keep BOTH assays
    cnt_adt <- Matrix::Matrix(matrix(stats::rpois(5L * 8L, lambda = 3.0), nrow = 5L, ncol = 8L), sparse = TRUE)
    cnt_adt <- methods::as(cnt_adt, "dgCMatrix")
    rownames(cnt_adt) <- paste0("ADT", seq_len(5L))
    colnames(cnt_adt) <- colnames(cnt_sm)
    so_sm[["ADT"]] <- SeuratObject::CreateAssayObject(counts = cnt_adt)
    SeuratObject::Idents(so_sm) <- factor(rep(c("G1", "G2"), each = 4L))
    user_env$so_multi <- so_sm
    agg_both <- evalq(AggregateExpression(so_multi, assays = NULL, return.seurat = FALSE, verbose = FALSE),
                      envir = user_env)
    expect_true(all(c("RNA", "ADT") %in% names(agg_both)))
  }

  # Verify fastsc_deactivate() actually restores fastsc.threads back to 3L
  fastsc_deactivate(verbose = FALSE)
  expect_equal(getOption("fastsc.threads"), 3L)
})
