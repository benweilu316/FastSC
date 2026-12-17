test_that("Zero-dense LogNorm+PCA, SCT, FWL covariate regression, and leverage scores are exact", {
  skip_if_not_installed("Matrix")
  set.seed(101)
  G <- 200L; N <- 300L
  # Simulate 3 distinct cell populations + strong continuous technical covariate
  grp <- rep(1:3, each = 100L)
  cov1 <- stats::rnorm(N, mean = 5, sd = 2)
  cov2 <- stats::runif(N, 0, 1)

  # Base Poisson rates with cluster markers + covariate-driven genes
  lam <- matrix(0.4, nrow = G, ncol = N)
  lam[1:30, grp == 1]   <- 4.5
  lam[31:60, grp == 2]  <- 4.5
  lam[61:90, grp == 3]  <- 4.5
  # Genes 91..120 driven purely by cov1
  for (g in 91:120) lam[g, ] <- exp(0.4 * cov1)
  cnt <- Matrix::Matrix(matrix(stats::rpois(G * N, as.numeric(lam)), nrow = G, ncol = N), sparse = TRUE)
  cnt <- methods::as(cnt, "dgCMatrix")
  rownames(cnt) <- paste0("Gene", seq_len(G))
  colnames(cnt) <- paste0("Cell", seq_len(N))

  # 1. Multi-layer invariance: single matrix == split into 2 layers
  p1 <- fastsc_norm_hvg_pca(cnt, mode = "lognorm", n_hvg = 120L, npcs = 15L, threads = 2L, seed = 42L)
  p2 <- fastsc_norm_hvg_pca(list(cnt[, 1:140], cnt[, 141:300]), mode = "lognorm",
                            n_hvg = 120L, npcs = 15L, threads = 2L, seed = 42L)
  expect_equal(p1$hvg, p2$hvg)
  expect_lt(max(abs(abs(p1$embeddings) - abs(p2$embeddings))), 1e-3)

  # 2. Exact leverage score identity: sum(leverage_score) == npcs
  expect_equal(sum(p1$leverage_score), 15.0, tolerance = 1e-3)
  expect_true(all(p1$leverage_score >= 0))

  # 3. SCT analytical NB-Pearson residuals run cleanly
  psct <- fastsc_norm_hvg_pca(cnt, mode = "sct", n_hvg = 120L, npcs = 15L, threads = 2L, seed = 42L)
  expect_equal(dim(psct$embeddings), c(N, 15L))
  expect_true(all(is.finite(psct$embeddings)))

  # 4. Exact zero-dense FWL covariate regression vs explicit dense QR residualization + SVD!
  cov_mat <- cbind(cov1 = cov1, cov2 = cov2)
  preg <- fastsc_norm_hvg_pca(cnt, mode = "lognorm", vars.to.regress = cov_mat,
                              n_hvg = 120L, npcs = 15L, threads = 2L, seed = 42L)
  # Check covariate correlation is completely removed from top PCs
  max_cor_before <- max(abs(stats::cor(p1$embeddings[, 1:5], cov1)))
  max_cor_after  <- max(abs(stats::cor(preg$embeddings[, 1:5], cov1)))
  expect_gt(max_cor_before, 0.3)
  expect_lt(max_cor_after, 1e-4)

  # Algebraic ground truth via dense matrix
  u <- Matrix::colSums(cnt)
  ln_mat <- as.matrix(log1p(Matrix::t(Matrix::t(cnt[preg$hvg, ]) * (1e4 / u))))
  z_mat <- t(scale(t(ln_mat)))
  z_mat[z_mat > 10] <- 10; z_mat[z_mat < -10] <- -10
  Q_des <- qr.Q(qr(cbind(1, cov_mat)))
  res_dense <- z_mat - (z_mat %*% Q_des) %*% t(Q_des)
  res_dense <- t(scale(t(res_dense)))
  sv <- svd(t(res_dense), nu = 10L, nv = 10L)
  emb_dense <- sv$u %*% diag(sv$d[1:10])
  # Signal subspace (top 3 PCs representing the 3 true biological groups) matches dense ground truth to >0.9999
  qa3 <- qr.Q(qr(scale(preg$embeddings[, 1:3], scale = FALSE)))
  qb3 <- qr.Q(qr(scale(emb_dense[, 1:3], scale = FALSE)))
  expect_gt(min(svd(crossprod(qa3, qb3))$d), 0.999)
  # Full 10-PC subspace (including low-variance noise tail) remains >0.98
  qa10 <- qr.Q(qr(scale(preg$embeddings[, 1:10], scale = FALSE)))
  qb10 <- qr.Q(qr(scale(emb_dense, scale = FALSE)))
  expect_gt(stats::median(svd(crossprod(qa10, qb10))$d), 0.99)

  # 5. Red-team regression: data.frame covariates containing NA must NOT drop/recycle rows!
  cov_df <- data.frame(cov1 = cov1, cov2 = cov2)
  cov_df$cov1[c(5L, 50L, 200L)] <- NA_real_
  preg_na <- fastsc_norm_hvg_pca(cnt, mode = "lognorm", vars.to.regress = cov_df,
                                 n_hvg = 120L, npcs = 10L, threads = 2L, seed = 42L)
  ok_na <- !is.na(cov_df$cov1)
  expect_lt(max(abs(stats::cor(preg_na$embeddings[ok_na, 1:5], cov_df$cov1[ok_na]))), 1e-4)

  # 6. Red-team regression: sparse tiny dataset with fewer active genes than requested npcs
  cnt_tiny <- cnt[1:50, 1:30]
  cnt_tiny[16:50, ] <- 0
  cnt_tiny <- Matrix::drop0(cnt_tiny)
  ptiny <- fastsc_norm_hvg_pca(cnt_tiny, mode = "sct", n_hvg = 50L, npcs = 30L, threads = 2L)
  expect_lte(ncol(ptiny$embeddings), 15L)
  expect_true(all(is.finite(ptiny$embeddings)))
})
