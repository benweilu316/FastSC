test_that("Exact UCell, AddModuleScore, Pseudobulk, Sparse Cor (Pearson/Spearman) & zstd I/O work accurately", {
  skip_if_not_installed("Matrix")
  set.seed(404)
  G <- 150L; N <- 240L
  cnt <- Matrix::Matrix(matrix(stats::rpois(G * N, lambda = 1.2), nrow = G, ncol = N), sparse = TRUE)
  cnt[1:15, 1:120] <- stats::rpois(15L * 120L, lambda = 12.0)
  cnt <- methods::as(cnt, "dgCMatrix")
  rownames(cnt) <- paste0("Gene", seq_len(G))
  colnames(cnt) <- paste0("Cell", seq_len(N))
  layers <- list(cnt[, 1:100], cnt[, 101:240])

  # 1. Exact UCell manual check (including negative genes)
  sigs <- list(PosOnly = paste0("Gene", 1:10), Signed = c(paste0("Gene", 1:10), paste0("Gene", 50:54, "-")))
  uc <- fastsc_score_genes(layers, features = sigs, method = "ucell", max_rank = 60L, threads = 2L)
  expect_equal(dim(uc), c(N, 2L))
  # Cell 1 manual UCell verification for PosOnly
  v <- as.numeric(cnt[, 1])
  rk <- rep(61.0, G)
  nz <- which(v > 0)
  r_nz <- rank(-v[nz], ties.method = "average")
  r_nz[r_nz > 60] <- 61.0
  rk[nz] <- r_nz
  r_sig <- rk[1:10]
  u_ref <- 1.0 - (sum(r_sig) - 10 * 11 / 2) / (10 * 60)
  expect_equal(unname(uc[1, "PosOnly"]), u_ref, tolerance = 1e-10)
  expect_gt(mean(uc[1:120, "PosOnly"]), mean(uc[121:240, "PosOnly"]) + 0.2)

  # 2. AddModuleScore
  ms <- fastsc_score_genes(layers, features = list(M1 = paste0("Gene", 1:10)),
                           method = "seurat", nbin = 10L, ctrl = 5L, threads = 2L, seed = 42L)
  expect_gt(mean(ms[1:120, 1]), mean(ms[121:240, 1]))

  # 3. Exact Pseudobulk count sum error == 0
  grps <- rep(paste0("S", 1:6), each = 40L)
  pb <- fastsc_pseudobulk(layers, group_vec = grps, threads = 2L)
  expect_equal(as.numeric(pb$counts[, "S1"]), as.numeric(Matrix::rowSums(cnt[, 1:40])), tolerance = 1e-12)
  expect_equal(unname(pb$n_cells["S1"]), 40L)

  # 4. Exact Sparse Pearson & Tie-Corrected Spearman vs base R cor()
  target_y <- stats::rnorm(N)
  cp <- fastsc_gene_cor(layers, target = target_y, method = "pearson", min.cells.gene = 1L, threads = 2L)
  cs <- fastsc_gene_cor(layers, target = target_y, method = "spearman", min.cells.gene = 1L, threads = 2L)
  u <- Matrix::colSums(cnt)
  ln_dense <- log1p(t(t(as.matrix(cnt)) * (1e4 / u)))
  for (gn in paste0("Gene", c(1L, 25L, 80L, 140L))) {
    expect_equal(cp[gn, "cor"], stats::cor(ln_dense[gn, ], target_y, method = "pearson"), tolerance = 1e-10)
    expect_equal(cs[gn, "cor"], stats::cor(ln_dense[gn, ], target_y, method = "spearman"), tolerance = 1e-10)
  }

  # 5. fast_saveRDS / fast_readRDS round-trip
  tf <- tempfile(fileext = ".rds")
  on.exit(unlink(tf), add = TRUE)
  fast_saveRDS(pb, tf, threads = 2L)
  pb_back <- fast_readRDS(tf, threads = 2L)
  expect_equal(pb_back$counts, pb$counts)

  # 6. Red-team regression: small-G AddModuleScore with bin size < ctrl stays centered (~0)
  set.seed(505)
  cnt_sm <- Matrix::Matrix(matrix(stats::rpois(50L * 30L, 2.0), 50L, 30L), sparse = TRUE)
  cnt_sm <- methods::as(cnt_sm, "dgCMatrix")
  rownames(cnt_sm) <- paste0("SG", 1:50); colnames(cnt_sm) <- paste0("SC", 1:30)
  ms_sm <- fastsc_score_genes(cnt_sm, features = list(R1 = paste0("SG", 1:10)),
                              method = "seurat", nbin = 24L, ctrl = 100L, threads = 2L)
  expect_lt(abs(mean(ms_sm[, 1])), 0.3)

  # 7. Red-team regression: UCell missing genes treated as rank maxRank+1 (matching official UCell)
  uc_miss <- fastsc_score_genes(layers, features = list(M = c(paste0("Gene", 1:8), "NONEXISTENT_1", "NONEXISTENT_2")),
                                method = "ucell", max_rank = 60L, threads = 2L)
  r_m <- c(rk[1:8], 61.0, 61.0)
  u_miss_ref <- 1.0 - (sum(r_m) - 10 * 11 / 2) / (10 * 60)
  expect_equal(unname(uc_miss[1, 1]), u_miss_ref, tolerance = 1e-10)
})
