test_that("FindMarkers(logfc=0, min.pct=0) matches stats::wilcox.test exactly & avoids p=0 underflow", {
  skip_if_not_installed("Matrix")
  set.seed(303)
  G <- 80L; N <- 400L
  grp <- rep(c("Ctrl", "Treat", "Other"), c(150L, 150L, 100L))
  lam <- matrix(0.5, nrow = G, ncol = N)
  lam[1:10, grp == "Treat"] <- 8.0   # strongly upregulated
  lam[11:20, grp == "Ctrl"] <- 6.0   # strongly downregulated
  cnt <- Matrix::Matrix(matrix(stats::rpois(G * N, as.numeric(lam)), nrow = G, ncol = N), sparse = TRUE)
  cnt <- methods::as(cnt, "dgCMatrix")
  rownames(cnt) <- paste0("G", seq_len(G))
  colnames(cnt) <- paste0("C", seq_len(N))

  # Split into 2 layers to verify multi-layer zero-copy invariance
  layers <- list(cnt[, 1:180], cnt[, 181:400])
  mk_v5 <- fastsc_find_markers(layers, ident.1 = "Treat", ident.2 = "Ctrl",
                               group_vec = grp, logfc.threshold = 0, min.pct = 0,
                               fc_mode = "seurat_v5", min.cells.gene = 0L, threads = 2L)
  mk_v4 <- fastsc_find_markers(layers, ident.1 = "Treat", ident.2 = "Ctrl",
                               group_vec = grp, logfc.threshold = 0, min.pct = 0,
                               fc_mode = "seurat_v4", min.cells.gene = 0L, threads = 2L)
  expect_equal(nrow(mk_v5), G) # ALL G genes preserved in GSEA mode!
  expect_true(all(is.finite(mk_v5$log10_p_val)))

  # Exact check against base R stats::wilcox.test(correct = FALSE) & both Seurat v5/v4 FC formulas
  u <- Matrix::colSums(cnt)
  i1 <- which(grp == "Treat"); i2 <- which(grp == "Ctrl")
  for (g_idx in c(1L, 5L, 15L, 40L, 70L)) {
    gn <- paste0("G", g_idx)
    v1 <- log1p(as.numeric(cnt[g_idx, i1]) * (1e4 / u[i1]))
    v2 <- log1p(as.numeric(cnt[g_idx, i2]) * (1e4 / u[i2]))
    wt <- suppressWarnings(stats::wilcox.test(v1, v2, exact = FALSE, correct = FALSE))
    expect_equal(mk_v5[gn, "p_val"], wt$p.value, tolerance = 1e-10)
    lfc_v5 <- log2(((sum(expm1(v1)) + 1.0) / length(i1)) / ((sum(expm1(v2)) + 1.0) / length(i2)))
    lfc_v4 <- log2((mean(expm1(v1)) + 1.0) / (mean(expm1(v2)) + 1.0))
    expect_equal(mk_v5[gn, "avg_log2FC"], lfc_v5, tolerance = 1e-6)
    expect_equal(mk_v4[gn, "avg_log2FC"], lfc_v4, tolerance = 1e-6)
  }

  # FindAllMarkers multi-layer consistency
  mka <- fastsc_find_all_markers(layers, group_vec = grp, logfc.threshold = 0,
                                 min.pct = 0, only.pos = FALSE, extra_cols = TRUE, threads = 2L)
  expect_true(all(c("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster", "gene", "auc", "log10_p_val", "fdr") %in% colnames(mka)))

  # Red-team regression: explicit stored zeros in dgCMatrix (non-drop0) must give identical results!
  cnt_ez <- cnt
  cnt_ez@x[seq_len(min(50L, length(cnt_ez@x)))] <- 0.0
  cnt_clean <- Matrix::drop0(cnt_ez)
  mk_ez <- fastsc_find_markers(cnt_ez, ident.1 = "Treat", ident.2 = "Ctrl",
                               group_vec = grp, logfc.threshold = 0, min.pct = 0,
                               min.cells.gene = 0L, threads = 2L)
  mk_cl <- fastsc_find_markers(cnt_clean, ident.1 = "Treat", ident.2 = "Ctrl",
                               group_vec = grp, logfc.threshold = 0, min.pct = 0,
                               min.cells.gene = 0L, threads = 2L)
  expect_equal(mk_ez[rownames(mk_cl), "p_val"], mk_cl$p_val, tolerance = 1e-12)
  expect_equal(mk_ez[rownames(mk_cl), "pct.1"], mk_cl$pct.1, tolerance = 1e-12)
})
