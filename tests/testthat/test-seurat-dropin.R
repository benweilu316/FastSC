test_that("fastsc_activate() transparently accelerates Seurat / Harmony / UCell workflows and cleanly deactivates", {
  skip_if_not_installed("SeuratObject")
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  set.seed(606)
  G <- 150L; N <- 240L
  grp <- rep(c("Tumor", "Normal"), each = 120L)
  batch <- rep(rep(c("S1", "S2"), each = 60L), times = 2L)
  lam <- matrix(0.8, nrow = G, ncol = N)
  lam[1:20, grp == "Tumor"]  <- 8.0
  lam[21:40, grp == "Normal"] <- 6.0
  cnt_mat <- matrix(stats::rpois(G * N, as.numeric(lam)), nrow = G, ncol = N)
  cnt_mat[G, ] <- 0L # Include an all-zero gene to test min.pct = 0 full-genome retention
  cnt <- Matrix::Matrix(cnt_mat, sparse = TRUE)
  cnt <- methods::as(cnt, "dgCMatrix")
  rownames(cnt) <- paste0("Gene", seq_len(G))
  colnames(cnt) <- paste0("Cell", seq_len(N))

  obj <- SeuratObject::CreateSeuratObject(counts = cnt, meta.data = data.frame(
    condition = grp, orig.ident = batch, row.names = colnames(cnt)
  ))
  SeuratObject::Idents(obj) <- factor(obj$condition)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  prep <- fastsc_norm_hvg_pca(obj, mode = "lognorm", n_hvg = 100L, npcs = 15L, threads = 2L)
  obj[["pca"]] <- prep$dimreduc

  on.exit(fastsc_deactivate(verbose = FALSE), add = TRUE)
  act <- fastsc_activate(threads = 2L, verbose = FALSE)
  st <- fastsc_status()
  expect_true(st$active)
  expect_equal(st$search_pos, 2L)
  expect_true(all(c("FindMarkers", "FindAllMarkers", "RunHarmony", "AddModuleScore",
                    "AddModuleScore_UCell", "ScoreSignatures_UCell", "AggregateExpression") %in% act))

  # 1. Existing Seurat code runs unmodified via FastSC drop-in (including Seurat v5 `layer = "data"`)
  mk <- FindMarkers(obj, ident.1 = "Tumor", ident.2 = "Normal",
                    logfc.threshold = 0, min.pct = 0, layer = "data")
  expect_equal(nrow(mk), G)
  expect_true(all(c("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "log10_p_val") %in% colnames(mk)))

  # Fallback check: unsupported test.use = "t" transparently routes to Seurat without error
  mk_t <- FindMarkers(obj, ident.1 = "Tumor", ident.2 = "Normal", test.use = "t",
                      logfc.threshold = 0.5, verbose = FALSE)
  expect_true(is.data.frame(mk_t))
  expect_gt(nrow(mk_t), 0L)

  # 2. FindAllMarkers (Seurat v5 layer alias)
  mka <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25, layer = "data")
  expect_true(all(c("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster", "gene") %in% colnames(mka)))

  # 3. RunHarmony on Seurat object (both v2 `reduction.use` and legacy `reduction` / `max.iter.harmony`)
  obj <- RunHarmony(obj, group.by.vars = "orig.ident", reduction = "pca", max.iter.harmony = 5)
  expect_true("harmony" %in% SeuratObject::Reductions(obj))

  # 4. AddModuleScore & AddModuleScore_UCell (accepting common UCell `ncores` argument)
  obj <- AddModuleScore(obj, features = list(paste0("Gene", 1:15)), nbin = 10, ctrl = 5, name = "TumScore")
  expect_true("TumScore1" %in% colnames(obj@meta.data))
  obj <- AddModuleScore_UCell(obj, features = list(Tum = paste0("Gene", 1:15)), maxRank = 80, ncores = 2)
  expect_true("Tum_UCell" %in% colnames(obj@meta.data))
  expect_gt(mean(obj$Tum_UCell[grp == "Tumor"]), mean(obj$Tum_UCell[grp == "Normal"]) + 0.2)

  # 5. AggregateExpression (Seurat v5 `layer = "counts"` + multi-column `group.by`)
  pb <- AggregateExpression(obj, assays = "RNA", group.by = "orig.ident", layer = "counts", return.seurat = FALSE)
  expect_true("RNA" %in% names(pb))
  expect_equal(as.numeric(pb$RNA[, "S1"]), as.numeric(Matrix::rowSums(cnt[, batch == "S1"])), tolerance = 1e-12)
  pb2 <- AggregateExpression(obj, assays = "RNA", group.by = c("orig.ident", "condition"), return.seurat = FALSE)
  expect_true("S1_Tumor" %in% colnames(pb2$RNA))

  # 6. Clean deactivation restores original search path
  expect_true(fastsc_deactivate(verbose = FALSE))
  expect_false(fastsc_status()$active)
})
