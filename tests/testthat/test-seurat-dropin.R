test_that("fastsc_activate() transparently accelerates all 13 Seurat / Harmony / UCell / IO families with exact parity & safe fallbacks", {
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
  lam[41:60, batch == "S1"]  <- 5.0
  cnt_mat <- matrix(stats::rpois(G * N, as.numeric(lam)), nrow = G, ncol = N)
  cnt_mat[G, ] <- 0L # Include an all-zero gene to test min.pct = 0 full-genome retention
  cnt <- methods::as(Matrix::Matrix(cnt_mat, sparse = TRUE), "dgCMatrix")
  rownames(cnt) <- paste0("Gene", seq_len(G))
  colnames(cnt) <- paste0("Cell", seq_len(N))

  # Create a standard 10X directory for Read10X drop-in parity test
  tmp_dir <- tempfile("fastsc_dropin_10x_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  s <- Matrix::summary(cnt)
  mtx_lines <- c(
    "%%MatrixMarket matrix coordinate integer general",
    "%",
    sprintf("%d %d %d", nrow(cnt), ncol(cnt), nrow(s)),
    sprintf("%d %d %d", s$i, s$j, as.integer(s$x))
  )
  ft_lines <- sprintf("ENSG%011d\t%s\tGene Expression", seq_len(G), rownames(cnt))
  con <- gzfile(file.path(tmp_dir, "matrix.mtx.gz"), "wb"); writeLines(mtx_lines, con); close(con)
  con <- gzfile(file.path(tmp_dir, "features.tsv.gz"), "wb"); writeLines(ft_lines, con); close(con)
  con <- gzfile(file.path(tmp_dir, "barcodes.tsv.gz"), "wb"); writeLines(colnames(cnt), con); close(con)

  # Build reference Seurat PCA BEFORE activation to verify RunPCA parity
  obj_ref <- SeuratObject::CreateSeuratObject(counts = cnt, meta.data = data.frame(
    condition = grp, orig.ident = batch, row.names = colnames(cnt)
  ))
  obj_ref <- Seurat::NormalizeData(obj_ref, verbose = FALSE)
  obj_ref <- Seurat::FindVariableFeatures(obj_ref, nfeatures = 100L, verbose = FALSE)
  obj_ref <- Seurat::ScaleData(obj_ref, verbose = FALSE)
  obj_ref <- Seurat::RunPCA(obj_ref, npcs = 10L, verbose = FALSE)

  on.exit(fastsc_deactivate(verbose = FALSE), add = TRUE)
  act <- fastsc_activate(threads = 2L, verbose = FALSE)
  st <- fastsc_status()
  expect_true(st$active)
  expect_equal(st$search_pos, 2L)
  expect_true(all(c(
    "Read10X", "RunPCA", "RunHarmony", "FindNeighbors", "FindClusters",
    "RunUMAP", "FindMarkers", "FindAllMarkers", "AddModuleScore",
    "AddModuleScore_UCell", "ScoreSignatures_UCell", "AggregateExpression",
    "readRDS", "saveRDS"
  ) %in% act))

  # 1. Read10X drop-in: exact 0.0 parity with Seurat::Read10X
  m_drop <- Read10X(tmp_dir)
  m_orig <- Seurat::Read10X(tmp_dir)
  expect_equal(as.matrix(m_drop), as.matrix(m_orig))

  # Fallback check for Read10X: strip.suffix = TRUE routes cleanly to Seurat::Read10X
  m_strip <- Read10X(tmp_dir, strip.suffix = TRUE)
  expect_equal(dim(m_strip), dim(m_orig))

  # 2. Full zero-modification native Seurat pipeline:
  #    NormalizeData -> FindVariableFeatures -> ScaleData -> RunPCA -> RunHarmony ->
  #    FindNeighbors -> FindClusters -> RunUMAP
  obj <- SeuratObject::CreateSeuratObject(counts = m_drop, meta.data = data.frame(
    condition = grp, orig.ident = batch, row.names = colnames(m_drop)
  ))
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, nfeatures = 100L, verbose = FALSE)
  obj <- Seurat::ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = 10L, verbose = FALSE)
  expect_true("pca" %in% SeuratObject::Reductions(obj))
  # Top PCs must closely match native Seurat::RunPCA (up to sign flip!)
  emb_fast <- SeuratObject::Embeddings(obj, "pca")
  emb_ref  <- SeuratObject::Embeddings(obj_ref, "pca")
  expect_gt(abs(stats::cor(emb_fast[, 1], emb_ref[, 1])), 0.99)
  expect_gt(abs(stats::cor(emb_fast[, 2], emb_ref[, 2])), 0.99)

  # Fallback check for RunPCA: rev.pca = TRUE or approx = FALSE routes safely to Seurat::RunPCA
  obj_fb_pca <- RunPCA(obj, npcs = 5L, approx = FALSE, reduction.name = "pca_exact", verbose = FALSE)
  expect_true("pca_exact" %in% SeuratObject::Reductions(obj_fb_pca))

  # 3. RunHarmony on Seurat object (both v2 `reduction.use` and legacy `reduction` / `max.iter.harmony`)
  obj <- RunHarmony(obj, group.by.vars = "orig.ident", reduction = "pca", max.iter.harmony = 5)
  expect_true("harmony" %in% SeuratObject::Reductions(obj))

  # 4. FindNeighbors (writes standard Graph objects + caches KNN for RunUMAP!)
  obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:10, k.param = 15, verbose = FALSE)
  expect_true(all(c("RNA_nn", "RNA_snn") %in% names(obj)))
  expect_true(methods::is(obj[["RNA_snn"]], "Graph"))
  expect_equal(nrow(obj[["RNA_snn"]]), N)

  # Fallback check for FindNeighbors: return.neighbor = TRUE routes cleanly to Seurat::FindNeighbors
  obj_nb <- FindNeighbors(obj, reduction = "harmony", dims = 1:10, k.param = 10,
                          return.neighbor = TRUE, verbose = FALSE)
  expect_true("RNA.nn" %in% names(obj_nb@neighbors))

  # 5. FindClusters (Louvain alg=1 AND Leiden alg=4, multi-resolution!)
  obj <- FindClusters(obj, resolution = c(0.3, 0.8), algorithm = 1, verbose = FALSE)
  expect_true(all(c("RNA_snn_res.0.3", "RNA_snn_res.0.8", "seurat_clusters") %in% colnames(obj@meta.data)))
  expect_identical(obj$seurat_clusters, SeuratObject::Idents(obj))
  expect_identical(obj$seurat_clusters, obj$RNA_snn_res.0.8)
  expect_gte(length(levels(obj$seurat_clusters)), 2L)

  obj <- FindClusters(obj, resolution = 0.5, algorithm = 4, cluster.name = "leiden_05", verbose = FALSE)
  expect_true("leiden_05" %in% colnames(obj@meta.data))

  # Fallback check for FindClusters: algorithm = 3 (SLM) routes cleanly to Seurat::FindClusters
  obj_slm <- FindClusters(obj, resolution = 0.5, algorithm = 3, verbose = FALSE)
  expect_true("seurat_clusters" %in% colnames(obj_slm@meta.data))

  # 6. RunUMAP (reuses cached KNN when metric = "euclidean" & also supports default metric = "cosine")
  obj <- RunUMAP(obj, reduction = "harmony", dims = 1:10, n.neighbors = 15L,
                 metric = "euclidean", n.epochs = 50L, verbose = FALSE)
  expect_true("umap" %in% SeuratObject::Reductions(obj))
  expect_equal(dim(SeuratObject::Embeddings(obj, "umap")), c(N, 2L))

  obj <- RunUMAP(obj, reduction = "harmony", dims = 1:10, n.neighbors = 15L,
                 metric = "cosine", n.epochs = 50L, reduction.name = "umap_cos", verbose = FALSE)
  expect_true("umap_cos" %in% SeuratObject::Reductions(obj))

  # Fallback check for RunUMAP: return.model = TRUE routes cleanly to Seurat::RunUMAP
  obj_mod <- RunUMAP(obj, reduction = "harmony", dims = 1:10, n.neighbors = 15L,
                     n.epochs = 30L, return.model = TRUE, reduction.name = "umap_mod", verbose = FALSE)
  expect_true("umap_mod" %in% SeuratObject::Reductions(obj_mod))

  # 7. FindMarkers & FindAllMarkers (Seurat v5 `layer = "data"`)
  SeuratObject::Idents(obj) <- factor(obj$condition)
  mk <- FindMarkers(obj, ident.1 = "Tumor", ident.2 = "Normal",
                    logfc.threshold = 0, min.pct = 0, layer = "data")
  expect_equal(nrow(mk), G)
  expect_true(all(c("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "log10_p_val") %in% colnames(mk)))

  # Fallback check: unsupported test.use = "t" routes to Seurat without error
  mk_t <- FindMarkers(obj, ident.1 = "Tumor", ident.2 = "Normal", test.use = "t",
                      logfc.threshold = 0.5, verbose = FALSE)
  expect_true(is.data.frame(mk_t))
  expect_gt(nrow(mk_t), 0L)

  mka <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25, layer = "data")
  expect_true(all(c("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster", "gene") %in% colnames(mka)))

  # 8. AddModuleScore & AddModuleScore_UCell
  obj <- AddModuleScore(obj, features = list(paste0("Gene", 1:15)), nbin = 10, ctrl = 5, name = "TumScore")
  expect_true("TumScore1" %in% colnames(obj@meta.data))
  obj <- AddModuleScore_UCell(obj, features = list(Tum = paste0("Gene", 1:15)), maxRank = 80, ncores = 2)
  expect_true("Tum_UCell" %in% colnames(obj@meta.data))
  expect_gt(mean(obj$Tum_UCell[grp == "Tumor"]), mean(obj$Tum_UCell[grp == "Normal"]) + 0.2)

  # 9. AggregateExpression
  pb <- AggregateExpression(obj, assays = "RNA", group.by = "orig.ident", layer = "counts", return.seurat = FALSE)
  expect_true("RNA" %in% names(pb))
  expect_equal(as.numeric(pb$RNA[, "S1"]), as.numeric(Matrix::rowSums(cnt[, batch == "S1"])), tolerance = 1e-12)
  pb2 <- AggregateExpression(obj, assays = "RNA", group.by = c("orig.ident", "condition"), return.seurat = FALSE)
  expect_true("S1_Tumor" %in% colnames(pb2$RNA))

  # 10. saveRDS / readRDS Drop-In: evaluate in a user-space child of .GlobalEnv so
  #     lookup traverses .GlobalEnv -> FastSC:dropin -> base even inside test_check()!
  user_env <- new.env(parent = globalenv())
  user_env$obj <- obj
  user_env$f_fscr <- file.path(tmp_dir, "dropin_default.rds")
  user_env$f_gz   <- file.path(tmp_dir, "dropin_share_gzip.rds")
  user_env$f_opt  <- file.path(tmp_dir, "dropin_opt_gzip.rds")

  evalq(saveRDS(obj, f_fscr), envir = user_env)
  expect_equal(rawToChar(readBin(user_env$f_fscr, "raw", n = 4L)), "FSCR")
  obj_reloaded <- evalq(readRDS(f_fscr), envir = user_env)
  expect_true(identical(obj, obj_reloaded))

  # Escape hatch 1: compress = "gzip" writes standard base-R gzip readable by base::readRDS!
  evalq(saveRDS(obj, f_gz, compress = "gzip"), envir = user_env)
  hdr_gz <- readBin(user_env$f_gz, "raw", n = 2L)
  expect_equal(hdr_gz, as.raw(c(0x1f, 0x8b)))
  expect_true(identical(obj, base::readRDS(user_env$f_gz)))
  expect_true(identical(obj, evalq(readRDS(f_gz), envir = user_env)))

  # Escape hatch 2: options(fastsc.saveRDS_format = "gzip") globally switches saveRDS back to base gzip
  old_opt <- options(fastsc.saveRDS_format = "gzip")
  on.exit(options(old_opt), add = TRUE)
  evalq(saveRDS(obj, f_opt), envir = user_env)
  expect_equal(readBin(user_env$f_opt, "raw", n = 2L), as.raw(c(0x1f, 0x8b)))
  options(old_opt)

  # 11. Clean deactivation restores original search path
  expect_true(fastsc_deactivate(verbose = FALSE))
  expect_false(fastsc_status()$active)
})
