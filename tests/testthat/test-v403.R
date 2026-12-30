test_that("Seurat marker compatibility rounds once, before the cutoff", {
  skip_if_not_installed("Seurat", minimum_version = "5.0.0")
  # Per-group fractions 50/1008 and 49/1008 straddle the rounded cutoff.
  n <- 1008L
  a <- matrix(1, nrow = 9, ncol = 2L * n,
              dimnames = list(paste0("G", 1:9), paste0("C", seq_len(2L * n))))
  a[1:2, ] <- 0
  a[1, 1:50] <- 1
  a[2, 1:49] <- 1
  so <- SeuratObject::CreateSeuratObject(counts = Matrix::Matrix(a, sparse = TRUE))
  SeuratObject::Idents(so) <- rep(c("A", "B"), each = n)
  so <- Seurat::NormalizeData(so, verbose = FALSE)
  fastsc_activate(threads = 2L, verbose = FALSE)
  on.exit(fastsc_deactivate(verbose = FALSE), add = TRUE)
  f <- as.environment("FastSC:dropin")
  args <- list(object = so, ident.1 = "A", ident.2 = "B", min.pct = .05,
               logfc.threshold = .25, verbose = FALSE)
  ref <- do.call(Seurat::FindMarkers, args)
  obs <- do.call(f$FindMarkers, args)
  expect_setequal(rownames(ref), rownames(obs))
  expect_true("G1" %in% rownames(obs))
  expect_false("G2" %in% rownames(obs))
  expect_equal(obs["G1", "pct.1"], 0.05)
  direct <- fastsc_find_markers(so, ident.1 = "A", ident.2 = "B", min.pct = .05)
  expect_false("G1" %in% rownames(direct))
  all <- f$FindAllMarkers(so, min.pct = .05, logfc.threshold = .25, verbose = FALSE)
  expect_true("G1" %in% all$gene)
  expect_false("G2" %in% all$gene)
})

test_that("Seurat gets its display names while native aggregation keeps raw labels", {
  skip_if_not_installed("Seurat", minimum_version = "5.0.0")
  m <- matrix(seq_len(120), 6L, dimnames = list(paste0("G", 1:6), paste0("cell", 1:20)))
  s <- SeuratObject::CreateSeuratObject(counts = Matrix::Matrix(m, sparse = TRUE))
  fastsc_activate(threads = 2L, verbose = FALSE)
  on.exit(fastsc_deactivate(verbose = FALSE), add = TRUE)
  f <- as.environment("FastSC:dropin")
  for (tags in list(c("C1_A", "C2_B"), c("3", "11"))) {
    s$grp <- factor(rep(tags, 10), levels = rev(tags))
    a <- Seurat::AggregateExpression(s, assays = "RNA", group.by = "grp", verbose = FALSE)$RNA
    b <- f$AggregateExpression(s, assays = "RNA", group.by = "grp", verbose = FALSE)$RNA
    expect_equal(as.matrix(a), as.matrix(b))
    expect_setequal(colnames(fastsc_pseudobulk(s, group.by = "grp")$counts), tags)
  }
})

test_that("balanced asymmetric triangles do not drop a disconnected pair", {
  x <- Matrix::sparseMatrix(i = c(1L, 4L), j = c(2L, 3L), x = c(1, 1), dims = c(4, 4))
  for (run in list(FastSC:::fast_leiden_cpp, FastSC:::fast_louvain_cpp)) {
    groups <- function(z) run(z, resolutions = .5, group_singletons = FALSE, n_threads = 1L)$clusters[[1L]]
    co <- function(cl) outer(cl, cl, "==")
    expect_identical(co(groups(x)), co(groups(x + Matrix::t(x))))
    expect_identical(co(groups(x)), co(c(1, 1, 2, 2)))
  }
})

test_that("stable neighbors and SNN edge order survive thread changes", {
  set.seed(5)
  x <- matrix(rnorm(12000), ncol = 6L)
  original <- options(fastsc.stable_neighbors = TRUE)
  on.exit(options(original), add = TRUE)
  run <- function(n) FastSC:::.fastsc_knn(x, 12L, "euclidean", 16L, 200L, 100L, n, FALSE)
  a <- run(1L)
  b <- run(3L)
  expect_identical(a$idx, b$idx)
  e1 <- FastSC:::fast_snn_from_knn_cpp(a$idx, n_threads = 1L)
  e2 <- FastSC:::fast_snn_from_knn_cpp(a$idx, n_threads = 3L)
  for (k in c("from","to","weight")) expect_identical(e1[[k]], e2[[k]])
})

test_that("reference graph mode leaves native Seurat calls visible", {
  old <- options(fastsc.reference_graph = TRUE)
  on.exit(options(old), add = TRUE)
  fastsc_activate(threads = 2L, verbose = FALSE)
  on.exit(fastsc_deactivate(verbose = FALSE), add = TRUE)
  active <- ls(as.environment("FastSC:dropin"))
  expect_false(any(c("FindNeighbors", "FindClusters") %in% active))
  expect_true(all(c("FindMarkers", "FindAllMarkers") %in% active))
})
