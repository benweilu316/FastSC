test_that("Module A: OpenMP fuzzy simplicial set & TRLM spectral init match uwot/RSpectra exactly", {
  skip_if_not_installed("RcppHNSW")
  skip_if_not_installed("uwot")
  skip_if_not_installed("RSpectra")
  skip_if_not_installed("Matrix")

  set.seed(101)
  n_per <- 150L
  N <- 3L * n_per
  D <- 10L
  X <- rbind(
    matrix(rnorm(n_per * D, mean = 0.0, sd = 1.0), nrow = n_per),
    matrix(rnorm(n_per * D, mean = 0.9, sd = 1.0), nrow = n_per),
    matrix(rnorm(n_per * D, mean = -0.9, sd = 1.0), nrow = n_per)
  )

  k_nn <- 15L
  knn <- RcppHNSW::hnsw_knn(X, k = k_nn, distance = "euclidean", n_threads = 2L, verbose = FALSE)

  spec <- FastSC:::fast_umap_spectral_init_cpp(
    knn_idx = knn$idx,
    knn_dist = knn$dist,
    ndim = 2L,
    set_op_mix_ratio = 1.0,
    local_connectivity = 1.0,
    bandwidth = 1.0,
    tol = 1e-6,
    max_restarts = 200L,
    ncv = 0L,
    seed = 42L,
    n_threads = 4L,
    return_fgraph = TRUE
  )

  expect_true(isTRUE(spec$converged))
  expect_equal(spec$n_components, 1L)
  expect_true(inherits(spec$fgraph, "dgCMatrix"))
  expect_true(Matrix::isSymmetric(spec$fgraph, tol = 1e-12))
  expect_true(all(diff(spec$fgraph@p) > 0L))
  expect_true(all(Matrix::diag(spec$fgraph) == 0))
  expect_true(max(spec$residuals) < 1e-5)

  # Exact fuzzy simplicial set comparison vs uwot:::fuzzy_simplicial_set
  if (exists("fuzzy_simplicial_set", envir = asNamespace("uwot"), inherits = FALSE)) {
    fg_uwot <- uwot:::fuzzy_simplicial_set(
      nn = list(idx = knn$idx, dist = knn$dist),
      set_op_mix_ratio = 1.0,
      local_connectivity = 1.0,
      bandwidth = 1.0,
      n_threads = 1L,
      verbose = FALSE
    )
    diff_max <- max(abs(spec$fgraph - fg_uwot))
    expect_lt(diff_max, 1e-12)

    # Also test fractional set_op_mix_ratio & local_connectivity
    spec_mix <- FastSC:::fast_umap_spectral_init_cpp(
      knn_idx = knn$idx,
      knn_dist = knn$dist,
      ndim = 2L,
      set_op_mix_ratio = 0.5,
      local_connectivity = 1.5,
      bandwidth = 1.0,
      tol = 1e-5,
      n_threads = 2L,
      return_fgraph = TRUE
    )
    fg_uwot_mix <- uwot:::fuzzy_simplicial_set(
      nn = list(idx = knn$idx, dist = knn$dist),
      set_op_mix_ratio = 0.5,
      local_connectivity = 1.5,
      bandwidth = 1.0,
      n_threads = 1L,
      verbose = FALSE
    )
    expect_lt(max(abs(spec_mix$fgraph - fg_uwot_mix)), 1e-12)
  }

  # Exact normalized Laplacian eigenvalue & invariant subspace comparison vs RSpectra
  W <- spec$fgraph
  deg <- Matrix::rowSums(W)
  d_isq <- 1.0 / sqrt(deg)
  D_isq <- Matrix::Diagonal(x = d_isq)
  L_norm <- Matrix::Diagonal(N) - D_isq %*% W %*% D_isq
  rs <- RSpectra::eigs_sym(L_norm, k = 3L, which = "SM", opts = list(tol = 1e-8))
  ord <- order(rs$values)
  rs_vals <- rs$values[ord][2:3]
  rs_vecs <- rs$vectors[, ord, drop = FALSE][, 2:3, drop = FALSE]

  expect_lt(max(abs(spec$eigenvalues - rs_vals)), 1e-5)

  # Principal angles between 2D invariant subspaces: singular values of U_fast^T U_rs == 1
  sv <- svd(crossprod(spec$coords, rs_vecs))$d
  expect_gt(min(sv), 0.9999)

  # Direct dgCMatrix eigensolver matches end-to-end solver
  spec2 <- FastSC:::fast_spectral_eigs_cpp(W, ndim = 2L, tol = 1e-6, seed = 42L, n_threads = 2L)
  expect_true(isTRUE(spec2$converged))
  expect_lt(max(abs(spec2$eigenvalues - spec$eigenvalues)), 1e-6)
  expect_gt(min(svd(crossprod(spec2$coords, spec$coords))$d), 0.9999)
})

test_that("Module A: Disconnected graph safely signals non-convergence for fallback", {
  skip_if_not_installed("Matrix")
  # Two disjoint 10-cliques
  n1 <- 10L
  A1 <- matrix(1, n1, n1); diag(A1) <- 0
  W <- Matrix::bdiag(Matrix::Matrix(A1, sparse = TRUE), Matrix::Matrix(A1, sparse = TRUE))
  W <- methods::as(methods::as(W, "generalMatrix"), "CsparseMatrix")

  res <- FastSC:::fast_spectral_eigs_cpp(W, ndim = 2L, n_threads = 2L)
  expect_false(isTRUE(res$converged))
  expect_equal(res$n_components, 2L)
  expect_null(res$coords)
})

test_that("Module B: Native CSR exact Traag 2019 Leiden guarantees connectivity, quality & thread determinism", {
  skip_if_not_installed("Matrix")
  skip_if_not_installed("igraph")

  set.seed(2026)
  n_comm <- 5L
  sz <- 60L
  N <- n_comm * sz
  true_lbl <- rep(seq_len(n_comm), each = sz)

  # Weighted stochastic block model (strong intra-community, weak inter-community bridges)
  fi <- integer(0); tj <- integer(0); wt <- numeric(0)
  for (c in seq_len(n_comm)) {
    nodes <- ((c - 1L) * sz + 1L):(c * sz)
    # Ring backbone guaranteeing internal connectivity + random intra edges
    for (k in seq_len(sz)) {
      u <- nodes[k]
      v <- nodes[(k %% sz) + 1L]
      fi <- c(fi, min(u, v)); tj <- c(tj, max(u, v)); wt <- c(wt, 0.9)
    }
    for (u in nodes) {
      nbs <- sample(setdiff(nodes, u), 8L)
      for (v in nbs) {
        if (u < v) {
          fi <- c(fi, u); tj <- c(tj, v); wt <- c(wt, runif(1, 0.4, 0.9))
        }
      }
    }
  }
  # Sparse weak inter-community edges
  for (c1 in seq_len(n_comm - 1L)) {
    for (c2 in (c1 + 1L):n_comm) {
      u_set <- sample(((c1 - 1L) * sz + 1L):(c1 * sz), 4L)
      v_set <- sample(((c2 - 1L) * sz + 1L):(c2 * sz), 4L)
      for (k in seq_along(u_set)) {
        fi <- c(fi, u_set[k]); tj <- c(tj, v_set[k]); wt <- c(wt, 0.05)
      }
    }
  }
  # Deduplicate upper-triangle edges
  df_e <- aggregate(w ~ i + j, data = data.frame(i = fi, j = tj, w = wt), FUN = mean)
  snn <- Matrix::sparseMatrix(
    i = c(df_e$i, df_e$j, seq_len(N)),
    j = c(df_e$j, df_e$i, seq_len(N)),
    x = c(df_e$w, df_e$w, rep(1.0, N)),
    dims = c(N, N)
  )
  snn <- methods::as(snn, "dgCMatrix")

  ig <- igraph::graph_from_data_frame(df_e, directed = FALSE, vertices = seq_len(N))
  igraph::E(ig)$weight <- df_e$w

  # 1. Modularity objective: 1T vs 4T bit-exact determinism + 100% raw connectivity + quality vs igraph
  res_1t <- FastSC:::fast_leiden_cpp(
    snn, resolutions = c(0.5, 1.0), objective_function = "modularity",
    beta = 0.01, n_iterations = 5L, seed = 42L, group_singletons = TRUE, n_threads = 1L
  )
  res_4t <- FastSC:::fast_leiden_cpp(
    snn, resolutions = c(0.5, 1.0), objective_function = "modularity",
    beta = 0.01, n_iterations = 5L, seed = 42L, group_singletons = TRUE, n_threads = 4L
  )
  expect_identical(res_1t$clusters, res_4t$clusters)
  expect_identical(res_1t$raw_clusters, res_4t$raw_clusters)

  # Check 100% raw connectivity for every resolution
  for (r in seq_along(res_4t$raw_clusters)) {
    raw_cl <- res_4t$raw_clusters[[r]]
    for (cid in unique(raw_cl)) {
      sub_g <- igraph::induced_subgraph(ig, which(raw_cl == cid))
      expect_true(igraph::is_connected(sub_g))
    }
  }

  # Compare quality & partition accuracy vs igraph::cluster_leiden
  ig_cl <- igraph::cluster_leiden(ig, objective_function = "modularity",
                                  weights = igraph::E(ig)$weight,
                                  resolution = 1.0, n_iterations = 5L)
  q_ig <- igraph::modularity(ig, igraph::membership(ig_cl), weights = igraph::E(ig)$weight)
  q_fs <- res_4t$quality[2L]
  expect_gte(q_fs, q_ig - 0.01)

  # Check exact edgelist entrypoint matches dgCMatrix entrypoint identically
  res_el <- FastSC:::fast_leiden_edgelist_cpp(
    n_nodes = N, from1 = as.integer(df_e$i), to1 = as.integer(df_e$j), weight = as.numeric(df_e$w),
    resolutions = c(0.5, 1.0), objective_function = "modularity",
    beta = 0.01, n_iterations = 5L, seed = 42L, group_singletons = TRUE, n_threads = 4L
  )
  expect_identical(res_el$clusters, res_4t$clusters)
  expect_identical(res_el$raw_clusters, res_4t$raw_clusters)

  # 2. CPM objective: 100% raw connectivity + determinism
  res_cpm_1t <- FastSC:::fast_leiden_cpp(
    snn, resolutions = c(0.05, 0.15), objective_function = "CPM",
    beta = 0.01, n_iterations = 5L, seed = 42L, group_singletons = FALSE, n_threads = 1L
  )
  res_cpm_4t <- FastSC:::fast_leiden_cpp(
    snn, resolutions = c(0.05, 0.15), objective_function = "CPM",
    beta = 0.01, n_iterations = 5L, seed = 42L, group_singletons = FALSE, n_threads = 4L
  )
  expect_identical(res_cpm_1t$raw_clusters, res_cpm_4t$raw_clusters)
  for (r in seq_along(res_cpm_4t$raw_clusters)) {
    raw_cl <- res_cpm_4t$raw_clusters[[r]]
    for (cid in unique(raw_cl)) {
      sub_g <- igraph::induced_subgraph(ig, which(raw_cl == cid))
      expect_true(igraph::is_connected(sub_g))
    }
  }
})

test_that("Module C: Single-file self-indexed standard gzip RDS (FSCG0001) is 100% portable & exact", {
  skip_if_not_installed("Matrix")

  set.seed(303)
  v_dbl <- rnorm(200000L)
  v_dbl[1:5] <- c(NA_real_, NaN, Inf, -Inf, -0.0)
  v_int <- sample.int(100000L, 250000L, replace = TRUE)
  v_int[10] <- NA_integer_
  v_raw <- as.raw(sample(0:255, 700000L, replace = TRUE))

  # Large sparse dgCMatrix (> 1 MiB slots @i and @x)
  nr <- 1000L; nc <- 1000L
  nnz <- 200000L
  sp <- Matrix::sparseMatrix(
    i = sample.int(nr, nnz, replace = TRUE),
    j = sample.int(nc, nnz, replace = TRUE),
    x = rnorm(nnz),
    dims = c(nr, nc)
  )
  sp <- methods::as(sp, "dgCMatrix")

  # Rich nested object incl. shared references, dense matrix with dimnames, data.frame, S4 dgCMatrix
  obj <- list(
    dbl_a   = v_dbl,
    dbl_b   = v_dbl,
    int_v   = v_int,
    raw_v   = v_raw,
    sparse  = sp,
    mat_att = matrix(rnorm(4000L), nrow = 40L, dimnames = list(paste0("r", 1:40), paste0("c", 1:100))),
    df      = data.frame(id = paste0("cell_", 1:50), grp = factor(rep(letters[1:5], 10)), stringsAsFactors = FALSE),
    empty   = list()
  )

  tmp_dir <- tempfile("fscg_test_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  f_idx <- file.path(tmp_dir, "rich_indexed.rds")
  fast_saveRDS(obj, f_idx, format = "gzip", indexed = TRUE, threads = 4L,
               slab_min_bytes = 524288, progress = FALSE)

  # 1. Standard gzip magic + FSCG0001 index present
  con <- file(f_idx, "rb")
  magic2 <- readBin(con, "raw", n = 2L)
  close(con)
  expect_identical(magic2, as.raw(c(0x1f, 0x8b)))
  expect_true(FastSC:::fast_gzip_has_index_cpp(f_idx))

  # 2. External gzip -t integrity check (RFC 1952 compliance)
  gzip_bin <- unname(Sys.which("gzip"))
  if (nzchar(gzip_bin) && file.exists(gzip_bin)) {
    rc <- system2(gzip_bin, c("-t", shQuote(f_idx)), stdout = FALSE, stderr = FALSE)
    expect_equal(as.integer(rc), 0L)
  }

  # 3. Vanilla base::readRDS() reads bit-identically without FastSC!
  obj_base <- base::readRDS(f_idx)
  expect_true(identical(obj, obj_base))

  # 4. Direct indexed-gzip C++ reader (1T & 4T) succeeds and matches bit-identically!
  res_4t <- FastSC:::fast_read_indexed_gzip_cpp(f_idx, n_threads = 4L, show_progress = FALSE)
  expect_true(isTRUE(res_4t$ok))
  expect_true(identical(obj, res_4t$value))

  res_1t <- FastSC:::fast_read_indexed_gzip_cpp(f_idx, n_threads = 1L, show_progress = FALSE)
  expect_true(isTRUE(res_1t$ok))
  expect_true(identical(obj, res_1t$value))

  # 5. Public fast_readRDS(cache = "never") returns bit-identical object
  obj_fast <- fast_readRDS(f_idx, threads = 4L, cache = "never", progress = FALSE)
  expect_true(identical(obj, obj_fast))

  # 6. Top-level root atomic vector & tiny zero-slab object edge cases
  f_root <- file.path(tmp_dir, "root_vec.rds")
  fast_saveRDS(v_dbl, f_root, format = "gzip", indexed = TRUE, threads = 4L,
               slab_min_bytes = 524288, progress = FALSE)
  expect_true(FastSC:::fast_gzip_has_index_cpp(f_root))
  expect_true(identical(v_dbl, base::readRDS(f_root)))
  r_root <- FastSC:::fast_read_indexed_gzip_cpp(f_root, n_threads = 4L, show_progress = FALSE)
  expect_true(isTRUE(r_root$ok))
  expect_true(identical(v_dbl, r_root$value))

  tiny_obj <- list(a = 1:10, b = "small")
  f_tiny <- file.path(tmp_dir, "tiny.rds")
  fast_saveRDS(tiny_obj, f_tiny, format = "gzip", indexed = TRUE, threads = 2L, progress = FALSE)
  expect_true(FastSC:::fast_gzip_has_index_cpp(f_tiny))
  expect_true(identical(tiny_obj, base::readRDS(f_tiny)))
  r_tiny <- FastSC:::fast_read_indexed_gzip_cpp(f_tiny, n_threads = 2L, show_progress = FALSE)
  expect_true(isTRUE(r_tiny$ok))
  expect_true(identical(tiny_obj, r_tiny$value))

  # 7. indexed = FALSE produces unindexed standard gzip
  f_noidx <- file.path(tmp_dir, "unindexed.rds")
  fast_saveRDS(obj, f_noidx, format = "gzip", indexed = FALSE, threads = 4L,
               slab_min_bytes = 524288, progress = FALSE)
  expect_false(FastSC:::fast_gzip_has_index_cpp(f_noidx))
  expect_true(identical(obj, base::readRDS(f_noidx)))
  expect_true(identical(obj, fast_readRDS(f_noidx, threads = 4L, cache = "never", progress = FALSE)))

  # 8. Corruption resilience: tamper locator byte -> clean fallback (never silent corruption!)
  raw_bytes <- readBin(f_idx, "raw", n = file.info(f_idx)$size)
  f_bad_loc <- file.path(tmp_dir, "bad_loc.rds")
  bad_loc <- raw_bytes
  bad_loc[length(bad_loc) - 15L] <- xor(bad_loc[length(bad_loc) - 15L], as.raw(0x01))
  writeBin(bad_loc, f_bad_loc)
  expect_false(FastSC:::fast_gzip_has_index_cpp(f_bad_loc))
  r_bad <- FastSC:::fast_read_indexed_gzip_cpp(f_bad_loc, n_threads = 2L, show_progress = FALSE)
  expect_false(isTRUE(r_bad$ok))
  # Underlying gzip data stream is still valid, so fast_readRDS falls back cleanly & returns exact obj!
  expect_true(identical(obj, fast_readRDS(f_bad_loc, threads = 2L, cache = "never", progress = FALSE)))

  # Tamper index page byte -> CRC32 caught, clean fallback!
  f_bad_pg <- file.path(tmp_dir, "bad_pg.rds")
  bad_pg <- raw_bytes
  bad_pg[length(bad_pg) - 120L] <- xor(bad_pg[length(bad_pg) - 120L], as.raw(0x01))
  writeBin(bad_pg, f_bad_pg)
  expect_false(FastSC:::fast_gzip_has_index_cpp(f_bad_pg))
  expect_true(identical(obj, fast_readRDS(f_bad_pg, threads = 2L, cache = "never", progress = FALSE)))

  # Truncated file -> errors cleanly
  f_trunc <- file.path(tmp_dir, "trunc.rds")
  writeBin(raw_bytes[seq_len(as.integer(length(raw_bytes) / 2L))], f_trunc)
  expect_false(FastSC:::fast_gzip_has_index_cpp(f_trunc))
  expect_error(fast_readRDS(f_trunc, threads = 2L, cache = "never", progress = FALSE))
})

test_that("v4.0 Drop-In Seurat RunUMAP & FindClusters(algorithm=4) + Indexed Gzip Roundtrip", {
  skip_if_not_installed("SeuratObject")
  skip_if_not_installed("Seurat")
  skip_if_not_installed("RcppHNSW")
  skip_if_not_installed("uwot")

  set.seed(404)
  ng <- 80L; nc <- 180L
  counts <- Matrix::rsparsematrix(ng, nc, density = 0.25, rand.x = function(n) as.double(rpois(n, 4) + 1L))
  counts <- abs(methods::as(counts, "dgCMatrix"))
  rownames(counts) <- paste0("G", seq_len(ng))
  colnames(counts) <- paste0("C", seq_len(nc))
  so <- SeuratObject::CreateSeuratObject(counts = counts)
  pca_mat <- rbind(
    matrix(rnorm(60 * 10, 0), 60, 10),
    matrix(rnorm(60 * 10, 3), 60, 10),
    matrix(rnorm(60 * 10, -3), 60, 10)
  )
  rownames(pca_mat) <- colnames(counts)
  colnames(pca_mat) <- paste0("PC_", 1:10)
  so[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = pca_mat, key = "PC_", assay = "RNA")

  fastsc_activate(c("FindNeighbors", "FindClusters", "RunUMAP"), threads = 2L, verbose = FALSE)
  on.exit(fastsc_deactivate(verbose = FALSE), add = TRUE)

  so <- FindNeighbors(so, reduction = "pca", dims = 1:10, k.param = 15L, verbose = FALSE)
  # Pre-populate existing factor column with fewer levels to verify wholesale column replacement (0 NAs!)
  so@meta.data[["RNA_snn_res.0.8"]] <- factor(rep("0", nc), levels = "0")
  so <- FindClusters(so, algorithm = 4L, resolution = c(0.4, 0.8), random.seed = 42L, verbose = FALSE)
  expect_true("RNA_snn_res.0.4" %in% colnames(so@meta.data))
  expect_true("RNA_snn_res.0.8" %in% colnames(so@meta.data))
  expect_false(anyNA(so@meta.data[["RNA_snn_res.0.8"]]))
  expect_true("seurat_clusters" %in% colnames(so@meta.data))

  so <- RunUMAP(so, reduction = "pca", dims = 1:10, n.neighbors = 15L, n.epochs = 50L,
                seed.use = 42L, verbose = FALSE)
  expect_true("umap" %in% SeuratObject::Reductions(so))
  expect_equal(dim(SeuratObject::Embeddings(so, "umap")), c(nc, 2L))
  expect_true(all(is.finite(SeuratObject::Embeddings(so, "umap"))))

  # Indexed gzip roundtrip on actual Seurat S4 object
  tf <- tempfile(fileext = ".rds")
  on.exit(unlink(tf), add = TRUE)
  fast_saveRDS(so, tf, format = "gzip", indexed = TRUE, threads = 2L, slab_min_bytes = 1024, progress = FALSE)
  expect_true(FastSC:::fast_gzip_has_index_cpp(tf))
  expect_true(identical(so, base::readRDS(tf)))
  expect_true(identical(so, fast_readRDS(tf, threads = 2L, cache = "never", progress = FALSE)))
})
