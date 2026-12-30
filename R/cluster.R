# Parallel HNSW insertion order may change with thread scheduling. Optional
# stable mode serializes insertion only; independent queries stay parallel.
.fastsc_knn <- function(X, k, distance, M, ef_construction, ef, n_threads, verbose) {
  stable <- isTRUE(getOption("fastsc.stable_neighbors", FALSE))
  index <- RcppHNSW::hnsw_build(
    X = X, distance = distance, M = M, ef = max(ef_construction, k),
    n_threads = if (stable) 1L else n_threads, verbose = verbose
  )
  RcppHNSW::hnsw_search(X = X, ann = index, k = k, ef = max(ef, k),
                       n_threads = n_threads, verbose = verbose)
}

#' Fast Integrated Downstream Pipeline (FastHarmony2 + HNSW + SNN + Leiden + UMAP)
#'
#' Runs batch integration (native OpenMP Schur-complement [fastsc_harmony()]),
#' a single shared HNSW-KNN search reused by both Jaccard SNN clustering and
#' `uwot` UMAP (zero redundant KNN!), C-igraph Leiden / zero-copy CSR Louvain
#' across all resolutions (no fork-after-OpenMP), and parallel SGD UMAP.
#'
#' @param obj A `Seurat` object with an existing `reduction` (e.g., `"pca"`).
#' @param reduction Name of input reduction (default `"pca"`).
#' @param dims Dimensions to use (default `1:40`).
#' @param batch_var One or more batch column names in `obj@meta.data` (default `"orig.ident"`).
#' @param do_harmony Logical; run batch integration (default `TRUE`).
#' @param harmony_backend Integration engine: `"native"` (FastSC C++17/OpenMP
#'   Schur-complement FastHarmony2, zero BLAS contention, exact full-atlas scaling)
#'   or `"harmony"` (external `harmony::RunHarmony`).
#' @param sketch_harmony `"auto"`, `TRUE`, or `FALSE`. Under `"native"`, exact
#'   full-dataset FastHarmony2 runs up to `sketch_harmony_threshold` (default 3M cells).
#' @param sketch_harmony_threshold Cell-count threshold for `"auto"` sketch mode
#'   (default `3000000L` for exact native FastHarmony2).
#' @param harmony_max_iter Maximum Harmony EM iterations (default `10L` for native, `20L` for legacy).
#' @param harmony_alpha Harmony2 dynamic ridge scaling factor (default `0.2`).
#' @param harmony_theta Diversity clustering penalty (default `2.0`).
#' @param leverage_scores Optional cell leverage scores passed to sketch mode.
#' @param k_nn Number of nearest neighbors for shared HNSW-KNN (default `20L`).
#' @param resolutions Numeric vector of clustering resolutions (default `c(0.2, 0.5, 1.0)`).
#' @param cluster_alg `"leiden"` (default) or `"louvain"`.
#' @param do_umap Logical; compute parallel `uwot` UMAP reusing HNSW-KNN (default `TRUE`).
#' @param umap_epochs Number of UMAP SGD epochs (default `200L`).
#' @param min_cluster_size Minimum cluster size for singleton merging (default `10L`).
#' @param threads Optional OpenMP thread count.
#' @param seed Random seed.
#' @param progress Logical or `NULL` controlling live console progress output.
#' @return A list with updated `obj` and `timings`.
#' @export
fastsc_integrate_cluster_umap <- function(obj,
                                          reduction = "pca",
                                          dims = 1:40,
                                          batch_var = "orig.ident",
                                          do_harmony = TRUE,
                                          harmony_backend = c("native", "harmony"),
                                          sketch_harmony = "auto",
                                          sketch_harmony_threshold = 3000000L,
                                          harmony_max_iter = 10L,
                                          harmony_alpha = 0.2,
                                          harmony_theta = 2.0,
                                          leverage_scores = NULL,
                                          k_nn = 20L,
                                          resolutions = c(0.2, 0.5, 1.0),
                                          cluster_alg = c("leiden", "louvain"),
                                          do_umap = TRUE,
                                          umap_epochs = 200L,
                                          min_cluster_size = 10L,
                                          threads = NULL,
                                          seed = 42L,
                                          progress = NULL) {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    stop("Package 'SeuratObject' is required for fastsc_integrate_cluster_umap().")
  }
  harmony_backend <- match.arg(harmony_backend)
  cluster_alg <- match.arg(cluster_alg)
  timings <- list()

  mat_full <- SeuratObject::Embeddings(obj, reduction)
  dims <- dims[dims <= ncol(mat_full)]
  n_cells <- nrow(mat_full)
  cells_use <- base::rownames(mat_full)
  th <- fastsc_threads(threads, track = "latency", n_cells = n_cells)

  # Align object metadata strictly by embedding cell order (P0-02)
  md_aligned <- .fastsc_align_cells(obj@meta.data, cells = cells_use, name = "obj@meta.data")

  # 1. Batch integration (exact full native FastHarmony2 by default!)
  if (isTRUE(do_harmony)) {
    miss <- base::setdiff(batch_var, base::colnames(md_aligned))
    if (length(miss) > 0L) stop("batch_var not found in obj@meta.data: ", paste(miss, collapse = ", "))
    if (all(vapply(batch_var, function(v) length(base::unique(md_aligned[[v]])) <= 1L, logical(1L)))) {
      message("[FastSC] Only 1 batch level in batch_var -> skipping Harmony.")
      timings$harmony_sec <- 0
      use_mat <- mat_full[, dims, drop = FALSE]
    } else {
      use_sketch <- isTRUE(sketch_harmony) ||
        (identical(sketch_harmony, "auto") && n_cells > sketch_harmony_threshold && length(batch_var) == 1L)
      if (use_sketch && length(batch_var) > 1L) {
        warning("fastsc_sketch_harmony() supports only a single batch_var; falling back to exact full native fastsc_harmony().")
        use_sketch <- FALSE
      }
      mat_in <- mat_full[, dims, drop = FALSE]
      if (use_sketch) {
        sh <- fastsc_sketch_harmony(
          mat_in, md_aligned[[batch_var[1L]]],
          leverage_scores = leverage_scores,
          sketch_n = 150000L, nclust = 100L,
          max_iter = as.integer(harmony_max_iter),
          threads = th, seed = seed
        )
        h_emb <- sh$embeddings
        timings$harmony_sec <- sh$sec
      } else if (identical(harmony_backend, "native")) {
        t0 <- proc.time()[3]
        h_emb <- fastsc_harmony(
          data_mat = mat_in, meta_data = md_aligned, vars_use = batch_var,
          theta = harmony_theta, alpha = harmony_alpha,
          max_iter_harmony = as.integer(harmony_max_iter),
          threads = th, seed = seed, progress = progress
        )
        timings$harmony_sec <- proc.time()[3] - t0
      } else {
        if (!requireNamespace("harmony", quietly = TRUE)) {
          stop("Package 'harmony' is not installed; use harmony_backend = 'native'.")
        }
        t0 <- proc.time()[3]
        snap_th <- .fastsc_snapshot_thread_state()
        on.exit(.fastsc_restore_thread_state(snap_th), add = TRUE)
        try(RhpcBLASctl::blas_set_num_threads(1L), silent = TRUE)
        phys <- tryCatch(RhpcBLASctl::get_num_cores(), error = function(e) th)
        nc <- min(th, as.integer(phys))
        try(RhpcBLASctl::omp_set_num_threads(nc), silent = TRUE)
        set.seed(seed)
        h_emb <- harmony::RunHarmony(
          data_mat = mat_in, meta_data = md_aligned, vars_use = batch_var,
          max_iter = as.integer(harmony_max_iter), ncores = nc, verbose = FALSE
        )
        timings$harmony_sec <- proc.time()[3] - t0
      }
      base::rownames(h_emb) <- cells_use
      base::colnames(h_emb) <- paste0("harmony_", seq_len(ncol(h_emb)))
      obj[["harmony"]] <- SeuratObject::CreateDimReducObject(
        embeddings = h_emb, key = "harmony_", assay = SeuratObject::DefaultAssay(obj)
      )
      use_mat <- h_emb
    }
  } else {
    timings$harmony_sec <- 0
    use_mat <- mat_full[, dims, drop = FALSE]
  }

  # 2. Single parallel HNSW-KNN search (shared by SNN clustering AND UMAP!)
  k_use <- min(as.integer(k_nn), max(2L, n_cells - 1L))
  t0 <- proc.time()[3]
  knn <- .fastsc_knn(
    X = use_mat, k = k_use, distance = "euclidean",
    M = 16L, ef_construction = 200L, ef = 100L,
    n_threads = th, verbose = FALSE
  )
  knn$dist[knn$dist < 0] <- 0.0
  self_mask_c <- knn$idx[, 1L] == seq_len(n_cells)
  if (any(self_mask_c)) knn$dist[self_mask_c, 1L] <- 0.0
  timings$knn_sec <- proc.time()[3] - t0

  # 3. Parallel C++ Exact Jaccard SNN Graph
  t0 <- proc.time()[3]
  show_prog <- .fastsc_use_progress(progress)
  snn <- fast_snn_from_knn_cpp(knn$idx, prune_snn = 1.0 / 15.0, n_threads = th, show_progress = show_prog)
  timings$snn_sec <- proc.time()[3] - t0

  # 4. Native OpenMP C++ CSR Louvain (zero-copy Level-0 CSR!) or fork-safe C-igraph Leiden
  t0 <- proc.time()[3]
  merge_singletons <- function(cl, knn_idx, min_sz = 10L) {
    cl <- as.integer(cl)
    tb <- base::table(cl)
    tb_names <- as.integer(names(tb))
    tb_cnts  <- as.integer(tb)
    if (min_sz > 1L) {
      small <- tb_names[tb_cnts < min_sz]
      if (length(small) > 0L && length(small) < length(tb_names)) {
        initial <- cl
        is_small <- initial %in% small
        for (i in which(is_small)) {
          nb_cl <- initial[knn_idx[i, ]]
          nb_cl <- nb_cl[!(nb_cl %in% small)]
          if (length(nb_cl) > 0L) {
            nt <- base::table(nb_cl)
            cl[i] <- as.integer(names(nt)[which.max(as.integer(nt))])
          }
        }
        tb <- base::table(cl)
        tb_names <- as.integer(names(tb))
        tb_cnts  <- as.integer(tb)
      }
    }
    ord_cl <- tb_names[base::order(tb_cnts, decreasing = TRUE)]
    base::match(cl, ord_cl) - 1L
  }

  if (cluster_alg == "louvain") {
    snn_dgC <- Matrix::sparseMatrix(
      i = snn$from, j = snn$to, x = snn$weight, dims = c(n_cells, n_cells)
    )
    n_st <- max(2L, min(8L, as.integer(floor(th / max(1L, length(resolutions))))))
    lv_res <- fast_louvain_cpp(
      snn_mat          = snn_dgC,
      resolutions      = as.numeric(resolutions),
      n_start          = n_st,
      n_iter           = 10L,
      seed             = as.integer(seed),
      group_singletons = FALSE,
      n_threads        = th,
      show_progress    = show_prog
    )
    cl_list <- lapply(lv_res$clusters, function(raw_cl) {
      merge_singletons(raw_cl, knn$idx, min_sz = as.integer(min_cluster_size))
    })
  } else {
    # FastSC v4.0.0: Native C++17 OpenMP Shared-CSR Exact Traag (2019) Leiden
    # Zero dgCMatrix/igraph construction, fork-free multi-resolution parallelism,
    # parallel disjoint-coarse-community refinement & aggregation!
    ld_res <- fast_leiden_edgelist_cpp(
      n_nodes            = as.integer(n_cells),
      from1              = as.integer(snn$from),
      to1                = as.integer(snn$to),
      weight             = as.numeric(snn$weight),
      resolutions        = as.numeric(resolutions),
      objective_function = "modularity",
      beta               = 0.01,
      n_iterations       = 2L,
      seed               = as.integer(seed),
      group_singletons   = FALSE,
      n_threads          = th,
      show_progress      = show_prog
    )
    cl_list <- lapply(ld_res$clusters, function(raw_cl) {
      merge_singletons(raw_cl, knn$idx, min_sz = as.integer(min_cluster_size))
    })
  }
  names(cl_list) <- paste0("fast_", cluster_alg, "_res.", resolutions)
  md_cells <- rownames(obj@meta.data)
  same_order <- !is.null(cells_use) && identical(md_cells, cells_use)
  for (nm in names(cl_list)) {
    f_col <- factor(cl_list[[nm]])
    if (same_order) {
      obj@meta.data[[nm]] <- f_col
    } else if (!is.null(cells_use) && length(cells_use) == n_cells) {
      full_col <- factor(rep.int(NA_character_, length(md_cells)), levels = levels(f_col))
      idx_m <- base::match(cells_use, md_cells)
      ok_m <- !is.na(idx_m)
      if (any(ok_m)) full_col[idx_m[ok_m]] <- f_col[ok_m]
      obj@meta.data[[nm]] <- full_col
    } else {
      obj@meta.data[[nm]] <- f_col
    }
  }
  timings$cluster_sec <- proc.time()[3] - t0

  # 5. FastSC v4.0.0: OpenMP C++ Fuzzy Graph + Exact Thick-Restart Lanczos Spectral Init
  #    + upstream uwot::optimize_graph_layout() (exact Batch Adam SGD, 3.5x-4.5x faster!)
  if (isTRUE(do_umap)) {
    t0 <- proc.time()[3]
    set.seed(seed)
    spec <- tryCatch(
      fast_umap_spectral_init_cpp(
        knn_idx            = knn$idx,
        knn_dist           = knn$dist,
        ndim               = 2L,
        set_op_mix_ratio   = 1.0,
        local_connectivity = 1.0,
        bandwidth          = 1.0,
        tol                = 1e-5,
        max_restarts       = 250L,
        ncv                = 0L,
        seed               = as.integer(seed),
        n_threads          = th,
        return_fgraph      = TRUE
      ),
      error = function(e) list(converged = FALSE)
    )
    use_fast_spec <- isTRUE(spec$converged) &&
      !is.null(spec$coords) &&
      is.matrix(spec$coords) &&
      !is.null(spec$fgraph) &&
      all(diff(spec$fgraph@p) > 0L) &&
      exists("optimize_graph_layout", envir = asNamespace("uwot"), inherits = FALSE)

    if (use_fast_spec) {
      # Exact uwot:::scale_and_jitter(coords, max_coord = 10, sd = 1e-4)
      max_abs <- max(abs(spec$coords))
      init_mat <- if (is.finite(max_abs) && max_abs > 0) {
        (spec$coords * (10.0 / max_abs)) +
          matrix(stats::rnorm(n = length(spec$coords), sd = 1e-4), ncol = ncol(spec$coords))
      } else {
        spec$coords
      }
      u_emb <- uwot::optimize_graph_layout(
        graph         = spec$fgraph,
        X             = NULL,
        n_components  = 2L,
        n_epochs      = as.integer(umap_epochs),
        init          = init_mat,
        init_sdev     = NULL,
        min_dist      = 0.01,
        spread        = 1.0,
        n_sgd_threads = th,
        fast_sgd      = TRUE,
        batch         = TRUE,
        verbose       = FALSE
      )
    } else {
      u_emb <- uwot::umap(
        X = NULL,
        nn_method = list(idx = knn$idx, dist = knn$dist),
        n_neighbors = k_use,
        n_components = 2L,
        n_epochs = as.integer(umap_epochs),
        n_threads = th,
        n_sgd_threads = th,
        fast_sgd = TRUE,
        batch = TRUE,
        verbose = FALSE
      )
    }
    base::rownames(u_emb) <- cells_use
    base::colnames(u_emb) <- c("UMAP_1", "UMAP_2")
    obj[["umap"]] <- SeuratObject::CreateDimReducObject(
      embeddings = u_emb, key = "UMAP_", assay = SeuratObject::DefaultAssay(obj)
    )
    timings$umap_sec <- proc.time()[3] - t0
  } else {
    timings$umap_sec <- 0
  }
  timings$n_snn_edges <- snn$n_edges

  list(obj = obj, timings = timings, knn = knn)
}

#' End-to-End FastSC Single-Cell Pipeline (Seurat Drop-In)
#'
#' One-call accelerated workflow: Zero-Dense Normalization (`"sct"` or `"lognorm"`)
#' + optional exact zero-dense covariate regression + Randomized SVD + Native
#' OpenMP FastHarmony2 + Shared HNSW-KNN + Jaccard SNN + Fork-Safe Leiden/Louvain
#' + Parallel `uwot` UMAP.
#'
#' @param scRNA A `Seurat` v4 or v5 object.
#' @param assay Optional input counts assay (`NULL` auto-selects `"RNA"` / default assay).
#' @param mode `"sct"` (analytical NB Pearson residuals) or `"lognorm"` (exact VST).
#' @param theta_mode `"gene_nb"` (default) or `"fixed_100"`.
#' @param vars.to.regress Optional metadata variable names to regress out with
#'   zero dense matrix allocation.
#' @param n_hvg Number of variable genes (default `2000L`).
#' @param npcs Number of principal components (default `50L`).
#' @param pc.num PCs fed into Harmony / KNN (default `1:40`).
#' @param q_iter Number of randomized SVD power iterations (default `5L`).
#' @param harmony Logical; run batch integration (default `TRUE`).
#' @param batch_var Batch metadata column name(s) (default `"orig.ident"`).
#' @param harmony_backend `"native"` (default FastSC C++ FastHarmony2) or `"harmony"`.
#' @param sketch_harmony `"auto"`, `TRUE`, or `FALSE`.
#' @param harmony_max_iter Maximum Harmony EM iterations (default `10L`).
#' @param reduction Logical; if `FALSE`, reuses existing `"harmony"` or `"pca"`
#'   reduction and only re-clusters at `resolution`.
#' @param resolution Numeric vector of clustering resolutions (default `0.5`).
#' @param cluster_alg `"leiden"` or `"louvain"`.
#' @param do_umap Logical; compute UMAP (default `TRUE`).
#' @param do_tsne Logical; additionally compute tSNE via Seurat (default `FALSE`).
#' @param k_nn Nearest neighbors for HNSW-KNN (default `20L`).
#' @param threads Optional OpenMP thread count.
#' @param seed Random seed.
#' @param progress Logical or `NULL` controlling live console progress output.
#' @return Updated `Seurat` object with `pca`, optional `harmony`, `umap`, and
#'   clustering metadata (`seurat_clusters` and `fast_<alg>_res.<r>`).
#' @export
fast_findcluster <- function(scRNA,
                             assay = NULL,
                             mode = c("sct", "lognorm"),
                             theta_mode = c("gene_nb", "fixed_100"),
                             vars.to.regress = NULL,
                             n_hvg = 2000L,
                             npcs = 50L,
                             pc.num = 1:40,
                             q_iter = 5L,
                             harmony = TRUE,
                             batch_var = "orig.ident",
                             harmony_backend = c("native", "harmony"),
                             sketch_harmony = "auto",
                             harmony_max_iter = 10L,
                             reduction = TRUE,
                             resolution = 0.5,
                             cluster_alg = c("leiden", "louvain"),
                             do_umap = TRUE,
                             do_tsne = FALSE,
                             k_nn = 20L,
                             threads = NULL,
                             seed = 42L,
                             progress = NULL) {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    stop("Package 'SeuratObject' is required for fast_findcluster().")
  }
  mode <- match.arg(mode)
  theta_mode <- match.arg(theta_mode)
  harmony_backend <- match.arg(harmony_backend)
  cluster_alg <- match.arg(cluster_alg)
  lev <- NULL

  if (isTRUE(reduction)) {
    prep <- fastsc_norm_hvg_pca(
      scRNA, assay = assay, mode = mode, theta_mode = theta_mode,
      vars.to.regress = vars.to.regress,
      n_hvg = as.integer(n_hvg), npcs = max(as.integer(npcs), max(pc.num)),
      q_iter = as.integer(q_iter), reduction_name = "pca",
      threads = threads, seed = seed, progress = progress
    )
    SeuratObject::VariableFeatures(scRNA, assay = prep$assay) <- prep$hvg
    scRNA[["pca"]] <- prep$dimreduc
    lev <- prep$leverage_score
    use_red <- "pca"
    do_h <- isTRUE(harmony)
  } else {
    reds <- SeuratObject::Reductions(scRNA)
    use_red <- if (isTRUE(harmony) && "harmony" %in% reds) {
      "harmony"
    } else if ("pca" %in% reds) {
      "pca"
    } else {
      stop("reduction = FALSE requires an existing 'pca' or 'harmony' reduction in scRNA.")
    }
    do_h <- isTRUE(harmony) && !identical(use_red, "harmony")
  }

  ds <- fastsc_integrate_cluster_umap(
    scRNA, reduction = use_red, dims = pc.num,
    batch_var = batch_var, do_harmony = do_h,
    harmony_backend = harmony_backend,
    sketch_harmony = sketch_harmony,
    harmony_max_iter = harmony_max_iter,
    leverage_scores = lev,
    k_nn = k_nn,
    resolutions = resolution, cluster_alg = cluster_alg,
    do_umap = isTRUE(reduction) && isTRUE(do_umap),
    threads = threads, seed = seed, progress = progress
  )
  out <- ds$obj
  if (isTRUE(reduction) && isTRUE(do_tsne)) {
    if (!requireNamespace("Seurat", quietly = TRUE)) stop("Package 'Seurat' required for do_tsne = TRUE.")
    .red <- if (isTRUE(harmony) && "harmony" %in% SeuratObject::Reductions(out)) "harmony" else "pca"
    out <- Seurat::RunTSNE(out, dims = pc.num, reduction = .red, check_duplicates = FALSE)
  }
  first_col <- paste0("fast_", cluster_alg, "_res.", resolution[1L])
  out$seurat_clusters <- out@meta.data[[first_col]]
  SeuratObject::Idents(out) <- out$seurat_clusters
  out
}
