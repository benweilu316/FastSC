# ============================================================================
# FastSC v3.3.1 — Full-Pipeline Transparent Drop-In Acceleration Layer (13 Families)
# Usage:
#   library(FastSC)
#   fastsc_activate()   # Works whether called BEFORE or AFTER library(Seurat)!
#   library(Seurat)     # Existing Read10X / RunPCA / RunHarmony / FindNeighbors /
#                       # FindClusters / RunUMAP / FindMarkers / FindAllMarkers /
#                       # AddModuleScore / UCell / AggregateExpression /
#                       # readRDS / saveRDS calls auto-accelerate with 0 edits!
# ============================================================================

.FASTSC_ENV_NAME <- "FastSC:dropin"
.fastsc_dropin_state <- new.env(parent = emptyenv())
.fastsc_dropin_state$repin_active <- FALSE
.fastsc_dropin_state$drop_env <- NULL
.fastsc_dropin_state$hooks_registered <- FALSE
.fastsc_dropin_state$last_knn <- NULL
.fastsc_dropin_state$saved_threads <- NULL

.fastsc_repin_dropin <- function(pkgname = NULL, pkgpath = NULL) {
  if (!isTRUE(.fastsc_dropin_state$repin_active) || is.null(.fastsc_dropin_state$drop_env)) {
    return(invisible(NULL))
  }
  s <- search()
  idx <- which(s == .FASTSC_ENV_NAME)
  if (length(idx) == 1L && idx == 2L &&
      identical(base::as.environment(2L), .fastsc_dropin_state$drop_env)) {
    return(invisible(NULL))
  }
  if (length(idx) >= 1L) {
    detach(.FASTSC_ENV_NAME, character.only = TRUE)
  }
  base::attach(.fastsc_dropin_state$drop_env, pos = 2L, name = .FASTSC_ENV_NAME, warn.conflicts = FALSE)
  invisible(NULL)
}

# Strictly verify whether an assay's `data` layer is provably standard LogNormalize
# (scale.factor = 10000 by default). When NormalizeData command history is absent,
# returns FALSE so custom/unnormalized data layers safely fall back to native Seurat!
.fastsc_is_std_lognorm_assay <- function(object, assay_name, allow_custom_sf = FALSE) {
  if (is.null(assay_name) || !is.character(assay_name) || length(assay_name) != 1L || !nzchar(assay_name)) {
    return(FALSE)
  }
  if (assay_name %in% c("SCT", "integrated")) return(FALSE)
  avail <- tryCatch(SeuratObject::Assays(object), error = function(e) character(0))
  if (!(assay_name %in% avail)) return(FALSE)

  cmds <- tryCatch(object@commands, error = function(e) list())
  norm_key <- paste0("NormalizeData.", assay_name)
  if (!(norm_key %in% names(cmds))) {
    # Without NormalizeData history we cannot prove `data` matches LogNormalize(counts)
    return(FALSE)
  }

  np <- tryCatch(cmds[[norm_key]]@params, error = function(e) list())
  if (!is.null(np$normalization.method) && !identical(np$normalization.method, "LogNormalize")) {
    return(FALSE)
  }
  if (!isTRUE(allow_custom_sf) && !is.null(np$scale.factor)) {
    sf <- suppressWarnings(as.numeric(np$scale.factor)[1L])
    if (!is.finite(sf) || abs(sf - 10000) > 1e-6) return(FALSE)
  }
  TRUE
}

# Full-matrix deterministic content fingerprint (P0-22 fix):
# Hashes EVERY element + EVERY rowname via OpenMP C++ so any single-cell mutation
# anywhere in the matrix immediately invalidates cached KNN results!
.fastsc_mat_fingerprint <- function(mat) {
  if (!is.matrix(mat)) mat <- as.matrix(mat)
  nr <- nrow(mat); nc <- ncol(mat)
  if (nr == 0L || nc == 0L) return("")
  if (storage.mode(mat) != "double") storage.mode(mat) <- "double"
  rn <- base::rownames(mat)
  if (is.null(rn)) rn <- character(0)
  fast_mat_fingerprint_cpp(mat, rn, n_threads = min(8L, fastsc_threads(track = "latency", n_cells = nr)))
}

#' Activate Full-Pipeline Transparent Drop-In Acceleration for Seurat, Harmony & UCell
#'
#' Inserts a clean, reversible acceleration layer right after `.GlobalEnv` on
#' R's search path so existing scripts calling standard base R and Seurat
#' functions automatically execute on FastSC's exact C++17/OpenMP kernels with
#' **zero code changes**.
#'
#' Covers all **13 verified drop-in families**:
#' * **I/O**: `readRDS()` (FSCR v2/v1 + `igzip`/`pigz` legacy gzip), `saveRDS()`
#'   (universal standard gzip accelerated via `pigz`/`igzip` by default so every
#'   clean R session can `base::readRDS()` it; pass `compress = "fastsc"` or set
#'   `options(fastsc.saveRDS_format = "fastsc")` for 40-core zero-copy FSCR v2),
#'   `Read10X()` (C++17 `libdeflate`/zlib reader with `.zip` support).
#' * **Dimensionality Reduction & Integration**: `RunPCA()` (zero-dense SVD),
#'   `RunHarmony()` (native OpenMP FastHarmony2).
#' * **Graph, Clustering & UMAP**: `FindNeighbors()` (40-core HNSW + Jaccard SNN
#'   with verified full-matrix KNN caching), `FindClusters()` (native C++17 OpenMP
#'   shared-CSR Louvain + fork-safe C-igraph Leiden with C++ exact GroupSingletons),
#'   `RunUMAP()` (40-core HNSW + parallel `uwot` SGD).
#' * **DE, Scoring & Pseudobulk**: `FindMarkers()`, `FindAllMarkers()`,
#'   `AddModuleScore()`, `AddModuleScore_UCell()`, `ScoreSignatures_UCell()`,
#'   and `AggregateExpression()`.
#'
#' Saves pre-existing BLAS/OpenMP/RcppParallel thread settings on activation and
#' restores them completely on [fastsc_deactivate()].
#'
#' @param targets Character vector of functions/families to accelerate. Defaults
#'   to all 13 verified drop-in families:
#'   `c("Read10X", "RunPCA", "RunHarmony", "FindNeighbors", "FindClusters",`
#'   `"RunUMAP", "FindMarkers", "FindAllMarkers", "AddModuleScore", "UCell",`
#'   `"AggregateExpression", "readRDS", "saveRDS")`.
#' @param threads Optional OpenMP thread count (passed to [fastsc_set_threads()]).
#'   Defaults to `NULL` (adaptive load-aware scheduling with `OPENBLAS_NUM_THREADS = 1`).
#' @param verbose Logical; print activation summary (default `TRUE`).
#' @return Invisibly returns a character vector of activated function names.
#' @export
fastsc_activate <- function(targets = c("Read10X",
                                        "RunPCA",
                                        "RunHarmony",
                                        "FindNeighbors",
                                        "FindClusters",
                                        "RunUMAP",
                                        "FindMarkers",
                                        "FindAllMarkers",
                                        "AddModuleScore",
                                        "UCell",
                                        "AggregateExpression",
                                        "readRDS",
                                        "saveRDS"),
                            threads = NULL,
                            verbose = TRUE) {
  valid_targets <- c(
    "Read10X", "RunPCA", "RunHarmony", "FindNeighbors", "FindClusters",
    "RunUMAP", "FindMarkers", "FindAllMarkers", "AddModuleScore", "UCell",
    "AggregateExpression", "readRDS", "saveRDS"
  )
  targets <- match.arg(targets, choices = valid_targets, several.ok = TRUE)
  # Keep upstream graph calls untouched when reproducing a frozen Seurat
  # analysis. This applies to drop-in activation, not native fast_* APIs.
  if (isTRUE(getOption("fastsc.reference_graph", FALSE))) {
    targets <- setdiff(targets, c("FindNeighbors", "FindClusters"))
  }

  # Snapshot pre-activation thread state once so fastsc_deactivate() restores it cleanly (P1-02)
  if (is.null(.fastsc_dropin_state$saved_threads)) {
    .fastsc_dropin_state$saved_threads <- .fastsc_snapshot_thread_state()
  }

  fastsc_set_threads(threads = threads, blas_threads = 1L)

  # Clean any previous drop-in attachment so re-activation stays idempotent
  if (.FASTSC_ENV_NAME %in% search()) {
    detach(.FASTSC_ENV_NAME, character.only = TRUE)
  }

  drop_env <- new.env(parent = emptyenv())
  activated <- character(0)

  # ==========================================================================
  # 1. Drop-in Read10X (single-modality dir or .zip, 0.0 exact parity!)
  # ==========================================================================
  if ("Read10X" %in% targets) {
    drop_env$Read10X <- function(data.dir,
                                 gene.column = 2,
                                 cell.column = 1,
                                 unique.features = TRUE,
                                 strip.suffix = FALSE) {
      can_fast <- is.character(data.dir) && length(data.dir) == 1L &&
        is.null(names(data.dir)) &&
        file.exists(data.dir) &&
        identical(as.integer(cell.column), 1L) &&
        !isTRUE(strip.suffix) &&
        (as.integer(gene.column) %in% c(1L, 2L))

      if (can_fast) {
        p_exp <- path.expand(data.dir)
        is_zip <- !dir.exists(p_exp) && grepl("\\.zip$", p_exp, ignore.case = TRUE)
        fast_ok <- tryCatch({
          hdr <- fast_read_10x_headers_cpp(p_exp, is_zip, n_threads = 1L)[[1L]]
          ut <- unique(hdr$type[nzchar(hdr$type)])
          length(ut) <= 1L && length(hdr$symbol) > 0L
        }, error = function(e) FALSE)

        if (fast_ok) {
          return(fastsc_read_10x(
            path            = p_exp,
            gene_column     = as.integer(gene.column),
            feature_type    = NULL,
            unique_features = isTRUE(unique.features)
          ))
        }
      }

      if (!requireNamespace("Seurat", quietly = TRUE)) {
        stop("Package 'Seurat' is required for fallback Read10X() arguments.")
      }
      Seurat::Read10X(
        data.dir        = data.dir,
        gene.column     = gene.column,
        cell.column     = cell.column,
        unique.features = unique.features,
        strip.suffix    = strip.suffix
      )
    }
    activated <- c(activated, "Read10X")
  }

  # ==========================================================================
  # 2. Drop-in RunPCA (Zero-Dense LogNorm + Z-Score + SVD; safe native fallback)
  # ==========================================================================
  if ("RunPCA" %in% targets) {
    drop_env$RunPCA <- function(object,
                                assay = NULL,
                                features = NULL,
                                npcs = 50,
                                rev.pca = FALSE,
                                weight.by.var = TRUE,
                                verbose = TRUE,
                                ndims.print = 1:5,
                                nfeatures.print = 30,
                                reduction.name = "pca",
                                reduction.key = "PC_",
                                seed.use = 42,
                                ...) {
      extra_args <- list(...)
      extra_ok <- (length(extra_args) == 0L) ||
        (all(names(extra_args) %in% "approx") && isTRUE(extra_args$approx))

      can_fast <- base::inherits(object, "Seurat") &&
        !isTRUE(rev.pca) &&
        isTRUE(weight.by.var) &&
        extra_ok

      if (can_fast) {
        use_assay <- if (is.null(assay)) SeuratObject::DefaultAssay(object) else assay
        # Strictly require verified LogNormalize command history (never guess on custom data/scale.data)
        if (.fastsc_is_std_lognorm_assay(object, use_assay, allow_custom_sf = TRUE)) {
          norm_cmd  <- object@commands[[paste0("NormalizeData.", use_assay)]]
          scale_cmd <- object@commands[[paste0("ScaleData.", use_assay)]]

          scale_ok <- is.null(scale_cmd) || (
            is.null(scale_cmd@params$split.by) &&
              !identical(scale_cmd@params$do.scale, FALSE) &&
              !identical(scale_cmd@params$do.center, FALSE) &&
              !isTRUE(scale_cmd@params$use.umi) &&
              (is.null(scale_cmd@params$model.use) || identical(scale_cmd@params$model.use, "linear"))
          )

          clip_val <- if (!is.null(scale_cmd) && !is.null(scale_cmd@params$scale.max)) {
            as.numeric(scale_cmd@params$scale.max)[1L]
          } else {
            10.0
          }
          vtr <- if (!is.null(scale_cmd)) scale_cmd@params$vars.to.regress else NULL

          # P0-19 FWL clip-order guard:
          # Seurat::ScaleData(vars.to.regress=...) regresses FIRST, then scales & clips at scale.max.
          # Zero-dense FWL scales & clips BEFORE orthogonal projection, which is non-commutative
          # whenever scale.max is finite! Therefore fall back to native Seurat::RunPCA whenever
          # ScaleData used vars.to.regress with finite scale.max (explicit fastsc_norm_hvg_pca
          # retains the fast double-precision FWL engine).
          vtr_clip_safe <- is.null(vtr) || length(vtr) == 0L || !is.finite(clip_val)

          if (scale_ok && vtr_clip_safe) {
            # Encapsulate fast path in a local function so internal return(NULL) NEVER
            # exits RunPCA() directly and always falls through to Seurat::RunPCA!
            run_fast_pca <- function() {
              cl <- fastsc_get_counts_list(object, assay = use_assay)
              genes <- attr(cl, "genes")
              cells <- attr(cl, "cells")
              N <- length(cells)
              feat_use <- if (!is.null(features)) {
                base::intersect(as.character(features), genes)
              } else {
                base::intersect(SeuratObject::VariableFeatures(object, assay = use_assay), genes)
              }
              if (length(feat_use) < 2L || N < 10L) return(NULL)

              # If ScaleData ran, verify scale.data still exists and covers requested features
              if (!is.null(scale_cmd)) {
                sd_feats <- tryCatch({
                  ass_obj <- object[[use_assay]]
                  if (base::inherits(ass_obj, "Assay5")) {
                    if ("scale.data" %in% SeuratObject::Layers(ass_obj)) {
                      SeuratObject::Features(ass_obj, layer = "scale.data")
                    } else NULL
                  } else {
                    base::rownames(SeuratObject::GetAssayData(ass_obj, slot = "scale.data"))
                  }
                }, error = function(e) NULL)
                if (!is.null(sd_feats) && length(sd_feats) > 0L) {
                  feat_use <- base::intersect(feat_use, sd_feats)
                  if (length(feat_use) < 2L) return(NULL)
                }
              }

              sf <- if (!is.null(norm_cmd) && !is.null(norm_cmd@params$scale.factor)) {
                as.numeric(norm_cmd@params$scale.factor)[1L]
              } else {
                10000.0
              }
              if (!is.finite(sf) || sf <= 0) return(NULL)
              eff_clip <- if (is.finite(clip_val) && clip_val > 0) clip_val else 1e9

              cov_mat <- matrix(numeric(0), nrow = 0L, ncol = 0L)
              if (!is.null(vtr) && length(vtr) > 0L) {
                if (!is.character(vtr)) return(NULL)
                md <- .fastsc_get_metadata(object, cells = cells)
                if (is.null(md) || !all(vtr %in% colnames(md))) return(NULL)
                df_cov <- md[, vtr, drop = FALSE]
                mf <- stats::model.frame(~ . - 1, data = df_cov, na.action = stats::na.pass)
                mm <- stats::model.matrix(~ . - 1, data = mf)
                if (nrow(mm) != N) return(NULL)
                cov_mat <- matrix(as.numeric(mm), nrow = N, ncol = ncol(mm))
                if (any(!is.finite(cov_mat))) return(NULL)
              }

              th_lat <- fastsc_threads(track = "latency", n_cells = N)
              th_cmp <- fastsc_threads(track = "compute", n_cells = N)
              st <- fast_multilayer_stats_cpp(cl, scale_factor = sf, n_threads = th_lat)

              hvg_idx <- match(feat_use, genes)
              hvg_idx <- hvg_idx[!is.na(hvg_idx) & st$log_var[hvg_idx] > 0]
              if (length(hvg_idx) < 2L) return(NULL)

              npcs_use <- min(as.integer(npcs), length(hvg_idx) - 1L, N - 1L)
              if (npcs_use < 1L) return(NULL)

              pca_res <- fast_zero_dense_pca_cpp(
                counts_list         = cl,
                hvg_idx1            = as.integer(hvg_idx),
                cell_umi            = st$cell_umi,
                mode                = 0L,
                param1              = st$log_mean[hvg_idx],
                param2              = sqrt(st$log_var[hvg_idx]),
                res_mean            = numeric(length(hvg_idx)),
                cov_mat             = cov_mat,
                scale_after_regress = TRUE,
                scale_factor        = sf,
                clip_val            = eff_clip,
                npcs                = npcs_use,
                oversample          = 30L,
                q_iter              = 5L,
                n_threads           = th_cmp,
                seed                = as.integer(seed.use)
              )
              emb <- pca_res$embeddings
              ldg <- pca_res$loadings
              base::rownames(emb) <- cells
              base::colnames(emb) <- paste0(reduction.key, seq_len(npcs_use))
              base::rownames(ldg) <- genes[hvg_idx]
              base::colnames(ldg) <- paste0(reduction.key, seq_len(npcs_use))
              dr <- SeuratObject::CreateDimReducObject(
                embeddings = emb,
                loadings   = ldg,
                stdev      = as.numeric(pca_res$sdev),
                key        = reduction.key,
                assay      = use_assay,
                misc       = list(total.variance = as.numeric(length(hvg_idx)))
              )
              object[[reduction.name]] <- dr
              object
            }

            fast_res <- tryCatch(run_fast_pca(), error = function(e) NULL)
            if (!is.null(fast_res)) return(fast_res)
          }
        }
      }

      if (!requireNamespace("Seurat", quietly = TRUE)) {
        stop("Package 'Seurat' is required for fallback RunPCA() arguments.")
      }
      fb_args <- list(
        object = object, assay = assay, features = features, npcs = npcs,
        rev.pca = rev.pca, weight.by.var = weight.by.var, verbose = verbose,
        ndims.print = ndims.print, nfeatures.print = nfeatures.print,
        reduction.name = reduction.name, reduction.key = reduction.key,
        seed.use = seed.use
      )
      do.call(Seurat::RunPCA, c(fb_args, extra_args))
    }
    activated <- c(activated, "RunPCA")
  }

  # ==========================================================================
  # 3. Drop-in RunHarmony (Seurat object AND matrix interface; vector lambda!)
  # ==========================================================================
  if ("RunHarmony" %in% targets) {
    drop_env$RunHarmony <- function(object = NULL,
                                    group.by.vars = NULL,
                                    reduction.use = "pca",
                                    reduction = NULL,
                                    dims.use = NULL,
                                    theta = 2,
                                    lambda = NULL,
                                    sigma = 0.1,
                                    nclust = NULL,
                                    max_iter = 10,
                                    max.iter.harmony = NULL,
                                    reduction.save = "harmony",
                                    assay.use = NULL,
                                    plot_convergence = FALSE,
                                    project.dim = TRUE,
                                    meta_data = NULL,
                                    vars_use = NULL,
                                    data_mat = NULL,
                                    verbose = TRUE,
                                    ...) {
      extra_args <- list(...)
      use_red <- if (!is.null(reduction)) reduction else reduction.use
      use_iter <- if (!is.null(max.iter.harmony)) as.integer(max.iter.harmony) else as.integer(max_iter)

      # Strict contract check: unsupported options fall back cleanly to harmony::RunHarmony
      opts_ok <- !isTRUE(plot_convergence) &&
        !identical(project.dim, FALSE) &&
        length(extra_args) == 0L

      is_seurat_call <- !is.null(object) && base::inherits(object, "Seurat")

      if (opts_ok && is_seurat_call) {
        bvars <- if (!is.null(group.by.vars)) group.by.vars else vars_use
        if (is.null(bvars)) stop("Please specify group.by.vars for RunHarmony(seurat_obj, ...).")
        lam_ok <- is.null(lambda) || (is.numeric(lambda) && all(is.finite(lambda)) &&
                                      (length(lambda) == 1L || length(lambda) == length(bvars)))
        if (lam_ok) {
          emb_in <- SeuratObject::Embeddings(object, reduction = use_red)
          if (!is.null(dims.use)) emb_in <- emb_in[, dims.use, drop = FALSE]
          lam_arg <- if (is.null(lambda)) -1.0 else as.numeric(lambda)
          h_mat <- fastsc_harmony(
            data_mat         = emb_in,
            meta_data        = object@meta.data,
            vars_use         = bvars,
            nclust           = nclust,
            theta            = theta,
            sigma            = sigma,
            lambda           = lam_arg,
            max_iter_harmony = use_iter
          )
          base::rownames(h_mat) <- base::rownames(emb_in)
          base::colnames(h_mat) <- paste0(reduction.save, "_", seq_len(ncol(h_mat)))
          use_assay <- if (!is.null(assay.use)) assay.use else SeuratObject::DefaultAssay(object)
          object[[reduction.save]] <- SeuratObject::CreateDimReducObject(
            embeddings = h_mat,
            key        = paste0(reduction.save, "_"),
            assay      = use_assay
          )
          return(object)
        }
      }

      # Case B: Matrix interface — supports both RunHarmony(data_mat = M, meta_data = df, vars_use = v)
      # AND positional RunHarmony(M, df, v) without crashing when `object` is omitted!
      mat_in <- if (!is.null(data_mat)) data_mat else object
      md_in  <- if (!is.null(meta_data)) meta_data else group.by.vars
      vu_in  <- if (!is.null(vars_use)) vars_use else if (is.null(data_mat) && !is.null(object) && !is_seurat_call) use_red else NULL

      if (opts_ok && !is_seurat_call && !is.null(mat_in) && is.matrix(mat_in) &&
          !is.null(md_in) && (is.data.frame(md_in) || (is.atomic(md_in) && is.null(vu_in)))) {
        bvars_m <- if (!is.null(vu_in)) vu_in else if (is.data.frame(md_in)) base::colnames(md_in) else "batch"
        lam_ok <- is.null(lambda) || (is.numeric(lambda) && all(is.finite(lambda)) &&
                                      (length(lambda) == 1L || length(lambda) == length(bvars_m)))
        if (lam_ok && (is.null(vu_in) || is.character(vu_in))) {
          lam_arg <- if (is.null(lambda)) -1.0 else as.numeric(lambda)
          return(fastsc_harmony(
            data_mat         = mat_in,
            meta_data        = md_in,
            vars_use         = vu_in,
            nclust           = nclust,
            theta            = theta,
            sigma            = sigma,
            lambda           = lam_arg,
            max_iter_harmony = use_iter
          ))
        }
      }

      if (!requireNamespace("harmony", quietly = TRUE)) {
        stop("Package 'harmony' is required for fallback RunHarmony() signature.")
      }
      if (is_seurat_call) {
        fb_args <- list(
          object           = object,
          group.by.vars    = if (!is.null(group.by.vars)) group.by.vars else vars_use,
          reduction.use    = use_red,
          dims.use         = dims.use,
          theta            = theta,
          lambda           = lambda,
          sigma            = sigma,
          nclust           = nclust,
          max_iter         = use_iter,
          reduction.save   = reduction.save,
          assay.use        = assay.use,
          plot_convergence = plot_convergence,
          project.dim      = project.dim,
          verbose          = verbose
        )
        do.call(harmony::RunHarmony, c(fb_args, extra_args))
      } else {
        fb_args <- list(
          data_mat         = mat_in,
          meta_data        = md_in,
          vars_use         = vu_in,
          theta            = theta,
          lambda           = lambda,
          sigma            = sigma,
          nclust           = nclust,
          max_iter         = use_iter,
          plot_convergence = plot_convergence,
          verbose          = verbose
        )
        do.call(harmony::RunHarmony, c(fb_args, extra_args))
      }
    }
    activated <- c(activated, "RunHarmony")
  }

  # ==========================================================================
  # 4. Drop-in FindNeighbors (40-Core HNSW-KNN + Exact Jaccard SNN + Verified Cache!)
  # ==========================================================================
  if ("FindNeighbors" %in% targets) {
    drop_env$FindNeighbors <- function(object,
                                       reduction = "pca",
                                       dims = 1:10,
                                       assay = NULL,
                                       features = NULL,
                                       k.param = 20,
                                       return.neighbor = FALSE,
                                       compute.SNN = !return.neighbor,
                                       prune.SNN = 1 / 15,
                                       nn.method = "annoy",
                                       n.trees = 50,
                                       annoy.metric = "euclidean",
                                       nn.eps = 0,
                                       verbose = TRUE,
                                       do.plot = FALSE,
                                       graph.name = NULL,
                                       l2.norm = FALSE,
                                       cache.index = FALSE,
                                       ...) {
      extra_args <- list(...)
      can_fast <- base::inherits(object, "Seurat") &&
        is.null(features) &&
        !is.null(dims) &&
        (reduction %in% SeuratObject::Reductions(object)) &&
        !isTRUE(return.neighbor) &&
        !isTRUE(l2.norm) &&
        !isTRUE(do.plot) &&
        !isTRUE(cache.index) &&
        identical(as.numeric(nn.eps), 0) &&
        (nn.method %in% c("annoy", "hnsw")) &&
        (annoy.metric %in% c("euclidean", "cosine")) &&
        length(extra_args) == 0L

      if (can_fast) {
        emb_full <- SeuratObject::Embeddings(object, reduction = reduction)
        dims_int <- as.integer(dims)
        if (length(dims_int) >= 1L && all(dims_int >= 1L & dims_int <= ncol(emb_full))) {
          X <- emb_full[, dims_int, drop = FALSE]
          n_cells <- nrow(X)
          k_use <- min(as.integer(k.param), n_cells)
          if (n_cells >= 4L && k_use >= 2L) {
            cells <- rownames(X)
            use_assay <- if (!is.null(assay)) {
              assay
            } else {
              da <- tryCatch(SeuratObject::DefaultAssay(object[[reduction]]), error = function(e) NULL)
              if (is.null(da) || !nzchar(da)) SeuratObject::DefaultAssay(object) else da
            }
            th <- fastsc_threads(track = "latency", n_cells = n_cells)
            knn <- .fastsc_knn(
              X               = X,
              k               = k_use,
              distance        = annoy.metric,
              M               = 16L,
              ef_construction = 200L,
              ef              = max(100L, k_use * 2L),
              n_threads       = th,
              verbose         = FALSE
            )

            # Build exact Seurat Graph objects (nn + symmetric SNN with unit diagonal)
            i_nn <- rep.int(seq_len(n_cells), times = k_use)
            j_nn <- as.integer(knn$idx)
            ok_nn <- !is.na(j_nn) & j_nn >= 1L & j_nn <= n_cells
            nn_mat <- Matrix::sparseMatrix(
              i = i_nn[ok_nn], j = j_nn[ok_nn], x = 1.0,
              dims = c(n_cells, n_cells), dimnames = list(cells, cells)
            )
            nn_g <- SeuratObject::as.Graph(methods::as(nn_mat, "dgCMatrix"))
            methods::slot(nn_g, "assay.used") <- use_assay

            if (is.null(graph.name)) {
              nn_name  <- paste0(use_assay, "_nn")
              snn_name <- paste0(use_assay, "_snn")
            } else if (length(graph.name) == 1L) {
              # Seurat stores only the first graph when one name is supplied.
              nn_name <- graph.name
              compute.SNN <- FALSE
            } else {
              nn_name  <- graph.name[1L]
              snn_name <- graph.name[2L]
            }
            object[[nn_name]] <- nn_g

            if (isTRUE(compute.SNN)) {
              snn <- fast_snn_from_knn_cpp(knn$idx, prune_snn = as.numeric(prune.SNN), n_threads = th)
              diag_idx <- seq_len(n_cells)
              snn_mat <- Matrix::sparseMatrix(
                i = c(snn$from, snn$to, diag_idx),
                j = c(snn$to, snn$from, diag_idx),
                x = c(snn$weight, snn$weight, rep.int(1.0, n_cells)),
                dims = c(n_cells, n_cells),
                dimnames = list(cells, cells)
              )
              snn_g <- SeuratObject::as.Graph(methods::as(snn_mat, "dgCMatrix"))
              methods::slot(snn_g, "assay.used") <- use_assay
              object[[snn_name]] <- snn_g
            }

            # Cache KNN with full-matrix deterministic fingerprint (P0-22)
            .fastsc_dropin_state$last_knn <- list(
              idx     = knn$idx,
              dist    = knn$dist,
              metric  = annoy.metric,
              stable  = isTRUE(getOption("fastsc.stable_neighbors", FALSE)),
              k       = k_use,
              n_cells = n_cells,
              fp      = .fastsc_mat_fingerprint(X)
            )
            return(object)
          }
        }
      }

      if (!requireNamespace("Seurat", quietly = TRUE)) {
        stop("Package 'Seurat' is required for fallback FindNeighbors() arguments.")
      }
      fb_args <- list(
        object = object, reduction = reduction, dims = dims, assay = assay,
        features = features, k.param = k.param, return.neighbor = return.neighbor,
        compute.SNN = compute.SNN, prune.SNN = prune.SNN, nn.method = nn.method,
        n.trees = n.trees, annoy.metric = annoy.metric, nn.eps = nn.eps,
        verbose = verbose, do.plot = do.plot, graph.name = graph.name,
        l2.norm = l2.norm, cache.index = cache.index
      )
      do.call(Seurat::FindNeighbors, c(fb_args, extra_args))
    }
    activated <- c(activated, "FindNeighbors")
  }

  # ==========================================================================
  # 5. Drop-in FindClusters (Shared-CSR Louvain & Fork-Safe C-igraph Leiden +
  #    C++ Exact Seurat GroupSingletons)
  # ==========================================================================
  if ("FindClusters" %in% targets) {
    drop_env$FindClusters <- function(object,
                                      graph.name = NULL,
                                      cluster.name = NULL,
                                      modularity.fxn = 1,
                                      initial.membership = NULL,
                                      node.sizes = NULL,
                                      resolution = 0.8,
                                      method = NULL,
                                      algorithm = 1,
                                      leiden_method = c("leidenbase", "igraph"),
                                      leiden_objective_function = c("modularity", "CPM"),
                                      n.start = 10,
                                      n.iter = 10,
                                      random.seed = 0,
                                      group.singletons = TRUE,
                                      temp.file.location = NULL,
                                      edge.file.name = NULL,
                                      verbose = TRUE,
                                      ...) {
      extra_args <- list(...)
      alg_is_louvain <- identical(algorithm, 1) || identical(algorithm, 1L) || identical(algorithm, "louvain")
      alg_is_leiden  <- identical(algorithm, 4) || identical(algorithm, 4L) || identical(algorithm, "leiden")

      method_ok <- is.null(method) || (is.character(method) && length(method) == 1L && (method %in% c("matrix", "igraph")))
      leiden_method_ok <- !alg_is_leiden || missing(leiden_method) ||
        (is.character(leiden_method) && length(leiden_method) == 1L && identical(leiden_method, "igraph"))

      can_fast <- base::inherits(object, "Seurat") &&
        identical(as.numeric(modularity.fxn), 1) &&
        is.null(initial.membership) &&
        is.null(node.sizes) &&
        is.null(temp.file.location) &&
        is.null(edge.file.name) &&
        method_ok &&
        leiden_method_ok &&
        (alg_is_louvain || alg_is_leiden) &&
        length(extra_args) == 0L

      if (can_fast) {
        use_graph <- if (is.null(graph.name)) {
          paste0(SeuratObject::DefaultAssay(object), "_snn")
        } else {
          graph.name
        }
        if ((use_graph %in% names(object)) && methods::is(object[[use_graph]], "Graph")) {
          leiden_obj <- match.arg(leiden_objective_function)
          g_mat <- methods::as(object[[use_graph]], "dgCMatrix")
          n_cells <- ncol(g_mat)
          cells <- colnames(g_mat)
          if (is.null(cells) || anyNA(cells) || anyDuplicated(cells) ||
              !identical(cells, rownames(g_mat)) || !all(cells %in% colnames(object))) {
            stop("Graph row and column names must be identical, unique cell IDs in the object.")
          }
          th <- fastsc_threads(track = "latency", n_cells = n_cells)
          res_vec <- as.numeric(resolution)
          n_it <- max(1L, as.integer(n.iter))

          if (alg_is_louvain) {
            # Respect user-requested n.start exactly (never silently truncate by thread count!)
            n_st <- max(1L, as.integer(n.start))
            lv_res <- fast_louvain_cpp(
              snn_mat          = g_mat,
              resolutions      = res_vec,
              n_start          = n_st,
              n_iter           = n_it,
              seed             = as.integer(random.seed),
              group_singletons = isTRUE(group.singletons),
              n_threads        = th
            )
            cl_list <- lapply(lv_res$clusters, function(raw_cl) {
              factor(raw_cl, levels = as.character(sort(unique(raw_cl))))
            })
          } else {
            # FastSC v4.0.0: Native C++17 OpenMP Shared-CSR Exact Traag (2019) Leiden
            # Zero igraph edge-list overhead, fork-free multi-resolution parallelism,
            # parallel disjoint-coarse-community refinement & aggregation,
            # + built-in exact Seurat 5.4.0 GroupSingletons!
            ld_res <- fast_leiden_cpp(
              snn_mat            = g_mat,
              resolutions        = res_vec,
              objective_function = leiden_obj,
              beta               = 0.01,
              n_iterations       = n_it,
              seed               = as.integer(random.seed),
              group_singletons   = isTRUE(group.singletons),
              n_threads          = th
            )
            cl_list <- lapply(ld_res$clusters, function(raw_cl) {
              factor(raw_cl, levels = as.character(sort(unique(raw_cl))))
            })
          }

          default_names <- paste0(use_graph, "_res.", resolution)
          use_names <- if (is.null(cluster.name)) default_names else as.character(cluster.name)
          if (length(use_names) != length(cl_list)) {
            use_names <- default_names
          }
          md_cells <- rownames(object@meta.data)
          same_order <- identical(md_cells, cells)
          for (k in seq_along(cl_list)) {
            f_col <- cl_list[[k]]
            if (same_order) {
              # Replace column wholesale so existing factor columns with fewer levels never yield NA!
              object@meta.data[[use_names[k]]] <- f_col
            } else {
              full_col <- factor(rep.int(NA_character_, length(md_cells)), levels = levels(f_col))
              idx_m <- base::match(cells, md_cells)
              ok_m <- !is.na(idx_m)
              if (any(ok_m)) full_col[idx_m[ok_m]] <- f_col[ok_m]
              object@meta.data[[use_names[k]]] <- full_col
            }
          }
          last_col <- use_names[length(use_names)]
          SeuratObject::Idents(object) <- object@meta.data[[last_col]]
          if (all(use_names %in% default_names)) {
            object@meta.data[["seurat_clusters"]] <- SeuratObject::Idents(object)
          }
          return(object)
        }
      }

      if (!requireNamespace("Seurat", quietly = TRUE)) {
        stop("Package 'Seurat' is required for fallback FindClusters() arguments.")
      }
      fb_args <- list(
        object = object, graph.name = graph.name, cluster.name = cluster.name,
        modularity.fxn = modularity.fxn, initial.membership = initial.membership,
        node.sizes = node.sizes, resolution = resolution, method = method,
        algorithm = algorithm, leiden_method = leiden_method,
        leiden_objective_function = leiden_objective_function,
        n.start = n.start, n.iter = n.iter, random.seed = random.seed,
        group.singletons = group.singletons,
        temp.file.location = temp.file.location, edge.file.name = edge.file.name,
        verbose = verbose
      )
      do.call(Seurat::FindClusters, c(fb_args, extra_args))
    }
    activated <- c(activated, "FindClusters")
  }

  # ==========================================================================
  # 6. Drop-in RunUMAP (40-Core HNSW-KNN + Parallel uwot SGD + Verified Cache!)
  # ==========================================================================
  if ("RunUMAP" %in% targets) {
    drop_env$RunUMAP <- function(object,
                                 dims = NULL,
                                 reduction = "pca",
                                 features = NULL,
                                 graph = NULL,
                                 assay = NULL,
                                 nn.name = NULL,
                                 slot = "data",
                                 umap.method = "uwot",
                                 reduction.model = NULL,
                                 return.model = FALSE,
                                 n.neighbors = 30L,
                                 n.components = 2L,
                                 metric = "cosine",
                                 n.epochs = NULL,
                                 learning.rate = 1,
                                 min.dist = 0.3,
                                 spread = 1,
                                 set.op.mix.ratio = 1,
                                 local.connectivity = 1L,
                                 repulsion.strength = 1,
                                 negative.sample.rate = 5L,
                                 a = NULL,
                                 b = NULL,
                                 uwot.sgd = FALSE,
                                 uwot.approx.pow = FALSE,
                                 seed.use = 42L,
                                 metric.kwds = NULL,
                                 angular.rp.forest = FALSE,
                                 densmap = FALSE,
                                 dens.lambda = 2,
                                 dens.frac = 0.3,
                                 dens.var.shift = 0.1,
                                 verbose = TRUE,
                                 reduction.name = "umap",
                                 reduction.key = NULL,
                                 ...) {
      extra_args <- list(...)
      can_fast <- base::inherits(object, "Seurat") &&
        !is.null(dims) &&
        is.null(features) &&
        is.null(graph) &&
        is.null(nn.name) &&
        is.null(reduction.model) &&
        !isTRUE(return.model) &&
        !isTRUE(densmap) &&
        is.null(metric.kwds) &&
        (umap.method %in% c("uwot", "uwot-learn")) &&
        (metric %in% c("cosine", "euclidean")) &&
        (reduction %in% SeuratObject::Reductions(object)) &&
        length(extra_args) == 0L

      if (can_fast) {
        emb_full <- SeuratObject::Embeddings(object, reduction = reduction)
        dims_int <- as.integer(dims)
        if (length(dims_int) >= 1L && all(dims_int >= 1L & dims_int <= ncol(emb_full))) {
          X <- emb_full[, dims_int, drop = FALSE]
          n_cells <- nrow(X)
          k_use <- min(as.integer(n.neighbors), max(2L, n_cells - 1L))
          if (n_cells >= 5L && k_use >= 2L) {
            th <- fastsc_threads(track = "latency", n_cells = n_cells)
            fp <- .fastsc_mat_fingerprint(X)
            cached <- .fastsc_dropin_state$last_knn
            if (!is.null(cached) &&
                identical(cached$fp, fp) &&
                identical(cached$metric, metric) &&
                identical(cached$stable, isTRUE(getOption("fastsc.stable_neighbors", FALSE))) &&
                cached$k >= k_use &&
                cached$n_cells == n_cells) {
              nn_list <- list(
                idx  = cached$idx[, seq_len(k_use), drop = FALSE],
                dist = cached$dist[, seq_len(k_use), drop = FALSE]
              )
            } else {
              knn <- .fastsc_knn(
                X               = X,
                k               = k_use,
                distance        = metric,
                M               = 16L,
                ef_construction = 200L,
                ef              = max(100L, k_use * 2L),
                n_threads       = th,
                verbose         = FALSE
              )
              # Clamp float32 HNSW cosine self-distance rounding noise (+/- 5.96e-8) to exact 0.0
              knn$dist[knn$dist < 0] <- 0.0
              self_mask <- knn$idx[, 1L] == seq_len(n_cells)
              if (any(self_mask)) knn$dist[self_mask, 1L] <- 0.0
              nn_list <- list(idx = knn$idx, dist = knn$dist)
            }
            if (any(nn_list$dist < 0)) nn_list$dist[nn_list$dist < 0] <- 0.0
            self_mask0 <- nn_list$idx[, 1L] == seq_len(n_cells)
            if (any(self_mask0)) nn_list$dist[self_mask0, 1L] <- 0.0

            if (!is.null(seed.use)) set.seed(as.integer(seed.use))
            spec_seed <- if (!is.null(seed.use)) as.integer(seed.use) else 42L
            n_comp_i  <- as.integer(n.components)

            # FastSC v4.0.0: OpenMP C++ exact fuzzy simplicial set + Thick-Restart Lanczos
            # normalized Laplacian spectral init -> uwot::optimize_graph_layout()!
            spec <- tryCatch(
              fast_umap_spectral_init_cpp(
                knn_idx            = nn_list$idx,
                knn_dist           = nn_list$dist,
                ndim               = n_comp_i,
                set_op_mix_ratio   = as.numeric(set.op.mix.ratio),
                local_connectivity = as.numeric(local.connectivity),
                bandwidth          = 1.0,
                tol                = 1e-5,
                max_restarts       = 250L,
                ncv                = 0L,
                seed               = spec_seed,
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
              max_abs <- max(abs(spec$coords))
              init_mat <- if (is.finite(max_abs) && max_abs > 0) {
                (spec$coords * (10.0 / max_abs)) +
                  matrix(stats::rnorm(n = length(spec$coords), sd = 1e-4), ncol = ncol(spec$coords))
              } else {
                spec$coords
              }
              u_emb <- uwot::optimize_graph_layout(
                graph                = spec$fgraph,
                X                    = NULL,
                n_components         = n_comp_i,
                n_epochs             = if (is.null(n.epochs)) NULL else as.integer(n.epochs),
                learning_rate        = as.numeric(learning.rate),
                init                 = init_mat,
                init_sdev            = NULL,
                min_dist             = as.numeric(min.dist),
                spread               = as.numeric(spread),
                repulsion_strength   = as.numeric(repulsion.strength),
                negative_sample_rate = as.integer(negative.sample.rate),
                a                    = a,
                b                    = b,
                approx_pow           = isTRUE(uwot.approx.pow),
                pcg_rand             = !isTRUE(uwot.sgd),
                fast_sgd             = isTRUE(uwot.sgd),
                n_sgd_threads        = th,
                batch                = TRUE,
                verbose              = FALSE
              )
            } else {
              u_emb <- uwot::umap(
                X                    = NULL,
                nn_method            = nn_list,
                n_neighbors          = k_use,
                n_components         = n_comp_i,
                n_epochs             = if (is.null(n.epochs)) NULL else as.integer(n.epochs),
                learning_rate        = as.numeric(learning.rate),
                min_dist             = as.numeric(min.dist),
                spread               = as.numeric(spread),
                set_op_mix_ratio     = as.numeric(set.op.mix.ratio),
                local_connectivity   = as.numeric(local.connectivity),
                repulsion_strength   = as.numeric(repulsion.strength),
                negative_sample_rate = as.integer(negative.sample.rate),
                a                    = a,
                b                    = b,
                approx_pow           = isTRUE(uwot.approx.pow),
                pcg_rand             = !isTRUE(uwot.sgd),
                fast_sgd             = isTRUE(uwot.sgd),
                n_threads            = th,
                n_sgd_threads        = th,
                batch                = TRUE,
                verbose              = FALSE
              )
            }
            use_key <- if (is.null(reduction.key)) {
              paste0(gsub("[^A-Za-z0-9]", "", reduction.name), "_")
            } else {
              reduction.key
            }
            base::rownames(u_emb) <- base::rownames(X)
            base::colnames(u_emb) <- paste0(use_key, seq_len(ncol(u_emb)))
            use_assay <- if (!is.null(assay)) {
              assay
            } else {
              da <- tryCatch(SeuratObject::DefaultAssay(object[[reduction]]), error = function(e) NULL)
              if (is.null(da) || !nzchar(da)) SeuratObject::DefaultAssay(object) else da
            }
            object[[reduction.name]] <- SeuratObject::CreateDimReducObject(
              embeddings = u_emb,
              key        = use_key,
              assay      = use_assay
            )
            return(object)
          }
        }
      }

      if (!requireNamespace("Seurat", quietly = TRUE)) {
        stop("Package 'Seurat' is required for fallback RunUMAP() arguments.")
      }
      fb_args <- list(
        object = object, dims = dims, reduction = reduction, features = features,
        graph = graph, assay = if (is.null(assay)) SeuratObject::DefaultAssay(object) else assay,
        nn.name = nn.name, slot = slot, umap.method = umap.method,
        reduction.model = reduction.model, return.model = return.model,
        n.neighbors = n.neighbors, n.components = n.components, metric = metric,
        n.epochs = n.epochs, learning.rate = learning.rate, min.dist = min.dist,
        spread = spread, set.op.mix.ratio = set.op.mix.ratio,
        local.connectivity = local.connectivity, repulsion.strength = repulsion.strength,
        negative.sample.rate = negative.sample.rate, a = a, b = b,
        uwot.sgd = uwot.sgd, seed.use = seed.use,
        metric.kwds = metric.kwds, angular.rp.forest = angular.rp.forest,
        densmap = densmap, dens.lambda = dens.lambda, dens.frac = dens.frac,
        dens.var.shift = dens.var.shift, verbose = verbose,
        reduction.name = reduction.name, reduction.key = reduction.key
      )
      if (isTRUE(uwot.approx.pow)) fb_args$uwot.approx.pow <- TRUE
      do.call(Seurat::RunUMAP, c(fb_args, extra_args))
    }
    activated <- c(activated, "RunUMAP")
  }

  # ==========================================================================
  # 7. Drop-in FindMarkers (Seurat v4 & v5, exact Wilcoxon incl. logfc=0!)
  # ==========================================================================
  if ("FindMarkers" %in% targets) {
    drop_env$FindMarkers <- function(object,
                                     ident.1 = NULL,
                                     ident.2 = NULL,
                                     group.by = NULL,
                                     subset.ident = NULL,
                                     assay = NULL,
                                     slot = "data",
                                     layer = NULL,
                                     reduction = NULL,
                                     features = NULL,
                                     logfc.threshold = 0.1,
                                     test.use = "wilcox",
                                     min.pct = 0.01,
                                     min.diff.pct = -Inf,
                                     verbose = TRUE,
                                     only.pos = FALSE,
                                     max.cells.per.ident = Inf,
                                     random.seed = 1,
                                     latent.vars = NULL,
                                     min.cells.feature = 3,
                                     min.cells.group = 3,
                                     pseudocount.use = 1,
                                     mean.fxn = NULL,
                                     fc.name = NULL,
                                     base = 2,
                                     ...) {
      extra_args <- list(...)
      use_slot <- if (!is.null(layer)) layer else slot
      can_fast <- base::inherits(object, "Seurat") &&
        !is.null(ident.1) &&
        is.null(subset.ident) &&
        is.null(reduction) &&
        is.null(latent.vars) &&
        is.null(mean.fxn) &&
        is.null(fc.name) &&
        identical(test.use, "wilcox") &&
        identical(use_slot, "data") &&
        is.infinite(max.cells.per.ident) &&
        min.diff.pct <= 0 &&
        identical(as.numeric(base), 2) &&
        length(extra_args) == 0L

      if (can_fast) {
        use_assay <- if (is.null(assay)) SeuratObject::DefaultAssay(object) else assay
        if (identical(group.by, "ident")) group.by <- NULL
        fast_ok <- .fastsc_is_std_lognorm_assay(object, use_assay) && tryCatch({
          cl <- fastsc_get_counts_list(object, assay = use_assay)
          cells <- attr(cl, "cells")
          grp_raw <- if (is.null(group.by)) {
            as.character(SeuratObject::Idents(object)[cells])
          } else {
            as.character(object@meta.data[cells, group.by])
          }
          g1_n <- sum(grp_raw %in% as.character(ident.1))
          g2_n <- if (is.null(ident.2)) {
            sum(!(grp_raw %in% as.character(ident.1)) & !is.na(grp_raw))
          } else {
            sum((grp_raw %in% as.character(ident.2)) & !(grp_raw %in% as.character(ident.1)))
          }
          length(cl) >= 1L && g1_n >= as.integer(min.cells.group) && g2_n >= as.integer(min.cells.group)
        }, error = function(e) FALSE)

        if (fast_ok) {
          mc_gene <- if (as.numeric(min.pct) <= 0) 0L else 1L
          res <- .fastsc_find_markers(
            seurat_pct      = TRUE,
            obj             = object,
            ident.1         = ident.1,
            ident.2         = ident.2,
            group.by        = group.by,
            assay           = use_assay,
            logfc.threshold = as.numeric(logfc.threshold),
            min.pct         = as.numeric(min.pct),
            only.pos        = isTRUE(only.pos),
            pseudocount.use = as.numeric(pseudocount.use),
            fc_mode         = "seurat_v5",
            min.cells.gene  = mc_gene
          )
          if (!is.null(features)) {
            res <- res[res$gene %in% features, , drop = FALSE]
          }
          keep_cols <- c("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "log10_p_val", "auc")
          out <- res[, base::intersect(keep_cols, base::colnames(res)), drop = FALSE]
          return(out)
        }
      }

      if (!requireNamespace("Seurat", quietly = TRUE)) {
        stop("Package 'Seurat' is required for fallback FindMarkers() arguments.")
      }
      fb_args <- list(
        object = object, ident.1 = ident.1, ident.2 = ident.2, group.by = group.by,
        subset.ident = subset.ident, assay = assay, slot = slot, reduction = reduction,
        features = features, logfc.threshold = logfc.threshold, test.use = test.use,
        min.pct = min.pct, min.diff.pct = min.diff.pct, verbose = verbose,
        only.pos = only.pos, max.cells.per.ident = max.cells.per.ident,
        random.seed = random.seed, latent.vars = latent.vars,
        min.cells.feature = min.cells.feature, min.cells.group = min.cells.group,
        pseudocount.use = pseudocount.use, mean.fxn = mean.fxn, fc.name = fc.name,
        base = base
      )
      if (!is.null(layer)) fb_args$layer <- layer
      do.call(Seurat::FindMarkers, c(fb_args, extra_args))
    }
    activated <- c(activated, "FindMarkers")
  }

  # ==========================================================================
  # 8. Drop-in FindAllMarkers (exact 7-column Seurat data.frame!)
  # ==========================================================================
  if ("FindAllMarkers" %in% targets) {
    drop_env$FindAllMarkers <- function(object,
                                        assay = NULL,
                                        features = NULL,
                                        logfc.threshold = 0.1,
                                        test.use = "wilcox",
                                        slot = "data",
                                        layer = NULL,
                                        min.pct = 0.01,
                                        min.diff.pct = -Inf,
                                        node = NULL,
                                        verbose = TRUE,
                                        only.pos = FALSE,
                                        max.cells.per.ident = Inf,
                                        random.seed = 1,
                                        latent.vars = NULL,
                                        min.cells.feature = 3,
                                        min.cells.group = 3,
                                        pseudocount.use = 1,
                                        mean.fxn = NULL,
                                        fc.name = NULL,
                                        base = 2,
                                        return.thresh = 0.01,
                                        ...) {
      extra_args <- list(...)
      use_slot <- if (!is.null(layer)) layer else slot
      can_fast <- base::inherits(object, "Seurat") &&
        is.null(node) &&
        is.null(latent.vars) &&
        is.null(mean.fxn) &&
        is.null(fc.name) &&
        identical(test.use, "wilcox") &&
        identical(use_slot, "data") &&
        is.infinite(max.cells.per.ident) &&
        min.diff.pct <= 0 &&
        identical(as.numeric(base), 2) &&
        length(extra_args) == 0L

      if (can_fast) {
        use_assay <- if (is.null(assay)) SeuratObject::DefaultAssay(object) else assay
        cl_check <- if (.fastsc_is_std_lognorm_assay(object, use_assay)) {
          tryCatch(fastsc_get_counts_list(object, assay = use_assay), error = function(e) NULL)
        } else {
          NULL
        }

        if (!is.null(cl_check) && length(cl_check) >= 1L) {
          cells <- attr(cl_check, "cells")
          id_raw <- SeuratObject::Idents(object)[cells]
          id_non_na <- id_raw[!is.na(id_raw)]
          tb_id <- base::table(id_non_na)
          n_valid_tot <- sum(as.integer(tb_id))
          mcg <- max(1L, as.integer(min.cells.group))
          # P1-26 fix: verify BOTH group size AND rest-of-cells size >= min.cells.group
          cnts <- as.integer(tb_id)
          valid_mask <- (cnts >= mcg) & ((n_valid_tot - cnts) >= mcg)
          valid_grps <- names(tb_id)[valid_mask]
          if (length(tb_id) < 2L || length(valid_grps) < 1L) {
            return(data.frame(
              p_val = numeric(0), avg_log2FC = numeric(0), pct.1 = numeric(0),
              pct.2 = numeric(0), p_val_adj = numeric(0),
              cluster = factor(character(0)), gene = character(0),
              stringsAsFactors = FALSE
            ))
          }
          mc_gene <- if (as.numeric(min.pct) <= 0) 0L else 1L
          res <- .fastsc_find_all_markers(
            seurat_pct      = TRUE,
            obj             = object,
            assay           = use_assay,
            group.by        = NULL,
            only.pos        = isTRUE(only.pos),
            min.pct         = as.numeric(min.pct),
            logfc.threshold = as.numeric(logfc.threshold),
            pseudocount.use = as.numeric(pseudocount.use),
            fc_mode         = "seurat_v5",
            min.cells.gene  = mc_gene,
            extra_cols      = FALSE
          )
          invalid_grps <- names(tb_id)[!valid_mask]
          if (length(invalid_grps) > 0L && nrow(res) > 0L) {
            res <- res[!(as.character(res$cluster) %in% invalid_grps), , drop = FALSE]
            res$cluster <- droplevels(res$cluster)
          }
          if (!is.null(features)) res <- res[res$gene %in% features, , drop = FALSE]
          # Preserve FastSC's existing all-genes mode, including p = 1.
          if (is.finite(return.thresh) && return.thresh < 1.0) {
            res <- res[res$p_val < return.thresh, , drop = FALSE]
          }
          return(res)
        }
      }

      if (!requireNamespace("Seurat", quietly = TRUE)) {
        stop("Package 'Seurat' is required for fallback FindAllMarkers() arguments.")
      }
      fb_args <- list(
        object = object, assay = assay, features = features,
        logfc.threshold = logfc.threshold, test.use = test.use, slot = slot,
        min.pct = min.pct, min.diff.pct = min.diff.pct, node = node,
        verbose = verbose, only.pos = only.pos, max.cells.per.ident = max.cells.per.ident,
        random.seed = random.seed, latent.vars = latent.vars,
        min.cells.feature = min.cells.feature, min.cells.group = min.cells.group,
        pseudocount.use = pseudocount.use, mean.fxn = mean.fxn, fc.name = fc.name,
        base = base, return.thresh = return.thresh
      )
      if (!is.null(layer)) fb_args$layer <- layer
      do.call(Seurat::FindAllMarkers, c(fb_args, extra_args))
    }
    activated <- c(activated, "FindAllMarkers")
  }

  # ==========================================================================
  # 9. Drop-in AddModuleScore
  # ==========================================================================
  if ("AddModuleScore" %in% targets) {
    drop_env$AddModuleScore <- function(object,
                                        features,
                                        pool = NULL,
                                        nbin = 24,
                                        ctrl = 100,
                                        k = FALSE,
                                        assay = NULL,
                                        name = "Cluster",
                                        seed = 1,
                                        search = FALSE,
                                        slot = "data",
                                        layer = NULL,
                                        ...) {
      extra_args <- list(...)
      use_slot <- if (!is.null(layer)) layer else slot
      if (base::inherits(object, "Seurat") && is.null(pool) && !isTRUE(k) && !isTRUE(search) &&
          identical(use_slot, "data") && is.list(features) && length(extra_args) == 0L) {
        use_assay <- if (is.null(assay)) SeuratObject::DefaultAssay(object) else assay
        has_counts <- .fastsc_is_std_lognorm_assay(object, use_assay) && tryCatch({
          length(fastsc_get_counts_list(object, assay = use_assay)) >= 1L
        }, error = function(e) FALSE)
        if (has_counts) {
          f_named <- features
          names(f_named) <- paste0(name, seq_along(features))
          return(fastsc_score_genes(
            obj         = object,
            features    = f_named,
            method      = "seurat",
            assay       = use_assay,
            nbin        = as.integer(nbin),
            ctrl        = as.integer(ctrl),
            add_to_meta = TRUE,
            seed        = as.integer(seed)
          ))
        }
      }
      if (!requireNamespace("Seurat", quietly = TRUE)) {
        stop("Package 'Seurat' is required for fallback AddModuleScore().")
      }
      fb_args <- list(
        object = object, features = features, pool = pool, nbin = nbin, ctrl = ctrl,
        k = k, assay = assay, name = name, seed = seed, search = search, slot = slot
      )
      if (!is.null(layer)) fb_args$layer <- layer
      do.call(Seurat::AddModuleScore, c(fb_args, extra_args))
    }
    activated <- c(activated, "AddModuleScore")
  }

  # ==========================================================================
  # 10. Drop-in UCell (AddModuleScore_UCell & ScoreSignatures_UCell)
  # ==========================================================================
  if ("UCell" %in% targets) {
    drop_env$AddModuleScore_UCell <- function(obj,
                                              features,
                                              maxRank = 1500,
                                              w_neg = 1,
                                              name = "_UCell",
                                              assay = NULL,
                                              slot = "data",
                                              layer = NULL,
                                              storeRanks = FALSE,
                                              ncores = 1,
                                              chunk.size = 1000,
                                              BPPARAM = NULL,
                                              force.gc = FALSE,
                                              ...) {
      extra_args <- list(...)
      use_slot <- if (!is.null(layer)) layer else slot
      if (base::inherits(obj, "Seurat") && is.list(features) &&
          !isTRUE(storeRanks) && (use_slot %in% c("data", "counts")) &&
          length(extra_args) == 0L) {
        use_assay <- if (is.null(assay)) SeuratObject::DefaultAssay(obj) else assay
        # When slot = "data", strictly verify standard LogNormalize so SCT / integrated /
        # custom-normalized assays never silently rank raw counts!
        slot_ok <- if (identical(use_slot, "data")) {
          .fastsc_is_std_lognorm_assay(obj, use_assay, allow_custom_sf = TRUE)
        } else {
          TRUE
        }
        has_counts <- slot_ok && tryCatch({
          length(fastsc_get_counts_list(obj, assay = use_assay)) >= 1L
        }, error = function(e) FALSE)
        if (has_counts) {
          f_named <- features
          if (is.null(names(f_named))) names(f_named) <- paste0("signature_", seq_along(f_named))
          names(f_named) <- paste0(names(f_named), name)
          return(fastsc_score_genes(
            obj         = obj,
            features    = f_named,
            method      = "ucell",
            assay       = use_assay,
            max_rank    = as.integer(maxRank),
            w_neg       = as.numeric(w_neg),
            add_to_meta = TRUE
          ))
        }
      }
      if (!requireNamespace("UCell", quietly = TRUE)) {
        stop("Package 'UCell' is required for fallback AddModuleScore_UCell().")
      }
      fb_args <- list(
        obj = obj, features = features, maxRank = maxRank, w_neg = w_neg,
        name = name, assay = assay, slot = slot, storeRanks = storeRanks,
        ncores = ncores, chunk.size = chunk.size, BPPARAM = BPPARAM, force.gc = force.gc
      )
      if (!is.null(layer)) fb_args$layer <- layer
      do.call(UCell::AddModuleScore_UCell, c(fb_args, extra_args))
    }

    drop_env$ScoreSignatures_UCell <- function(matrix,
                                               features,
                                               maxRank = 1500,
                                               w_neg = 1,
                                               name = "_UCell",
                                               ncores = 1,
                                               chunk.size = 1000,
                                               BPPARAM = NULL,
                                               ...) {
      extra_args <- list(...)
      can_fast <- length(extra_args) == 0L && is.list(features)
      mat_use <- NULL
      if (can_fast) {
        if (base::inherits(matrix, "dgCMatrix")) {
          if (all(is.finite(matrix@x)) && all(matrix@x >= 0)) mat_use <- matrix
        } else if (base::inherits(matrix, "Matrix")) {
          sp <- tryCatch(methods::as(matrix, "dgCMatrix"), error = function(e) NULL)
          if (!is.null(sp) && all(is.finite(sp@x)) && all(sp@x >= 0)) mat_use <- sp
        } else if (is.matrix(matrix) && is.numeric(matrix)) {
          if (all(is.finite(matrix)) && all(matrix >= 0)) {
            mat_use <- methods::as(Matrix::Matrix(matrix, sparse = TRUE), "dgCMatrix")
          }
        }
      }
      if (!is.null(mat_use)) {
        f_named <- features
        if (is.null(names(f_named))) names(f_named) <- paste0("signature_", seq_along(f_named))
        names(f_named) <- paste0(names(f_named), name)
        return(fastsc_score_genes(
          obj         = mat_use,
          features    = f_named,
          method      = "ucell",
          max_rank    = as.integer(maxRank),
          w_neg       = as.numeric(w_neg),
          add_to_meta = FALSE
        ))
      }
      if (!requireNamespace("UCell", quietly = TRUE)) {
        stop("Package 'UCell' is required for fallback ScoreSignatures_UCell() arguments.")
      }
      fb_args <- list(
        matrix = matrix, features = features, maxRank = maxRank, w_neg = w_neg,
        name = name, ncores = ncores, chunk.size = chunk.size, BPPARAM = BPPARAM
      )
      do.call(UCell::ScoreSignatures_UCell, c(fb_args, extra_args))
    }
    activated <- c(activated, "AddModuleScore_UCell", "ScoreSignatures_UCell")
  }

  # ==========================================================================
  # 11. Drop-in AggregateExpression (counts-only fast path + multi-assay guard!)
  # ==========================================================================
  if ("AggregateExpression" %in% targets) {
    drop_env$AggregateExpression <- function(object,
                                             assays = NULL,
                                             features = NULL,
                                             return.seurat = FALSE,
                                             group.by = "ident",
                                             add.ident = NULL,
                                             slot = "counts",
                                             layer = NULL,
                                             verbose = TRUE,
                                             ...) {
      extra_args <- list(...)
      use_slot <- if (!is.null(layer)) layer else slot
      if (base::inherits(object, "Seurat") && !isTRUE(return.seurat) &&
          is.null(add.ident) && identical(use_slot, "counts") && length(extra_args) == 0L) {
        all_assays <- SeuratObject::Assays(object)
        # When assays = NULL and multiple assays exist, fall back so other assays are never silently dropped!
        use_assays <- if (is.null(assays)) {
          if (length(all_assays) == 1L) all_assays else NULL
        } else {
          assays
        }
        if (!is.null(use_assays) && length(use_assays) == 1L && (use_assays %in% all_assays)) {
          has_counts <- tryCatch({
            length(fastsc_get_counts_list(object, assay = use_assays)) >= 1L
          }, error = function(e) FALSE)
          # Seurat displays underscores as dashes within each level. Never
          # rewrite separators joining different metadata variables. Delegate
          # compound/ambiguous encodings to Seurat instead of merging groups.
          group <- NULL
          if (has_counts && length(group.by) == 1L && !is.list(features)) {
            if (identical(group.by, "ident")) {
              group <- SeuratObject::Idents(object)
            } else if (is.character(group.by) && group.by %in% names(object@meta.data)) {
              group <- object@meta.data[[group.by]]
              names(group) <- rownames(object@meta.data)
            }
          }
          if (!is.null(group) && !anyNA(group) && !anyNA(names(group))) {
            lev <- levels(as.factor(group))
            labels <- gsub("_", "-", lev, fixed = TRUE)
            labels <- ifelse(grepl("^[a-zA-Z]|^\\.[^0-9]", labels), labels, paste0("g", labels))
            if (length(lev) <= 1L || anyDuplicated(labels) || any(grepl(":", lev, fixed = TRUE)) ||
                !setequal(lev, as.character(group))) group <- NULL
          } else {
            group <- NULL
          }
          if (!is.null(group)) {
            pb <- fastsc_pseudobulk(object, group_vec = group, assay = use_assays, what = "counts")
            idx <- match(lev, colnames(pb$counts))
            if (anyNA(idx)) stop("Inconsistent pseudobulk groups for the selected assay")
            mat <- pb$counts[, idx, drop = FALSE]
            colnames(mat) <- labels
            if (!is.null(features)) mat <- mat[base::intersect(features, base::rownames(mat)), , drop = FALSE]
            out <- list(methods::as(mat, "dgCMatrix"))
            names(out) <- use_assays
            return(out)
          }
        }
      }
      if (!requireNamespace("Seurat", quietly = TRUE)) {
        stop("Package 'Seurat' is required for fallback AggregateExpression().")
      }
      fb_args <- list(
        object = object, assays = assays, features = features,
        return.seurat = return.seurat, group.by = group.by,
        add.ident = add.ident, verbose = verbose
      )
      if (!identical(use_slot, "counts")) {
        stop("AggregateExpression requires counts. Use PseudobulkExpression for other layers.")
      }
      do.call(Seurat::AggregateExpression, c(fb_args, extra_args))
    }
    activated <- c(activated, "AggregateExpression")
  }

  # ==========================================================================
  # 12. Drop-in readRDS (FSCR v2/v1, Zstd, AND legacy Gzip via igzip/pigz!)
  # ==========================================================================
  if ("readRDS" %in% targets) {
    drop_env$readRDS <- function(file, refhook = NULL) {
      if (is.character(file) && length(file) == 1L && is.null(refhook)) {
        return(fast_readRDS(file))
      }
      base::readRDS(file, refhook = refhook)
    }
    activated <- c(activated, "readRDS")
  }

  # ==========================================================================
  # 13. Drop-in saveRDS (Universal pigz/igzip gzip default + FSCR v2 opt-in!)
  # ==========================================================================
  if ("saveRDS" %in% targets) {
    drop_env$saveRDS <- function(object,
                                 file = "",
                                 ascii = FALSE,
                                 version = NULL,
                                 compress = TRUE,
                                 refhook = NULL) {
      # Strict identical(ascii, FALSE) rejects ascii = NA and ascii = TRUE cleanly
      can_fast <- is.character(file) && length(file) == 1L && nzchar(file) &&
        identical(ascii, FALSE) &&
        is.null(refhook) &&
        (is.null(version) || identical(as.integer(version), 3L))

      if (can_fast && (isTRUE(compress) ||
                       identical(compress, "gzip") ||
                       identical(compress, "fastsc") ||
                       identical(compress, "fscr") ||
                       identical(compress, "zstd"))) {
        fmt_opt <- if (identical(compress, "fastsc") || identical(compress, "fscr")) {
          "fastsc"
        } else if (identical(compress, "gzip")) {
          "gzip"
        } else if (identical(compress, "zstd")) {
          "zstd"
        } else {
          as.character(getOption("fastsc.saveRDS_format", "gzip"))[1L]
        }
        if (fmt_opt %in% c("gzip", "fastsc", "zstd")) {
          fast_saveRDS(object = object, file = file, format = fmt_opt)
          return(invisible(NULL))
        }
      }

      # Explicit compress = "bzip2" / "xz" / FALSE, ascii = TRUE/NA, or connection -> base::saveRDS
      base::saveRDS(
        object   = object,
        file     = file,
        ascii    = ascii,
        version  = version,
        compress = compress,
        refhook  = refhook
      )
    }
    activated <- c(activated, "saveRDS")
  }

  # Save state, attach at pos = 2, and register auto-repin hooks so library(Seurat)
  # loaded AFTER fastsc_activate() never silently shadows FastSC!
  .fastsc_dropin_state$drop_env <- drop_env
  .fastsc_dropin_state$repin_active <- TRUE
  .fastsc_dropin_state$last_knn <- NULL
  base::attach(drop_env, pos = 2L, name = .FASTSC_ENV_NAME, warn.conflicts = FALSE)

  if (!isTRUE(.fastsc_dropin_state$hooks_registered)) {
    for (pkg in c("SeuratObject", "Seurat", "harmony", "UCell")) {
      base::setHook(base::packageEvent(pkg, "attach"), .fastsc_repin_dropin, action = "append")
    }
    .fastsc_dropin_state$hooks_registered <- TRUE
  }

  if (isTRUE(verbose)) {
    blas_now <- .fastsc_get_blas_threads()
    blas_str <- if (is.na(blas_now)) "unknown" else as.character(blas_now)
    message(sprintf(
      "[FastSC v%s] Drop-in mode ACTIVE (latency=%dT, compute=%dT, BLAS=%s) | Accelerated (%d): %s",
      as.character(utils::packageVersion("FastSC")),
      fastsc_threads(track = "latency"),
      fastsc_threads(track = "compute"),
      blas_str,
      length(activated),
      paste(activated, collapse = ", ")
    ))
  }
  if (isTRUE(verbose)) .fastsc_schedule_update()
  invisible(activated)
}

#' Deactivate FastSC Drop-In Acceleration Layer
#'
#' Cleanly detaches `"FastSC:dropin"` from R's search path and restores the
#' pre-activation BLAS, OpenMP, RcppParallel, and `options("fastsc.threads")`
#' thread settings so all calls return to their original package behavior.
#'
#' @param verbose Logical; print confirmation message (default `TRUE`).
#' @return Invisibly returns `TRUE` if detached, `FALSE` if already inactive.
#' @export
fastsc_deactivate <- function(verbose = TRUE) {
  .fastsc_dropin_state$repin_active <- FALSE
  .fastsc_dropin_state$drop_env <- NULL
  .fastsc_dropin_state$last_knn <- NULL
  detached <- FALSE
  if (.FASTSC_ENV_NAME %in% search()) {
    detach(.FASTSC_ENV_NAME, character.only = TRUE)
    detached <- TRUE
  }
  if (!is.null(.fastsc_dropin_state$saved_threads)) {
    .fastsc_restore_thread_state(.fastsc_dropin_state$saved_threads)
    .fastsc_dropin_state$saved_threads <- NULL
  }
  if (isTRUE(verbose)) {
    if (detached) {
      message("[FastSC] Drop-in acceleration deactivated and thread settings restored.")
    } else {
      message("[FastSC] Drop-in acceleration was not active.")
    }
  }
  invisible(detached)
}

#' Inspect Active FastSC Configuration & Drop-In Status
#'
#' Reports installed version, active heterogeneous split-track thread budgets,
#' live BLAS thread count, `zstd` availability, search-path position, and which
#' Seurat/Harmony/UCell/IO functions are currently accelerated by [fastsc_activate()].
#'
#' @return A list with `version`, `active`, `search_pos`,
#'   `accelerated_functions`, `latency_threads`, `compute_threads`,
#'   `blas_threads`, and `zstd_available`.
#' @export
fastsc_status <- function() {
  if (isTRUE(.fastsc_dropin_state$repin_active)) {
    .fastsc_repin_dropin()
  }
  s <- search()
  pos <- which(s == .FASTSC_ENV_NAME)
  is_active <- length(pos) == 1L
  fns <- if (is_active) ls(pos = pos) else character(0)
  zstd_ok <- nzchar(Sys.which("zstd")) || fast_fscr_has_zstd_cpp()
  blas_th <- .fastsc_get_blas_threads()
  blas_str <- if (is.na(blas_th)) "unknown" else as.character(blas_th)
  info <- list(
    version               = as.character(utils::packageVersion("FastSC")),
    active                = is_active,
    search_pos            = if (is_active) pos else NA_integer_,
    accelerated_functions = fns,
    latency_threads       = fastsc_threads(track = "latency"),
    compute_threads       = fastsc_threads(track = "compute"),
    blas_threads          = blas_th,
    zstd_available        = zstd_ok
  )
  message(sprintf(
    "[FastSC v%s] Drop-in=%s%s | Threads: latency=%dT / compute=%dT (BLAS=%s) | zstd=%s | Functions (%d): %s",
    info$version,
    if (is_active) "ON" else "OFF",
    if (is_active) sprintf(" (pos=%d)", info$search_pos) else "",
    info$latency_threads, info$compute_threads, blas_str,
    if (zstd_ok) "YES" else "NO",
    length(fns),
    if (length(fns) > 0L) paste(fns, collapse = ", ") else "(explicit fastsc_* mode)"
  ))
  invisible(info)
}
