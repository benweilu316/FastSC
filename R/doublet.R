#' 40-Core Zero-Dense Native Single-Cell Doublet Detection (Scrublet & Hybrid)
#'
#' Ultra-fast C++17/OpenMP doublet detection engine supporting two modes:
#' * `"scrublet"` (default): Zero-dense Scrublet supporting both
#'   `reference = "scanpy"` (`scanpy.pp.scrublet` 1.11/1.13 normalization) and
#'   `reference = "scrublet"` (original Wolock et al. 2019 full-transcriptome UMI
#'   normalization and `log10(1 + ...)`). Uses a unified PCA projection operator
#'   (`Z_obs = A_obs * V` and `Z_sim = A_sim * V`) and an exact affine
#'   convex-combination identity when `log_transform = FALSE` and
#'   `umi_subsampling = 1.0`.
#' * `"hybrid"`: `scDblFinder`-inspired zero-dependency C++ classifier combining
#'   multi-scale Gaussian-weighted kNN doublet density, local obs/sim distance
#'   ratio, and strongly regularized depth features via 2-round iteratively
#'   decontaminated L2-regularized IRLS with Bayesian prior calibration.
#'
#' Automatically handles multi-sample cohorts via `batch_var` (strictly aligned
#' by cell name when named, running per-sample without cross-sample
#' contamination), safely skips ultra-small samples (`< min_cells_sample`), and
#' includes an overload physical guard to prevent catastrophic over-calling on
#' high-capture samples.
#'
#' @param obj A `Seurat`, `SingleCellExperiment`, `dgCMatrix`, or named `list`
#'   of per-sample `dgCMatrix` count matrices.
#' @param assay Assay name when `obj` is `Seurat` or `SingleCellExperiment`
#'   (default `"RNA"`).
#' @param method Detection engine: `"scrublet"` (exact zero-dense Scrublet) or
#'   `"hybrid"` (`scDblFinder`-inspired multi-scale decontaminated classifier).
#' @param reference Normalization reference convention: `"scanpy"` (default,
#'   matches `scanpy.pp.scrublet` 1.11/1.13: median total-UMI normalization
#'   before `log1p` when `log_transform = TRUE`, then HVG 1e6 normalization) or
#'   `"scrublet"` (original Wolock et al. 2019: full-transcriptome total UMI
#'   normalization to 1e6 and `log10(1 + ...)` when `log_transform = TRUE`).
#' @param batch_var Optional sample/batch column name in `obj@meta.data` (or
#'   a character/factor vector of length `ncol(obj)`; if named, strictly aligned
#'   to cell IDs) for strict per-sample doublet detection.
#' @param expected_doublet_rate Numeric prior doublet rate in `(0, 0.5)`, or
#'   `"auto"` (default) which uses the 10X/SeekGene Poisson loading curve
#'   `min(0.12, max(0.03, (n_cells / 1000) * 0.008))`.
#' @param stdev_doublet_rate Uncertainty in `expected_doublet_rate` (default `0.02`).
#' @param sim_doublet_ratio Ratio of simulated doublets to observed cells (default `2.0`).
#' @param umi_subsampling Subsampling rate for simulated doublet UMIs (default `1.0`).
#' @param n_pcs Number of PCA dimensions (default `30L`, automatically capped
#'   for small samples as `min(n_pcs, max(10L, floor(n_cells / 20)))`).
#' @param n_neighbors Base neighbor count `k` before `(1 + r)` scaling. `NULL`
#'   (default) matches Scrublet: `round(0.5 * sqrt(n_cells))`.
#' @param max_k_adj Upper cap on adjusted neighbor count `k_adj` (default `200L`,
#'   preserving exact Scrublet up to ~17k cells while preventing over-smoothing
#'   and HNSW priority-queue slowdown on 40k+ overloaded captures; set `Inf` for
#'   uncapped `k_adj`).
#' @param max_sim_query Maximum number of simulated doublets to query in KNN
#'   for bimodal threshold estimation & hybrid calibration (default `10000L`;
#'   all simulated doublets remain indexed for zero-bias density).
#' @param knn_backend Nearest-neighbor engine: `"ivf"` (default, FastSC native
#'   FAISS-inspired contiguous IVF-Flat SIMD KNN — exact for `N <= 4000`,
#'   multi-probe IVF-Flat for larger datasets) or `"hnsw"` (`RcppHNSW`).
#' @param log_transform Logical; apply log transform before PCA
#'   (default `FALSE`, matching `scanpy.pp.scrublet`).
#' @param mean_center Logical; center genes before PCA (default `TRUE`).
#' @param normalize_variance Logical; scale genes to unit variance before PCA
#'   (default `TRUE`).
#' @param min_counts Minimum total counts for gene inclusion in HVG selection (`3`).
#' @param min_cells Minimum expressing cells for gene inclusion (`3L`).
#' @param n_hvg_max Optional hard cap on HVGs (`0L` = standard Scanpy 20-bin
#'   normalized dispersion filter).
#' @param threshold Optional explicit score threshold (e.g. `0.25`). `NULL`
#'   (default) triggers automatic bimodal minimum-valley detection with a
#'   calibrated expected-rate fallback.
#' @param max_doublet_rate Optional safety cap on predicted doublet fraction
#'   (e.g., `0.25`) to prevent threshold collapse on overloaded samples. Set
#'   `"auto"` to cap at `min(0.25, max(2.2 * expected_doublet_rate, 0.15))` when
#'   `threshold` is `NULL`, or `NULL` to disable capping.
#' @param min_cells_sample Samples with fewer cells than this threshold are
#'   safely returned with `doublet_score = 0` and `predicted_doublet = FALSE`
#'   (default `200L`).
#' @param add_to_meta Logical; if `TRUE` and `obj` is a `Seurat` or
#'   `SingleCellExperiment`, writes `doublet_score`, `predicted_doublet`, and
#'   `scrublet_score` into metadata and returns the updated object.
#' @param threads Optional OpenMP thread count.
#' @param seed Random seed (default `42L`).
#' @param progress Logical or `NULL` controlling live console progress output
#'   across multi-sample cohorts.
#' @return If `add_to_meta = TRUE`, returns updated `obj`. Otherwise returns a
#'   list with:
#'   * `results`: Per-cell `data.frame` (`cell_id`, `batch`, `doublet_score`,
#'     `scrublet_score`, `doublet_error`, `z_score`, `predicted_doublet`).
#'   * `sample_summary`: Per-sample summary table (`batch`, `n_cells`, `n_hvg`,
#'     `expected_rate`, `threshold`, `threshold_source`, `n_doublets`,
#'     `detected_rate`, `detectable_fraction`, `sec`).
#'   * `timings`: Total elapsed wall-clock seconds.
#' @export
fastsc_doublet <- function(obj,
                           assay = "RNA",
                           method = c("scrublet", "hybrid"),
                           batch_var = NULL,
                           expected_doublet_rate = "auto",
                           stdev_doublet_rate = 0.02,
                           sim_doublet_ratio = 2.0,
                           umi_subsampling = 1.0,
                           n_pcs = 30L,
                           n_neighbors = NULL,
                           max_k_adj = 200L,
                           max_sim_query = 10000L,
                           knn_backend = c("ivf", "hnsw"),
                           log_transform = FALSE,
                           mean_center = TRUE,
                           normalize_variance = TRUE,
                           min_counts = 3,
                           min_cells = 3L,
                           n_hvg_max = 0L,
                           threshold = NULL,
                           max_doublet_rate = "auto",
                           min_cells_sample = 200L,
                           add_to_meta = FALSE,
                           threads = NULL,
                           seed = 42L,
                           progress = NULL,
                           reference = c("scanpy", "scrublet")) {
  method <- match.arg(method)
  knn_backend <- match.arg(knn_backend)
  reference <- match.arg(reference)
  t_all <- proc.time()[3]
  mode_hybrid <- identical(method, "hybrid")
  show_prog <- .fastsc_use_progress(progress)
  report_dbl_prog <- function(idx, total, label) {
    if (!show_prog || total < 2L) return(invisible(NULL))
    pct <- as.integer(round(100 * idx / total))
    filled <- as.integer(round(20 * idx / total))
    bar <- paste0(
      strrep("=", filled),
      if (filled < 20L) ">" else "",
      strrep(" ", max(0L, 20L - filled - if (filled < 20L) 1L else 0L))
    )
    el <- proc.time()[3] - t_all
    msg <- sprintf("[FastSC::Doublet] [%s] %3d%% | %d/%d (%s) | %.1fs", bar, pct, idx, total, label, el)
    if (interactive()) {
      cat(if (idx == total) paste0("\r", msg, "\n") else paste0("\r", msg))
    } else if (idx == total || idx == 1L || (idx %% max(1L, total %/% 5L) == 0L)) {
      cat(msg, "\n", sep = "")
    }
    utils::flush.console()
  }

  # Helper to run single-sample dgCMatrix cleanly (supports zero-copy col_idx!)
  run_one_matrix <- function(mat, batch_label, sample_seed, col_idx = NULL, cell_names = NULL) {
    t0 <- proc.time()[3]
    if (!base::inherits(mat, "dgCMatrix")) mat <- methods::as(mat, "dgCMatrix")
    use_view <- !is.null(col_idx)
    nc <- if (use_view) length(col_idx) else ncol(mat)
    cells <- if (!is.null(cell_names)) {
      cell_names
    } else if (use_view) {
      cn <- colnames(mat)
      if (is.null(cn)) paste0("Cell_", seq_len(nc)) else cn[col_idx]
    } else {
      cn <- colnames(mat)
      if (is.null(cn)) paste0("Cell_", seq_len(nc)) else cn
    }

    # Guard small samples cleanly without crashing
    if (nc < as.integer(min_cells_sample)) {
      df <- data.frame(
        cell_id           = cells,
        batch             = rep(as.character(batch_label), nc),
        doublet_score     = rep(0.0, nc),
        scrublet_score    = rep(0.0, nc),
        doublet_error     = rep(NA_real_, nc),
        z_score           = rep(NA_real_, nc),
        predicted_doublet = rep(FALSE, nc),
        stringsAsFactors  = FALSE
      )
      sm <- data.frame(
        batch               = as.character(batch_label),
        n_cells             = nc,
        n_hvg               = 0L,
        expected_rate       = NA_real_,
        threshold           = NA_real_,
        threshold_source    = "too_few_cells",
        n_doublets          = 0L,
        detected_rate       = 0.0,
        detectable_fraction = NA_real_,
        sec                 = proc.time()[3] - t0,
        stringsAsFactors    = FALSE
      )
      return(list(df = df, sm = sm))
    }

    # Resolve expected doublet rate (10X/SeekGene Poisson loading formula when "auto")
    exp_rate <- if (identical(expected_doublet_rate, "auto") || is.null(expected_doublet_rate)) {
      min(0.12, max(0.03, (nc / 1000.0) * 0.008))
    } else {
      as.numeric(expected_doublet_rate[1L])
    }

    # Resolve overload safety cap
    cap_rate <- -1.0
    if (identical(max_doublet_rate, "auto")) {
      if (is.null(threshold)) {
        cap_rate <- min(0.25, max(2.2 * exp_rate, 0.15))
      }
    } else if (!is.null(max_doublet_rate) && is.finite(as.numeric(max_doublet_rate))) {
      cap_rate <- as.numeric(max_doublet_rate[1L])
    }

    npcs_use <- min(as.integer(n_pcs), max(10L, as.integer(floor(nc / 20))), nrow(mat) - 1L, nc - 1L)
    npcs_use <- max(2L, npcs_use)

    th_cmp <- fastsc_threads(threads, track = "compute", n_cells = nc)
    th_lat <- fastsc_threads(threads, track = "latency", n_cells = nc)

    # 1. Zero-dense HVG + CholeskyQR2 SVD + unified affine virtual doublet projection
    #    Skips unused sorted_union_count depth work in default Scrublet mode!
    pca_res <- fast_doublet_pca_cpp(
      counts_mat         = mat,
      n_pcs              = npcs_use,
      min_counts         = as.numeric(min_counts),
      min_cells          = as.integer(min_cells),
      min_mean           = 0.0125,
      max_mean           = 3.0,
      min_disp           = 0.5,
      n_hvg_max          = as.integer(n_hvg_max),
      sim_doublet_ratio  = as.numeric(sim_doublet_ratio),
      umi_subsampling    = as.numeric(umi_subsampling),
      log_transform      = isTRUE(log_transform),
      mean_center        = isTRUE(mean_center),
      normalize_variance = isTRUE(normalize_variance),
      q_iter             = 3L,
      n_threads          = th_cmp,
      seed               = as.integer(sample_seed),
      col_idx1           = if (use_view) as.integer(col_idx) else integer(0),
      reference          = reference,
      compute_sim_depth  = mode_hybrid
    )

    n_obs <- pca_res$n_obs
    n_sim <- pca_res$n_sim
    k_base <- if (is.null(n_neighbors)) {
      max(5L, as.integer(round(0.5 * sqrt(n_obs))))
    } else {
      max(2L, as.integer(n_neighbors))
    }
    k_adj <- max(5L, as.integer(round(k_base * (1.0 + n_sim / n_obs))))
    if (is.finite(max_k_adj) && max_k_adj > 0) {
      k_adj <- min(k_adj, as.integer(max_k_adj))
    }
    k_query <- min(k_adj + 1L, n_obs + n_sim - 1L)
    k_adj <- min(k_adj, k_query)

    # 2. 40-core parallel KNN on FULL (obs + sim) manifold
    n_sim_q <- if (is.finite(max_sim_query) && max_sim_query > 0) {
      min(n_sim, as.integer(max_sim_query))
    } else {
      n_sim
    }
    n_q <- n_obs + n_sim_q
    if (identical(knn_backend, "ivf")) {
      knn <- fast_ivf_knn_cpp(
        Z_all       = pca_res$Z_all,
        n_query     = n_q,
        k           = k_query,
        n_centroids = 0L,
        n_probe     = 0L,
        n_threads   = th_lat,
        seed        = as.integer(sample_seed)
      )
    } else {
      ef_c <- min(150L, max(100L, as.integer(k_query)))
      ef_s <- max(64L, as.integer(k_query))
      idx_hnsw <- RcppHNSW::hnsw_build(
        X               = pca_res$Z_all,
        distance        = "euclidean",
        M               = 16L,
        ef              = ef_c,
        n_threads       = th_lat,
        verbose         = FALSE
      )
      q_mat <- if (n_q < nrow(pca_res$Z_all)) pca_res$Z_all[seq_len(n_q), , drop = FALSE] else pca_res$Z_all
      knn <- RcppHNSW::hnsw_search(
        X         = q_mat,
        ann       = idx_hnsw,
        k         = k_query,
        ef        = ef_s,
        n_threads = th_lat,
        verbose   = FALSE
      )
    }

    # 3. Parallel exact Bayesian Scrublet / scDblFinder-inspired Hybrid scoring
    thr_in <- if (is.null(threshold)) -1.0 else as.numeric(threshold[1L])
    sc_res <- fast_doublet_score_cpp(
      knn_idx               = knn$idx,
      knn_dist              = knn$dist,
      n_obs                 = n_obs,
      n_sim                 = n_sim,
      k_adj                 = k_adj,
      expected_doublet_rate = exp_rate,
      stdev_doublet_rate    = as.numeric(stdev_doublet_rate),
      obs_umi               = pca_res$obs_umi,
      obs_ngenes            = pca_res$obs_ngenes,
      sim_umi               = pca_res$sim_umi,
      sim_ngenes            = pca_res$sim_ngenes,
      mode_hybrid           = mode_hybrid,
      threshold_in          = thr_in,
      max_doublet_rate      = cap_rate,
      n_threads             = th_lat
    )

    df <- data.frame(
      cell_id           = cells,
      batch             = rep(as.character(batch_label), nc),
      doublet_score     = as.numeric(sc_res$doublet_score),
      scrublet_score    = as.numeric(sc_res$scrublet_score),
      doublet_error     = as.numeric(sc_res$doublet_error),
      z_score           = as.numeric(sc_res$z_score),
      predicted_doublet = as.logical(sc_res$predicted_doublet),
      stringsAsFactors  = FALSE
    )
    sm <- data.frame(
      batch               = as.character(batch_label),
      n_cells             = nc,
      n_hvg               = as.integer(pca_res$n_hvg),
      expected_rate       = exp_rate,
      threshold           = sc_res$threshold,
      threshold_source    = sc_res$threshold_source,
      n_doublets          = sum(sc_res$predicted_doublet),
      detected_rate       = sc_res$detected_doublet_rate,
      detectable_fraction = sc_res$detectable_fraction,
      sec                 = proc.time()[3] - t0,
      stringsAsFactors    = FALSE
    )
    list(df = df, sm = sm)
  }

  # Dispatch: list of per-sample matrices vs single/batched Seurat/SCE/dgCMatrix
  per_res <- list()
  orig_cell_order <- NULL

  if (is.list(obj) && !base::isS4(obj) && length(obj) >= 1L &&
      all(vapply(obj, function(x) base::inherits(x, "Matrix") || is.matrix(x), logical(1L)))) {
    if (!is.null(batch_var)) {
      warning("batch_var is ignored when obj is already a list of per-sample matrices.")
    }
    nms <- names(obj)
    if (is.null(nms)) nms <- paste0("Sample_", seq_along(obj))
    per_res <- lapply(seq_along(obj), function(k) {
      out_k <- run_one_matrix(obj[[k]], nms[k], as.integer(seed) + k - 1L)
      report_dbl_prog(k, length(obj), nms[k])
      out_k
    })
  } else {
    cl <- fastsc_get_counts_list(obj, assay = assay)
    cells_all <- attr(cl, "cells")
    orig_cell_order <- cells_all
    N_all <- length(cells_all)

    # Resolve batch vector with strict cell-name alignment (P0-02!)
    bvec <- NULL
    if (!is.null(batch_var)) {
      if (length(batch_var) == 1L && is.character(batch_var) && is.null(names(batch_var))) {
        md <- .fastsc_get_metadata(obj, cells = cells_all)
        if (is.null(md) || !(batch_var %in% colnames(md))) {
          stop("batch_var '", batch_var, "' not found in object metadata.")
        }
        if (!is.null(base::rownames(md)) && anyNA(base::match(cells_all, base::rownames(md)))) {
          stop("Object metadata rownames do not cover all cells in assay '", assay, "'.")
        }
        bvec <- as.character(md[[batch_var]])
      } else if (length(batch_var) == N_all) {
        if (!is.null(names(batch_var))) {
          if (anyDuplicated(names(batch_var)) > 0L) {
            stop("Duplicate cell names detected in batch_var.")
          }
          idx <- base::match(cells_all, names(batch_var))
          if (anyNA(idx)) {
            stop("Named batch_var does not match all cell IDs in object; refusing silent positional fallback.")
          }
          bvec <- as.character(batch_var[idx])
        } else {
          bvec <- as.character(batch_var)
        }
      } else {
        stop("batch_var must be a metadata column name or vector of length ncol(obj).")
      }
    }

    if (is.null(bvec) || length(unique(stats::na.omit(bvec))) <= 1L) {
      valid_b <- if (is.null(bvec)) rep(TRUE, N_all) else !is.na(bvec)
      mat_full <- if (length(cl) == 1L) cl[[1L]] else do.call(cbind, cl)
      colnames(mat_full) <- cells_all
      lbl <- if (is.null(bvec)) "all" else stats::na.omit(bvec)[1L]
      if (is.na(lbl)) lbl <- "all"
      if (all(valid_b)) {
        per_res <- list(run_one_matrix(mat_full, lbl, as.integer(seed)))
      } else {
        v_idx <- which(valid_b)
        na_idx <- which(!valid_b)
        res_v <- run_one_matrix(mat_full, lbl, as.integer(seed), col_idx = v_idx, cell_names = cells_all[v_idx])
        res_na <- list(
          df = data.frame(
            cell_id = cells_all[na_idx], batch = rep(NA_character_, length(na_idx)),
            doublet_score = rep(NA_real_, length(na_idx)), scrublet_score = rep(NA_real_, length(na_idx)),
            doublet_error = rep(NA_real_, length(na_idx)), z_score = rep(NA_real_, length(na_idx)),
            predicted_doublet = rep(FALSE, length(na_idx)), stringsAsFactors = FALSE
          ),
          sm = data.frame(
            batch = NA_character_, n_cells = length(na_idx), n_hvg = 0L,
            expected_rate = NA_real_, threshold = NA_real_, threshold_source = "na_batch_skipped",
            n_doublets = 0L, detected_rate = 0.0, detectable_fraction = NA_real_, sec = 0.0,
            stringsAsFactors = FALSE
          )
        )
        per_res <- list(res_v, res_na)
      }
    } else {
      # Zero-copy column-index view per batch — safely isolate NA batch entries without crashing!
      na_idx <- which(is.na(bvec))
      valid_mask <- !is.na(bvec)
      ub <- unique(bvec[valid_mask])
      idx_list <- split(which(valid_mask), factor(bvec[valid_mask], levels = ub))
      if (length(cl) == 1L) {
        mat_full <- cl[[1L]]
        if (!base::inherits(mat_full, "dgCMatrix")) mat_full <- methods::as(mat_full, "dgCMatrix")
        per_res <- lapply(seq_along(ub), function(k) {
          idx <- idx_list[[k]]
          out_k <- run_one_matrix(mat_full, ub[k], as.integer(seed) + k - 1L,
                                  col_idx = idx, cell_names = cells_all[idx])
          report_dbl_prog(k, length(ub), ub[k])
          out_k
        })
      } else {
        # Map cell ranges across layers (zero-copy when a batch sits in 1 layer!)
        layer_lens <- vapply(cl, ncol, integer(1L))
        layer_ends <- cumsum(layer_lens)
        layer_starts <- c(1L, utils::head(layer_ends, -1L) + 1L)
        per_res <- lapply(seq_along(ub), function(k) {
          b_name <- ub[k]
          idx_g <- idx_list[[k]]
          hit_layers <- which(vapply(seq_along(cl), function(l) {
            any(idx_g >= layer_starts[l] & idx_g <= layer_ends[l])
          }, logical(1L)))
          if (length(hit_layers) == 1L) {
            l <- hit_layers[1L]
            loc <- idx_g - layer_starts[l] + 1L
            out_k <- run_one_matrix(cl[[l]], b_name, as.integer(seed) + k - 1L,
                                    col_idx = loc, cell_names = cells_all[idx_g])
            report_dbl_prog(k, length(ub), b_name)
            out_k
          } else {
            parts <- list()
            for (l in hit_layers) {
              g_sub <- idx_g[idx_g >= layer_starts[l] & idx_g <= layer_ends[l]]
              loc <- g_sub - layer_starts[l] + 1L
              sub_m <- cl[[l]][, loc, drop = FALSE]
              colnames(sub_m) <- cells_all[g_sub]
              parts[[length(parts) + 1L]] <- sub_m
            }
            mat_b <- do.call(cbind, parts)
            out_k <- run_one_matrix(mat_b, b_name, as.integer(seed) + k - 1L)
            report_dbl_prog(k, length(ub), b_name)
            out_k
          }
        })
      }
      if (length(na_idx) > 0L) {
        per_res[[length(per_res) + 1L]] <- list(
          df = data.frame(
            cell_id = cells_all[na_idx], batch = rep(NA_character_, length(na_idx)),
            doublet_score = rep(NA_real_, length(na_idx)), scrublet_score = rep(NA_real_, length(na_idx)),
            doublet_error = rep(NA_real_, length(na_idx)), z_score = rep(NA_real_, length(na_idx)),
            predicted_doublet = rep(FALSE, length(na_idx)), stringsAsFactors = FALSE
          ),
          sm = data.frame(
            batch = NA_character_, n_cells = length(na_idx), n_hvg = 0L,
            expected_rate = NA_real_, threshold = NA_real_, threshold_source = "na_batch_skipped",
            n_doublets = 0L, detected_rate = 0.0, detectable_fraction = NA_real_, sec = 0.0,
            stringsAsFactors = FALSE
          )
        )
      }
    }
  }

  res_df <- do.call(rbind, lapply(per_res, `[[`, "df"))
  sm_df  <- do.call(rbind, lapply(per_res, `[[`, "sm"))
  rownames(sm_df) <- NULL

  # Restore original cell order if split by batch_var
  if (!is.null(orig_cell_order) && length(orig_cell_order) == nrow(res_df)) {
    ord <- match(orig_cell_order, res_df$cell_id)
    if (!anyNA(ord)) res_df <- res_df[ord, , drop = FALSE]
  }
  rownames(res_df) <- if (anyDuplicated(res_df$cell_id) > 0L) {
    make.unique(res_df$cell_id)
  } else {
    res_df$cell_id
  }

  if (isTRUE(add_to_meta)) {
    if (base::inherits(obj, "Seurat")) {
      obj@meta.data[rownames(res_df), "doublet_score"]     <- res_df$doublet_score
      obj@meta.data[rownames(res_df), "predicted_doublet"] <- res_df$predicted_doublet
      obj@meta.data[rownames(res_df), "scrublet_score"]    <- res_df$scrublet_score
      return(obj)
    } else if (base::inherits(obj, "SummarizedExperiment")) {
      sce_cells <- colnames(obj)
      idx_m <- if (!is.null(sce_cells)) base::match(sce_cells, res_df$cell_id) else seq_len(nrow(res_df))
      if (anyNA(idx_m)) stop("Failed to align doublet results back to SingleCellExperiment colnames.")
      SummarizedExperiment::colData(obj)$doublet_score     <- res_df$doublet_score[idx_m]
      SummarizedExperiment::colData(obj)$predicted_doublet <- res_df$predicted_doublet[idx_m]
      SummarizedExperiment::colData(obj)$scrublet_score    <- res_df$scrublet_score[idx_m]
      return(obj)
    }
  }

  list(
    results        = res_df,
    sample_summary = sm_df,
    method         = method,
    reference      = reference,
    timings        = list(total_sec = proc.time()[3] - t_all)
  )
}
