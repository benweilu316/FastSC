#' Zero-Dense Preprocessing, HVG Selection, Covariate Regression & Randomized SVD
#'
#' Performs end-to-end single-cell normalization (`"sct"` analytical Negative
#' Binomial Pearson residuals or `"lognorm"` exact Seurat VST), highly variable
#' gene selection, optional exact zero-dense covariate regression
#' (`vars.to.regress` via Frisch-Waugh-Lovell low-rank orthogonal projection),
#' and randomized SVD using pure-C++ CholeskyQR2 stabilization (with automatic
#' double-precision Householder QR fallback when rank-deficient). Also returns
#' exact statistical leverage scores (`||V_j||_2^2`) at zero extra cost.
#'
#' @param obj A `Seurat`, `SingleCellExperiment`, `dgCMatrix`, or list of
#'   `dgCMatrix` count layers.
#' @param assay Optional assay name (`NULL` auto-selects `"RNA"` / default assay;
#'   explicitly naming a missing assay errors).
#' @param mode Normalization model: `"sct"` (analytical NB Pearson residuals)
#'   or `"lognorm"` (LogNormalize + exact Seurat VST).
#' @param theta_mode Overdispersion model for `"sct"`: `"gene_nb"` (LOESS-regularized
#'   gene-wise MoM NB theta) or `"fixed_100"` (Lause-Berens-Kobak analytic theta = 100).
#' @param robust_loess Logical; if `TRUE` (default), uses Tukey biweight
#'   (`family = "symmetric"`) LOESS when regularizing NB theta to resist extreme
#'   outlier genes.
#' @param vars.to.regress Optional character vector of metadata column names
#'   (for `Seurat` / `SingleCellExperiment`) or a numeric matrix/data.frame/vector
#'   of cell-level covariates (`N x P`) to regress out in zero-dense SVD space.
#'   Named vectors / matrices / data.frames with explicit cell rownames are
#'   strictly aligned by cell ID.
#' @param scale_after_regress Logical; if `TRUE` (default), rescales each gene's
#'   post-regression residuals to unit variance (matching `Seurat::ScaleData`).
#' @param n_hvg Number of highly variable genes (default `2000L`).
#' @param npcs Number of principal components to compute (default `50L`).
#' @param q_iter Number of randomized SVD power iterations (default `5L`).
#' @param reduction_name Reduction name when returning a `DimReduc` (default `"pca"`).
#' @param threads Optional OpenMP thread count.
#' @param seed Random seed for reproducible randomized SVD.
#' @param progress Logical or `NULL` controlling live console progress output.
#' @return A list containing `embeddings`, `loadings`, `stdev`, `leverage_score`,
#'   `hvg`, `hvg_score`, `cell_umi`, `theta`, `timings`, and (when `SeuratObject`
#'   is installed) `dimreduc`.
#' @export
fastsc_norm_hvg_pca <- function(obj,
                                assay = NULL,
                                mode = c("sct", "lognorm"),
                                theta_mode = c("gene_nb", "fixed_100"),
                                robust_loess = TRUE,
                                vars.to.regress = NULL,
                                scale_after_regress = TRUE,
                                n_hvg = 2000L,
                                npcs = 50L,
                                q_iter = 5L,
                                reduction_name = "pca",
                                threads = NULL,
                                seed = 42L,
                                progress = NULL) {
  mode <- match.arg(mode)
  theta_mode <- match.arg(theta_mode)
  t_all <- proc.time()[3]

  counts_list <- fastsc_get_counts_list(obj, assay = assay)
  genes <- attr(counts_list, "genes")
  cells <- attr(counts_list, "cells")
  used_assay <- attr(counts_list, "assay")
  G <- length(genes)
  N <- length(cells)
  if (G < 2L || N < 2L) stop("Input must have at least 2 genes and 2 cells.")
  npcs <- max(1L, min(as.integer(npcs), G - 1L, N - 1L))

  th_lat <- fastsc_threads(threads, track = "latency", n_cells = N)
  th_cmp <- fastsc_threads(threads, track = "compute", n_cells = N)

  # Prepare optional covariate design matrix (N x P double) with strict cell alignment (P0-02)
  cov_mat <- matrix(numeric(0), nrow = 0L, ncol = 0L)
  if (!is.null(vars.to.regress) && length(vars.to.regress) > 0L) {
    if (is.character(vars.to.regress)) {
      md <- .fastsc_get_metadata(obj, cells = cells)
      if (is.null(md)) stop("vars.to.regress as column names requires a Seurat or SingleCellExperiment object.")
      miss <- base::setdiff(vars.to.regress, base::colnames(md))
      if (length(miss) > 0L) stop("Covariate column(s) not found in metadata: ", paste(miss, collapse = ", "))
      df_cov <- md[, vars.to.regress, drop = FALSE]
      mf <- stats::model.frame(~ . - 1, data = df_cov, na.action = stats::na.pass)
      mm <- stats::model.matrix(~ . - 1, data = mf)
      if (nrow(mm) != N) stop("Internal error: covariate design matrix row mismatch after model.matrix().")
      cov_mat <- matrix(as.numeric(mm), nrow = N, ncol = ncol(mm))
    } else if (is.matrix(vars.to.regress) || is.data.frame(vars.to.regress)) {
      vtr_aligned <- .fastsc_align_cells(vars.to.regress, cells = cells, name = "vars.to.regress")
      mm <- if (is.data.frame(vtr_aligned)) {
        mf <- stats::model.frame(~ . - 1, data = vtr_aligned, na.action = stats::na.pass)
        stats::model.matrix(~ . - 1, data = mf)
      } else {
        vtr_aligned
      }
      if (nrow(mm) != N) stop("Internal error: covariate design matrix row mismatch.")
      cov_mat <- matrix(as.numeric(mm), nrow = N, ncol = ncol(mm))
    } else if (is.numeric(vars.to.regress)) {
      vtr_aligned <- .fastsc_align_cells(vars.to.regress, cells = cells, name = "vars.to.regress")
      cov_mat <- matrix(as.numeric(vtr_aligned), nrow = N, ncol = 1L)
    } else {
      stop("vars.to.regress must be metadata column name(s), a numeric vector of length N, or an N x P matrix/data.frame.")
    }

    # Validate finiteness & safely mean-impute isolated NA entries without dropping rows
    if (ncol(cov_mat) > 0L) {
      if (any(is.infinite(cov_mat))) {
        stop("vars.to.regress contains infinite (+/-Inf) values.")
      }
      if (anyNA(cov_mat)) {
        for (cc in seq_len(ncol(cov_mat))) {
          col_v <- cov_mat[, cc]
          fin <- is.finite(col_v)
          if (!any(fin)) {
            stop("vars.to.regress column ", cc, " contains no finite (non-NA) values.")
          }
          if (!all(fin)) {
            cov_mat[!fin, cc] <- mean(col_v[fin])
          }
        }
      }
    }
  }

  # 1. Multi-layer exact cell & gene stats
  t0 <- proc.time()[3]
  st <- fast_multilayer_stats_cpp(counts_list, scale_factor = 1e4, n_threads = th_lat)
  t_stats <- proc.time()[3] - t0

  # 2. HVG selection + 3. Zero-Dense Sparse + Low-Rank SVD
  # Temporarily guard BLAS = 1 for stats::loess() and strictly restore on exit (P1-02)
  old_blas <- .fastsc_get_blas_threads()
  if (!is.na(old_blas) && old_blas != 1L) {
    try(RhpcBLASctl::blas_set_num_threads(1L), silent = TRUE)
    on.exit(try(RhpcBLASctl::blas_set_num_threads(old_blas), silent = TRUE), add = TRUE)
  }

  t0 <- proc.time()[3]
  if (mode == "lognorm") {
    not_const <- is.finite(st$raw_var) & is.finite(st$raw_mean) & st$raw_var > 0 & st$raw_mean > 0
    n_nc <- sum(not_const)
    if (n_nc < 2L) stop("Fewer than 2 variable genes with positive variance found.")
    exp_var <- rep(0, G)
    x_nc <- log10(st$raw_mean[not_const])
    y_nc <- log10(st$raw_var[not_const])
    n_ux <- length(unique(x_nc))
    if (n_nc >= 10L && n_ux >= 5L) {
      fit_vals <- tryCatch(
        stats::loess(y_nc ~ x_nc, span = 0.3)$fitted,
        error = function(e) tryCatch(
          stats::loess(y_nc ~ x_nc, span = 0.75)$fitted,
          error = function(e2) stats::fitted(stats::lm(y_nc ~ x_nc))
        )
      )
      exp_var[not_const] <- 10^fit_vals
    } else if (n_ux >= 2L) {
      exp_var[not_const] <- 10^stats::fitted(stats::lm(y_nc ~ x_nc))
    } else {
      exp_var[not_const] <- st$raw_var[not_const]
    }
    exp_sd <- sqrt(pmax(exp_var, 0.0))
    var_std <- fast_multilayer_vst_varstd_cpp(counts_list, st$raw_mean, exp_sd, sqrt(N), th_lat)
    ord <- base::order(var_std, decreasing = TRUE)
    hvg_idx <- ord[seq_len(min(as.integer(n_hvg), sum(var_std > 0)))]
    if (length(hvg_idx) < 2L) stop("Fewer than 2 variable genes with non-zero variance found.")
    npcs <- min(npcs, length(hvg_idx))
    hvg_genes <- genes[hvg_idx]
    hvg_score <- var_std[hvg_idx]
    t_hvg <- proc.time()[3] - t0

    t0 <- proc.time()[3]
    pca_res <- fast_zero_dense_pca_cpp(
      counts_list, as.integer(hvg_idx), st$cell_umi,
      mode = 0L,
      param1 = st$log_mean[hvg_idx],
      param2 = sqrt(st$log_var[hvg_idx]),
      res_mean = numeric(length(hvg_idx)),
      cov_mat = cov_mat,
      scale_after_regress = isTRUE(scale_after_regress),
      scale_factor = 1e4, clip_val = 10.0,
      npcs = npcs, oversample = 30L, q_iter = as.integer(q_iter),
      n_threads = th_cmp, seed = as.integer(seed),
      show_progress = .fastsc_use_progress(progress)
    )
    t_pca <- proc.time()[3] - t0
    reg_theta <- NULL
  } else {
    min_cells_sct <- max(5L, as.integer(ceiling(N * 0.0005)))
    if (theta_mode == "gene_nb") {
      ok <- is.finite(st$mom_theta) & st$raw_mean > 0 & st$gene_nnz >= min_cells_sct
      if (sum(ok) < 20L) ok <- is.finite(st$mom_theta) & st$raw_mean > 0 & st$gene_nnz >= 1
      if (sum(ok) == 0L) {
        reg_theta <- rep(100.0, G)
      } else {
        x_fit <- log10(st$raw_mean[ok])
        y_fit <- log10(st$mom_theta[ok])
        n_ux <- length(unique(x_fit))
        if (length(x_fit) < 10L || n_ux < 4L) {
          med_th <- 10^stats::median(y_fit, na.rm = TRUE)
          reg_theta <- rep(min(1e3, max(1.0, med_th)), G)
        } else {
          loess_fam <- if (isTRUE(robust_loess)) "symmetric" else "gaussian"
          fit <- tryCatch(
            stats::loess(y_fit ~ x_fit, span = 0.3, family = loess_fam),
            error = function(e) tryCatch(
              stats::loess(y_fit ~ x_fit, span = 0.75, family = "gaussian"),
              error = function(e2) NULL
            )
          )
          if (is.null(fit)) {
            med_th <- 10^stats::median(y_fit, na.rm = TRUE)
            reg_theta <- rep(min(1e3, max(1.0, med_th)), G)
          } else {
            pred_y <- stats::predict(fit, newdata = log10(pmax(st$raw_mean, min(st$raw_mean[ok]))))
            pred_y[!is.finite(pred_y)] <- stats::median(y_fit, na.rm = TRUE)
            reg_theta <- pmin(1e3, pmax(1.0, 10^pred_y))
          }
        }
      }
    } else {
      reg_theta <- rep(100.0, G)
    }
    clip_val <- min(sqrt(N / 30.0), 30.0)
    sct_rv <- fast_multilayer_sct_resvar_cpp(
      counts_list, st$cell_umi, st$raw_sum, reg_theta, clip_val, th_lat
    )
    score <- ifelse(st$gene_nnz >= min_cells_sct, sct_rv$res_var, 0.0)
    if (sum(score > 0) < npcs) score <- sct_rv$res_var
    ord <- base::order(score, decreasing = TRUE)
    hvg_idx <- ord[seq_len(min(as.integer(n_hvg), sum(score > 0)))]
    if (length(hvg_idx) < 2L) stop("Fewer than 2 informative genes with positive residual variance found.")
    npcs <- min(npcs, length(hvg_idx))
    hvg_genes <- genes[hvg_idx]
    hvg_score <- score[hvg_idx]
    t_hvg <- proc.time()[3] - t0

    t0 <- proc.time()[3]
    pca_res <- fast_zero_dense_pca_cpp(
      counts_list, as.integer(hvg_idx), st$cell_umi,
      mode = 1L,
      param1 = st$raw_sum[hvg_idx],
      param2 = reg_theta[hvg_idx],
      res_mean = sct_rv$res_mean[hvg_idx],
      cov_mat = cov_mat,
      scale_after_regress = isTRUE(scale_after_regress),
      scale_factor = 1e4, clip_val = clip_val,
      npcs = npcs, oversample = 30L, q_iter = as.integer(q_iter),
      n_threads = th_cmp, seed = as.integer(seed),
      show_progress = .fastsc_use_progress(progress)
    )
    t_pca <- proc.time()[3] - t0
  }

  emb <- pca_res$embeddings
  ldg <- pca_res$loadings
  lev <- as.numeric(pca_res$leverage_score)
  base::rownames(emb) <- cells
  base::colnames(emb) <- paste0("PC_", seq_len(npcs))
  base::rownames(ldg) <- hvg_genes
  base::colnames(ldg) <- paste0("PC_", seq_len(npcs))
  names(lev) <- cells

  dr <- NULL
  if (requireNamespace("SeuratObject", quietly = TRUE)) {
    dr <- SeuratObject::CreateDimReducObject(
      embeddings = emb, loadings = ldg, stdev = as.numeric(pca_res$sdev),
      key = "PC_", assay = if (used_assay %in% c("matrix", "list", "BPCells")) "RNA" else used_assay
    )
  }

  list(
    dimreduc       = dr,
    embeddings     = emb,
    loadings       = ldg,
    stdev          = as.numeric(pca_res$sdev),
    leverage_score = lev,
    red_name       = reduction_name,
    assay          = used_assay,
    hvg            = hvg_genes,
    hvg_score      = hvg_score,
    cell_umi       = st$cell_umi,
    theta          = reg_theta,
    cov_rank       = pca_res$cov_rank,
    timings        = list(
      stats_sec = t_stats,
      hvg_sec   = t_hvg,
      pca_sec   = t_pca,
      total_sec = proc.time()[3] - t_all
    )
  )
}
