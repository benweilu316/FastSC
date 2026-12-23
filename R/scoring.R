#' Zero-Copy Multi-Layer Single-Cell Gene-Set Scoring (Exact UCell & AddModuleScore)
#'
#' Evaluates arbitrarily many biological pathway / signature gene sets across
#' millions of cells in a single OpenMP C++ pass without dense coercion or
#' `JoinLayers()`.
#'
#' Supports two mathematically exact modes:
#' * `method = "ucell"`: Exact rank-based Mann-Whitney U score matching
#'   Andreatta & Carmona (2021) `UCell` 2.6.2 (handles positive `"GENE+"` and
#'   negative `"GENE-"` markers, effective `min(max_rank, G)` cap, exact zero-tie
#'   midrank on small gene sets, and exact `O(nnz + V)` integer UMI histogram
#'   ranking with zero numerical error).
#' * `method = "seurat"`: Exact expression-binned background-controlled score
#'   matching `Seurat::AddModuleScore()` (unique-deduplicated control gene set
#'   per module with collapsed sparse linear weights).
#'
#' @param obj A `Seurat`, `SingleCellExperiment`, `dgCMatrix`, or list of `dgCMatrix`.
#' @param features Named `list` of character vectors (one gene signature per element).
#'   For `method = "ucell"`, genes ending in `"-"` are treated as negative markers
#'   and optional `"+"` suffix is stripped.
#' @param method `"ucell"` (default, dataset-composition invariant) or `"seurat"`
#'   (binned control-gene background).
#' @param assay Assay name (default `"RNA"`).
#' @param max_rank Maximum rank cutoff for `method = "ucell"` (default `1500L`).
#' @param w_neg Weight of negative signature component for `method = "ucell"` (default `1.0`).
#' @param nbin Number of expression bins for `method = "seurat"` (default `24L`).
#' @param ctrl Number of control genes per signature gene for `method = "seurat"` (default `100L`).
#' @param add_to_meta Logical; if `TRUE` and `obj` is a `Seurat` object, returns
#'   `obj` with scores appended to `obj@meta.data`; otherwise returns a numeric
#'   matrix (`N x M`).
#' @param threads Optional OpenMP thread count.
#' @param seed Random seed for control-gene sampling in `method = "seurat"`.
#' @param progress Logical or `NULL` controlling live console progress output.
#' @return Numeric matrix (`N x M`, cells x signatures) or updated `Seurat` object
#'   when `add_to_meta = TRUE`.
#' @export
fastsc_score_genes <- function(obj,
                               features,
                               method = c("ucell", "seurat"),
                               assay = "RNA",
                               max_rank = 1500L,
                               w_neg = 1.0,
                               nbin = 24L,
                               ctrl = 100L,
                               add_to_meta = FALSE,
                               threads = NULL,
                               seed = 42L,
                               progress = NULL) {
  method <- match.arg(method)
  if (!is.list(features) || length(features) < 1L) {
    stop("features must be a non-empty list of gene character vectors.")
  }
  if (is.null(names(features))) {
    names(features) <- paste0("Signature_", seq_along(features))
  }

  counts_list <- fastsc_get_counts_list(obj, assay = assay)
  genes <- attr(counts_list, "genes")
  cells <- attr(counts_list, "cells")
  G <- length(genes)
  N <- length(cells)
  M <- length(features)
  th <- fastsc_threads(threads, track = "latency", n_cells = N)

  if (method == "ucell") {
    pos_list <- vector("list", M)
    neg_list <- vector("list", M)
    pos_miss <- integer(M)
    neg_miss <- integer(M)
    for (m in seq_len(M)) {
      gv <- as.character(features[[m]])
      is_neg <- grepl("-$", gv)
      gv_clean <- sub("[+-]$", "", gv)
      pos_g <- base::unique(gv_clean[!is_neg])
      neg_g <- base::unique(gv_clean[is_neg])
      pos_m <- base::match(pos_g, genes)
      neg_m <- base::match(neg_g, genes)
      pos_miss[m] <- sum(is.na(pos_m))
      neg_miss[m] <- sum(is.na(neg_m))
      pos_list[[m]] <- as.integer(stats::na.omit(pos_m))
      neg_list[[m]] <- as.integer(stats::na.omit(neg_m))
    }
    mat <- fast_ucell_cpp(
      counts_list    = counts_list,
      pos_gene_lists = pos_list,
      neg_gene_lists = neg_list,
      pos_n_missing  = pos_miss,
      neg_n_missing  = neg_miss,
      max_rank       = as.integer(max_rank),
      w_neg          = as.numeric(w_neg),
      n_threads      = th,
      show_progress  = .fastsc_use_progress(progress)
    )
  } else {
    # Exact Seurat 5.4.0 AddModuleScore semantics:
    # 1. Bin genes by average log1p(CP10K) expression.
    # 2. Sample up to `ctrl` control genes per signature gene from its bin.
    # 3. Take unique() across all sampled control genes for the module BEFORE
    #    assigning equal -1/|ctrl_unique| weights (P0-28 fix!), then collapse into
    #    sparse linear weights for the single-pass C++ kernel.
    st <- fast_multilayer_stats_cpp(counts_list, scale_factor = 1e4, n_threads = th)
    avg_expr <- st$log_mean
    set.seed(seed)
    rk <- rank(avg_expr, ties.method = "random")
    nbin_eff <- max(1L, min(as.integer(nbin), G))
    bins <- as.integer(ceiling(rk * nbin_eff / G))
    bins[bins < 1L] <- 1L
    bins[bins > nbin_eff] <- nbin_eff
    bin_genes <- split(seq_len(G), bins)

    g_chunks <- vector("list", M)
    m_chunks <- vector("list", M)
    w_chunks <- vector("list", M)
    wt_buf <- numeric(G)
    ctrl_int <- max(1L, as.integer(ctrl))
    for (m in seq_len(M)) {
      gv <- base::unique(sub("[+-]$", "", as.character(features[[m]])))
      f_idx <- as.integer(stats::na.omit(base::match(gv, genes)))
      lf <- length(f_idx)
      if (lf == 0L) next
      wt_buf[f_idx] <- wt_buf[f_idx] + (1.0 / as.numeric(lf))
      ctrl_list <- vector("list", lf)
      for (ii in seq_len(lf)) {
        gi <- f_idx[ii]
        pool <- bin_genes[[as.character(bins[gi])]]
        ctrl_list[[ii]] <- if (length(pool) <= ctrl_int) {
          pool
        } else {
          sample(pool, size = ctrl_int, replace = FALSE)
        }
      }
      ctrl_uniq <- base::unique(unlist(ctrl_list, use.names = FALSE))
      if (length(ctrl_uniq) > 0L) {
        wt_buf[ctrl_uniq] <- wt_buf[ctrl_uniq] - (1.0 / as.numeric(length(ctrl_uniq)))
      }
      touched <- base::unique(c(f_idx, ctrl_uniq))
      nz_t <- touched[abs(wt_buf[touched]) > 1e-15]
      g_chunks[[m]] <- as.integer(nz_t)
      m_chunks[[m]] <- rep(as.integer(m), length(nz_t))
      w_chunks[[m]] <- wt_buf[nz_t]
      wt_buf[touched] <- 0.0
    }
    g_all <- unlist(g_chunks, use.names = FALSE)
    m_all <- unlist(m_chunks, use.names = FALSE)
    w_all <- unlist(w_chunks, use.names = FALSE)
    if (is.null(g_all)) {
      g_all <- integer(0); m_all <- integer(0); w_all <- numeric(0)
    }

    mat <- fast_module_score_cpp(
      counts_list   = counts_list,
      cell_umi      = st$cell_umi,
      gene_idx1     = as.integer(g_all),
      mod_idx1      = as.integer(m_all),
      weights       = as.numeric(w_all),
      n_modules     = as.integer(M),
      scale_factor  = 1e4,
      n_threads     = th,
      show_progress = .fastsc_use_progress(progress)
    )
  }

  base::rownames(mat) <- cells
  base::colnames(mat) <- names(features)

  if (isTRUE(add_to_meta) && base::inherits(obj, "Seurat")) {
    md_cells <- base::rownames(obj@meta.data)
    if (!is.null(md_cells) && anyNA(base::match(md_cells, cells))) {
      stop("Some Seurat metadata cells are missing from computed score matrix.")
    }
    for (nm in base::colnames(mat)) {
      obj@meta.data[[nm]] <- mat[md_cells, nm]
    }
    return(obj)
  }
  mat
}
