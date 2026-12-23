#' Zero-Dense Genome-Wide Sparse Correlation Scan (Exact Pearson & Spearman)
#'
#' Computes exact Pearson or tie-corrected Spearman correlations and
#' underflow-proof p-values between all genes in a multi-layer single-cell
#' dataset and one or more continuous cell-level targets (e.g., expression of a
#' query gene, pathway score, pseudotime, or covariate) with zero dense matrix
#' materialization.
#'
#' @param obj A `Seurat`, `SingleCellExperiment`, `dgCMatrix`, or list of `dgCMatrix`.
#' @param target Either:
#'   * A character vector of gene name(s) in `obj` (auto-extracted as `log1p(CP10K)`),
#'   * A numeric vector of length `N` (strictly aligned by cell names if named), or
#'   * A numeric matrix/data.frame (`N x Q`) of continuous cell-level targets
#'     (strictly aligned by rownames if present).
#' @param method `"spearman"` (exact tie-corrected sparse rank correlation) or
#'   `"pearson"` (exact `log1p(CP10K)` Pearson correlation).
#' @param assay Assay name (default `"RNA"`).
#' @param min.cells.gene Minimum expressing cells per gene (default `10L`).
#' @param threads Optional OpenMP thread count.
#' @param progress Logical or `NULL` controlling live console progress output.
#' @return If `Q == 1`, a sorted `data.frame` (`gene`, `cor`, `p_val`,
#'   `log10_p_val`, `fdr`); if `Q > 1`, a list of matrices (`cor`, `p_val`,
#'   `log10_p_val`, `fdr`). Constant or untested genes return `NA`.
#' @export
fastsc_gene_cor <- function(obj,
                            target,
                            method = c("spearman", "pearson"),
                            assay = "RNA",
                            min.cells.gene = 10L,
                            threads = NULL,
                            progress = NULL) {
  method <- match.arg(method)
  counts_list <- fastsc_get_counts_list(obj, assay = assay)
  genes <- attr(counts_list, "genes")
  cells <- attr(counts_list, "cells")
  G <- length(genes)
  N <- length(cells)
  th <- fastsc_threads(threads, track = "latency", n_cells = N)
  cell_umi <- unlist(lapply(counts_list, Matrix::colSums), use.names = FALSE)

  # Build N x Q target matrix with strict cell-name alignment (P0-02)
  if (is.character(target)) {
    g_idx <- base::match(target, genes)
    if (any(is.na(g_idx))) {
      stop("Target gene(s) not found: ", paste(target[is.na(g_idx)], collapse = ", "))
    }
    target_mat <- matrix(0.0, nrow = N, ncol = length(target))
    base::colnames(target_mat) <- target
    off <- 0L
    for (k in seq_along(counts_list)) {
      mk <- counts_list[[k]]
      nc <- ncol(mk)
      idx_rng <- (off + 1L):(off + nc)
      u <- cell_umi[idx_rng]
      inv_u <- ifelse(u > 0, 1e4 / u, 0.0)
      for (q in seq_along(g_idx)) {
        raw_v <- as.numeric(mk[g_idx[q], ])
        target_mat[idx_rng, q] <- if (method == "spearman") (raw_v * inv_u) else log1p(raw_v * inv_u)
      }
      off <- off + nc
    }
  } else if (is.numeric(target) && is.null(dim(target))) {
    if (length(target) != N) {
      stop("Target vector length (", length(target), ") must equal cell count N (", N, ").")
    }
    if (!is.null(names(target))) {
      if (anyDuplicated(names(target)) > 0L) {
        stop("Duplicate cell names detected in target vector.")
      }
      idx <- base::match(cells, names(target))
      if (anyNA(idx)) {
        stop("Named target vector does not match all cell IDs in object; refusing silent positional fallback.")
      }
      target <- target[idx]
    }
    target_mat <- matrix(as.numeric(target), nrow = N, ncol = 1L)
    base::colnames(target_mat) <- "target"
  } else if (is.matrix(target) || is.data.frame(target)) {
    if (nrow(target) != N) {
      stop("Target matrix row count (", nrow(target), ") must equal cell count N (", N, ").")
    }
    rn <- base::rownames(target)
    if (!is.null(rn)) {
      if (anyDuplicated(rn) > 0L) {
        stop("Duplicate rownames detected in target matrix.")
      }
      idx <- base::match(cells, rn)
      if (anyNA(idx)) {
        stop("Target matrix rownames do not match all cell IDs in object; refusing silent positional fallback.")
      }
      target <- target[idx, , drop = FALSE]
    }
    target_mat <- as.matrix(target)
    storage.mode(target_mat) <- "double"
    if (is.null(base::colnames(target_mat))) {
      base::colnames(target_mat) <- paste0("target_", seq_len(ncol(target_mat)))
    }
  } else {
    stop("target must be gene name(s), a numeric vector of length N, or an N x Q matrix.")
  }

  if (any(!is.finite(target_mat))) {
    stop("target contains NA/NaN/Inf values; remove or impute non-finite targets before correlation.")
  }

  res <- fast_gene_cor_cpp(
    counts_list    = counts_list,
    target_mat     = target_mat,
    cell_umi       = as.numeric(cell_umi),
    method         = if (method == "pearson") 0L else 1L,
    scale_factor   = 1e4,
    min_cells_gene = as.integer(min.cells.gene),
    n_threads      = th,
    show_progress  = .fastsc_use_progress(progress)
  )

  Q <- ncol(target_mat)
  tnames <- base::colnames(target_mat)
  if (Q == 1L) {
    df <- data.frame(
      gene        = genes,
      cor         = as.numeric(res$cor[, 1L]),
      p_val       = as.numeric(res$p_val[, 1L]),
      log10_p_val = as.numeric(res$log10_p_val[, 1L]),
      fdr         = stats::p.adjust(as.numeric(res$p_val[, 1L]), method = "BH"),
      stringsAsFactors = FALSE
    )
    ord <- base::order(df$log10_p_val, -abs(df$cor), na.last = TRUE)
    df <- df[ord, , drop = FALSE]
    base::rownames(df) <- df$gene
    return(df)
  }

  fdr_mat <- apply(res$p_val, 2L, stats::p.adjust, method = "BH")
  base::rownames(res$cor) <- genes;         base::colnames(res$cor) <- tnames
  base::rownames(res$p_val) <- genes;       base::colnames(res$p_val) <- tnames
  base::rownames(res$log10_p_val) <- genes; base::colnames(res$log10_p_val) <- tnames
  base::rownames(fdr_mat) <- genes;         base::colnames(fdr_mat) <- tnames
  list(cor = res$cor, p_val = res$p_val, log10_p_val = res$log10_p_val, fdr = fdr_mat)
}
