# Internal strict cell-name alignment helper (never silently falls back to positional order!)
.fastsc_align_named_vector <- function(vec, cells, arg_name = "group_vec") {
  N <- length(cells)
  if (length(vec) != N) {
    stop(arg_name, " length (", length(vec), ") must equal total cell count N (", N, ").")
  }
  nms <- names(vec)
  if (!is.null(nms)) {
    if (anyDuplicated(nms) > 0L) {
      stop("Duplicate cell names detected in ", arg_name, ".")
    }
    idx <- base::match(cells, nms)
    if (anyNA(idx)) {
      n_miss <- sum(is.na(idx))
      stop(arg_name, " has names, but ", n_miss, " of ", N,
           " cell IDs in the count matrix could not be matched; refusing silent positional fallback.")
    }
    return(vec[idx])
  }
  vec
}

#' Zero-Copy Multi-Layer Exact Wilcoxon Differential Expression (2-Group / GSEA Mode)
#'
#' Drop-in ultra-fast exact replacement for `Seurat::FindMarkers()` between any
#' two cell groups (`ident.1` vs `ident.2` or `ident.1` vs all other cells).
#' Operates zero-copy across multi-layer Seurat v5, Seurat v4,
#' `SingleCellExperiment`, or `dgCMatrix` inputs without subsetting or
#' `JoinLayers()`.
#'
#' Setting `logfc.threshold = 0` and `min.pct = 0` (the standard full-genome
#' GSEA pre-ranking workflow) incurs **zero extra penalty** while returning
#' exact tie-corrected Wilcoxon rank-sum p-values, underflow-proof
#' `log10_p_val` (never collapses to `0` / `Inf` at million-cell scale!),
#' exact AUROC, signed `z_stat`, BH `fdr`, and Seurat-identical `avg_log2FC`.
#'
#' @param obj A `Seurat`, `SingleCellExperiment`, `dgCMatrix`, or list of
#'   `dgCMatrix` count layers.
#' @param ident.1 Identity value(s) defining group 1 (or integer/character cell
#'   indices when `group_vec` is `NULL` and `obj` is a raw matrix).
#' @param ident.2 Identity value(s) defining group 2. If `NULL`, compares
#'   `ident.1` against all remaining cells.
#' @param group.by Metadata column name defining cell groups (for `Seurat` /
#'   `SingleCellExperiment`; if `NULL` on `Seurat`, uses `Idents(obj)`).
#' @param group_vec Optional explicit group vector of length `N` (useful for
#'   raw matrix inputs).
#' @param assay Assay name (default `"RNA"`).
#' @param logfc.threshold Minimum `avg_log2FC` threshold (default `0.0`, full-genome
#'   GSEA ready!).
#' @param min.pct Minimum fraction of expressing cells in either group (default `0.0`).
#' @param only.pos Logical; if `TRUE`, keep only positive `avg_log2FC` (default `FALSE`).
#' @param pseudocount.use Pseudocount for `avg_log2FC` (default `1.0`).
#' @param fc_mode Fold-change formula: `"seurat_v5"` (default, exact match to
#'   Seurat v5 `log2(((sum(expm1) + pseudo)/n1) / ((sum(expm1) + pseudo)/n2))`)
#'   or `"seurat_v4"` (group-size invariant `log2((mean(expm1) + pseudo) / ...)`).
#' @param min.cells.gene Minimum expressing cells across the two compared groups
#'   (default `1L`; set `0L` to keep all genes including all-zero features).
#' @param continuity_correct Logical; apply +/-0.5 continuity correction to Wilcoxon
#'   Z-statistic (default `FALSE`, matching `presto` & Seurat v5 fast Wilcoxon).
#' @param threads Optional OpenMP thread count.
#' @param progress Logical or `NULL` (defaults to `getOption("fastsc.progress", interactive())`)
#'   controlling live console progress output.
#' @return A `data.frame` with columns `p_val`, `avg_log2FC`, `pct.1`, `pct.2`,
#'   `p_val_adj`, `fdr`, `log10_p_val`, `z_stat`, `auc`, and `gene`, sorted by
#'   statistical significance (`log10_p_val`) and effect size (`avg_log2FC`).
#' @export
fastsc_find_markers <- function(obj,
                                ident.1,
                                ident.2 = NULL,
                                group.by = NULL,
                                group_vec = NULL,
                                assay = "RNA",
                                logfc.threshold = 0.0,
                                min.pct = 0.0,
                                only.pos = FALSE,
                                pseudocount.use = 1.0,
                                fc_mode = c("seurat_v5", "seurat_v4"),
                                min.cells.gene = 1L,
                                continuity_correct = FALSE,
                                threads = NULL,
                                progress = NULL) {
  .fastsc_find_markers(
    obj = obj,
    ident.1 = ident.1,
    ident.2 = ident.2,
    group.by = group.by,
    group_vec = group_vec,
    assay = assay,
    logfc.threshold = logfc.threshold,
    min.pct = min.pct,
    only.pos = only.pos,
    pseudocount.use = pseudocount.use,
    fc_mode = fc_mode,
    min.cells.gene = min.cells.gene,
    continuity_correct = continuity_correct,
    threads = threads,
    progress = progress
  )
}

.fastsc_find_markers <- function(obj,
                                ident.1,
                                ident.2 = NULL,
                                group.by = NULL,
                                group_vec = NULL,
                                assay = "RNA",
                                logfc.threshold = 0.0,
                                min.pct = 0.0,
                                only.pos = FALSE,
                                pseudocount.use = 1.0,
                                fc_mode = c("seurat_v5", "seurat_v4"),
                                min.cells.gene = 1L,
                                continuity_correct = FALSE,
                                threads = NULL,
                                progress = NULL,
                                seurat_pct = FALSE) {
  fc_mode <- match.arg(fc_mode)
  counts_list <- fastsc_get_counts_list(obj, assay = assay)
  genes <- attr(counts_list, "genes")
  cells <- attr(counts_list, "cells")
  G <- length(genes)
  N <- length(cells)
  th <- fastsc_threads(threads, track = "latency", n_cells = N)

  if (!is.null(group_vec)) {
    grp_raw <- as.character(.fastsc_align_named_vector(group_vec, cells, "group_vec"))
  } else if (base::inherits(obj, "Seurat")) {
    if (is.null(group.by)) {
      id_v <- SeuratObject::Idents(obj)
      if (!is.null(names(id_v)) && anyNA(base::match(cells, names(id_v)))) {
        stop("Idents(obj) names do not cover all cells in assay '", assay, "'.")
      }
      grp_raw <- as.character(id_v[cells])
    } else {
      md <- obj@meta.data
      if (!(group.by %in% base::colnames(md))) {
        stop("group.by column '", group.by, "' not found in obj@meta.data.")
      }
      if (!is.null(base::rownames(md)) && anyNA(base::match(cells, base::rownames(md)))) {
        stop("obj@meta.data rownames do not cover all cells in assay '", assay, "'.")
      }
      grp_raw <- as.character(md[cells, group.by])
    }
  } else if (base::inherits(obj, "SummarizedExperiment")) {
    md <- .fastsc_get_metadata(obj, cells = cells)
    if (is.null(group.by) || !(group.by %in% base::colnames(md))) {
      stop("Please provide group.by (column in colData) or group_vec for SingleCellExperiment.")
    }
    grp_raw <- as.character(md[[group.by]])
  } else {
    stop("Please provide group_vec for raw matrix inputs.")
  }

  g1_mask <- grp_raw %in% as.character(ident.1)
  if (is.null(ident.2)) {
    g2_mask <- !g1_mask & !is.na(grp_raw)
  } else {
    g2_mask <- (grp_raw %in% as.character(ident.2)) & !g1_mask
  }
  if (sum(g1_mask) < 1L) stop("No cells matched ident.1.")
  if (sum(g2_mask) < 1L) stop("No cells matched ident.2.")

  grp_flag <- integer(N)
  grp_flag[g1_mask] <- 1L
  grp_flag[g2_mask] <- 2L

  cell_umi <- unlist(lapply(counts_list, Matrix::colSums), use.names = FALSE)
  res <- fast_wilcox_2grp_cpp(
    counts_list        = counts_list,
    grp_flag           = grp_flag,
    cell_umi           = as.numeric(cell_umi),
    scale_factor       = 1e4,
    pseudocount        = as.numeric(pseudocount.use),
    seurat_v5_fc       = identical(fc_mode, "seurat_v5"),
    min_cells_gene     = as.integer(min.cells.gene),
    continuity_correct = isTRUE(continuity_correct),
    n_threads          = th,
    show_progress      = .fastsc_use_progress(progress)
  )

  # Compute BH FDR & Bonferroni across all G genes BEFORE threshold filtering
  p_adj_bonf <- pmin(1.0, res$p_val * G)
  p_adj_fdr  <- stats::p.adjust(res$p_val, method = "BH")

  # Seurat's FoldChange rounds detection rates before applying min.pct.
  # Round the original ratios once. Direct FastSC calls keep full precision.
  if (seurat_pct) {
    res$pct.1 <- round(res$pct.1, 3L)
    res$pct.2 <- round(res$pct.2, 3L)
  }
  keep <- (pmax(res$pct.1, res$pct.2) >= min.pct) &
    if (isTRUE(only.pos)) (res$avg_log2FC >= logfc.threshold) else (abs(res$avg_log2FC) >= logfc.threshold)
  if (seurat_pct && isTRUE(only.pos)) keep <- keep & res$avg_log2FC > 0
  if (min.cells.gene > 0L) {
    keep <- keep & ((res$pct.1 > 0) | (res$pct.2 > 0))
  }

  idx <- which(keep)
  if (length(idx) == 0L) {
    return(data.frame(
      p_val = numeric(0), avg_log2FC = numeric(0), pct.1 = numeric(0), pct.2 = numeric(0),
      p_val_adj = numeric(0), fdr = numeric(0), log10_p_val = numeric(0),
      z_stat = numeric(0), auc = numeric(0), gene = character(0), stringsAsFactors = FALSE
    ))
  }

  out <- data.frame(
    p_val       = res$p_val[idx],
    avg_log2FC  = res$avg_log2FC[idx],
    pct.1       = round(res$pct.1[idx], 4),
    pct.2       = round(res$pct.2[idx], 4),
    p_val_adj   = p_adj_bonf[idx],
    fdr         = p_adj_fdr[idx],
    log10_p_val = res$log10_p_val[idx],
    z_stat      = res$z_stat[idx],
    auc         = res$auc[idx],
    gene        = genes[res$gene_idx[idx]],
    stringsAsFactors = FALSE
  )
  # Order by underflow-proof log10_p_val first, then |avg_log2FC|
  ord <- base::order(out$log10_p_val, -abs(out$avg_log2FC))
  out <- out[ord, , drop = FALSE]
  base::rownames(out) <- out$gene
  out
}

#' Zero-Copy Multi-Layer Exact Wilcoxon FindAllMarkers (One-vs-Rest)
#'
#' Computes exact tie-corrected Wilcoxon rank-sum tests for every group vs all
#' other cells in a single parallel pass across multi-layer counts without
#' `JoinLayers()`. Returns standard 7-column Seurat format (plus optional
#' `auc`, `log10_p_val`, `fdr` columns when `extra_cols = TRUE`).
#'
#' @param obj A `Seurat`, `SingleCellExperiment`, `dgCMatrix`, or list of `dgCMatrix`.
#' @param assay Assay name (default `"RNA"`).
#' @param group.by Metadata column name defining clusters/groups.
#' @param group_vec Optional explicit group vector of length `N`.
#' @param only.pos Keep only positive markers (default `TRUE`).
#' @param min.pct Minimum detection fraction in either group (default `0.1`).
#' @param logfc.threshold Minimum `avg_log2FC` (default `0.25`; set `0` for full genome).
#' @param pseudocount.use Pseudocount for `avg_log2FC` (default `1.0`).
#' @param fc_mode Fold-change formula: `"seurat_v5"` (default) or `"seurat_v4"`.
#' @param min.cells.gene Minimum expressing cells per gene (default `10L`).
#' @param extra_cols Logical; if `TRUE`, append `auc`, `log10_p_val`, and `fdr` columns
#'   (default `FALSE` for strict 7-column Seurat drop-in compatibility).
#' @param threads Optional OpenMP thread count.
#' @param progress Logical or `NULL` (defaults to `getOption("fastsc.progress", interactive())`)
#'   controlling live console progress output.
#' @return A `data.frame` of cluster markers.
#' @export
fastsc_find_all_markers <- function(obj,
                                    assay = "RNA",
                                    group.by = NULL,
                                    group_vec = NULL,
                                    only.pos = TRUE,
                                    min.pct = 0.1,
                                    logfc.threshold = 0.25,
                                    pseudocount.use = 1.0,
                                    fc_mode = c("seurat_v5", "seurat_v4"),
                                    min.cells.gene = 10L,
                                    extra_cols = FALSE,
                                    threads = NULL,
                                    progress = NULL) {
  .fastsc_find_all_markers(
    obj = obj,
    assay = assay,
    group.by = group.by,
    group_vec = group_vec,
    only.pos = only.pos,
    min.pct = min.pct,
    logfc.threshold = logfc.threshold,
    pseudocount.use = pseudocount.use,
    fc_mode = fc_mode,
    min.cells.gene = min.cells.gene,
    extra_cols = extra_cols,
    threads = threads,
    progress = progress
  )
}

.fastsc_find_all_markers <- function(obj,
                                    assay = "RNA",
                                    group.by = NULL,
                                    group_vec = NULL,
                                    only.pos = TRUE,
                                    min.pct = 0.1,
                                    logfc.threshold = 0.25,
                                    pseudocount.use = 1.0,
                                    fc_mode = c("seurat_v5", "seurat_v4"),
                                    min.cells.gene = 10L,
                                    extra_cols = FALSE,
                                    threads = NULL,
                                    progress = NULL,
                                    seurat_pct = FALSE) {
  fc_mode <- match.arg(fc_mode)
  counts_list <- fastsc_get_counts_list(obj, assay = assay)
  genes <- attr(counts_list, "genes")
  cells <- attr(counts_list, "cells")
  G <- length(genes)
  N <- length(cells)
  th <- fastsc_threads(threads, track = "latency", n_cells = N)

  if (!is.null(group_vec)) {
    grp_raw <- .fastsc_align_named_vector(group_vec, cells, "group_vec")
  } else if (base::inherits(obj, "Seurat")) {
    if (is.null(group.by)) {
      id_v <- SeuratObject::Idents(obj)
      if (!is.null(names(id_v)) && anyNA(base::match(cells, names(id_v)))) {
        stop("Idents(obj) names do not cover all cells in assay '", assay, "'.")
      }
      grp_raw <- id_v[cells]
    } else {
      md <- obj@meta.data
      if (!(group.by %in% base::colnames(md))) {
        stop("group.by column '", group.by, "' not found in obj@meta.data.")
      }
      if (!is.null(base::rownames(md)) && anyNA(base::match(cells, base::rownames(md)))) {
        stop("obj@meta.data rownames do not cover all cells in assay '", assay, "'.")
      }
      grp_raw <- md[cells, group.by]
    }
  } else if (base::inherits(obj, "SummarizedExperiment")) {
    md <- .fastsc_get_metadata(obj, cells = cells)
    if (is.null(group.by) || !(group.by %in% base::colnames(md))) {
      stop("Please provide group.by or group_vec for SingleCellExperiment.")
    }
    grp_raw <- md[[group.by]]
  } else {
    stop("Please provide group_vec for raw matrix inputs.")
  }

  grp_fac <- droplevels(factor(grp_raw))
  if (nlevels(grp_fac) < 2L) stop("Need >= 2 groups for fastsc_find_all_markers().")

  cell_umi <- unlist(lapply(counts_list, Matrix::colSums), use.names = FALSE)
  res <- fast_wilcox_multilayer_cpp(
    counts_list    = counts_list,
    group_id1      = as.integer(grp_fac),
    n_groups       = nlevels(grp_fac),
    cell_umi       = as.numeric(cell_umi),
    scale_factor   = 1e4,
    pseudocount    = as.numeric(pseudocount.use),
    seurat_v5_fc   = identical(fc_mode, "seurat_v5"),
    min_cells_gene = as.integer(min.cells.gene),
    n_threads      = th,
    show_progress  = .fastsc_use_progress(progress)
  )

  # P0-26: Compute Bonferroni & per-group BH FDR across ALL G genes BEFORE threshold filtering
  # so FDR never shifts when changing logfc.threshold / min.pct / only.pos!
  p_adj_bonf <- pmin(1.0, res$p_val * G)
  p_adj_fdr <- if (isTRUE(extra_cols)) {
    stats::ave(res$p_val, res$group_idx, FUN = function(p) stats::p.adjust(p, method = "BH"))
  } else {
    NULL
  }

  # Seurat's FoldChange rounds detection rates before applying min.pct.
  # Round the original ratios once. Direct FastSC calls keep full precision.
  if (seurat_pct) {
    res$pct.1 <- round(res$pct.1, 3L)
    res$pct.2 <- round(res$pct.2, 3L)
  }
  keep <- (pmax(res$pct.1, res$pct.2) >= min.pct) &
    if (isTRUE(only.pos)) (res$avg_log2FC >= logfc.threshold) else (abs(res$avg_log2FC) >= logfc.threshold)
  if (seurat_pct && isTRUE(only.pos)) keep <- keep & res$avg_log2FC > 0
  if (min.cells.gene > 0L) {
    keep <- keep & ((res$pct.1 > 0) | (res$pct.2 > 0))
  }

  idx <- which(keep)
  if (length(idx) == 0L) {
    empty <- data.frame(
      p_val = numeric(0), avg_log2FC = numeric(0), pct.1 = numeric(0),
      pct.2 = numeric(0), p_val_adj = numeric(0),
      cluster = factor(character(0), levels = levels(grp_fac)),
      gene = character(0), stringsAsFactors = FALSE
    )
    if (isTRUE(extra_cols)) {
      empty$auc <- numeric(0); empty$log10_p_val <- numeric(0); empty$fdr <- numeric(0)
    }
    return(empty)
  }

  out <- data.frame(
    p_val      = res$p_val[idx],
    avg_log2FC = res$avg_log2FC[idx],
    pct.1      = round(res$pct.1[idx], 3),
    pct.2      = round(res$pct.2[idx], 3),
    p_val_adj  = p_adj_bonf[idx],
    cluster    = factor(levels(grp_fac)[res$group_idx[idx]], levels = levels(grp_fac)),
    gene       = genes[res$gene_idx[idx]],
    stringsAsFactors = FALSE
  )
  if (isTRUE(extra_cols)) {
    out$auc <- res$auc[idx]
    out$log10_p_val <- res$log10_p_val[idx]
    out$fdr <- p_adj_fdr[idx]
  }
  ord <- base::order(out$cluster, res$log10_p_val[idx], -out$avg_log2FC)
  out <- out[ord, , drop = FALSE]
  base::rownames(out) <- make.unique(out$gene)
  out
}
