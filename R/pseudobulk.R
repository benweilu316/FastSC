#' Zero-Copy Multi-Layer Pseudobulk Aggregation
#'
#' Aggregates raw UMI counts, mean `log1p(CP10K)` expression, detection
#' fraction (`pct_expr`), and cell counts across arbitrary sample / cell-type
#' groupings directly from multi-layer sparse matrices in a single lock-free
#' OpenMP pass (zero `JoinLayers()`, ready for `DESeq2`, `edgeR`, or `limma-voom`).
#'
#' @param obj A `Seurat`, `SingleCellExperiment`, `dgCMatrix`, or list of `dgCMatrix`.
#' @param group.by One or more metadata column names (joined with `sep`) for
#'   `Seurat` / `SingleCellExperiment`.
#' @param group_vec Optional explicit grouping vector of length `N`.
#' @param assay Assay name (default `"RNA"`).
#' @param sep Separator when combining multiple `group.by` columns (default `"__"`).
#' @param min_cells Minimum cells required to retain a pseudobulk profile (default `1L`).
#' @param threads Optional OpenMP thread count.
#' @param progress Logical or `NULL` controlling live console progress output.
#' @return A list with `counts` (`G x M` matrix), `mean_lognorm` (`G x M`),
#'   `pct_expr` (`G x M`), and `n_cells` (named integer vector).
#' @export
fastsc_pseudobulk <- function(obj,
                              group.by = NULL,
                              group_vec = NULL,
                              assay = "RNA",
                              sep = "__",
                              min_cells = 1L,
                              threads = NULL,
                              progress = NULL) {
  counts_list <- fastsc_get_counts_list(obj, assay = assay)
  genes <- attr(counts_list, "genes")
  cells <- attr(counts_list, "cells")
  N <- length(cells)
  th <- fastsc_threads(threads, track = "latency", n_cells = N)

  if (!is.null(group_vec)) {
    if (length(group_vec) != N) stop("group_vec length must equal cell count N.")
    if (!is.null(names(group_vec)) && !is.null(cells) && all(cells %in% names(group_vec))) {
      g_raw <- as.character(group_vec[cells])
    } else {
      g_raw <- as.character(group_vec)
    }
  } else {
    md <- .fastsc_get_metadata(obj, cells = cells)
    if (is.null(md)) stop("Provide group_vec for raw matrix inputs.")
    if (is.null(group.by)) stop("Provide group.by metadata column name(s).")
    miss <- base::setdiff(group.by, base::colnames(md))
    if (length(miss) > 0L) stop("Missing group.by column(s): ", paste(miss, collapse = ", "))
    if (length(group.by) == 1L) {
      g_raw <- as.character(md[[group.by]])
    } else {
      g_raw <- do.call(paste, c(lapply(group.by, function(col) as.character(md[[col]])), list(sep = sep)))
    }
  }

  valid <- !is.na(g_raw)
  grp_fac <- factor(g_raw[valid])
  lvls <- levels(grp_fac)
  M <- length(lvls)
  if (M < 1L) stop("No valid non-NA groups found.")

  gid <- integer(N)
  gid[valid] <- as.integer(grp_fac)

  cell_umi <- unlist(lapply(counts_list, Matrix::colSums), use.names = FALSE)
  res <- fast_pseudobulk_cpp(
    counts_list  = counts_list,
    group_id1    = gid,
    n_groups     = M,
    cell_umi     = as.numeric(cell_umi),
    scale_factor = 1e4,
    n_threads    = th,
    show_progress = .fastsc_use_progress(progress)
  )

  keep <- res$n_cells >= as.integer(min_cells)
  cnt <- res$counts[, keep, drop = FALSE]
  mlg <- res$mean_lognorm[, keep, drop = FALSE]
  pct <- res$pct_expr[, keep, drop = FALSE]
  nc  <- res$n_cells[keep]
  kept_lvls <- lvls[keep]

  base::rownames(cnt) <- genes; base::colnames(cnt) <- kept_lvls
  base::rownames(mlg) <- genes; base::colnames(mlg) <- kept_lvls
  base::rownames(pct) <- genes; base::colnames(pct) <- kept_lvls
  names(nc) <- kept_lvls

  list(counts = cnt, mean_lognorm = mlg, pct_expr = pct, n_cells = nc)
}
