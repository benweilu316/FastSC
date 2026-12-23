#' Zero-Copy Multi-Layer Pseudobulk Aggregation
#'
#' Aggregates raw UMI counts, mean `log1p(CP10K)` expression, detection
#' fraction (`pct_expr`), and cell counts across arbitrary sample / cell-type
#' groupings directly from multi-layer sparse matrices in a single lock-free
#' OpenMP pass (zero `JoinLayers()`, ready for `DESeq2`, `edgeR`, or `limma-voom`).
#'
#' Multi-column `group.by` uses collision-free tuple integer encoding internally
#' after checking `is.na()` on every raw column (so `(A__B, C)` and `(A, B__C)`
#' are never merged, and `NA` values are cleanly excluded rather than converted
#' to literal `"NA"`).
#'
#' @param obj A `Seurat`, `SingleCellExperiment`, `dgCMatrix`, or list of `dgCMatrix`.
#' @param group.by One or more metadata column names (joined with `sep` for display)
#'   for `Seurat` / `SingleCellExperiment`.
#' @param group_vec Optional explicit grouping vector of length `N`.
#' @param assay Assay name (default `"RNA"`).
#' @param sep Display separator when combining multiple `group.by` columns (default `"__"`).
#' @param min_cells Minimum cells required to retain a pseudobulk profile (default `1L`).
#' @param what Aggregation payload: `"all"` (default; returns `counts`, `mean_lognorm`,
#'   `pct_expr`, `n_cells`) or `"counts"` (fast counts-only path skipping `cell_umi`
#'   and `log1p`, 1.5-3.5x faster for `AggregateExpression`).
#' @param threads Optional OpenMP thread count.
#' @param progress Logical or `NULL` controlling live console progress output.
#' @return A list with `counts` (`G x M` matrix), `mean_lognorm` (`G x M` or `NULL`),
#'   `pct_expr` (`G x M` or `NULL`), and `n_cells` (named integer vector).
#' @export
fastsc_pseudobulk <- function(obj,
                              group.by = NULL,
                              group_vec = NULL,
                              assay = "RNA",
                              sep = "__",
                              min_cells = 1L,
                              what = c("all", "counts"),
                              threads = NULL,
                              progress = NULL) {
  what <- match.arg(what)
  counts_only <- identical(what, "counts")

  counts_list <- fastsc_get_counts_list(obj, assay = assay)
  genes <- attr(counts_list, "genes")
  cells <- attr(counts_list, "cells")
  N <- length(cells)
  th <- fastsc_threads(threads, track = "latency", n_cells = N)

  if (!is.null(group_vec)) {
    if (length(group_vec) != N) {
      stop("group_vec length (", length(group_vec), ") must equal cell count N (", N, ").")
    }
    if (!is.null(names(group_vec))) {
      if (anyDuplicated(names(group_vec)) > 0L) {
        stop("Duplicate cell names detected in group_vec.")
      }
      idx <- base::match(cells, names(group_vec))
      if (anyNA(idx)) {
        stop("Named group_vec does not match all cell IDs in object; refusing silent positional fallback.")
      }
      group_vec <- group_vec[idx]
    }
    valid <- !is.na(group_vec)
    if (!any(valid)) stop("No valid non-NA groups found.")
    grp_fac <- factor(as.character(group_vec[valid]))
    lvls <- levels(grp_fac)
    gid <- integer(N)
    gid[valid] <- as.integer(grp_fac)
  } else {
    md <- .fastsc_get_metadata(obj, cells = cells)
    if (is.null(md)) stop("Provide group_vec for raw matrix inputs.")
    if (!is.null(base::rownames(md)) && anyNA(base::match(cells, base::rownames(md)))) {
      stop("Object metadata rownames do not cover all cells in assay '", assay, "'.")
    }
    if (is.null(group.by) || length(group.by) < 1L) {
      stop("Provide group.by metadata column name(s).")
    }
    miss <- base::setdiff(group.by, base::colnames(md))
    if (length(miss) > 0L) stop("Missing group.by column(s): ", paste(miss, collapse = ", "))

    if (length(group.by) == 1L) {
      raw_col <- md[[group.by]]
      valid <- !is.na(raw_col)
      if (!any(valid)) stop("No valid non-NA groups found.")
      grp_fac <- factor(as.character(raw_col[valid]))
      lvls <- levels(grp_fac)
      gid <- integer(N)
      gid[valid] <- as.integer(grp_fac)
    } else {
      # P0-29: Check NA on raw columns FIRST, then encode unique tuples via collision-free
      # per-column integer IDs so (A__B, C) and (A, B__C) NEVER collide!
      col_list <- lapply(group.by, function(col) md[[col]])
      valid <- Reduce(`&`, lapply(col_list, function(v) !is.na(v)))
      if (!any(valid)) stop("No valid non-NA groups found.")

      char_cols <- lapply(col_list, function(v) as.character(v[valid]))
      int_cols <- lapply(char_cols, function(v) {
        u <- base::sort(base::unique(v))
        base::match(v, u)
      })
      tuple_key <- do.call(paste, c(int_cols, list(sep = ":")))
      first_pos <- which(!duplicated(tuple_key))
      ord_u <- do.call(base::order, lapply(char_cols, `[`, first_pos))
      first_pos <- first_pos[ord_u]
      uniq_keys <- tuple_key[first_pos]

      gid <- integer(N)
      gid[valid] <- base::match(tuple_key, uniq_keys)

      lvls <- do.call(paste, c(lapply(char_cols, `[`, first_pos), list(sep = sep)))
      if (anyDuplicated(lvls) > 0L) {
        warning("Pseudobulk display column names collided after joining with sep = '", sep,
                "'; distinct tuple groups were preserved and disambiguated with make.unique().")
        lvls <- make.unique(lvls, sep = ".")
      }
    }
  }

  M <- length(lvls)
  if (M < 1L) stop("No valid non-NA groups found.")

  cell_umi <- if (counts_only) {
    numeric(0)
  } else {
    unlist(lapply(counts_list, Matrix::colSums), use.names = FALSE)
  }

  res <- fast_pseudobulk_cpp(
    counts_list   = counts_list,
    group_id1     = gid,
    n_groups      = M,
    cell_umi      = as.numeric(cell_umi),
    scale_factor  = 1e4,
    n_threads     = th,
    show_progress = .fastsc_use_progress(progress),
    counts_only   = counts_only
  )

  keep <- res$n_cells >= as.integer(min_cells)
  cnt <- res$counts[, keep, drop = FALSE]
  nc  <- res$n_cells[keep]
  kept_lvls <- lvls[keep]

  base::rownames(cnt) <- genes; base::colnames(cnt) <- kept_lvls
  names(nc) <- kept_lvls

  if (counts_only) {
    return(list(counts = cnt, mean_lognorm = NULL, pct_expr = NULL, n_cells = nc))
  }

  mlg <- res$mean_lognorm[, keep, drop = FALSE]
  pct <- res$pct_expr[, keep, drop = FALSE]
  base::rownames(mlg) <- genes; base::colnames(mlg) <- kept_lvls
  base::rownames(pct) <- genes; base::colnames(pct) <- kept_lvls

  list(counts = cnt, mean_lognorm = mlg, pct_expr = pct, n_cells = nc)
}
