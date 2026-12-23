#' Extract Multi-Layer Sparse Counts Zero-Copy
#'
#' Unified backend adapter that returns a list of `Matrix::dgCMatrix` count
#' layers without invoking `JoinLayers()` (avoiding 32-bit `dgCMatrix` integer
#' overflow above 2.14B non-zeros and avoiding multi-gigabyte copies).
#'
#' Supports:
#' * `Seurat` v5 (`Assay5`, single or multi-layer `counts*`)
#' * `Seurat` v4 (`Assay`)
#' * `SingleCellExperiment` (`counts` assay)
#' * Raw `dgCMatrix` or `list` of `dgCMatrix` (strictly aligns gene rows across layers)
#' * `BPCells` `IterableMatrix` (converted chunk-safely to `dgCMatrix` list)
#'
#' @param obj A `Seurat`, `SingleCellExperiment`, `dgCMatrix`, `IterableMatrix`,
#'   or a `list` of `dgCMatrix` objects.
#' @param assay Optional assay name for `Seurat` or `SingleCellExperiment` objects.
#'   When `NULL` (default), automatically selects `"RNA"` / default assay for
#'   `Seurat` and `"counts"` / first assay for `SingleCellExperiment`. When
#'   explicitly provided, missing assays raise an error rather than silently
#'   substituting another assay.
#' @return A `list` of `dgCMatrix` matrices with attributes `genes`, `cells`,
#'   and `assay`.
#' @export
fastsc_get_counts_list <- function(obj, assay = NULL) {
  if (!is.null(assay)) {
    if (!is.character(assay) || length(assay) != 1L || is.na(assay) || !nzchar(assay)) {
      stop("assay must be NULL or a single non-empty character string.")
    }
  }

  # 1. Raw dgCMatrix
  if (base::inherits(obj, "dgCMatrix")) {
    genes <- base::rownames(obj)
    cells <- base::colnames(obj)
    if (is.null(genes)) genes <- paste0("Gene_", seq_len(nrow(obj)))
    if (is.null(cells)) cells <- paste0("Cell_", seq_len(ncol(obj)))
    out <- list(obj)
    attr(out, "genes") <- genes
    attr(out, "cells") <- cells
    attr(out, "assay") <- "matrix"
    return(out)
  }

  # 2. List of dgCMatrix layers (P0-01: strict gene-row alignment across layers)
  if (is.list(obj) && !base::isS4(obj) && length(obj) >= 1L &&
      all(vapply(obj, function(x) base::inherits(x, "Matrix") || is.matrix(x), logical(1L)))) {
    out <- lapply(obj, function(m) if (base::inherits(m, "dgCMatrix")) m else methods::as(m, "dgCMatrix"))
    rn_list <- lapply(out, base::rownames)
    has_rn <- vapply(rn_list, function(rn) !is.null(rn), logical(1L))

    if (any(has_rn) && !all(has_rn)) {
      stop("Mixed named and unnamed count layers in list: all layers must either have rownames or all omit rownames.")
    }

    if (!any(has_rn)) {
      nrows <- vapply(out, nrow, integer(1L))
      if (length(unique(nrows)) != 1L) {
        stop("Row count mismatch across unnamed count layers in list.")
      }
      genes <- paste0("Gene_", seq_len(nrows[1L]))
    } else {
      for (k in seq_along(rn_list)) {
        rn_k <- rn_list[[k]]
        if (anyNA(rn_k) || anyDuplicated(rn_k)) {
          stop("Count layer ", k, " contains NA or duplicate gene rownames.")
        }
      }
      genes1 <- rn_list[[1L]]
      all_identical <- all(vapply(rn_list, function(rn_k) identical(rn_k, genes1), logical(1L)))
      if (all_identical) {
        # Zero-copy fast path when every layer has identical gene names in identical order
        genes <- genes1
      } else {
        # Build unified gene universe (preserving layer-1 order first, then any extra genes)
        genes <- unique(unlist(rn_list, use.names = FALSE))
        n_genes <- length(genes)
        out <- lapply(seq_along(out), function(k) {
          m <- out[[k]]
          rn_k <- rn_list[[k]]
          if (identical(rn_k, genes)) return(m)
          idx <- base::match(rn_k, genes)
          if (length(rn_k) == n_genes && !anyNA(idx)) {
            # Pure row permutation: reorder directly onto unified gene order
            perm <- base::match(genes, rn_k)
            m <- m[perm, , drop = FALSE]
            base::rownames(m) <- genes
            return(m)
          }
          valid_r <- !is.na(idx)
          P <- Matrix::sparseMatrix(
            i = idx[valid_r], j = which(valid_r), x = 1.0,
            dims = c(n_genes, nrow(m))
          )
          m <- methods::as(P %*% m, "dgCMatrix")
          base::rownames(m) <- genes
          m
        })
      }
    }

    cells <- unlist(lapply(seq_along(out), function(k) {
      cn <- base::colnames(out[[k]])
      if (is.null(cn)) paste0("L", k, "_Cell_", seq_len(ncol(out[[k]]))) else cn
    }), use.names = FALSE)
    attr(out, "genes") <- genes
    attr(out, "cells") <- cells
    attr(out, "assay") <- "list"
    return(out)
  }

  # 3. BPCells IterableMatrix (chunk-safe split so no single layer overflows 2^31-1 nnz)
  if (base::inherits(obj, "IterableMatrix")) {
    nc <- ncol(obj)
    blk <- 250000L
    starts <- seq.int(1L, nc, by = blk)
    out <- lapply(starts, function(s) {
      e <- min(nc, s + blk - 1L)
      methods::as(obj[, s:e, drop = FALSE], "dgCMatrix")
    })
    genes <- base::rownames(obj)
    cells <- base::colnames(obj)
    if (is.null(genes)) genes <- paste0("Gene_", seq_len(nrow(obj)))
    if (is.null(cells)) cells <- paste0("Cell_", seq_len(nc))
    attr(out, "genes") <- genes
    attr(out, "cells") <- cells
    attr(out, "assay") <- "BPCells"
    return(out)
  }

  # 4. SingleCellExperiment / SummarizedExperiment (P0-03: strict explicit assay check)
  if (base::inherits(obj, "SingleCellExperiment") ||
      base::inherits(obj, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop("Package 'SummarizedExperiment' is required for SingleCellExperiment inputs.")
    }
    anames <- SummarizedExperiment::assayNames(obj)
    if (length(anames) == 0L) stop("No assays found in SingleCellExperiment object.")
    if (is.null(assay)) {
      use_a <- if ("counts" %in% anames) "counts" else anames[1L]
    } else {
      if (!(assay %in% anames)) {
        stop("Assay '", assay, "' not found in SingleCellExperiment object. Available assays: ",
             paste(anames, collapse = ", "))
      }
      use_a <- assay
    }
    m <- SummarizedExperiment::assay(obj, use_a)
    if (base::inherits(m, "IterableMatrix")) {
      return(fastsc_get_counts_list(m, assay = use_a))
    }
    if (!base::inherits(m, "dgCMatrix")) m <- methods::as(m, "dgCMatrix")
    genes <- base::rownames(obj)
    cells <- base::colnames(obj)
    if (is.null(genes)) genes <- paste0("Gene_", seq_len(nrow(m)))
    if (is.null(cells)) cells <- paste0("Cell_", seq_len(ncol(m)))
    out <- list(m)
    attr(out, "genes") <- genes
    attr(out, "cells") <- cells
    attr(out, "assay") <- use_a
    return(out)
  }

  # 5. Seurat v4 / v5 (P0-03: explicit missing assay stops; NULL selects RNA/DefaultAssay)
  if (base::inherits(obj, "Seurat")) {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
      stop("Package 'SeuratObject' is required for Seurat inputs.")
    }
    avail_assays <- SeuratObject::Assays(obj)
    if (length(avail_assays) == 0L) stop("No assays found in Seurat object.")
    if (is.null(assay)) {
      assay <- if ("RNA" %in% avail_assays) "RNA" else SeuratObject::DefaultAssay(obj)
    } else if (!(assay %in% avail_assays)) {
      stop("Assay '", assay, "' not found in Seurat object. Available assays: ",
           paste(avail_assays, collapse = ", "))
    }
    ass <- obj[[assay]]
    if (base::inherits(ass, "Assay5")) {
      lyrs <- grep("^counts", SeuratObject::Layers(ass), value = TRUE)
      if (length(lyrs) == 0L) stop("No counts* layer found in assay ", assay)
      genes <- base::rownames(ass)
      cells <- unlist(lapply(lyrs, function(l) SeuratObject::Cells(ass, layer = l)), use.names = FALSE)
      out <- lapply(lyrs, function(l) {
        m <- ass@layers[[l]]
        lyr_genes <- tryCatch(SeuratObject::Features(ass, layer = l), error = function(e) base::rownames(m))
        if (is.null(m)) {
          m <- SeuratObject::LayerData(ass, layer = l)
          if (is.null(lyr_genes)) lyr_genes <- base::rownames(m)
        }
        if (base::inherits(m, "IterableMatrix")) {
          m <- methods::as(m, "dgCMatrix")
        } else if (!base::inherits(m, "dgCMatrix")) {
          m <- methods::as(m, "dgCMatrix")
        }
        if (!is.null(lyr_genes) &&
            (length(lyr_genes) != length(genes) || !identical(lyr_genes, genes))) {
          if (nrow(m) != length(lyr_genes)) {
            m <- SeuratObject::LayerData(ass, layer = l)
            if (!base::inherits(m, "dgCMatrix")) m <- methods::as(m, "dgCMatrix")
            lyr_genes <- base::rownames(m)
          }
          idx <- base::match(lyr_genes, genes)
          valid_r <- !is.na(idx)
          P <- Matrix::sparseMatrix(
            i = idx[valid_r], j = which(valid_r), x = 1.0,
            dims = c(length(genes), nrow(m))
          )
          m <- methods::as(P %*% m, "dgCMatrix")
          base::rownames(m) <- genes
        }
        m
      })
    } else {
      m <- SeuratObject::GetAssayData(ass, slot = "counts")
      if (!base::inherits(m, "dgCMatrix")) m <- methods::as(m, "dgCMatrix")
      out <- list(m)
      genes <- base::rownames(m)
      cells <- base::colnames(m)
    }
    attr(out, "genes") <- genes
    attr(out, "cells") <- cells
    attr(out, "assay") <- assay
    return(out)
  }

  stop("Unsupported input class '", paste(class(obj), collapse = "/"),
       "'. Expected Seurat, SingleCellExperiment, dgCMatrix, list of dgCMatrix, or IterableMatrix.")
}

# Internal helper: check whether a data.frame / matrix has explicit non-automatic rownames
.fastsc_has_explicit_rownames <- function(x) {
  if (is.data.frame(x)) {
    rni <- base::.row_names_info(x, 1L)
    if (rni <= 0L) return(FALSE)
    rn <- base::rownames(x)
    if (is.null(rn)) return(FALSE)
    if (identical(rn, as.character(seq_len(nrow(x))))) return(FALSE)
    return(TRUE)
  }
  !is.null(base::rownames(x))
}

# Internal helper (P0-02): strictly align named vectors/matrices/data.frames to cell IDs.
# When names/explicit rownames are present, verifies complete 1-to-1 match and reorders;
# errors on missing/duplicate names. Only unnamed inputs of exact length N use positional order.
.fastsc_align_cells <- function(vec_or_df, cells, name = "input") {
  if (is.null(vec_or_df)) return(NULL)
  n_cells <- length(cells)
  has_cells <- !is.null(cells) && length(cells) > 0L

  if (is.data.frame(vec_or_df) || is.matrix(vec_or_df)) {
    if (has_cells && .fastsc_has_explicit_rownames(vec_or_df)) {
      rn <- base::rownames(vec_or_df)
      if (anyNA(rn) || anyDuplicated(rn)) {
        stop(name, " contains NA or duplicate cell rownames.")
      }
      miss <- base::setdiff(cells, rn)
      if (length(miss) > 0L) {
        preview <- paste(utils::head(miss, 5L), collapse = ", ")
        stop(name, " is missing ", length(miss), " cell(s) required by input (e.g., ", preview, ").")
      }
      if (!identical(rn, cells)) {
        vec_or_df <- vec_or_df[cells, , drop = FALSE]
      }
      return(vec_or_df)
    }
    if (has_cells && nrow(vec_or_df) != n_cells) {
      stop(name, " row count (", nrow(vec_or_df), ") must equal cell count (", n_cells, ").")
    }
    return(vec_or_df)
  }

  # 1D atomic vector or factor
  nm <- base::names(vec_or_df)
  if (has_cells && !is.null(nm)) {
    if (anyNA(nm) || anyDuplicated(nm)) {
      stop(name, " contains NA or duplicate cell names.")
    }
    miss <- base::setdiff(cells, nm)
    if (length(miss) > 0L) {
      preview <- paste(utils::head(miss, 5L), collapse = ", ")
      stop(name, " is missing ", length(miss), " cell(s) required by input (e.g., ", preview, ").")
    }
    if (!identical(nm, cells)) {
      vec_or_df <- vec_or_df[cells]
    }
    return(vec_or_df)
  }
  if (has_cells && length(vec_or_df) != n_cells) {
    stop(name, " length (", length(vec_or_df), ") must equal cell count (", n_cells, ").")
  }
  vec_or_df
}

# Internal helper: extract metadata data.frame uniformly across Seurat / SCE with strict cell alignment
.fastsc_get_metadata <- function(obj, cells = NULL) {
  if (base::inherits(obj, "Seurat")) {
    md <- obj@meta.data
  } else if (base::inherits(obj, "SummarizedExperiment")) {
    md <- as.data.frame(SummarizedExperiment::colData(obj))
  } else {
    return(NULL)
  }
  if (!is.null(cells)) {
    md <- .fastsc_align_cells(md, cells = cells, name = "object metadata")
  }
  md
}
