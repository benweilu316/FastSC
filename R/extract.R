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
#' * Raw `dgCMatrix` or `list` of `dgCMatrix`
#' * `BPCells` `IterableMatrix` (converted chunk-safely to `dgCMatrix` list)
#'
#' @param obj A `Seurat`, `SingleCellExperiment`, `dgCMatrix`, `IterableMatrix`,
#'   or a `list` of `dgCMatrix` objects sharing identical rows (genes).
#' @param assay Assay name for `Seurat` or `SingleCellExperiment` objects.
#' @return A `list` of `dgCMatrix` matrices with attributes `genes`, `cells`,
#'   and `assay`.
#' @export
fastsc_get_counts_list <- function(obj, assay = "RNA") {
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

  # 2. List of dgCMatrix layers
  if (is.list(obj) && !base::isS4(obj) && length(obj) >= 1L &&
      all(vapply(obj, function(x) base::inherits(x, "Matrix") || is.matrix(x), logical(1L)))) {
    out <- lapply(obj, function(m) if (base::inherits(m, "dgCMatrix")) m else methods::as(m, "dgCMatrix"))
    genes <- base::rownames(out[[1L]])
    if (is.null(genes)) genes <- paste0("Gene_", seq_len(nrow(out[[1L]])))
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

  # 4. SingleCellExperiment / SummarizedExperiment
  if (base::inherits(obj, "SingleCellExperiment") ||
      base::inherits(obj, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop("Package 'SummarizedExperiment' is required for SingleCellExperiment inputs.")
    }
    anames <- SummarizedExperiment::assayNames(obj)
    use_a <- if (assay %in% anames) assay else if ("counts" %in% anames) "counts" else anames[1L]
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

  # 5. Seurat v4 / v5
  if (base::inherits(obj, "Seurat")) {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
      stop("Package 'SeuratObject' is required for Seurat inputs.")
    }
    avail_assays <- SeuratObject::Assays(obj)
    if (!(assay %in% avail_assays)) {
      if ("RNA" %in% avail_assays) {
        assay <- "RNA"
      } else {
        assay <- SeuratObject::DefaultAssay(obj)
      }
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
        # Zero-copy fast path when layer rows match assay genes in identical order;
        # otherwise remap sparse rows onto the unified assay gene universe to prevent
        # silent row misalignment across disjoint-gene multi-layer Seurat v5 objects!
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

# Internal helper: extract metadata data.frame uniformly across Seurat / SCE
.fastsc_get_metadata <- function(obj, cells = NULL) {
  if (base::inherits(obj, "Seurat")) {
    md <- obj@meta.data
  } else if (base::inherits(obj, "SummarizedExperiment")) {
    md <- as.data.frame(SummarizedExperiment::colData(obj))
  } else {
    return(NULL)
  }
  if (!is.null(cells) && !is.null(base::rownames(md)) && all(cells %in% base::rownames(md))) {
    md <- md[cells, , drop = FALSE]
  }
  md
}
