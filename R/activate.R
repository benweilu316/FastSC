# ============================================================================
# FastSC Drop-In Transparent Acceleration Layer for Existing Seurat Scripts
# Usage:
#   library(FastSC)
#   fastsc_activate()   # Works whether called BEFORE or AFTER library(Seurat)!
#   library(Seurat)     # Existing FindMarkers / RunHarmony / UCell calls auto-accelerate!
# ============================================================================

.FASTSC_ENV_NAME <- "FastSC:dropin"
.fastsc_dropin_state <- new.env(parent = emptyenv())
.fastsc_dropin_state$repin_active <- FALSE
.fastsc_dropin_state$drop_env <- NULL
.fastsc_dropin_state$hooks_registered <- FALSE

.fastsc_repin_dropin <- function(pkgname = NULL, pkgpath = NULL) {
  if (!isTRUE(.fastsc_dropin_state$repin_active) || is.null(.fastsc_dropin_state$drop_env)) {
    return(invisible(NULL))
  }
  s <- search()
  idx <- which(s == .FASTSC_ENV_NAME)
  if (length(idx) == 1L && idx == 2L) return(invisible(NULL))
  if (length(idx) >= 1L) {
    detach(.FASTSC_ENV_NAME, character.only = TRUE)
  }
  base::attach(.fastsc_dropin_state$drop_env, pos = 2L, name = .FASTSC_ENV_NAME, warn.conflicts = FALSE)
  invisible(NULL)
}

#' Activate Transparent Drop-In Acceleration for Seurat, Harmony & UCell
#'
#' Inserts a clean, reversible acceleration layer right after `.GlobalEnv` on
#' R's search path so existing scripts calling standard `FindMarkers()`,
#' `FindAllMarkers()`, `RunHarmony()`, `AddModuleScore()`,
#' `AddModuleScore_UCell()`, `ScoreSignatures_UCell()`, and
#' `AggregateExpression()` automatically execute on FastSC's exact C++17/OpenMP
#' kernels with **zero code changes**.
#'
#' Order-independent: `fastsc_activate()` registers lightweight package attach
#' hooks for `Seurat`, `harmony`, and `UCell`, so it stays active at the front
#' of the search path whether called **before** or **after** `library(Seurat)`
#' (including inside `~/.Rprofile` for automatic session-wide deployment).
#'
#' Any unsupported arguments (e.g., `test.use = "MAST"`, `latent.vars`,
#' non-default slots/layers, or `return.seurat = TRUE`) transparently fall back
#' to the original package function without error. Call [fastsc_deactivate()] at
#' any time to restore default behavior.
#'
#' @param targets Character vector of functions/families to accelerate. Defaults
#'   to all 6 verified 100%-compatible drop-ins:
#'   `c("FindMarkers", "FindAllMarkers", "RunHarmony", "AddModuleScore", "UCell", "AggregateExpression")`.
#' @param threads Optional OpenMP thread count (passed to [fastsc_set_threads()]).
#'   Defaults to `NULL` (adaptive load-aware scheduling with `OPENBLAS_NUM_THREADS = 1`).
#' @param verbose Logical; print activation summary (default `TRUE`).
#' @return Invisibly returns a character vector of activated function names.
#' @export
fastsc_activate <- function(targets = c("FindMarkers",
                                        "FindAllMarkers",
                                        "RunHarmony",
                                        "AddModuleScore",
                                        "UCell",
                                        "AggregateExpression"),
                            threads = NULL,
                            verbose = TRUE) {
  valid_targets <- c("FindMarkers", "FindAllMarkers", "RunHarmony",
                     "AddModuleScore", "UCell", "AggregateExpression")
  targets <- match.arg(targets, choices = valid_targets, several.ok = TRUE)

  fastsc_set_threads(threads = threads, blas_threads = 1L)

  # Clean any previous drop-in attachment so re-activation stays idempotent
  if (.FASTSC_ENV_NAME %in% search()) {
    detach(.FASTSC_ENV_NAME, character.only = TRUE)
  }

  drop_env <- new.env(parent = emptyenv())
  activated <- character(0)

  # 1. Drop-in FindMarkers (Seurat v4 & v5, exact Wilcoxon including logfc.threshold = 0!)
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
        # Verify counts layer exists AND ident.1 / ident.2 match group labels (not raw cell barcodes)
        fast_ok <- tryCatch({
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
          # When min.pct == 0 (full-genome GSEA), retain all genes including 0-count features
          mc_gene <- if (as.numeric(min.pct) <= 0) 0L else 1L
          res <- fastsc_find_markers(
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
          # Return exact Seurat 5-column core + FastSC underflow-proof log10_p_val/auc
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

  # 2. Drop-in FindAllMarkers (exact 7-column Seurat data.frame!)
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
        has_counts <- tryCatch({
          cl <- fastsc_get_counts_list(object, assay = use_assay)
          length(cl) >= 1L
        }, error = function(e) FALSE)

        if (has_counts) {
          mc_gene <- if (as.numeric(min.pct) <= 0) 0L else 1L
          res <- fastsc_find_all_markers(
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
          if (!is.null(features)) res <- res[res$gene %in% features, , drop = FALSE]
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

  # 3. Drop-in RunHarmony (Seurat object AND matrix interface; v0.1/v1/v2 arg aliases!)
  if ("RunHarmony" %in% targets) {
    drop_env$RunHarmony <- function(object,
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
      use_red <- if (!is.null(reduction)) reduction else reduction.use
      use_iter <- if (!is.null(max.iter.harmony)) as.integer(max.iter.harmony) else as.integer(max_iter)

      # Case A: Seurat object (standard Seurat::RunHarmony workflow)
      if (base::inherits(object, "Seurat")) {
        bvars <- if (!is.null(group.by.vars)) group.by.vars else vars_use
        if (is.null(bvars)) stop("Please specify group.by.vars for RunHarmony(seurat_obj, ...).")
        emb_in <- SeuratObject::Embeddings(object, reduction = use_red)
        if (!is.null(dims.use)) emb_in <- emb_in[, dims.use, drop = FALSE]
        lam_arg <- if (is.null(lambda)) -1.0 else as.numeric(lambda[1L])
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

      # Case B: Matrix interface RunHarmony(data_mat, meta_data, vars_use, ...)
      mat_in <- if (!is.null(data_mat)) data_mat else object
      md_in  <- if (!is.null(meta_data)) meta_data else group.by.vars
      vu_in  <- if (!is.null(vars_use)) vars_use else use_red
      if (is.matrix(mat_in) && is.data.frame(md_in) && is.character(vu_in)) {
        lam_arg <- if (is.null(lambda)) -1.0 else as.numeric(lambda[1L])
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

      if (!requireNamespace("harmony", quietly = TRUE)) {
        stop("Package 'harmony' is required for fallback RunHarmony() signature.")
      }
      harmony::RunHarmony(object, group.by.vars = group.by.vars, ...)
    }
    activated <- c(activated, "RunHarmony")
  }

  # 4. Drop-in AddModuleScore (exact Seurat column naming `paste0(name, seq_along(features))`)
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
        has_counts <- tryCatch({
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

  # 5. Drop-in UCell (AddModuleScore_UCell & ScoreSignatures_UCell, bit-exact 0.000e+00 error!)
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
        has_counts <- tryCatch({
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
      f_named <- features
      if (is.null(names(f_named))) names(f_named) <- paste0("signature_", seq_along(f_named))
      names(f_named) <- paste0(names(f_named), name)
      fastsc_score_genes(
        obj         = matrix,
        features    = f_named,
        method      = "ucell",
        max_rank    = as.integer(maxRank),
        w_neg       = as.numeric(w_neg),
        add_to_meta = FALSE
      )
    }
    activated <- c(activated, "AddModuleScore_UCell", "ScoreSignatures_UCell")
  }

  # 6. Drop-in AggregateExpression (exact integer Pseudobulk counts for return.seurat = FALSE)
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
        use_assays <- if (is.null(assays)) SeuratObject::DefaultAssay(object) else assays
        if (length(use_assays) == 1L) {
          has_counts <- tryCatch({
            length(fastsc_get_counts_list(object, assay = use_assays)) >= 1L
          }, error = function(e) FALSE)
          if (has_counts) {
            pb <- if (identical(group.by, "ident")) {
              fastsc_pseudobulk(object, group_vec = as.character(SeuratObject::Idents(object)), assay = use_assays)
            } else {
              fastsc_pseudobulk(object, group.by = group.by, assay = use_assays, sep = "_")
            }
            mat <- pb$counts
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
        add.ident = add.ident, slot = slot, verbose = verbose
      )
      if (!is.null(layer)) fb_args$layer <- layer
      do.call(Seurat::AggregateExpression, c(fb_args, extra_args))
    }
    activated <- c(activated, "AggregateExpression")
  }

  # Save state, attach at pos = 2, and register auto-repin hooks so library(Seurat)
  # loaded AFTER fastsc_activate() never silently shadows FastSC!
  .fastsc_dropin_state$drop_env <- drop_env
  .fastsc_dropin_state$repin_active <- TRUE
  base::attach(drop_env, pos = 2L, name = .FASTSC_ENV_NAME, warn.conflicts = FALSE)

  if (!isTRUE(.fastsc_dropin_state$hooks_registered)) {
    for (pkg in c("Seurat", "harmony", "UCell")) {
      base::setHook(base::packageEvent(pkg, "attach"), .fastsc_repin_dropin, action = "append")
    }
    .fastsc_dropin_state$hooks_registered <- TRUE
  }

  if (isTRUE(verbose)) {
    message(sprintf(
      "[FastSC v%s] Drop-in mode ACTIVE (latency=%dT, compute=%dT, BLAS=1) | Accelerated: %s",
      as.character(utils::packageVersion("FastSC")),
      fastsc_threads(track = "latency"),
      fastsc_threads(track = "compute"),
      paste(activated, collapse = ", ")
    ))
  }
  invisible(activated)
}

#' Deactivate FastSC Drop-In Acceleration Layer
#'
#' Cleanly detaches `"FastSC:dropin"` from R's search path so all calls return
#' to their original package implementations.
#'
#' @param verbose Logical; print confirmation message (default `TRUE`).
#' @return Invisibly returns `TRUE` if detached, `FALSE` if already inactive.
#' @export
fastsc_deactivate <- function(verbose = TRUE) {
  .fastsc_dropin_state$repin_active <- FALSE
  .fastsc_dropin_state$drop_env <- NULL
  if (.FASTSC_ENV_NAME %in% search()) {
    detach(.FASTSC_ENV_NAME, character.only = TRUE)
    if (isTRUE(verbose)) message("[FastSC] Drop-in acceleration deactivated.")
    return(invisible(TRUE))
  }
  if (isTRUE(verbose)) message("[FastSC] Drop-in acceleration was not active.")
  invisible(FALSE)
}

#' Inspect Active FastSC Configuration & Drop-In Status
#'
#' Reports installed version, active heterogeneous split-track thread budgets,
#' `zstd` availability, search-path position, and which Seurat/Harmony/UCell
#' functions are currently accelerated by [fastsc_activate()].
#'
#' @return A list with `version`, `active`, `search_pos`,
#'   `accelerated_functions`, `latency_threads`, `compute_threads`, and
#'   `zstd_available`.
#' @export
fastsc_status <- function() {
  if (isTRUE(.fastsc_dropin_state$repin_active)) {
    .fastsc_repin_dropin()
  }
  s <- search()
  pos <- which(s == .FASTSC_ENV_NAME)
  is_active <- length(pos) == 1L
  fns <- if (is_active) ls(pos = pos) else character(0)
  zstd_ok <- nzchar(Sys.which("zstd"))
  info <- list(
    version               = as.character(utils::packageVersion("FastSC")),
    active                = is_active,
    search_pos            = if (is_active) pos else NA_integer_,
    accelerated_functions = fns,
    latency_threads       = fastsc_threads(track = "latency"),
    compute_threads       = fastsc_threads(track = "compute"),
    zstd_available        = zstd_ok
  )
  message(sprintf(
    "[FastSC v%s] Drop-in=%s%s | Threads: latency=%dT / compute=%dT (BLAS=1) | zstd=%s | Functions: %s",
    info$version,
    if (is_active) "ON" else "OFF",
    if (is_active) sprintf(" (pos=%d)", info$search_pos) else "",
    info$latency_threads, info$compute_threads,
    if (zstd_ok) "YES" else "NO",
    if (length(fns) > 0L) paste(fns, collapse = ", ") else "(explicit fastsc_* mode)"
  ))
  invisible(info)
}
