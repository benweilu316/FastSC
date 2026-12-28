#' Parallel C++17/OpenMP 10X & SeekGene Single-Sample Matrix Reader
#'
#' Directly decompresses and parses a single 10X Genomics / SeekGene / STARsolo
#' count matrix from either a directory or a `.zip` archive in memory (zero disk
#' extraction, native `.mtx`, `.mtx.gz`, and nested `.zip` support).
#'
#' @param path Path to a matrix directory (containing `matrix.mtx(.gz)`,
#'   `features.tsv(.gz)` or `genes.tsv(.gz)`, `barcodes.tsv(.gz)`) or a `.zip`
#'   archive wrapping those files.
#' @param gene_column Integer: `2L` (default) uses gene symbols (column 2 of
#'   `features.tsv`), `1L` uses feature/Ensembl IDs (column 1).
#' @param feature_type Character vector of feature types to retain when column 3
#'   is present (default `"Gene Expression"`; set `NULL` to keep all features).
#' @param unique_features Logical; make row names unique via [make.unique()] if
#'   duplicate gene symbols exist (default `FALSE`, summing duplicate entries
#'   instead of silently dropping counts).
#' @param threads Optional OpenMP thread count.
#' @return A `Matrix::dgCMatrix` with gene rownames and barcode colnames.
#' @export
fastsc_read_10x <- function(path,
                            gene_column = 2L,
                            feature_type = "Gene Expression",
                            unique_features = FALSE,
                            threads = NULL) {
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    stop("Path not found: ", path)
  }
  gene_align <- if (identical(as.integer(gene_column), 1L)) "ensg" else "symbol"
  res <- fastsc_read_10x_batch(
    paths              = path,
    sample_ids         = "sample1",
    gene_align         = gene_align,
    join               = "union",
    feature_type       = feature_type,
    prepend_sample     = FALSE,
    unique_features    = unique_features,
    strip_ensg_version = FALSE,
    return_seurat      = FALSE,
    threads            = threads
  )
  res$counts
}

#' Parallel Multi-Sample 10X/SeekGene Batch Reader with Automatic ENSG Gene Alignment
#'
#' Reads dozens to hundreds of 10X Genomics, STARsolo, or SeekGene `.zip` /
#' directory count matrices concurrently using OpenMP + in-memory `zlib`
#' decompression (zero temporary files), automatically aligns cross-reference
#' renamed genes via Ensembl IDs (e.g., rescuing `STING1` <-> `TMEM173` across
#' GRCh38-2024-A and GRCh38-2020-A), computes per-cell QC metrics (`nCount_RNA`,
#' `nFeature_RNA`, `percent_mt`, `percent_rb`, `percent_hb`) in the same pass,
#' and assembles a unified `dgCMatrix` (or 32-bit-safe chunked list) without
#' slow `cbind()` copies.
#'
#' @param paths Character vector of sample matrix directories and/or `.zip`
#'   archives (can be freely mixed in one batch).
#' @param sample_ids Optional character vector of sample identifiers (same length
#'   as `paths`). Defaults to `names(paths)` or basenames.
#' @param gene_align Cross-reference alignment strategy:
#'   * `"auto"` (default): Ensembl ID-first alignment with automatic symbol
#'     fallback (rescues renamed symbols across GRCh38 reference releases even
#'     without an external mapping table).
#'   * `"ensg"`: Strictly align by version-stripped Ensembl ID (`col 1`),
#'     returning Ensembl IDs as rownames.
#'   * `"symbol"`: Classic symbol-only alignment (`col 2`).
#' @param join `"union"` (default, zero-fill missing genes) or `"intersect"`
#'   (keep genes present in every sample).
#' @param gene_map Optional mapping `data.frame` (or TSV/CSV file path) with an
#'   Ensembl ID column (`ensg_id` / `ensg` / col 1) and target symbol column
#'   (`target_symbol` / `sym_2020A` / col 2) to enforce canonical symbols.
#' @param target_genes Optional character vector of canonical gene names to align
#'   all samples directly onto (overrides `join`).
#' @param feature_type Character vector of allowed column-3 feature types
#'   (default `"Gene Expression"`; `NULL` keeps all rows).
#' @param canonical_sample Integer index or sample ID whose `ENSG -> Symbol`
#'   naming takes precedence in `"auto"` mode when no `gene_map` is supplied.
#'   Defaults to the majority naming convention across samples.
#' @param prepend_sample Logical; prefix cell barcodes with `paste0(sample_id, sep, barcode)`
#'   (default `TRUE` when `length(paths) > 1`, `FALSE` for single sample).
#' @param sep Delimiter between `sample_id` and barcode (default `"_"`).
#' @param unique_features Logical; if `TRUE`, disambiguate duplicate symbols with
#'   `make.unique()` instead of summing counts mapped to the same canonical gene.
#' @param min_genes Optional inline cell filter: minimum detected genes (default `0L`).
#' @param min_counts Optional inline cell filter: minimum total UMI (default `0`).
#' @param max_pct_mt Optional inline cell filter: maximum mitochondrial percentage
#'   (default `100`, disabled).
#' @param mt_pattern Regex identifying mitochondrial genes (default `"^MT-|^mt-"`).
#' @param rb_pattern Regex identifying ribosomal genes (default `"^RP[SL]|^Rp[sl]"`).
#' @param hb_pattern Regex identifying hemoglobin genes (default `"^HB[^(P)]|^Hb[^(p)]"`).
#' @param max_nnz_per_chunk Maximum non-zeros per output `dgCMatrix` chunk
#'   (default `2e9`, safely below R's 32-bit `2^31 - 1` sparse index limit).
#' @param return_seurat Logical; if `TRUE` and `SeuratObject` is installed, wraps
#'   the assembled matrix and QC metadata directly into a `Seurat` object.
#' @param strip_ensg_version Logical. Remove trailing numeric versions from
#'   Ensembl gene IDs before alignment. Dotted gene symbols are left intact.
#' @param threads Optional OpenMP thread count (defaults to `fastsc_threads("latency")`).
#' @param progress Logical or `NULL` controlling live console progress output.
#' @param allow_small_chunk Logical; if `TRUE`, allows `max_nnz_per_chunk` values
#'   below `1e6` (useful for testing column-boundary chunking; defaults to
#'   `getOption("fastsc.allow_small_chunk", FALSE)`).
#' @return A list containing:
#'   * `counts`: A unified `dgCMatrix` (or list of `dgCMatrix` chunks if total
#'     non-zeros exceed `max_nnz_per_chunk`), or `seurat` when `return_seurat = TRUE`.
#'   * `meta`: Per-cell `data.frame` (`sample_id`, `nCount_RNA`, `nFeature_RNA`,
#'     `percent_mt`, `percent_rb`, `percent_hb`).
#'   * `sample_summary`: Per-sample raw vs kept cell counts.
#'   * `gene_alignment`: Audit list reporting canonical genes, ENSG-rescued
#'     renamed pairs, and per-sample mapped gene counts.
#'   * `timings`: Wall-clock breakdown (`headers_sec`, `align_sec`, `read_sec`, `total_sec`).
#' @export
fastsc_read_10x_batch <- function(paths,
                                  sample_ids = NULL,
                                  gene_align = c("auto", "ensg", "symbol"),
                                  join = c("union", "intersect"),
                                  gene_map = NULL,
                                  target_genes = NULL,
                                  feature_type = "Gene Expression",
                                  canonical_sample = NULL,
                                  prepend_sample = (length(paths) > 1L),
                                  sep = "_",
                                  unique_features = FALSE,
                                  min_genes = 0L,
                                  min_counts = 0,
                                  max_pct_mt = 100,
                                  mt_pattern = "^MT-|^mt-",
                                  rb_pattern = "^RP[SL]|^Rp[sl]",
                                  hb_pattern = "^HB[^(P)]|^Hb[^(p)]",
                                  max_nnz_per_chunk = 2000000000,
                                  strip_ensg_version = TRUE,
                                  return_seurat = FALSE,
                                  threads = NULL,
                                  progress = NULL,
                                  allow_small_chunk = getOption("fastsc.allow_small_chunk", FALSE)) {
  gene_align <- match.arg(gene_align)
  join <- match.arg(join)
  t_all <- proc.time()[3]

  if (!is.character(paths) || length(paths) < 1L) {
    stop("paths must be a non-empty character vector of directories or .zip archives.")
  }
  M <- length(paths)
  if (is.null(sample_ids)) {
    if (!is.null(names(paths)) && all(nzchar(names(paths)))) {
      sample_ids <- names(paths)
    } else {
      sample_ids <- make.unique(sub("\\.zip$", "", basename(paths), ignore.case = TRUE), sep = "_")
    }
  }
  sample_ids <- as.character(sample_ids)
  if (length(sample_ids) != M) stop("sample_ids must have the same length as paths.")
  if (anyNA(sample_ids) || any(!nzchar(sample_ids))) {
    stop("sample_ids cannot contain NA or empty strings.")
  }
  if (anyDuplicated(sample_ids)) {
    dups <- unique(sample_ids[duplicated(sample_ids)])
    stop("Duplicate sample_ids detected: ", paste(dups, collapse = ", "))
  }

  paths_exp <- path.expand(paths)
  missing_p <- !file.exists(paths_exp)
  if (any(missing_p)) {
    stop("Path(s) not found: ", paste(paths[missing_p], collapse = ", "))
  }
  is_zip <- !dir.exists(paths_exp) & grepl("\\.zip$", paths_exp, ignore.case = TRUE)

  th <- fastsc_threads(threads, track = "latency")

  # 1. Parallel ultra-fast header scan (features + barcodes only)
  t0 <- proc.time()[3]
  hdrs <- fast_read_10x_headers_cpp(paths_exp, is_zip, n_threads = th)
  t_hdr <- proc.time()[3] - t0

  # 2. Cross-reference ENSG-first / Symbol-fallback gene alignment
  t0 <- proc.time()[3]
  # Only strip trailing .N version from true Ensembl IDs (NEVER clobber dotted gene symbols like AL627309.1!)
  strip_ensg <- function(x) {
    if (!isTRUE(strip_ensg_version)) return(x)
    is_e <- grepl("^ENS[A-Z]*G[0-9]+\\.[0-9]+$", x)
    if (any(is_e)) x[is_e] <- sub("\\.[0-9]+$", "", x[is_e])
    x
  }
  is_ensg_id <- function(x) {
    grepl("^ENS[A-Z]*G[0-9]+", x)
  }

  # Optional user-supplied gene_map (data.frame or TSV/CSV file)
  ext_ensg2sym <- NULL
  if (!is.null(gene_map)) {
    gm_df <- if (is.character(gene_map) && length(gene_map) == 1L) {
      if (!file.exists(gene_map)) stop("gene_map file not found: ", gene_map)
      if (grepl("\\.csv(\\.gz)?$", gene_map, ignore.case = TRUE)) {
        utils::read.csv(gene_map, stringsAsFactors = FALSE, check.names = FALSE)
      } else {
        df_try <- utils::read.delim(gene_map, stringsAsFactors = FALSE, check.names = FALSE)
        if (ncol(df_try) < 2L) {
          df_csv <- tryCatch(
            utils::read.csv(gene_map, stringsAsFactors = FALSE, check.names = FALSE),
            error = function(e) df_try
          )
          if (ncol(df_csv) >= 2L) df_csv else df_try
        } else {
          df_try
        }
      }
    } else if (is.data.frame(gene_map)) {
      gene_map
    } else {
      stop("gene_map must be a data.frame or path to a TSV/CSV file.")
    }
    if (ncol(gm_df) < 2L) {
      stop("gene_map must have at least 2 columns (Ensembl ID and target symbol).")
    }
    cn <- colnames(gm_df)
    c_ensg <- intersect(c("ensg_id", "ensg", "ensembl_id", "gene_id", "id"), cn)
    c_sym  <- intersect(c("target_symbol", "sym_2020A", "canonical_symbol", "symbol", "gene_symbol"), cn)
    e_col <- if (length(c_ensg) > 0L) gm_df[[c_ensg[1L]]] else gm_df[[1L]]
    s_col <- if (length(c_sym) > 0L) gm_df[[c_sym[1L]]] else gm_df[[2L]]
    valid_m <- !is.na(e_col) & nzchar(e_col) & !is.na(s_col) & nzchar(s_col)
    e_chr <- as.character(e_col[valid_m])
    is_ev <- grepl("^ENS[A-Z]*G[0-9]+\\.[0-9]+$", e_chr)
    if (any(is_ev)) e_chr[is_ev] <- sub("\\.[0-9]+$", "", e_chr[is_ev])
    ext_ensg2sym <- stats::setNames(as.character(s_col[valid_m]), e_chr)
    ext_ensg2sym <- ext_ensg2sym[!duplicated(names(ext_ensg2sym))]
  }

  # Parse each sample's features & apply feature_type filter (row-wise Ensembl detection!)
  s_ensg <- vector("list", M)
  s_sym  <- vector("list", M)
  s_keep <- vector("list", M)
  s_is_ensg <- vector("list", M)
  s_has_ensg <- logical(M)

  for (m in seq_len(M)) {
    h <- hdrs[[m]]
    id_v  <- strip_ensg(h$id)
    sym_v <- h$symbol
    typ_v <- h$type
    keep_ft <- if (is.null(feature_type) || length(feature_type) == 0L) {
      rep(TRUE, length(id_v))
    } else {
      typ_v %in% feature_type
    }
    row_ensg <- is_ensg_id(id_v)
    s_ensg[[m]] <- id_v
    s_sym[[m]]  <- sym_v
    s_keep[[m]] <- keep_ft
    s_is_ensg[[m]] <- row_ensg
    s_has_ensg[m] <- any(row_ensg[keep_ft])
  }

  # Build canonical ENSG -> Symbol dictionary in "auto" mode (row-wise Ensembl rows!)
  ensg2canon <- character(0)
  renamed_log <- data.frame(
    sample_id = character(0), ensg_id = character(0),
    original_symbol = character(0), canonical_symbol = character(0),
    stringsAsFactors = FALSE
  )

  if (identical(gene_align, "auto")) {
    if (!is.null(ext_ensg2sym)) {
      ensg2canon <- ext_ensg2sym
    } else if (any(s_has_ensg)) {
      if (!is.null(canonical_sample)) {
        cs_idx <- if (is.character(canonical_sample)) match(canonical_sample[1L], sample_ids) else as.integer(canonical_sample[1L])
        if (is.na(cs_idx) || cs_idx < 1L || cs_idx > M) stop("Invalid canonical_sample.")
        ord_m <- c(cs_idx, setdiff(which(s_has_ensg), cs_idx))
        for (m in ord_m) {
          kk <- s_keep[[m]] & s_is_ensg[[m]]
          ee <- s_ensg[[m]][kk]
          ss <- s_sym[[m]][kk]
          new_k <- !(ee %in% names(ensg2canon)) & nzchar(ee) & nzchar(ss)
          if (any(new_k)) {
            add_v <- stats::setNames(ss[new_k], ee[new_k])
            add_v <- add_v[!duplicated(names(add_v))]
            ensg2canon <- c(ensg2canon, add_v)
          }
        }
      } else {
        # Majority vote per ENSG across all Ensembl-annotated rows (supports mixed-feature samples!)
        all_e <- unlist(lapply(which(s_has_ensg), function(m) s_ensg[[m]][s_keep[[m]] & s_is_ensg[[m]]]), use.names = FALSE)
        all_s <- unlist(lapply(which(s_has_ensg), function(m) s_sym[[m]][s_keep[[m]] & s_is_ensg[[m]]]), use.names = FALSE)
        ok_p <- nzchar(all_e) & nzchar(all_s)
        all_e <- all_e[ok_p]; all_s <- all_s[ok_p]
        if (length(all_e) > 0L) {
          pair_key <- paste0(all_e, "\t", all_s)
          tb <- table(pair_key)
          ord_tb <- order(as.integer(tb), decreasing = TRUE)
          keys_sorted <- names(tb)[ord_tb]
          sp_mat <- strsplit(keys_sorted, "\t", fixed = TRUE)
          e_ord <- vapply(sp_mat, `[`, character(1L), 1L)
          s_ord <- vapply(sp_mat, `[`, character(1L), 2L)
          keep_first <- !duplicated(e_ord)
          ensg2canon <- stats::setNames(s_ord[keep_first], e_ord[keep_first])
        }
      }
    }
  }

  # Helper: make per-sample duplicate occurrences of identical stable keys distinguishable
  # only when unique_features = TRUE (within-sample exact key repeats)
  .disambiguate_same_sample_keys <- function(kvec) {
    if (!anyDuplicated(kvec)) return(kvec)
    occ <- stats::ave(seq_along(kvec), kvec, FUN = seq_along)
    dup_i <- occ > 1L
    if (any(dup_i)) kvec[dup_i] <- paste0(kvec[dup_i], "##", occ[dup_i])
    kvec
  }

  # Resolve display symbol AND cross-sample stable alignment key per row!
  # When unique_features = TRUE, align strictly by stable primary key FIRST across
  # all samples, then run make.unique() ONCE on the merged global dictionary so
  # identically named distinct Ensembl genes NEVER cross-swap across samples (P0-14)!
  s_disp <- vector("list", M)
  s_key  <- vector("list", M)
  renamed_chunks <- vector("list", M)
  canon_keys <- names(ensg2canon)
  canon_vals <- unname(ensg2canon)

  for (m in seq_len(M)) {
    kk <- s_keep[[m]]
    n_f <- length(kk)
    disp_vec <- rep(NA_character_, n_f)
    key_vec  <- rep(NA_character_, n_f)

    if (any(kk)) {
      ee <- s_ensg[[m]][kk]
      ss <- s_sym[[m]][kk]
      row_e <- s_is_ensg[[m]][kk]

      if (identical(gene_align, "ensg")) {
        disp_vec[kk] <- ee
        key_vec[kk]  <- if (isTRUE(unique_features)) .disambiguate_same_sample_keys(ee) else ee
      } else if (identical(gene_align, "symbol")) {
        disp_vec[kk] <- ss
        if (isTRUE(unique_features)) {
          # Use stable (symbol, distinct_id) primary key when feature IDs distinguish duplicates
          has_dist_id <- nzchar(ee) & (ee != ss)
          raw_k <- ifelse(has_dist_id, paste0("SYM::", ss, "\x1f", ee), paste0("SYM::", ss))
          key_vec[kk] <- .disambiguate_same_sample_keys(raw_k)
        } else {
          key_vec[kk] <- ss
        }
      } else {
        # auto: row-wise ENSG-first -> Symbol fallback
        res_s <- ss
        if (any(row_e) && length(canon_keys) > 0L) {
          midx <- match(ee[row_e], canon_keys)
          hit_sub <- !is.na(midx)
          if (any(hit_sub)) {
            row_e_pos <- which(row_e)
            mapped <- canon_vals[midx[hit_sub]]
            ok_m <- nzchar(mapped)
            hit_pos <- row_e_pos[hit_sub][ok_m]
            res_s[hit_pos] <- mapped[ok_m]
            diff_sub <- which(mapped[ok_m] != ss[hit_pos])
            if (length(diff_sub) > 0L) {
              dp <- hit_pos[diff_sub]
              renamed_chunks[[m]] <- data.frame(
                sample_id        = rep(sample_ids[m], length(dp)),
                ensg_id          = ee[dp],
                original_symbol  = ss[dp],
                canonical_symbol = res_s[dp],
                stringsAsFactors = FALSE
              )
            }
          }
        }
        disp_vec[kk] <- res_s
        if (isTRUE(unique_features)) {
          raw_k <- ifelse(row_e, paste0("ENSG::", ee), paste0("SYM::", res_s))
          key_vec[kk] <- .disambiguate_same_sample_keys(raw_k)
        } else {
          key_vec[kk] <- res_s
        }
      }
    }
    s_disp[[m]] <- disp_vec
    s_key[[m]]  <- key_vec
  }
  non_empty_rn <- Filter(Negate(is.null), renamed_chunks)
  if (length(non_empty_rn) > 0L) {
    renamed_log <- do.call(rbind, non_empty_rn)
    rownames(renamed_log) <- NULL
  }

  # Determine unified target gene universe & 0-based integer row maps (-1 = drop)
  row_map_list <- vector("list", M)
  mapped_counts <- integer(M)

  if (!is.null(target_genes)) {
    univ <- unique(as.character(target_genes))
    if (isTRUE(unique_features)) {
      # Build global key -> unique display name map once, then match against target_genes
      all_k <- unlist(lapply(s_key,  function(x) x[!is.na(x)]), use.names = FALSE)
      all_d <- unlist(lapply(s_disp, function(x) x[!is.na(x)]), use.names = FALSE)
      uk_idx <- !duplicated(all_k)
      g_keys <- all_k[uk_idx]
      g_disp <- make.unique(all_d[uk_idx])
      k2u <- match(g_disp, univ)
      for (m in seq_len(M)) {
        km <- match(s_key[[m]], g_keys)
        idx1 <- ifelse(is.na(km), NA_integer_, k2u[km])
        rm0 <- ifelse(is.na(idx1), -1L, as.integer(idx1 - 1L))
        row_map_list[[m]] <- rm0
        mapped_counts[m] <- length(unique(rm0[rm0 >= 0L]))
      }
    } else {
      for (m in seq_len(M)) {
        idx1 <- match(s_key[[m]], univ)
        rm0 <- ifelse(is.na(idx1), -1L, as.integer(idx1 - 1L))
        row_map_list[[m]] <- rm0
        mapped_counts[m] <- length(unique(rm0[rm0 >= 0L]))
      }
    }
  } else {
    if (identical(join, "intersect")) {
      univ_keys <- unique(s_key[[1L]][!is.na(s_key[[1L]])])
      if (M > 1L) {
        for (m in 2:M) {
          univ_keys <- univ_keys[univ_keys %in% s_key[[m]]]
        }
      }
    } else {
      univ_keys <- unique(unlist(lapply(s_key, function(x) x[!is.na(x)]), use.names = FALSE))
    }
    if (length(univ_keys) == 0L) {
      stop("Zero overlapping/target genes found across samples after alignment!")
    }
    if (isTRUE(unique_features)) {
      all_k <- unlist(lapply(s_key,  function(x) x[!is.na(x)]), use.names = FALSE)
      all_d <- unlist(lapply(s_disp, function(x) x[!is.na(x)]), use.names = FALSE)
      first_pos <- match(univ_keys, all_k)
      # Global single make.unique() across the merged dictionary -> zero cross-sample swaps!
      univ <- make.unique(all_d[first_pos])
    } else {
      univ <- univ_keys
    }
    for (m in seq_len(M)) {
      idx1 <- match(s_key[[m]], univ_keys)
      rm0 <- ifelse(is.na(idx1), -1L, as.integer(idx1 - 1L))
      row_map_list[[m]] <- rm0
      mapped_counts[m] <- length(unique(rm0[rm0 >= 0L]))
    }
  }
  if (length(univ) == 0L) {
    stop("Zero overlapping/target genes found across samples after alignment!")
  }

  # Compute QC feature masks using BOTH unified names AND original gene symbols so
  # gene_align = "ensg" accurately flags MT/RP/HB genes instead of silently zeroing QC (P1-09)!
  mt_mask <- grepl(mt_pattern, univ)
  rb_mask <- grepl(rb_pattern, univ)
  hb_mask <- grepl(hb_pattern, univ)
  if (identical(gene_align, "ensg")) {
    for (m in seq_len(M)) {
      rm0 <- row_map_list[[m]]
      mapped_rows <- which(rm0 >= 0L)
      if (length(mapped_rows) > 0L) {
        g_idx <- rm0[mapped_rows] + 1L
        orig_sym <- s_sym[[m]][mapped_rows]
        mt_hit <- grepl(mt_pattern, orig_sym)
        rb_hit <- grepl(rb_pattern, orig_sym)
        hb_hit <- grepl(hb_pattern, orig_sym)
        if (any(mt_hit)) mt_mask[g_idx[mt_hit]] <- TRUE
        if (any(rb_hit)) rb_mask[g_idx[rb_hit]] <- TRUE
        if (any(hb_hit)) hb_mask[g_idx[hb_hit]] <- TRUE
      }
    }
  }
  t_align <- proc.time()[3] - t0

  # 3. Parallel C++17 matrix decompression, remapping, QC, and zero-copy CSC assembly
  t0 <- proc.time()[3]
  res_cpp <- fast_read_10x_matrices_cpp(
    paths             = paths_exp,
    sample_ids        = sample_ids,
    is_zip            = is_zip,
    row_map_list      = row_map_list,
    n_target_genes    = length(univ),
    prepend_sample    = isTRUE(prepend_sample),
    sep               = sep,
    min_genes         = as.integer(min_genes),
    min_counts        = as.numeric(min_counts),
    max_pct_mt        = as.numeric(max_pct_mt),
    mt_mask           = mt_mask,
    rb_mask           = rb_mask,
    hb_mask           = hb_mask,
    max_nnz_per_chunk = as.numeric(max_nnz_per_chunk),
    n_threads         = th,
    show_progress     = .fastsc_use_progress(progress),
    allow_small_chunk = isTRUE(allow_small_chunk)
  )
  t_read <- proc.time()[3] - t0

  mats <- res_cpp$matrices
  for (k in seq_along(mats)) {
    mats[[k]]@Dimnames[[1L]] <- univ
  }
  counts_out <- if (length(mats) == 1L) mats[[1L]] else mats

  meta_df <- data.frame(
    sample_id    = res_cpp$sample_ids,
    nCount_RNA   = res_cpp$nCount_RNA,
    nFeature_RNA = res_cpp$nFeature_RNA,
    percent_mt   = res_cpp$percent_mt,
    percent_rb   = res_cpp$percent_rb,
    percent_hb   = res_cpp$percent_hb,
    row.names    = res_cpp$cell_ids,
    stringsAsFactors = FALSE
  )

  sample_summary <- data.frame(
    sample_id    = sample_ids,
    is_zip       = is_zip,
    has_ensg     = s_has_ensg,
    mapped_genes = mapped_counts,
    cells_raw    = res_cpp$per_sample_raw,
    cells_kept   = res_cpp$per_sample_keep,
    stringsAsFactors = FALSE
  )

  seurat_obj <- NULL
  if (isTRUE(return_seurat)) {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
      stop("Package 'SeuratObject' is required when return_seurat = TRUE.")
    }
    if (length(mats) == 1L) {
      seurat_obj <- SeuratObject::CreateSeuratObject(
        counts    = counts_out,
        meta.data = meta_df
      )
    } else {
      # Multi-chunk >2.1B nnz atlas: construct Seurat v5 multi-layer Assay5 safely
      names(mats) <- paste0("counts.chunk", seq_along(mats))
      seurat_obj <- SeuratObject::CreateSeuratObject(
        counts    = mats[[1L]],
        meta.data = meta_df[colnames(mats[[1L]]), , drop = FALSE]
      )
      for (k in 2:length(mats)) {
        ck_obj <- SeuratObject::CreateSeuratObject(
          counts    = mats[[k]],
          meta.data = meta_df[colnames(mats[[k]]), , drop = FALSE]
        )
        seurat_obj <- merge(seurat_obj, y = ck_obj)
      }
    }
  }

  out <- list(
    counts         = counts_out,
    meta           = meta_df,
    sample_summary = sample_summary,
    gene_alignment = list(
      strategy        = gene_align,
      join            = join,
      n_genes         = length(univ),
      genes           = univ,
      n_renamed_pairs = nrow(renamed_log),
      renamed_rescued = renamed_log
    ),
    n_chunks       = res_cpp$n_chunks,
    total_nnz      = res_cpp$total_nnz,
    timings        = list(
      headers_sec = t_hdr,
      align_sec   = t_align,
      read_sec    = t_read,
      total_sec   = proc.time()[3] - t_all
    )
  )
  if (isTRUE(return_seurat)) out$seurat <- seurat_obj
  out
}
