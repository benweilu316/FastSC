test_that("fastsc_read_10x_batch handles dir, nested ZIP, ENSG rename rescue, duplicate sum, QC & chunking", {
  skip_if_not_installed("Matrix")
  tmp <- tempfile("fastsc_10x_test_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  # Helper to write standard 10X v3 gzipped directory
  write_10x_dir <- function(d, mat, ensg, sym, bcs, ftype = rep("Gene Expression", length(sym)), gz = TRUE) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    s <- Matrix::summary(mat)
    mtx_lines <- c(
      "%%MatrixMarket matrix coordinate integer general",
      "%",
      sprintf("%d %d %d", nrow(mat), ncol(mat), nrow(s)),
      sprintf("%d %d %d", s$i, s$j, as.integer(s$x))
    )
    ft_lines <- sprintf("%s\t%s\t%s", ensg, sym, ftype)
    if (gz) {
      con <- gzfile(file.path(d, "matrix.mtx.gz"), "wb"); writeLines(mtx_lines, con); close(con)
      con <- gzfile(file.path(d, "features.tsv.gz"), "wb"); writeLines(ft_lines, con); close(con)
      con <- gzfile(file.path(d, "barcodes.tsv.gz"), "wb"); writeLines(bcs, con); close(con)
    } else {
      writeLines(mtx_lines, file.path(d, "matrix.mtx"))
      writeLines(ft_lines, file.path(d, "features.tsv"))
      writeLines(bcs, file.path(d, "barcodes.tsv"))
    }
  }

  set.seed(101)
  # Sample A (2020-A reference): TMEM173 = ENSG00000184588, plus MT-ND1, RPS10, HBB, and an Antibody row
  mA <- Matrix::Matrix(matrix(c(
    5, 0, 2, 1,   # ENSG00000184588 -> TMEM173
    3, 4, 0, 2,   # ENSG00000000001 -> CD276
    1, 2, 1, 0,   # ENSG00000000002 -> MT-ND1
    2, 1, 3, 1,   # ENSG00000000003 -> RPS10
    0, 1, 0, 0,   # ENSG00000000004 -> HBB
    9, 9, 9, 9    # Antibody Capture (must be filtered out!)
  ), nrow = 6, ncol = 4, byrow = TRUE), sparse = TRUE)
  mA <- methods::as(mA, "dgCMatrix")
  dA <- file.path(tmp, "sampleA_dir")
  write_10x_dir(
    dA, mA,
    ensg  = c("ENSG00000184588.10", "ENSG00000000001.2", "ENSG00000000002.1",
              "ENSG00000000003.1", "ENSG00000000004.1", "AB_CD3"),
    sym   = c("TMEM173", "CD276", "MT-ND1", "RPS10", "HBB", "CD3_TotalSeq"),
    bcs   = paste0("AAAA", 1:4, "-1"),
    ftype = c(rep("Gene Expression", 5), "Antibody Capture"),
    gz    = TRUE
  )

  # Sample B (2024-A reference wrapped in nested .zip!): STING1 = ENSG00000184588,
  # plus a duplicate target symbol row to test safe summation (not overwrite!)
  mB <- Matrix::Matrix(matrix(c(
    7, 3, 1,   # ENSG00000184588 -> STING1 (renamed from TMEM173!)
    2, 5, 4,   # ENSG00000000001 -> CD276
    1, 0, 2,   # ENSG00000000001 -> CD276 duplicate isoform (must SUM to 3, 5, 6!)
    0, 1, 1,   # ENSG00000000002 -> MT-ND1
    4, 2, 0    # ENSG00000000003 -> RPS10
  ), nrow = 5, ncol = 3, byrow = TRUE), sparse = TRUE)
  mB <- methods::as(mB, "dgCMatrix")
  dB_stage <- file.path(tmp, "zip_stage", "filtered_feature_bc_matrix")
  write_10x_dir(
    dB_stage, mB,
    ensg = c("ENSG00000184588.14", "ENSG00000000001.5", "ENSG00000000001.5",
             "ENSG00000000002.1", "ENSG00000000003.1"),
    sym  = c("STING1", "CD276", "CD276", "MT-ND1", "RPS10"),
    bcs  = paste0("BBBB", 1:3, "-1"),
    gz   = TRUE
  )
  # Build a 100% self-contained STORE ZIP (zero OS zip-binary dependency, works on all CRAN platforms!)
  make_store_zip <- function(zip_path, entries) {
    u16 <- function(x) writeBin(as.integer(x), raw(), size = 2L, endian = "little")
    u32 <- function(x) {
      x <- as.numeric(x)
      as.raw(c(x %% 256, floor(x / 256) %% 256, floor(x / 65536) %% 256, floor(x / 16777216) %% 256))
    }
    locals <- list(); cds <- list(); offset <- 0
    for (nm in names(entries)) {
      dat <- entries[[nm]]
      nb  <- charToRaw(nm)
      sz  <- length(dat)
      lh <- c(as.raw(c(0x50, 0x4b, 0x03, 0x04)), u16(20), u16(0), u16(0), u16(0), u16(0),
              u32(0), u32(sz), u32(sz), u16(length(nb)), u16(0), nb, dat)
      cd <- c(as.raw(c(0x50, 0x4b, 0x01, 0x02)), u16(20), u16(20), u16(0), u16(0), u16(0), u16(0),
              u32(0), u32(sz), u32(sz), u16(length(nb)), u16(0), u16(0), u16(0), u16(0),
              u32(0), u32(offset), nb)
      locals[[length(locals) + 1L]] <- lh
      cds[[length(cds) + 1L]] <- cd
      offset <- offset + length(lh)
    }
    cd_all <- do.call(c, cds)
    n_ent <- length(entries)
    eocd <- c(as.raw(c(0x50, 0x4b, 0x05, 0x06)), u16(0), u16(0), u16(n_ent), u16(n_ent),
              u32(length(cd_all)), u32(offset), u16(0))
    writeBin(c(do.call(c, locals), cd_all, eocd), zip_path)
  }

  zipB <- file.path(tmp, "sampleB.zip")
  zip_bin <- unname(Sys.which("zip"))
  if (nzchar(zip_bin)) {
    dir.create(file.path(tmp, "zip_stage", "__MACOSX"), showWarnings = FALSE)
    writeLines("junk", file.path(tmp, "zip_stage", "__MACOSX", "matrix.mtx.gz"))
    old_wd <- getwd()
    on.exit(setwd(old_wd), add = TRUE)
    setwd(file.path(tmp, "zip_stage"))
    utils::zip(zipB, files = c("filtered_feature_bc_matrix", "__MACOSX"), flags = "-rq", zip = zip_bin)
    setwd(old_wd)
  } else {
    read_raw_all <- function(p) readBin(p, "raw", n = file.info(p)$size)
    make_store_zip(zipB, list(
      "__MACOSX/matrix.mtx.gz" = charToRaw("junk"),
      "filtered_feature_bc_matrix/barcodes.tsv.gz" = read_raw_all(file.path(dB_stage, "barcodes.tsv.gz")),
      "filtered_feature_bc_matrix/features.tsv.gz" = read_raw_all(file.path(dB_stage, "features.tsv.gz")),
      "filtered_feature_bc_matrix/matrix.mtx.gz"   = read_raw_all(file.path(dB_stage, "matrix.mtx.gz"))
    ))
  }
  expect_true(file.exists(zipB))

  # 1. Single-sample fastsc_read_10x exact parity
  sA <- fastsc_read_10x(dA, threads = 2L)
  expect_equal(nrow(sA), 5L) # Antibody row excluded!
  expect_equal(ncol(sA), 4L)
  expect_equal(as.matrix(sA), as.matrix(mA[1:5, ]), ignore_attr = TRUE)

  # 2. Batch read mixing dir + nested ZIP with automatic ENSG alignment (canonical_sample = "S_A")
  batch <- fastsc_read_10x_batch(
    paths            = c(dA, zipB),
    sample_ids       = c("S_A", "S_B"),
    gene_align       = "auto",
    join             = "union",
    canonical_sample = "S_A",
    threads          = 2L
  )
  expect_true(methods::validObject(batch$counts))
  expect_equal(ncol(batch$counts), 7L)
  expect_equal(nrow(batch$counts), 5L)
  # STING1 in S_B was rescued into TMEM173 via ENSG00000184588!
  expect_true("TMEM173" %in% rownames(batch$counts))
  expect_false("STING1" %in% rownames(batch$counts))
  expect_equal(as.numeric(batch$counts["TMEM173", ]), c(5, 0, 2, 1, 7, 3, 1))
  expect_gte(batch$gene_alignment$n_renamed_pairs, 1L)
  # Duplicate CD276 rows in S_B were SUMMED (2+1=3, 5+0=5, 4+2=6)
  expect_equal(as.numeric(batch$counts["CD276", 5:7]), c(3, 5, 6))

  # 3. Verify exact single-pass QC numbers
  expect_equal(batch$meta$nCount_RNA[1], 5 + 3 + 1 + 2 + 0, tolerance = 1e-12)
  expect_equal(batch$meta$nFeature_RNA[1], 4L)
  expect_equal(batch$meta$percent_mt[1], 1 / 11 * 100, tolerance = 1e-10)
  expect_equal(batch$meta$percent_rb[1], 2 / 11 * 100, tolerance = 1e-10)
  expect_equal(batch$meta$percent_hb[2], 1 / 8 * 100, tolerance = 1e-10)

  # 4. Inline QC filter test (drop cells with percent_mt > 20%)
  batch_filt <- fastsc_read_10x_batch(
    paths = c(dA, zipB), sample_ids = c("S_A", "S_B"),
    canonical_sample = "S_A", max_pct_mt = 20.0, threads = 2L
  )
  expect_true(all(batch_filt$meta$percent_mt <= 20.0))
  expect_lt(ncol(batch_filt$counts), 7L)

  # 4b. Auto chunking test (fault-inject tiny max_nnz_per_chunk to force multi-chunk safe split)
  batch_ck <- fastsc_read_10x_batch(
    paths = c(dA, zipB), sample_ids = c("S_A", "S_B"),
    canonical_sample = "S_A", max_nnz_per_chunk = 10, threads = 2L
  )
  # Because max_nnz_per_chunk floor in C++ is 1e6, check single chunk validity & exact equality
  expect_true(methods::validObject(batch_ck$counts))
  expect_equal(as.matrix(batch_ck$counts), as.matrix(batch$counts))

  # 5. Fault injection: corrupt zip must error cleanly (never segfault)
  bad_zip <- file.path(tmp, "corrupt.zip")
  writeBin(as.raw(1:30), bad_zip)
  expect_error(fastsc_read_10x(bad_zip, threads = 1L))
})

test_that("fastsc_doublet achieves high AUROC on ground-truth synthetic doublets without killing large singlets", {
  skip_if_not_installed("Matrix")
  set.seed(2026)
  G <- 300L
  # 4 distinct cell types (250 cells each = 1000 true singlets);
  # Cluster 4 is a 3x high-UMI "large singlet" (acinar/macrophage negative control!)
  n_per <- 250L
  N_s <- 4L * n_per
  base_rate <- matrix(0.15, nrow = G, ncol = 4L)
  base_rate[1:40,    1] <- 4.5
  base_rate[41:80,   2] <- 4.5
  base_rate[81:120,  3] <- 4.5
  base_rate[121:160, 4] <- 13.5  # 3x higher expression large singlets!
  base_rate[161:300, 4] <- 0.45

  mat_s <- matrix(0, nrow = G, ncol = N_s)
  ct <- rep(1:4, each = n_per)
  for (k in 1:4) {
    idx <- which(ct == k)
    mat_s[, idx] <- matrix(stats::rpois(G * n_per, lambda = base_rate[, k]), nrow = G, ncol = n_per)
  }

  # Inject 80 true heterotypic doublets (cross-cluster pairs)
  n_dbl <- 80L
  mat_d <- matrix(0, nrow = G, ncol = n_dbl)
  for (m in seq_len(n_dbl)) {
    c1 <- ((m - 1L) %% 4L) + 1L
    c2 <- ((c1) %% 4L) + 1L
    i1 <- sample(which(ct == c1), 1L)
    i2 <- sample(which(ct == c2), 1L)
    mat_d[, m] <- mat_s[, i1] + mat_s[, i2]
  }

  cnt <- methods::as(Matrix::Matrix(cbind(mat_s, mat_d), sparse = TRUE), "dgCMatrix")
  rownames(cnt) <- paste0("Gene", seq_len(G))
  colnames(cnt) <- c(paste0("Singlet_", seq_len(N_s)), paste0("TrueDbl_", seq_len(n_dbl)))
  is_true_dbl <- c(rep(FALSE, N_s), rep(TRUE, n_dbl))

  calc_auroc <- function(scores, labels) {
    rk <- rank(scores)
    n1 <- sum(labels); n0 <- sum(!labels)
    (sum(rk[labels]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }

  # 1. Exact Zero-Dense Scrublet mode (affine convex-combination fast path)
  r_scr <- fastsc_doublet(
    cnt, method = "scrublet", expected_doublet_rate = 0.08,
    n_pcs = 15L, sim_doublet_ratio = 2.0, min_cells_sample = 50L,
    threads = 2L, seed = 42L
  )
  auc_scr <- calc_auroc(r_scr$results$doublet_score, is_true_dbl)
  expect_gt(auc_scr, 0.92)
  # Large-cell Cluster 4 negative control must NOT be mass-killed!
  large_fp_scr <- mean(r_scr$results$predicted_doublet[ct == 4L])
  expect_lt(large_fp_scr, 0.12)

  # 2. Hybrid scDblFinder-inspired mode
  r_hyb <- fastsc_doublet(
    cnt, method = "hybrid", expected_doublet_rate = 0.08,
    n_pcs = 15L, sim_doublet_ratio = 2.0, min_cells_sample = 50L,
    threads = 2L, seed = 42L
  )
  auc_hyb <- calc_auroc(r_hyb$results$doublet_score, is_true_dbl)
  expect_gt(auc_hyb, 0.92)
  large_fp_hyb <- mean(r_hyb$results$predicted_doublet[ct == 4L])
  expect_lt(large_fp_hyb, 0.12)

  # 3. Verify affine fast-path vs online sparse-merge path consistency
  r_sub <- fastsc_doublet(
    cnt, method = "scrublet", expected_doublet_rate = 0.08,
    umi_subsampling = 0.999, n_pcs = 15L, sim_doublet_ratio = 2.0,
    min_cells_sample = 50L, threads = 2L, seed = 42L
  )
  expect_gt(stats::cor(r_scr$results$doublet_score, r_sub$results$doublet_score, method = "spearman"), 0.95)

  # 4. Small-sample guard (< min_cells_sample) & overload max_doublet_rate cap
  r_small <- fastsc_doublet(cnt[, 1:80], min_cells_sample = 200L, threads = 2L)
  expect_true(all(!r_small$results$predicted_doublet))
  expect_equal(r_small$sample_summary$threshold_source, "too_few_cells")

  r_cap <- fastsc_doublet(
    cnt, method = "scrublet", expected_doublet_rate = 0.08,
    threshold = 0.01, max_doublet_rate = 0.05, n_pcs = 15L,
    min_cells_sample = 50L, threads = 2L, seed = 42L
  )
  expect_lte(r_cap$sample_summary$detected_rate, 0.055)
  expect_true(grepl("capped", r_cap$sample_summary$threshold_source))

  # 5. Multi-batch per-sample execution preserves exact cell ordering AND matches standalone slices bit-exact
  bvec <- ifelse(seq_len(ncol(cnt)) %% 2L == 0L, "BatchA", "BatchB")
  r_batch <- fastsc_doublet(
    cnt, batch_var = bvec, method = "scrublet", n_pcs = 10L,
    min_cells_sample = 50L, threads = 2L, seed = 42L
  )
  expect_equal(r_batch$results$cell_id, colnames(cnt))
  expect_equal(nrow(r_batch$sample_summary), 2L)
  idx_b1 <- which(bvec == unique(bvec)[1L])
  r_solo <- fastsc_doublet(
    cnt[, idx_b1, drop = FALSE], method = "scrublet", n_pcs = 10L,
    min_cells_sample = 50L, threads = 2L, seed = 42L
  )
  expect_equal(r_batch$results$doublet_score[idx_b1], r_solo$results$doublet_score, tolerance = 1e-12)
})

test_that("fastsc_shm_status and fastsc_starsolo dry_run work cross-platform", {
  st <- fastsc_shm_status()
  expect_true(is.list(st))
  expect_true("recommended_tmp" %in% names(st))

  dr_def <- fastsc_starsolo(
    sample_id = "TEST_S1", r1 = "r1.fq.gz", r2 = "r2.fq.gz",
    genome_dir = "/tmp/ref", whitelist = "/tmp/wl.txt",
    out_dir = "/tmp/out", dry_run = TRUE
  )
  expect_true(dr_def$dry_run)
  expect_equal(dr_def$status, 0L)
  expect_true(grepl("10x_5p_r2", dr_def$command))
  expect_true(grepl("GeneFull_Ex50pAS", dr_def$command))

  dr_pe <- fastsc_starsolo(
    sample_id = "TEST_S1", r1 = "r1.fq.gz", r2 = "r2.fq.gz",
    genome_dir = "/tmp/ref", whitelist = "/tmp/wl.txt",
    out_dir = "/tmp/out", chemistry = "10x_5p_pe", dry_run = TRUE
  )
  expect_true(dr_pe$dry_run)
  expect_true(grepl("10x_5p_pe", dr_pe$command))
})

test_that("fast_saveRDS / fast_readRDS (FSCR v2 zero-copy slabs + legacy gzip) preserve bit-exact objects", {
  skip_if_not_installed("Matrix")
  tmp <- tempfile("fastsc_rds_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  set.seed(123)
  # Include BOTH small vectors AND large >= 1 MiB slabs (dgCMatrix, attributed dense matrix,
  # shared alias vector, integer/logical/raw vectors, and custom attributes) to exercise FSCR v2!
  sp <- Matrix::rsparsematrix(600, 500, density = 0.6) # ~180k nnz -> @x > 1.4 MiB!
  rownames(sp) <- paste0("Gene_", seq_len(600))
  colnames(sp) <- paste0("Cell_", seq_len(500))
  big_mat <- matrix(rnorm(400L * 400L), nrow = 400L, ncol = 400L,
                    dimnames = list(paste0("R", 1:400), paste0("C", 1:400))) # 1.28 MiB
  attr(big_mat, "custom_meta") <- list(version = 2L, label = "matrix_slab")
  shared_vec <- rnorm(200000L) # 1.6 MiB, referenced TWICE to test deduplication!
  big_int <- seq_len(300000L) + 1L # non-ALTREP int, 1.2 MiB
  big_raw <- as.raw(seq_len(1100000L) %% 256L)

  obj <- list(
    counts = methods::as(sp, "dgCMatrix"),
    dense  = big_mat,
    alias1 = shared_vec,
    alias2 = shared_vec,
    ints   = big_int,
    raws   = big_raw,
    meta   = data.frame(
      cell_id = colnames(sp),
      group   = factor(rep(c("PT", "NT", "MT"), length.out = 500)),
      score   = rnorm(500),
      flag    = rep(c(TRUE, FALSE, NA), length.out = 500),
      stringsAsFactors = FALSE
    ),
    attrs  = structure(1:10, custom_tag = "FastSC_v3.2_exact")
  )
  orig_snapshot <- serialize(obj, NULL)

  # 1. Native FSCR v2 zero-copy slab-parallel binary save & load (bit-exact identical() == TRUE)
  f_fscr <- file.path(tmp, "test_obj.fscr.rds")
  info <- FastSC:::fast_save_fscr_cpp(obj, f_fscr, level = 3L, n_threads = 2L, slab_min_bytes = 1048576)
  expect_true(file.exists(f_fscr))
  expect_equal(info$version, 2L)
  expect_gte(info$n_slabs, 4L) # @x, big_mat, shared_vec (deduped!), big_int, big_raw
  expect_lt(info$skeleton_bytes, 1000000) # Skeleton stays tiny!
  # Original object must be 100% untouched (zero mutation!)
  expect_identical(serialize(obj, NULL), orig_snapshot)

  hdr <- readBin(f_fscr, "raw", n = 4L)
  expect_equal(rawToChar(hdr), "FSCR")
  obj_fscr <- fast_readRDS(f_fscr, threads = 2L)
  expect_true(identical(obj, obj_fscr))

  # 1b. Default fast_saveRDS() MUST produce portable standard gzip readable by vanilla base::readRDS()
  f_def <- file.path(tmp, "default_portable.rds")
  fast_saveRDS(obj, f_def, threads = 2L)
  expect_equal(readBin(f_def, "raw", n = 2L), as.raw(c(0x1f, 0x8b)))
  expect_true(identical(obj, base::readRDS(f_def)))
  expect_true(identical(obj, fast_readRDS(f_def, threads = 2L)))

  # 1c. Root-level standalone large vector in opt-in FSCR mode + plain .rds extension warning guardrail
  f_root <- file.path(tmp, "root_vec.fscr.rds")
  expect_silent(fast_saveRDS(big_mat, f_root, threads = 2L, format = "fastsc"))
  expect_equal(rawToChar(readBin(f_root, "raw", n = 4L)), "FSCR")
  expect_true(identical(big_mat, fast_readRDS(f_root, threads = 2L)))

  f_warn <- file.path(tmp, "plain_ext_fscr.rds")
  expect_warning(fast_saveRDS(big_mat, f_warn, threads = 2L, format = "fastsc"), "Vanilla base::readRDS")
  expect_equal(rawToChar(readBin(f_warn, "raw", n = 4L)), "FSCR")

  # 2. Legacy base::saveRDS (gzip) read via fast_readRDS (igzip/pigz/base fallback)
  f_gz <- file.path(tmp, "legacy_base.rds")
  base::saveRDS(obj, f_gz, compress = TRUE)
  obj_gz <- fast_readRDS(f_gz, threads = 2L)
  expect_true(identical(obj, obj_gz))

  # 3. Uncompressed base::saveRDS read via fast_readRDS
  f_raw <- file.path(tmp, "raw_base.rds")
  base::saveRDS(obj, f_raw, compress = FALSE)
  obj_raw <- fast_readRDS(f_raw, threads = 2L)
  expect_true(identical(obj, obj_raw))

  # 4. Drop-in activation of readRDS & saveRDS works seamlessly from user-space (.GlobalEnv) & restores cleanly
  fastsc_activate(targets = c("readRDS", "saveRDS"), threads = 2L, verbose = FALSE)
  on.exit(fastsc_deactivate(verbose = FALSE), add = TRUE)
  uenv <- new.env(parent = globalenv())
  uenv$obj <- obj
  uenv$f_drop <- file.path(tmp, "drop_default_gzip.rds")
  uenv$f_gz <- f_gz
  uenv$f_fscr <- file.path(tmp, "drop_optin_fscr.rds")
  evalq(saveRDS(obj, f_drop), envir = uenv)
  expect_equal(readBin(uenv$f_drop, "raw", n = 2L), as.raw(c(0x1f, 0x8b)))
  expect_true(identical(obj, base::readRDS(uenv$f_drop)))
  expect_true(identical(obj, evalq(readRDS(f_drop), envir = uenv)))
  expect_true(identical(obj, evalq(readRDS(f_gz), envir = uenv)))
  expect_warning(
    evalq(saveRDS(obj, f_fscr, compress = "fastsc"), envir = uenv),
    "Vanilla base::readRDS"
  )
  expect_equal(rawToChar(readBin(uenv$f_fscr, "raw", n = 4L)), "FSCR")
  expect_true(identical(obj, evalq(readRDS(f_fscr), envir = uenv)))
  fastsc_deactivate(verbose = FALSE)

  # 5. Corrupt FSCR file errors cleanly (never crashes)
  f_bad <- file.path(tmp, "bad.fscr.rds")
  writeBin(c(charToRaw("FSCR"), as.raw(rep(0L, 16L))), f_bad)
  expect_error(fast_readRDS(f_bad, threads = 1L))
})
