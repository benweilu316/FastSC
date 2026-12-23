test_that("P0-10: Atomic RDS saves preserve existing target file on write/compressor failure", {
  skip_if_not_installed("Matrix")
  tmp <- tempfile("fastsc_atomic_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  orig_obj <- list(
    tag = "original_intact_v1",
    vec = as.numeric(seq_len(2000L)),
    ints = seq_len(500L)
  )
  f_keep <- file.path(tmp, "important.rds")
  fast_saveRDS(orig_obj, f_keep, threads = 2L, progress = FALSE)
  expect_identical(base::readRDS(f_keep), orig_obj)

  # 1. Failing FSCR write (mismatched expected_src_fp) must leave existing target untouched
  expect_error(
    FastSC:::fast_save_fscr_cpp(
      obj             = list(tag = "corrupted_overwrite"),
      file            = f_keep,
      level           = 3L,
      n_threads       = 2L,
      meta_src_file   = f_keep,
      expected_src_fp = "0:0:0000000000000000"
    )
  )
  expect_true(file.exists(f_keep))
  expect_identical(base::readRDS(f_keep), orig_obj)

  # 2. Unix pipe writer failure (compressor exits non-zero) must preserve old target & clean temp
  if (identical(.Platform$OS.type, "unix")) {
    false_bin <- unname(Sys.which("false"))
    if (nzchar(false_bin) && file.exists(false_bin)) {
      expect_error(
        FastSC:::fast_write_pipe_rds_cpp(
          obj        = list(tag = "should_never_overwrite"),
          bin_path   = false_bin,
          args       = character(0),
          out_file   = f_keep,
          show_progress = FALSE
        )
      )
      expect_true(file.exists(f_keep))
      expect_identical(base::readRDS(f_keep), orig_obj)
    }
  }

  # 3. Verify zero leftover temp files in directory
  leftover_tmp <- list.files(tmp, all.files = TRUE, pattern = "fastsc_tmp|\\.tmp\\.")
  expect_length(leftover_tmp, 0L)

  # 4. Atomic overwrite on success replaces cleanly and leaves zero temp files
  new_obj <- list(tag = "updated_v2", vec = rep(42.5, 1000L))
  fast_saveRDS(new_obj, f_keep, threads = 2L, progress = FALSE)
  expect_identical(base::readRDS(f_keep), new_obj)
  leftover_tmp2 <- list.files(tmp, all.files = TRUE, pattern = "fastsc_tmp|\\.tmp\\.")
  expect_length(leftover_tmp2, 0L)
})

test_that("P0-05 & P1-05: Same-second same-size mid-file modification invalidates cache & uses 0700/0600 permissions", {
  tmp <- tempfile("fastsc_fp_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  # 65536 doubles = ~512 KiB uncompressed RDS (> 128 KiB head+tail window!)
  v1 <- rep(1.0, 65536L)
  f_rds <- file.path(tmp, "mid_tamper.rds")
  base::saveRDS(v1, f_rds, compress = FALSE)
  old_info <- file.info(f_rds)

  cdir <- file.path(tmp, "priv_cache")
  old_shared <- getOption("fastsc.shared_cache", NULL)
  on.exit(options(fastsc.shared_cache = old_shared), add = TRUE)
  options(fastsc.shared_cache = FALSE)

  bdf <- fastsc_build_cache(f_rds, location = "cache_dir", cache_dir = cdir,
                            threads = 2L, progress = FALSE)
  expect_equal(bdf$status[1L], "built")
  f_cache <- bdf$cache[1L]
  expect_true(FastSC:::fast_fscr_verify_meta_cpp(f_cache, f_rds))
  expect_identical(fast_readRDS(f_rds, threads = 2L, cache = "auto", cache_dir = cdir, progress = FALSE), v1)

  # On Unix, default private cache directory is 0700 and cache file is 0600 (masking special bits)
  if (identical(.Platform$OS.type, "unix")) {
    dmode <- bitwAnd(as.integer(file.info(cdir)$mode), strtoi("777", 8L))
    fmode <- bitwAnd(as.integer(file.info(f_cache)$mode), strtoi("777", 8L))
    expect_equal(dmode, strtoi("700", 8L))
    expect_equal(fmode, strtoi("600", 8L))
  }

  # Modify ONLY the center element (identical file size, identical head 64 KiB, identical tail 64 KiB)
  # and restore exact original mtime to simulate same-second in-place overwrite!
  v2 <- v1
  v2[32768L] <- 999.0
  base::saveRDS(v2, f_rds, compress = FALSE)
  suppressWarnings(Sys.setFileTime(f_rds, old_info$mtime))
  expect_equal(file.info(f_rds)$size, old_info$size)

  # Cache MUST be invalidated and fast_readRDS MUST return updated v2
  expect_false(FastSC:::fast_fscr_verify_meta_cpp(f_cache, f_rds))
  loaded <- fast_readRDS(f_rds, threads = 2L, cache = "auto", cache_dir = cdir, progress = FALSE)
  expect_identical(loaded, v2)
  expect_equal(loaded[32768L], 999.0)
})

test_that("P0-07: User objects containing .__fastsc_fscr2_slab_id__ attribute round-trip losslessly in FSCR v2", {
  tmp <- tempfile("fastsc_tag_collision_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  big_slab <- as.numeric(seq_len(200000L)) # > 1 MiB -> extracted as slab 0
  u_nonempty <- structure(c(1.5, 2.5, 3.5), .__fastsc_fscr2_slab_id__ = 0L)
  u_zero_len <- structure(numeric(0), .__fastsc_fscr2_slab_id__ = 0L)
  u_big_tagged <- structure(as.numeric(seq_len(200000L)) + 10.0, .__fastsc_fscr2_slab_id__ = 0L)

  orig <- list(
    big = big_slab,
    u1  = u_nonempty,
    u2  = u_zero_len,
    u3  = u_big_tagged
  )

  f_fscr <- file.path(tmp, "tag_collision.fscr.rds")
  fast_saveRDS(orig, f_fscr, threads = 2L, format = "fastsc", progress = FALSE)
  loaded <- fast_readRDS(f_fscr, threads = 2L, progress = FALSE)

  expect_identical(loaded, orig)
  expect_identical(length(loaded$u2), 0L)
  expect_identical(attr(loaded$u2, ".__fastsc_fscr2_slab_id__"), 0L)
  expect_identical(loaded$u1, u_nonempty)
  expect_identical(loaded$u3, u_big_tagged)
})

test_that("P0-11 & P0-12: 10X reader rejects truncated/invalid MTX, unsupported MM types, cross-dir/ambiguous/corrupt-CRC ZIPs", {
  skip_if_not_installed("Matrix")
  tmp <- tempfile("fastsc_10x_safety_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  # Self-contained pure-R CRC32 (IEEE 802.3) + STORE ZIP writer for deterministic cross-platform tests
  # Uses strictly 16-bit half-word bitwXor (0..65535) to avoid R's signed 32-bit NA_integer_ (0x80000000)!
  crc32_raw <- function(raw_vec) {
    tbl <- numeric(256L)
    for (i in 0:255) {
      cval <- as.numeric(i)
      for (b in 1:8) {
        if ((cval %% 2) == 1) {
          half <- floor(cval / 2)
          h_hi <- as.integer(floor(half / 65536))
          h_lo <- as.integer(half %% 65536)
          # 0xEDB88320 = 60856 * 65536 + 33568
          cval <- as.numeric(bitwXor(h_hi, 60856L)) * 65536 +
                  as.numeric(bitwXor(h_lo, 33568L))
        } else {
          cval <- floor(cval / 2)
        }
      }
      tbl[i + 1L] <- cval
    }
    u_crc <- 4294967295
    vals <- as.integer(raw_vec)
    for (v in vals) {
      lo8 <- bitwXor(as.integer(u_crc %% 256), v)
      hi24 <- floor(u_crc / 256)
      tval <- tbl[lo8 + 1L]
      h_hi <- as.integer(floor(hi24 / 65536)); h_lo <- as.integer(hi24 %% 65536)
      t_hi <- as.integer(floor(tval / 65536)); t_lo <- as.integer(tval %% 65536)
      u_crc <- as.numeric(bitwXor(h_hi, t_hi)) * 65536 +
               as.numeric(bitwXor(h_lo, t_lo))
    }
    4294967295 - u_crc
  }

  make_crc_zip <- function(zip_path, entries, corrupt_crc_name = NULL) {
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
      crc <- crc32_raw(dat)
      if (!is.null(corrupt_crc_name) && identical(nm, corrupt_crc_name)) {
        crc <- (crc + 12345) %% 4294967296
        if (crc == 0) crc <- 1
      }
      lh <- c(as.raw(c(0x50, 0x4b, 0x03, 0x04)), u16(20), u16(0), u16(0), u16(0), u16(0),
              u32(crc), u32(sz), u32(sz), u16(length(nb)), u16(0), nb, dat)
      cd <- c(as.raw(c(0x50, 0x4b, 0x01, 0x02)), u16(20), u16(20), u16(0), u16(0), u16(0), u16(0),
              u32(crc), u32(sz), u32(sz), u16(length(nb)), u16(0), u16(0), u16(0), u16(0),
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

  write_basic_dir <- function(d, mtx_lines) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    writeLines(c("ENSG00000000001\tG1\tGene Expression",
                 "ENSG00000000002\tG2\tGene Expression"),
               file.path(d, "features.tsv"))
    writeLines(c("C1-1", "C2-1"), file.path(d, "barcodes.tsv"))
    writeLines(mtx_lines, file.path(d, "matrix.mtx"))
  }

  # 1. Truncated MTX (declares 3 nnz, only 2 present) -> MUST error
  d_trunc <- file.path(tmp, "mtx_trunc")
  write_basic_dir(d_trunc, c(
    "%%MatrixMarket matrix coordinate integer general",
    "2 2 3",
    "1 1 5",
    "2 2 7"
  ))
  expect_error(fastsc_read_10x(d_trunc, threads = 1L), "mismatch|triplet")

  # 2. Trailing garbage in numeric token -> MUST error
  d_garb <- file.path(tmp, "mtx_garbage")
  write_basic_dir(d_garb, c(
    "%%MatrixMarket matrix coordinate integer general",
    "2 2 2",
    "1 1 5abc",
    "2 2 7"
  ))
  expect_error(fastsc_read_10x(d_garb, threads = 1L), "Corrupt|triplet")

  # 3. Unsupported MatrixMarket types: symmetric & pattern -> MUST error
  d_sym <- file.path(tmp, "mtx_sym")
  write_basic_dir(d_sym, c(
    "%%MatrixMarket matrix coordinate integer symmetric",
    "2 2 1",
    "1 1 5"
  ))
  expect_error(fastsc_read_10x(d_sym, threads = 1L), "symmetry|general")

  d_pat <- file.path(tmp, "mtx_pat")
  write_basic_dir(d_pat, c(
    "%%MatrixMarket matrix coordinate pattern general",
    "2 2 1",
    "1 1"
  ))
  expect_error(fastsc_read_10x(d_pat, threads = 1L), "pattern|field")

  # 4. Valid MTX with explicit zero triplet still matches declared raw triplet count
  d_ez <- file.path(tmp, "mtx_explicit_zero")
  write_basic_dir(d_ez, c(
    "%%MatrixMarket matrix coordinate integer general",
    "2 2 3",
    "1 1 5",
    "1 2 0",
    "2 2 7"
  ))
  m_ez <- fastsc_read_10x(d_ez, threads = 1L)
  expect_equal(as.matrix(m_ez), matrix(c(5, 0, 0, 7), nrow = 2L), ignore_attr = TRUE)

  # 5. Multi-directory ZIP safety tests
  ft_raw  <- charToRaw("ENSG00000000001\tG1\tGene Expression\nENSG00000000002\tG2\tGene Expression\n")
  bc_raw  <- charToRaw("C1-1\nC2-1\n")
  mtx_raw <- charToRaw("%%MatrixMarket matrix coordinate integer general\n2 2 2\n1 1 4\n2 2 9\n")
  mtx_raw2 <- charToRaw("%%MatrixMarket matrix coordinate integer general\n2 2 2\n1 1 11\n2 2 22\n")

  # 5a. Cross-directory split (features+barcodes in dirA, matrix in dirB) -> MUST error!
  z_split <- file.path(tmp, "split_dirs.zip")
  make_crc_zip(z_split, list(
    "dirA/features.tsv" = ft_raw,
    "dirA/barcodes.tsv" = bc_raw,
    "dirB/matrix.mtx"   = mtx_raw
  ))
  expect_error(fastsc_read_10x(z_split, threads = 1L), "complete 10X triplet")

  # 5b. Ambiguous multi-sample ZIP (two complete directories, neither filtered) -> MUST error!
  z_ambig <- file.path(tmp, "ambiguous_dirs.zip")
  make_crc_zip(z_ambig, list(
    "sampleA/features.tsv" = ft_raw,
    "sampleA/barcodes.tsv" = bc_raw,
    "sampleA/matrix.mtx"   = mtx_raw,
    "sampleB/features.tsv" = ft_raw,
    "sampleB/barcodes.tsv" = bc_raw,
    "sampleB/matrix.mtx"   = mtx_raw2
  ))
  expect_error(fastsc_read_10x(z_ambig, threads = 1L), "Ambiguous")

  # 5c. raw + filtered bundle -> deterministically picks filtered directory!
  z_filt <- file.path(tmp, "raw_and_filtered.zip")
  make_crc_zip(z_filt, list(
    "raw_feature_bc_matrix/features.tsv"      = ft_raw,
    "raw_feature_bc_matrix/barcodes.tsv"      = bc_raw,
    "raw_feature_bc_matrix/matrix.mtx"        = mtx_raw,
    "filtered_feature_bc_matrix/features.tsv" = ft_raw,
    "filtered_feature_bc_matrix/barcodes.tsv" = bc_raw,
    "filtered_feature_bc_matrix/matrix.mtx"   = mtx_raw2
  ))
  m_filt <- fastsc_read_10x(z_filt, threads = 1L)
  expect_equal(as.matrix(m_filt), matrix(c(11, 0, 0, 22), nrow = 2L), ignore_attr = TRUE)

  # 5d. Corrupt ZIP CRC32 -> MUST error!
  z_badcrc <- file.path(tmp, "bad_crc.zip")
  make_crc_zip(z_badcrc, list(
    "filtered_feature_bc_matrix/features.tsv" = ft_raw,
    "filtered_feature_bc_matrix/barcodes.tsv" = bc_raw,
    "filtered_feature_bc_matrix/matrix.mtx"   = mtx_raw
  ), corrupt_crc_name = "filtered_feature_bc_matrix/matrix.mtx")
  expect_error(fastsc_read_10x(z_badcrc, threads = 1L), "CRC32")
})

test_that("P0-13, P0-14, P1-09 & P1-10: ENSG QC masks, global unique_features alignment, CSV gene_map, duplicate sample_ids & single-sample column chunking", {
  skip_if_not_installed("Matrix")
  tmp <- tempfile("fastsc_10x_align_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  write_10x_plain <- function(d, mat, ensg, sym, bcs) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    s <- Matrix::summary(methods::as(mat, "dgCMatrix"))
    mtx_lines <- c(
      "%%MatrixMarket matrix coordinate integer general",
      sprintf("%d %d %d", nrow(mat), ncol(mat), nrow(s)),
      sprintf("%d %d %d", s$i, s$j, as.integer(s$x))
    )
    ft_lines <- sprintf("%s\t%s\tGene Expression", ensg, sym)
    writeLines(mtx_lines, file.path(d, "matrix.mtx"))
    writeLines(ft_lines,  file.path(d, "features.tsv"))
    writeLines(bcs,       file.path(d, "barcodes.tsv"))
  }

  # 1. P1-09: gene_align = "ensg" must still compute non-zero MT/RB/HB QC from original symbols!
  d_qc <- file.path(tmp, "ensg_qc")
  mat_qc <- Matrix::Matrix(matrix(c(
    50, 5,   # ENSG00000198888 / MT-ND1  -> 50% vs 5%
     0, 20,  # ENSG00000142937 / RPS8    -> 0% vs 20%
     0, 10,  # ENSG00000244734 / HBB     -> 0% vs 10%
    50, 65   # ENSG00000075624 / ACTB
  ), nrow = 4L, ncol = 2L, byrow = TRUE), sparse = TRUE)
  write_10x_plain(
    d_qc, mat_qc,
    ensg = c("ENSG00000198888.1", "ENSG00000142937.1", "ENSG00000244734.1", "ENSG00000075624.1"),
    sym  = c("MT-ND1", "RPS8", "HBB", "ACTB"),
    bcs  = c("CELL_HI_MT-1", "CELL_OK-1")
  )
  res_ensg <- fastsc_read_10x_batch(
    paths = d_qc, sample_ids = "QC1", gene_align = "ensg",
    max_pct_mt = 20, prepend_sample = FALSE, threads = 2L
  )
  expect_true(all(grepl("^ENSG", rownames(res_ensg$counts))))
  expect_equal(ncol(res_ensg$counts), 1L)
  expect_equal(colnames(res_ensg$counts), "CELL_OK-1")
  expect_equal(res_ensg$meta$percent_mt[1L], 5.0, tolerance = 1e-10)
  expect_equal(res_ensg$meta$percent_rb[1L], 20.0, tolerance = 1e-10)
  expect_equal(res_ensg$meta$percent_hb[1L], 10.0, tolerance = 1e-10)

  # 2. P0-14: unique_features = TRUE with reversed duplicate symbols across samples MUST NOT cross-swap!
  d_u1 <- file.path(tmp, "uniq_s1")
  d_u2 <- file.path(tmp, "uniq_s2")
  m_u1 <- Matrix::Matrix(matrix(c(
     10,  20, # ENSG00000000001 -> ABC
    100, 200  # ENSG00000000002 -> ABC
  ), nrow = 2L, ncol = 2L, byrow = TRUE), sparse = TRUE)
  m_u2 <- Matrix::Matrix(matrix(c(
    300, 400, # ENSG00000000002 -> ABC (REVERSED row order!)
     30,  40  # ENSG00000000001 -> ABC
  ), nrow = 2L, ncol = 2L, byrow = TRUE), sparse = TRUE)
  write_10x_plain(d_u1, m_u1, c("ENSG00000000001", "ENSG00000000002"), c("ABC", "ABC"), c("A1-1", "A2-1"))
  write_10x_plain(d_u2, m_u2, c("ENSG00000000002", "ENSG00000000001"), c("ABC", "ABC"), c("B1-1", "B2-1"))

  res_u <- fastsc_read_10x_batch(
    paths = c(d_u1, d_u2), sample_ids = c("S1", "S2"),
    gene_align = "auto", unique_features = TRUE, threads = 2L
  )
  expect_equal(rownames(res_u$counts), c("ABC", "ABC.1"))
  expect_equal(as.numeric(res_u$counts["ABC",   ]), c(10, 20, 30, 40))
  expect_equal(as.numeric(res_u$counts["ABC.1", ]), c(100, 200, 300, 400))

  # 3. P1-10: CSV gene_map support & duplicate sample_ids validation
  csv_map <- file.path(tmp, "gene_map.csv")
  writeLines(c("ensg_id,target_symbol",
               "ENSG00000000001,CANON_G1",
               "ENSG00000000002,CANON_G2"), csv_map)
  res_csv <- fastsc_read_10x_batch(
    paths = c(d_u1, d_u2), sample_ids = c("S1", "S2"),
    gene_align = "auto", gene_map = csv_map, threads = 2L
  )
  expect_setequal(rownames(res_csv$counts), c("CANON_G1", "CANON_G2"))
  expect_equal(as.numeric(res_csv$counts["CANON_G1", ]), c(10, 20, 30, 40))
  expect_equal(as.numeric(res_csv$counts["CANON_G2", ]), c(100, 200, 300, 400))

  expect_error(
    fastsc_read_10x_batch(paths = c(d_u1, d_u2), sample_ids = c("DUP", "DUP"), threads = 1L),
    "Duplicate sample_ids"
  )

  # 4. P0-13: Single-sample column-boundary chunking produces multiple valid dgCMatrix chunks
  d_big <- file.path(tmp, "single_sample_chunk")
  set.seed(331)
  n_g <- 10L; n_c <- 12L
  mat_raw <- matrix(0L, nrow = n_g, ncol = n_c)
  for (j in seq_len(n_c)) {
    rows_j <- ((j - 1L + 0:4) %% n_g) + 1L
    mat_raw[rows_j, j] <- seq_len(5L) + j
  }
  # 12 columns * 5 nnz/col = 60 total nnz
  write_10x_plain(
    d_big, Matrix::Matrix(mat_raw, sparse = TRUE),
    ensg = sprintf("ENSG%011d", seq_len(n_g)),
    sym  = paste0("Gene", seq_len(n_g)),
    bcs  = sprintf("CELL_%02d-1", seq_len(n_c))
  )

  res_full <- fastsc_read_10x_batch(
    paths = d_big, sample_ids = "BIG1", prepend_sample = FALSE, threads = 2L
  )
  res_ck <- fastsc_read_10x_batch(
    paths = d_big, sample_ids = "BIG1", prepend_sample = FALSE,
    max_nnz_per_chunk = 16, allow_small_chunk = TRUE, threads = 2L
  )
  expect_gte(res_ck$n_chunks, 4L)
  expect_true(is.list(res_ck$counts))
  expect_equal(length(res_ck$counts), res_ck$n_chunks)
  for (ck in res_ck$counts) {
    expect_true(methods::validObject(ck))
    expect_true(all(diff(ck@p) >= 0L))
    expect_equal(ck@p[1L], 0L)
    expect_equal(ck@p[length(ck@p)], length(ck@x))
    expect_lte(length(ck@x), 16L)
  }
  merged <- do.call(cbind, res_ck$counts)
  expect_identical(merged, res_full$counts)
})

test_that("P0-31, P0-32 & P1-29: fastsc_starsolo exposes shm_tag/quotes paths & /dev/shm leases prevent premature clobber", {
  # 1. Cross-platform dry_run check for shm_tag & paths containing spaces
  dr <- fastsc_starsolo(
    sample_id = "S_SPACE",
    r1 = "/tmp/my data/r1.fq.gz",
    r2 = "/tmp/my data/r2.fq.gz",
    genome_dir = "/tmp/my ref/star_index",
    whitelist = "/tmp/my ref/wl.txt",
    out_dir = "/tmp/my out/run1",
    shm_tag = "hg38_v2",
    dry_run = TRUE
  )
  expect_true(grepl("--shm-tag", dr$command, fixed = TRUE))
  expect_true(grepl("hg38_v2", dr$command, fixed = TRUE))
  expect_true(grepl("my ref/star_index", dr$command, fixed = TRUE))

  expect_error(
    fastsc_starsolo(
      sample_id = "S1", r1 = "r1.fq.gz", r2 = "r2.fq.gz",
      genome_dir = "/tmp/ref", whitelist = "/tmp/wl.txt",
      out_dir = "/tmp/out", shm_tag = "../escape", dry_run = TRUE
    ),
    "Invalid shm_tag"
  )

  # 2. Linux live lease-lock test for fastsc_shm_stage.sh (uses tiny temp dir & unique tag)
  if (identical(Sys.info()[["sysname"]], "Linux") && dir.exists("/dev/shm") &&
      identical(unname(file.access("/dev/shm", 2L)), 0L)) {
    script <- system.file("scripts", "fastsc_shm_stage.sh", package = "FastSC")
    skip_if_not(nzchar(script) && file.exists(script))
    tmp <- tempfile("fastsc_shm_lease_")
    src1 <- file.path(tmp, "ref1")
    src2 <- file.path(tmp, "ref2")
    dir.create(src1, recursive = TRUE)
    dir.create(src2, recursive = TRUE)
    writeLines("genome_v1", file.path(src1, "genomeParameters.txt"))
    writeLines("genome_v2", file.path(src2, "genomeParameters.txt"))
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

    tag <- paste0("test_lease_", Sys.getpid())
    dst_expected <- file.path("/dev/shm", paste0("fastsc_", tag))
    on.exit(unlink(dst_expected, recursive = TRUE), add = TRUE)

    # Stage with PID1 = current R process, and PID2 = live background sleep (or 1 = init/PID1 always alive on Linux!)
    # Use PID 1 only if /proc/1 exists, otherwise skip second-PID subcheck
    p_self <- as.character(Sys.getpid())
    out1 <- suppressWarnings(system2("bash", args = shQuote(c(script, "stage", src1, tag, "0", p_self)), stdout = TRUE))
    if (length(out1) >= 1L && identical(out1[length(out1)], dst_expected)) {
      # Acquire a second lease with a guaranteed-live PID (/proc/1)
      if (dir.exists("/proc/1")) {
        out2 <- suppressWarnings(system2("bash", args = shQuote(c(script, "stage", src1, tag, "0", "1")), stdout = TRUE))
        expect_identical(out2[length(out2)], dst_expected)

        # Attempting to stage a DIFFERENT source under same tag while active lease exists MUST NOT clobber
        out_diff <- suppressWarnings(system2("bash", args = shQuote(c(script, "stage", src2, tag, "0", p_self)), stdout = TRUE, stderr = FALSE))
        expect_identical(normalizePath(out_diff[length(out_diff)]), normalizePath(src2))
        expect_true(dir.exists(dst_expected))

        # Releasing self lease must retain stage because PID 1 lease is still active
        rc_r1 <- system2("bash", args = shQuote(c(script, "release", tag, p_self)))
        expect_equal(as.integer(rc_r1), 0L)
        expect_true(dir.exists(dst_expected))

        # Releasing second lease now drops live lease count to 0 -> deletes staged directory
        rc_r2 <- system2("bash", args = shQuote(c(script, "release", tag, "1")))
        expect_equal(as.integer(rc_r2), 0L)
        expect_false(dir.exists(dst_expected))
      } else {
        rc_r <- system2("bash", args = shQuote(c(script, "release", tag, p_self)))
        expect_equal(as.integer(rc_r), 0L)
        expect_false(dir.exists(dst_expected))
      }
    }
  }
})
