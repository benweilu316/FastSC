test_that("Exact UCell, AddModuleScore, Pseudobulk, Sparse Cor (Pearson/Spearman) & zstd I/O work accurately", {
  skip_if_not_installed("Matrix")
  set.seed(404)
  G <- 150L; N <- 240L
  cnt <- Matrix::Matrix(matrix(stats::rpois(G * N, lambda = 1.2), nrow = G, ncol = N), sparse = TRUE)
  cnt[1:15, 1:120] <- stats::rpois(15L * 120L, lambda = 12.0)
  cnt <- methods::as(cnt, "dgCMatrix")
  rownames(cnt) <- paste0("Gene", seq_len(G))
  colnames(cnt) <- paste0("Cell", seq_len(N))
  layers <- list(cnt[, 1:100], cnt[, 101:240])

  # 1. Exact UCell manual check (including negative genes)
  sigs <- list(PosOnly = paste0("Gene", 1:10), Signed = c(paste0("Gene", 1:10), paste0("Gene", 50:54, "-")))
  uc <- fastsc_score_genes(layers, features = sigs, method = "ucell", max_rank = 60L, threads = 2L)
  expect_equal(dim(uc), c(N, 2L))
  # Cell 1 manual UCell verification for PosOnly
  v <- as.numeric(cnt[, 1])
  rk <- rep(61.0, G)
  nz <- which(v > 0)
  r_nz <- rank(-v[nz], ties.method = "average")
  r_nz[r_nz > 60] <- 61.0
  rk[nz] <- r_nz
  r_sig <- rk[1:10]
  u_ref <- 1.0 - (sum(r_sig) - 10 * 11 / 2) / (10 * 60)
  expect_equal(unname(uc[1, "PosOnly"]), u_ref, tolerance = 1e-10)
  expect_gt(mean(uc[1:120, "PosOnly"]), mean(uc[121:240, "PosOnly"]) + 0.2)

  # 2. AddModuleScore
  ms <- fastsc_score_genes(layers, features = list(M1 = paste0("Gene", 1:10)),
                           method = "seurat", nbin = 10L, ctrl = 5L, threads = 2L, seed = 42L)
  expect_gt(mean(ms[1:120, 1]), mean(ms[121:240, 1]))

  # 3. Exact Pseudobulk count sum error == 0
  grps <- rep(paste0("S", 1:6), each = 40L)
  pb <- fastsc_pseudobulk(layers, group_vec = grps, threads = 2L)
  expect_equal(as.numeric(pb$counts[, "S1"]), as.numeric(Matrix::rowSums(cnt[, 1:40])), tolerance = 1e-12)
  expect_equal(unname(pb$n_cells["S1"]), 40L)

  # 4. Exact Sparse Pearson & Tie-Corrected Spearman vs base R cor()
  target_y <- stats::rnorm(N)
  cp <- fastsc_gene_cor(layers, target = target_y, method = "pearson", min.cells.gene = 1L, threads = 2L)
  cs <- fastsc_gene_cor(layers, target = target_y, method = "spearman", min.cells.gene = 1L, threads = 2L)
  u <- Matrix::colSums(cnt)
  ln_dense <- log1p(t(t(as.matrix(cnt)) * (1e4 / u)))
  for (gn in paste0("Gene", c(1L, 25L, 80L, 140L))) {
    expect_equal(cp[gn, "cor"], stats::cor(ln_dense[gn, ], target_y, method = "pearson"), tolerance = 1e-10)
    expect_equal(cs[gn, "cor"], stats::cor(ln_dense[gn, ], target_y, method = "spearman"), tolerance = 1e-10)
  }

  # 5. fast_saveRDS / fast_readRDS round-trip
  tf <- tempfile(fileext = ".rds")
  on.exit(unlink(tf), add = TRUE)
  fast_saveRDS(pb, tf, threads = 2L)
  pb_back <- fast_readRDS(tf, threads = 2L)
  expect_equal(pb_back$counts, pb$counts)

  # 6. Red-team regression: small-G AddModuleScore with bin size < ctrl stays centered (~0)
  set.seed(505)
  cnt_sm <- Matrix::Matrix(matrix(stats::rpois(50L * 30L, 2.0), 50L, 30L), sparse = TRUE)
  cnt_sm <- methods::as(cnt_sm, "dgCMatrix")
  rownames(cnt_sm) <- paste0("SG", 1:50); colnames(cnt_sm) <- paste0("SC", 1:30)
  ms_sm <- fastsc_score_genes(cnt_sm, features = list(R1 = paste0("SG", 1:10)),
                              method = "seurat", nbin = 24L, ctrl = 100L, threads = 2L)
  expect_lt(abs(mean(ms_sm[, 1])), 0.3)

  # 7. Red-team regression: UCell missing genes treated as rank maxRank+1 (matching official UCell)
  uc_miss <- fastsc_score_genes(layers, features = list(M = c(paste0("Gene", 1:8), "NONEXISTENT_1", "NONEXISTENT_2")),
                                method = "ucell", max_rank = 60L, threads = 2L)
  r_m <- c(rk[1:8], 61.0, 61.0)
  u_miss_ref <- 1.0 - (sum(r_m) - 10 * 11 / 2) / (10 * 60)
  expect_equal(unname(uc_miss[1, 1]), u_miss_ref, tolerance = 1e-10)
})

test_that("v3.3.0 Verified .fscr Sidecar Cache, Portability Guardrails & Live Progress Bars work cleanly", {
  skip_if_not_installed("Matrix")
  set.seed(707)
  tmp_dir <- tempfile("fastsc_v330_cache_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  # Include >1 MiB zero-attribute dgCMatrix slots + edge values (NA/NaN/Inf/-Inf/NA_integer_)
  # to thoroughly exercise 48-core Direct-XDR multi-member gzip AND concurrent FSCR v2 overlap!
  sp_i <- as.integer(rep(0:99, length.out = 300000L))
  sp_x <- as.numeric(stats::rnorm(300000L))
  sp_x[c(1L, 2L, 3L, 4L)] <- c(NA_real_, NaN, Inf, -Inf)
  sp_mat <- methods::new("dgCMatrix",
    i = sp_i,
    p = as.integer(seq(0L, 300000L, by = 100L)),
    x = sp_x,
    Dim = c(100L, 3000L),
    Dimnames = list(paste0("G", 1:100), paste0("C", 1:3000))
  )
  int_big <- seq_len(300000L)
  int_big[10L] <- NA_integer_
  big_obj <- list(
    sp   = sp_mat,
    mat  = matrix(stats::rnorm(250000L), nrow = 500L, ncol = 500L),
    vec  = int_big,
    rawb = as.raw(rep(0:255, length.out = 1200000L)),
    meta = data.frame(id = paste0("C", 1:20), grp = factor(rep(c("PT", "NT"), 10)),
                      val = seq_len(20), stringsAsFactors = FALSE)
  )
  rds_file <- file.path(tmp_dir, "portable_v330.rds")

  # 1. Default fast_saveRDS stays 100% portable multi-member gzip (1f 8b) and opens in base::readRDS()
  fast_saveRDS(big_obj, rds_file, threads = 4L, sidecar_cache = TRUE, progress = FALSE)
  con <- file(rds_file, "rb"); hdr <- readBin(con, "raw", 2L); close(con)
  expect_identical(hdr, as.raw(c(0x1f, 0x8b)))
  base_back <- base::readRDS(rds_file)
  expect_identical(base_back, big_obj)
  expect_true(is.na(base_back$sp@x[1L]) && !is.nan(base_back$sp@x[1L]))
  expect_true(is.nan(base_back$sp@x[2L]))
  expect_identical(base_back$sp@x[3L], Inf)
  expect_identical(base_back$sp@x[4L], -Inf)
  expect_true(is.na(base_back$vec[10L]))

  # 2. Sidecar <file>.fscr was created with verified FSCM0001 footer & hits fast_readRDS(cache="auto")
  fscr_sib <- paste0(rds_file, ".fscr")
  expect_true(file.exists(fscr_sib))
  expect_true(FastSC:::fast_fscr_verify_meta_cpp(fscr_sib, rds_file))
  loaded_hit <- fast_readRDS(rds_file, threads = 2L, cache = "auto", progress = FALSE)
  expect_identical(loaded_hit, big_obj)

  # 3. Direct streaming gzip read (cache = "never") matches identically
  loaded_direct <- fast_readRDS(rds_file, threads = 2L, cache = "never", progress = FALSE)
  expect_identical(loaded_direct, big_obj)

  # 4. Tampering/overwriting source .rds invalidates sidecar immediately -> ZERO stale reads!
  Sys.sleep(1.1)
  big_obj_v2 <- big_obj
  big_obj_v2$vec[1L] <- -999999L
  base::saveRDS(big_obj_v2, rds_file, compress = "gzip")
  expect_false(FastSC:::fast_fscr_verify_meta_cpp(fscr_sib, rds_file))
  loaded_v2 <- fast_readRDS(rds_file, threads = 2L, cache = "auto", progress = FALSE)
  expect_identical(loaded_v2$vec[1L], -999999L)

  # 5. Corrupt/truncated sidecar never breaks fast_readRDS -> safe fallback to source .rds
  writeBin(as.raw(c(0x46, 0x53, 0x43, 0x52, 0x00, 0x00)), fscr_sib)
  expect_false(FastSC:::fast_fscr_verify_meta_cpp(fscr_sib, rds_file))
  expect_identical(fast_readRDS(rds_file, threads = 2L, cache = "auto", progress = FALSE), big_obj_v2)

  # 6. fastsc_build_cache() into custom user cache_dir works & hits cleanly
  unlink(fscr_sib)
  cdir <- file.path(tmp_dir, "user_cache")
  build_df <- fastsc_build_cache(rds_file, location = "cache_dir", cache_dir = cdir,
                                 threads = 2L, progress = FALSE)
  expect_equal(build_df$status[1L], "built")
  expect_true(file.exists(build_df$cache[1L]))
  expect_true(FastSC:::fast_fscr_verify_meta_cpp(build_df$cache[1L], rds_file))
  expect_identical(
    fast_readRDS(rds_file, threads = 2L, cache = "auto", cache_dir = cdir, progress = FALSE),
    big_obj_v2
  )

  # 7. Second call to fastsc_build_cache() detects up_to_date
  build_df2 <- fastsc_build_cache(rds_file, location = "cache_dir", cache_dir = cdir,
                                  threads = 2L, progress = FALSE)
  expect_equal(build_df2$status[1L], "up_to_date")

  # 8. Progress bar toggle & execution with progress = TRUE runs cleanly across all engines
  old_opt <- getOption("fastsc.progress", NULL)
  on.exit(options(fastsc.progress = old_opt), add = TRUE)
  expect_true(fastsc_set_progress(TRUE))
  expect_true(isTRUE(getOption("fastsc.progress")))
  expect_identical(
    fast_readRDS(rds_file, threads = 2L, cache = "auto", cache_dir = cdir, progress = TRUE),
    big_obj_v2
  )
  # Also test cache = "build" auto-creation into custom cache_dir
  unlink(build_df$cache[1L])
  loaded_autobuild <- fast_readRDS(rds_file, threads = 2L, cache = "build",
                                   cache_dir = cdir, cache_min_bytes = 1024, progress = TRUE)
  expect_identical(loaded_autobuild, big_obj_v2)
  expect_true(file.exists(build_df$cache[1L]))
  expect_true(FastSC:::fast_fscr_verify_meta_cpp(build_df$cache[1L], rds_file))
  expect_false(fastsc_set_progress(FALSE))
})
