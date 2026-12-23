test_that("P0-23/P0-25/P0-26: Plan D double Wilcoxon fixes float tie collapse, empty-block FC & BH FDR order", {
  skip_if_not_installed("Matrix")

  # 1. P0-23: 924/18481 vs 923/18461 float tie-collapsing counterexample
  #    True double CP10K: A = 499.972945187 > B = 499.972915877 (perfect separation!)
  #    Old float rank keys collapsed both to 499.972930908 -> AUC = 0.5, p = 1.0!
  nA <- 10L; nB <- 10L
  N <- nA + nB
  mat_tie <- matrix(0, nrow = 2L, ncol = N)
  mat_tie[1L, 1:nA]        <- 924
  mat_tie[2L, 1:nA]        <- 18481 - 924
  mat_tie[1L, (nA + 1):N]  <- 923
  mat_tie[2L, (nA + 1):N]  <- 18461 - 923
  sp_tie <- methods::as(Matrix::Matrix(mat_tie, sparse = TRUE), "dgCMatrix")
  rownames(sp_tie) <- c("TargetGene", "BgGene")
  colnames(sp_tie) <- paste0("C", seq_len(N))
  grp_ab <- rep(c("A", "B"), c(nA, nB))

  mk2 <- fastsc_find_markers(sp_tie, ident.1 = "A", ident.2 = "B",
                             group_vec = grp_ab, logfc.threshold = 0, min.pct = 0,
                             min.cells.gene = 0L, threads = 2L)
  expect_equal(mk2["TargetGene", "auc"], 1.0, tolerance = 1e-12)
  expect_lt(mk2["TargetGene", "p_val"], 1e-4)

  mka <- fastsc_find_all_markers(sp_tie, group_vec = grp_ab, only.pos = FALSE,
                                 min.pct = 0, logfc.threshold = 0, min.cells.gene = 0L,
                                 extra_cols = TRUE, threads = 2L)
  row_a <- mka[mka$cluster == "A" & mka$gene == "TargetGene", , drop = FALSE]
  expect_equal(nrow(row_a), 1L)
  expect_equal(row_a$auc, 1.0, tolerance = 1e-12)
  expect_lt(row_a$p_val, 1e-4)

  # 2. P0-25: All-zero gene avg_log2FC must NOT depend on whether its 1024-gene block is empty!
  #    Block 0 (genes 1..1024): completely all-zero block
  #    Block 1 (genes 1025..2048): gene 1025 is expressed, gene 1026 is all-zero
  G_blk <- 2048L
  n1 <- 10L; n2 <- 20L; Nb <- n1 + n2
  sp_blk <- Matrix::sparseMatrix(
    i = rep(1025L, Nb),
    j = seq_len(Nb),
    x = c(rep(5, n1), rep(1, n2)),
    dims = c(G_blk, Nb),
    dimnames = list(paste0("G", seq_len(G_blk)), paste0("Cell", seq_len(Nb)))
  )
  sp_blk <- methods::as(sp_blk, "dgCMatrix")
  grp_blk <- rep(c("G1", "G2"), c(n1, n2))
  expected_zero_lfc <- log2(((0 + 1) / n1) / ((0 + 1) / n2)) # log2(2) = 1.0

  mk_blk <- fastsc_find_markers(sp_blk, ident.1 = "G1", ident.2 = "G2",
                                group_vec = grp_blk, logfc.threshold = 0, min.pct = 0,
                                min.cells.gene = 0L, fc_mode = "seurat_v5", threads = 2L)
  expect_equal(mk_blk["G1", "avg_log2FC"], expected_zero_lfc, tolerance = 1e-12)
  expect_equal(mk_blk["G1026", "avg_log2FC"], expected_zero_lfc, tolerance = 1e-12)
  expect_equal(mk_blk["G1", "avg_log2FC"], mk_blk["G1026", "avg_log2FC"], tolerance = 1e-12)

  mka_blk <- fastsc_find_all_markers(sp_blk, group_vec = grp_blk, only.pos = FALSE,
                                     min.pct = 0, logfc.threshold = 0, min.cells.gene = 0L,
                                     fc_mode = "seurat_v5", extra_cols = TRUE, threads = 2L)
  lfc_g1 <- mka_blk[mka_blk$cluster == "G1" & mka_blk$gene == "G1", "avg_log2FC"]
  lfc_g1026 <- mka_blk[mka_blk$cluster == "G1" & mka_blk$gene == "G1026", "avg_log2FC"]
  expect_equal(lfc_g1, expected_zero_lfc, tolerance = 1e-12)
  expect_equal(lfc_g1026, expected_zero_lfc, tolerance = 1e-12)

  # 3. P0-26: FindAllMarkers(extra_cols=TRUE) BH fdr invariant to logfc.threshold / only.pos
  set.seed(331)
  G3 <- 60L; N3 <- 360L
  grp3 <- rep(c("C1", "C2", "C3"), each = 120L)
  lam3 <- matrix(0.8, nrow = G3, ncol = N3)
  lam3[1:6,   grp3 == "C1"] <- 7.0
  lam3[7:12,  grp3 == "C2"] <- 6.0
  lam3[13:18, grp3 == "C3"] <- 5.0
  sp3 <- methods::as(Matrix::Matrix(matrix(stats::rpois(G3 * N3, as.numeric(lam3)), G3, N3), sparse = TRUE), "dgCMatrix")
  rownames(sp3) <- paste0("Gene", seq_len(G3))
  colnames(sp3) <- paste0("Cell", seq_len(N3))

  mka_all <- fastsc_find_all_markers(sp3, group_vec = grp3, only.pos = FALSE,
                                     min.pct = 0, logfc.threshold = 0, min.cells.gene = 1L,
                                     extra_cols = TRUE, threads = 2L)
  mka_filt <- fastsc_find_all_markers(sp3, group_vec = grp3, only.pos = TRUE,
                                      min.pct = 0.2, logfc.threshold = 0.5, min.cells.gene = 1L,
                                      extra_cols = TRUE, threads = 2L)
  expect_gt(nrow(mka_filt), 0L)
  key_all  <- paste(mka_all$cluster, mka_all$gene, sep = "::")
  key_filt <- paste(mka_filt$cluster, mka_filt$gene, sep = "::")
  mt <- match(key_filt, key_all)
  expect_false(anyNA(mt))
  expect_equal(mka_filt$fdr, mka_all$fdr[mt], tolerance = 1e-12)

  # 4. P0-02 & P0-04: Named group_vec strict cell alignment & negative/NaN rejection
  grp_shuf <- stats::setNames(grp3, colnames(sp3))[rev(colnames(sp3))]
  mk_orig <- fastsc_find_markers(sp3, ident.1 = "C1", ident.2 = "C2",
                                 group_vec = grp3, logfc.threshold = 0, min.pct = 0, threads = 2L)
  mk_shuf <- fastsc_find_markers(sp3, ident.1 = "C1", ident.2 = "C2",
                                 group_vec = grp_shuf, logfc.threshold = 0, min.pct = 0, threads = 2L)
  expect_equal(mk_shuf[rownames(mk_orig), "p_val"], mk_orig$p_val, tolerance = 1e-12)

  grp_bad <- stats::setNames(grp3, c("WRONG_CELL", colnames(sp3)[-1L]))
  expect_error(
    fastsc_find_markers(sp3, ident.1 = "C1", ident.2 = "C2", group_vec = grp_bad, threads = 2L),
    "could not be matched"
  )
  expect_error(
    fastsc_find_all_markers(sp3, group_vec = grp_bad, threads = 2L),
    "could not be matched"
  )

  sp_neg <- sp_tie
  sp_neg@x[1L] <- -1.0
  expect_error(
    fastsc_find_markers(sp_neg, ident.1 = "A", ident.2 = "B", group_vec = grp_ab, threads = 2L),
    "negative"
  )
})

test_that("Plan D Spearman & P0-30 Pearson fix float self-cor, 1e16+2 offset flip, NA handling & radix sort", {
  skip_if_not_installed("Matrix")

  # 1. Spearman near-equal CP10K (924/18481 vs 923/18461): self-correlation MUST be 1.0!
  nA <- 10L; nB <- 10L; N <- nA + nB
  mat_tie <- matrix(0, nrow = 2L, ncol = N)
  mat_tie[1L, 1:nA]       <- 924
  mat_tie[2L, 1:nA]       <- 18481 - 924
  mat_tie[1L, (nA + 1):N] <- 923
  mat_tie[2L, (nA + 1):N] <- 18461 - 923
  sp_tie <- methods::as(Matrix::Matrix(mat_tie, sparse = TRUE), "dgCMatrix")
  rownames(sp_tie) <- c("TargetGene", "BgGene")
  colnames(sp_tie) <- paste0("C", seq_len(N))

  sp_cor <- fastsc_gene_cor(sp_tie, target = "TargetGene", method = "spearman",
                            min.cells.gene = 1L, threads = 2L)
  expect_equal(sp_cor["TargetGene", "cor"], 1.0, tolerance = 1e-12)

  # 2. Exercise adaptive 8-bit LSD radix sort path (nz > 256) vs stats::cor(method="spearman")
  set.seed(332)
  G_r <- 12L; N_r <- 600L
  cnt_r <- methods::as(Matrix::Matrix(matrix(stats::rpois(G_r * N_r, lambda = 4.0), G_r, N_r), sparse = TRUE), "dgCMatrix")
  rownames(cnt_r) <- paste0("GR", seq_len(G_r))
  colnames(cnt_r) <- paste0("CR", seq_len(N_r))
  y_r <- stats::rnorm(N_r)
  names(y_r) <- colnames(cnt_r)
  y_r_shuf <- y_r[rev(colnames(cnt_r))]

  cs_r <- fastsc_gene_cor(list(cnt_r[, 1:250], cnt_r[, 251:600]), target = y_r_shuf,
                          method = "spearman", min.cells.gene = 1L, threads = 2L)
  u_r <- Matrix::colSums(cnt_r)
  cp10k_r <- t(t(as.matrix(cnt_r)) * (1e4 / u_r))
  for (g in seq_len(G_r)) {
    gn <- paste0("GR", g)
    expect_equal(cs_r[gn, "cor"], stats::cor(cp10k_r[gn, ], y_r, method = "spearman"), tolerance = 1e-10)
  }

  # 3. P0-30: Pearson 1e16 + 2 large-offset counterexample -> MUST be exact -1.0 (not +1.0!)
  mat_p <- matrix(0, nrow = 3L, ncol = 10L)
  mat_p[1L, ] <- c(1, rep(2, 9L))   # target gene: lower in cell 1
  mat_p[2L, ] <- 10 - mat_p[1L, ]   # background gene so total UMI == 10 for every cell
  mat_p[3L, ] <- rep(0, 10L)        # all-zero constant gene -> must return NA
  sp_p <- methods::as(Matrix::Matrix(mat_p, sparse = TRUE), "dgCMatrix")
  rownames(sp_p) <- c("FlipGene", "BgGene", "ZeroGene")
  colnames(sp_p) <- paste0("P", seq_len(10L))
  y_huge <- c(1e16 + 2, rep(1e16, 9L))

  cp_huge <- fastsc_gene_cor(sp_p, target = y_huge, method = "pearson",
                             min.cells.gene = 1L, threads = 2L)
  expect_equal(cp_huge["FlipGene", "cor"], -1.0, tolerance = 1e-12)
  expect_true(is.na(cp_huge["ZeroGene", "cor"]))
  expect_true(is.na(cp_huge["ZeroGene", "p_val"]))

  # 4. Non-finite target rejection & mismatched named target rejection
  y_na <- y_huge; y_na[3L] <- NA_real_
  expect_error(fastsc_gene_cor(sp_p, target = y_na, method = "pearson", threads = 1L), "NA/NaN/Inf")
  y_bad_nm <- stats::setNames(y_huge, c("BAD_CELL", colnames(sp_p)[-1L]))
  expect_error(fastsc_gene_cor(sp_p, target = y_bad_nm, method = "pearson", threads = 1L), "refusing")
})

test_that("P0-27/P0-28: UCell zero-tie midrank & histogram parity + AddModuleScore unique control weights", {
  skip_if_not_installed("Matrix")

  # 1. P0-27 Counterexample 1: [5, 0, 0, 0], maxRank = 4, sig = Gene2 -> exact 0.5 (not 0.0!)
  mat_uc <- matrix(c(5, 0, 0, 0,
                     5.5, 0, 0, 0,
                     0, 0, 0, 0), nrow = 4L, ncol = 3L)
  sp_uc <- methods::as(Matrix::Matrix(mat_uc, sparse = TRUE), "dgCMatrix")
  rownames(sp_uc) <- paste0("Gene", 1:4)
  colnames(sp_uc) <- c("IntCell", "FloatCell", "ZeroCell")

  uc_small <- fastsc_score_genes(sp_uc, features = list(S2 = "Gene2", S1 = "Gene1"),
                                 method = "ucell", max_rank = 4L, threads = 2L)
  # IntCell (integer histogram fast path) and FloatCell (general sort path) MUST match 100%!
  expect_equal(unname(uc_small["IntCell", "S2"]), 0.5, tolerance = 1e-12)
  expect_equal(unname(uc_small["FloatCell", "S2"]), 0.5, tolerance = 1e-12)
  expect_equal(unname(uc_small["IntCell", "S1"]), 1.0, tolerance = 1e-12)
  expect_equal(unname(uc_small["FloatCell", "S1"]), 1.0, tolerance = 1e-12)
  # All-zero cell: zero_midrank = 2.5 <= 4 -> U = 2.5 - 1 = 1.5 -> AUC = 1 - 1.5/4 = 0.625
  expect_equal(unname(uc_small["ZeroCell", "S2"]), 0.625, tolerance = 1e-12)

  # 2. P0-27 Counterexample 2: signature size > min(max_rank, G) must error cleanly (UCell 2.6.2)
  expect_error(
    fastsc_score_genes(sp_uc, features = list(TooBig = paste0("Gene", 1:4)),
                       method = "ucell", max_rank = 1L, threads = 1L),
    "exceeds effective max_rank"
  )

  # 3. Verify integer UMI histogram fast path (incl. values > 512) matches exact floating-point ranking
  set.seed(333)
  G_h <- 200L; N_h <- 40L
  m_int <- matrix(stats::rpois(G_h * N_h, lambda = 3.0), nrow = G_h, ncol = N_h)
  m_int[1:3, ] <- m_int[1:3, ] + 800L  # force hi_buf (> 512) + hist (1..512) mix!
  sp_int <- methods::as(Matrix::Matrix(m_int, sparse = TRUE), "dgCMatrix")
  rownames(sp_int) <- paste0("UG", seq_len(G_h))
  colnames(sp_int) <- paste0("UC", seq_len(N_h))
  # Same ordering in non-integer float matrix (adds 0.1 to positive entries -> preserves exact ties & order!)
  sp_flt <- sp_int
  sp_flt@x <- sp_flt@x + 0.1

  sigs_h <- list(Mix = c("UG1", "UG2", "UG10", "UG50", "UG150", "UG20-"))
  sc_int <- fastsc_score_genes(sp_int, features = sigs_h, method = "ucell", max_rank = 120L, threads = 2L)
  sc_flt <- fastsc_score_genes(sp_flt, features = sigs_h, method = "ucell", max_rank = 120L, threads = 2L)
  expect_equal(sc_int, sc_flt, tolerance = 1e-12)

  # 4. P0-28: AddModuleScore deduplicates control genes via unique() BEFORE assigning -1/|ctrl_uniq|
  set.seed(334)
  G_m <- 20L; N_m <- 30L
  m_ms <- matrix(stats::rpois(G_m * N_m, lambda = 4.0) + 1L, nrow = G_m, ncol = N_m)
  sp_ms <- methods::as(Matrix::Matrix(m_ms, sparse = TRUE), "dgCMatrix")
  rownames(sp_ms) <- paste0("MG", seq_len(G_m))
  colnames(sp_ms) <- paste0("MC", seq_len(N_m))

  # With nbin = 1 and ctrl = 8, both signature genes sample from the exact same pool 1:20
  # with guaranteed overlapping control genes!
  ms_fast <- fastsc_score_genes(sp_ms, features = list(Mod = c("MG1", "MG2")),
                                method = "seurat", nbin = 1L, ctrl = 8L,
                                threads = 2L, seed = 99L)
  # Reproduce exact Seurat unique() control-set formula with identical RNG sequence
  u_ms <- Matrix::colSums(sp_ms)
  ln_ms <- log1p(t(t(as.matrix(sp_ms)) * (1e4 / u_ms)))
  avg_ms <- rowMeans(ln_ms)
  set.seed(99L)
  rk_ms <- rank(avg_ms, ties.method = "random")
  bins_ms <- as.integer(ceiling(rk_ms * 1L / G_m))
  pool_ms <- which(bins_ms == 1L)
  p1 <- sample(pool_ms, size = 8L, replace = FALSE)
  p2 <- sample(pool_ms, size = 8L, replace = FALSE)
  expect_gt(length(intersect(p1, p2)), 0L) # confirm overlap actually happened!
  ctrl_uniq <- unique(c(p1, p2))
  ref_score <- colMeans(ln_ms[c(1L, 2L), , drop = FALSE]) - colMeans(ln_ms[ctrl_uniq, , drop = FALSE])
  expect_equal(as.numeric(ms_fast[, "Mod"]), as.numeric(ref_score), tolerance = 1e-12)
})

test_that("P0-29: Pseudobulk tuple encoding prevents separator collision, drops NA rows & supports counts_only", {
  skip_if_not_installed("Matrix")
  set.seed(335)
  G_pb <- 40L; N_pb <- 12L
  cnt_pb <- methods::as(Matrix::Matrix(matrix(stats::rpois(G_pb * N_pb, 3.0), G_pb, N_pb), sparse = TRUE), "dgCMatrix")
  rownames(cnt_pb) <- paste0("PG", seq_len(G_pb))
  colnames(cnt_pb) <- paste0("PC", seq_len(N_pb))

  # 1. counts_only == TRUE matches full $counts with 0.0 error
  gvec <- rep(c("S1", "S2", "S3"), each = 4L)
  pb_all <- fastsc_pseudobulk(cnt_pb, group_vec = gvec, what = "all", threads = 2L)
  pb_cnt <- fastsc_pseudobulk(cnt_pb, group_vec = gvec, what = "counts", threads = 2L)
  expect_equal(pb_cnt$counts, pb_all$counts, tolerance = 1e-12)
  expect_equal(pb_cnt$n_cells, pb_all$n_cells)
  expect_null(pb_cnt$mean_lognorm)
  expect_null(pb_cnt$pct_expr)

  # 2. Named group_vec mismatch must error
  gvec_bad <- stats::setNames(gvec, c("NO_SUCH_CELL", colnames(cnt_pb)[-1L]))
  expect_error(fastsc_pseudobulk(cnt_pb, group_vec = gvec_bad, threads = 1L), "refusing")

  # 3. Multi-column group.by: (A__B, C) vs (A, B__C) MUST NOT merge, and NA rows MUST drop!
  if (requireNamespace("SeuratObject", quietly = TRUE)) {
    meta <- data.frame(
      col1 = c("A__B", "A__B", "A__B", "A",    "A",    "A",    "A",  NA,   "X", "X", "X", "X"),
      col2 = c("C",    "C",    "C",    "B__C", "B__C", "B__C", NA,   "C",  "Y", "Y", "Y", "Y"),
      row.names = colnames(cnt_pb),
      stringsAsFactors = FALSE
    )
    so <- SeuratObject::CreateSeuratObject(counts = cnt_pb, meta.data = meta)
    pb_multi <- suppressWarnings(
      fastsc_pseudobulk(so, group.by = c("col1", "col2"), sep = "__", what = "all", threads = 2L)
    )
    # 2 NA cells (cells 7 & 8) must be excluded -> total 10 cells across 3 DISTINCT groups!
    expect_equal(ncol(pb_multi$counts), 3L)
    expect_equal(sum(pb_multi$n_cells), 10L)
    expect_false(any(grepl("NA", colnames(pb_multi$counts))))
    # Verify (A, B__C) sum (cells 4:6) and (A__B, C) sum (cells 1:3) are strictly separated
    col_sums_obs <- sort(as.numeric(pb_multi$counts[1L, ]))
    col_sums_ref <- sort(c(
      sum(cnt_pb[1L, 1:3]),
      sum(cnt_pb[1L, 4:6]),
      sum(cnt_pb[1L, 9:12])
    ))
    expect_equal(col_sums_obs, col_sums_ref, tolerance = 1e-12)
  }
})

test_that("Doublet fixes P0-15 (team < T), P0-16, log_transform order, reference='scrublet', reproducibility & Hybrid NA z_score", {
  skip_if_not_installed("Matrix")

  # 1. Exact analytical verification of Scanpy log_transform=TRUE normalization order:
  #    x_H = (1, 3), m/T = 2 -> ratio log(3)/log(7) instead of buggy log(2)/log(4) = 0.5!
  #    Construct 20 cells x 12 genes where Cell 1 has T=50 (m/T=2), Cell 2 has T=100 (m/T=1),
  #    both with x_H = (1, 3), and Gene1 & Gene2 are strictly guaranteed top-2 HVGs in bin 9.
  N_lt <- 20L; G_lt <- 12L
  m_lt <- matrix(0, nrow = G_lt, ncol = N_lt)
  # Cell 1: T = 50 -> m/T = 2 (Gene1=1, Gene2=3, Gene3=1, Gene4=12, Gene5..10=4,4,4,4,4,4 -> wait sum carefully!)
  # Let T_median = 100 across cells 2..20, T_cell1 = 50:
  # Gene3: low-mean anchor (1 in cell1, 2 in cells 2..20 -> norm=2 constant)
  # Gene4: high-mean anchor (13 in cell1, 26 in cells 2..20 -> norm=26 constant)
  # Gene5..12 (8 bg genes): norm ~ 5.5 (in same mean_log bin as Gene1 & Gene2, near-zero variance!)
  # Cell 1 (T=50): Gene1=1, Gene2=3, Gene3=1, Gene4=13, Gene5..12 = 4 (8*4=32) -> 1+3+1+13+32 = 50!
  # Cell 2 (T=100): Gene1=1, Gene2=3, Gene3=2, Gene4=26, Gene5..12 = 8.5? Use integers:
  #   Gene5..10 = 9 (54)? Let's use 12 bg genes so each bg gene ~ 5.5 at T=100 -> 12*5.5 = 66!
  G_lt <- 16L
  m_lt <- matrix(0, nrow = G_lt, ncol = N_lt)
  # Cell 1 (T = 50): Gene1=1, Gene2=3, Gene3=1 (low anchor), Gene4=12 (high anchor),
  #                  Gene5..15 (11 genes)=3 (33), Gene16=0? Better: Gene5..14 (10 genes)=3 (30), Gene15=2, Gene16=1 -> sum=50
  # Wait: keep Gene5..16 all around norm ~ 5.5:
  # Cell 1 (T = 50):  Gene1=1, Gene2=3, Gene3=1, Gene4=12, Gene5..15=3 (33) -> 1+3+1+12+33 = 50 (G=15!)
  G_lt <- 15L
  m_lt <- matrix(0, nrow = G_lt, ncol = N_lt)
  # Cell 1 (T = 50): Gene1=1, Gene2=3, Gene3=1, Gene4=12, Gene5..15 = 3 (11*3 = 33) -> total = 50
  m_lt[, 1L] <- c(1, 3, 1, 12, rep(3, 11L))
  # Cell 2 (T = 100): Gene1=1, Gene2=3, Gene3=2, Gene4=24, Gene5..15 = 6 (11*6 = 66), +4 to Gene4(=28) -> total = 100
  m_lt[, 2L] <- c(1, 3, 2, 28, rep(6, 11L))
  # Cells 3..11 (9 cells, T = 100): Gene1=12, Gene2=0, Gene3=2, Gene4=26, Gene5..15 = c(rep(6,5), rep(5,6)) (30+30=60) -> 12+0+2+26+60 = 100
  for (j in 3:11)  m_lt[, j] <- c(12, 0,  2, 26, rep(6, 5L), rep(5, 6L))
  # Cells 12..20 (9 cells, T = 100): Gene1=0, Gene2=12, Gene3=2, Gene4=25, Gene5..15 = c(rep(5,5), rep(6,6)) (25+36=61) -> 12+2+25+61=100!
  # Gene1 (mean=5.55), Gene2 (mean=5.85) & Gene5..15 (mean=5.55) all land strictly inside bin 7!
  for (j in 12:20) m_lt[, j] <- c(0,  12, 2, 25, rep(5, 5L), rep(6, 6L))
  # Check sums: all cells 2..20 have T = 100, cell 1 has T = 50 -> exact median T = 100, m/T_1 = 2, m/T_2 = 1!
  expect_equal(colSums(m_lt), c(50, rep(100, 19L)))
  sp_lt <- methods::as(Matrix::Matrix(m_lt, sparse = TRUE), "dgCMatrix")
  rownames(sp_lt) <- paste0("LG", seq_len(G_lt))
  colnames(sp_lt) <- paste0("LC", seq_len(N_lt))

  pca_sc <- FastSC:::fast_doublet_pca_cpp(
    counts_mat = sp_lt, n_pcs = 2L, min_counts = 1.0, min_cells = 1L,
    n_hvg_max = 2L, sim_doublet_ratio = 1.0, umi_subsampling = 1.0,
    log_transform = TRUE, mean_center = FALSE, normalize_variance = FALSE,
    q_iter = 3L, n_threads = 2L, seed = 42L, reference = "scanpy"
  )
  expect_equal(pca_sc$n_hvg, 2L)
  expect_equal(pca_sc$n_pcs, 2L)
  # Because H=2, K=2, mean_center=FALSE, normalize_variance=FALSE, V is 2x2 orthogonal -> preserves L2 norm & distance!
  u1_ref <- 1e6 * c(log1p(2 * 1), log1p(2 * 3)) / (log1p(2 * 1) + log1p(2 * 3))
  u2_ref <- 1e6 * c(log1p(1 * 1), log1p(1 * 3)) / (log1p(1 * 1) + log1p(1 * 3))
  z1 <- as.numeric(pca_sc$Z_all[1L, ])
  z2 <- as.numeric(pca_sc$Z_all[2L, ])
  expect_equal(sqrt(sum(z1^2)), sqrt(sum(u1_ref^2)), tolerance = 1e-4)
  expect_equal(sqrt(sum(z2^2)), sqrt(sum(u2_ref^2)), tolerance = 1e-4)
  expect_equal(sqrt(sum((z1 - z2)^2)), sqrt(sum((u1_ref - u2_ref)^2)), tolerance = 1e-4)

  # 2. Verify reference = "scrublet" (log_transform = TRUE uses log10(1 + 1e6*x/T))
  pca_orig <- FastSC:::fast_doublet_pca_cpp(
    counts_mat = sp_lt, n_pcs = 2L, min_counts = 1.0, min_cells = 1L,
    n_hvg_max = 2L, sim_doublet_ratio = 1.0, umi_subsampling = 1.0,
    log_transform = TRUE, mean_center = FALSE, normalize_variance = FALSE,
    q_iter = 3L, n_threads = 2L, seed = 42L, reference = "scrublet"
  )
  s1_ref <- log10(1.0 + 1e6 * c(1, 3) / 50.0)
  s2_ref <- log10(1.0 + 1e6 * c(1, 3) / 100.0)
  expect_equal(sqrt(sum(pca_orig$Z_all[1L, ]^2)), sqrt(sum(s1_ref^2)), tolerance = 1e-4)
  expect_equal(sqrt(sum(pca_orig$Z_all[2L, ]^2)), sqrt(sum(s2_ref^2)), tolerance = 1e-4)

  # 3. Synthetic doublet benchmark for reproducibility across threads, P0-15 team<T, Hybrid NA z_score & named batch_var
  set.seed(336)
  G_d <- 120L; N_d <- 300L
  lam_d <- matrix(0.3, nrow = G_d, ncol = N_d)
  lam_d[1:25,   1:100]   <- 5.0
  lam_d[26:50,  101:200] <- 5.0
  lam_d[51:75,  201:300] <- 5.0
  cnt_d <- methods::as(Matrix::Matrix(matrix(stats::rpois(G_d * N_d, as.numeric(lam_d)), G_d, N_d), sparse = TRUE), "dgCMatrix")
  rownames(cnt_d) <- paste0("DG", seq_len(G_d))
  colnames(cnt_d) <- paste0("DC", seq_len(N_d))

  # 3a. Reproducibility across different thread counts (including subsampling RNG!)
  d_t1 <- fastsc_doublet(cnt_d, method = "scrublet", reference = "scanpy",
                         umi_subsampling = 0.8, n_pcs = 10L, min_cells_sample = 50L,
                         threads = 1L, seed = 77L)
  d_t4 <- fastsc_doublet(cnt_d, method = "scrublet", reference = "scanpy",
                         umi_subsampling = 0.8, n_pcs = 10L, min_cells_sample = 50L,
                         threads = 4L, seed = 77L)
  expect_equal(d_t1$results$doublet_score, d_t4$results$doublet_score, tolerance = 1e-6)

  # 3b. reference = "scrublet" end-to-end runs cleanly
  d_ref_scr <- fastsc_doublet(cnt_d, method = "scrublet", reference = "scrublet",
                              n_pcs = 10L, min_cells_sample = 50L, threads = 2L, seed = 77L)
  expect_equal(nrow(d_ref_scr$results), N_d)
  expect_true(all(is.finite(d_ref_scr$results$doublet_score)))

  # 3c. P1-14: Hybrid mode must NOT borrow Scrublet SE -> z_score & doublet_error are NA
  d_hyb <- fastsc_doublet(cnt_d, method = "hybrid", n_pcs = 10L,
                          min_cells_sample = 50L, threads = 2L, seed = 77L)
  expect_true(all(is.na(d_hyb$results$z_score)))
  expect_true(all(is.na(d_hyb$results$doublet_error)))
  expect_true(all(is.finite(d_hyb$results$doublet_score)))

  # 3d. P0-15: Requesting more threads than hardware/limit (or varying small thread caps) must never crash
  d_hi_t <- fastsc_doublet(cnt_d, method = "scrublet", n_pcs = 10L,
                           min_cells_sample = 50L, threads = 64L, seed = 77L)
  expect_equal(nrow(d_hi_t$results), N_d)

  # 3e. P0-02: Strict cell-name alignment for external named batch_var
  bv <- rep(c("B1", "B2"), each = 150L)
  bv_named <- stats::setNames(bv, colnames(cnt_d))
  bv_shuf  <- bv_named[rev(colnames(cnt_d))]
  d_b1 <- fastsc_doublet(cnt_d, batch_var = bv, n_pcs = 8L, min_cells_sample = 50L, threads = 2L, seed = 77L)
  d_b2 <- fastsc_doublet(cnt_d, batch_var = bv_shuf, n_pcs = 8L, min_cells_sample = 50L, threads = 2L, seed = 77L)
  expect_equal(d_b2$results$doublet_score, d_b1$results$doublet_score, tolerance = 1e-12)

  bv_bad <- stats::setNames(bv, c("MISSING_CELL", colnames(cnt_d)[-1L]))
  expect_error(
    fastsc_doublet(cnt_d, batch_var = bv_bad, n_pcs = 8L, min_cells_sample = 50L, threads = 2L),
    "refusing"
  )
})
