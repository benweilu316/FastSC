test_that("Native OpenMP FastHarmony2 removes batch effect while preserving cell types (scIB LISI)", {
  set.seed(202)
  N <- 600L; D <- 15L
  ctype <- rep(c("Tcell", "Bcell", "Myeloid"), each = 200L)
  batch <- rep(rep(c("B1", "B2"), each = 100L), times = 3L)

  centers <- rbind(
    Tcell   = c(rep(3, 5), rep(-1.5, 10)),
    Bcell   = c(rep(-1.5, 5), rep(3, 5), rep(-1.5, 5)),
    Myeloid = c(rep(-1.5, 10), rep(3, 5))
  )
  Z <- centers[ctype, ] + matrix(stats::rnorm(N * D, sd = 0.8), nrow = N, ncol = D)
  # Inject true column-wise systematic batch shift in B2 (using sweep for column alignment!)
  shift <- rep(c(1.8, -1.5, 1.2), length.out = D)
  Z[batch == "B2", ] <- sweep(Z[batch == "B2", , drop = FALSE], 2L, shift, "+")
  rownames(Z) <- paste0("C", seq_len(N))
  meta <- data.frame(batch = batch, ctype = ctype, tech = ifelse(seq_len(N) %% 3 == 0, "T1", "T2"))

  lisi_raw <- fastsc_lisi(Z, meta, c("batch", "ctype"), perplexity = 25, threads = 2L)
  H <- fastsc_harmony(Z, meta, vars_use = "batch", nclust = 6L, max_iter_harmony = 10L, threads = 2L, seed = 42L)
  lisi_cor <- fastsc_lisi(H, meta, c("batch", "ctype"), perplexity = 25, threads = 2L)

  expect_equal(dim(H), c(N, D))
  expect_true(all(is.finite(H)))
  # Batch mixing iLISI must jump substantially toward 2.0
  expect_gt(stats::median(lisi_cor$batch), stats::median(lisi_raw$batch) + 0.4)
  # Cell-type purity cLISI must stay very close to 1.0
  expect_lt(stats::median(lisi_cor$ctype), 1.15)

  # Multi-covariate Harmony (pure-C++ Cholesky path) must also work cleanly
  H_multi <- fastsc_harmony(Z, meta, vars_use = c("batch", "tech"), nclust = 12L,
                            max_iter_harmony = 5L, threads = 2L, seed = 42L)
  expect_equal(dim(H_multi), c(N, D))
  expect_true(all(is.finite(H_multi)))

  # Single-batch edge case cleanly returns unmodified embedding
  meta1 <- data.frame(batch = rep("OnlyOne", N))
  H1 <- fastsc_harmony(Z, meta1, vars_use = "batch", threads = 2L)
  expect_equal(as.matrix(H1), Z, ignore_attr = TRUE)
})
