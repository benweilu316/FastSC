#!/usr/bin/env Rscript
# ============================================================================
# FastSC v3.0 — 100% Zero-Privacy Synthetic Reproducible Showcase
# Demonstrates end-to-end exact zero-dense preprocessing, FWL covariate
# regression, native OpenMP FastHarmony2 (with scIB iLISI/cLISI verification),
# FindMarkers(logfc=0) full-genome GSEA mode, exact UCell scoring, pseudobulk
# aggregation, and sparse genome-wide Spearman correlation on synthetic counts.
# ============================================================================

suppressPackageStartupMessages({
  library(FastSC)
  library(Matrix)
})

fastsc_set_threads(min(8L, fastsc_default_threads()), blas_threads = 1L)
cat(sprintf("FastSC v%s | active OpenMP threads = %d\n",
            as.character(packageVersion("FastSC")), fastsc_threads()))

set.seed(42)
G <- 2000L
N <- 6000L
n_batches <- 4L
n_types   <- 5L

cell_type <- rep(paste0("CellType_", seq_len(n_types)), length.out = N)
batch     <- rep(paste0("Batch_", seq_len(n_batches)), each = N / n_batches)
pct_mt    <- stats::rgamma(N, shape = 2, scale = 2.5)

# Generate realistic sparse NB-like UMI counts with clear type markers + batch shift + mt confounder
lam <- matrix(0.15, nrow = G, ncol = N)
for (ct in seq_len(n_types)) {
  g_rng <- ((ct - 1L) * 40L + 1L):(ct * 40L)
  lam[g_rng, cell_type == paste0("CellType_", ct)] <- 5.0
}
for (b in seq_len(n_batches)) {
  g_rng <- (300L + (b - 1L) * 25L + 1L):(300L + b * 25L)
  lam[g_rng, batch == paste0("Batch_", b)] <- 3.5
}
for (g in 501:540) lam[g, ] <- 0.3 * exp(0.25 * pct_mt)

cnt <- Matrix::Matrix(matrix(stats::rpois(G * N, as.numeric(lam)), nrow = G, ncol = N), sparse = TRUE)
cnt <- methods::as(cnt, "dgCMatrix")
rownames(cnt) <- paste0("Gene_", seq_len(G))
colnames(cnt) <- paste0("Cell_", seq_len(N))

# Split across 2 layers to showcase zero-copy multi-layer API (immune to 2.14B nnz limit!)
layers <- list(cnt[, 1:3000], cnt[, 3001:6000])
meta   <- data.frame(batch = batch, cell_type = cell_type, percent.mt = pct_mt, row.names = colnames(cnt))

# 1. Zero-Dense SCT + FWL Covariate Regression + Exact Leverage Scores
t0 <- proc.time()[3]
prep_raw <- fastsc_norm_hvg_pca(layers, mode = "sct", n_hvg = 500L, npcs = 20L)
prep_reg <- fastsc_norm_hvg_pca(layers, mode = "sct", vars.to.regress = meta[, "percent.mt", drop = FALSE],
                                n_hvg = 500L, npcs = 20L)
cat(sprintf("[1] Zero-Dense SCT+FWL Regress (%d cells): %.3fs | max|cor(PC1-5, mt)|: %.4f -> %.2e | sum(lev)=%.2f\n",
            N, proc.time()[3] - t0,
            max(abs(stats::cor(prep_raw$embeddings[, 1:5], pct_mt))),
            max(abs(stats::cor(prep_reg$embeddings[, 1:5], pct_mt))),
            sum(prep_reg$leverage_score)))

# 2. Native OpenMP Schur-Complement FastHarmony2 + scIB iLISI / cLISI
t0 <- proc.time()[3]
h_emb <- fastsc_harmony(prep_reg$embeddings, meta, vars_use = "batch", max_iter_harmony = 10L)
t_h <- proc.time()[3] - t0
lisi_b <- fastsc_lisi(prep_reg$embeddings, meta, c("batch", "cell_type"), perplexity = 30)
lisi_a <- fastsc_lisi(h_emb, meta, c("batch", "cell_type"), perplexity = 30)
cat(sprintf("[2] FastHarmony2 (%d cells, %d batches): %.3fs | med iLISI: %.2f -> %.2f | med cLISI: %.2f -> %.2f\n",
            N, n_batches, t_h,
            stats::median(lisi_b$batch), stats::median(lisi_a$batch),
            stats::median(lisi_b$cell_type), stats::median(lisi_a$cell_type)))

# 3. Full-Genome FindMarkers(logfc.threshold = 0, min.pct = 0) — GSEA Ready!
t0 <- proc.time()[3]
mk <- fastsc_find_markers(layers, ident.1 = "CellType_1", ident.2 = "CellType_2",
                          group_vec = cell_type, logfc.threshold = 0, min.pct = 0, min.cells.gene = 0L)
cat(sprintf("[3] FindMarkers(logfc=0, min.pct=0): %.3fs | %d/%d genes | top=%s (log10_p=%.1f, AUC=%.4f)\n",
            proc.time()[3] - t0, nrow(mk), G, mk$gene[1], mk$log10_p_val[1], mk$auc[1]))

# 4. Exact UCell Gene-Set Scoring (with positive & negative markers)
sigs <- list(
  Type1_Sig = c(paste0("Gene_", 1:20), paste0("Gene_", 41:45, "-")),
  Type2_Sig = paste0("Gene_", 41:60)
)
t0 <- proc.time()[3]
uc <- fastsc_score_genes(layers, features = sigs, method = "ucell", max_rank = 500L)
cat(sprintf("[4] Exact UCell Scoring: %.3fs | Type1_Sig mean in Type1=%.3f vs others=%.3f\n",
            proc.time()[3] - t0, mean(uc[cell_type == "CellType_1", 1]), mean(uc[cell_type != "CellType_1", 1])))

# 5. Zero-Copy Multi-Layer Pseudobulk & Sparse Genome-Wide Spearman Scan
t0 <- proc.time()[3]
pb <- fastsc_pseudobulk(layers, group_vec = paste0(batch, "_", cell_type))
t_pb <- proc.time()[3] - t0
t0 <- proc.time()[3]
sp <- fastsc_gene_cor(layers, target = "Gene_1", method = "spearman")
t_sp <- proc.time()[3] - t0
cat(sprintf("[5] Pseudobulk (%d groups): %.3fs | Sparse Spearman (%d genes): %.3fs (top partner=%s, rho=%.3f)\n",
            ncol(pb$counts), t_pb, nrow(sp), t_sp, sp$gene[2], sp$cor[2]))

cat("=== Synthetic Showcase Complete ===\n")
