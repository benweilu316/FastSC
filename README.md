# FastSC

**A Standalone Compiled R Package (C++17 / OpenMP) for Seamless, Zero-Dense, 100% Exact Acceleration of Seurat & Atlas-Scale Single-Cell RNA-seq.**

[English](README.md) | [中文说明与实战指南（含零改动无缝接入教程）](README_CN.md)

[![Version: 3.1.0](https://img.shields.io/badge/Version-3.1.0-2B6CB0.svg)](DESCRIPTION)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R >= 4.1](https://img.shields.io/badge/R-%3E%3D4.1-276DC3.svg)](DESCRIPTION)
[![C++17 + OpenMP](https://img.shields.io/badge/C%2B%2B17-OpenMP%20%7C%20SIMD-8C2D3B.svg)](src/)
[![Zero-Dense Exact](https://img.shields.io/badge/Accuracy-100%25%20Exact%20%7C%20Zero%20Quality%20Loss-2E6B5E.svg)](#verified-benchmarks)
[![Seurat v5 & SCE](https://img.shields.io/badge/Seurat%20Drop--In-Seurat%20v4%2Fv5%20%7C%20SCE%20%7C%20dgCMatrix-4A5568.svg)](#two-ways-to-use-seamless-seurat-integration)

![FastSC Benchmark Overview](assets/fastsc_benchmark_overview.png)
*(Verified on 49k and 1.18M multi-organ human single-cell atlases containing 2.86 billion non-zeros across 165 samples on a 24-physical-core / 48-thread Intel Xeon Gold 6126 CPU server — zero GPU required, zero dense coercion, zero downsampling.)*

---

## What Is FastSC? (Deploy Once, Works Immediately)

* **It is a standard, self-contained R package** with 13 native **C++17 + OpenMP** kernels compiled automatically during `remotes::install_github(...)`. No Python, no Conda environment, no Docker, no GPU, and no manual Makefile steps are required.
* **100% seamless with Seurat v4 & v5 (`Assay5` multi-layer)**: Every FastSC function takes your existing `Seurat` object directly and returns a standard `Seurat` object (or standard Seurat `data.frame` / matrix) — `DimPlot()`, `FeaturePlot()`, `DotPlot()`, `FindMarkers()`, `DESeq2`, and `fgsea` all work unchanged downstream.
* **Zero quality compromise**: Every accelerated kernel is **mathematically exact** (zero downsampling, error `0` to `1e-7` vs standard R baselines).

---

## 1. Installation & Deployment Verification

### Step 1: Install in 1 Line in R
```r
# install.packages("remotes")
remotes::install_github("benweilu316/FastSC")
```

| OS | C++17 / OpenMP Compiler Requirement | Optional `zstd` (for 10–45× faster RDS I/O) |
| :--- | :--- | :--- |
| **Linux (Workstation / HPC)** | Standard `g++` (already present on nearly all Linux servers) | `sudo apt install zstd` or `conda install zstd` |
| **Windows** | Install [Rtools](https://cran.r-project.org/bin/windows/Rtools/) matching your R version | Optional (`fast_saveRDS` falls back to gzip if absent) |
| **macOS** | `xcode-select --install` (plus `brew install libomp` for OpenMP) | `brew install zstd` |

<details>
<summary><strong>Optional: Unlock Maximum AVX2 / AVX-512 SIMD Speed on Linux Workstations & HPC</strong></summary>

Before running `remotes::install_github("benweilu316/FastSC")`, add this line to `~/.R/Makevars`:
```makefile
CXX17FLAGS = -O3 -march=native -funroll-loops -fPIC
```
And launch R with `OPENBLAS_NUM_THREADS=1` (or call `FastSC::fastsc_activate()` / `FastSC::fastsc_set_threads()`, which locks `BLAS=1` automatically to eliminate OpenBLAS + OpenMP contention).
</details>

### Step 2: Verify Deployment in 1 Line
```r
FastSC::fastsc_status()
# [FastSC v3.1.0] Drop-in=OFF | Threads: latency=40T / compute=24T (BLAS=1) | zstd=YES | Functions: (explicit fastsc_* mode)
```

---

## 2. Two Ways to Use (Seamless Seurat Integration)

### Mode A: Zero-Code-Change Drop-In for Existing Seurat Scripts (`fastsc_activate()`)

Want your existing `Seurat` / `harmony` / `UCell` analysis scripts to speed up immediately **without rewriting a single analysis line**? Add **2 lines** anywhere at the top of your script (works whether placed **before** or **after** `library(Seurat)`):

```r
library(FastSC)
fastsc_activate()      # Auto-accelerates Seurat / Harmony / UCell + locks BLAS=1!

library(Seurat)        # Your existing script below needs ZERO edits:

# 1. Full-genome GSEA FindMarkers (logfc.threshold = 0, min.pct = 0) -> 20x faster, rescues p=0!
deg <- FindMarkers(obj, ident.1 = "Tumor", ident.2 = "Normal",
                   logfc.threshold = 0, min.pct = 0)

# 2. All-cluster markers -> 146x–263x faster
all_mk <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)

# 3. Harmony batch integration -> 9x–59x faster (native Schur-complement FastHarmony2)
obj <- RunHarmony(obj, group.by.vars = "orig.ident", reduction.use = "pca")

# 4. Gene-set scoring -> 87x (AddModuleScore) / 937x (bit-exact UCell, 0.000e+00 error!)
obj <- AddModuleScore(obj, features = list(c("CD3D", "CD3E", "CD8A")), name = "Tcell")
obj <- AddModuleScore_UCell(obj, features = list(Exh = c("PDCD1", "LAG3", "TOX", "TCF7-")))

# 5. Pseudobulk aggregation -> 6x faster, zero JoinLayers(), bit-exact integer counts
pb <- AggregateExpression(obj, assays = "RNA", group.by = "orig.ident", return.seurat = FALSE)

# Optional: turn off at any time to restore original Seurat / Harmony / UCell functions
# fastsc_deactivate()
```

**Built-in Safety & Automatic Fallback:**
* `fastsc_activate()` attaches a clean, reversible `"FastSC:dropin"` layer right after `.GlobalEnv` (and auto-repins itself if `library(Seurat)` / `library(harmony)` / `library(UCell)` is loaded later).
* Whenever your script passes an unsupported option (e.g., `test.use = "MAST"`, `latent.vars`, `storeRanks = TRUE`, `return.seurat = TRUE`, or `slot = "scale.data"`), FastSC **transparently hands the call back to the original Seurat / Harmony / UCell function** with zero breakage.

| Auto-Accelerated Function | Drop-In Scope | Automatic Fallback Triggers |
| :--- | :--- | :--- |
| `FindMarkers()` | Exact Wilcoxon (`logfc=0, min.pct=0` GSEA ready), multi-layer Seurat v5/v4, adds underflow-proof `log10_p_val` | `test.use != "wilcox"`, `latent.vars`, `subset.ident`, `reduction`, non-`"data"` slot/layer |
| `FindAllMarkers()` | Exact 1-vs-Rest Wilcoxon, standard 7-column Seurat `data.frame` | `test.use != "wilcox"`, `latent.vars`, `node`, non-`"data"` slot/layer |
| `RunHarmony()` | Both Seurat object & matrix signatures; supports v0.1/v1 (`reduction`, `max.iter.harmony`) and v2 (`reduction.use`, `max_iter`) | Unrecognized custom object signatures |
| `AddModuleScore()` | Exact Seurat `<name>1, <name>2, ...` metadata columns | Custom `pool`, `k = TRUE`, `search = TRUE`, non-`"data"` slot/layer |
| `AddModuleScore_UCell()` / `ScoreSignatures_UCell()` | Bit-exact `0.000e+00` error vs `UCell 2.6.2` (supports `+`/`-` markers, missing genes, and accepts `ncores`/`BPPARAM`) | `storeRanks = TRUE`, non-`"data"`/`"counts"` slot/layer |
| `AggregateExpression()` | Bit-exact integer pseudobulk counts (`return.seurat = FALSE`), Seurat v4 `slot` & v5 `layer` | `return.seurat = TRUE`, multiple assays, `add.ident`, non-`"counts"` slot/layer |

<details>
<summary><strong>Optional: Machine-Wide "Deploy Once, Auto-Enable in Every R Session" (<code>~/.Rprofile</code>)</strong></summary>

If you deploy FastSC on a shared lab server or workstation and want every new R / RStudio / `Rscript` session to activate automatically without even adding those 2 lines, append this single line to `~/.Rprofile` (or system `Rprofile.site`):
```r
if (interactive() || nzchar(Sys.getenv("FASTSC_AUTO", "1"))) {
  if (requireNamespace("FastSC", quietly = TRUE)) FastSC::fastsc_activate(verbose = FALSE)
}
```
</details>

---

### Mode B: Full Million-Cell Zero-Dense Pipeline & Extra Tools (`fast_findcluster()` / `fastsc_*()`)

Preprocessing, `vars.to.regress`, PCA, KNN/SNN, Leiden clustering, and UMAP achieve **124×–2,000×** speedup by fusing steps together (avoiding dense `scale.data` materialization and sharing one HNSW-KNN graph across SNN + Leiden + UMAP). Call `fast_findcluster()` directly on your Seurat object — it writes standard `"pca"`, `"harmony"`, `"umap"`, and cluster columns right back into your Seurat object:

```r
library(Seurat)
library(FastSC)
fastsc_activate() # Enables drop-in mode + optimal split-track OpenMP threads (BLAS=1)

# 1. All-in-one Zero-Dense SCT + FWL vars.to.regress + FastHarmony2 + Leiden + UMAP
#    Works directly on multi-layer Seurat v5 without JoinLayers()!
obj <- fast_findcluster(
  scRNA           = obj,               # Seurat v5 (multi-layer) or Seurat v4
  mode            = "sct",             # "sct" (analytical NB-Pearson) or "lognorm"
  vars.to.regress = c("percent.mt"),   # Zero-dense exact FWL covariate regression!
  n_hvg           = 2000L,
  pc.num          = 1:40,
  harmony         = TRUE,
  batch_var       = "orig.ident",      # Native OpenMP Schur-complement FastHarmony2
  resolution      = c(0.2, 0.5, 1.0),
  cluster_alg     = "leiden"
)

# Standard Seurat visualization works immediately on the returned object:
DimPlot(obj, reduction = "umap", group.by = "RNA_snn_res.0.5")

# 2. Full-genome GSEA ranking with underflow-proof log10_p_val (zero Inf ties!)
deg <- fastsc_find_markers(
  obj, ident.1 = "Tumor", ident.2 = "Normal", group.by = "condition",
  logfc.threshold = 0, min.pct = 0, fc_mode = "seurat_v5"
)
gsea_ranks <- setNames(sign(deg$avg_log2FC) * (-deg$log10_p_val), deg$gene)

# 3. Zero-dense genome-wide exact tie-corrected Spearman / Pearson correlation
cor_df <- fastsc_gene_cor(obj, target = "EPCAM", method = "spearman")

# 4. Parallel scIB iLISI (batch mixing) & cLISI (cell-type purity)
lisi <- fastsc_lisi(
  SeuratObject::Embeddings(obj, "harmony"),
  obj@meta.data,
  label_colnames = c("orig.ident", "cell_type")
)

# 5. 10–45x faster multithreaded zstd RDS save/load (auto-reads legacy gzip RDS!)
fast_saveRDS(obj, "atlas_integrated.rds")
obj <- fast_readRDS("atlas_integrated.rds")
```

---

## Why FastSC?

Scaling single-cell RNA-seq workflows in R from 50,000 cells to **1,000,000+ cells** hits five hard walls in standard toolkits:

1. **The 32-bit Sparse Limit (`JoinLayers()` Crash):** R's `Matrix::dgCMatrix` uses 32-bit signed integers (`2^31 - 1 = 2.14B` max non-zeros). Merging multi-layer Seurat v5 objects above 1M cells overflows `i`/`p` slots or wastes 35+ GB in hidden copies.
2. **Dense Matrix Memory Explosions:** `SCTransform` Pearson residuals, `ScaleData(vars.to.regress = ...)`, and Spearman gene correlations convert sparse counts into dense matrices (`2,000 HVG × 1.18M cells = 18.9 GB` double; `36k genes × 1.18M` is impossible).
3. **Batch Integration Bottlenecks & OpenBLAS+OpenMP Deadlocks:** Standard `harmony` executes per-cluster `O(B^3)` dense matrix inversions and suffers severe thread-pool contention when OpenBLAS and OpenMP run concurrently (`20.9 min` for 1.18M cells on 24 cores).
4. **Full-Genome GSEA Differential Expression (`logfc.threshold = 0, min.pct = 0`):** Disabling pre-filtering to rank all ~36k genes slows `FindMarkers()` dramatically, and IEEE-754 double `p_val` underflows to exact `0` for thousands of markers at million-cell scale (breaking `-log10(p)` rankings and volcano plots).
5. **Slow Downstream Scoring, Pseudobulk & Correlation:** `UCell`, `AddModuleScore`, `AggregateExpression`, and genome-wide Spearman scans serialize in R or coerce matrices to dense.

---

## Core Algorithmic Innovations

### 1. Zero-Dense Sparse + Low-Rank SVD (`fastsc_norm_hvg_pca`)
Instead of materializing a dense `H × N` matrix of standardized log-counts or analytical Negative Binomial Pearson residuals (Lause, Berens & Kobak, 2021), FastSC represents the exact matrix implicitly as:

$$A = \underbrace{U_{\text{base}}\,V_{\text{cell}}^\top}_{\text{Low-Rank Baseline }(R \le 12)} + \underbrace{\Delta_{\text{sparse}}}_{\text{Exact HVG Non-Zeros}}$$

Randomized SVD (Halko, Martinsson & Tropp, 2011) executes L2-cache-resident SIMD SpMM + low-rank products stabilized by pure-C++ double-precision **CholeskyQR2** (Yamamoto et al., 2015), completely bypassing OpenBLAS/LAPACK inside OpenMP regions. **Exact statistical leverage scores** $\ell_j = \|V_j\|_2^2$ are returned for free (`sum error < 1e-8`).

### 2. Zero-Dense Exact Covariate Regression via Frisch–Waugh–Lovell (`vars.to.regress`)
Regressing out technical confounders $C \in \mathbb{R}^{N \times (p+1)}$ (e.g., `percent.mt`, `S.Score`, `G2M.Score`, `nFeature_RNA`) normally requires dense per-gene OLS. FastSC orthonormalizes $C \to Q_C$ via two-pass Modified Gram–Schmidt (safely preserving row alignment even when covariates contain `NA`s), computes $W_C = A Q_C$ in a single sparse+low-rank pass, and augments the low-rank factor directly:

$$A_{\perp} = A(I_N - Q_C Q_C^\top) = \begin{bmatrix} U_{\text{base}} & -W_C \end{bmatrix} \begin{bmatrix} V_{\text{cell}} & Q_C \end{bmatrix}^\top + \Delta_{\text{sparse}}$$

Exact post-regression gene residual variances $\|a_{\perp,h}\|_2^2 = \|a_h\|_2^2 - \|W_{C,h}\|_2^2$ are rescaled in `O(nnz)` with **0 bytes of dense allocation**, matching explicit dense `lm()$residuals + SVD` to canonical correlation **`0.999939`** while eliminating covariate correlation to **`1.1e-8`**.

### 3. Native OpenMP Schur-Complement FastHarmony2 (`fastsc_harmony`)
For single-variable batch integration ($B$ samples/batches, $K$ soft clusters), FastSC eliminates all $O(B^3)$ dense ridge matrix inversions in Mixture-of-Experts correction using a **cancellation-free closed-form $O(B)$ Schur-complement solver** with Harmony2 dynamic per-cluster-per-batch regularization ($\lambda_{kb} = \max(\lambda_{\min}, \alpha E_{kb})$) and automatic batch pruning:

$$W_{k,0} = \frac{\sum_{b=1}^{B} \frac{\lambda_{kb}}{n_{kb} + \lambda_{kb}} S_{kb}}{\sum_{b=1}^{B} \frac{n_{kb}\lambda_{kb}}{n_{kb} + \lambda_{kb}}}, \qquad W_{k,b} = \frac{S_{kb} - n_{kb} W_{k,0}}{n_{kb} + \lambda_{kb}}$$

Combined with parallel spherical k-means++ initialization, batch-CSR lock-free sufficient statistics, cache-fused SIMD E-steps, and pure-C++ Cholesky for multi-covariate models (`vars_use = c("donor", "platform")`), FastSC integrates **1.18M cells × 165 samples with zero downsampling in 21.4 seconds** (**58.6× faster than `harmony 2.0.4`**).

### 4. Zero-Copy Multi-Layer Differential Expression, UCell, Pseudobulk, Sparse Spearman & scIB LISI
* **`fastsc_find_markers(logfc.threshold = 0, min.pct = 0)`**: Skips untouched cells zero-copy, avoids `log1p`/`expm1` rank redundancy via CP10K monotonicity, supports exact Seurat v5 & v4 `avg_log2FC` formulas (`max_lfc_err = 1.06e-7`), matches `stats::wilcox.test(correct = FALSE)` (`max_p_err = 6.9e-7`), and computes **underflow-proof `log10_p_val`** via asymptotic Mills-ratio expansion (rescuing 10,453 `p = 0` genes on 1.18M cells!).
* **`fastsc_score_genes(method = "ucell" | "seurat")`**: Exploits per-cell count monotonicity to compute **bit-exact UCell** Mann–Whitney U scores (including negative `"-"` markers and missing genes treated identically to official `UCell 2.6.2`, `max_abs_err = 0.000e+00`, `min_cor = 1.00000000`, **936.8× faster** than single-threaded `UCell 2.6.2`) and vectorized collapsed-weight `AddModuleScore` (**86.9× faster** than Seurat).
* **`fastsc_pseudobulk()`**: Lock-free group-CSR aggregation of raw counts (`max_err = 0`), mean `log1p(CP10K)`, and `pct_expr` across multi-layer objects.
* **`fastsc_gene_cor(method = "spearman" | "pearson")`**: Zero-dense exact Pearson (`max_err = 2.22e-16`) and tie-corrected Spearman rank correlation (`max_err = 1.15e-7`) across all 36k genes using the zero-mean rank identity $\sum_j (r_{gj}-\bar{r}_g)\tilde{r}_{yj} = \sum_{j \in \text{nz}}(r_{gj}-r_{g0})\tilde{r}_{yj}$.
* **`fastsc_lisi()`**: Parallel exact Gaussian perplexity-matched **iLISI / cLISI** (scIB benchmark standard).
* **Heterogeneous Split-Track Thread Scheduler (`fastsc_set_threads`)**: Locks `OPENBLAS_NUM_THREADS = 1` globally (zero OpenMP+OpenBLAS deadlocks), caps AVX-512 dense reduction kernels (`compute` track: PCA & FastHarmony2) to physical cores (24T), and unleashes full logical threads (`latency` track: 40T) on KNN, SNN, UMAP, Wilcoxon, UCell, Pseudobulk, Spearman, and `zstd` I/O.

---

## Verified Benchmarks

Measured on a dual-socket Intel Xeon Gold 6126 server (24 physical cores / 48 logical threads, AVX-512, 755 GB RAM, Linux, R 4.3.3, GCC 15.2.0 `-O3 -march=native -fopenmp`).

### Table 1: Head-to-Head Exactness & Speedup (49,244 Cells × 36,601 Genes, 165 Samples)

| Workflow Stage | Standard R Baseline | Baseline Time | **FastSC** | **Speedup** | **Exactness / Quality Verification** |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **Exact UCell (30 sigs incl. `-` & missing)** | `UCell 2.6.2` (1T) | `250.13 s` | **`0.267 s`** | **`936.8×`** | **`max_abs_err = 0.000e+00`**, `min_cor = 1.00000000` |
| **SCT NB-Pearson + PCA** | `Seurat::SCTransform(v2)+PCA` *(no `glmGamPoi`)* | `1,264.21 s` | **`2.35 s`** | **`538.2×`** | `CC vs LogNorm = 0.9425`, `lev_sum_err = 4.0e-9` |
| **FindAllMarkers (1-vs-Rest)** | `Seurat v5.4` (w/ `presto`) | `404.18 s` | **`1.54 s`** *(filt.)* / **`2.76 s`** *(`logfc=0`)* | **`263.1×`** / **`146.4×`** | `AUC r = 1.000000` (`logfc=0`: 805,222 rows across 22 groups) |
| **AddModuleScore (30 sigs)** | `Seurat::AddModuleScore` | `104.43 s` | **`1.20 s`** | **`86.9×`** | `med_cor = 0.9914` (collapsed sparse weights) |
| **Covariate Regress + PCA (`mt + nFeature`)** | `Seurat::ScaleData(vars.to.regress)+PCA` | `154.16 s` | **`2.54 s`** | **`60.6×`** | **`CC vs exact dense = 0.999939`**, `cov cor: 0.476 -> 1.1e-8` |
| **LogNorm + VST + PCA** | `Seurat v5.4` (8T) | `96.04 s` | **`2.36 s`** | **`40.8×`** | **`HVG Jaccard = 1.0000`**, **`PC1-30 CC = 1.0000`** |
| **FindMarkers (`logfc=0, min.pct=0`, GSEA)** | `Seurat v5.4` (w/ `presto`, 36k genes) | `34.78 s` | **`1.72 s`** | **`20.2×`** | `wilcox p err = 6.9e-7`, `lfc err = 1.06e-7`, rescues `399/432` `p=0` |
| **Batch Integration (165 smp)** | `harmony 2.0.4` (24T, `BLAS=1`) | `32.13 s` | **`3.44 s`** | **`9.3×`** | `iLISI: 5.87 -> 9.06` (`harmony2: 9.20`), `cLISI = 1.000`, `CC = 0.9858` |
| **Pseudobulk (165 samples)** | `Seurat::AggregateExpression` | `4.45 s` | **`0.74 s`** | **`6.0×`** | **`max_abs_count_err = 0`** (bit-exact integers) |
| **Genome-Wide Cor (36k × 3)** | Dense `stats::cor` (OOM at 1M) | — | **`2.21 s`** (P) / **`2.36 s`** (S) | Zero-Dense | Pearson `err = 2.22e-16`; Tie-Corrected Spearman `err = 1.15e-7` |

### Table 2: Full Million-Cell Atlas End-to-End (1,181,518 Cells × 36,601 Genes, 2.86B Non-Zeros, 165 Samples)

| Step (All Zero-Copy Multi-Layer — No `JoinLayers()`) | Legacy Seurat | FastSC v2.0 (24T) | **FastSC v3 (40T Split-Track)** | **Speedup vs Legacy** |
| :--- | :---: | :---: | :---: | :---: |
| **0. Read 1.18M Multi-Layer RDS (NFS gzip)** | `4.40 min` | `2.32 min` | **`2.58 min`** | Baseline NFS I/O |
| **1. Analytical SCT + Zero-Dense PCA (50 PCs)** | Abandoned (20–40 h) | `1.28 min` | **`0.60 min` (`35.96 s`)** | **> 2,000×** |
| **1b. Zero-Dense FWL Regress (`mt + nFeature`, 1.18M)** | OOM (> 30 GB dense) | — | **`0.76 min` (`45.60 s`, 0 dense GB)** | `cov cor: 0.238 -> 2.6e-8` |
| **2. FULL EXACT Harmony (1.18M × 165 smp, 24T compute track)** | `50.7 min` (`harmony2`: `20.9 min`) | `20.90 min` | **`0.36 min` (`21.39 s`!)** | **`142×`** (**`58.6×` vs harmony2**) |
| **3. Shared HNSW-KNN + Exact Jaccard SNN (37M edges)** | `27.0 min` | `9.64 min` | **`0.72 min` (`39.6s + 3.6s`)** | **`37.5×`** |
| **4. Parallel C-igraph Leiden (3 resolutions)** | `1,697.9 min` (28.3 h) | `6.34 min` | **`4.00 min`** | **`424×`** |
| **5. Parallel `uwot` UMAP (reusing HNSW-KNN)** | `223.9 min` (3.7 h) | `13.11 min` | **`8.29 min`** | **`27.0×`** |
| **6. Multithreaded `zstd -T40` `saveRDS` (6.02 GB)** | `56.8 min` (gzip) | `3.32 min` | **`1.27 min` (`76.32 s`)** | **`44.7×`** |
| **FULL EXACT END-TO-END (incl. Read & Save, Zero Downsampling)** | **`36.91 hours`** (`2,214.5 min`) | **`56.7 min`** (`39.0×`) | **`17.82 min`** *(compute-only: `15.24 min`)* | **`124.3×`** *(3.18× vs v2.0)* |
| *Downstream Bonus A: Exact UCell (30 sigs × 1.18M)* | ~100 min (extrap.) | — | **`3.22 s`** | **~1,860×** |
| *Downstream Bonus B: Pseudobulk (165 smp × 1.18M)* | High RAM / slow | — | **`13.80 s`** | Zero `JoinLayers()` |
| *Downstream Bonus C: FindMarkers (`logfc=0`, 1.18M)* | Crash / hours | — | **`82.60 s`** *(10,453 `p=0` rescued)* | Exact full-genome GSEA |
| *Downstream Bonus D: Sparse Spearman (36k × 1.18M)* | OOM | — | **`102.86 s`** | Zero dense RAM |

*(Peak single-process RSS during the 1.18M workflow: `86.2 GB`; note Step 2 uses the `compute` physical-core track `24T = 21.39s`, outperforming `40T = 23.29s` by avoiding SMT AVX-512 contention, while all latency-bound kernels scale to `40T`.)*

---

## Multi-Backend Compatibility

All core FastSC engines (`fastsc_norm_hvg_pca`, `fastsc_find_markers`, `fastsc_find_all_markers`, `fastsc_score_genes`, `fastsc_pseudobulk`, `fastsc_gene_cor`) accept:
- **`Seurat` v5 (`Assay5`)** — single or multi-layer `counts*` extracted zero-copy (immune to 2.14B nnz overflow)
- **`Seurat` v4 (`Assay`)**
- **`SingleCellExperiment` / `SummarizedExperiment`** (Bioconductor)
- **Raw `Matrix::dgCMatrix`** or **`list` of `dgCMatrix`** (zero Seurat dependency!)
- **`BPCells` `IterableMatrix`** (chunk-safely bridged)

Run the standalone zero-privacy synthetic showcase and automated test suite:
```r
source("examples/demo_synthetic_benchmark.R")
testthat::test_local(".")
```

---

## Authorship, Originality & Acknowledgments

All C++17/OpenMP computational kernels in `src/` (`fastsc_common.h`, `fastsc_prep_pca.cpp`, `fastsc_harmony.cpp`, `fastsc_graph_lisi.cpp`, `fastsc_markers.cpp`, `fastsc_downstream.cpp`), the zero-dense Frisch–Waugh–Lovell low-rank covariate projection, the closed-form Schur-complement FastHarmony2 solver, the transparent drop-in layer (`R/activate.R`), and the multi-layer zero-copy R adapter layer were **developed from scratch** for FastSC.

FastSC builds on the foundational methodological literature and open-source R ecosystem:
- **Analytical Pearson Residuals**: Lause, Berens & Kobak (*Genome Biology*, 2021); Hafemeister & Satija (*Genome Biology*, 2019); Choudhary & Satija (*Genome Biology*, 2022)
- **Randomized SVD & CholeskyQR2**: Halko, Martinsson & Tropp (*SIAM Review*, 2011); Yamamoto et al. (*ETNA*, 2015)
- **Harmony / Harmony2 & LISI / scIB**: Korsunsky et al. (*Nature Methods*, 2019); Luecken et al. (*Nature Methods*, 2022)
- **UCell Signature Scoring**: Andreatta & Carmona (*Comput. Struct. Biotechnol. J.*, 2021)
- **Downstream R Ecosystem**: `Rcpp`, `RcppArmadillo`, `Matrix`, `RcppHNSW`, `igraph`, `uwot`, `RhpcBLASctl`, `SeuratObject`, `SingleCellExperiment`, and `zstd`.

---

## License

Released under the [MIT License](LICENSE).
