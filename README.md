# FastSC

**FastSC is a C++17 and OpenMP R package for single-cell RNA-seq I/O, quantification, clustering and differential expression.**

[English](README.md) | [中文说明与实战指南（含全链条零改动无缝接入教程）](README_CN.md)

[![Version: 4.0.4](https://img.shields.io/badge/Version-4.0.4-2B6CB0.svg)](DESCRIPTION)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R >= 4.1](https://img.shields.io/badge/R-%3E%3D4.1-276DC3.svg)](DESCRIPTION)
[![C++17 + OpenMP](https://img.shields.io/badge/C%2B%2B17-OpenMP%20%7C%20SIMD-8C2D3B.svg)](src/)
[![Full Drop-In](https://img.shields.io/badge/Seurat%20Drop--In-13%20Families%20%7C%20Seurat%20v4%2Fv5-4A5568.svg)](#two-ways-to-use-seamless-seurat-integration)

![FastSC Benchmark Overview](assets/fastsc_benchmark_overview.png)
*(Verified on 49k, 217k, 434k [44-sample], and 1.18M [165-sample, 2.86B non-zeros] human single-cell cohorts plus 739M FASTQ reads on a 24-physical-core / 48-thread Intel Xeon Gold 6126 CPU server — zero GPU required, zero dense coercion, zero downsampling.)*

---

## v4.0.4 • Optional 5′ paired-end engine

For SC5P-PE with mate rescue enabled, trim the 16-base cell barcode and 10-base UMI from R1. Let the aligner handle the next 13 bases. Rebuild the matching companion engine before upgrading. Stock paired mode retains its 39-base trim. An explicit CLI `--clip5p` takes precedence.

For backward compatibility, FastSC's accelerated `FindAllMarkers(return.thresh = 1)` retains rows with p = 1. Use `Seurat::FindAllMarkers()` if you require the original strict cutoff.

To reproduce a Seurat graph on fixed embeddings, use `options(fastsc.reference_graph = TRUE)` before `FastSC::fastsc_activate()`. This leaves `FindNeighbors` and `FindClusters` to Seurat and keeps other selected accelerators enabled. It applies only to the drop-in layer. Reuse the same inputs, seeds, versions and graph parameters for comparisons.

In Seurat drop-in mode, marker tests round each detection fraction to three decimals before filtering. Direct calls to `fastsc_find_markers()` and `fastsc_find_all_markers()` retain full-precision filtering. Single-column aggregation follows Seurat display names and factor order. Compound or ambiguous labels use Seurat. Native `fastsc_pseudobulk()` retains raw labels.

For repeatable neighbor graphs, set `options(fastsc.stable_neighbors = TRUE)` before analysis. This serializes HNSW insertion and keeps queries parallel. Indexing may take longer. Parallel insertion remains the default. Approximate neighbors, partitions and embeddings can vary across algorithms or environments. This release also preserves unmatched edges in asymmetric graphs and uses the original labels throughout small-cluster voting.

Check gene-level differences and cell calls separately from total counts with the PE engine. Abundant genes and ambiguous alignments can show substantial differences from the reference. Review outliers such as EEF1A1, RPL10, RPL41 and STEAP1B before interpreting them.

For `10x_5p_pe` with forward-strand `GeneFull_Ex50pAS`, FastSC can annotate both mapped mates independently, prefer transcript-compatible alignments and reconcile their gene sets. It excludes low-quality UMIs (any base below Q10) from molecular counts. This mode targets agreement with Cell Ranger 8 paired-end gene counting. Alignment, barcode correction and cell calling can still differ. The default R2 mode and stock STAR command remain available unchanged.

On Linux x86-64 with AVX2, download the [STAR 2.7.11b source archive](https://github.com/alexdobin/STAR/archive/refs/tags/2.7.11b.tar.gz). The build needs GNU make, GCC/G++, zlib development files, xxd and patch. From the FastSC repository root, use a new build directory.

```sh
bash inst/patches/rebuild.sh STAR-2.7.11b.tar.gz build-pe 4
build-pe/STAR-2.7.11b-fastsc-pe --fastsc-pe-version
```

The same script is available after installation via `system.file("patches", "rebuild.sh", package="FastSC")`. Set `chemistry="10x_5p_pe"`, `pe_mate_rescue=TRUE` and `star_bin="build-pe/STAR-2.7.11b-fastsc-pe"` in `fastsc_starsolo()`. The shell equivalents are `--chemistry 10x_5p_pe --pe-mate-rescue --star-bin build-pe/STAR-2.7.11b-fastsc-pe`. A matching companion installed in the package's `exec` directory can be used without specifying the path. Missing or incompatible engines stop the run. Use a fresh output directory for each run. The wrapper records the engine checksum and protects prior matrices.

## v4.0.2 update notices

In interactive R, attaching FastSC or calling `fastsc_init()` or `FastSC::fastsc_activate()` with its default verbosity schedules an idle-time check of the latest public GitHub release. Only a newer stable version triggers a message. The request sends no analysis data, file names or installed version. FastSC never installs an update or restarts the session.

Successful checks are cached for 24 hours. Scripts, batch jobs and CI skip the check. Network failures and missing optional packages (`later`, `curl`, `jsonlite`) are silent. To opt out, set `options(fastsc.check_updates = FALSE)` before loading FastSC, or set `FASTSC_CHECK_UPDATES=0` before starting R.

## v4.0.1 compatibility fixes

This patch reduces rounding error in SCT residual variance on platforms where `long double` has the same precision as `double`. Unix RDS pipes now launch external codecs with `posix_spawn` and check their exit status. The serialization tests compare `ascii = NA` against the running version of `base::saveRDS()`, including errors. The patch also updates argument documentation and CI dependencies.

The performance results below cover v4.0.0 and earlier releases.

## What Is New in v4.0.0? (3 Lossless Exact Engines: OpenMP TRLM UMAP Spectral Init + Native CSR Exact Traag Leiden + Single-File Self-Indexed Standard Gzip RDS)

The v4.0.0 benchmarks cover UMAP spectral initialization, Leiden clustering and single-file RDS I/O. See the individual accuracy metrics in the tables below.

* **Module A — OpenMP Exact Fuzzy Simplicial Set & Thick-Restart Lanczos UMAP Spectral Init (`src/fastsc_spectral.cpp`)**:
  * Builds the exact McInnes 2018 / `uwot` fuzzy simplicial set in OpenMP C++17 (`max |diff| = 0.000e+00` vs `uwot::fuzzy_simplicial_set`, fixing float32 cosine self-distance rounding noise) and solves the normalized Laplacian $L = I - D^{-1/2} W D^{-1/2}$ via multi-threaded Thick-Restart Lanczos with analytic deflation of the trivial eigenvector $v_0 \propto D^{1/2}\mathbf{1}$ and explicit residual check ($\|Lv_k - \lambda_k v_k\|_2 < 10^{-5}$), then hands graph + spectral coordinates directly to `uwot::optimize_graph_layout()` with **exact `pow()`** (`approx_pow = FALSE`, `batch = TRUE`).
  * On **393,581 cells (`24T`)**: `fgraph` drops from `22.1 s → 2.15 s` (`10.3×`), spectral eigensolver drops from `169.1 s` (`RSpectra`) → `10.69 s` (`15.8×`), and end-to-end drop-in `RunUMAP` drops from **`1,280.7 s` (Vanilla Seurat) / `243.1 s` (v3.3.0) → `107.1 s` (`12.0×` vs Vanilla, `2.27×` vs v3.3.0)** with **higher global distance Spearman `r` (`0.5977` vs Vanilla `0.5469`)** and matched 30-NN preservation (`0.0521` vs `0.0544`).
* **Module B — Native C++17 OpenMP Shared-CSR Exact Traag (2019) Leiden (`src/fastsc_leiden.cpp`)**:
  * Shared immutable Level-0 CSR built directly from `dgCMatrix` / SNN edge lists (zero `igraph` construction, zero fork-after-OpenMP), strictly sequential monotonic Fast Local Moving (no graph-coloring divergence), deterministic parallel disjoint-coarse-community Refinement with stochastic $\beta$ sampling, deterministic parallel dual-partition Aggregation, multi-resolution OpenMP parallelism, and built-in exact Seurat `GroupSingletons`.
  * Guarantees **100% raw community connectivity (`0` disconnected communities)** and **bit-exact thread-count invariance (`1T == 24T`)** for both `"modularity"` and `"CPM"`.
  * On **393,581 cells (`24T`)**: 1-resolution (`0.5`) drops from **`315.05 s` (Vanilla Seurat) / `64.72 s` (v3.3.0) → `11.38 s` (`27.7×` vs Vanilla, `5.69×` vs v3.3.0)**; 3-resolution (`0.2, 0.5, 1.0`) drops from **`950.31 s` (Vanilla) / `71.82 s` (v3.3.0) → `16.92 s` (`56.2×` vs Vanilla, `4.24×` vs v3.3.0)**, with **higher modularity `Q(0.5) = 0.94473` vs Vanilla `0.94362`** and **`ARI = 0.9603`**!
* **Module C — Single-File Self-Indexed Standard Gzip RDS (`FSCG0001`, Zero Sidecar Files, `src/fastsc_io_rds.cpp`)**:
  * Embeds a tiny (~14–84 KB, `<0.002%` overhead) RFC 1952 compliant zero-byte empty gzip `FEXTRA` (`'F','S'`) index + 90-byte fixed tail locator (`FSCG0001`, FNV-1a + per-page CRC32 + live XDR header verification) inside a **100% standard `.rds` file**.
  * Verified **100% portable** with `gzip -t` (exit `0`) and vanilla `base::readRDS()` (`identical() == TRUE` on both R 4.3.3 and R 4.3.0 with **zero FastSC installed**!), while `FastSC::fast_readRDS()` reads slabs in parallel via `pread()` + SIMD `libdeflate` straight into pre-allocated R vectors overlapped with skeleton `R_Unserialize()`.
  * On **393,581-cell / 21.7 GB raw Seurat v5 (`4.87 GB` standard `.rds`, `cache = "never"`, ZERO sidecars)**: **`saveRDS` drops from `1,098.17 s` → `18.14 s` (`60.5×` vs Vanilla)**; **`readRDS` drops from `98.06 s` (Vanilla) / `54.74 s` (v3.3.0 `igzip`) → `7.28 s` (`13.5×` vs Vanilla, `7.52×` vs v3.3.0, `~3.0 GB/s` uncompressed directly into R!)**, `identical() == TRUE`!
* **Hardened v3.3.1 + v4.0.0 Quality Fixes**: Exact double-precision `FindMarkers`/`FindAllMarkers` rank engine, counts-only `AggregateExpression` fast path (`13.6×` on 393k cells, `0.0` error), and wholesale factor-column replacement in drop-in `FindClusters()` (eliminates silent `NA`s when overwriting an existing factor column with more clusters).

### Verified 3-Way Head-to-Head Benchmark: Vanilla vs FastSC v3.3.0 vs FastSC v4.0.0 (`24T`, `OPENBLAS_NUM_THREADS=1`, Isolated `Rscript --vanilla`)

#### A. Large-Scale Atlas Bottlenecks (`30,708 × 393,581` Cells, `21.7 GB` Raw / `4.87 GB` Standard `.rds`)

| Workflow Step (`393,581` Cells, 24T) | Vanilla (Base R / Seurat 5.4 / igraph / uwot / UCell) | FastSC v3.3.0 | **FastSC v4.0.0** | **v4.0 vs Vanilla** | **v4.0 vs v3.3.0** | **Quantitative Fidelity vs Vanilla** |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`saveRDS` (Single-File Standard Gzip)** | `1,098.17 s` *(18.3m)* | `18.63 s` | **`18.14 s`** | **`60.5×`** | `1.03×` | **`identical() == TRUE`**, `gzip -t = 0`, `FSCG0001` indexed |
| **`readRDS` (Single-File `.rds`, Zero Sidecar)** | `98.06 s` | `54.74 s` | **`7.28 s`** | **`13.5×`** | **`7.52×`** | **`identical() == TRUE`** (also verified via vanilla `base::readRDS()`) |
| **`FindClusters` Leiden 1-Res (`0.5`, iter=2)** | `315.05 s` *(5.3m)* | `64.72 s` | **`11.38 s`** | **`27.7×`** | **`5.69×`** | **`Q(0.5) = 0.94473` > `0.94362`**, `ARI = 0.9603`, **100% connected (`0` disc)** |
| **`FindClusters` Leiden 3-Res (`0.2/0.5/1.0`)** | `950.31 s` *(15.8m)* | `71.82 s` | **`16.92 s`** | **`56.2×`** | **`4.24×`** | **100% connected (`0` disc)**, thread-count deterministic (`1T == 24T`) |
| **`RunUMAP` (`k=30`, cosine, exact `pow()`)** | `1,280.71 s` *(21.3m)* | `243.09 s` | **`107.14 s`** | **`12.0×`** | **`2.27×`** | `fgraph diff = 0`, spectral `res < 9e-6`, global `r = 0.5977` > `0.5469` |
| **`UCell` (20 Signatures, 8T Vanilla vs 24T)** | `956.08 s` *(15.9m)* | `4.56 s` | **`6.11 s`** | **`156.6×`** | `0.75×` | **`max \|diff\| = 0.000e+00`**, **`Pearson r = 1.0000000000`** |
| **`AggregateExpression` (Pseudobulk Counts)** | `34.45 s` | `7.31 s` | **`2.54 s`** | **`13.6×`** | **`2.88×`** | **`max \|diff\| = 0.000e+00`** (bit-exact integers) |
| **`FindMarkers` (2-Group, `logfc=0`, GSEA)** | `138.53 s` | `10.76 s` | **`10.38 s`** | **`13.3×`** | `1.04×` | **`max \|dFC\| = 4.60e-14`** (`r = 1.00000000`), `max \|dp\| = 1.41e-5` |
| **8-Step Total Wall Time** | **`4,871.37 s` (81.2 min)** | **`475.64 s` (7.9 min)** | **`179.89 s` (3.0 min)** | **`27.1×`** | **`2.64×`** | **Sum includes two clustering configurations** |

#### B. Full 10-Stage End-to-End Pipeline (`30,708 × 46,894` Cells, `3.60 GB` Raw / `760 MB` Standard `.rds`)

| Workflow Step (`46,894` Cells, 24T) | Vanilla | FastSC v3.3.0 | **FastSC v4.0.0** | **v4.0 vs Vanilla** | **v4.0 vs v3.3.0** | **Fidelity vs Vanilla** |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `saveRDS` (portable gzip) | `170.61 s` | `8.64 s` | **`3.83 s`** | **`44.6×`** | **`2.26×`** | `identical = TRUE`, `gzip -t = 0` |
| `readRDS` (portable `.rds`, zero sidecar) | `16.47 s` | `9.84 s` | **`2.75 s`** | **`6.0×`** | **`3.58×`** | `identical = TRUE` (R 4.3.3 & R 4.3.0) |
| `Norm + HVG(2000) + Scale + PCA(50)` | `98.56 s` | `2.86 s` | **`4.37 s`** | **`22.6×`** | — | **HVG = 100.0%**, PC1–10 `min \|r\| = 1.00000` |
| `Harmony` (10 iter, 25 batches) | `24.44 s` | `1.25 s` | **`1.57 s`** | **`15.6×`** | — | `iLISI 3.56 vs 3.38`, `cLISI 1.12 vs 1.14` |
| `FindNeighbors` (`k=20`) | `20.53 s` | `1.85 s` | **`2.54 s`** | **`8.1×`** | — | `20-NN` overlap `93.10%` vs Annoy |
| `Leiden` 1-Res (`0.5`, iter=10) | `23.05 s` | `9.24 s` | **`1.57 s`** | **`14.7×`** | **`5.88×`** | **`Q(0.5) = 0.86448` > `0.86329`**, 100% conn |
| `Leiden` 3-Res (`0.2/0.5/1.0`, iter=10) | `70.15 s` | `10.33 s` | **`2.68 s`** | **`26.2×`** | **`3.86×`** | **0 disconnected communities** |
| `RunUMAP` (`k=30`, cosine, exact `pow()`) | `103.68 s` | `11.25 s` | **`10.63 s`** | **`9.8×`** | `1.06×` | `30-NN 0.0638 > 0.0615`, `global r = 0.5696` |
| `FindAllMarkers` (`logfc=0`, 12 clusters) | `609.66 s` | `3.16 s` | **`3.38 s`** | **`180.4×`** | `0.94×` | **`max \|dFC\| = 2.98e-14`**, `r = 1.0000000` |
| `UCell` (20 signatures) | `189.84 s` | `0.39 s` | **`1.01 s`** | **`188.9×`** | — | **`max \|diff\| = 0.000e+00`**, `r = 1.00000000` |
| `AggregateExpression` (counts) | `5.04 s` | `0.80 s` | **`0.98 s`** | **`5.1×`** | — | **`max \|diff\| = 0.000e+00`** |
| **10-Step Full Pipeline Total** | **`1,332.02 s` (22.2m)** | **`59.60 s`** | **`35.30 s`** | **`37.7×`** | **`1.69×`** | **See individual metrics above** |

---

## What Is New in v3.3.0? (Sub-5s 3-Tier Verified RDS Cache + 95–100× Parallel Standard Gzip `saveRDS` + Live Progress Bars)

Building on v3.2.2's portable-by-default RDS architecture and GCC>=14 Linux `CXXABI_1.3.15` compatibility shim, **v3.3.0** unleashes full multi-core Xeon / AVX-512 + `/dev/shm` hardware bandwidth while keeping every primary `.rds` file **100% standard gzip (`1f 8b`) readable by vanilla `base::readRDS()` without FastSC** (208/208 unit tests passing):

* **Sub-5s Verified 3-Tier Sidecar Read Cache + Concurrent Overlap (`fast_readRDS` / `fastsc_build_cache`)**:
  * Checks **L1 `/dev/shm/FastSC_cache`** (RAM disk, 14+ GB/s, zero cold-NFS penalty) → **L2 `cache_dir`** (`~/.cache/FastSC`) → **L3 shared sibling `<file>.fscr`** via `< 1 ms` 40-byte `FSCM0001` footer verification (`src_size + src_mtime + 128 KiB head+tail FNV-1a + checksum`). Source `.rds` files stay 100% untouched standard gzip; any edit/overwrite immediately invalidates stale cache and falls back cleanly.
  * **Zero-Copy Concurrent Overlap**: Decompresses large slabs (`20+ GB`) via `pread()` + `T-1` OpenMP workers directly into pre-allocated R vectors **concurrently** while the R main thread runs `R_Unserialize()` on the lightweight skeleton (`R_ToplevelExec` safe). Real-world **393k-cell / 20.25 GB RAM** PDAC master `.rds` (5.24 GB gzip) read time drops from **`~85 s` → `3.11–3.60 s` (`23.6–27.3×` faster than `igzip` pipe, `>55×` faster than `base::readRDS`)**; loading all 3 PDAC objects (`25.5 GB` RAM) drops from **`104.1 s` → `4.71 s` (`22.1×`)**!
  * Even **without** any sidecar (`cache = "never"`), the new C++ 4 MiB streaming pipe reader (`fast_read_pipe_rds_cpp`) cuts standard gzip reading from **`~85 s` → `42.36 s` (`2.0×`)** with live `%` and ETA.
* **95–100× Parallel Standard Gzip `fast_saveRDS(format = "gzip")`**:
  * New **Direct-XDR + Single-Pass OpenMP SIMD `memchr` Sentinel Splicer + `libdeflate` Multi-Member RFC 1952 Gzip Writer**: Extracts zero-attribute large atomic vectors (`>= 1 MiB`) into typed random-nonce sentinels, serializes the lightweight shadow in `~0.25–1.4 s`, scans for all sentinels in **~2–14 ms** in parallel, and streams double-buffered 4 MiB AVX-512 byte-swapped `libdeflate` gzip members across 32–48 cores.
  * Real-world head-to-head vs `base::saveRDS(..., compress = "gzip")`: **3.56 GB CAF Seurat v5** drops from **`207.12 s` → `2.18 s` (`95.0×` faster!)**; **20.25 GB Master Seurat v5 (`30,708 × 393,581`, 885M non-zeros)** saves standard `4.54 GB` gzip in **`11.32 s` on HDD / `12.38 s` on `/dev/shm` (`~100×` faster!)** — verified **100% bit-exact (`identical() == TRUE`)** by zero-FastSC `Rscript --vanilla` `base::readRDS()`!
* **Lock-Free OpenMP-Safe Dual-Mode Progress Bars (`fastsc_set_progress(TRUE)`)**:
  * Interactive RStudio Console / TTY renders crisp in-place `\r` progress bars (`%`, MB/GB, throughput, elapsed, ETA) without corrupting output; non-interactive redirected logs automatically switch to clean milestone lines (zero `\r` garbage). Enabled across RDS I/O, Wilcoxon markers, UCell/AddModuleScore, Pseudobulk, Gene Cor, Zero-Dense PCA, FastHarmony2, SNN/Louvain, 10X batch loading, and Doublet detection.
* **Linux GCC>=14 ABI Compatibility (`CXXABI_1.3.15` Shim)**: Compiled libraries automatically wrap `__cxa_call_terminate` so a single shared `FastSC.so` built under conda GCC 14/15 loads seamlessly inside older RStudio Server `libstdc++.so.6.0.30` environments.

## What Is New in v3.2.1? (Real-World Audit Upgrades + Native C++ Louvain + Universal Safe `saveRDS`)

Following an independent 5-battlefield real-world multi-platform cohort audit (up to **434,917 cells / 47 samples**), **v3.2.1** introduces major engine upgrades and hardens every edge case (173/173 unit tests passing):

* **Native C++17 OpenMP CSR Louvain (`FindClusters(algorithm = 1)` & `fastsc_integrate_cluster_umap`)**: Zero-copy CSR directly on `dgCMatrix` with Traag active-queue multi-level coarsening and parallel multi-start max-modularity selection. Real-world speedup vs single-threaded `igraph::cluster_louvain`: **`15.6×` on 56k cells (`12.68 s → 0.81 s`, modularity `Q: 0.9444 → 0.9448`)** and **`20.9×` on 435k cells (`187.17 s → 8.95 s`, modularity `Q: 0.9233 → 0.9240`)**!
* **Higher-Precision Randomized PCA (`q_iter = 5, oversample = 30`)**: Tightens 30-PC maximum subspace angle vs exact Seurat SVD from `16.20° → 0.79°` (`min |r|: 0.9266 → 0.99993`, top-10 angle `0.0002°`) in just `1.23 s` (`34.4×` faster than Seurat).
* **Universal Safe `saveRDS()` Default + Opt-In 92× FSCR v2**: Drop-in `saveRDS(obj, f)` now defaults to **universal standard gzip (`1f 8b`) accelerated via `pigz`/`igzip` (`10.8×` faster than `base::saveRDS`, 100% readable by `base::readRDS()` on any machine)** so files are never locked out; pass `saveRDS(obj, f, compress = "fastsc")` or `options(fastsc.saveRDS_format = "fastsc")` anytime for 40-core zero-copy **FSCR v2 (`92.5×` save / `14–17×` read)**.
* **Cell-Parallel Pseudobulk (`AggregateExpression` / `fastsc_pseudobulk`)**: Adds OpenMP cell-level parallelism for coarse groupings (`1.65×–2.25×` additional speedup on 56k–435k cells, exact `0.0` error).
* **Hardened Real-World Fixes**: Fixed `AggregateExpression(group.by = "ident")` alignment on `split()` Seurat v5 objects; fixed row remapping on unjoined multi-layer `Assay5` with disjoint gene sets; fixed `Read10X(gene.column = 1)` preserving dotted gene symbols (`AL627309.1`, `AC004556.1`); fixed `NA` handling in `FindAllMarkers` / `fastsc_doublet` and `min.cells.group` filtering; added auto-discovery of conda `STAR-avx2` and `--barcode-suffix` (e.g., `"-1"`) to `fastsc_align.sh` / `fastsc_starsolo()`.

### Core v3.2 Upstream + Downstream Architecture

1. **Full-Pipeline Transparent Drop-In (13 Families / 14 Functions, `fastsc_activate()`)**: Covers `Read10X`, `RunPCA`, `RunHarmony`, `FindNeighbors` (shared KNN cache), `FindClusters`, `RunUMAP`, `FindMarkers`, `FindAllMarkers`, `AddModuleScore`, `AddModuleScore_UCell` / `ScoreSignatures_UCell`, `AggregateExpression`, `readRDS`, and `saveRDS` — all with automatic safe fallback to native Seurat/Harmony/UCell/base R on unsupported options.
2. **Dual-Track RDS Engine (`fast_saveRDS` / `fast_readRDS`)**: Universal `pigz`/`igzip`-accelerated standard gzip (`1f 8b`, default in drop-in `saveRDS()`) **plus** 100% CRAN Public C API **FSCR v2** zero-copy slab-parallel `zstd` engine (`compress = "fastsc"` or `fast_saveRDS()`): up to **`92–95×` faster save** and **`14–17×` faster read** with **`identical() == TRUE`**.
3. **Parallel 10X / Nested-ZIP Reader + Zero-Table Cross-Reference ENSG Rescue (`fastsc_read_10x` / `fastsc_read_10x_batch`)**: Direct `libdeflate`/zlib C++ streaming of `matrix.mtx.gz` and nested `.zip` archives with inline QC (`nCount`/`nFeature`/`%MT`/`%RB`/`%HB`) and automatic Ensembl-ID unification (`gene_align = "auto"`). Exact `0.0` numerical error vs `Seurat::Read10X`, reading & merging **44 samples (517k raw → 434k QC cells, 969M non-zeros) in `51.16 s`** at 12T while automatically rescuing **+12,907 renamed genes** across GRCh38-2020-A and GRCh38-2024-A (e.g., `ENSG00000184584: STING1 <-> TMEM173`).
4. **Zero-Copy SIMD IVF-Flat Doublet Detection (`fastsc_doublet`)**: Native C++ zero-dense Scrublet (+ optional `hybrid` mode) operating directly on column slices with zero matrix copy. Benchmarks on **36,645 full cells** vs Python `scanpy.pp.scrublet`: **Pearson `r = 0.9724`, Spearman `rho = 0.9678`, AUROC = `0.9969`**, zero over-calling on high-UMI macrophage large-singlet negative controls, and **44 samples finished in `27.78 s` at 12T (`249×` faster than scanpy)**!
5. **CellRanger-8-Matched STARsolo Upstream Aligner + Guarded `/dev/shm` Staging (`fastsc_starsolo` / `inst/scripts/fastsc_align.sh`)**: Validated head-to-head across 5 aligner pipelines on **739M real 10X 5' v2 FASTQ reads** against CellRanger 8.0.1 (`286.9 min`, `112.3 GB` RAM). Default `10x_5p_r2` finishes in **`45.4 min` (`6.3×` at 16T vs CR8 24T, `30 GB` RAM)** with **Cell Jaccard `0.9966`**, **`log1p` Pseudobulk `r = 0.9972` (CPM `r = 0.9990`)**, and **all 10 key marker genes within `<2.5%` (`max |log2FC| = 0.035`)** — while pseudo-aligners (`piscem` / `kallisto`) were rejected on quantitative evidence (`+31%` to `+34%` bias on `INS` and missing `EmptyDrops_CR`).

---

## 1. Installation & Deployment Verification

### Step 1: Install in 1 Line in R
```r
# install.packages("remotes")
remotes::install_github("benweilu316/FastSC")
```

| OS | C++17 / OpenMP Compiler Requirement | Optional Native Libraries (`configure` auto-detects) |
| :--- | :--- | :--- |
| **Linux (Workstation / HPC)** | Standard `g++` (already present on nearly all Linux servers) | `libzstd-dev` & `libdeflate-dev` (or conda `zstd` + `libdeflate`) for 17–95× FSCR v2 RDS & 7× 10X gzip I/O; falls back seamlessly to zlib/gzip if absent |
| **Windows** | Install [Rtools](https://cran.r-project.org/bin/windows/Rtools/) matching your R version | Built-in zlib/R fallback works out of the box (note: use `compress = "gzip"` when sharing `.rds` files from Linux ZSTD to Windows) |
| **macOS** | `xcode-select --install` (plus `brew install libomp` for OpenMP) | `brew install zstd libdeflate` |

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
# [FastSC v3.2.1] Drop-in=ON | Threads: latency=40T / compute=24T (BLAS=1) | FSCR v2 (zstd)=YES | Functions (14): Read10X, RunPCA, RunHarmony, FindNeighbors, FindClusters, RunUMAP, FindMarkers, FindAllMarkers, AddModuleScore, AddModuleScore_UCell, ScoreSignatures_UCell, AggregateExpression, readRDS, saveRDS
```

---

## 2. Two Ways to Use (Seamless Seurat Integration)

### Mode A: Zero-Code-Change Full-Pipeline Drop-In (`fastsc_activate()`)

Want your existing `Seurat` / `harmony` / `UCell` scripts to accelerate from raw matrix loading all the way to RDS saving **without rewriting a single analysis line**? Add **2 lines** anywhere at the top (works whether placed **before** or **after** `library(Seurat)`):

```r
library(FastSC)
fastsc_activate()      # Auto-accelerates all 13 families (14 functions) + locks BLAS=1!

library(Seurat)        # Your existing workflow below needs ZERO edits:

# 1. Parallel 10X Matrix Loading -> 5-7x faster, 0.0 numerical diff
counts <- Read10X("path/to/filtered_feature_bc_matrix")
obj <- CreateSeuratObject(counts)
obj <- NormalizeData(obj) |> FindVariableFeatures() |> ScaleData(vars.to.regress = "percent.mt")

# 2. Zero-Dense PCA + Harmony + Shared-KNN Neighbors/Clusters/UMAP
obj <- RunPCA(obj, npcs = 40)
obj <- RunHarmony(obj, group.by.vars = "orig.ident", reduction.use = "pca")
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:30)   # Caches 40T HNSW-KNN
obj <- FindClusters(obj, resolution = 0.5)                    # Native C++17 OpenMP CSR Louvain (16-21x!)
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:30)       # Reuses cached KNN!

# 3. Full-genome GSEA FindMarkers & All-Cluster Markers -> 20x–263x faster
deg <- FindMarkers(obj, ident.1 = "Tumor", ident.2 = "Normal", logfc.threshold = 0, min.pct = 0)
all_mk <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)

# 4. Gene-set scoring -> 87x (AddModuleScore) / 937x (bit-exact UCell, 0.000e+00 error!)
obj <- AddModuleScore(obj, features = list(c("CD3D", "CD3E", "CD8A")), name = "Tcell")
obj <- AddModuleScore_UCell(obj, features = list(Exh = c("PDCD1", "LAG3", "TOX", "TCF7-")))

# 5. Pseudobulk aggregation -> cell-parallel OpenMP, zero JoinLayers(), bit-exact integer counts
pb <- AggregateExpression(obj, assays = "RNA", group.by = "orig.ident", return.seurat = FALSE)

# 6. Dual-Track Fast RDS Save/Load -> universal gzip default + opt-in 92x FSCR v2!
saveRDS(obj, "cohort_done.rds")                            # Universal standard gzip (10.8x faster, base::readRDS readable!)
saveRDS(obj, "atlas_fast.rds", compress = "fastsc")        # Opt-in 40-core FSCR v2 (92.5x save / 14-17x read, identical()==TRUE!)

# Optional: turn off at any time to restore original Seurat / Harmony / UCell / base R
# fastsc_deactivate()
```

**Built-in Safety & Automatic Fallback:**
* `fastsc_activate()` attaches a reversible `"FastSC:dropin"` layer right at position 2 (after `.GlobalEnv`) and registers package-load hooks (`SeuratObject`, `Seurat`, `harmony`, `UCell`) so it stays active regardless of load order.
* Whenever a script passes an unsupported option (e.g., `test.use = "MAST"`, `SCT` / custom-scaled assays, `latent.vars`, `storeRanks = TRUE`, `return.seurat = TRUE`, or `compress = "gzip"`), FastSC **transparently hands the call back to the original native function** with zero breakage.

| # | Auto-Accelerated Function | Drop-In Scope | Automatic Fallback Triggers |
| :---: | :--- | :--- | :--- |
| 1 | `Read10X()` | Single-dir `libdeflate`/zlib parallel reader, exact `0.0` diff, supports `unique.features` & `strip.suffix` | Multiple dirs, non-default column indices, missing `Gene Expression` structure |
| 2 | `RunPCA()` | Zero-dense SVD (with exact FWL regression honoring prior `ScaleData(vars.to.regress)`) | `SCT`/`integrated` assays, custom `weight.by.var`, non-standard `features` |
| 3 | `RunHarmony()` | Native Schur-complement FastHarmony2 (both Seurat & matrix signatures, v0.1/v1 & v2 args) | Unrecognized custom object signatures |
| 4 | `FindNeighbors()` | 40T HNSW-KNN + exact Jaccard SNN; caches KNN for zero-redundant reuse in `RunUMAP()` | `compute.SNN = FALSE`, `return.neighbor = TRUE`, non-default `nn.method`/`annoy.metric` |
| 5 | `FindClusters()` | Native C++17 OpenMP CSR Louvain (`16–21×`, higher modularity `Q`) & parallel C-igraph Leiden matching Seurat 5.4 | Unsupported `algorithm` / `method` or custom `modularity.fxn` |
| 6 | `RunUMAP()` | Reuses cached KNN from `FindNeighbors()` + multithreaded `uwot` SGD (cosine/euclidean) | `umap.method != "uwot"`, `features` input, `return.model = TRUE`, `n.components != 2` |
| 7 | `FindMarkers()` | Exact Wilcoxon (`logfc=0, min.pct=0` GSEA ready), multi-layer Seurat v5/v4 (auto gene-row remap), adds `log10_p_val` | `test.use != "wilcox"`, `SCT`/`integrated`/custom `scale.factor`, `latent.vars`, `subset.ident`, `reduction` |
| 8 | `FindAllMarkers()` | Exact 1-vs-Rest Wilcoxon (safe `NA` skip & `min.cells.group`), standard 7-column Seurat `data.frame` | `test.use != "wilcox"`, `SCT`/`integrated`/custom `scale.factor`, `latent.vars`, `node` |
| 9 | `AddModuleScore()` | Exact Seurat `<name>1, <name>2, ...` metadata columns | `SCT`/custom `scale.factor`, custom `pool`, `k = TRUE`, `search = TRUE` |
| 10 | `AddModuleScore_UCell()` / `ScoreSignatures_UCell()` | Bit-exact `0.000e+00` error vs `UCell 2.6.2` (`+`/`-` markers, missing genes, `ncores`/`BPPARAM`) | `storeRanks = TRUE`, non-`"data"`/`"counts"` slot/layer |
| 11 | `AggregateExpression()` | Cell-parallel OpenMP bit-exact integer counts (safe `split()` cell alignment), Seurat v4 `slot` & v5 `layer` | `return.seurat = TRUE`, multiple assays, `add.ident`, non-`"counts"` slot/layer |
| 12 | `readRDS()` | Auto-detects FSCR v2/v1 (40T parallel), `zstd`, legacy `gzip` (`igzip`/`pigz`), and raw RDS | Non-file connections or `refhook` specified |
| 13 | `saveRDS()` | Defaults to universal `pigz`/`igzip` standard gzip (`10.8×`, `base::readRDS` readable); opt-in `compress = "fastsc"` or `options(fastsc.saveRDS_format = "fastsc")` for `92.5×` FSCR v2 | Explicit `compress = "bzip2"|"xz"|FALSE`, `ascii = TRUE`, or connection targets |

<details>
<summary><strong>Optional: Machine-Wide "Deploy Once, Auto-Enable in Every R Session" (<code>~/.Rprofile</code>)</strong></summary>

Append this block to `~/.Rprofile` (or system `Rprofile.site`) so every R / RStudio / `Rscript` session starts pre-accelerated (set `FASTSC_DISABLE=1` in the environment to bypass):
```r
local({
  if (!identical(Sys.getenv("FASTSC_DISABLE", unset = "0"), "1") &&
      requireNamespace("FastSC", quietly = TRUE)) {
    tryCatch(
      suppressPackageStartupMessages(FastSC::fastsc_activate(verbose = interactive())),
      error = function(e) NULL
    )
  }
})
```
</details>

---

### Mode B: Upstream Power Tools & Million-Cell Zero-Dense Pipeline

```r
library(Seurat)
library(FastSC)
fastsc_activate()

# 0. Upstream CellRanger-8-Matched STARsolo Alignment (Linux, 10x_5p_r2 default -> 6.3x faster, 0.9966 Jaccard!)
fastsc_starsolo(
  sample_id  = "SAMPLE_01",
  r1         = "SAMPLE_01_R1.fastq.gz",
  r2         = "SAMPLE_01_R2.fastq.gz",
  genome_dir = "/path/to/star_index_GRCh38",
  whitelist  = "/path/to/737K-august-2016.txt",
  out_dir    = "aligned/SAMPLE_01",
  chemistry  = "10x_5p_r2"       # Default: 10x_5p_r2 | also supports 10x_5p_pe, 10x_3p_v3/v2/v4
)

# 1. Batch-Read 44+ 10X Dirs / Nested ZIPs + Auto ENSG Unification + Inline QC
batch <- fastsc_read_10x_batch(
  paths       = sample_paths,    # Mixes directories and nested .zip archives seamlessly!
  sample_ids  = sample_names,
  gene_align  = "auto",          # Rescues cross-reference renames (e.g., STING1 <-> TMEM173) via Ensembl ID
  join        = "intersect",     # "union" or "intersect"
  min_genes   = 200L,
  max_pct_mt  = 20.0
)

# 2. Zero-Copy Per-Sample SIMD Doublet Detection (249x faster than scanpy, r = 0.972 / AUROC = 0.997!)
dbl <- fastsc_doublet(
  batch$counts,
  batch_var = batch$meta$sample_id,
  method    = "scrublet"         # Default: exact zero-dense Scrublet ("hybrid" optional)
)

# 3. All-in-One Zero-Dense SCT + FWL vars.to.regress + FastHarmony2 + Leiden + UMAP (1M+ cells!)
obj <- fast_findcluster(
  scRNA           = obj,
  mode            = "sct",
  vars.to.regress = c("percent.mt"),
  n_hvg           = 2000L,
  pc.num          = 1:40,
  harmony         = TRUE,
  batch_var       = "orig.ident",
  resolution      = c(0.2, 0.5, 1.0),
  cluster_alg     = "leiden"
)

# 4. Underflow-proof GSEA FindMarkers, Zero-Dense Spearman Cor & scIB LISI
deg    <- fastsc_find_markers(obj, ident.1 = "Tumor", ident.2 = "Normal", logfc.threshold = 0, min.pct = 0)
cor_df <- fastsc_gene_cor(obj, target = "EPCAM", method = "spearman")
lisi   <- fastsc_lisi(SeuratObject::Embeddings(obj, "harmony"), obj@meta.data, c("orig.ident", "cell_type"))

# 5. FSCR v2 Zero-Copy Slab-Parallel RDS (94.9x save / 17.0x read on 2.7 GB Seurat v5!)
fast_saveRDS(obj, "atlas_integrated.rds")
obj <- fast_readRDS("atlas_integrated.rds")
```

---

## Core Algorithmic Innovations

1. **Zero-Dense Sparse + Low-Rank SVD (`fastsc_norm_hvg_pca`)**: Represents LogNormalize+Scale or analytical NB Pearson residuals (Lause, Berens & Kobak, 2021) implicitly as $A = U_{\text{base}} V_{\text{cell}}^\top + \Delta_{\text{sparse}}$ ($R \le 12$), solving randomized SVD with pure-C++ double-precision **CholeskyQR2** (zero OpenBLAS inside OpenMP) and returning exact leverage scores for free.
2. **Zero-Dense Exact Covariate Regression via Frisch–Waugh–Lovell (`vars.to.regress`)**: Projects out technical covariates (`percent.mt`, cell cycle, `nFeature_RNA`) in low-rank space with **0 bytes of dense allocation**, matching dense `lm()$residuals + SVD` to canonical correlation **`0.999939`** while reducing covariate correlation to **`1.1e-8`**.
3. **Native OpenMP Schur-Complement FastHarmony2 (`fastsc_harmony`)**: Eliminates per-cluster $O(B^3)$ dense inversions via a cancellation-free closed-form $O(B)$ Schur-complement solver with Harmony2 dynamic regularization ($\lambda_{kb} = \max(\lambda_{\min}, \alpha E_{kb})$) and automatic batch pruning — integrating **1.18M cells × 165 samples in `21.4 s` (`58.6×` faster than `harmony 2.0.4`)**.
4. **FSCR v2 Zero-Copy Slab-Parallel Binary RDS (`fastsc_io_rds.cpp`)**: Uses 100% CRAN Public C API shadow-tree extraction (`Rf_shallow_duplicate` + `R_do_slot_assign`) to pull atomic vectors `>= 1 MiB` (e.g., `dgCMatrix @i/@x`, `scale.data`, embeddings) out of the single-threaded R serialization stream into thread-local OpenMP `zstd` slabs; on read, pre-allocates final R vectors and decompresses 40-way in parallel straight into R heap memory (`identical() == TRUE`, zero mutation of original objects, full pointer deduplication & ALTREP safety).
5. **Zero-Copy SIMD IVF-Flat Doublet Engine & Parallel 10X/ZIP Reader (`fastsc_doublet.cpp` / `fastsc_io_10x.cpp`)**: Streams 10X `mtx.gz`/nested `.zip` via `libdeflate` with single-pass QC and zero-table Ensembl-ID canonicalization; runs exact Scrublet SVD via convex-combination implicit doublet synthesis and SIMD IVF-Flat kNN directly on per-sample column indices without slicing/copying matrices.
6. **Zero-Copy Downstream Suite & Heterogeneous Split-Track Scheduler**: Exact `FindMarkers` with Mills-ratio underflow-proof `log10_p_val`, bit-exact `UCell` (`0.000e+00` error, `937×`), bit-exact `Pseudobulk`, zero-dense tie-corrected `Spearman`, scIB `iLISI/cLISI`, plus automatic `OPENBLAS_NUM_THREADS=1` lock and physical-core (`compute`) vs logical-thread (`latency`) split tracks.

---

## Verified Benchmarks

Measured on a dual-socket Intel Xeon Gold 6126 server (24 physical cores / 48 logical threads, AVX-512, 755 GB RAM, Linux, R 4.3.3, GCC 15.2.0 `-O2/-O3 -fopenmp`).

### Table 1: Upstream & I/O Benchmarks (v3.2.0 New Modules — Independently Blind-Audited)

| Upstream / I/O Task (Real Human Cohorts) | Standard Baseline | Baseline | **FastSC v3.2.0** | **Speedup** | **Quality / Exactness Verification** |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **FSCR v2 Save (2.7 GB, 217k-cell Seurat v5)** | `base::saveRDS` (gzip) | `723.02 s` (`2.87 GB`) | **`7.62 s`** (L1) / **`11.65 s`** (L3, `2.37 GB`) @16T | **`94.9×`** / **`62.1×`** | **`identical() == TRUE`**, 99.44% in 22 zero-copy slabs |
| **FSCR v2 Read (2.7 GB, 217k-cell Seurat v5)** | `base::readRDS` (gzip) | `80.86 s` | **`4.75 s`** (L1) / **`5.12 s`** (L3) @16T | **`17.0×`** / **`15.8×`** | **`identical() == TRUE`**, auto-reads legacy gzip/zstd/v1 |
| **44-Sample 10X/ZIP Load + ENSG Align + QC** | `Seurat::Read10X` (per sample) | `58.43 s` (`PC2` 47k) | **`8.14 s`** (`PC2`) / **`51.16 s`** (all 44 smp, 434k cells, 12T) | **`7.2×`** | **`max_abs_diff = 0.0`**, rescues **+12,907** renamed genes (`STING1<->TMEM173` diff=0) |
| **44-Sample Zero-Copy Doublet (434k cells)** | Python `scanpy.pp.scrublet` | `6,919.1 s` (44 smp) | **`27.78 s`** (12T, all 44 smp; 47k `PC2` = `2.94 s`) | **`249.0×`** (`445×` on 47k) | 36,645 full cells vs scanpy: **`r = 0.9724`, `AUROC = 0.9969`**, 0 large-macrophage over-calling |
| **739M Reads 10X 5' FASTQ Align (`STARsolo R2`)** | `CellRanger 8.0.1` (24T) | `286.9 min` (`112.3 GB`) | **`45.4 min`** (`16T`, **`30.0 GB`** RAM) | **`6.3×`** *(~9.5× eq. 24T)* | **Cell Jaccard `0.9966`**, `log1p` PB **`r = 0.9972`**, 10 PDAC markers `max \|l2fc\| = 0.035` (<2.5%) |

<details>
<summary><strong>5-Way 739M-Read 10X 5' v2 Aligner Benchmark & Why Pseudo-Aligners Were Rejected</strong></summary>

All 4 candidate engines were evaluated on the exact same 370M paired-end (739M total, 44 GB gzip) human PDAC 10X 5' v2 FASTQ dataset using identical `GRCh38-2024-A` (38,606 genes) and `737K-august-2016.txt` whitelist at 16T against CellRanger 8.0.1 (`8,217` cells):

| Aligner | Wall Time (16T) | Peak RSS | Cell Jaccard | `log1p` PB r (Linear r) | 10-Marker `max \|log2FC\|` | `INS` Bias | Decision |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **STARsolo `10x_5p_r2` (Default)** | **`45.4 min`** (`6.3×`) | `30.0 GB` | **`0.9966`** | **`0.9972`** (`0.9878`) | **`0.035`** (`AXL`) | **`-0.02%`** | **Selected Default** |
| STARsolo `10x_5p_pe` | `80.2 min` (`3.6×`) | `30.0 GB` | `0.9936` | `0.9950` (`0.9874`) | `0.230` (`PRSS1`) | `-0.05%` | Optional PE mode |
| `piscem 0.14.2 + alevin-fry` | `18.0 min` (`15.9×`) | `3.6 GB` | `0.5484`* | `0.9823` (`0.7333`) | `0.420` (`INS`) | **`+33.8%`** | **Rejected (bias)** |
| `kallisto 0.52 + bustools` | `28.9 min` (`9.9×`) | `32.0 GB` | `0.5294`* | `0.9785` (`0.9572`) | `0.388` (`INS`) | **`+30.8%`** | **Rejected (bias)** |

*\*Pseudo-aligners lack native `EmptyDrops_CR`; quantitative correlations & marker biases were evaluated on all `8,217/8,217` shared CellRanger barcodes to isolate quantification accuracy from cell calling.*
</details>

### Table 2: Core Downstream Head-to-Head Exactness & Speedup (49,244 Cells × 36,601 Genes, 165 Samples)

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

### Table 3: Full Million-Cell Atlas End-to-End (1,181,518 Cells × 36,601 Genes, 2.86B Non-Zeros, 165 Samples)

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

---

## Multi-Backend Compatibility

All core FastSC engines accept:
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

All C++17/OpenMP computational kernels in `src/` (`fastsc_common.h`, `fastsc_prep_pca.cpp`, `fastsc_harmony.cpp`, `fastsc_graph_lisi.cpp`, `fastsc_markers.cpp`, `fastsc_downstream.cpp`, `fastsc_io_10x.cpp`, `fastsc_doublet.cpp`, `fastsc_io_rds.cpp`), the FSCR v2 shadow-tree slab serializer, the zero-dense Frisch–Waugh–Lovell low-rank covariate projection, the closed-form Schur-complement FastHarmony2 solver, the 13-family transparent drop-in layer (`R/activate.R`), and the guarded `/dev/shm` STARsolo scripts were **developed from scratch** for FastSC.

FastSC builds on foundational methodological literature and open-source infrastructure:
- **STARsolo / Analytical Pearson Residuals / Scrublet**: Dobin et al. (*Bioinformatics*, 2013; Kaminow et al., 2021); Lause, Berens & Kobak (*Genome Biology*, 2021); Wolock, Lopez & Klein (*Cell Systems*, 2019)
- **Randomized SVD & CholeskyQR2**: Halko, Martinsson & Tropp (*SIAM Review*, 2011); Yamamoto et al. (*ETNA*, 2015)
- **Harmony / Harmony2 & LISI / scIB**: Korsunsky et al. (*Nature Methods*, 2019); Luecken et al. (*Nature Methods*, 2022)
- **UCell Signature Scoring**: Andreatta & Carmona (*Comput. Struct. Biotechnol. J.*, 2021)
- **Downstream Ecosystem**: `Rcpp`, `RcppArmadillo`, `Matrix`, `RcppHNSW`, `igraph`, `uwot`, `RhpcBLASctl`, `SeuratObject`, `SingleCellExperiment`, `zstd`, and `libdeflate`.

---

## License

Released under the [MIT License](LICENSE).
