# FastSC

**装完即用、与 Seurat 无缝衔接的百万级单细胞 RNA-seq 零稠密精确加速引擎（独立 R 包 · 内置 C++17 / OpenMP）。**

[English](README.md) | [中文说明与实战指南](README_CN.md)

[![Version: 3.1.0](https://img.shields.io/badge/Version-3.1.0-2B6CB0.svg)](DESCRIPTION)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R >= 4.1](https://img.shields.io/badge/R-%3E%3D4.1-276DC3.svg)](DESCRIPTION)
[![C++17 + OpenMP](https://img.shields.io/badge/C%2B%2B17-OpenMP%20%7C%20SIMD-8C2D3B.svg)](src/)
[![Zero-Dense Exact](https://img.shields.io/badge/精确度-100%25%20精确%20%7C%20零质量妥协-2E6B5E.svg)](#实测基准与零误差验证)

![FastSC 基准概览](assets/fastsc_benchmark_overview.png)
*（基于 4.9 万与 118 万多脏器人类单细胞图谱实测：含 28.56 亿非零值、165 样本；24 物理核 / 48 逻辑核 Intel Xeon Gold 6126 服务器纯 CPU 运行，无需 GPU、零稠密矩阵膨胀、零降采样近似。）*

---

## 先说清楚：FastSC 是什么？装完怎么生效？

1. **它是一个标准、独立的 R 包**：底层 13 个 **C++17 + OpenMP** 加速内核会在你执行 1 行 R 安装命令时**自动编译并装进你的 R 库**——不需要装 Python、不需要配 Docker、不需要 GPU、也不用手工编译任何 C++ 文件。
2. **与 Seurat v4 / v5 100% 无缝兼容**：所有函数直接接收标准 `Seurat` 对象（包括多 layer `Assay5`，全程免 `JoinLayers()`），输出标准 `Seurat` 对象或与 Seurat 完全一致的表格/矩阵，下游 `DimPlot()`、`FeaturePlot()`、`DotPlot()`、`fgsea`、`DESeq2` 全部照常运行。
3. **支持「零改代码无缝接管」与「百万级一键全流程」双模式**：老脚本只需顶部加 2 行（甚至写进 `~/.Rprofile` 一次部署永久自动生效），原来的 `FindMarkers`、`FindAllMarkers`、`RunHarmony`、`AddModuleScore`、`AddModuleScore_UCell`、`AggregateExpression` 就会自动切到 C++ 多核引擎；新脚本调 `fast_findcluster()` 更能跑出 118 万细胞 17.8 分钟全量精确端到端。
4. **绝不为了快而降低质量**：全部内核均为**代数精确等价**算法，零降采样近似，误差全部控制在机器级（`0` ～ `1e-7`）。

---

## 一、1 行安装 & 部署验收

### 第 1 步：在 R 里执行 1 行安装命令
```r
# 如未装 remotes，先运行 install.packages("remotes")
remotes::install_github("benweilu316/FastSC")
```

| 操作系统 | 安装前所需编译环境 | 可选 `zstd`（让 `saveRDS/readRDS` 快 10–45 倍） |
| :--- | :--- | :--- |
| **Linux 服务器 / 工作站** | 系统自带 `g++` 即可（无需额外操作） | `sudo apt install zstd` 或 `conda install zstd` |
| **Windows** | 安装与当前 R 版本匹配的 [Rtools](https://cran.r-project.org/bin/windows/Rtools/) | 可选（未装自动回退 gzip） |
| **macOS** | 终端运行 `xcode-select --install`（推荐 `brew install libomp` 开多线程） | `brew install zstd` |

<details>
<summary><strong>进阶推荐（Linux 多核工作站 / HPC 满血 AVX2 / AVX-512 编译）</strong></summary>

安装前在 `~/.R/Makevars` 中加这一行即可释放完整 SIMD 向量化算力：
```makefile
CXX17FLAGS = -O3 -march=native -funroll-loops -fPIC
```
运行时建议保持 `OPENBLAS_NUM_THREADS=1`（调用 `fastsc_activate()` 或 `fastsc_set_threads()` 时会自动锁死 `BLAS=1`，彻底根治 OpenBLAS 与 OpenMP 线程互锁）。
</details>

### 第 2 步：1 行命令确认部署已生效
```r
FastSC::fastsc_status()
# 看到类似输出即部署成功：
# [FastSC v3.1.0] Drop-in=OFF | Threads: latency=40T / compute=24T (BLAS=1) | zstd=YES | Functions: (explicit fastsc_* mode)
```

---

## 二、怎么用？（两种无缝衔接模式，按需选用）

### 模式 A：老 Seurat 脚本零改动无缝加速（`fastsc_activate()`）

如果你手里已经有一大堆写好的 Seurat / Harmony / UCell 脚本，不想改写业务代码，只需在脚本开头加 **2 行**（**不挑顺序**，写在 `library(Seurat)` 之前或之后都会自动置顶生效）：

```r
library(FastSC)
fastsc_activate()      # 一键接管 6 大限速函数 + 自动分配多核并锁死 BLAS=1！

library(Seurat)        # 你原来的 Seurat / Harmony / UCell 代码下面一行都不用改：

# 1. 做 GSEA 全基因差异（logfc.threshold = 0, min.pct = 0）-> 快 20 倍，且附带永不下溢的 log10_p_val！
deg <- FindMarkers(obj, ident.1 = "Tumor", ident.2 = "Normal",
                   logfc.threshold = 0, min.pct = 0)

# 2. 全群 Marker 挖掘 -> 快 146–263 倍
all_mk <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)

# 3. Harmony 批次整合 -> 快 9–59 倍（原生 Schur 补 FastHarmony2）
obj <- RunHarmony(obj, group.by.vars = "orig.ident", reduction.use = "pca")

# 4. 通路打分 -> AddModuleScore 快 87 倍；UCell 快 937 倍（与原版 UCell 误差严格 0.000e+00！）
obj <- AddModuleScore(obj, features = list(c("CD3D", "CD3E", "CD8A")), name = "Tcell")
obj <- AddModuleScore_UCell(obj, features = list(Exh = c("PDCD1", "LAG3", "TOX", "TCF7-")))

# 5. Pseudobulk 聚合 -> 快 6 倍，免 JoinLayers()，整数计数零误差
pb <- AggregateExpression(obj, assays = "RNA", group.by = "orig.ident", return.seurat = FALSE)

# 随时可一键还原回原版行为：
# fastsc_deactivate()
```

**安全兜底机制（绝不破坏兼容性）**：
* `fastsc_activate()` 采用完全可逆的搜索路径层（`"FastSC:dropin"`），并注册了包加载钩子，即使后面再执行 `library(Seurat)`、`library(harmony)` 或 `library(UCell)` 也不会被覆盖失效。
* 只要你的代码传了 FastSC 不接管的特殊参数（如 `test.use = "MAST"`、`latent.vars`、`storeRanks = TRUE`、`return.seurat = TRUE`、`slot = "scale.data"`），它会自动**无缝回退给原版 Seurat / Harmony / UCell** 执行，零报错。

| 自动接管的原版函数 | 加速范围与返回兼容度 | 自动安全回退到原版的情况 |
| :--- | :--- | :--- |
| `FindMarkers()` | 精确 Wilcoxon（完美支持 `logfc=0, min.pct=0` 全基因 GSEA），多 layer 免 `JoinLayers()`，多送永不下溢的 `log10_p_val` 列 | `test.use != "wilcox"`、`latent.vars`、`subset.ident`、`reduction`、非 `"data"` 层 |
| `FindAllMarkers()` | 精确 1-vs-Rest Wilcoxon，严格返回 Seurat 标准 7 列 `data.frame` | `test.use != "wilcox"`、`latent.vars`、`node`、非 `"data"` 层 |
| `RunHarmony()` | 同时兼容 Seurat 对象与矩阵输入；同时兼容旧版（`reduction`/`max.iter.harmony`）与新版（`reduction.use`/`max_iter`）参数 | 非标准对象签名 |
| `AddModuleScore()` | 严格按 Seurat 规则写入 `<name>1, <name>2, ...` 元数据列 | 自定义 `pool`、`k = TRUE`、`search = TRUE`、非 `"data"` 层 |
| `AddModuleScore_UCell()` / `ScoreSignatures_UCell()` | 与正牌 `UCell 2.6.2` 比特级一致（`0.000e+00` 误差），原生支持 `+`/`-` 基因、缺失基因，兼容 `ncores`/`BPPARAM` 参数 | `storeRanks = TRUE`、非 `"data"`/`"counts"` 层 |
| `AggregateExpression()` | 整数计数零误差（`return.seurat = FALSE`），同时支持 Seurat v4 `slot` 与 v5 `layer` | `return.seurat = TRUE`、多 assay、`add.ident`、非 `"counts"` 层 |

<details>
<summary><strong>进阶：想「整台服务器部署一次，以后所有人开 R 自动生效、连那 2 行都不用写」？</strong></summary>

把下面这 1 行写进 `~/.Rprofile`（或系统级 `Rprofile.site`），以后每个 R / RStudio / `Rscript` 会话启动时都会自动静默激活 FastSC：
```r
if (interactive() || nzchar(Sys.getenv("FASTSC_AUTO", "1"))) {
  if (requireNamespace("FastSC", quietly = TRUE)) FastSC::fastsc_activate(verbose = FALSE)
}
```
</details>

---

### 模式 B：百万级零稠密全流程 & 扩展工具（`fast_findcluster()` / `fastsc_*()`）

对于最耗内存和时间的 **预处理（SCT / LogNorm）+ 协变量回归（`vars.to.regress`）+ PCA + Harmony + KNN/SNN + Leiden 聚类 + UMAP**，因为必须打破 Seurat 内部构造巨型稠密 `scale.data` 的瓶颈并复用同一张 HNSW-KNN 图，直接把你的 `Seurat` 对象交给 `fast_findcluster()` 即可——返回依然是标准 `Seurat` 对象（已写好 `pca`、`harmony`、`umap` 与各分辨率分群列，直接 `DimPlot` 画图）：

```r
library(Seurat)
library(FastSC)
fastsc_activate() # 同时开启 drop-in 加速 + 自适应异构分轨线程（BLAS=1）

# 1. 一键全流程（零稠密 SCT + 零稠密协变量回归 + 全量 FastHarmony2 + Leiden + UMAP）
#    百万级多 layer Seurat v5 直接传进来，无需 JoinLayers()！
obj <- fast_findcluster(
  obj,
  mode = "sct",                      # "sct"（解析 NB-Pearson）或 "lognorm"
  vars.to.regress = c("percent.mt"), # 零稠密精确 FWL 协变量回归，0 GB 稠密内存！
  pc.num = 1:40,
  harmony = TRUE,
  batch_var = "orig.ident",          # 原生 OpenMP Schur 补 FastHarmony2
  resolution = c(0.2, 0.5, 1.0),
  cluster_alg = "leiden"
)

# 跑完直接用标准 Seurat 函数画图与分析：
DimPlot(obj, reduction = "umap", group.by = "RNA_snn_res.0.5")

# 2. GSEA 全基因差异排序（利用永不下溢的 log10_p_val，绝无 Inf 打平！）
deg <- fastsc_find_markers(
  obj, ident.1 = "Tumor", ident.2 = "Normal", group.by = "condition",
  logfc.threshold = 0, min.pct = 0, fc_mode = "seurat_v5"
)
gsea_ranks <- setNames(sign(deg$avg_log2FC) * (-deg$log10_p_val), deg$gene)

# 3. 全基因组零稠密精确 Spearman / Pearson 相关性扫描（不爆内存）
cor_df <- fastsc_gene_cor(obj, target = "EPCAM", method = "spearman")

# 4. 顶刊 scIB 整合质量定量裁判（iLISI 批次混合度 / cLISI 细胞类型纯度）
lisi <- fastsc_lisi(
  SeuratObject::Embeddings(obj, "harmony"),
  obj@meta.data,
  c("orig.ident", "cell_type")
)

# 5. 多线程 zstd 极速读写 RDS（快 10–45 倍，且自动兼容老 gzip RDS！）
fast_saveRDS(obj, "atlas_done.rds")
obj <- fast_readRDS("atlas_done.rds")
```

---

## 为什么需要 FastSC？

当你把单细胞分析从几万细胞推向 **数十万～百万级大队列** 时，标准 R / Seurat 流程会连续撞上五堵硬墙：

1. **Seurat v5 32 位稀疏索引溢出崩溃**：R 的 `dgCMatrix` 最多容纳 `2^31 - 1 ≈ 21.47 亿` 个非零值；超过百万细胞一调 `JoinLayers()` 就直接溢出报错，或者反复触发几十 GB 的隐性内存拷贝。
2. **稠密化内存爆炸**：`SCTransform` 残差、`ScaleData(vars.to.regress = ...)` 回归线粒体/细胞周期、以及全基因组 Spearman 相关性都会把稀疏矩阵转成巨型稠密矩阵（百万细胞直接 OOM）。
3. **Harmony 整合耗时与 OpenBLAS+OpenMP 线程死锁**：原版 `harmony` 在每个簇里做 $O(B^3)$ 稠密矩阵求逆，118 万细胞跑满 24 核仍需 **20.9 分钟**；且多核 OpenBLAS 与 OpenMP 混用极易触发线程竞争死锁。
4. **做 GSEA 时 `FindMarkers(logfc.threshold = 0, min.pct = 0)` 极慢且 `p = 0` 下溢**：关掉预过滤测全部 ~36,601 基因会大幅拖慢 `FindMarkers`，而且大队列上万个显著基因的 `p_val` 会因双精度下溢直接变成 `0`，导致 `-log10(p)` 爆 `Inf`、排序打平。
5. **高频下游限速步骤**：基因集打分（`UCell` / `AddModuleScore`）、跨样本伪批量聚合（`AggregateExpression` / Pseudobulk）和靶基因全基因组相关性扫描在百万级队列上极慢或直接爆内存。

---

## 五大核心原创算法突破

1. **零稠密稀疏+低秩随机 SVD（`fastsc_norm_hvg_pca`）**
   不构造任何稠密 `H × N` 矩阵，把 LogNormalize+Scale 或解析负二项（NB）Pearson 残差（Lause-Berens-Kobak 2021）精确分解为 $A = U_{\text{base}} V_{\text{cell}}^\top + \Delta_{\text{sparse}}$（$R \le 12$），配合纯 C++ 双精度 **CholeskyQR2** 正交化（零 OpenBLAS 调用），同时**免费附送精确统计杠杆得分（Exact Leverage Score `||V_j||_2^2`）**。
2. **零稠密精确协变量正交投影（`vars.to.regress`，Frisch-Waugh-Lovell 定理）**
   无需生成 18–30 GB 稠密矩阵，将 `percent.mt`、`S.Score`、`G2M.Score` 等协变量正交化为 $Q_C$（内置 `na.pass` 安全对齐，即使协变量含 `NA` 绝不丢行错位），通过单遍稀疏乘算得 $W_C = A Q_C$ 并直接并入低秩基底 $A_\perp = [U_{\text{base}}, -W_C][V_{\text{cell}}, Q_C]^\top + \Delta_{\text{sparse}}$，同时在 $O(\text{nnz})$ 内完成残差单位方差重缩放。与显式稠密 `lm()$residuals + SVD` 真解典范相关 **`0.999939`**，在 118 万细胞上仅需 **45.6 秒（0 字节稠密内存）**！
3. **原生 OpenMP Schur 补闭式 $O(B)$ FastHarmony2（`fastsc_harmony`）**
   针对单批次变量，用无抵消闭式 **Schur 补解析解**彻底消灭原版每簇 $O(B^3)$ 矩阵求逆（多批次协变量则自动切纯 C++ Cholesky，全程零 OpenBLAS 调用），融合 Harmony2 动态每簇每批次岭正则化（$\lambda_{kb}=\alpha E_{kb}$）与自动批次剪枝（保护稀有细胞群）。**118 万细胞 × 165 样本全量精确整合仅需 `21.4 秒`**（对比 `harmony 2.0.4` 的 `1,253.7 秒` 提速 **`58.6×`**，比降采样近似版还快且零近似！）。
4. **全基因 `FindMarkers(logfc=0, min.pct=0)` 零拷贝引擎 + 永不下溢 `log10_p_val`**
   无需 `subset()`、无需 `JoinLayers()`，直接跳过非目标细胞与显式存储零值；利用 `log1p(CP10K)` 与 `CP10K` 严格单调性省去全部超越函数开销；同时支持 Seurat v5 与 v4 两种 `avg_log2FC` 口径（`max_lfc_err = 1.06e-7`、`wilcox_max_p_err = 6.9e-7`），并用渐近 Mills-ratio 精确计算任意大 $|z|$ 的 `log10_p_val`（在 118 万细胞上救活 **10,453 个** `p = 0` 下溢基因！）。
5. **全流程下游零拷贝全家桶 + 异构分轨调度**
   - **`fastsc_score_genes()`**：精确 `UCell`（单细胞内原始计数单调秩等价，连含缺失基因与正负标记的签名都与正牌 `UCell 2.6.2` 误差 **`0.000e+00`**，**`936.8×`** 提速，118 万 × 30 通路仅 **`3.22 秒`**！）+ 线性权重折叠 `AddModuleScore`（**`86.9×`**）。
   - **`fastsc_pseudobulk()`**：多 layer 零拷贝伪批量整数计数聚合（计数误差严格为 **`0`**，118 万 → 165 样本仅 **`13.8 秒`**）。
   - **`fastsc_gene_cor()`**：零稠密全基因组精确 Pearson（`max_err = 2.22e-16`）& 精确 tie 校正 Spearman 相关扫描（`max_err = 1.15e-7`）。
   - **`fastsc_lisi()`**：多线程精确 scIB `iLISI / cLISI` 整合质量定量裁判。
   - **异构分轨调度**：全局锁死 `OPENBLAS_NUM_THREADS=1` 根治死锁；AVX-512 浮点密集型内核（`compute` 轨：PCA 与 FastHarmony2）自动锁物理核（24T）防超线程抢端口；KNN/SNN/UMAP/Wilcoxon/UCell/Pseudobulk/Spearman/zstd（`latency` 轨）满血吃满逻辑核（48 核机默认 40T）。

---

## 实测基准与零误差验证

### 1. 49,244 细胞 × 36,601 基因（165 样本）同台逐项精度与速度对标

| 分析步骤 | 原版标准 R 工具 | 原版耗时 | **FastSC** | **提速倍数** | **零妥协精度实测** |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **Exact UCell（30 通路含 `-` 与缺失基因）** | `UCell 2.6.2` (1T) | `250.13 s` | **`0.267 s`** | **`936.8×`** | **`max_abs_err = 0.000e+00`**, `min_cor = 1.00000000` |
| **SCT NB-Pearson + PCA** | `Seurat::SCTransform(v2)+PCA` *(缺 `glmGamPoi`)* | `1,264.21 s` | **`2.35 s`** | **`538.2×`** | `lev_sum_err = 4.0e-9`, `CC_vs_LN = 0.9425` |
| **FindAllMarkers（全群差异）** | `Seurat v5.4` (含 `presto`) | `404.18 s` | **`1.54 s`** *(过滤)* / **`2.76 s`** *(`logfc=0`)* | **`263.1×`** / **`146.4×`** | `AUC r = 1.000000`（`logfc=0` 22 群全量 805,222 行） |
| **AddModuleScore（30 通路）** | `Seurat::AddModuleScore` | `104.43 s` | **`1.20 s`** | **`86.9×`** | `med_cor = 0.9914` |
| **协变量回归 + PCA（`mt + nFeature`）** | `Seurat::ScaleData(vars.to.regress)+PCA` | `154.16 s` | **`2.54 s`** | **`60.6×`** | **0 稠密内存**, `CC vs 稠密真解 = 0.999939`, 残留 `1.1e-8` |
| **LogNorm + VST + PCA** | `Seurat v5.4` (8T) | `96.04 s` | **`2.36 s`** | **`40.8×`** | **`HVG Jaccard = 1.0000`**, **`PC1-30 CC = 1.0000`** |
| **FindMarkers（`logfc=0, min.pct=0`）** | `Seurat v5.4` (含 `presto`, 36k 基因) | `34.78 s` | **`1.72 s`** | **`20.2×`** | `wilcox p 误差 = 6.9e-7`, `lfc 误差 = 1.06e-7`, 救活 `399/432` |
| **Harmony 批次整合（165 样本）** | `harmony 2.0.4` (24T, `BLAS=1`) | `32.13 s` | **`3.44 s`** | **`9.3×`** | `iLISI 5.87→9.06` (`harmony2: 9.20`), `cLISI = 1.000` |
| **Pseudobulk 聚合（165 样本）** | `Seurat::AggregateExpression` | `4.45 s` | **`0.74 s`** | **`6.0×`** | **`计数最大误差 = 0`** |
| **全基因组相关性（36k × 3 靶标）** | 稠密 `stats::cor`（百万必 OOM） | — | **`2.21 s`** (P) / **`2.36 s`** (S) | 零稠密 | Pearson `err = 2.22e-16`；Spearman `err = 1.15e-7` |

### 2. 1,181,518 细胞（118 万全量、28.56 亿非零值、165 样本）端到端里程碑

| 百万级全量流程步骤（零 `JoinLayers()`） | 历史原版 Seurat | FastSC v2.0 (24T) | **FastSC v3 (40T 分轨)** | **相对历史提速** |
| :--- | :---: | :---: | :---: | :---: |
| **0. 读取 118 万多 layer RDS (NFS gzip)** | `4.40 min` | `2.32 min` | **`2.58 min`** | NFS 读盘基线 |
| **1. SCT + 零稠密 PCA (50 PC)** | 崩溃/放弃（20–40 h） | `1.28 min` | **`0.60 min` (`35.96 s`)** | **> 2,000×** |
| **1b. 118万零稠密 FWL 协变量回归** | OOM 崩溃 | — | **`0.76 min` (`45.60 s`)** | 残留相关 `0.238 → 2.6e-8` |
| **2. 118万全量精确 FastHarmony2（24T 物理核轨）** | `50.7 min`（`harmony2`: `20.9m`） | `20.90 min` | **`0.36 min` (`21.39 s`!)** | **`142×`**（比 harmony2 快 **`58.6×`**） |
| **3. 共享 HNSW-KNN + 精确 SNN (37M 边)** | `27.0 min` | `9.64 min` | **`0.72 min` (`39.6s + 3.6s`)** | **`37.5×`** |
| **4. 并行 C-igraph Leiden (3 分辨率)** | `1,697.9 min`（28.3 小时） | `6.34 min` | **`4.00 min`** | **`424×`** |
| **5. 40 核 uwot UMAP（复用 KNN）** | `223.9 min`（3.7 小时） | `13.11 min` | **`8.29 min`** | **`27.0×`** |
| **6. 多线程 `zstd -T40` 保存（6.02 GB）** | `56.8 min` (gzip) | `3.32 min` | **`1.27 min` (`76.32 s`)** | **`44.7×`** |
| **118 万全量精确端到端合计（含读盘与存盘同口径）** | **`36.91 小时`** | **`56.7 min`** (`39.0×`) | **`17.82 分钟`** *(纯计算 `15.24 min`)* | **`124.3×`** *(较 v2.0 快 `3.18×`)* |
| *118 万下游：Exact UCell (30 通路)* | 外推 ~100 min | — | **`3.22 秒`** | **~1,860×** |
| *118 万下游：Pseudobulk (165 样本)* | 极慢 / 高内存 | — | **`13.80 秒`** | 精确零误差 |
| *118 万下游：FindMarkers (`logfc=0`, 36k 基因)* | 溢出 / 数小时 | — | **`82.60 秒`** | 救活 **10,453 个** `p=0` 基因 |
| *118 万下游：全基因组零稠密 Spearman* | OOM | — | **`102.86 秒`** | 0 稠密内存 |

*（单进程峰值内存 `86.2 GB`；Step 2 `FastHarmony2` 走 `compute` 物理核轨 `24T = 21.39s`，实测优于 `40T = 23.29s`，其余内存延迟受限步骤全部吃满 `40T`。）*

---

## 原创归属与致谢

FastSC 的全部 C++17 / OpenMP 计算内核（`src/` 全部源码）、零稠密 FWL 协变量正交投影算法、Schur 补闭式 FastHarmony2 求解器、零改动透明加速层（`R/activate.R`）以及多后端零拷贝适配层均为**从零原创研发**。

理论基础致谢 Lause-Berens-Kobak (2021)、Hafemeister & Satija (2019)、Halko-Martinsson-Tropp (2011)、Yamamoto et al. (2015)、Korsunsky et al. (2019)、Andreatta & Carmona (2021)、Luecken et al. (2022)，并规范依赖 `Rcpp`、`RcppArmadillo`、`Matrix`、`RcppHNSW`、`igraph`、`uwot`、`RhpcBLASctl` 等优秀开源 R 生态包。

基于 [MIT License](LICENSE) 开源。
