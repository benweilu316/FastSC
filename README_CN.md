# FastSC

**FastSC 是基于 C++17 与 OpenMP 的 R 包，用于加速单细胞 RNA 测序中的读写、定量、聚类和差异分析。**

[English](README.md) | [中文说明与实战指南](README_CN.md)

[![Version: 4.0.4](https://img.shields.io/badge/Version-4.0.4-2B6CB0.svg)](DESCRIPTION)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R >= 4.1](https://img.shields.io/badge/R-%3E%3D4.1-276DC3.svg)](DESCRIPTION)
[![C++17 + OpenMP](https://img.shields.io/badge/C%2B%2B17-OpenMP%20%7C%20SIMD-8C2D3B.svg)](src/)
[![Full Drop-In](https://img.shields.io/badge/全链条透明加速-13%20族%20Seurat%20%2B%20RDS%20零改代码-4A5568.svg)](#二怎么用两种无缝衔接模式按需选用)

![FastSC 基准概览](assets/fastsc_benchmark_overview.png)
*（基于 4.9 万、21.7 万、44 样本 43.4 万与 118 万多脏器人类单细胞队列及 7.39 亿条真实 FASTQ reads 实测；24 物理核 / 48 逻辑核 Intel Xeon Gold 6126 服务器纯 CPU 运行，无需 GPU、零稠密矩阵膨胀、零降采样近似。）*

---

## v4.0.4 • 可选的 5′ 双端计数引擎

SC5P-PE 开启双端救援后，R1 只固定剪掉 16 个条码碱基和 10 个 UMI 碱基，后续 13 个碱基由比对器按每对读段决定是否软剪切。升级需重建配套引擎。普通双端模式仍剪去 39 个碱基，命令行显式指定的 `--clip5p` 优先。

为兼容既有全基因分析，FastSC 加速的 `FindAllMarkers(return.thresh = 1)` 仍保留 p = 1 的行。需要原版严格截断时可用 `Seurat::FindAllMarkers()`。

复现已有 Seurat 分群时，在 `FastSC::fastsc_activate()` 前设置 `options(fastsc.reference_graph = TRUE)`。兼容模式将 `FindNeighbors` 和 `FindClusters` 留给 Seurat，其他已选步骤仍可加速。此设置只影响兼容模式。复核时固定降维输入、软件版本、随机种子和图参数。

Seurat 兼容模式在检出率筛选前将两组原始比例各舍入到三位小数。直接调用 `fastsc_find_markers()` 和 `fastsc_find_all_markers()` 仍按原始比例筛选。`AggregateExpression()` 单列分组遵循 Seurat 的显示名称与顺序，多列和歧义名称交回 Seurat 处理。直接调用 `fastsc_pseudobulk()` 保留原始标签。

需要重复建图时，可在分析前设置 `options(fastsc.stable_neighbors = TRUE)`，使用固定插入顺序构建 HNSW 索引并保留并行查询。这可能增加建图耗时。默认仍并行建索引。同一输入和种子下核实近邻及分群稳定性，近似近邻、聚类和嵌入可能随算法或环境而异。修复了部分非对称稀疏图的边丢失问题，统一了小群投票时使用的原始标签。

双端模式的总量一致性不能保证每个基因都准确。交叉核查高丰度和多重比对基因，以及新增和遗漏的条码。与参考结果差异较大的基因（例如 EEF1A1、RPL10、RPL41、STEAP1B）需要单独核实。

针对正向链的 `10x_5p_pe` 和 `GeneFull_Ex50pAS`，分别判断双端与转录本是否兼容，再合并两端的候选基因。任一碱基质量低于 Q10 的 UMI 不参与分子计数。此模式旨在减少与 Cell Ranger 8 双端计数的差异，比对、条码纠正与细胞判定仍可能不同。默认 R2 模式和原版 STAR 入口保留。

在支持 AVX2 的 Linux x86-64 环境下载 [STAR 2.7.11b 源码包](https://github.com/alexdobin/STAR/archive/refs/tags/2.7.11b.tar.gz)。构建需要 GNU make、GCC/G++、zlib 开发文件、xxd 和 patch。从 FastSC 仓库根目录执行下列命令，使用新的构建目录。

```sh
bash inst/patches/rebuild.sh STAR-2.7.11b.tar.gz build-pe 4
build-pe/STAR-2.7.11b-fastsc-pe --fastsc-pe-version
```

安装 R 包后也可用 `system.file("patches", "rebuild.sh", package="FastSC")` 查找构建脚本。调用 `fastsc_starsolo()` 时指定 `chemistry="10x_5p_pe"`、`pe_mate_rescue=TRUE` 和 `star_bin="build-pe/STAR-2.7.11b-fastsc-pe"`。命令行使用 `--chemistry 10x_5p_pe --pe-mate-rescue --star-bin build-pe/STAR-2.7.11b-fastsc-pe`。若配套引擎已安装在包的 `exec` 目录，可省略路径。缺少引擎或版本不匹配会报错退出。每次运行请使用新目录，程序会记录引擎校验值并保留已有矩阵。

## v4.0.2 新版提醒

在交互式 R 会话里，`library(FastSC)`、`fastsc_init()` 或默认的 `FastSC::fastsc_activate()` 会安排一次空闲时检查。FastSC 会向 GitHub 的公开接口查询本仓库的最新正式版。请求不包含分析数据、文件名或本地版本。仅在发现更高版本时显示一条消息，附下载链接，不自动安装，不重启会话。

成功查询的结果会在用户缓存中保存 24 小时。脚本、批处理和持续集成不发起检查。断网或缺少可选包 `later`、`curl`、`jsonlite` 时静默跳过。想关闭提醒，可在加载前执行 `options(fastsc.check_updates = FALSE)`，也可以在启动 R 前设置环境变量 `FASTSC_CHECK_UPDATES=0`。

## v4.0.1 兼容性修复

本版修正了部分平台上 SCT 残差方差累加的舍入误差。Unix 系统的 RDS 压缩和解压改用 `posix_spawn` 启动外部程序，并检查退出状态。测试会对照当前 R 版本的 `base::saveRDS()`，核实 `ascii = NA` 时的返回结果或错误。同步更新了参数文档和持续集成依赖。

下方性能数据来自 v4.0.0 及更早版本。

## v4.0.0 里程碑升级：三大精确无损核心引擎（多核 TRLM UMAP 谱初始化 + 原生 CSR 精确 Traag Leiden + 零侧车单文件自索引标准 gzip RDS）

4.0.0 的基准覆盖 UMAP 谱初始化、Leiden 聚类与单文件 RDS 读写。各步骤的精度指标列在下表。

* **引擎 A — OpenMP 精确模糊图 + 厚重启 Lanczos (TRLM) UMAP 谱初始化（`src/fastsc_spectral.cpp`）**：
  * 多线程 C++17 精确构建 McInnes 2018 / `uwot` 模糊单纯复形图（相对 `uwot` 误差严格 `0.000e+00`，并修复 HNSW float32 余弦自距舍入噪声），解析消去平凡特征向量 $v_0 \propto D^{1/2}\mathbf{1}$ 后用多核 TRLM 求解归一化拉普拉斯 $L = I - D^{-1/2} W D^{-1/2}$ 并逐个验证显式残差（$\|Lv_k - \lambda_k v_k\|_2 < 10^{-5}$），随后将精确图与谱初值直交 `uwot::optimize_graph_layout()`，且默认开启**精确 `pow()`**（`approx_pow = FALSE`, `batch = TRUE`）。
  * **39.4 万细胞（24 核）实测**：`fgraph` 从 `22.1 s → 2.15 s`（`10.3×`），谱分解从单核 `RSpectra` `169.1 s → 10.69 s`（`15.8×`），端到端透明接管 `RunUMAP` 从 **原版 `1,280.7 s` (21.3 分钟) / v3.3.0 `243.1 s` → `107.1 s`（比原版快 `12.0×`，比 v3.3.0 快 `2.27×`）**，全局距离保持率 Spearman `r = 0.5977` 反而**高于原版 `0.5469`**！
* **引擎 B — 原生 C++17 OpenMP 共享 CSR 精确 Traag (2019) Leiden（`src/fastsc_leiden.cpp`）**：
  * 直接从 `dgCMatrix` 或 SNN 边表零拷贝构建不可变 Level-0 共享 CSR（彻底消除 `igraph` 建图开销与 `fork()` 风险）；严格串行单调 Fast Local Moving（绝不用劣质图着色近似）、各粗社区内部确定性并行 Refinement（含随机 $\beta$ 采样与良连通检验）、确定性并行双划分 Aggregation、多分辨率 OpenMP 并行及内置精确 Seurat `GroupSingletons`。
  * 同时支持 `"modularity"` 与 `"CPM"`，**100% 保证全部原始社区内部连通（`0` 个不连通簇）**且**跨线程数比特级一致（`1T == 24T`）**。
  * **39.4 万细胞（24 核）实测**：单分辨率 (`0.5`) 从 **原版 `315.05 s` / v3.3.0 `64.72 s` → `11.38 s`（比原版快 `27.7×`，比 v3.3.0 快 `5.69×`）**；3 分辨率 (`0.2/0.5/1.0`) 从 **原版 `950.31 s` (15.8 分钟) / v3.3.0 `71.82 s` → `16.92 s`（比原版快 `56.2×`，比 v3.3.0 快 `4.24×`）**，模块度 **`Q(0.5) = 0.94473` 高于原版 `0.94362`**，与原版 **`ARI = 0.9603`**！
* **引擎 C — 单文件自索引标准 gzip RDS（`FSCG0001`，零 `.fscr` 侧车文件，`src/fastsc_io_rds.cpp`）**：
  * 在 **100% 标准 RFC 1952 `.rds` 文件**尾部嵌入极小（~14–84 KB，占比 `<0.002%`）的零字节空 gzip `FEXTRA` (`'F','S'`) 索引页与 90 字节定长尾定位器（`FSCG0001`，含 FNV-1a + 逐页 CRC32 + 实时 XDR 向量头校验）。
  * 经 `gzip -t`（退出码 `0`）与**零 FastSC 环境下的原版 R 4.3.3 / R 4.3.0 `base::readRDS()` 双重实测 `identical() == TRUE`**（任何机器 100% 直读，无需任何 `.fscr` 副文件），而 `FastSC::fast_readRDS()` 单文件直读时用 24–40 核 `pread + libdeflate` 直入 R 堆内存并与骨架反序列化并行重叠！
  * **39.4 万细胞 / 21.7 GB 原始对象（`4.87 GB` 标准 `.rds`，`cache = "never"` 零侧车）实测**：**`saveRDS` 从 `1,098.17 s` (18.3 分钟) → `18.14 s`（比原版快 `60.5×`）**；**`readRDS` 从原版 `98.06 s` / v3.3.0 `54.74 s` → `7.28 s`（比原版快 `13.5×`，比 v3.3.0 快 `7.52×`，直入 R 内存吞吐达 `~3.0 GB/s`！）**，`identical() == TRUE`！
* **底层精度与健壮性加固**：集成双精度 `FindMarkers`/`FindAllMarkers` 排序引擎、counts-only `AggregateExpression` 极速通道（39.4 万细胞 **`13.6×`**，误差 `0.0`），并修复 `FindClusters()` 覆盖已有因子列时簇数增多可能产生 `NA` 的潜在边界问题。

### 官方三方正面实测对照：原版 Vanilla vs 上一版 v3.3.0 vs 最新版 v4.0.0（统一 24 核、`OPENBLAS_NUM_THREADS=1`、`Rscript --vanilla` 严格隔离）

#### 表 A：大规模图谱核心瓶颈三方对比（`30,708 × 393,581` 细胞，`21.7 GB` 原始对象 / `4.87 GB` 标准 `.rds`）

| 流程步骤（393,581 细胞，24 核） | 原版 Vanilla（Base R / Seurat 5.4 / igraph / uwot / UCell） | 上一版 FastSC v3.3.0 | **最新版 FastSC v4.0.0** | **v4.0 vs 原版** | **v4.0 vs v3.3.0** | **相对原版精度与无损实测** |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`saveRDS`（单文件标准 gzip）** | `1,098.17 s` *(18.3m)* | `18.63 s` | **`18.14 s`** | **`60.5×`** | `1.03×` | **`identical() == TRUE`**，`gzip -t = 0`，内置 `FSCG0001` 索引 |
| **`readRDS`（单文件 `.rds`，零 sidecar）** | `98.06 s` | `54.74 s` | **`7.28 s`** | **`13.5×`** | **`7.52×`** | **`identical() == TRUE`**（无 FastSC 原版 `base::readRDS()` 同验通过） |
| **`FindClusters` Leiden 单分辨率 (`0.5`)** | `315.05 s` *(5.3m)* | `64.72 s` | **`11.38 s`** | **`27.7×`** | **`5.69×`** | **`Q(0.5) = 0.94473` > `0.94362`**，`ARI = 0.9603`，**100% 连通 (`0` 断开)** |
| **`FindClusters` Leiden 3 分辨率 (`0.2/0.5/1.0`)** | `950.31 s` *(15.8m)* | `71.82 s` | **`16.92 s`** | **`56.2×`** | **`4.24×`** | **100% 内部连通**，线程数无关严格确定 (`1T == 24T`) |
| **`RunUMAP` (`k=30`, cosine, 精确 `pow()`)** | `1,280.71 s` *(21.3m)* | `243.09 s` | **`107.14 s`** | **`12.0×`** | **`2.27×`** | `fgraph 差 = 0`，谱残差 `< 9e-6`，全局 `r = 0.5977` > `0.5469` |
| **`UCell`（20 通路，原版 8 核 vs 24 核）** | `956.08 s` *(15.9m)* | `4.56 s` | **`6.11 s`** | **`156.6×`** | `0.75×` | **`max \|diff\| = 0.000e+00`**，**`Pearson r = 1.0000000000`** |
| **`AggregateExpression`（Pseudobulk 计数）** | `34.45 s` | `7.31 s` | **`2.54 s`** | **`13.6×`** | **`2.88×`** | **`max \|diff\| = 0.000e+00`**（整数比特级一致） |
| **`FindMarkers`（双群 `logfc=0` 全基因）** | `138.53 s` | `10.76 s` | **`10.38 s`** | **`13.3×`** | `1.04×` | **`max \|dFC\| = 4.60e-14`** (`r = 1.00000000`)，`max \|dp\| = 1.41e-5` |
| **8 项核心合计墙钟耗时** | **`4,871.37 s` (81.2 分钟)** | **`475.64 s` (7.9 分钟)** | **`179.89 s` (3.0 分钟)** | **`27.1×`** | **`2.64×`** | **各项指标见上，含两种聚类设置** |

#### 表 B：全 10 步端到端完整流程三方对比（`30,708 × 46,894` 细胞，`3.60 GB` 原始对象 / `760 MB` 标准 `.rds`）

| 流程步骤（46,894 细胞，24 核） | 原版 Vanilla | 上一版 v3.3.0 | **最新版 v4.0.0** | **v4.0 vs 原版** | **v4.0 vs v3.3.0** | **相对原版精度验真** |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `saveRDS`（便携标准 gzip） | `170.61 s` | `8.64 s` | **`3.83 s`** | **`44.6×`** | **`2.26×`** | `identical = TRUE`，`gzip -t = 0` |
| `readRDS`（便携单文件，零 sidecar） | `16.47 s` | `9.84 s` | **`2.75 s`** | **`6.0×`** | **`3.58×`** | `identical = TRUE`（R 4.3.3 & 4.3.0） |
| `Norm + HVG(2000) + Scale + PCA(50)` | `98.56 s` | `2.86 s` | **`4.37 s`** | **`22.6×`** | — | **HVG 重合 100.0%**，PC1–10 `min \|r\| = 1.00000` |
| `Harmony`（10 轮，25 批次） | `24.44 s` | `1.25 s` | **`1.57 s`** | **`15.6×`** | — | `iLISI 3.56 vs 3.38`，`cLISI 1.12 vs 1.14` |
| `FindNeighbors` (`k=20`) | `20.53 s` | `1.85 s` | **`2.54 s`** | **`8.1×`** | — | `20-NN` 重合率 `93.10%` vs Annoy |
| `Leiden` 单分辨率 (`0.5`, iter=10) | `23.05 s` | `9.24 s` | **`1.57 s`** | **`14.7×`** | **`5.88×`** | **`Q(0.5) = 0.86448` > `0.86329`**，100% 连通 |
| `Leiden` 3 分辨率 (`0.2/0.5/1.0`, iter=10) | `70.15 s` | `10.33 s` | **`2.68 s`** | **`26.2×`** | **`3.86×`** | **0 个不连通社区** |
| `RunUMAP` (`k=30`, cosine, 精确 `pow()`) | `103.68 s` | `11.25 s` | **`10.63 s`** | **`9.8×`** | `1.06×` | `30-NN 0.0638 > 0.0615`，`global r = 0.5696` |
| `FindAllMarkers` (`logfc=0`, 12 群) | `609.66 s` | `3.16 s` | **`3.38 s`** | **`180.4×`** | `0.94×` | **`max \|dFC\| = 2.98e-14`**，`r = 1.0000000` |
| `UCell`（20 通路） | `189.84 s` | `0.39 s` | **`1.01 s`** | **`188.9×`** | — | **`max \|diff\| = 0.000e+00`**，`r = 1.00000000` |
| `AggregateExpression`（计数） | `5.04 s` | `0.80 s` | **`0.98 s`** | **`5.1×`** | — | **`max \|diff\| = 0.000e+00`** |
| **10 步全流程合计墙钟耗时** | **`1,332.02 s` (22.2 分钟)** | **`59.60 s`** | **`35.30 s`** | **`37.7×`** | **`1.69×`** | **各项指标见上，含两种聚类设置** |

---

## v3.3.0 重磅升级：3 级指纹校验缓存（<5 秒秒读 25.5 GB）+ 95–100 倍多核标准 gzip 保存 + 全链路实时进度条

在 v3.2.2 通用标准 gzip 默认存盘与 GCC>=14 老环境 `CXXABI_1.3.15` 兼容垫片基础上，**v3.3.0** 彻底释放 48 核 Xeon + AVX-512 + `/dev/shm` 硬件带宽，同时保证**原始 `.rds` 文件 100% 保持标准通用 gzip（`1f 8b`），未装 FastSC 的干净 R 随时可用 `base::readRDS()` 直接打开**（208/208 单元测试全绿）：

* **3 级指纹校验侧车缓存 + 并发骨架/大块重叠读盘（`fast_readRDS` / `fastsc_build_cache`）**：
  * 自动按 **L1 `/dev/shm/FastSC_cache`**（内存盘 14+ GB/s，消除冷 NFS 限速）→ **L2 `cache_dir`**（`~/.cache/FastSC`）→ **L3 同目录共享 `<file>.fscr`** 三级命中，每级均经 `< 1 ms` 40 字节 `FSCM0001` 尾部指纹校验（源文件大小 + mtime + 首尾 128 KiB FNV-1a + 校验和），源文件一改立刻失效回退，绝不读脏缓存。
  * **零拷贝重叠并发解码**：`pread()` 直读大块数据，后台 `T-1` 核 OpenMP 直接向预分配 R 向量解压的同时，主线程同步对轻量骨架跑 `R_Unserialize()`。实测 **39.4 万细胞 / 20.25 GB 内存** PDAC 主对象（5.24 GB gzip）读盘从 **`~85 秒` → `3.11–3.60 秒`（较 igzip 管道快 `23.6–27.3×`，较 `base::readRDS` 快 `>55×`）**；3 个对象共 **25.5 GB 内存**合计仅 **`4.71 秒`（较原 104.1 秒快 `22.1×`）**！
  * 即使在**无任何缓存**（`cache = "never"`）直读原生 gzip 时，新 C++ 4 MiB 流式管道引擎也把读盘从 `~85 秒` 缩短至 **`42.36 秒`（快 `2.0×`）** 且带实时进度与 ETA。
* **95–100 倍多核并行标准 gzip 存盘（`fast_saveRDS(format = "gzip")`）**：
  * 全新 **Direct-XDR + 单遍多线程 SIMD `memchr` 哨兵拼接 + `libdeflate` 多成员 RFC 1952 标准 gzip 引擎**：把 `>= 1 MiB` 零属性大向量零拷贝抽离、1.3 秒序列化轻量骨架、12 毫秒全核定位全部哨兵，再用 32–48 核 AVX-512 字节序转换 + `libdeflate` 双缓冲并行写出 100% 标准 gzip `.rds`。
  * 实测头对头对比 `base::saveRDS(..., compress = "gzip")`：**3.56 GB CAF 对象**从 **`207.12 秒` → `2.18 秒`（实测提速 `95.0×`！）**；**20.25 GB 主图谱（30,708 × 393,581，8.85 亿非零值）**直接落盘写出 `4.54 GB` 标准 gzip 仅需 **`11.32 秒`（机械硬盘）/ `12.38 秒`（`/dev/shm`），提速约 `~100×`！** 且经零 FastSC 的纯净 `Rscript --vanilla` `base::readRDS()` 验通 **`identical() == TRUE`**！
* **全链路无锁双模式实时进度条（`fastsc_set_progress(TRUE)`）**：
  * RStudio Console / 交互终端原地 `\r` 平滑刷新进度条、百分比、已处理字节/基因、吞吐量与 ETA；后台脚本重定向日志自动切换干净里程碑换行，绝不刷出 `\r` 乱码。全面覆盖 RDS 读写、Wilcoxon 差异、UCell/AddModuleScore 打分、伪批量、相关性、零稠密 PCA、FastHarmony2、SNN/Louvain、10X 读盘与双胞体检测。

## v3.2.1 实战盲测升级：原生多线程 C++ Louvain + 通用安全默认存盘 + 全面排雷

经 5 大实战场景、最大 **43.5 万细胞 / 47 样本**真实多平台人类单细胞队列盲测打磨，**v3.2.1** 在全套 173 项单元测试全绿的基础上完成核心升级：

* **原生多线程 C++17 CSR Louvain 聚类（`FindClusters(algorithm = 1)` & `fastsc_integrate_cluster_umap`）**：零拷贝直读 `dgCMatrix` 稀疏图，多起点并行取最大模块度 `Q`。真实队列头对头对比原版单线程 `igraph::cluster_louvain`：**5.6 万细胞再快 `15.6×`（`12.68s → 0.81s`，模块度 `Q: 0.9444 → 0.9448`）**、**43.5 万细胞再快 `20.9×`（`187.17s → 8.95s`，模块度 `Q: 0.9233 → 0.9240`）**！
* **高精度主成分降维（`q_iter = 5, oversample = 30`）**：前 30 个主成分相对 Seurat 精确 SVD 的最大子空间夹角由 `16.20° → 0.79°`（前 10 仅 `0.0002°`，最小 `|r|: 0.9266 → 0.99993`），耗时仅 `1.23 秒`（比 Seurat 快 `34.4×`）。
* **双轨 `saveRDS()`：默认通用标准 gzip（永不锁文件）+ 按需极速 FSCR v2**：Drop-In `saveRDS(obj, f)` 默认写出 **`pigz`/`igzip` 加速的标准通用 gzip（`1f 8b`，比原生快 `10.8×`，任何电脑的干净 R `base::readRDS()` 100% 直读）**；服务器内部存大对象需极致速度时，显式传 `saveRDS(obj, f, compress = "fastsc")` 或 `options(fastsc.saveRDS_format = "fastsc")` 即切换 **40 核 FSCR v2（存快 `92.5×` / 读快 `14–17×`）**。
* **细胞级并行伪批量聚合**：少分组场景自动启用 OpenMP 细胞级并行（5.6 万–43.5 万细胞再快 `1.65×–2.25×`，数值误差严格 `0.0`）。
* **全量边界加固**：修复 `split()` 多层对象按默认 `ident` 聚合对齐；修复未合并多层基因行序不交的稀疏行重映射；修复 `Read10X(gene.column = 1)` 完整保留带点基因名（如 `AL627309.1`）；修复含 `NA` 的 `FindAllMarkers` / `fastsc_doublet` 及 `min.cells.group` 过滤；`fastsc_align.sh` 新增自动探测 conda `STAR-avx2` 与可选 `--barcode-suffix`（如 `"-1"`）。

### 核心 v3.2 上下游全链路能力

1. **13 族（14 函数）全链条零改动透明接管（`fastsc_activate()`）**：覆盖 `Read10X`、`RunPCA`、`RunHarmony`、`FindNeighbors`（共享 KNN 缓存）、`FindClusters`、`RunUMAP`、`FindMarkers`、`FindAllMarkers`、`AddModuleScore`、`AddModuleScore_UCell`/`ScoreSignatures_UCell`、`AggregateExpression`、`readRDS`、`saveRDS`，遇到不支持参数或 `SCT`/非标准归一化自动无感回退原版。
2. **双轨 RDS 引擎（`fast_saveRDS` / `fast_readRDS`）**：Drop-In 默认走多线程通用标准 gzip（`10.8×` 且 100% 跨环境直读）；显式指定 `compress = "fastsc"` 或 `fast_saveRDS()` 走 **FSCR v2** 零拷贝并行 Slab 引擎（存快 **`92–95×`** / 读快 **`14–17×`**，比特级 `identical() == TRUE`）。
3. **多线程 10X / 嵌套 ZIP 读入 + 跨参考库 Ensembl ID 自动对齐（`fastsc_read_10x` / `fastsc_read_10x_batch`）**：底层 `libdeflate`/zlib 并行解析目录与嵌套 `.zip`，单遍顺手算完 QC（`nCount`/`nFeature`/`%MT`/`%RB`/`%HB`）并按 Ensembl ID 自动统一跨版本改名基因（`gene_align = "auto"`）。与 `Seurat::Read10X` 误差严格 **`0.0`**；44 样本（51.7 万原始胞 → 43.4 万质控胞、9.69 亿非零值）12 核仅 **`51.16 秒`**，合并 GRCh38-2020-A 与 GRCh38-2024-A 样本时无需任何外部对照表即自动救回 **`+12,907` 个改名基因**（含 `ENSG00000184584: STING1 <-> TMEM173`，UMI 精确 0 差）。
4. **零拷贝 SIMD IVF-Flat 双胞体检测（`fastsc_doublet`）**：纯 C++ 零稠密 Scrublet（及可选 `hybrid` 模式），直接按样本列索引切片零拷贝计算。36,645 全细胞无截断对标 Python `scanpy.pp.scrublet`：**Pearson `r = 0.9724`、Spearman `rho = 0.9678`、AUROC = `0.9969`**，高 UMI 巨噬细胞大单细胞阴性对照零过杀；44 样本全队列 12 核仅 **`27.78 秒`（比 scanpy 快 `249×`）**！
5. **对标 CellRanger 8 的 STARsolo 上游比对 + `/dev/shm` 防护托管（`fastsc_starsolo` / `fastsc_align.sh`）**：在真实 **7.39 亿条（3.70 亿双端）10X 5' v2 FASTQ** 上完成 5 路引擎头对头硬仗。默认 `10x_5p_r2` 16 核 **`45.4 分钟`**（对比 CellRanger 8.0.1 24 核 `286.9 分钟` 快 **`6.3×`**，内存降 73% 至 `30 GB`），**细胞 Jaccard `0.9966`、`log1p` Pseudobulk `r = 0.9972`（CPM `r = 0.9990`）、10 个核心标志基因最大偏差仅 `<2.5%`（`max |log2FC| = 0.035`）**；而 `piscem` / `kallisto` 因同源基因 `INS` 系统高估 `+31%~+34%` 且缺乏原生 `EmptyDrops_CR`，已带定量证据淘汰不作默认。

---

## 一、1 行安装 & 部署验收

### 第 1 步：在 R 里执行 1 行安装命令
```r
# 如未装 remotes，先运行 install.packages("remotes")
remotes::install_github("benweilu316/FastSC")
```

| 操作系统 | 安装前所需编译环境 | 可选底层库（`configure` 自动探测） |
| :--- | :--- | :--- |
| **Linux 服务器 / 工作站** | 系统自带 `g++` 即可 | 安装 `libzstd` + `libdeflate`（`conda install zstd libdeflate`）即可解锁 17–95× FSCR v2 与 7× 10X 读盘；未装自动无感回退 zlib/gzip |
| **Windows** | 安装与当前 R 版本匹配的 [Rtools](https://cran.r-project.org/bin/windows/Rtools/) | 开箱即用内置回退（注：从 Linux 传给 Windows 或未装 FastSC 合作者的 `.rds` 请用 `saveRDS(obj, f, compress = "gzip")`） |
| **macOS** | 终端运行 `xcode-select --install`（推荐 `brew install libomp` 开多线程） | `brew install zstd libdeflate` |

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
# 看到 14 个原生函数全部亮起即部署成功：
# [FastSC v3.2.1] Drop-in=ON | Threads: latency=40T / compute=24T (BLAS=1) | FSCR v2 (zstd)=YES | Functions (14): Read10X, RunPCA, RunHarmony, FindNeighbors, FindClusters, RunUMAP, FindMarkers, FindAllMarkers, AddModuleScore, AddModuleScore_UCell, ScoreSignatures_UCell, AggregateExpression, readRDS, saveRDS
```

---

## 二、怎么用？（两种无缝衔接模式，按需选用）

### 模式 A：老 Seurat 脚本全链条零改动无缝加速（`fastsc_activate()`）

写进 `~/.Rprofile` 一次部署后，以后无论是你还是合作者/脚本直接写原生态 Seurat 代码，**从 `Read10X` 到 `saveRDS` 全程零改写、零手动调用 `fast_*`**（若未配 `~/.Rprofile`，在脚本开头加 2 行即可，不挑加载顺序）：

```r
library(FastSC)
fastsc_activate()      # 一键接管 13 族（14 个）限速函数 + 自动分配多核并锁死 BLAS=1！

library(Seurat)        # 你原来的 Seurat / Harmony / UCell 代码下面一行都不用改：

# 1. 多线程 10X 读盘 -> 快 5–7 倍，0.0 误差
counts <- Read10X("path/to/filtered_feature_bc_matrix")
obj <- CreateSeuratObject(counts)
obj <- NormalizeData(obj) |> FindVariableFeatures() |> ScaleData(vars.to.regress = "percent.mt")

# 2. 零稠密 PCA + Harmony + 共享 KNN 建图/聚类/UMAP
obj <- RunPCA(obj, npcs = 40)
obj <- RunHarmony(obj, group.by.vars = "orig.ident", reduction.use = "pca")
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:30)   # 40 核 HNSW-KNN 并缓存图
obj <- FindClusters(obj, resolution = 0.5)                    # 原生多线程 C++17 Louvain（再快 16–21 倍！）
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:30)       # 零冗余复用缓存 KNN！

# 3. GSEA 全基因差异 & 全群 Marker -> 快 20–263 倍
deg <- FindMarkers(obj, ident.1 = "Tumor", ident.2 = "Normal", logfc.threshold = 0, min.pct = 0)
all_mk <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)

# 4. 通路打分 -> AddModuleScore 快 87 倍；UCell 快 937 倍（0.000e+00 误差！）
obj <- AddModuleScore(obj, features = list(c("CD3D", "CD3E", "CD8A")), name = "Tcell")
obj <- AddModuleScore_UCell(obj, features = list(Exh = c("PDCD1", "LAG3", "TOX", "TCF7-")))

# 5. Pseudobulk 聚合 -> 细胞级并行 OpenMP，免 JoinLayers()，整数计数零误差
pb <- AggregateExpression(obj, assays = "RNA", group.by = "orig.ident", return.seurat = FALSE)

# 6. 双轨极速存盘读盘 -> 默认通用 gzip 永不锁文件 + 选配 92 倍 FSCR v2！
saveRDS(obj, "cohort_done.rds")                            # 默认多线程标准 gzip（快 10.8×，任何干净 R 可直读！）
saveRDS(obj, "atlas_fast.rds", compress = "fastsc")        # 选配 40 核 FSCR v2（存快 92.5× / 读快 14–17×，identical()==TRUE！）

# 随时可一键还原回原版行为：
# fastsc_deactivate()
```

| 序号 | 自动接管的原版函数 | 加速范围与返回兼容度 | 自动安全回退到原版的情况 |
| :---: | :--- | :--- | :--- |
| 1 | `Read10X()` | 单目录 `libdeflate`/zlib 并行读盘，`0.0` 误差，支持 `unique.features`/`strip.suffix` | 多目录向量、非默认列索引、非标准特征结构 |
| 2 | `RunPCA()` | 零稠密 SVD（自动感知前序 `ScaleData(vars.to.regress)` 并走精确 FWL 回归） | `SCT`/`integrated`、自定义 `weight.by.var` 等 |
| 3 | `RunHarmony()` | 原生 Schur 补 FastHarmony2（同时兼容 Seurat 与矩阵、v0.1/v1 与 v2 参数） | 非标准对象签名 |
| 4 | `FindNeighbors()` | 40 核 HNSW-KNN + 精确 Jaccard SNN，并缓存 KNN 给后续 `RunUMAP` 零冗余复用 | `compute.SNN = FALSE`、`return.neighbor = TRUE`、非默认度量 |
| 5 | `FindClusters()` | 原生多线程 C++17 CSR Louvain（快 16–21×、模块度更高）与并行 C-igraph Leiden，严格对齐 Seurat 5.4 | 非支持 `algorithm`/`method` 或自定义 `modularity.fxn` |
| 6 | `RunUMAP()` | 自动复用 `FindNeighbors` 缓存 KNN + 多线程 `uwot` SGD（支持 cosine/euclidean） | 非 `uwot`、传 `features`、`return.model = TRUE`、`n.components != 2` |
| 7 | `FindMarkers()` | 精确 Wilcoxon（支持 `logfc=0, min.pct=0` 全基因 GSEA、多层基因行自动重映射），多送 `log10_p_val` | `test.use != "wilcox"`、`SCT`/`integrated`/自定义 `scale.factor`、`latent.vars` |
| 8 | `FindAllMarkers()` | 精确 1-vs-Rest Wilcoxon（安全跳过 NA 与 `min.cells.group` 过滤），严格返回 Seurat 标准 7 列 | `test.use != "wilcox"`、`SCT`/`integrated`/自定义 `scale.factor`、`latent.vars`、`node` |
| 9 | `AddModuleScore()` | 严格按 Seurat 规则写入 `<name>1, <name>2, ...` 元数据列 | `SCT`/自定义 `scale.factor`、自定义 `pool`、`k = TRUE`、`search = TRUE` |
| 10 | `AddModuleScore_UCell()` / `ScoreSignatures_UCell()` | 与正牌 `UCell 2.6.2` 比特级一致（`0.000e+00` 误差），原生支持 `+`/`-` 基因与缺失基因 | `storeRanks = TRUE`、非 `"data"`/`"counts"` 层 |
| 11 | `AggregateExpression()` | 细胞级并行整数计数零误差（安全对齐 `split()` 多层顺序），同时支持 Seurat v4 `slot` 与 v5 `layer` | `return.seurat = TRUE`、多 assay、`add.ident`、非 `"counts"` 层 |
| 12 | `readRDS()` | 自动识别 FSCR v2/v1（40 核并行）、`zstd`、老 `gzip`（`igzip`/`pigz`）与未压缩 RDS | 非文件路径连接对象或指定 `refhook` |
| 13 | `saveRDS()` | 默认走多线程标准 gzip（`10.8×`，`base::readRDS` 可直读）；传 `compress = "fastsc"` 或 `options(fastsc.saveRDS_format = "fastsc")` 切 92.5× FSCR v2 | 显式传 `compress = "bzip2"|"xz"|FALSE`、`ascii = TRUE` 或连接对象 |

<details>
<summary><strong>进阶：想「整台服务器部署一次，以后所有人开 R 自动生效、连那 2 行都不用写」？</strong></summary>

把下面这段写进 `~/.Rprofile`（或系统级 `Rprofile.site`），以后每个 R / RStudio / `Rscript` 会话都会自动零感激活全部 13 族加速（环境变量设 `FASTSC_DISABLE=1` 即可临时关闭）：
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

### 模式 B：上游高能工具箱 & 百万级零稠密全流程

```r
library(Seurat)
library(FastSC)
fastsc_activate()

# 0. 上游对标 CellRanger 8 的 STARsolo 极速比对（Linux，默认 10x_5p_r2 快 6.3x，Jaccard 0.9966！）
fastsc_starsolo(
  sample_id  = "SAMPLE_01",
  r1         = "SAMPLE_01_R1.fastq.gz",
  r2         = "SAMPLE_01_R2.fastq.gz",
  genome_dir = "/path/to/star_index_GRCh38",
  whitelist  = "/path/to/737K-august-2016.txt",
  out_dir    = "aligned/SAMPLE_01",
  chemistry  = "10x_5p_r2"       # 默认 10x_5p_r2 | 也支持 10x_5p_pe, 10x_3p_v3/v2/v4
)

# 1. 多样本批量读盘（混读目录+嵌套 ZIP）+ 零外部表 Ensembl ID 自动对齐 + 单遍质控
batch <- fastsc_read_10x_batch(
  paths       = sample_paths,
  sample_ids  = sample_names,
  gene_align  = "auto",          # 跨 GRCh38-2020-A/2024-A 自动拯救 STING1 <-> TMEM173 等改名基因！
  join        = "intersect",     # "union" 或 "intersect"
  min_genes   = 200L,
  max_pct_mt  = 20.0
)

# 2. 按样本零拷贝 SIMD 双胞体检测（比 scanpy 快 249 倍，36.6k 全细胞 r = 0.972 / AUROC = 0.997！）
dbl <- fastsc_doublet(
  batch$counts,
  batch_var = batch$meta$sample_id,
  method    = "scrublet"         # 默认精确零稠密 Scrublet（可选 "hybrid" 敏感模式）
)

# 3. 百万级一键全流程（零稠密 SCT + FWL 协变量回归 + FastHarmony2 + Leiden + UMAP）
obj <- fast_findcluster(
  obj,
  mode = "sct",
  vars.to.regress = c("percent.mt"),
  pc.num = 1:40,
  harmony = TRUE,
  batch_var = "orig.ident",
  resolution = c(0.2, 0.5, 1.0),
  cluster_alg = "leiden"
)

# 4. 防下溢 GSEA FindMarkers、零稠密 Spearman 与 scIB LISI
deg    <- fastsc_find_markers(obj, ident.1 = "Tumor", ident.2 = "Normal", logfc.threshold = 0, min.pct = 0)
cor_df <- fastsc_gene_cor(obj, target = "EPCAM", method = "spearman")
lisi   <- fastsc_lisi(SeuratObject::Embeddings(obj, "harmony"), obj@meta.data, c("orig.ident", "cell_type"))

# 5. FSCR v2 秒级存盘读盘（2.7 GB 存 7.62s / 读 4.75s，比特级 identical()==TRUE！）
fast_saveRDS(obj, "atlas_done.rds")
obj <- fast_readRDS("atlas_done.rds")
```

---

## 实测基准与零误差验证

### 1. 上游与 I/O 实测成绩单（v3.2.0 新增模块 · 经独立零先验盲审复算通过）

| 上游 / I/O 场景（真实人类单细胞队列） | 原版标准工具 | 原版耗时 | **FastSC v3.2.0** | **提速倍数** | **零妥协质量验真** |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **FSCR v2 存盘（2.7 GB, 21.7 万细胞 Seurat v5）** | `base::saveRDS` (gzip) | `723.02 s` (`2.87 GB`) | **`7.62 s`** (L1) / **`11.65 s`** (L3, `2.37 GB`) @16T | **`94.9×`** / **`62.1×`** | **`identical() == TRUE`**，99.44% 数据零拷贝直压 |
| **FSCR v2 读盘（2.7 GB, 21.7 万细胞 Seurat v5）** | `base::readRDS` (gzip) | `80.86 s` | **`4.75 s`** (L1) / **`5.12 s`** (L3) @16T | **`17.0×`** / **`15.8×`** | **`identical() == TRUE`**，无缝兼容老 gzip/zstd/v1 |
| **44 样本 10X/ZIP 读入 + ENSG 对齐 + QC** | `Seurat::Read10X`（逐样本） | `58.43 s`（4.7 万胞单样） | **`8.14 s`**（单样）/ **`51.16 s`**（44 样 43.4 万胞, 12T） | **`7.2×`** | **`最大误差 = 0.0`**，跨库自动救回 **`+12,907`** 基因（`STING1<->TMEM173` 0 差） |
| **44 样本零拷贝双胞体检测（43.4 万细胞）** | Python `scanpy.pp.scrublet` | `6,919.1 s`（44 样累计） | **`27.78 s`**（12T 44 样；4.7 万胞单样 `2.94 s`） | **`249.0×`**（单样 `445×`） | 36,645 全细胞对标：**`r = 0.9724`, `AUROC = 0.9969`**，高 UMI 巨噬零过杀 |
| **7.39 亿 reads 10X 5' FASTQ 比对（`STARsolo R2`）** | `CellRanger 8.0.1` (24T) | `286.9 分钟` (`112.3 GB`) | **`45.4 分钟`**（16T，内存 **`30.0 GB`**） | **`6.3×`** *(等效 24T ~9.5×)* | **Cell Jaccard `0.9966`**，`log1p` PB **`r = 0.9972`**，10 核心基因最大偏差 `<2.5%` |

<details>
<summary><strong>7.39 亿 reads 10X 5' v2 五路比对引擎头对头实测与淘汰依据</strong></summary>

全部 4 路引擎在完全相同的 3.70 亿双端（7.39 亿条，44 GB gzip）真实人胰腺癌 10X 5' v2 FASTQ、完全相同的 `GRCh38-2024-A`（38,606 基因）和白名单下于 16T 同台对标 `CellRanger 8.0.1`（`8,217` 细胞）：

| 比对引擎 | 墙钟耗时 (16T) | 峰值内存 | Cell Jaccard | `log1p` PB r (线性 r) | 10 核心基因最大 `\|log2FC\|` | `INS` 偏差 | 裁决 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **STARsolo `10x_5p_r2`（默认）** | **`45.4 分钟`** (`6.3×`) | `30.0 GB` | **`0.9966`** | **`0.9972`** (`0.9878`) | **`0.035`** (`AXL`) | **`-0.02%`** | **绝对胜出（定稿默认）** |
| STARsolo `10x_5p_pe` | `80.2 分钟` (`3.6×`) | `30.0 GB` | `0.9936` | `0.9950` (`0.9874`) | `0.230` (`PRSS1`) | `-0.05%` | 保留为可选双端模式 |
| `piscem 0.14.2 + alevin-fry` | `18.0 分钟` (`15.9×`) | `3.6 GB` | `0.5484`* | `0.9823` (`0.7333`) | `0.420` (`INS`) | **`+33.8%`** | **带数据淘汰（定量偏高）** |
| `kallisto 0.52 + bustools` | `28.9 分钟` (`9.9×`) | `32.0 GB` | `0.5294`* | `0.9785` (`0.9572`) | `0.388` (`INS`) | **`+30.8%`** | **带数据淘汰（定量偏高）** |

*\*两伪比对器缺乏原生 `EmptyDrops_CR`，表内相关性与标志基因误差均在全部 `8,217/8,217` 共享细胞上剥离细胞过滤后独立评估。*
</details>

### 2. 49,244 细胞 × 36,601 基因（165 样本）核心下游逐项对标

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

### 3. 1,181,518 细胞（118 万全量、28.56 亿非零值、165 样本）端到端里程碑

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

---

## 原创归属与致谢

FastSC 的全部 C++17 / OpenMP 计算内核（`src/` 全部源码）、FSCR v2 零拷贝并行 Slab 序列化引擎、零稠密 FWL 协变量正交投影、Schur 补闭式 FastHarmony2 求解器、13 族全链条透明加速层（`R/activate.R`）与 `/dev/shm` 防护 STARsolo 脚本均为**从零原创研发**。

理论基础致谢 Dobin et al. (2013)、Kaminow et al. (2021)、Wolock-Lopez-Klein (2019)、Lause-Berens-Kobak (2021)、Halko-Martinsson-Tropp (2011)、Yamamoto et al. (2015)、Korsunsky et al. (2019)、Andreatta & Carmona (2021)、Luecken et al. (2022)，并规范依赖 `Rcpp`、`RcppArmadillo`、`Matrix`、`RcppHNSW`、`igraph`、`uwot`、`RhpcBLASctl`、`zstd` 与 `libdeflate`。

基于 [MIT License](LICENSE) 开源。
