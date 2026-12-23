// ============================================================================
// FastSC v3.3.1 — 40-Core Zero-Dense Native Doublet Detection Engine
//   - Exact Zero-Dense Scrublet (reference = "scanpy" | "scrublet"):
//       * OpenMP-safe pre-allocated reduction buffers (safe when actual team < T)
//       * Unified PCA projection operator Z_obs = A_obs * V matching Z_sim = A_sim * V
//       * Fixed Scanpy log_transform=TRUE order: normalize_total(median) -> log1p
//         -> HVG normalize_total(1e6); plus original Scrublet full-UMI log10 path
//       * Unbiased parent pair sampling + per-sim-cell SplitMix64 deterministic RNG
//       * Skips unused sorted_union_count depth scan in Scrublet mode
//   - Hybrid scDblFinder-Inspired Classifier:
//       * Does not borrow mismatched Scrublet SE for Hybrid z_score (returns NA)
//   - FAISS-Inspired IVF-Flat SIMD KNN:
//       * Difference-squared L2 (eliminates float cancellation on large-offset vectors)
//       * Double-precision final neighbor distances + deterministic tie-breaking
// ============================================================================

#include "fastsc_common.h"
#include <cmath>
#include <vector>
#include <algorithm>
#include <numeric>
#include <random>
#include <cstring>
#include <limits>

using namespace Rcpp;
using namespace fastsc;

namespace {

inline double fast_median(std::vector<double> v) {
  if (v.empty()) return 0.0;
  size_t mid = v.size() / 2;
  std::nth_element(v.begin(), v.begin() + mid, v.end());
  double m = v[mid];
  if (v.size() % 2 == 0) {
    double m2 = *std::max_element(v.begin(), v.begin() + mid);
    return 0.5 * (m + m2);
  }
  return m;
}

inline uint64_t splitmix64_hash(uint64_t x) noexcept {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

// Compute exact union cardinality of two sorted CSC columns (for simulated doublet nFeature)
inline int32_t sorted_union_count(const int* r1, int n1, const int* r2, int n2) {
  int i = 0, j = 0, cnt = 0;
  while (i < n1 && j < n2) {
    int a = r1[i], b = r2[j];
    if (a < b) { ++i; ++cnt; }
    else if (b < a) { ++j; ++cnt; }
    else { ++i; ++j; ++cnt; }
  }
  cnt += (n1 - i) + (n2 - j);
  return cnt;
}

// Pure-C++ skimage.filters.threshold_minimum equivalent on 100-bin histogram
inline bool find_bimodal_valley_threshold(const std::vector<double>& scores_sim,
                                          double& thr_out) {
  if (scores_sim.size() < 50) return false;
  double vmin = scores_sim[0], vmax = scores_sim[0];
  for (double s : scores_sim) {
    if (s < vmin) vmin = s;
    if (s > vmax) vmax = s;
  }
  if (!(vmax > vmin + 1e-6)) return false;

  constexpr int NB = 100;
  std::vector<double> hist(NB, 0.0);
  double inv_span = static_cast<double>(NB - 1) / (vmax - vmin);
  for (double s : scores_sim) {
    int b = static_cast<int>((s - vmin) * inv_span);
    if (b < 0) b = 0;
    if (b >= NB) b = NB - 1;
    hist[b] += 1.0;
  }

  std::vector<double> tmp(NB, 0.0);
  std::vector<int> peaks;
  peaks.reserve(32);

  auto find_peaks = [&](const std::vector<double>& h, std::vector<int>& pk) {
    pk.clear();
    double hmax = *std::max_element(h.begin(), h.end());
    double min_prom = hmax * 0.05;
    for (int i = 1; i < NB - 1; ++i) {
      if (h[i] > h[i - 1] && h[i] >= h[i + 1] && h[i] >= min_prom) {
        pk.push_back(i);
      }
    }
  };

  for (int iter = 0; iter < 5000; ++iter) {
    find_peaks(hist, peaks);
    if (peaks.size() <= 2) break;
    tmp[0] = 0.75 * hist[0] + 0.25 * hist[1];
    tmp[NB - 1] = 0.75 * hist[NB - 1] + 0.25 * hist[NB - 2];
    for (int i = 1; i < NB - 1; ++i) {
      tmp[i] = 0.25 * hist[i - 1] + 0.5 * hist[i] + 0.25 * hist[i + 1];
    }
    hist.swap(tmp);
  }

  if (peaks.size() != 2) return false;
  int p_lo = peaks[0], p_hi = peaks[1];
  if (p_hi - p_lo < 3) return false;

  int best_b = p_lo;
  double best_v = hist[p_lo];
  for (int i = p_lo + 1; i < p_hi; ++i) {
    if (hist[i] < best_v) {
      best_v = hist[i];
      best_b = i;
    }
  }
  double cand = vmin + (static_cast<double>(best_b) + 0.5) / static_cast<double>(NB) * (vmax - vmin);
  if (!std::isfinite(cand) || cand <= 0.02 || cand >= 0.95) return false;
  thr_out = cand;
  return true;
}

} // namespace

// ============================================================================
// 1. Zero-Dense HVG Selection + CholeskyQR2 SVD + Virtual Doublet Projection
// ============================================================================
// [[Rcpp::export]]
List fast_doublet_pca_cpp(const S4& counts_mat,
                          int n_pcs = 30,
                          double min_counts = 3.0,
                          int min_cells = 3,
                          double min_mean = 0.0125,
                          double max_mean = 3.0,
                          double min_disp = 0.5,
                          int n_hvg_max = 0,
                          double sim_doublet_ratio = 2.0,
                          double umi_subsampling = 1.0,
                          bool log_transform = false,
                          bool mean_center = true,
                          bool normalize_variance = true,
                          int q_iter = 3,
                          int n_threads = 24,
                          int seed = 42,
                          const IntegerVector& col_idx1 = IntegerVector::create(),
                          std::string reference = "scanpy",
                          bool compute_sim_depth = true) {
  BlasThreadGuard blas_guard(1);

  if (reference != "scanpy" && reference != "scrublet") {
    stop("reference must be 'scanpy' or 'scrublet', got '%s'.", reference.c_str());
  }
  const bool ref_scrublet = (reference == "scrublet");
  if (!std::isfinite(sim_doublet_ratio) || sim_doublet_ratio <= 0.0) {
    stop("sim_doublet_ratio must be positive finite.");
  }
  if (!std::isfinite(umi_subsampling) || umi_subsampling <= 0.0 || umi_subsampling > 1.0) {
    stop("umi_subsampling must be in (0, 1].");
  }

  IntegerVector dims = counts_mat.slot("Dim");
  if (dims.size() < 2) stop("Invalid dgCMatrix Dim slot.");
  int G = dims[0];
  int N_mat = dims[1];
  int N = (col_idx1.size() > 0) ? col_idx1.size() : N_mat;
  if (G < 2 || N < 5) stop("Matrix too small for doublet detection (need >=2 genes, >=5 cells).");

  std::vector<int> cols(N);
  if (col_idx1.size() > 0) {
    const int* cptr = col_idx1.begin();
    for (int j = 0; j < N; ++j) {
      int c = cptr[j] - 1;
      if (c < 0 || c >= N_mat) stop("col_idx1 out of bounds [1, ncol(counts_mat)].");
      cols[j] = c;
    }
  } else {
    for (int j = 0; j < N; ++j) cols[j] = j;
  }

  IntegerVector i_vec = counts_mat.slot("i");
  IntegerVector p_vec = counts_mat.slot("p");
  NumericVector x_vec = counts_mat.slot("x");
  if (p_vec.size() != N_mat + 1 || i_vec.size() != x_vec.size() ||
      p_vec[0] != 0 || p_vec[N_mat] != i_vec.size()) {
    stop("Corrupt dgCMatrix slots in fast_doublet_pca_cpp.");
  }
  const int*    ci = i_vec.begin();
  const int*    cp = p_vec.begin();
  const double* cx = x_vec.begin();

  int T = effective_threads(n_threads);

  // 1. Single-pass cell UMI, cell nFeature, gene nnz, gene sum
  //    P0-15 FIX: pre-allocate all T thread buffers OUTSIDE OpenMP parallel region!
  std::vector<double>  cell_umi(N, 0.0);
  std::vector<int32_t> cell_ngenes(N, 0);
  std::vector<std::vector<int32_t>>     t_gnnz(T, std::vector<int32_t>(G, 0));
  std::vector<std::vector<long double>> t_gsum(T, std::vector<long double>(G, 0.0L));
  std::atomic<int> err_code(0);

#ifdef _OPENMP
  #pragma omp parallel num_threads(T)
#endif
  {
    int tid = current_thread_id();
    auto& gn = t_gnnz[tid];
    auto& gs = t_gsum[tid];
#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (int j = 0; j < N; ++j) {
      if (err_code.load(std::memory_order_relaxed) != 0) continue;
      int col = cols[j];
      int s = cp[col], e = cp[col + 1];
      double u = 0.0;
      int32_t ng = 0;
      for (int idx = s; idx < e; ++idx) {
        int g = ci[idx];
        if (g < 0 || g >= G) { err_code.store(3, std::memory_order_relaxed); break; }
        double v = cx[idx];
        if (!std::isfinite(v)) { err_code.store(1, std::memory_order_relaxed); break; }
        if (v < 0.0) { err_code.store(2, std::memory_order_relaxed); break; }
        if (v > 0.0) {
          u += v;
          ng++;
          gn[g]++;
          gs[g] += static_cast<long double>(v);
        }
      }
      cell_umi[j] = u;
      cell_ngenes[j] = ng;
    }
  }
  {
    int ec = err_code.load();
    if (ec == 1) stop("fast_doublet_pca_cpp: non-finite (NA/NaN/Inf) value in counts matrix.");
    if (ec == 2) stop("fast_doublet_pca_cpp: negative count in counts matrix.");
    if (ec == 3) stop("fast_doublet_pca_cpp: corrupt dgCMatrix row index.");
  }

  std::vector<int32_t> gene_ncells(G, 0);
  std::vector<double>  gene_sum(G, 0.0);
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int g = 0; g < G; ++g) {
    int32_t nc = 0;
    long double gs = 0.0L;
    for (int t = 0; t < T; ++t) { nc += t_gnnz[t][g]; gs += t_gsum[t][g]; }
    gene_ncells[g] = nc;
    gene_sum[g] = static_cast<double>(gs);
  }

  // Median total UMI (matching scanpy.pp.normalize_total(target_sum=None))
  std::vector<double> pos_umi;
  pos_umi.reserve(N);
  for (int j = 0; j < N; ++j) if (cell_umi[j] > 0.0) pos_umi.push_back(cell_umi[j]);
  double med_umi = pos_umi.empty() ? 1e4 : fast_median(std::move(pos_umi));
  if (med_umi <= 0.0) med_umi = 1e4;

  // 2. Scanpy-exact 20-bin normalized dispersion HVG selection (single pass over sparse counts)
  std::vector<uint8_t> cand_gene(G, 0);
  int n_cand = 0;
  for (int g = 0; g < G; ++g) {
    if (gene_ncells[g] >= min_cells && gene_sum[g] >= min_counts) {
      cand_gene[g] = 1;
      n_cand++;
    }
  }
  // P1-15 FIX: recompute n_cand cleanly without double-counting already selected genes
  if (n_cand < 10) {
    n_cand = 0;
    for (int g = 0; g < G; ++g) {
      if (gene_ncells[g] >= 1) {
        cand_gene[g] = 1;
        n_cand++;
      } else {
        cand_gene[g] = 0;
      }
    }
  }
  if (n_cand < 2) stop("Fewer than 2 expressed genes available for doublet detection.");

  // P0-15 FIX: pre-allocate all T thread buffers OUTSIDE OpenMP parallel region!
  std::vector<std::vector<long double>> t_nsum(T, std::vector<long double>(G, 0.0L));
  std::vector<std::vector<long double>> t_nsq(T, std::vector<long double>(G, 0.0L));
#ifdef _OPENMP
  #pragma omp parallel num_threads(T)
#endif
  {
    int tid = current_thread_id();
    auto& s1 = t_nsum[tid];
    auto& s2 = t_nsq[tid];
#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (int j = 0; j < N; ++j) {
      double u = cell_umi[j];
      if (u <= 0.0) continue;
      double fac = med_umi / u;
      int col = cols[j];
      int s = cp[col], e = cp[col + 1];
      for (int idx = s; idx < e; ++idx) {
        int g = ci[idx];
        if (!cand_gene[g]) continue;
        double nv = cx[idx] * fac;
        s1[g] += static_cast<long double>(nv);
        s2[g] += static_cast<long double>(nv) * static_cast<long double>(nv);
      }
    }
  }

  std::vector<double> mean_log(G, 0.0), disp_log(G, -1e9), disp_norm(G, -1e9);
  std::vector<int> valid_g;
  valid_g.reserve(n_cand);
  long double Nd = static_cast<long double>(N);
  long double invNm1 = (N > 1) ? (1.0L / (Nd - 1.0L)) : 1.0L;
  double min_ml = 1e9, max_ml = -1e9;

  for (int g = 0; g < G; ++g) {
    if (!cand_gene[g]) continue;
    long double s1 = 0.0L, s2 = 0.0L;
    for (int t = 0; t < T; ++t) { s1 += t_nsum[t][g]; s2 += t_nsq[t][g]; }
    long double mu = s1 / Nd;
    if (mu <= 1e-12L) continue;
    long double vr = (s2 - Nd * mu * mu) * invNm1;
    if (vr < 0.0L) vr = 0.0L;
    double ml = std::log1p(static_cast<double>(mu));
    double dl = std::log(std::max(1e-12, static_cast<double>(vr / mu)));
    mean_log[g] = ml;
    disp_log[g] = dl;
    if (ml < min_ml) min_ml = ml;
    if (ml > max_ml) max_ml = ml;
    valid_g.push_back(g);
  }
  if (static_cast<int>(valid_g.size()) < 2) {
    stop("Fewer than 2 valid expressed genes available for doublet detection.");
  }

  // 20 equal-width bins on mean_log (matching scanpy.pp.highly_variable_genes seurat flavor)
  constexpr int NBINS = 20;
  std::vector<std::vector<int>> bins(NBINS);
  double span = std::max(1e-9, max_ml - min_ml);
  for (int g : valid_g) {
    int b = static_cast<int>((mean_log[g] - min_ml) / span * NBINS);
    if (b < 0) b = 0;
    if (b >= NBINS) b = NBINS - 1;
    bins[b].push_back(g);
  }
  for (int b = 0; b < NBINS; ++b) {
    const auto& bg = bins[b];
    if (bg.empty()) continue;
    double m = 0.0;
    for (int g : bg) m += disp_log[g];
    m /= static_cast<double>(bg.size());
    double v = 0.0;
    if (bg.size() > 1) {
      for (int g : bg) { double d = disp_log[g] - m; v += d * d; }
      v /= static_cast<double>(bg.size() - 1);
    }
    double sd = std::sqrt(v);
    for (int g : bg) {
      disp_norm[g] = (sd > 1e-12) ? ((disp_log[g] - m) / sd) : 0.0;
    }
  }

  std::vector<int> hvg_idx;
  hvg_idx.reserve(valid_g.size());
  if (n_hvg_max > 0) {
    hvg_idx = valid_g;
    std::sort(hvg_idx.begin(), hvg_idx.end(),
              [&](int a, int b) {
                return (disp_norm[a] != disp_norm[b]) ? (disp_norm[a] > disp_norm[b]) : (a < b);
              });
    if (static_cast<int>(hvg_idx.size()) > n_hvg_max) hvg_idx.resize(n_hvg_max);
    std::sort(hvg_idx.begin(), hvg_idx.end());
  } else {
    for (int g : valid_g) {
      if (mean_log[g] >= min_mean && mean_log[g] <= max_mean && disp_norm[g] >= min_disp) {
        hvg_idx.push_back(g);
      }
    }
    int min_req = std::min<int>(static_cast<int>(valid_g.size()), std::max(50, n_pcs * 3));
    if (static_cast<int>(hvg_idx.size()) < min_req) {
      hvg_idx = valid_g;
      std::sort(hvg_idx.begin(), hvg_idx.end(),
                [&](int a, int b) {
                  return (disp_norm[a] != disp_norm[b]) ? (disp_norm[a] > disp_norm[b]) : (a < b);
                });
      hvg_idx.resize(std::min<int>(static_cast<int>(hvg_idx.size()), std::max(min_req, 500)));
      std::sort(hvg_idx.begin(), hvg_idx.end());
    }
  }

  int H = static_cast<int>(hvg_idx.size());
  int K = std::min({n_pcs, H, N});
  if (K > 2) K = std::min({n_pcs, std::max(2, H - 1), std::max(2, N - 1)});
  if (K < 1) K = 1;

  std::vector<int> g2h(G, -1);
  for (int h = 0; h < H; ++h) g2h[hvg_idx[h]] = h;

  // 3. Extract compact HVG-only CSC + reference-exact normalization factors
  //    reference == "scanpy":
  //      - log_transform == false: N_H(x_H) = 1e6 * x_H / hvg_umi
  //        (exact algebraic identity with N_H(m * x_H / cell_umi))
  //      - log_transform == true : N_H(log1p(m * x_H / cell_umi))
  //        (matches scanpy 1.11/1.13: total-count median norm BEFORE log1p, then HVG 1e6 norm!)
  //    reference == "scrublet":
  //      - log_transform == false: 1e6 * x_H / cell_umi
  //      - log_transform == true : log10(1 + 1e6 * x_H / cell_umi)
  constexpr double TARGET_SUM = 1e6;
  std::vector<int64_t> hp(N + 1, 0);
  std::vector<double>  hvg_umi(N, 0.0);
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int j = 0; j < N; ++j) {
    int col = cols[j];
    int s = cp[col], e = cp[col + 1];
    int64_t cnt = 0;
    double u = 0.0;
    for (int idx = s; idx < e; ++idx) {
      int h = g2h[ci[idx]];
      if (h >= 0 && cx[idx] > 0.0) {
        cnt++;
        u += cx[idx];
      }
    }
    hp[j + 1] = cnt;
    hvg_umi[j] = u;
  }
  for (int j = 0; j < N; ++j) hp[j + 1] += hp[j];
  int64_t h_nnz = hp[N];

  std::vector<int32_t> hi(static_cast<size_t>(h_nnz));
  std::vector<double>  hx(static_cast<size_t>(h_nnz));
  std::vector<double>  obs_pre_fac(N, 0.0);
  std::vector<double>  obs_post_fac(N, 0.0);

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int j = 0; j < N; ++j) {
    int col = cols[j];
    int s = cp[col], e = cp[col + 1];
    int64_t dst = hp[j];

    double pre_f = 0.0;
    if (ref_scrublet) {
      pre_f = (cell_umi[j] > 0.0) ? (TARGET_SUM / cell_umi[j]) : 0.0;
    } else if (log_transform) {
      pre_f = (cell_umi[j] > 0.0) ? (med_umi / cell_umi[j]) : 0.0;
    } else {
      pre_f = 1.0;
    }
    obs_pre_fac[j] = pre_f;

    double s_log = 0.0;
    for (int idx = s; idx < e; ++idx) {
      int h = g2h[ci[idx]];
      if (h >= 0 && cx[idx] > 0.0) {
        hi[static_cast<size_t>(dst)] = h;
        double v = cx[idx];
        hx[static_cast<size_t>(dst)] = v;
        if (!ref_scrublet && log_transform && pre_f > 0.0) {
          s_log += std::log1p(v * pre_f);
        }
        dst++;
      }
    }
    if (ref_scrublet) {
      obs_post_fac[j] = 1.0;
    } else if (log_transform) {
      obs_post_fac[j] = (s_log > 0.0) ? (TARGET_SUM / s_log) : 0.0;
    } else {
      obs_post_fac[j] = (hvg_umi[j] > 0.0) ? (TARGET_SUM / hvg_umi[j]) : 0.0;
    }
  }

  auto calc_obs_norm = [&](int j, double v) -> double {
    if (ref_scrublet) {
      double scaled = v * obs_pre_fac[j];
      return log_transform ? std::log10(1.0 + scaled) : scaled;
    } else {
      return log_transform ? (std::log1p(v * obs_pre_fac[j]) * obs_post_fac[j])
                           : (v * obs_post_fac[j]);
    }
  };
  auto obs_is_active = [&](int j) -> bool {
    return ref_scrublet ? (obs_pre_fac[j] > 0.0) : (obs_post_fac[j] > 0.0);
  };

  // Compute per-HVG mean & stdev on normalized obs matrix (zero dense!)
  std::vector<std::vector<long double>> th_m(T, std::vector<long double>(H, 0.0L));
  std::vector<std::vector<long double>> th_s2(T, std::vector<long double>(H, 0.0L));

#ifdef _OPENMP
  #pragma omp parallel num_threads(T)
#endif
  {
    int tid = current_thread_id();
    auto& sm = th_m[tid];
    auto& s2 = th_s2[tid];
#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (int j = 0; j < N; ++j) {
      if (!obs_is_active(j)) continue;
      int64_t s = hp[j], e = hp[j + 1];
      for (int64_t idx = s; idx < e; ++idx) {
        int h = hi[static_cast<size_t>(idx)];
        double xv = calc_obs_norm(j, hx[static_cast<size_t>(idx)]);
        sm[h] += static_cast<long double>(xv);
        s2[h] += static_cast<long double>(xv) * static_cast<long double>(xv);
      }
    }
  }

  std::vector<double> g_scale(H, 1.0), g_shift(H, 0.0);
  for (int h = 0; h < H; ++h) {
    long double s1 = 0.0L, s2 = 0.0L;
    for (int t = 0; t < T; ++t) { s1 += th_m[t][h]; s2 += th_s2[t][h]; }
    long double mu = s1 / Nd;
    long double vr = (s2 - Nd * mu * mu) * invNm1;
    double sd = (vr > 0.0L) ? std::sqrt(static_cast<double>(vr)) : 0.0;
    double sc = 1.0;
    if (normalize_variance) sc = (sd > 1e-12) ? (1.0 / sd) : 0.0;
    g_scale[h] = sc;
    g_shift[h] = mean_center ? (static_cast<double>(mu) * sc) : 0.0;
  }

  // 4. Zero-Dense Sparse + Low-Rank CholeskyQR2 Randomized SVD on obs (N x H)
  //    A[j, h] = (x_norm[j, h] * g_scale[h]) - g_shift[h]
  int L = std::min({K + 15, H, N});
  std::mt19937_64 rng(static_cast<uint64_t>(seed));
  std::normal_distribution<double> ndist(0.0, 1.0);

  std::vector<double> Omega(static_cast<size_t>(H) * static_cast<size_t>(L));
  for (size_t idx = 0; idx < Omega.size(); ++idx) Omega[idx] = ndist(rng);

  std::vector<float>  Y(static_cast<size_t>(N) * static_cast<size_t>(L), 0.0f);
  std::vector<double> W(static_cast<size_t>(H) * static_cast<size_t>(L), 0.0);

  // Helper: Y = A * M (M is H x L row-major double, Y is N x L row-major float)
  auto apply_A = [&](const std::vector<double>& M_mat, std::vector<float>& Y_out) {
    std::vector<double> shift_M(L, 0.0);
    for (int h = 0; h < H; ++h) {
      double b = g_shift[h];
      if (b == 0.0) continue;
      const double* mr = &M_mat[static_cast<size_t>(h) * static_cast<size_t>(L)];
      for (int c = 0; c < L; ++c) shift_M[c] += b * mr[c];
    }
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      std::vector<double> acc(L);
#ifdef _OPENMP
      #pragma omp for schedule(static)
#endif
      for (int j = 0; j < N; ++j) {
        for (int c = 0; c < L; ++c) acc[c] = -shift_M[c];
        if (obs_is_active(j)) {
          int64_t s = hp[j], e = hp[j + 1];
          for (int64_t idx = s; idx < e; ++idx) {
            int h = hi[static_cast<size_t>(idx)];
            double sc = g_scale[h];
            if (sc == 0.0) continue;
            double wval = calc_obs_norm(j, hx[static_cast<size_t>(idx)]) * sc;
            const double* mr = &M_mat[static_cast<size_t>(h) * static_cast<size_t>(L)];
            for (int c = 0; c < L; ++c) acc[c] += wval * mr[c];
          }
        }
        float* yr = &Y_out[static_cast<size_t>(j) * static_cast<size_t>(L)];
        for (int c = 0; c < L; ++c) yr[c] = static_cast<float>(acc[c]);
      }
    }
  };

  // P0-15 FIX: Pre-allocate ALL T thread-local scratch buffers OUTSIDE parallel regions!
  // Using long double accumulation also makes W virtually bit-invariant across thread counts!
  std::vector<std::vector<long double>> t_qsum_buf(T, std::vector<long double>(L, 0.0L));
  std::vector<std::vector<long double>> t_W_buf(
    T, std::vector<long double>(static_cast<size_t>(H) * static_cast<size_t>(L), 0.0L)
  );

  // Helper: W = A^T * Q (Q is N x L row-major float, W is H x L row-major double)
  auto apply_AT = [&](const std::vector<float>& Q_mat, std::vector<double>& W_out) {
    for (int t = 0; t < T; ++t) {
      std::fill(t_qsum_buf[t].begin(), t_qsum_buf[t].end(), 0.0L);
      std::fill(t_W_buf[t].begin(), t_W_buf[t].end(), 0.0L);
    }

#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      int tid = current_thread_id();
      auto& qs = t_qsum_buf[tid];
      auto& wl = t_W_buf[tid];
#ifdef _OPENMP
      #pragma omp for schedule(static)
#endif
      for (int j = 0; j < N; ++j) {
        const float* qr = &Q_mat[static_cast<size_t>(j) * static_cast<size_t>(L)];
        for (int c = 0; c < L; ++c) qs[c] += static_cast<long double>(qr[c]);
        if (!obs_is_active(j)) continue;
        int64_t s = hp[j], e = hp[j + 1];
        for (int64_t idx = s; idx < e; ++idx) {
          int h = hi[static_cast<size_t>(idx)];
          double sc = g_scale[h];
          if (sc == 0.0) continue;
          long double wval = static_cast<long double>(calc_obs_norm(j, hx[static_cast<size_t>(idx)]) * sc);
          long double* wr = &wl[static_cast<size_t>(h) * static_cast<size_t>(L)];
          for (int c = 0; c < L; ++c) wr[c] += wval * static_cast<long double>(qr[c]);
        }
      }
    }

    std::vector<long double> q_col_sum(L, 0.0L);
    for (int c = 0; c < L; ++c) {
      long double s = 0.0L;
      for (int t = 0; t < T; ++t) s += t_qsum_buf[t][c];
      q_col_sum[c] = s;
    }

    W_out.resize(static_cast<size_t>(H) * static_cast<size_t>(L));
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(T)
#endif
    for (int h = 0; h < H; ++h) {
      long double b = static_cast<long double>(g_shift[h]);
      double* wr = &W_out[static_cast<size_t>(h) * static_cast<size_t>(L)];
      for (int c = 0; c < L; ++c) {
        long double acc = -b * q_col_sum[c];
        for (int t = 0; t < T; ++t) acc += t_W_buf[t][static_cast<size_t>(h) * static_cast<size_t>(L) + c];
        wr[c] = static_cast<double>(acc);
      }
    }
  };

  // Randomized subspace iteration (BLAS locked to 1 via BlasThreadGuard)
  apply_A(Omega, Y);
  cholqr2_rows_inplace(Y, N, L, T);
  for (int it = 0; it < q_iter; ++it) {
    apply_AT(Y, W);
    apply_A(W, Y);
    cholqr2_rows_inplace(Y, N, L, T);
  }
  apply_AT(Y, W); // W = A^T Q (H x L), so B = Q^T A = W^T (L x H)

  // Tiny SVD of B (L x H) via Armadillo with explicit status check (P1-15)
  arma::mat B_arma(L, H);
  for (int h = 0; h < H; ++h) {
    const double* wr = &W[static_cast<size_t>(h) * static_cast<size_t>(L)];
    for (int c = 0; c < L; ++c) B_arma(c, h) = wr[c];
  }
  arma::mat U_b, V_b;
  arma::vec s_b;
  bool svd_ok = arma::svd_econ(U_b, s_b, V_b, B_arma, "both", "dc");
  if (!svd_ok) svd_ok = arma::svd_econ(U_b, s_b, V_b, B_arma, "both", "std");
  if (!svd_ok || static_cast<int>(V_b.n_rows) != H || static_cast<int>(V_b.n_cols) < K) {
    stop("SVD failed in fast_doublet_pca_cpp.");
  }

  // Deterministic sign convention: largest |loading| per PC is positive
  for (int k = 0; k < K; ++k) {
    double max_abs = -1.0, sign = 1.0;
    for (int h = 0; h < H; ++h) {
      double v = V_b(h, k);
      if (std::abs(v) > max_abs) { max_abs = std::abs(v); sign = (v < 0.0) ? -1.0 : 1.0; }
    }
    if (sign < 0.0) {
      V_b.col(k) *= -1.0;
      U_b.col(k) *= -1.0;
    }
  }

  // Check N + n_sim 32-bit R matrix row limit (P1-15)
  int64_t n_sim64 = std::max<int64_t>(1, static_cast<int64_t>(std::llround(static_cast<double>(N) * sim_doublet_ratio)));
  if (static_cast<int64_t>(N) + n_sim64 > static_cast<int64_t>(std::numeric_limits<int>::max())) {
    stop("Total cells (n_obs + n_sim) exceeds 32-bit R matrix row limit.");
  }
  int n_sim = static_cast<int>(n_sim64);
  int N_tot = N + n_sim;

  // Prepare unified affine loading operator V_row (H x K) & zero-cell projection
  std::vector<double> zero_proj(K, 0.0);
  std::vector<double> V_row(static_cast<size_t>(H) * static_cast<size_t>(K));
  for (int h = 0; h < H; ++h) {
    for (int k = 0; k < K; ++k) {
      double vhk = V_b(h, k);
      V_row[static_cast<size_t>(h) * static_cast<size_t>(K) + k] = vhk;
      zero_proj[k] -= g_shift[h] * vhk;
    }
  }

  // Allocate combined embedding matrix Z_all (N_tot x K, column-major R NumericMatrix)
  NumericMatrix Z_all(N_tot, K);
  double* zptr = Z_all.begin();

  // P0-16 FIX: Compute Z_obs = A_obs * V using the EXACT same sparse projection operator
  // as Z_sim = A_sim * V so fast-path convex combination and slow-path direct projection
  // share the exact same affine operator to machine precision!
#ifdef _OPENMP
  #pragma omp parallel num_threads(T)
#endif
  {
    std::vector<double> proj(K);
#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (int j = 0; j < N; ++j) {
      for (int k = 0; k < K; ++k) proj[k] = zero_proj[k];
      if (obs_is_active(j)) {
        int64_t s = hp[j], e = hp[j + 1];
        for (int64_t idx = s; idx < e; ++idx) {
          int h = hi[static_cast<size_t>(idx)];
          double sc = g_scale[h];
          if (sc == 0.0) continue;
          double wv = calc_obs_norm(j, hx[static_cast<size_t>(idx)]) * sc;
          const double* vr = &V_row[static_cast<size_t>(h) * static_cast<size_t>(K)];
          for (int k = 0; k < K; ++k) proj[k] += wv * vr[k];
        }
      }
      for (int k = 0; k < K; ++k) {
        zptr[static_cast<size_t>(k) * static_cast<size_t>(N_tot) + j] = proj[k];
      }
    }
  }

  // 5. P1-12 FIX: Unbiased parent pair sampling (uniform over all distinct pairs a != b!)
  IntegerMatrix parents(n_sim, 2);
  int* p1_ptr = parents.begin();
  int* p2_ptr = parents.begin() + n_sim;
  std::mt19937_64 sim_rng(static_cast<uint64_t>(seed) + 1337ULL);
  std::uniform_int_distribution<int> udist(0, N - 1);
  std::uniform_int_distribution<int> udist_other(0, std::max(0, N - 2));
  for (int m = 0; m < n_sim; ++m) {
    int a = udist(sim_rng);
    int b = (N > 1) ? udist_other(sim_rng) : 0;
    if (N > 1 && b >= a) b += 1;
    p1_ptr[m] = a + 1;
    p2_ptr[m] = b + 1;
  }

  // Skip unused sorted_union_count depth work when compute_sim_depth == false (Scrublet mode!)
  NumericVector sim_umi(compute_sim_depth ? n_sim : 0);
  IntegerVector sim_ngenes(compute_sim_depth ? n_sim : 0);
  double* su_ptr = compute_sim_depth ? sim_umi.begin() : nullptr;
  int*    sn_ptr = compute_sim_depth ? sim_ngenes.begin() : nullptr;

  bool exact_affine_fastpath = (!log_transform && umi_subsampling >= 0.999999);
  const uint64_t seed_mix = static_cast<uint64_t>(seed) * 0x517cc1b727220a95ULL;

#ifdef _OPENMP
  #pragma omp parallel num_threads(T)
#endif
  {
    std::vector<double> proj(K);
    std::vector<std::pair<int32_t, double>> merged_h;
#ifdef _OPENMP
    #pragma omp for schedule(dynamic, 256)
#endif
    for (int m = 0; m < n_sim; ++m) {
      int a = p1_ptr[m] - 1;
      int b = p2_ptr[m] - 1;
      if (compute_sim_depth) {
        int ca = cols[a];
        int cb = cols[b];
        su_ptr[m] = (cell_umi[a] + cell_umi[b]) * umi_subsampling;
        sn_ptr[m] = sorted_union_count(ci + cp[ca], cp[ca + 1] - cp[ca],
                                       ci + cp[cb], cp[cb + 1] - cp[cb]);
      }

      int row_dst = N + m;
      if (exact_affine_fastpath) {
        // Exact machine-precision affine convex-combination identity:
        // - scanpy  : weights proportional to hvg_umi[a], hvg_umi[b]
        // - scrublet: weights proportional to cell_umi[a], cell_umi[b]
        double wa_num = ref_scrublet ? cell_umi[a] : hvg_umi[a];
        double wb_num = ref_scrublet ? cell_umi[b] : hvg_umi[b];
        double wsum = wa_num + wb_num;
        if (wsum > 0.0) {
          double wa = wa_num / wsum;
          double wb = wb_num / wsum;
          for (int k = 0; k < K; ++k) {
            double za = zptr[static_cast<size_t>(k) * static_cast<size_t>(N_tot) + a];
            double zb = zptr[static_cast<size_t>(k) * static_cast<size_t>(N_tot) + b];
            zptr[static_cast<size_t>(k) * static_cast<size_t>(N_tot) + row_dst] = wa * za + wb * zb;
          }
        } else {
          for (int k = 0; k < K; ++k) {
            zptr[static_cast<size_t>(k) * static_cast<size_t>(N_tot) + row_dst] = zero_proj[k];
          }
        }
      } else {
        // P1-13 FIX: Per-simulated-cell deterministic RNG keyed ONLY by (seed, m),
        // completely independent of thread count and OpenMP dynamic scheduling!
        std::mt19937_64 mrng;
        bool do_sub = (umi_subsampling < 0.999999);
        if (do_sub) {
          mrng.seed(splitmix64_hash(seed_mix ^ static_cast<uint64_t>(m + 1)));
        }

        int64_t ia = hp[a], ea = hp[a + 1];
        int64_t ib = hp[b], eb = hp[b + 1];
        double denom = 0.0;
        double hvg_sub_sum = 0.0;
        merged_h.clear();
        merged_h.reserve(static_cast<size_t>((ea - ia) + (eb - ib)));

        while (ia < ea || ib < eb) {
          int32_t h;
          double val;
          if (ib >= eb || (ia < ea && hi[static_cast<size_t>(ia)] < hi[static_cast<size_t>(ib)])) {
            h = hi[static_cast<size_t>(ia)]; val = hx[static_cast<size_t>(ia)]; ++ia;
          } else if (ia >= ea || hi[static_cast<size_t>(ib)] < hi[static_cast<size_t>(ia)]) {
            h = hi[static_cast<size_t>(ib)]; val = hx[static_cast<size_t>(ib)]; ++ib;
          } else {
            h = hi[static_cast<size_t>(ia)];
            val = hx[static_cast<size_t>(ia)] + hx[static_cast<size_t>(ib)];
            ++ia; ++ib;
          }
          if (do_sub && val > 0.0) {
            int iv = static_cast<int>(std::llround(val));
            if (iv > 0) {
              std::binomial_distribution<int> bdist(iv, umi_subsampling);
              val = static_cast<double>(bdist(mrng));
            }
          }
          if (val > 0.0) {
            hvg_sub_sum += val;
            if (ref_scrublet) {
              merged_h.emplace_back(h, val);
            } else {
              // Matches Scanpy automatic sim branch: raw HVG merge -> log1p -> HVG 1e6 norm
              double tv = log_transform ? std::log1p(val) : val;
              denom += tv;
              merged_h.emplace_back(h, tv);
            }
          }
        }

        for (int k = 0; k < K; ++k) proj[k] = zero_proj[k];
        if (ref_scrublet) {
          double sim_tot = cell_umi[a] + cell_umi[b];
          if (do_sub) {
            double non_hvg = std::max(0.0, sim_tot - (hvg_umi[a] + hvg_umi[b]));
            int non_iv = static_cast<int>(std::llround(non_hvg));
            double non_sub = 0.0;
            if (non_iv > 0) {
              std::binomial_distribution<int> bdist(non_iv, umi_subsampling);
              non_sub = static_cast<double>(bdist(mrng));
            }
            sim_tot = hvg_sub_sum + non_sub;
          }
          if (sim_tot > 0.0) {
            double inv_T = TARGET_SUM / sim_tot;
            for (const auto& kv : merged_h) {
              double sc = g_scale[kv.first];
              if (sc == 0.0) continue;
              double scaled = kv.second * inv_T;
              double xv = log_transform ? std::log10(1.0 + scaled) : scaled;
              double wv = xv * sc;
              const double* vr = &V_row[static_cast<size_t>(kv.first) * static_cast<size_t>(K)];
              for (int k = 0; k < K; ++k) proj[k] += wv * vr[k];
            }
          }
        } else if (denom > 0.0) {
          double inv_d = TARGET_SUM / denom;
          for (const auto& kv : merged_h) {
            double sc = g_scale[kv.first];
            if (sc == 0.0) continue;
            double wv = kv.second * inv_d * sc;
            const double* vr = &V_row[static_cast<size_t>(kv.first) * static_cast<size_t>(K)];
            for (int k = 0; k < K; ++k) proj[k] += wv * vr[k];
          }
        }
        for (int k = 0; k < K; ++k) {
          zptr[static_cast<size_t>(k) * static_cast<size_t>(N_tot) + row_dst] = proj[k];
        }
      }
    }
  }

  return List::create(
    _["Z_all"]       = Z_all,
    _["n_obs"]       = N,
    _["n_sim"]       = n_sim,
    _["n_hvg"]       = H,
    _["n_pcs"]       = K,
    _["parents"]     = parents,
    _["obs_umi"]     = wrap(cell_umi),
    _["obs_ngenes"]  = wrap(cell_ngenes),
    _["sim_umi"]     = sim_umi,
    _["sim_ngenes"]  = sim_ngenes
  );
}

// ============================================================================
// 2. OpenMP Exact Bayesian Scrublet + scDblFinder-Inspired Hybrid Scorer
// ============================================================================
// [[Rcpp::export]]
List fast_doublet_score_cpp(const IntegerMatrix& knn_idx,   // (n_obs + n_sim_q) x K_raw (1-based)
                            const NumericMatrix& knn_dist,  // (n_obs + n_sim_q) x K_raw
                            int n_obs,
                            int n_sim,
                            int k_adj,
                            double expected_doublet_rate = 0.06,
                            double stdev_doublet_rate = 0.02,
                            const NumericVector& obs_umi = NumericVector::create(),
                            const IntegerVector& obs_ngenes = IntegerVector::create(),
                            const NumericVector& sim_umi = NumericVector::create(),
                            const IntegerVector& sim_ngenes = IntegerVector::create(),
                            bool mode_hybrid = false,
                            double threshold_in = -1.0,
                            double max_doublet_rate = -1.0,
                            int n_threads = 24) {
  BlasThreadGuard blas_guard(1);
  int N_q = knn_idx.nrow();
  int K_raw = knn_idx.ncol();
  int N_tot = n_obs + n_sim;
  if (N_q < n_obs || N_q > N_tot) stop("knn_idx row count must be in [n_obs, n_obs + n_sim]");
  int n_sim_q = N_q - n_obs;
  if (knn_dist.nrow() != N_q || knn_dist.ncol() != K_raw) stop("knn_dist dimension mismatch");
  if (k_adj < 1) k_adj = 1;
  if (k_adj > K_raw) k_adj = K_raw;

  const int*    idx_ptr = knn_idx.begin();
  const double* dst_ptr = knn_dist.begin();

  double rho = std::max(1e-4, std::min(0.5, expected_doublet_rate));
  double se_rho = std::max(1e-5, stdev_doublet_rate);
  double r_ratio = static_cast<double>(n_sim) / static_cast<double>(n_obs);
  int k_small = std::max(5, std::min(k_adj, k_adj / 3));

  int T = effective_threads(n_threads);

  std::vector<double> ld_all(N_q, 0.0);
  std::vector<double> se_all(N_q, 0.0);
  std::vector<double> f_w_small(mode_hybrid ? N_q : 1, 0.0);
  std::vector<double> f_w_full(mode_hybrid ? N_q : 1, 0.0);
  std::vector<double> f_dratio(mode_hybrid ? N_q : 1, 0.0);

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int i = 0; i < N_q; ++i) {
    int n_used = 0;
    int n_sim_nb = 0;

    double w_s_num = 0.0, w_s_den = 0.0;
    double w_f_num = 0.0, w_f_den = 0.0;
    double d_obs_sum = 0.0, d_sim_sum = 0.0;
    int c_obs = 0, c_sim = 0;
    double sigma_s = 1.0, sigma_f = 1.0;

    if (mode_hybrid) {
      int u = 0;
      double d_mid_s = 1.0, d_mid_f = 1.0;
      int mid_s = std::max(1, k_small / 2);
      int mid_f = std::max(1, k_adj / 2);
      for (int c = 0; c < K_raw && u < k_adj; ++c) {
        int raw_nb = idx_ptr[static_cast<size_t>(c) * N_q + i];
        if (raw_nb == NA_INTEGER) continue;
        int nb = raw_nb - 1;
        if (nb == i || nb < 0 || nb >= N_tot) continue;
        double d = dst_ptr[static_cast<size_t>(c) * N_q + i];
        u++;
        if (u == mid_s) d_mid_s = d;
        if (u == mid_f) d_mid_f = d;
      }
      sigma_s = std::max(d_mid_s, 1e-4);
      sigma_f = std::max(d_mid_f, 1e-4);
    }

    double inv_2s2 = 0.5 / (sigma_s * sigma_s);
    double inv_2f2 = 0.5 / (sigma_f * sigma_f);

    for (int c = 0; c < K_raw && n_used < k_adj; ++c) {
      int raw_nb = idx_ptr[static_cast<size_t>(c) * N_q + i];
      if (raw_nb == NA_INTEGER) continue;
      int nb = raw_nb - 1;
      if (nb == i || nb < 0 || nb >= N_tot) continue;
      bool is_s = (nb >= n_obs);
      if (is_s) n_sim_nb++;

      if (mode_hybrid) {
        double d = dst_ptr[static_cast<size_t>(c) * N_q + i];
        double wf = std::exp(-d * d * inv_2f2);
        w_f_den += wf;
        if (is_s) w_f_num += wf;
        if (n_used < k_small) {
          double ws = std::exp(-d * d * inv_2s2);
          w_s_den += ws;
          if (is_s) w_s_num += ws;
          if (is_s) { d_sim_sum += d; c_sim++; }
          else      { d_obs_sum += d; c_obs++; }
        }
      }
      n_used++;
    }

    double n_eff = static_cast<double>(std::max(1, n_used));
    double q = (static_cast<double>(n_sim_nb) + 1.0) / (n_eff + 2.0);
    double denom = 1.0 - rho - q * (1.0 - rho - rho / r_ratio);
    if (denom < 1e-12) denom = 1e-12;
    double ld = (q * rho / r_ratio) / denom;
    if (ld < 0.0) ld = 0.0;
    if (ld > 1.0) ld = 1.0;

    double se_q = std::sqrt(q * (1.0 - q) / (n_eff + 3.0));
    double t1 = (se_q / q) * (1.0 - rho);
    double t2 = (se_rho / rho) * (1.0 - q);
    double se_ld = (q * rho / r_ratio) / (denom * denom) * std::sqrt(t1 * t1 + t2 * t2);

    ld_all[i] = ld;
    se_all[i] = se_ld;

    if (mode_hybrid) {
      double ws_prop = (w_s_den > 1e-12) ? (w_s_num / w_s_den) : q;
      double wf_prop = (w_f_den > 1e-12) ? (w_f_num / w_f_den) : q;
      f_w_small[i] = ws_prop;
      f_w_full[i]  = wf_prop;
      double d_o = (c_obs > 0) ? (d_obs_sum / c_obs) : (sigma_s * 1.5);
      double d_s = (c_sim > 0) ? (d_sim_sum / c_sim) : (sigma_s * 1.5);
      double dr = std::log((d_o + 1e-4) / (d_s + 1e-4));
      if (dr < -3.0) dr = -3.0;
      if (dr >  3.0) dr =  3.0;
      f_dratio[i] = dr;
    }
  }

  std::vector<double> score_all = ld_all;
  std::vector<double> hybrid_beta(7, 0.0);
  const bool used_hybrid = (mode_hybrid && n_sim_q >= 20);

  // Optional scDblFinder-inspired 2-round iteratively decontaminated IRLS classifier
  if (used_hybrid) {
    bool has_depth = (obs_umi.size() == n_obs && obs_ngenes.size() == n_obs &&
                      sim_umi.size() >= n_sim_q && sim_ngenes.size() >= n_sim_q);
    std::vector<double> z_nf(N_q, 0.0), z_nu(N_q, 0.0);
    if (has_depth) {
      std::vector<double> lf(n_obs), lu(n_obs);
      for (int i = 0; i < n_obs; ++i) {
        lf[i] = std::log1p(std::max(0.0, static_cast<double>(obs_ngenes[i])));
        lu[i] = std::log1p(std::max(0.0, obs_umi[i]));
      }
      double med_f = fast_median(lf), med_u = fast_median(lu);
      std::vector<double> df(n_obs), du(n_obs);
      for (int i = 0; i < n_obs; ++i) {
        df[i] = std::abs(lf[i] - med_f);
        du[i] = std::abs(lu[i] - med_u);
      }
      double mad_f = std::max(1e-3, 1.4826 * fast_median(std::move(df)));
      double mad_u = std::max(1e-3, 1.4826 * fast_median(std::move(du)));
      for (int i = 0; i < n_obs; ++i) {
        z_nf[i] = std::max(-3.0, std::min(3.0, (lf[i] - med_f) / mad_f));
        z_nu[i] = std::max(-3.0, std::min(3.0, (lu[i] - med_u) / mad_u));
      }
      for (int m = 0; m < n_sim_q; ++m) {
        double lfm = std::log1p(std::max(0.0, static_cast<double>(sim_ngenes[m])));
        double lum = std::log1p(std::max(0.0, sim_umi[m]));
        z_nf[n_obs + m] = std::max(-3.0, std::min(3.0, (lfm - med_f) / mad_f));
        z_nu[n_obs + m] = std::max(-3.0, std::min(3.0, (lum - med_u) / mad_u));
      }
    }

    constexpr int P = 7;
    std::vector<double> X(static_cast<size_t>(N_q) * P, 0.0);
    double mu[6] = {0}, sd[6] = {0, 0, 0, 0, 0, 0};
    std::vector<double> f1_raw(N_q);
    for (int i = 0; i < N_q; ++i) {
      double p = std::max(1e-5, std::min(1.0 - 1e-5, ld_all[i]));
      f1_raw[i] = std::log(p / (1.0 - p));
      mu[0] += f1_raw[i];
      mu[1] += f_w_small[i];
      mu[2] += f_w_full[i];
      mu[3] += f_dratio[i];
      mu[4] += z_nf[i];
      mu[5] += z_nu[i];
    }
    for (int j = 0; j < 6; ++j) mu[j] /= static_cast<double>(N_q);
    for (int i = 0; i < N_q; ++i) {
      double v[6] = {f1_raw[i], f_w_small[i], f_w_full[i], f_dratio[i], z_nf[i], z_nu[i]};
      for (int j = 0; j < 6; ++j) { double d = v[j] - mu[j]; sd[j] += d * d; }
    }
    for (int j = 0; j < 6; ++j) sd[j] = std::max(1e-6, std::sqrt(sd[j] / static_cast<double>(N_q)));

#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(T)
#endif
    for (int i = 0; i < N_q; ++i) {
      double* xr = &X[static_cast<size_t>(i) * P];
      xr[0] = 1.0;
      xr[1] = (f1_raw[i]    - mu[0]) / sd[0];
      xr[2] = (f_w_small[i] - mu[1]) / sd[1];
      xr[3] = (f_w_full[i]  - mu[2]) / sd[2];
      xr[4] = (f_dratio[i]  - mu[3]) / sd[3];
      xr[5] = has_depth ? ((z_nf[i] - mu[4]) / sd[4]) : 0.0;
      xr[6] = has_depth ? ((z_nu[i] - mu[5]) / sd[5]) : 0.0;
    }

    double scale_lam = std::max(1.0, static_cast<double>(n_obs) / 1000.0);
    double lam[P] = {1e-4, 2.0 * scale_lam, 2.0 * scale_lam, 2.0 * scale_lam,
                     4.0 * scale_lam, 40.0 * scale_lam, 40.0 * scale_lam};

    std::vector<double> sample_w(N_q, 1.0);
    double sim_class_w = static_cast<double>(n_obs) / static_cast<double>(n_sim_q);
    for (int i = n_obs; i < N_q; ++i) sample_w[i] = sim_class_w;

    std::vector<double> beta(P, 0.0);
    beta[1] = 1.0;

    std::vector<std::vector<long double>> t_H(T, std::vector<long double>(P * P, 0.0L));
    std::vector<std::vector<long double>> t_g(T, std::vector<long double>(P, 0.0L));

    for (int round = 0; round < 2; ++round) {
      if (round == 1) {
        double sum_obs_w = 0.0;
        for (int i = 0; i < n_obs; ++i) {
          const double* xr = &X[static_cast<size_t>(i) * P];
          double eta = 0.0;
          for (int a = 0; a < P; ++a) eta += xr[a] * beta[a];
          double p1 = 1.0 / (1.0 + std::exp(-std::max(-20.0, std::min(20.0, eta))));
          double wi = 1.0 - std::min(0.85, p1);
          sample_w[i] = wi * wi;
          sum_obs_w += sample_w[i];
        }
        double sim_w_new = sum_obs_w / static_cast<double>(n_sim_q);
        for (int i = n_obs; i < N_q; ++i) sample_w[i] = sim_w_new;
      }

      for (int it = 0; it < 10; ++it) {
        for (int t = 0; t < T; ++t) {
          std::fill(t_H[t].begin(), t_H[t].end(), 0.0L);
          std::fill(t_g[t].begin(), t_g[t].end(), 0.0L);
        }

#ifdef _OPENMP
        #pragma omp parallel num_threads(T)
#endif
        {
          int tid = current_thread_id();
          auto& Hl = t_H[tid];
          auto& gl = t_g[tid];
#ifdef _OPENMP
          #pragma omp for schedule(static)
#endif
          for (int i = 0; i < N_q; ++i) {
            const double* xr = &X[static_cast<size_t>(i) * P];
            double eta = 0.0;
            for (int a = 0; a < P; ++a) eta += xr[a] * beta[a];
            eta = std::max(-25.0, std::min(25.0, eta));
            double p = 1.0 / (1.0 + std::exp(-eta));
            double y = (i >= n_obs) ? 1.0 : 0.0;
            double sw = sample_w[i];
            long double diff = static_cast<long double>(sw * (y - p));
            long double w = static_cast<long double>(sw * std::max(1e-6, p * (1.0 - p)));
            for (int a = 0; a < P; ++a) {
              gl[a] += diff * static_cast<long double>(xr[a]);
              long double wxa = w * static_cast<long double>(xr[a]);
              for (int b = a; b < P; ++b) {
                Hl[a * P + b] += wxa * static_cast<long double>(xr[b]);
              }
            }
          }
        }

        std::vector<double> Hmat(P * P, 0.0), grad(P, 0.0);
        for (int a = 0; a < P; ++a) {
          long double gs = 0.0L;
          for (int t = 0; t < T; ++t) gs += t_g[t][a];
          grad[a] = static_cast<double>(gs) - lam[a] * beta[a];
          for (int b = a; b < P; ++b) {
            long double hs = 0.0L;
            for (int t = 0; t < T; ++t) hs += t_H[t][a * P + b];
            double hsd = static_cast<double>(hs);
            if (a == b) hsd += lam[a];
            Hmat[a * P + b] = hsd;
            Hmat[b * P + a] = hsd;
          }
        }

        tiny_chol_solve(Hmat, P, grad, 1);
        double step_norm = 0.0;
        for (int a = 0; a < P; ++a) {
          beta[a] += grad[a];
          step_norm += grad[a] * grad[a];
        }
        if (step_norm < 1e-10) break;
      }
    }

    hybrid_beta = beta;
    double log_prior_odds = std::log(rho / (1.0 - rho));
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(T)
#endif
    for (int i = 0; i < N_q; ++i) {
      const double* xr = &X[static_cast<size_t>(i) * P];
      double eta = 0.0;
      for (int a = 0; a < P; ++a) eta += xr[a] * beta[a];
      double log_post = std::max(-25.0, std::min(25.0, eta + log_prior_odds));
      score_all[i] = 1.0 / (1.0 + std::exp(-log_post));
    }
  }

  std::vector<double> scores_obs(score_all.begin(), score_all.begin() + n_obs);
  std::vector<double> scores_sim(score_all.begin() + n_obs, score_all.end());

  double thr = 0.25;
  std::string thr_source = "user";
  if (threshold_in > 0.0 && threshold_in < 1.0) {
    thr = threshold_in;
    thr_source = "user";
  } else {
    double auto_thr = 0.25;
    if (find_bimodal_valley_threshold(scores_sim, auto_thr)) {
      thr = auto_thr;
      thr_source = "auto_bimodal";
    } else {
      std::vector<double> sorted_obs = scores_obs;
      std::sort(sorted_obs.begin(), sorted_obs.end());
      double target_frac = std::max(0.005, std::min(0.25, rho * 0.85));
      int q_idx = static_cast<int>(std::floor((1.0 - target_frac) * static_cast<double>(n_obs)));
      q_idx = std::max(0, std::min(n_obs - 1, q_idx));
      thr = std::max(0.20, std::min(0.85, sorted_obs[q_idx]));
      thr_source = "auto_quantile_fallback";
    }
  }

  int n_called = 0;
  for (int i = 0; i < n_obs; ++i) if (scores_obs[i] > thr) n_called++;
  double det_rate = static_cast<double>(n_called) / static_cast<double>(n_obs);

  if (max_doublet_rate > 0.0 && max_doublet_rate < 1.0 && det_rate > max_doublet_rate) {
    std::vector<double> sorted_obs = scores_obs;
    std::sort(sorted_obs.begin(), sorted_obs.end());
    int cap_idx = static_cast<int>(std::floor((1.0 - max_doublet_rate) * static_cast<double>(n_obs)));
    cap_idx = std::max(0, std::min(n_obs - 1, cap_idx));
    thr = sorted_obs[cap_idx];
    thr_source = thr_source + "_capped";
    n_called = 0;
    for (int i = 0; i < n_obs; ++i) if (scores_obs[i] > thr) n_called++;
    det_rate = static_cast<double>(n_called) / static_cast<double>(n_obs);
  }

  int n_sim_above = 0;
  for (int m = 0; m < n_sim_q; ++m) if (scores_sim[m] > thr) n_sim_above++;
  double detectable_frac = (n_sim_q > 0) ? (static_cast<double>(n_sim_above) / static_cast<double>(n_sim_q)) : 1.0;
  double overall_rate = (detectable_frac > 1e-6) ? (det_rate / detectable_frac) : det_rate;

  // P1-14 FIX: Never borrow Scrublet SE for Hybrid z_score; return NA_REAL when no valid SE!
  LogicalVector pred_obs(n_obs);
  NumericVector z_obs(n_obs);
  NumericVector err_obs(n_obs);
  NumericVector scrub_obs(n_obs);
  for (int i = 0; i < n_obs; ++i) {
    pred_obs[i]  = (scores_obs[i] > thr);
    scrub_obs[i] = ld_all[i];
    if (used_hybrid) {
      err_obs[i] = NA_REAL;
      z_obs[i]   = NA_REAL;
    } else {
      err_obs[i] = se_all[i];
      z_obs[i]   = (se_all[i] > 1e-12) ? ((scores_obs[i] - thr) / se_all[i]) : NA_REAL;
    }
  }

  return List::create(
    _["doublet_score"]        = wrap(scores_obs),
    _["scrublet_score"]       = scrub_obs,
    _["doublet_scores_sim"]   = wrap(scores_sim),
    _["doublet_error"]        = err_obs,
    _["z_score"]              = z_obs,
    _["predicted_doublet"]    = pred_obs,
    _["threshold"]            = thr,
    _["threshold_source"]     = thr_source,
    _["detected_doublet_rate"]= det_rate,
    _["detectable_fraction"]  = detectable_frac,
    _["overall_doublet_rate"] = overall_rate,
    _["expected_doublet_rate"]= rho,
    _["k_adj"]                = k_adj,
    _["hybrid_weights"]       = wrap(hybrid_beta)
  );
}

// ============================================================================
// 3. FAISS-Inspired IVF-Flat SIMD KNN Engine
//    - Uses difference-squared (qv[d] - xv[d])^2 to avoid float catastrophic
//      cancellation on large-offset vectors (e.g. 1000 vs 1000.125)
//    - Deterministic ID tie-breaking + exact double final Euclidean distances
// ============================================================================
// [[Rcpp::export]]
List fast_ivf_knn_cpp(const NumericMatrix& Z_all, // N_tot x D (column-major R matrix)
                      int n_query,                // query first n_query rows (1..N_tot)
                      int k,                      // number of nearest neighbors
                      int n_centroids = 0,        // 0 = auto ~ sqrt(N)/2
                      int n_probe = 0,            // 0 = auto (>=12% buckets, min 16)
                      int n_threads = 24,
                      int seed = 42) {
  BlasThreadGuard blas_guard(1);
  int N = Z_all.nrow();
  int D = Z_all.ncol();
  if (n_query <= 0 || n_query > N) n_query = N;
  if (k <= 0) k = 1;
  if (k > N) k = N;

  int T = effective_threads(n_threads);
  int Dp = ((D + 7) / 8) * 8;
  std::vector<float> Zf(static_cast<size_t>(N) * static_cast<size_t>(Dp), 0.0f);

  const double* zptr = Z_all.begin();
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int i = 0; i < N; ++i) {
    float* dst = &Zf[static_cast<size_t>(i) * static_cast<size_t>(Dp)];
    for (int d = 0; d < D; ++d) {
      dst[d] = static_cast<float>(zptr[static_cast<size_t>(d) * static_cast<size_t>(N) + i]);
    }
  }

  auto exact_l2_double = [&](int a, int b) -> double {
    double s = 0.0;
    for (int d = 0; d < D; ++d) {
      double diff = zptr[static_cast<size_t>(d) * static_cast<size_t>(N) + a] -
                    zptr[static_cast<size_t>(d) * static_cast<size_t>(N) + b];
      s += diff * diff;
    }
    return std::sqrt(s);
  };

  IntegerMatrix out_idx(n_query, k);
  NumericMatrix out_dist(n_query, k);
  int*    oi_ptr = out_idx.begin();
  double* od_ptr = out_dist.begin();

  struct DistId {
    float d2;
    int   id;
  };
  // Deterministic comparator (max-heap pops larger d2, or larger id on exact ties)
  auto heap_cmp = [](const DistId& a, const DistId& b) {
    return (a.d2 != b.d2) ? (a.d2 < b.d2) : (a.id < b.id);
  };
  auto sort_cmp = [](const DistId& a, const DistId& b) {
    return (a.d2 != b.d2) ? (a.d2 < b.d2) : (a.id < b.id);
  };

  // Fast Path A: Exact SIMD Brute-Force for small/medium samples (N <= 4000)
  if (N <= 4000) {
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      std::vector<DistId> heap;
      heap.reserve(k + 1);
#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 32)
#endif
      for (int q = 0; q < n_query; ++q) {
        const float* qv = &Zf[static_cast<size_t>(q) * static_cast<size_t>(Dp)];
        heap.clear();
        DistId worst = {std::numeric_limits<float>::infinity(), std::numeric_limits<int>::max()};

        for (int j = 0; j < N; ++j) {
          const float* xv = &Zf[static_cast<size_t>(j) * static_cast<size_t>(Dp)];
          float d2 = 0.0f;
#ifdef _OPENMP
          #pragma omp simd reduction(+:d2)
#endif
          for (int d = 0; d < Dp; ++d) {
            float diff = qv[d] - xv[d];
            d2 += diff * diff;
          }
          DistId cand = {d2, j};
          if (static_cast<int>(heap.size()) < k) {
            heap.push_back(cand);
            if (static_cast<int>(heap.size()) == k) {
              std::make_heap(heap.begin(), heap.end(), heap_cmp);
              worst = heap[0];
            }
          } else if (sort_cmp(cand, worst)) {
            std::pop_heap(heap.begin(), heap.end(), heap_cmp);
            heap.back() = cand;
            std::push_heap(heap.begin(), heap.end(), heap_cmp);
            worst = heap[0];
          }
        }
        // Refine exact double-precision distances & stable sort
        std::vector<std::pair<double, int>> exact_nb(k);
        for (int c = 0; c < k; ++c) {
          exact_nb[c] = {exact_l2_double(q, heap[c].id), heap[c].id};
        }
        std::sort(exact_nb.begin(), exact_nb.end(),
                  [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
                    return (a.first != b.first) ? (a.first < b.first) : (a.second < b.second);
                  });
        for (int c = 0; c < k; ++c) {
          oi_ptr[static_cast<size_t>(c) * static_cast<size_t>(n_query) + q] = exact_nb[c].second + 1;
          od_ptr[static_cast<size_t>(c) * static_cast<size_t>(n_query) + q] = exact_nb[c].first;
        }
      }
    }
    return List::create(_["idx"] = out_idx, _["dist"] = out_dist, _["mode"] = "exact_simd");
  }

  // Fast Path B: FAISS-Style IVF-Flat Contiguous Voronoi Buckets + SIMD Multi-Probe
  int C = n_centroids;
  if (C <= 0) {
    C = static_cast<int>(std::round(0.6 * std::sqrt(static_cast<double>(N))));
    C = std::max(32, std::min(256, C));
  }
  C = std::min(C, N / 4);
  int P = n_probe;
  if (P <= 0) {
    P = std::max(12, static_cast<int>(std::ceil(C * 0.12)));
    P = std::min(C, std::max(P, 16));
  }
  P = std::min(C, std::max(1, P));

  int n_sub = std::min(N, std::max(4000, C * 100));
  std::mt19937_64 rng(static_cast<uint64_t>(seed) + 7777ULL);
  std::vector<int> sub_ids(n_sub);
  std::uniform_int_distribution<int> udist(0, N - 1);
  for (int i = 0; i < n_sub; ++i) sub_ids[i] = udist(rng);

  std::vector<float> cent(static_cast<size_t>(C) * static_cast<size_t>(Dp), 0.0f);
  for (int c = 0; c < C; ++c) {
    int id = sub_ids[static_cast<size_t>(c) * static_cast<size_t>(n_sub) / C];
    std::memcpy(&cent[static_cast<size_t>(c) * static_cast<size_t>(Dp)],
                &Zf[static_cast<size_t>(id) * static_cast<size_t>(Dp)],
                static_cast<size_t>(Dp) * sizeof(float));
  }

  std::vector<int> sub_assign(n_sub, 0);
  for (int it = 0; it < 7; ++it) {
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(T)
#endif
    for (int s = 0; s < n_sub; ++s) {
      const float* xv = &Zf[static_cast<size_t>(sub_ids[s]) * static_cast<size_t>(Dp)];
      int best_c = 0;
      float best_v = std::numeric_limits<float>::infinity();
      for (int c = 0; c < C; ++c) {
        const float* cv = &cent[static_cast<size_t>(c) * static_cast<size_t>(Dp)];
        float d2 = 0.0f;
#ifdef _OPENMP
        #pragma omp simd reduction(+:d2)
#endif
        for (int d = 0; d < Dp; ++d) {
          float diff = xv[d] - cv[d];
          d2 += diff * diff;
        }
        if (d2 < best_v) { best_v = d2; best_c = c; }
      }
      sub_assign[s] = best_c;
    }
    std::vector<double> c_sum(static_cast<size_t>(C) * static_cast<size_t>(Dp), 0.0);
    std::vector<int> c_cnt(C, 0);
    for (int s = 0; s < n_sub; ++s) {
      int c = sub_assign[s];
      c_cnt[c]++;
      const float* xv = &Zf[static_cast<size_t>(sub_ids[s]) * static_cast<size_t>(Dp)];
      double* cs = &c_sum[static_cast<size_t>(c) * static_cast<size_t>(Dp)];
      for (int d = 0; d < D; ++d) cs[d] += static_cast<double>(xv[d]);
    }
    for (int c = 0; c < C; ++c) {
      if (c_cnt[c] == 0) continue;
      double inv = 1.0 / static_cast<double>(c_cnt[c]);
      float* cv = &cent[static_cast<size_t>(c) * static_cast<size_t>(Dp)];
      const double* cs = &c_sum[static_cast<size_t>(c) * static_cast<size_t>(Dp)];
      for (int d = 0; d < D; ++d) cv[d] = static_cast<float>(cs[d] * inv);
    }
  }

  std::vector<int> assign(N, 0);
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int i = 0; i < N; ++i) {
    const float* xv = &Zf[static_cast<size_t>(i) * static_cast<size_t>(Dp)];
    int best_c = 0;
    float best_v = std::numeric_limits<float>::infinity();
    for (int c = 0; c < C; ++c) {
      const float* cv = &cent[static_cast<size_t>(c) * static_cast<size_t>(Dp)];
      float d2 = 0.0f;
#ifdef _OPENMP
      #pragma omp simd reduction(+:d2)
#endif
      for (int d = 0; d < Dp; ++d) {
        float diff = xv[d] - cv[d];
        d2 += diff * diff;
      }
      if (d2 < best_v) { best_v = d2; best_c = c; }
    }
    assign[i] = best_c;
  }

  std::vector<int> buck_off(C + 1, 0);
  for (int i = 0; i < N; ++i) buck_off[assign[i] + 1]++;
  for (int c = 0; c < C; ++c) buck_off[c + 1] += buck_off[c];

  std::vector<int>   buck_ids(N);
  std::vector<float> buck_Z(static_cast<size_t>(N) * static_cast<size_t>(Dp));
  std::vector<int>   cursor = buck_off;

  for (int i = 0; i < N; ++i) {
    int pos = cursor[assign[i]]++;
    buck_ids[pos] = i;
    std::memcpy(&buck_Z[static_cast<size_t>(pos) * static_cast<size_t>(Dp)],
                &Zf[static_cast<size_t>(i) * static_cast<size_t>(Dp)],
                static_cast<size_t>(Dp) * sizeof(float));
  }

  int min_cands = std::min(N, std::max(k * 18, 3500));

#ifdef _OPENMP
  #pragma omp parallel num_threads(T)
#endif
  {
    std::vector<DistId> c_order(C);
    std::vector<DistId> heap;
    heap.reserve(k + 1);
    std::vector<std::pair<double, int>> exact_nb(k);

    auto push_cand = [&](float d2, int id, DistId& worst) {
      DistId cand = {d2, id};
      if (static_cast<int>(heap.size()) < k) {
        heap.push_back(cand);
        if (static_cast<int>(heap.size()) == k) {
          std::make_heap(heap.begin(), heap.end(), heap_cmp);
          worst = heap[0];
        }
      } else if (sort_cmp(cand, worst)) {
        std::pop_heap(heap.begin(), heap.end(), heap_cmp);
        heap.back() = cand;
        std::push_heap(heap.begin(), heap.end(), heap_cmp);
        worst = heap[0];
      }
    };

#ifdef _OPENMP
    #pragma omp for schedule(dynamic, 64)
#endif
    for (int q = 0; q < n_query; ++q) {
      const float* qv = &Zf[static_cast<size_t>(q) * static_cast<size_t>(Dp)];

      for (int c = 0; c < C; ++c) {
        const float* cv = &cent[static_cast<size_t>(c) * static_cast<size_t>(Dp)];
        float d2 = 0.0f;
#ifdef _OPENMP
        #pragma omp simd reduction(+:d2)
#endif
        for (int d = 0; d < Dp; ++d) {
          float diff = qv[d] - cv[d];
          d2 += diff * diff;
        }
        c_order[c] = {d2, c};
      }
      std::sort(c_order.begin(), c_order.end(), sort_cmp);

      heap.clear();
      DistId worst = {std::numeric_limits<float>::infinity(), std::numeric_limits<int>::max()};
      int scanned = 0;

      for (int pb = 0; pb < C; ++pb) {
        if (pb >= P && scanned >= min_cands) break;
        int c = c_order[pb].id;
        int s = buck_off[c];
        int e = buck_off[c + 1];
        scanned += (e - s);

        int pos = s;
        for (; pos + 3 < e; pos += 4) {
          const float* x0 = &buck_Z[static_cast<size_t>(pos)     * static_cast<size_t>(Dp)];
          const float* x1 = &buck_Z[static_cast<size_t>(pos + 1) * static_cast<size_t>(Dp)];
          const float* x2 = &buck_Z[static_cast<size_t>(pos + 2) * static_cast<size_t>(Dp)];
          const float* x3 = &buck_Z[static_cast<size_t>(pos + 3) * static_cast<size_t>(Dp)];
          float d0 = 0.0f, d1 = 0.0f, d2 = 0.0f, d3 = 0.0f;
#ifdef _OPENMP
          #pragma omp simd reduction(+:d0,d1,d2,d3)
#endif
          for (int d = 0; d < Dp; ++d) {
            float qd = qv[d];
            float df0 = qd - x0[d]; d0 += df0 * df0;
            float df1 = qd - x1[d]; d1 += df1 * df1;
            float df2 = qd - x2[d]; d2 += df2 * df2;
            float df3 = qd - x3[d]; d3 += df3 * df3;
          }
          if (d0 <= worst.d2 || static_cast<int>(heap.size()) < k) push_cand(d0, buck_ids[pos],     worst);
          if (d1 <= worst.d2 || static_cast<int>(heap.size()) < k) push_cand(d1, buck_ids[pos + 1], worst);
          if (d2 <= worst.d2 || static_cast<int>(heap.size()) < k) push_cand(d2, buck_ids[pos + 2], worst);
          if (d3 <= worst.d2 || static_cast<int>(heap.size()) < k) push_cand(d3, buck_ids[pos + 3], worst);
        }
        for (; pos < e; ++pos) {
          const float* xv = &buck_Z[static_cast<size_t>(pos) * static_cast<size_t>(Dp)];
          float d2 = 0.0f;
#ifdef _OPENMP
          #pragma omp simd reduction(+:d2)
#endif
          for (int d = 0; d < Dp; ++d) {
            float diff = qv[d] - xv[d];
            d2 += diff * diff;
          }
          if (d2 <= worst.d2 || static_cast<int>(heap.size()) < k) push_cand(d2, buck_ids[pos], worst);
        }
      }

      for (int c = 0; c < k; ++c) {
        exact_nb[c] = {exact_l2_double(q, heap[c].id), heap[c].id};
      }
      std::sort(exact_nb.begin(), exact_nb.end(),
                [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
                  return (a.first != b.first) ? (a.first < b.first) : (a.second < b.second);
                });
      for (int c = 0; c < k; ++c) {
        oi_ptr[static_cast<size_t>(c) * static_cast<size_t>(n_query) + q] = exact_nb[c].second + 1;
        od_ptr[static_cast<size_t>(c) * static_cast<size_t>(n_query) + q] = exact_nb[c].first;
      }
    }
  }

  return List::create(_["idx"] = out_idx, _["dist"] = out_dist, _["mode"] = "ivf_flat_simd",
                      _["n_centroids"] = C, _["n_probe"] = P);
}
