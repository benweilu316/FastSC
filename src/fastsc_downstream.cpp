// ============================================================================
// FastSC v3.3.1 — Zero-Copy Multi-Layer 40-Core Downstream Engines
// 1. fast_module_score_cpp : Exact Seurat AddModuleScore (collapsed weights,
//                            cache-blocked direct column-major writes)
// 2. fast_ucell_cpp        : Exact UCell 2.6.2 (zero-tie midrank, maxRank cap,
//                            exact O(nnz+V) integer UMI histogram fast path)
// 3. fast_pseudobulk_cpp   : Multi-Layer Pseudobulk + counts_only fast path
// 4. fast_gene_cor_cpp     : Anchor-centered exact Pearson + Plan D exact
//                            double-precision LSD-radix Spearman
// ============================================================================

#include "fastsc_common.h"
#include <limits>

using namespace Rcpp;
using namespace fastsc;

namespace {

static_assert(sizeof(double) == sizeof(uint64_t) && std::numeric_limits<double>::is_iec559,
              "FastSC Plan D downstream rank engine requires IEEE-754 binary64 double.");

inline uint64_t ds_double_to_u64_pos(double x) noexcept {
  uint64_t u = 0;
  std::memcpy(&u, &x, sizeof(u));
  return u;
}

inline double ds_u64_to_double(uint64_t u) noexcept {
  double x = 0.0;
  std::memcpy(&x, &u, sizeof(x));
  return x;
}

template <typename PayloadT>
struct DsSortedView {
  const double*   d_keys;
  const uint64_t* u_keys;
  const PayloadT* payload;
  bool            use_u64;
};

template <typename PayloadT>
struct DsRadixScratch {
  std::vector<uint64_t> u_a;
  std::vector<uint64_t> u_b;
  std::vector<PayloadT> p_a;
  std::vector<PayloadT> p_b;
  std::vector<std::pair<uint64_t, PayloadT>> small_buf;
};

template <typename PayloadT>
inline DsSortedView<PayloadT> ds_sort_pos_double_soa(const double* keys,
                                                     const PayloadT* payloads,
                                                     int64_t nz,
                                                     DsRadixScratch<PayloadT>& sc) {
  if (nz <= 1) {
    return {keys, nullptr, payloads, false};
  }

  if (nz <= 4096) {
    sc.small_buf.resize(static_cast<size_t>(nz));
    uint64_t prev = ds_double_to_u64_pos(keys[0]);
    bool sorted = true;
    sc.small_buf[0] = {prev, payloads[0]};
    for (int64_t i = 1; i < nz; ++i) {
      uint64_t ku = ds_double_to_u64_pos(keys[i]);
      if (ku < prev) sorted = false;
      prev = ku;
      sc.small_buf[static_cast<size_t>(i)] = {ku, payloads[i]};
    }
    if (sorted) {
      return {keys, nullptr, payloads, false};
    }
    std::sort(sc.small_buf.begin(), sc.small_buf.end(),
              [](const std::pair<uint64_t, PayloadT>& a,
                 const std::pair<uint64_t, PayloadT>& b) {
                return a.first < b.first;
              });
    if (sc.u_a.size() < static_cast<size_t>(nz)) sc.u_a.resize(static_cast<size_t>(nz));
    if (sc.p_a.size() < static_cast<size_t>(nz)) sc.p_a.resize(static_cast<size_t>(nz));
    for (int64_t i = 0; i < nz; ++i) {
      sc.u_a[static_cast<size_t>(i)] = sc.small_buf[static_cast<size_t>(i)].first;
      sc.p_a[static_cast<size_t>(i)] = sc.small_buf[static_cast<size_t>(i)].second;
    }
    return {nullptr, sc.u_a.data(), sc.p_a.data(), true};
  }

  uint64_t k0 = ds_double_to_u64_pos(keys[0]);
  uint64_t prev = k0;
  uint64_t diff_or = 0;
  bool sorted = true;
  for (int64_t i = 1; i < nz; ++i) {
    uint64_t ku = ds_double_to_u64_pos(keys[i]);
    diff_or |= (ku ^ k0);
    if (ku < prev) sorted = false;
    prev = ku;
  }
  if (diff_or == 0 || sorted) {
    return {keys, nullptr, payloads, false};
  }

  int active_passes[8];
  int n_active = 0;
  for (int p = 0; p < 8; ++p) {
    if (((diff_or >> (p * 8)) & 0xFFULL) != 0ULL) {
      active_passes[n_active++] = p;
    }
  }

  size_t unz = static_cast<size_t>(nz);
  if (sc.u_a.size() < unz) sc.u_a.resize(unz);
  if (sc.u_b.size() < unz) sc.u_b.resize(unz);
  if (sc.p_b.size() < unz) sc.p_b.resize(unz);
  if (n_active >= 2 && sc.p_a.size() < unz) sc.p_a.resize(unz);

  int64_t hist[8][256];
  for (int a = 0; a < n_active; ++a) {
    std::memset(hist[a], 0, sizeof(hist[a]));
  }
  uint64_t* ua_ptr = sc.u_a.data();
  for (int64_t i = 0; i < nz; ++i) {
    uint64_t ku = ds_double_to_u64_pos(keys[i]);
    ua_ptr[i] = ku;
    for (int a = 0; a < n_active; ++a) {
      int shift = active_passes[a] * 8;
      hist[a][(ku >> shift) & 0xFFULL]++;
    }
  }

  int64_t offsets[256];
  for (int step = 0; step < n_active; ++step) {
    int shift = active_passes[step] * 8;
    int64_t acc = 0;
    for (int b = 0; b < 256; ++b) {
      offsets[b] = acc;
      acc += hist[step][b];
    }

    const uint64_t* src_u;
    uint64_t*       dst_u;
    const PayloadT* src_p;
    PayloadT*       dst_p;
    if ((step & 1) == 0) {
      src_u = sc.u_a.data();
      dst_u = sc.u_b.data();
      src_p = (step == 0) ? payloads : sc.p_a.data();
      dst_p = sc.p_b.data();
    } else {
      src_u = sc.u_b.data();
      dst_u = sc.u_a.data();
      src_p = sc.p_b.data();
      dst_p = sc.p_a.data();
    }

    for (int64_t i = 0; i < nz; ++i) {
      uint64_t ku = src_u[i];
      uint32_t bucket = static_cast<uint32_t>((ku >> shift) & 0xFFULL);
      int64_t dst = offsets[bucket]++;
      dst_u[dst] = ku;
      dst_p[dst] = src_p[i];
    }
  }

  if ((n_active & 1) == 1) {
    return {nullptr, sc.u_b.data(), sc.p_b.data(), true};
  }
  return {nullptr, sc.u_a.data(), sc.p_a.data(), true};
}

inline void ds_throw_count_error(int ec, const char* fn_name) {
  if (ec == 1) stop("%s: non-finite (NA/NaN/Inf) value encountered in counts matrix.", fn_name);
  if (ec == 2) stop("%s: negative count encountered in counts matrix.", fn_name);
  if (ec == 3) stop("%s: corrupt dgCMatrix row index out of [0, nrow).", fn_name);
  if (ec == 4) stop("%s: normalized expression overflowed to non-finite value.", fn_name);
}

inline int ds_choose_logical_blocks(int64_t n_cells, int T) {
  if (n_cells <= 1) return 1;
  int64_t target = std::max<int64_t>(static_cast<int64_t>(T) * 4, (n_cells + 4095) / 4096);
  target = std::min<int64_t>(256, target);
  target = std::min<int64_t>(n_cells, target);
  return static_cast<int>(std::max<int64_t>(1, target));
}

} // namespace

// ============================================================================
// 1. Exact Seurat AddModuleScore via Collapsed Sparse Linear Weights
//    Cache-blocked 512-cell direct column-major writes (eliminates N*M transpose!)
// ============================================================================
// [[Rcpp::export]]
NumericMatrix fast_module_score_cpp(const List& counts_list,
                                    const NumericVector& cell_umi,
                                    const IntegerVector& gene_idx1,   // 1-based gene indices
                                    const IntegerVector& mod_idx1,    // 1-based module indices
                                    const NumericVector& weights,     // collapsed weight per (gene, mod)
                                    int n_modules,
                                    double scale_factor = 10000.0,
                                    int n_threads = 24,
                                    bool show_progress = false) {
  BlasThreadGuard blas_guard(1);
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());
  if (static_cast<int64_t>(cell_umi.size()) != N) stop("cell_umi length mismatch");
  int E = gene_idx1.size();
  if (mod_idx1.size() != E || weights.size() != E) stop("gene/mod/weights length mismatch");
  if (n_modules < 1) stop("n_modules must be >= 1");
  if (!std::isfinite(scale_factor) || scale_factor <= 0.0) stop("scale_factor must be positive finite");

  const double* umi = cell_umi.begin();
  for (int64_t j = 0; j < N; ++j) {
    if (!std::isfinite(umi[j]) || umi[j] < 0.0) {
      stop("fast_module_score_cpp: cell_umi contains non-finite or negative values.");
    }
  }

  // Build CSR index: gene g -> list of (mod_id, weight)
  std::vector<int> g_ptr(G + 1, 0);
  for (int e = 0; e < E; ++e) {
    int g = gene_idx1[e] - 1;
    int m = mod_idx1[e] - 1;
    if (g >= 0 && g < G && m >= 0 && m < n_modules) g_ptr[g + 1]++;
  }
  for (int g = 0; g < G; ++g) g_ptr[g + 1] += g_ptr[g];
  std::vector<int>    g_mod(g_ptr[G]);
  std::vector<double> g_wt(g_ptr[G]);
  std::vector<int>    cur = g_ptr;
  for (int e = 0; e < E; ++e) {
    int g = gene_idx1[e] - 1;
    int m = mod_idx1[e] - 1;
    if (g >= 0 && g < G && m >= 0 && m < n_modules) {
      int pos = cur[g]++;
      g_mod[pos] = m;
      g_wt[pos]  = weights[e];
    }
  }

  std::vector<int64_t> col_off(K + 1, 0);
  for (int k = 0; k < K; ++k) col_off[k + 1] = col_off[k] + views[k].ncol;

  int T = effective_threads(n_threads);
  NumericMatrix out(N, n_modules);
  double* optr = out.begin();

  // Cache-blocked cell tiles: write directly into column-major R matrix (zero N*M scratch!)
  const int cb = std::max(1, std::min(512, 16384 / std::max(1, n_modules)));
  FastSCProgress prog("ModuleScore", N, show_progress, false, "cells", 150, N >= 5000);

  for (int k = 0; k < K; ++k) {
    const auto& v = views[k];
    int64_t off = col_off[k];
    const int wave_step = show_progress ? 65536 : std::max(1, v.ncol);
    for (int w0 = 0; w0 < v.ncol; w0 += wave_step) {
      int w1 = std::min(v.ncol, w0 + wave_step);
      int n_tiles = (w1 - w0 + cb - 1) / cb;
      std::atomic<int> err_code(0);

#ifdef _OPENMP
      #pragma omp parallel num_threads(T)
#endif
      {
        std::vector<double> tile(static_cast<size_t>(cb) * static_cast<size_t>(n_modules));
        int local_err = 0;
#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 1)
#endif
        for (int ti = 0; ti < n_tiles; ++ti) {
          if (local_err != 0) continue;
          int j0 = w0 + ti * cb;
          int j1 = std::min(w1, j0 + cb);
          int nj = j1 - j0;
          std::memset(tile.data(), 0,
                      static_cast<size_t>(nj) * static_cast<size_t>(n_modules) * sizeof(double));

          for (int jj = 0; jj < nj; ++jj) {
            int j = j0 + jj;
            int64_t gcell = off + j;
            double u = umi[gcell];
            if (u > 0.0) {
              double inv_u = scale_factor / u;
              double* sc = &tile[static_cast<size_t>(jj) * static_cast<size_t>(n_modules)];
              int ps = v.p[j], pe = v.p[j + 1];
              for (int idx = ps; idx < pe; ++idx) {
                int g = v.i[idx];
                if (static_cast<unsigned>(g) >= static_cast<unsigned>(G)) { local_err = 3; break; }
                double raw = v.x[idx];
                if (!(raw > 0.0 && raw < 1e300)) {
                  if (raw == 0.0) continue;
                  if (!std::isfinite(raw)) { local_err = 1; break; }
                  if (raw < 0.0) { local_err = 2; break; }
                }
                int gs = g_ptr[g], ge = g_ptr[g + 1];
                if (gs == ge) continue;
                double lv = std::log1p(raw * inv_u);
                for (int p = gs; p < ge; ++p) {
                  sc[g_mod[p]] += lv * g_wt[p];
                }
              }
              if (local_err != 0) break;
            }
          }

          if (local_err == 0) {
            for (int m = 0; m < n_modules; ++m) {
              double* dst = optr + static_cast<size_t>(m) * static_cast<size_t>(N) +
                            static_cast<size_t>(off + j0);
              for (int jj = 0; jj < nj; ++jj) {
                dst[jj] = tile[static_cast<size_t>(jj) * static_cast<size_t>(n_modules) + m];
              }
            }
          }
          prog.add(nj);
        }
        if (local_err != 0) {
          int expected = 0;
          err_code.compare_exchange_strong(expected, local_err, std::memory_order_relaxed);
        }
      }
      int ec = err_code.load();
      if (ec != 0) ds_throw_count_error(ec, "fast_module_score_cpp");
      if (show_progress) prog.render_current();
    }
  }
  {
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%lld cells x %d modules",
                  static_cast<long long>(N), n_modules);
    prog.finish(sum_buf);
  }
  return out;
}

// ============================================================================
// 2. Exact Parallel UCell Mann-Whitney U Rank Scoring (UCell 2.6.2 exact!)
//    - Effective max_rank_eff = min(max_rank, G); rejects signatures > max_rank_eff
//    - Explicit zero-tie midrank = nz + 0.5 * (G - nz + 1) when <= max_rank_eff
//    - Exact O(nnz + V) integer UMI histogram fast path (V = 512) with 0.0 error
//    - 512-cell cache-blocked direct column-major writes (no N*M transpose)
// ============================================================================
// [[Rcpp::export]]
NumericMatrix fast_ucell_cpp(const List& counts_list,
                             const List& pos_gene_lists, // list of 1-based integer vectors
                             const List& neg_gene_lists, // list of 1-based integer vectors (may be empty)
                             const IntegerVector& pos_n_missing,
                             const IntegerVector& neg_n_missing,
                             int max_rank = 1500,
                             double w_neg = 1.0,
                             int n_threads = 24,
                             bool show_progress = false) {
  BlasThreadGuard blas_guard(1);
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());
  int M = pos_gene_lists.size();
  if (G < 1) stop("Expression matrix must have >= 1 gene.");
  if (M < 1) stop("pos_gene_lists must contain >= 1 signature");
  if (neg_gene_lists.size() != M || pos_n_missing.size() != M || neg_n_missing.size() != M) {
    stop("neg_gene_lists / missing count length mismatch");
  }
  if (max_rank < 1) stop("max_rank must be >= 1");

  const int max_rank_eff = std::min(max_rank, G);
  const double max_r_d = static_cast<double>(max_rank_eff);
  const double max_r_plus1 = max_r_d + 1.0;

  const int* pos_miss_ptr = pos_n_missing.begin();
  const int* neg_miss_ptr = neg_n_missing.begin();

  // Flatten positive & negative gene sets and validate against max_rank_eff (UCell 2.6.2)
  std::vector<std::vector<int>> pos_sets(M), neg_sets(M);
  std::vector<uint8_t> gene_needed(G, 0);
  for (int m = 0; m < M; ++m) {
    IntegerVector pv = pos_gene_lists[m];
    for (int i = 0; i < pv.size(); ++i) {
      int g = pv[i] - 1;
      if (g >= 0 && g < G) { pos_sets[m].push_back(g); gene_needed[g] = 1; }
    }
    IntegerVector nv = neg_gene_lists[m];
    for (int i = 0; i < nv.size(); ++i) {
      int g = nv[i] - 1;
      if (g >= 0 && g < G) { neg_sets[m].push_back(g); gene_needed[g] = 1; }
    }
    int lp = static_cast<int>(pos_sets[m].size()) + std::max(0, pos_miss_ptr[m]);
    int ln = static_cast<int>(neg_sets[m].size()) + std::max(0, neg_miss_ptr[m]);
    if (lp > max_rank_eff || ln > max_rank_eff) {
      stop("Signature %d size (%d) exceeds effective max_rank (%d = min(max_rank, n_genes)).",
           m + 1, std::max(lp, ln), max_rank_eff);
    }
  }

  // Compact mapping for genes appearing in >= 1 signature (L1-cache resident)
  std::vector<int> g2loc(G, -1);
  int n_sig_genes = 0;
  for (int g = 0; g < G; ++g) {
    if (gene_needed[g]) g2loc[g] = n_sig_genes++;
  }
  for (int m = 0; m < M; ++m) {
    for (int& g : pos_sets[m]) g = g2loc[g];
    for (int& g : neg_sets[m]) g = g2loc[g];
  }

  std::vector<int64_t> col_off(K + 1, 0);
  for (int k = 0; k < K; ++k) col_off[k + 1] = col_off[k] + views[k].ncol;

  int T = effective_threads(n_threads);
  NumericMatrix out(N, M);
  double* optr = out.begin();

  struct GeneVal { double val; int g_loc; };
  constexpr int HIST_MAX = 64;
  const int cb = std::max(1, std::min(512, 16384 / std::max(1, M)));
  FastSCProgress prog("UCell", N, show_progress, false, "cells", 150, N >= 5000);

  for (int k = 0; k < K; ++k) {
    const auto& v = views[k];
    int64_t off = col_off[k];
    const int wave_step = show_progress ? 65536 : std::max(1, v.ncol);
    for (int w0 = 0; w0 < v.ncol; w0 += wave_step) {
      int w1 = std::min(v.ncol, w0 + wave_step);
      int n_tiles = (w1 - w0 + cb - 1) / cb;
      std::atomic<int> err_code(0);

#ifdef _OPENMP
      #pragma omp parallel num_threads(T)
#endif
      {
        std::vector<GeneVal> buf;
        std::vector<GeneVal> hi_buf;
        std::vector<std::pair<int, int>> sig_int_items;
        buf.reserve(4096);
        hi_buf.reserve(128);
        sig_int_items.reserve(std::max(16, n_sig_genes));

        int hist_cnt[HIST_MAX + 1];
        double bin_rank[HIST_MAX + 1];
        std::memset(hist_cnt, 0, sizeof(hist_cnt));

        // Sentinel -1.0 means "not assigned a positive rank <= max_rank_eff"
        std::vector<double> ranks(std::max(1, n_sig_genes), -1.0);
        std::vector<int> touched;
        touched.reserve(std::max(1, n_sig_genes));
        std::vector<double> tile(static_cast<size_t>(cb) * static_cast<size_t>(M));
        int local_err = 0;

#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 1)
#endif
        for (int ti = 0; ti < n_tiles; ++ti) {
          if (local_err != 0) continue;
          int j0 = w0 + ti * cb;
          int j1 = std::min(w1, j0 + cb);
          int nj = j1 - j0;

          for (int jj = 0; jj < nj; ++jj) {
            int j = j0 + jj;
            int ps = v.p[j], pe = v.p[j + 1];
            double* sc = &tile[static_cast<size_t>(jj) * static_cast<size_t>(M)];

            if (n_sig_genes == 0) {
              for (int m = 0; m < M; ++m) sc[m] = 0.0;
              continue;
            }

            // Single scan: 0 < val <= 64 implies finite positive (zero isfinite() call on >98% counts!)
            bool all_int = true;
            int min_h = HIST_MAX + 1, max_h = 0;
            int n_pos = 0;
            hi_buf.clear();
            sig_int_items.clear();

            for (int idx = ps; idx < pe; ++idx) {
              int g = v.i[idx];
              if (static_cast<unsigned>(g) >= static_cast<unsigned>(G)) { local_err = 3; break; }
              double val = v.x[idx];
              if (val > 0.0 && val <= static_cast<double>(HIST_MAX)) {
                n_pos++;
                if (all_int) {
                  int iv = static_cast<int>(val);
                  if (static_cast<double>(iv) == val) {
                    hist_cnt[iv]++;
                    if (iv < min_h) min_h = iv;
                    if (iv > max_h) max_h = iv;
                    int gl = g2loc[g];
                    if (gl >= 0) sig_int_items.push_back({iv, gl});
                  } else {
                    all_int = false;
                  }
                }
              } else if (val == 0.0) {
                continue;
              } else {
                if (!std::isfinite(val)) { local_err = 1; break; }
                if (val < 0.0) { local_err = 2; break; }
                n_pos++;
                if (all_int) {
                  if (std::floor(val) == val) {
                    hi_buf.push_back({val, g2loc[g]});
                  } else {
                    all_int = false;
                  }
                }
              }
            }

            if (local_err != 0) {
              if (min_h <= max_h) {
                std::memset(&hist_cnt[min_h], 0,
                            static_cast<size_t>(max_h - min_h + 1) * sizeof(int));
              }
              break;
            }

            // Exact UCell 2.6.2 zero-tie average midrank when n_pos < G
            int n_zero = G - n_pos;
            double zero_rank = max_r_plus1;
            if (n_zero > 0) {
              double zmr = static_cast<double>(n_pos) + 0.5 * static_cast<double>(n_zero + 1);
              if (zmr <= max_r_d) zero_rank = zmr;
            }

            touched.clear();
            if (n_pos > 0) {
              if (all_int) {
                // Exact O(nnz + V) descending integer rank path (0.0 numerical error!)
                int rank_cur = 0;
                bool reached_cut = false;
                if (!hi_buf.empty()) {
                  if (hi_buf.size() > 1) {
                    std::sort(hi_buf.begin(), hi_buf.end(),
                              [](const GeneVal& a, const GeneVal& b) { return a.val > b.val; });
                  }
                  int h_sz = static_cast<int>(hi_buf.size());
                  int cur = 0;
                  while (cur < h_sz) {
                    double v0 = hi_buf[cur].val;
                    int nxt = cur + 1;
                    while (nxt < h_sz && hi_buf[nxt].val == v0) nxt++;
                    double mr = 0.5 * static_cast<double>((cur + 1) + nxt);
                    if (mr <= max_r_d) {
                      for (int q = cur; q < nxt; ++q) {
                        int gl = hi_buf[q].g_loc;
                        if (gl >= 0) {
                          ranks[gl] = mr;
                          touched.push_back(gl);
                        }
                      }
                    } else {
                      reached_cut = true;
                      break;
                    }
                    cur = nxt;
                  }
                  rank_cur = h_sz;
                }
                if (!reached_cut && min_h <= max_h) {
                  int valid_min_v = max_h + 1;
                  for (int hv = max_h; hv >= min_h; --hv) {
                    int c = hist_cnt[hv];
                    if (c == 0) continue;
                    double mr = 0.5 * static_cast<double>((rank_cur + 1) + (rank_cur + c));
                    rank_cur += c;
                    if (mr <= max_r_d) {
                      bin_rank[hv] = mr;
                      valid_min_v = hv;
                    } else {
                      break;
                    }
                  }
                  if (valid_min_v <= max_h) {
                    for (const auto& it : sig_int_items) {
                      if (it.first >= valid_min_v) {
                        ranks[it.second] = bin_rank[it.first];
                        touched.push_back(it.second);
                      }
                    }
                  }
                }
                if (min_h <= max_h) {
                  std::memset(&hist_cnt[min_h], 0,
                              static_cast<size_t>(max_h - min_h + 1) * sizeof(int));
                }
              } else {
                // Non-integer fallback: exact floating-point descending sort
                if (min_h <= max_h) {
                  std::memset(&hist_cnt[min_h], 0,
                              static_cast<size_t>(max_h - min_h + 1) * sizeof(int));
                }
                buf.clear();
                for (int idx = ps; idx < pe; ++idx) {
                  double val = v.x[idx];
                  if (val > 0.0) {
                    buf.push_back({val, g2loc[v.i[idx]]});
                  }
                }
                int sort_end = static_cast<int>(buf.size());
                if (sort_end > max_rank_eff) {
                  std::nth_element(buf.begin(), buf.begin() + (max_rank_eff - 1), buf.end(),
                                   [](const GeneVal& a, const GeneVal& b) { return a.val > b.val; });
                  double cut_val = buf[max_rank_eff - 1].val;
                  auto mid = std::partition(buf.begin(), buf.end(),
                                            [cut_val](const GeneVal& a) { return a.val >= cut_val; });
                  sort_end = static_cast<int>(mid - buf.begin());
                }
                std::sort(buf.begin(), buf.begin() + sort_end,
                          [](const GeneVal& a, const GeneVal& b) { return a.val > b.val; });

                int cur = 0;
                while (cur < sort_end) {
                  double v0 = buf[cur].val;
                  int nxt = cur + 1;
                  while (nxt < sort_end && buf[nxt].val == v0) nxt++;
                  double mr = 0.5 * static_cast<double>((cur + 1) + nxt);
                  if (mr <= max_r_d) {
                    for (int q = cur; q < nxt; ++q) {
                      int gl = buf[q].g_loc;
                      if (gl >= 0) {
                        ranks[gl] = mr;
                        touched.push_back(gl);
                      }
                    }
                  } else {
                    break;
                  }
                  cur = nxt;
                }
              }
            }

            // Compute Mann-Whitney U score per signature (note: whenever zero_rank <= max_r_d,
            // every positive gene has rank <= n_pos < max_r_d, so unset ranks[] is exclusively
            // either a zero-expression gene or a > max_rank_eff gene where zero_rank == max_r_plus1)
            for (int m = 0; m < M; ++m) {
              auto calc_u = [&](const std::vector<int>& s, int n_miss) -> double {
                int ls_present = static_cast<int>(s.size());
                int nm = std::max(0, n_miss);
                int ls = ls_present + nm;
                if (ls == 0) return 0.0;
                double rsum = static_cast<double>(nm) * max_r_plus1;
                bool any_sig = false;
                for (int gl : s) {
                  double r = (ranks[gl] > 0.0) ? ranks[gl] : zero_rank;
                  if (r <= max_r_d) any_sig = true;
                  rsum += r;
                }
                if (!any_sig) return 0.0;
                double u_val = rsum - 0.5 * static_cast<double>(ls) * static_cast<double>(ls + 1);
                double auc = 1.0 - u_val / (static_cast<double>(ls) * max_r_d);
                return std::max(0.0, std::min(1.0, auc));
              };
              double up = calc_u(pos_sets[m], pos_miss_ptr[m]);
              double un = (neg_sets[m].empty() && neg_miss_ptr[m] <= 0)
                            ? 0.0
                            : calc_u(neg_sets[m], neg_miss_ptr[m]);
              sc[m] = std::max(0.0, up - w_neg * un);
            }

            for (int gl : touched) ranks[gl] = -1.0;
          }

          if (local_err == 0) {
            for (int m = 0; m < M; ++m) {
              double* dst = optr + static_cast<size_t>(m) * static_cast<size_t>(N) +
                            static_cast<size_t>(off + j0);
              for (int jj = 0; jj < nj; ++jj) {
                dst[jj] = tile[static_cast<size_t>(jj) * static_cast<size_t>(M) + m];
              }
            }
          }
          prog.add(nj);
        }
        if (local_err != 0) {
          int expected = 0;
          err_code.compare_exchange_strong(expected, local_err, std::memory_order_relaxed);
        }
      }
      int ec = err_code.load();
      if (ec != 0) ds_throw_count_error(ec, "fast_ucell_cpp");
      if (show_progress) prog.render_current();
    }
  }
  {
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%lld cells x %d sigs",
                  static_cast<long long>(N), M);
    prog.finish(sum_buf);
  }
  return out;
}

// ============================================================================
// 3. Exact Multi-Layer Zero-Copy Pseudobulk Aggregation (+ counts_only path!)
// ============================================================================
// [[Rcpp::export]]
List fast_pseudobulk_cpp(const List& counts_list,
                         const IntegerVector& group_id1, // 1..M (0 or NA = skip)
                         int n_groups,
                         const NumericVector& cell_umi,
                         double scale_factor = 10000.0,
                         int n_threads = 24,
                         bool show_progress = false,
                         bool counts_only = false) {
  BlasThreadGuard blas_guard(1);
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());
  if (static_cast<int64_t>(group_id1.size()) != N) stop("group_id1 length mismatch");
  if (!counts_only) {
    if (static_cast<int64_t>(cell_umi.size()) != N) stop("cell_umi length mismatch");
    if (!std::isfinite(scale_factor) || scale_factor <= 0.0) stop("scale_factor must be positive finite");
  }
  if (n_groups < 1) stop("n_groups must be >= 1");

  std::vector<int64_t> col_off(K + 1, 0);
  for (int k = 0; k < K; ++k) col_off[k + 1] = col_off[k] + views[k].ncol;

  const double* umi = counts_only ? nullptr : cell_umi.begin();
  const int* gptr_in = group_id1.begin();

  // Build group CSR: each entry stores (layer k, local column j, global cell idx)
  struct CellRef { int k; int j; int64_t gcell; };
  std::vector<int64_t> g_ptr(n_groups + 1, 0);
  for (int64_t idx = 0; idx < N; ++idx) {
    int gr = gptr_in[idx];
    if (gr >= 1 && gr <= n_groups) {
      if (!counts_only && (!std::isfinite(umi[idx]) || umi[idx] < 0.0)) {
        stop("fast_pseudobulk_cpp: cell_umi contains non-finite or negative values.");
      }
      g_ptr[gr]++;
    }
  }
  for (int m = 0; m < n_groups; ++m) g_ptr[m + 1] += g_ptr[m];

  std::vector<CellRef> g_cells(static_cast<size_t>(g_ptr[n_groups]));
  std::vector<int64_t> cur = g_ptr;
  for (int k = 0; k < K; ++k) {
    int64_t off = col_off[k];
    int nc = views[k].ncol;
    for (int j = 0; j < nc; ++j) {
      int gr = gptr_in[off + j];
      if (gr >= 1 && gr <= n_groups) {
        g_cells[static_cast<size_t>(cur[gr - 1]++)] = {k, j, off + j};
      }
    }
  }

  int T = effective_threads(n_threads);

  NumericMatrix out_counts(G, n_groups);
  IntegerVector out_ncells(n_groups);
  double* cnt_ptr = out_counts.begin();
  int*    nc_ptr  = out_ncells.begin();
  for (int m = 0; m < n_groups; ++m) {
    nc_ptr[m] = static_cast<int>(g_ptr[m + 1] - g_ptr[m]);
  }

  // Only allocate mean_lognorm and pct_expr when counts_only == false
  NumericMatrix out_mean_log = counts_only ? NumericMatrix(0, 0) : NumericMatrix(G, n_groups);
  NumericMatrix out_pct      = counts_only ? NumericMatrix(0, 0) : NumericMatrix(G, n_groups);
  double* log_ptr = counts_only ? nullptr : out_mean_log.begin();
  double* pct_ptr = counts_only ? nullptr : out_pct.begin();

  size_t per_t_elems = static_cast<size_t>(G) * static_cast<size_t>(n_groups);
  size_t bytes_per_elem = counts_only ? 8ULL : 24ULL;
  bool use_cell_par = (T > 1) && (n_groups < T) && (n_groups <= 32) &&
                      (g_ptr[n_groups] >= 4096) &&
                      (per_t_elems * static_cast<size_t>(T) * bytes_per_elem <= (512ULL << 20));

  FastSCProgress prog(counts_only ? "Pseudobulk(counts)" : "Pseudobulk",
                      g_ptr[n_groups], show_progress, false, "cells", 150, g_ptr[n_groups] >= 5000);
  std::atomic<int> err_code(0);

  if (use_cell_par) {
    int64_t n_valid_cells = g_ptr[n_groups];
    std::vector<int> cell_grp(static_cast<size_t>(n_valid_cells));
    for (int m = 0; m < n_groups; ++m) {
      for (int64_t p = g_ptr[m]; p < g_ptr[m + 1]; ++p) cell_grp[static_cast<size_t>(p)] = m;
    }

    // Pre-allocate all T thread buffers outside parallel region (safe even if actual team < T!)
    std::vector<std::vector<double>>  t_cnt(T, std::vector<double>(per_t_elems, 0.0));
    std::vector<std::vector<double>>  t_log;
    std::vector<std::vector<int32_t>> t_nz;
    if (!counts_only) {
      t_log.assign(T, std::vector<double>(per_t_elems, 0.0));
      t_nz.assign(T, std::vector<int32_t>(per_t_elems, 0));
    }

    const int64_t wave_step = show_progress ? 131072 : std::max<int64_t>(1, n_valid_cells);
    for (int64_t p0 = 0; p0 < n_valid_cells; p0 += wave_step) {
      int64_t p1 = std::min(n_valid_cells, p0 + wave_step);
#ifdef _OPENMP
      #pragma omp parallel num_threads(T)
#endif
      {
        int tid = current_thread_id();
        double*  lc = t_cnt[tid].data();
        double*  ll = counts_only ? nullptr : t_log[tid].data();
        int32_t* ln = counts_only ? nullptr : t_nz[tid].data();
        int local_done = 0;
        int local_err = 0;
#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 256)
#endif
        for (int64_t p = p0; p < p1; ++p) {
          if (local_err != 0) continue;
          int m = cell_grp[static_cast<size_t>(p)];
          size_t off_m = static_cast<size_t>(m) * static_cast<size_t>(G);
          const auto& cr = g_cells[static_cast<size_t>(p)];
          const auto& v = views[cr.k];
          int ps = v.p[cr.j], pe = v.p[cr.j + 1];
          if (counts_only) {
            for (int idx = ps; idx < pe; ++idx) {
              int g = v.i[idx];
              if (static_cast<unsigned>(g) >= static_cast<unsigned>(G)) { local_err = 3; break; }
              double val = v.x[idx];
              if (!(val > 0.0 && val < 1e300)) {
                if (val == 0.0) continue;
                if (!std::isfinite(val)) { local_err = 1; break; }
              }
              lc[off_m + static_cast<size_t>(g)] += val;
            }
          } else {
            double u = umi[cr.gcell];
            double inv_u = (u > 0.0) ? (scale_factor / u) : 0.0;
            for (int idx = ps; idx < pe; ++idx) {
              int g = v.i[idx];
              if (static_cast<unsigned>(g) >= static_cast<unsigned>(G)) { local_err = 3; break; }
              double val = v.x[idx];
              if (!(val > 0.0 && val < 1e300)) {
                if (val == 0.0) continue;
                if (!std::isfinite(val)) { local_err = 1; break; }
                if (val < 0.0) { local_err = 2; break; }
              }
              size_t pos = off_m + static_cast<size_t>(g);
              lc[pos] += val;
              ll[pos] += std::log1p(val * inv_u);
              ln[pos] += 1;
            }
          }
          if (show_progress && ++local_done >= 512) {
            prog.add(local_done);
            local_done = 0;
          }
        }
        if (local_done > 0) prog.add(local_done);
        if (local_err != 0) {
          int expected = 0;
          err_code.compare_exchange_strong(expected, local_err, std::memory_order_relaxed);
        }
      }
      int ec = err_code.load();
      if (ec != 0) ds_throw_count_error(ec, "fast_pseudobulk_cpp");
      if (show_progress) prog.render_current();
    }

#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(T)
#endif
    for (int g = 0; g < G; ++g) {
      for (int m = 0; m < n_groups; ++m) {
        int64_t nc = g_ptr[m + 1] - g_ptr[m];
        if (nc == 0) continue;
        size_t pos = static_cast<size_t>(m) * static_cast<size_t>(G) + static_cast<size_t>(g);
        double sc = 0.0;
        for (int t = 0; t < T; ++t) sc += t_cnt[t][pos];
        cnt_ptr[pos] = sc;
        if (!counts_only) {
          double sl = 0.0;
          int64_t sn = 0;
          for (int t = 0; t < T; ++t) {
            sl += t_log[t][pos];
            sn += t_nz[t][pos];
          }
          double inv_nc = 1.0 / static_cast<double>(nc);
          log_ptr[pos] = sl * inv_nc;
          pct_ptr[pos] = static_cast<double>(sn) * inv_nc;
        }
      }
    }
  } else {
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      std::vector<int64_t> nz_c(counts_only ? 0 : G, 0);
      int local_err = 0;
#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 1)
#endif
      for (int m = 0; m < n_groups; ++m) {
        if (local_err != 0) continue;
        int64_t s = g_ptr[m], e = g_ptr[m + 1];
        int64_t nc = e - s;
        if (nc == 0) continue;

        double* col_c = cnt_ptr + static_cast<size_t>(m) * static_cast<size_t>(G);
        if (counts_only) {
          for (int64_t p = s; p < e; ++p) {
            const auto& cr = g_cells[static_cast<size_t>(p)];
            const auto& v = views[cr.k];
            int ps = v.p[cr.j], pe = v.p[cr.j + 1];
            for (int idx = ps; idx < pe; ++idx) {
              int g = v.i[idx];
              if (static_cast<unsigned>(g) >= static_cast<unsigned>(G)) { local_err = 3; break; }
              double val = v.x[idx];
              if (!(val > 0.0 && val < 1e300)) {
                if (val == 0.0) continue;
                if (!std::isfinite(val)) { local_err = 1; break; }
              }
              col_c[g] += val;
            }
            if (local_err != 0) break;
          }
        } else {
          double* col_l = log_ptr + static_cast<size_t>(m) * static_cast<size_t>(G);
          double* col_p = pct_ptr + static_cast<size_t>(m) * static_cast<size_t>(G);
          std::fill(nz_c.begin(), nz_c.end(), 0);

          for (int64_t p = s; p < e; ++p) {
            const auto& cr = g_cells[static_cast<size_t>(p)];
            const auto& v = views[cr.k];
            double u = umi[cr.gcell];
            double inv_u = (u > 0.0) ? (scale_factor / u) : 0.0;
            int ps = v.p[cr.j], pe = v.p[cr.j + 1];
            for (int idx = ps; idx < pe; ++idx) {
              int g = v.i[idx];
              if (static_cast<unsigned>(g) >= static_cast<unsigned>(G)) { local_err = 3; break; }
              double val = v.x[idx];
              if (!(val > 0.0 && val < 1e300)) {
                if (val == 0.0) continue;
                if (!std::isfinite(val)) { local_err = 1; break; }
                if (val < 0.0) { local_err = 2; break; }
              }
              col_c[g] += val;
              col_l[g] += std::log1p(val * inv_u);
              nz_c[g]  += 1;
            }
            if (local_err != 0) break;
          }
          if (local_err == 0) {
            double inv_nc = 1.0 / static_cast<double>(nc);
            for (int g = 0; g < G; ++g) {
              col_l[g] *= inv_nc;
              col_p[g]  = static_cast<double>(nz_c[g]) * inv_nc;
            }
          }
        }
        prog.add(nc);
      }
      if (local_err != 0) {
        int expected = 0;
        err_code.compare_exchange_strong(expected, local_err, std::memory_order_relaxed);
      }
    }
    int ec = err_code.load();
    if (ec != 0) ds_throw_count_error(ec, "fast_pseudobulk_cpp");
    if (show_progress) prog.render_current();
  }
  {
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%lld cells -> %d groups",
                  static_cast<long long>(g_ptr[n_groups]), n_groups);
    prog.finish(sum_buf);
  }

  if (counts_only) {
    return List::create(
      _["counts"]       = out_counts,
      _["mean_lognorm"] = R_NilValue,
      _["pct_expr"]     = R_NilValue,
      _["n_cells"]      = out_ncells
    );
  }
  return List::create(
    _["counts"]       = out_counts,
    _["mean_lognorm"] = out_mean_log,
    _["pct_expr"]     = out_pct,
    _["n_cells"]      = out_ncells
  );
}

// ============================================================================
// 4. Zero-Dense Exact Genome-Wide Gene Correlation
//    - Pearson (method == 0): anchor-centered target + explicit -mean_x*sum(y-mean_y)
//      compensation (eliminates 1e16+2 sign-flip bugs!), strict non-finite rejection
//    - Spearman (method == 1): Plan D exact double SoA + logical blocks + persistent
//      column cursors + adaptive 8-bit LSD radix sort
//    - Constant / untested genes return NA_REAL (never fake r=0, p=1)
// ============================================================================
// [[Rcpp::export]]
List fast_gene_cor_cpp(const List& counts_list,
                       const NumericMatrix& target_mat, // N x Q
                       const NumericVector& cell_umi,
                       int method = 0,                  // 0 = Pearson (log1p), 1 = Exact Spearman
                       double scale_factor = 10000.0,
                       int min_cells_gene = 10,
                       int n_threads = 24,
                       bool show_progress = false) {
  BlasThreadGuard blas_guard(1);
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());
  int Q = target_mat.ncol();
  if (static_cast<int64_t>(target_mat.nrow()) != N || static_cast<int64_t>(cell_umi.size()) != N)
    stop("target_mat/cell_umi length mismatch");
  if (Q < 1) stop("target_mat must have >= 1 column");
  if (N < 2) stop("Need at least 2 cells for fast_gene_cor_cpp");
  if (!std::isfinite(scale_factor) || scale_factor <= 0.0) stop("scale_factor must be positive finite");

  int T = effective_threads(n_threads);
  const double* umi = cell_umi.begin();
  for (int64_t j = 0; j < N; ++j) {
    if (!std::isfinite(umi[j]) || umi[j] < 0.0) {
      stop("fast_gene_cor_cpp: cell_umi contains non-finite or negative values.");
    }
  }

  std::vector<int64_t> col_off(K + 1, 0);
  for (int k = 0; k < K; ++k) col_off[k + 1] = col_off[k] + views[k].ncol;

  // Preprocess each target column y_q into zero-mean unit-L2-norm vector Y_norm (N x Q row-major)
  // Strict finite validation (never silently impute NA/NaN/Inf to 0!)
  // Anchor-centered mean/variance (P0-30) + residual sum tracking for exact sparse dot compensation!
  std::vector<double>      Y_norm(static_cast<size_t>(N) * static_cast<size_t>(Q), 0.0);
  std::vector<long double> sum_ynorm(Q, 0.0L);
  std::vector<uint8_t>     y_valid(Q, 0);
  const double* tptr = target_mat.begin();

  for (int q = 0; q < Q; ++q) {
    const double* y_col = tptr + static_cast<size_t>(q) * static_cast<size_t>(N);
    for (int64_t j = 0; j < N; ++j) {
      if (!std::isfinite(y_col[j])) {
        stop("fast_gene_cor_cpp: target_mat contains non-finite (NA/NaN/Inf) value in column %d.", q + 1);
      }
    }

    std::vector<double> yv(static_cast<size_t>(N));
    if (method == 0) {
      // Anchor shift by y_col[0] before mean & variance (eliminates catastrophic cancellation on 1e16+2!)
      double y_anchor = y_col[0];
      long double sum_dy = 0.0L;
      for (int64_t j = 0; j < N; ++j) {
        double dy = y_col[j] - y_anchor;
        yv[static_cast<size_t>(j)] = dy;
        sum_dy += static_cast<long double>(dy);
      }
      long double mean_dy = sum_dy / static_cast<long double>(N);
      long double ss_y = 0.0L;
      for (int64_t j = 0; j < N; ++j) {
        double d = static_cast<double>(static_cast<long double>(yv[static_cast<size_t>(j)]) - mean_dy);
        yv[static_cast<size_t>(j)] = d;
        ss_y += static_cast<long double>(d) * static_cast<long double>(d);
      }
      if (ss_y > 0.0L && std::isfinite(static_cast<double>(ss_y))) {
        y_valid[q] = 1;
        double inv_norm = 1.0 / std::sqrt(static_cast<double>(ss_y));
        long double syn = 0.0L;
        for (int64_t j = 0; j < N; ++j) {
          double yn = yv[static_cast<size_t>(j)] * inv_norm;
          Y_norm[static_cast<size_t>(j) * static_cast<size_t>(Q) + q] = yn;
          syn += static_cast<long double>(yn);
        }
        sum_ynorm[q] = syn;
      }
    } else {
      // Exact average mid-ranks for target column q (double precision)
      std::vector<std::pair<double, int64_t>> pairs(static_cast<size_t>(N));
      for (int64_t j = 0; j < N; ++j) {
        pairs[static_cast<size_t>(j)] = {y_col[j], j};
      }
      std::sort(pairs.begin(), pairs.end(),
                [](const std::pair<double, int64_t>& a, const std::pair<double, int64_t>& b) {
                  return a.first < b.first;
                });
      int64_t cur = 0;
      while (cur < N) {
        double v0 = pairs[static_cast<size_t>(cur)].first;
        int64_t nxt = cur + 1;
        while (nxt < N && pairs[static_cast<size_t>(nxt)].first == v0) nxt++;
        double mr = 0.5 * static_cast<double>((cur + 1) + nxt);
        for (int64_t p = cur; p < nxt; ++p) {
          yv[static_cast<size_t>(pairs[static_cast<size_t>(p)].second)] = mr;
        }
        cur = nxt;
      }
      long double mean_r = 0.5L * static_cast<long double>(N + 1);
      long double ss_y = 0.0L;
      for (int64_t j = 0; j < N; ++j) {
        double d = static_cast<double>(static_cast<long double>(yv[static_cast<size_t>(j)]) - mean_r);
        yv[static_cast<size_t>(j)] = d;
        ss_y += static_cast<long double>(d) * static_cast<long double>(d);
      }
      if (ss_y > 1e-24L) {
        y_valid[q] = 1;
        double inv_norm = 1.0 / std::sqrt(static_cast<double>(ss_y));
        long double syn = 0.0L;
        for (int64_t j = 0; j < N; ++j) {
          double yn = yv[static_cast<size_t>(j)] * inv_norm;
          Y_norm[static_cast<size_t>(j) * static_cast<size_t>(Q) + q] = yn;
          syn += static_cast<long double>(yn);
        }
        sum_ynorm[q] = syn;
      }
    }
  }

  // Initialize outputs to NA_REAL so constant / untested genes return NA (never fake 0/1)
  NumericMatrix out_r(G, Q);
  NumericMatrix out_p(G, Q);
  NumericMatrix out_log10p(G, Q);
  std::fill(out_r.begin(), out_r.end(), NA_REAL);
  std::fill(out_p.begin(), out_p.end(), NA_REAL);
  std::fill(out_log10p.begin(), out_log10p.end(), NA_REAL);
  double* r_ptr  = out_r.begin();
  double* p_ptr  = out_p.begin();
  double* lp_ptr = out_log10p.begin();

  auto r_to_pval = [&](double r, double& pval, double& log10p) {
    if (!std::isfinite(r) || N <= 2) { pval = NA_REAL; log10p = NA_REAL; return; }
    double ar = std::min(1.0 - 1e-15, std::abs(r));
    if (ar < 1e-15) { pval = 1.0; log10p = 0.0; return; }
    double df = static_cast<double>(N - 2);
    double t_stat = ar * std::sqrt(df / (1.0 - ar * ar));
    double log_p = std::log(2.0) + R::pt(t_stat, df, 0, 1); // log lower.tail=FALSE
    if (std::isfinite(log_p)) {
      log10p = log_p / std::log(10.0);
      pval = (log_p > -745.0) ? std::exp(log_p) : 0.0;
    } else {
      normal_twosided_p(t_stat, pval, log10p);
    }
  };

  if (method == 0) {
    // EXACT ZERO-DENSE PEARSON CORRELATION (Anchor-centered + explicit mean_x*sum(y-mean_y) compensation)
    // Use IEEE double (8B, AVX/SSE) for thread-local accumulation and long double for final gene reduction!
    FastSCProgress prog("GeneCor(Pearson)", N, show_progress, false, "cells", 150, N >= 5000);
    std::vector<std::vector<double>>  t_sx(T, std::vector<double>(G, 0.0));
    std::vector<std::vector<double>>  t_sx2(T, std::vector<double>(G, 0.0));
    std::vector<std::vector<int64_t>> t_nz(T, std::vector<int64_t>(G, 0));
    std::vector<std::vector<double>>  t_sxy(T, std::vector<double>(static_cast<size_t>(G) * static_cast<size_t>(Q), 0.0));

    for (int k = 0; k < K; ++k) {
      const auto& v = views[k];
      int64_t off = col_off[k];
      const int wave_step = show_progress ? 65536 : std::max(1, v.ncol);
      for (int w0 = 0; w0 < v.ncol; w0 += wave_step) {
        int w1 = std::min(v.ncol, w0 + wave_step);
        std::atomic<int> err_code(0);
#ifdef _OPENMP
        #pragma omp parallel num_threads(T)
#endif
        {
          int tid = current_thread_id();
          auto& sx  = t_sx[tid];
          auto& sx2 = t_sx2[tid];
          auto& nz  = t_nz[tid];
          double* sxy = t_sxy[tid].data();
          int local_done = 0;
          int local_err = 0;

#ifdef _OPENMP
          #pragma omp for schedule(dynamic, 256)
#endif
          for (int j = w0; j < w1; ++j) {
            if (local_err != 0) continue;
            int64_t gcell = off + j;
            double u = umi[gcell];
            if (u > 0.0) {
              double inv_u = scale_factor / u;
              const double* yj = &Y_norm[static_cast<size_t>(gcell) * static_cast<size_t>(Q)];
              int ps = v.p[j], pe = v.p[j + 1];
              for (int idx = ps; idx < pe; ++idx) {
                int g = v.i[idx];
                if (static_cast<unsigned>(g) >= static_cast<unsigned>(G)) { local_err = 3; break; }
                double c = v.x[idx];
                if (!(c > 0.0 && c < 1e300)) {
                  if (c == 0.0) continue;
                  if (!std::isfinite(c)) { local_err = 1; break; }
                  if (c < 0.0) { local_err = 2; break; }
                }
                double scaled = c * inv_u;
                if (!(scaled > 0.0 && scaled < 1e300)) {
                  if (!std::isfinite(scaled)) { local_err = 4; break; }
                  if (scaled <= 0.0) continue;
                }
                double lv = std::log1p(scaled);
                sx[g]  += lv;
                sx2[g] += lv * lv;
                nz[g]  += 1;
                double* dst = sxy + static_cast<size_t>(g) * static_cast<size_t>(Q);
                for (int q = 0; q < Q; ++q) {
                  dst[q] += lv * yj[q];
                }
              }
            }
            if (show_progress && ++local_done >= 512) {
              prog.add(local_done);
              local_done = 0;
            }
          }
          if (local_done > 0) prog.add(local_done);
          if (local_err != 0) {
            int expected = 0;
            err_code.compare_exchange_strong(expected, local_err, std::memory_order_relaxed);
          }
        }
        int ec = err_code.load();
        if (ec != 0) ds_throw_count_error(ec, "fast_gene_cor_cpp");
        if (show_progress) prog.render_current();
      }
    }

    long double Nd = static_cast<long double>(N);
    for (int g = 0; g < G; ++g) {
      int64_t nz = 0;
      long double sx = 0.0L, sx2 = 0.0L;
      for (int t = 0; t < T; ++t) { nz += t_nz[t][g]; sx += t_sx[t][g]; sx2 += t_sx2[t][g]; }
      if (nz < min_cells_gene) continue;
      long double mean_x = sx / Nd;
      long double ssx = sx2 - sx * mean_x;
      if (ssx <= 1e-24L * std::max(1.0L, sx2)) continue;
      double inv_nx = 1.0 / std::sqrt(static_cast<double>(ssx));
      for (int q = 0; q < Q; ++q) {
        if (!y_valid[q]) continue;
        long double dot = 0.0L;
        for (int t = 0; t < T; ++t) dot += t_sxy[t][static_cast<size_t>(g) * static_cast<size_t>(Q) + q];
        // Explicit compensation: sum_j (x_j - mean_x)*yn_j = sum_{nz} x_j*yn_j - mean_x*sum_j yn_j
        dot -= mean_x * sum_ynorm[q];
        double r = std::max(-1.0, std::min(1.0, static_cast<double>(dot) * inv_nx));
        double pv = NA_REAL, lpv = NA_REAL;
        r_to_pval(r, pv, lpv);
        r_ptr[static_cast<size_t>(q) * static_cast<size_t>(G) + g]  = r;
        p_ptr[static_cast<size_t>(q) * static_cast<size_t>(G) + g]  = pv;
        lp_ptr[static_cast<size_t>(q) * static_cast<size_t>(G) + g] = lpv;
      }
    }
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%d genes x %d target(s) (%lld cells)",
                  G, Q, static_cast<long long>(N));
    prog.finish(sum_buf);
  } else {
    // EXACT ZERO-DENSE TIE-CORRECTED SPEARMAN CORRELATION (Plan D Engine!)
    // Exact double SoA + fixed logical blocks + persistent column cursors + adaptive 8-bit LSD radix
    if (N > static_cast<int64_t>(std::numeric_limits<uint32_t>::max())) {
      stop("fast_gene_cor_cpp: cell count N exceeds uint32_t indexing limit.");
    }
    std::vector<int32_t>  act_k(static_cast<size_t>(N));
    std::vector<int32_t>  act_j(static_cast<size_t>(N));
    std::vector<double>   act_invu(static_cast<size_t>(N));
    std::vector<int32_t>  col_cur(static_cast<size_t>(N));
    std::vector<int32_t>  col_end(static_cast<size_t>(N), 0);

    int64_t gcell_off = 0;
    for (int k = 0; k < K; ++k) {
      const auto& v = views[k];
      for (int j = 0; j < v.ncol; ++j) {
        int64_t gc = gcell_off + j;
        double u = umi[gc];
        act_k[static_cast<size_t>(gc)] = k;
        act_j[static_cast<size_t>(gc)] = j;
        act_invu[static_cast<size_t>(gc)] = (u > 0.0) ? (scale_factor / u) : 0.0;
        col_cur[static_cast<size_t>(gc)] = v.p[j];
      }
      gcell_off += v.ncol;
    }

    int B_blk = ds_choose_logical_blocks(N, T);
    const int BG = 1024;
    std::vector<int64_t> blk_cnt(static_cast<size_t>(B_blk) * BG, 0);
    double Nd = static_cast<double>(N);
    double r_bar = 0.5 * static_cast<double>(N + 1);
    FastSCProgress prog("GeneCor(Spearman)", G, show_progress, false, "genes", 150, N >= 5000);

    for (int g0 = 0; g0 < G; g0 += BG) {
      int g1 = std::min(G, g0 + BG);
      int bsz = g1 - g0;
      Rcpp::checkUserInterrupt();

      std::atomic<int> err_code(0);

      // Pass 1: Persistent cursor advance + exact post-normalization positive counts
#ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(T)
#endif
      for (int blk = 0; blk < B_blk; ++blk) {
        int64_t* cnt = &blk_cnt[static_cast<size_t>(blk) * BG];
        std::memset(cnt, 0, static_cast<size_t>(bsz) * sizeof(int64_t));

        int64_t m0 = (static_cast<int64_t>(blk) * N) / B_blk;
        int64_t m1 = (static_cast<int64_t>(blk + 1) * N) / B_blk;
        int local_err = 0;

        for (int64_t m = m0; m < m1; ++m) {
          const auto& v = views[act_k[static_cast<size_t>(m)]];
          int j = act_j[static_cast<size_t>(m)];
          double inv_u = act_invu[static_cast<size_t>(m)];
          int e = v.p[j + 1];
          int idx = col_cur[static_cast<size_t>(m)];

          while (idx < e && v.i[idx] < g0) ++idx;
          col_cur[static_cast<size_t>(m)] = idx;

          for (; idx < e && v.i[idx] < g1; ++idx) {
            int r = v.i[idx];
            if (static_cast<unsigned>(r) >= static_cast<unsigned>(G)) { local_err = 3; break; }
            double raw = v.x[idx];
            if (!(raw > 0.0 && raw < 1e300)) {
              if (raw == 0.0) continue;
              if (!std::isfinite(raw)) { local_err = 1; break; }
              if (raw < 0.0) { local_err = 2; break; }
            }
            double val = raw * inv_u;
            if (!(val > 0.0 && val < 1e300)) {
              if (!std::isfinite(val)) { local_err = 4; break; }
              if (val <= 0.0) continue;
            }
            cnt[r - g0]++;
          }
          col_end[static_cast<size_t>(m)] = idx;
          if (local_err != 0) break;
        }
        if (local_err != 0) {
          int expected = 0;
          err_code.compare_exchange_strong(expected, local_err, std::memory_order_relaxed);
        }
      }
      int ec = err_code.load();
      if (ec != 0) ds_throw_count_error(ec, "fast_gene_cor_cpp");

      std::vector<int64_t> row_ptr(bsz + 1, 0);
      for (int b = 0; b < bsz; ++b) {
        int64_t cur = row_ptr[b];
        for (int blk = 0; blk < B_blk; ++blk) {
          int64_t& slot = blk_cnt[static_cast<size_t>(blk) * BG + b];
          int64_t c = slot;
          slot = cur;
          cur += c;
        }
        row_ptr[b + 1] = cur;
      }

      int64_t batch_nnz = row_ptr[bsz];
      if (batch_nnz == 0) {
        col_cur.swap(col_end);
        prog.set(g1, nullptr, false);
        continue;
      }

      // Exact double SoA keys + uint32_t cell index payload (12 bytes/record)
      std::vector<double>   keys(static_cast<size_t>(batch_nnz));
      std::vector<uint32_t> cells_id(static_cast<size_t>(batch_nnz));

      // Pass 2: Direct scatter over cached [col_cur[m], col_end[m])
#ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(T)
#endif
      for (int blk = 0; blk < B_blk; ++blk) {
        int64_t* pos = &blk_cnt[static_cast<size_t>(blk) * BG];
        int64_t m0 = (static_cast<int64_t>(blk) * N) / B_blk;
        int64_t m1 = (static_cast<int64_t>(blk + 1) * N) / B_blk;

        for (int64_t m = m0; m < m1; ++m) {
          int idx = col_cur[static_cast<size_t>(m)];
          int end = col_end[static_cast<size_t>(m)];
          if (idx < end) {
            const auto& v = views[act_k[static_cast<size_t>(m)]];
            double inv_u = act_invu[static_cast<size_t>(m)];
            uint32_t cidx = static_cast<uint32_t>(m);
            for (; idx < end; ++idx) {
              double val = v.x[idx] * inv_u;
              if (val <= 0.0) continue;
              int b = v.i[idx] - g0;
              int64_t dst = pos[b]++;
              keys[static_cast<size_t>(dst)] = val;
              cells_id[static_cast<size_t>(dst)] = cidx;
            }
          }
          col_cur[static_cast<size_t>(m)] = end;
        }
      }

      // Parallel per-gene exact mid-rank + dot product (R::pt computed serially below)
      std::vector<double> batch_r(static_cast<size_t>(bsz) * static_cast<size_t>(Q), NA_REAL);
#ifdef _OPENMP
      #pragma omp parallel num_threads(T)
#endif
      {
        DsRadixScratch<uint32_t> r_scratch;
        std::vector<double> dots(Q);
#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 8)
#endif
        for (int b = 0; b < bsz; ++b) {
          int64_t s = row_ptr[b], e = row_ptr[b + 1];
          int64_t nz = e - s;
          if (nz < min_cells_gene || nz == 0) continue;

          DsSortedView<uint32_t> sv = ds_sort_pos_double_soa(
            keys.data() + s, cells_id.data() + s, nz, r_scratch
          );

          int64_t n_zero = N - nz;
          double r0 = 0.5 * static_cast<double>(n_zero + 1);
          double tie_term = static_cast<double>(n_zero) *
                            (static_cast<double>(n_zero) * static_cast<double>(n_zero) - 1.0);
          std::fill(dots.begin(), dots.end(), 0.0);

          const uint64_t* uk = sv.u_keys;
          const double*   dk = sv.d_keys;
          const uint32_t* cp = sv.payload;
          bool use_u64 = sv.use_u64;

          int64_t cur = 0;
          while (cur < nz) {
            uint64_t u0 = use_u64 ? uk[cur] : ds_double_to_u64_pos(dk[cur]);
            int64_t nxt = cur + 1;
            if (use_u64) {
              while (nxt < nz && uk[nxt] == u0) nxt++;
            } else {
              double d0 = dk[cur];
              while (nxt < nz && dk[nxt] == d0) nxt++;
            }
            int64_t tlen = nxt - cur;
            double mr = static_cast<double>(n_zero) +
                        0.5 * static_cast<double>((cur + 1) + nxt);
            if (tlen > 1) {
              tie_term += static_cast<double>(tlen) *
                          (static_cast<double>(tlen) * static_cast<double>(tlen) - 1.0);
            }
            double dr = mr - r0;
            for (int64_t p = cur; p < nxt; ++p) {
              const double* yj = &Y_norm[static_cast<size_t>(cp[p]) * static_cast<size_t>(Q)];
              for (int q = 0; q < Q; ++q) {
                dots[q] += dr * yj[q];
              }
            }
            cur = nxt;
          }

          double sxx = (Nd * (Nd * Nd - 1.0) - tie_term) / 12.0;
          if (sxx <= 1e-18) continue;
          double inv_nx = 1.0 / std::sqrt(sxx);
          long double r0_minus_rbar = static_cast<long double>(r0 - r_bar);
          for (int q = 0; q < Q; ++q) {
            if (y_valid[q]) {
              long double num = static_cast<long double>(dots[q]) + r0_minus_rbar * sum_ynorm[q];
              batch_r[static_cast<size_t>(b) * static_cast<size_t>(Q) + q] =
                std::max(-1.0, std::min(1.0, static_cast<double>(num) * inv_nx));
            }
          }
        }
      }

      // Compute exact Student-t p-values serially (R::pt is not guaranteed thread-safe!)
      for (int b = 0; b < bsz; ++b) {
        int gg = g0 + b;
        for (int q = 0; q < Q; ++q) {
          double r = batch_r[static_cast<size_t>(b) * static_cast<size_t>(Q) + q];
          if (!std::isfinite(r)) continue;
          double pv = NA_REAL, lpv = NA_REAL;
          r_to_pval(r, pv, lpv);
          r_ptr[static_cast<size_t>(q) * static_cast<size_t>(G) + gg]  = r;
          p_ptr[static_cast<size_t>(q) * static_cast<size_t>(G) + gg]  = pv;
          lp_ptr[static_cast<size_t>(q) * static_cast<size_t>(G) + gg] = lpv;
        }
      }
      prog.set(g1, nullptr, false);
    }
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%d genes x %d target(s) (%lld cells)",
                  G, Q, static_cast<long long>(N));
    prog.finish(sum_buf);
  }

  return List::create(
    _["cor"]         = out_r,
    _["p_val"]       = out_p,
    _["log10_p_val"] = out_log10p
  );
}
