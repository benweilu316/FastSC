// ============================================================================
// FastSC v3.3.1 — Plan D Exact Double-Precision Rank Engine (40-Core Zero-Copy)
//   1. fast_wilcox_multilayer_cpp : 1-vs-Rest FindAllMarkers
//   2. fast_wilcox_2grp_cpp       : Any ident.1 vs ident.2 FindMarkers (GSEA)
//
// v3.3.1 / Plan D upgrades:
//   - Exact IEEE-754 double ranking keys with SoA layout (keys[] + grps[]/flags[]):
//     eliminates float tie-collapsing bugs (e.g. 924/18481 vs 923/18461)
//   - Fixed logical cell blocks (B_blk) + persistent per-column scan cursors:
//     eliminates OpenMP cross-region team-size UB and ~85M lower_bound calls
//   - Adaptive 8-bit LSD Radix Sort with XOR-OR pass skipping, already-sorted
//     fast exit, and std::sort fallback for small rows (nz <= 256)
//   - Unified finite/non-negative validation and post-normalization zero handling
//   - Block-invariant avg_log2FC for all-zero genes when min_cells_gene == 0
// ============================================================================

#include "fastsc_common.h"
#include <limits>

using namespace Rcpp;
using namespace fastsc;

namespace {

static_assert(sizeof(double) == sizeof(uint64_t) && std::numeric_limits<double>::is_iec559,
              "FastSC Plan D rank engine requires IEEE-754 binary64 double.");

inline uint64_t double_to_u64_pos(double x) noexcept {
  uint64_t u = 0;
  std::memcpy(&u, &x, sizeof(u));
  return u;
}

inline double u64_to_double(uint64_t u) noexcept {
  double x = 0.0;
  std::memcpy(&x, &u, sizeof(x));
  return x;
}

template <typename PayloadT>
struct SortedView {
  const double*   d_keys;
  const uint64_t* u_keys;
  const PayloadT* payload;
  bool            use_u64;
};

template <typename PayloadT>
struct RadixScratch {
  std::vector<uint64_t> u_a;
  std::vector<uint64_t> u_b;
  std::vector<PayloadT> p_a;
  std::vector<PayloadT> p_b;
  std::vector<std::pair<uint64_t, PayloadT>> small_buf;
};

// Adaptive exact positive-double SoA sorter:
// - nz <= 256: std::sort on compact L1-resident pairs
// - nz > 256 : XOR-OR diff scan + sorted check + fused-histogram 8-bit LSD radix
// Requires all keys[0..nz-1] to be strictly positive finite doubles (> 0.0).
template <typename PayloadT>
inline SortedView<PayloadT> sort_pos_double_soa(const double* keys,
                                                const PayloadT* payloads,
                                                int64_t nz,
                                                RadixScratch<PayloadT>& sc) {
  if (nz <= 1) {
    return {keys, nullptr, payloads, false};
  }

  // Small row fast path: L1-hot std::sort on exact positive IEEE-754 uint64 keys
  if (nz <= 4096) {
    sc.small_buf.resize(static_cast<size_t>(nz));
    uint64_t prev = double_to_u64_pos(keys[0]);
    bool sorted = true;
    sc.small_buf[0] = {prev, payloads[0]};
    for (int64_t i = 1; i < nz; ++i) {
      uint64_t ku = double_to_u64_pos(keys[i]);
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

  // Large row path: single XOR-OR + sorted check scan
  uint64_t k0 = double_to_u64_pos(keys[0]);
  uint64_t prev = k0;
  uint64_t diff_or = 0;
  bool sorted = true;
  for (int64_t i = 1; i < nz; ++i) {
    uint64_t ku = double_to_u64_pos(keys[i]);
    diff_or |= (ku ^ k0);
    if (ku < prev) sorted = false;
    prev = ku;
  }
  if (diff_or == 0 || sorted) {
    return {keys, nullptr, payloads, false};
  }

  // Identify only byte passes where keys actually differ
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

  // Fused multi-pass histogram: build u_a and all active byte histograms in one pass
  int64_t hist[8][256];
  for (int a = 0; a < n_active; ++a) {
    std::memset(hist[a], 0, sizeof(hist[a]));
  }
  uint64_t* ua_ptr = sc.u_a.data();
  for (int64_t i = 0; i < nz; ++i) {
    uint64_t ku = double_to_u64_pos(keys[i]);
    ua_ptr[i] = ku;
    for (int a = 0; a < n_active; ++a) {
      int shift = active_passes[a] * 8;
      hist[a][(ku >> shift) & 0xFFULL]++;
    }
  }

  // Stable 8-bit LSD radix passes (ping-pong between (u_a,p_a) and (u_b,p_b))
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

inline void throw_count_error(int ec, const char* fn_name) {
  if (ec == 1) stop("%s: non-finite (NA/NaN/Inf) value encountered in counts matrix.", fn_name);
  if (ec == 2) stop("%s: negative count encountered in counts matrix.", fn_name);
  if (ec == 3) stop("%s: corrupt dgCMatrix row index out of [0, nrow).", fn_name);
  if (ec == 4) stop("%s: normalized expression overflowed to non-finite value.", fn_name);
}

inline int choose_logical_blocks(int64_t n_cells, int T) {
  if (n_cells <= 1) return 1;
  int64_t target = std::max<int64_t>(static_cast<int64_t>(T) * 4, (n_cells + 4095) / 4096);
  target = std::min<int64_t>(256, target);
  target = std::min<int64_t>(n_cells, target);
  return static_cast<int>(std::max<int64_t>(1, target));
}

} // namespace

// ============================================================================
// 1. Single-Pass Multi-Layer Exact Sparse Wilcoxon (One-vs-Rest)
// ============================================================================
// [[Rcpp::export]]
DataFrame fast_wilcox_multilayer_cpp(const List& counts_list,
                                     const IntegerVector& group_id1,
                                     int n_groups,
                                     const NumericVector& cell_umi,
                                     double scale_factor = 10000.0,
                                     double pseudocount = 1.0,
                                     bool seurat_v5_fc = true,
                                     int min_cells_gene = 10,
                                     int n_threads = 24,
                                     bool show_progress = false) {
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());
  if (static_cast<int64_t>(group_id1.size()) != N || static_cast<int64_t>(cell_umi.size()) != N)
    stop("group_id1/cell_umi length mismatch");
  if (n_groups < 2) stop("n_groups must be >= 2");
  if (!std::isfinite(scale_factor) || scale_factor <= 0.0) stop("scale_factor must be positive finite");
  if (!std::isfinite(pseudocount) || pseudocount <= 0.0) stop("pseudocount must be positive finite");

  const double* umi = cell_umi.begin();
  std::vector<int64_t> grp_n(n_groups, 0);

  // Build compact active-cell SoA table + persistent CSC column cursors across all K layers
  std::vector<int32_t> act_k;
  std::vector<int32_t> act_j;
  std::vector<int32_t> act_g;
  std::vector<double>  act_invu;
  std::vector<int32_t> col_cur;
  act_k.reserve(static_cast<size_t>(N));
  act_j.reserve(static_cast<size_t>(N));
  act_g.reserve(static_cast<size_t>(N));
  act_invu.reserve(static_cast<size_t>(N));
  col_cur.reserve(static_cast<size_t>(N));

  int64_t gcell_off = 0;
  for (int k = 0; k < K; ++k) {
    const auto& v = views[k];
    for (int j = 0; j < v.ncol; ++j) {
      int64_t gc = gcell_off + j;
      int g_in = group_id1[gc];
      if (g_in == NA_INTEGER || g_in <= 0) continue; // cleanly skip NA / excluded cells
      int g = g_in - 1;
      if (g >= n_groups) stop("group_id1 out of range");
      double u = umi[gc];
      if (!std::isfinite(u) || u < 0.0) {
        stop("fast_wilcox_multilayer_cpp: cell_umi contains non-finite or negative values.");
      }
      grp_n[g]++;
      act_k.push_back(k);
      act_j.push_back(j);
      act_g.push_back(g);
      act_invu.push_back((u > 0.0) ? (scale_factor / u) : 0.0);
      col_cur.push_back(v.p[j]);
    }
    gcell_off += v.ncol;
  }

  int64_t N_valid = static_cast<int64_t>(act_k.size());
  if (N_valid < 2) stop("Need at least 2 non-NA cells for fast_wilcox_multilayer_cpp");

  std::vector<int32_t> col_end(static_cast<size_t>(N_valid), 0);
  int T = effective_threads(n_threads);
  int B_blk = choose_logical_blocks(N_valid, T);

  const int BG = 1024;
  size_t total_out = static_cast<size_t>(G) * static_cast<size_t>(n_groups);
  std::vector<double> out_auc(total_out, 0.5);
  std::vector<double> out_pval(total_out, 1.0);
  std::vector<double> out_log10p(total_out, 0.0);
  std::vector<double> out_lfc(total_out, 0.0);
  std::vector<double> out_pct1(total_out, 0.0);
  std::vector<double> out_pct2(total_out, 0.0);

  // Precompute all-zero gene log2FC per group so empty blocks match non-empty blocks identically (P0-25)
  std::vector<double> zero_gene_lfc(n_groups, 0.0);
  for (int gr = 0; gr < n_groups; ++gr) {
    int64_t n1 = grp_n[gr];
    int64_t n2 = N_valid - n1;
    if (n1 > 0 && n2 > 0) {
      double m1 = seurat_v5_fc ? (pseudocount / static_cast<double>(n1)) : pseudocount;
      double m2 = seurat_v5_fc ? (pseudocount / static_cast<double>(n2)) : pseudocount;
      zero_gene_lfc[gr] = std::log2(m1 / m2);
    }
  }

  // Fixed logical block count/offset matrix: B_blk x BG (independent of OpenMP team size!)
  std::vector<int64_t> blk_cnt(static_cast<size_t>(B_blk) * BG, 0);
  FastSCProgress prog("FindAllMarkers", G, show_progress, false, "genes", 150, N_valid >= 5000);
  double Nd = static_cast<double>(N_valid);

  for (int g0 = 0; g0 < G; g0 += BG) {
    int g1 = std::min(G, g0 + BG);
    int bsz = g1 - g0;
    Rcpp::checkUserInterrupt();

    std::atomic<int> err_code(0);

    // Pass 1: Persistent cursor advance + exact post-normalization positive counts per logical block
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(T)
#endif
    for (int blk = 0; blk < B_blk; ++blk) {
      int64_t* cnt = &blk_cnt[static_cast<size_t>(blk) * BG];
      std::memset(cnt, 0, static_cast<size_t>(bsz) * sizeof(int64_t));

      int64_t m0 = (static_cast<int64_t>(blk) * N_valid) / B_blk;
      int64_t m1 = (static_cast<int64_t>(blk + 1) * N_valid) / B_blk;
      int local_err = 0;

      for (int64_t m = m0; m < m1; ++m) {
        const auto& v = views[act_k[static_cast<size_t>(m)]];
        int j = act_j[static_cast<size_t>(m)];
        double inv_u = act_invu[static_cast<size_t>(m)];
        int e = v.p[j + 1];
        int idx = col_cur[static_cast<size_t>(m)];

        // Advance past any entries < g0 (zero iterations on valid ascending CSC)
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
    if (ec != 0) throw_count_error(ec, "fast_wilcox_multilayer_cpp");

    // Prefix sum across logical blocks -> convert blk_cnt in-place into scatter write cursors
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
      if (min_cells_gene <= 0) {
        for (int gr = 0; gr < n_groups; ++gr) {
          double zlfc = zero_gene_lfc[gr];
          size_t base_oi = static_cast<size_t>(gr) * static_cast<size_t>(G) + static_cast<size_t>(g0);
          for (int b = 0; b < bsz; ++b) {
            out_lfc[base_oi + static_cast<size_t>(b)] = zlfc;
          }
        }
      }
      prog.set(g1, nullptr, false);
      continue;
    }

    // SoA exact double keys + int32 group payload
    std::vector<double>  keys(static_cast<size_t>(batch_nnz));
    std::vector<int32_t> grps(static_cast<size_t>(batch_nnz));

    // Pass 2: Direct scatter over cached [col_cur[m], col_end[m]) with zero lower_bound
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(T)
#endif
    for (int blk = 0; blk < B_blk; ++blk) {
      int64_t* pos = &blk_cnt[static_cast<size_t>(blk) * BG];
      int64_t m0 = (static_cast<int64_t>(blk) * N_valid) / B_blk;
      int64_t m1 = (static_cast<int64_t>(blk + 1) * N_valid) / B_blk;

      for (int64_t m = m0; m < m1; ++m) {
        int idx = col_cur[static_cast<size_t>(m)];
        int end = col_end[static_cast<size_t>(m)];
        if (idx < end) {
          const auto& v = views[act_k[static_cast<size_t>(m)]];
          double inv_u = act_invu[static_cast<size_t>(m)];
          int32_t gr = act_g[static_cast<size_t>(m)];
          for (; idx < end; ++idx) {
            double val = v.x[idx] * inv_u;
            if (val <= 0.0) continue;
            int b = v.i[idx] - g0;
            int64_t dst = pos[b]++;
            keys[static_cast<size_t>(dst)] = val;
            grps[static_cast<size_t>(dst)] = gr;
          }
        }
        col_cur[static_cast<size_t>(m)] = end;
      }
    }

    // Parallel exact Wilcoxon rank-sum per gene with adaptive 8-bit LSD radix sort
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      RadixScratch<int32_t> r_scratch;
      std::vector<double>  sum_rank(n_groups);
      std::vector<double>  sum_expr(n_groups);
      std::vector<int64_t> nz_grp(n_groups);

#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 8)
#endif
      for (int b = 0; b < bsz; ++b) {
        int64_t s = row_ptr[b], e = row_ptr[b + 1];
        int64_t nz = e - s;
        if (nz < min_cells_gene) continue;

        int g_global = g0 + b;
        if (nz == 0) {
          for (int gr = 0; gr < n_groups; ++gr) {
            size_t oi = static_cast<size_t>(gr) * static_cast<size_t>(G) + static_cast<size_t>(g_global);
            out_lfc[oi] = zero_gene_lfc[gr];
          }
          continue;
        }

        SortedView<int32_t> sv = sort_pos_double_soa(
          keys.data() + s, grps.data() + s, nz, r_scratch
        );

        std::fill(sum_rank.begin(), sum_rank.end(), 0.0);
        std::fill(sum_expr.begin(), sum_expr.end(), 0.0);
        std::fill(nz_grp.begin(), nz_grp.end(), 0);

        int64_t n_zero = N_valid - nz;
        double zero_midrank = 0.5 * static_cast<double>(n_zero + 1);
        double tie_term = static_cast<double>(n_zero) *
                          (static_cast<double>(n_zero) * static_cast<double>(n_zero) - 1.0);

        const uint64_t* uk = sv.u_keys;
        const double*   dk = sv.d_keys;
        const int32_t*  gp = sv.payload;
        bool use_u64 = sv.use_u64;

        int64_t cur = 0;
        while (cur < nz) {
          uint64_t u0 = use_u64 ? uk[cur] : double_to_u64_pos(dk[cur]);
          int64_t nxt = cur + 1;
          if (use_u64) {
            while (nxt < nz && uk[nxt] == u0) nxt++;
          } else {
            double d0 = dk[cur];
            while (nxt < nz && dk[nxt] == d0) nxt++;
          }
          int64_t tlen = nxt - cur;
          double midrank = static_cast<double>(n_zero) +
                           0.5 * static_cast<double>((cur + 1) + nxt);
          if (tlen > 1) {
            tie_term += static_cast<double>(tlen) *
                        (static_cast<double>(tlen) * static_cast<double>(tlen) - 1.0);
          }
          double v0 = use_u64 ? u64_to_double(u0) : dk[cur];
          for (int64_t q = cur; q < nxt; ++q) {
            int32_t gr = gp[q];
            sum_rank[gr] += midrank;
            sum_expr[gr] += v0;
            nz_grp[gr]++;
          }
          cur = nxt;
        }

        double total_expr = 0.0;
        for (int gr = 0; gr < n_groups; ++gr) total_expr += sum_expr[gr];

        double tie_corr = 1.0 - tie_term / (Nd * (Nd * Nd - 1.0));

        for (int gr = 0; gr < n_groups; ++gr) {
          int64_t n1 = grp_n[gr];
          int64_t n2 = N_valid - n1;
          if (n1 == 0 || n2 == 0) continue;
          int64_t z1 = n1 - nz_grp[gr];
          double R1 = sum_rank[gr] + static_cast<double>(z1) * zero_midrank;
          double U1 = R1 - 0.5 * static_cast<double>(n1) * static_cast<double>(n1 + 1);
          double n1n2 = static_cast<double>(n1) * static_cast<double>(n2);
          double auc = U1 / n1n2;
          double mu_U = 0.5 * n1n2;
          double var_U = (n1n2 * (Nd + 1.0) / 12.0) * std::max(0.0, tie_corr);
          double pval = 1.0, log10p = 0.0;
          if (var_U > 1e-18) {
            double abs_z = std::abs(U1 - mu_U) / std::sqrt(var_U);
            normal_twosided_p(abs_z, pval, log10p);
          }
          double m1 = seurat_v5_fc
                        ? ((sum_expr[gr] + pseudocount) / static_cast<double>(n1))
                        : (sum_expr[gr] / static_cast<double>(n1) + pseudocount);
          double m2 = seurat_v5_fc
                        ? (((total_expr - sum_expr[gr]) + pseudocount) / static_cast<double>(n2))
                        : ((total_expr - sum_expr[gr]) / static_cast<double>(n2) + pseudocount);
          double lfc = std::log2(m1 / m2);

          size_t oi = static_cast<size_t>(gr) * static_cast<size_t>(G) + static_cast<size_t>(g_global);
          out_auc[oi]    = auc;
          out_pval[oi]   = pval;
          out_log10p[oi] = log10p;
          out_lfc[oi]    = lfc;
          out_pct1[oi]   = static_cast<double>(nz_grp[gr]) / static_cast<double>(n1);
          out_pct2[oi]   = static_cast<double>(nz - nz_grp[gr]) / static_cast<double>(n2);
        }
      }
    }
    prog.set(g1, nullptr, false);
  }
  {
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%d genes x %d groups (%lld cells)",
                  G, n_groups, static_cast<long long>(N_valid));
    prog.finish(sum_buf);
  }

  IntegerVector col_gene(total_out), col_grp(total_out);
  NumericVector col_auc(total_out), col_pval(total_out), col_log10p(total_out);
  NumericVector col_lfc(total_out), col_p1(total_out), col_p2(total_out);
  for (int gr = 0; gr < n_groups; ++gr) {
    for (int g = 0; g < G; ++g) {
      size_t oi = static_cast<size_t>(gr) * static_cast<size_t>(G) + static_cast<size_t>(g);
      col_grp[oi]    = gr + 1;
      col_gene[oi]   = g + 1;
      col_auc[oi]    = out_auc[oi];
      col_pval[oi]   = out_pval[oi];
      col_log10p[oi] = out_log10p[oi];
      col_lfc[oi]    = out_lfc[oi];
      col_p1[oi]     = out_pct1[oi];
      col_p2[oi]     = out_pct2[oi];
    }
  }

  return DataFrame::create(
    _["group_idx"]   = col_grp,
    _["gene_idx"]    = col_gene,
    _["auc"]         = col_auc,
    _["p_val"]       = col_pval,
    _["log10_p_val"] = col_log10p,
    _["avg_log2FC"]  = col_lfc,
    _["pct.1"]       = col_p1,
    _["pct.2"]       = col_p2
  );
}

// ============================================================================
// 2. Zero-Copy Multi-Layer 2-Group Exact Wilcoxon (FindMarkers logfc=0 / GSEA!)
//    grp_flag: 1 = ident.1, 2 = ident.2, 0 = skip (never subsets/copies matrix!)
// ============================================================================
// [[Rcpp::export]]
DataFrame fast_wilcox_2grp_cpp(const List& counts_list,
                               const IntegerVector& grp_flag,
                               const NumericVector& cell_umi,
                               double scale_factor = 10000.0,
                               double pseudocount = 1.0,
                               bool seurat_v5_fc = true,
                               int min_cells_gene = 1,
                               bool continuity_correct = false,
                               int n_threads = 24,
                               bool show_progress = false) {
  int G = 0;
  int64_t N_all = 0;
  auto views = extract_csc_list(counts_list, G, N_all);
  int K = static_cast<int>(views.size());
  if (static_cast<int64_t>(grp_flag.size()) != N_all ||
      static_cast<int64_t>(cell_umi.size()) != N_all) {
    stop("grp_flag/cell_umi length mismatch");
  }
  if (!std::isfinite(scale_factor) || scale_factor <= 0.0) stop("scale_factor must be positive finite");
  if (!std::isfinite(pseudocount) || pseudocount <= 0.0) stop("pseudocount must be positive finite");

  const int* flag_ptr = grp_flag.begin();
  const double* umi = cell_umi.begin();

  // Build compact active-cell SoA table + persistent CSC column cursors
  std::vector<int32_t> act_k;
  std::vector<int32_t> act_j;
  std::vector<uint8_t> act_is1;
  std::vector<double>  act_invu;
  std::vector<int32_t> col_cur;
  int64_t n1 = 0, n2 = 0;

  int64_t gcell_off = 0;
  for (int k = 0; k < K; ++k) {
    const auto& v = views[k];
    for (int j = 0; j < v.ncol; ++j) {
      int64_t gc = gcell_off + j;
      int f = flag_ptr[gc];
      if (f != 1 && f != 2) continue;
      double u = umi[gc];
      if (!std::isfinite(u) || u < 0.0) {
        stop("fast_wilcox_2grp_cpp: cell_umi contains non-finite or negative values.");
      }
      if (f == 1) n1++; else n2++;
      act_k.push_back(k);
      act_j.push_back(j);
      act_is1.push_back((f == 1) ? static_cast<uint8_t>(1) : static_cast<uint8_t>(0));
      act_invu.push_back((u > 0.0) ? (scale_factor / u) : 0.0);
      col_cur.push_back(v.p[j]);
    }
    gcell_off += v.ncol;
  }
  if (n1 < 1 || n2 < 1) stop("Both ident.1 and ident.2 must contain at least 1 cell");
  int64_t N_sub = n1 + n2;
  std::vector<int32_t> col_end(static_cast<size_t>(N_sub), 0);

  int T = effective_threads(n_threads);
  int B_blk = choose_logical_blocks(N_sub, T);

  NumericVector out_auc(G, 0.5);
  NumericVector out_pval(G, 1.0);
  NumericVector out_log10p(G, 0.0);
  NumericVector out_zstat(G, 0.0);
  NumericVector out_lfc(G, 0.0);
  NumericVector out_pct1(G, 0.0);
  NumericVector out_pct2(G, 0.0);
  IntegerVector out_gene(G);
  for (int g = 0; g < G; ++g) out_gene[g] = g + 1;

  double* p_auc    = out_auc.begin();
  double* p_pval   = out_pval.begin();
  double* p_log10p = out_log10p.begin();
  double* p_zstat  = out_zstat.begin();
  double* p_lfc    = out_lfc.begin();
  double* p_pct1   = out_pct1.begin();
  double* p_pct2   = out_pct2.begin();

  const int BG = 1024;
  std::vector<int64_t> blk_cnt(static_cast<size_t>(B_blk) * BG, 0);

  double Nd = static_cast<double>(N_sub);
  double n1n2 = static_cast<double>(n1) * static_cast<double>(n2);
  double mu_U = 0.5 * n1n2;
  double zero_gene_lfc = std::log2(
    (seurat_v5_fc ? (pseudocount / static_cast<double>(n1)) : pseudocount) /
    (seurat_v5_fc ? (pseudocount / static_cast<double>(n2)) : pseudocount)
  );
  FastSCProgress prog("FindMarkers", G, show_progress, false, "genes", 150, N_sub >= 5000);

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

      int64_t m0 = (static_cast<int64_t>(blk) * N_sub) / B_blk;
      int64_t m1 = (static_cast<int64_t>(blk + 1) * N_sub) / B_blk;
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
    if (ec != 0) throw_count_error(ec, "fast_wilcox_2grp_cpp");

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
      if (min_cells_gene <= 0) {
        for (int b = 0; b < bsz; ++b) {
          p_lfc[g0 + b] = zero_gene_lfc;
        }
      }
      prog.set(g1, nullptr, false);
      continue;
    }

    // SoA exact double keys + compact uint8_t binary group flags (9 bytes/record!)
    std::vector<double>  keys(static_cast<size_t>(batch_nnz));
    std::vector<uint8_t> flags(static_cast<size_t>(batch_nnz));

    // Pass 2: Direct scatter over [col_cur[m], col_end[m])
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(T)
#endif
    for (int blk = 0; blk < B_blk; ++blk) {
      int64_t* pos = &blk_cnt[static_cast<size_t>(blk) * BG];
      int64_t m0 = (static_cast<int64_t>(blk) * N_sub) / B_blk;
      int64_t m1 = (static_cast<int64_t>(blk + 1) * N_sub) / B_blk;

      for (int64_t m = m0; m < m1; ++m) {
        int idx = col_cur[static_cast<size_t>(m)];
        int end = col_end[static_cast<size_t>(m)];
        if (idx < end) {
          const auto& v = views[act_k[static_cast<size_t>(m)]];
          double inv_u = act_invu[static_cast<size_t>(m)];
          uint8_t is1 = act_is1[static_cast<size_t>(m)];
          for (; idx < end; ++idx) {
            double val = v.x[idx] * inv_u;
            if (val <= 0.0) continue;
            int b = v.i[idx] - g0;
            int64_t dst = pos[b]++;
            keys[static_cast<size_t>(dst)] = val;
            flags[static_cast<size_t>(dst)] = is1;
          }
        }
        col_cur[static_cast<size_t>(m)] = end;
      }
    }

#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      RadixScratch<uint8_t> r_scratch;
#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 16)
#endif
      for (int b = 0; b < bsz; ++b) {
        int64_t s = row_ptr[b], e = row_ptr[b + 1];
        int64_t nz = e - s;
        if (nz < min_cells_gene) continue;

        int gg = g0 + b;
        if (nz == 0) {
          p_lfc[gg] = zero_gene_lfc;
          continue;
        }

        SortedView<uint8_t> sv = sort_pos_double_soa(
          keys.data() + s, flags.data() + s, nz, r_scratch
        );

        int64_t n_zero = N_sub - nz;
        double zero_midrank = 0.5 * static_cast<double>(n_zero + 1);
        double tie_term = static_cast<double>(n_zero) *
                          (static_cast<double>(n_zero) * static_cast<double>(n_zero) - 1.0);

        double sum_rank1 = 0.0;
        double sum_expr1 = 0.0, sum_expr2 = 0.0;
        int64_t nz1 = 0, nz2 = 0;

        const uint64_t* uk = sv.u_keys;
        const double*   dk = sv.d_keys;
        const uint8_t*  fl = sv.payload;
        bool use_u64 = sv.use_u64;

        int64_t cur = 0;
        while (cur < nz) {
          uint64_t u0 = use_u64 ? uk[cur] : double_to_u64_pos(dk[cur]);
          int64_t nxt = cur + 1;
          if (use_u64) {
            while (nxt < nz && uk[nxt] == u0) nxt++;
          } else {
            double d0 = dk[cur];
            while (nxt < nz && dk[nxt] == d0) nxt++;
          }
          int64_t tlen = nxt - cur;
          double midrank = static_cast<double>(n_zero) +
                           0.5 * static_cast<double>((cur + 1) + nxt);
          if (tlen > 1) {
            tie_term += static_cast<double>(tlen) *
                        (static_cast<double>(tlen) * static_cast<double>(tlen) - 1.0);
          }
          double v0 = use_u64 ? u64_to_double(u0) : dk[cur];
          int64_t cnt1 = 0;
          for (int64_t q = cur; q < nxt; ++q) {
            cnt1 += fl[q];
          }
          int64_t cnt2 = tlen - cnt1;
          if (cnt1 > 0) {
            sum_rank1 += midrank * static_cast<double>(cnt1);
            sum_expr1 += v0 * static_cast<double>(cnt1);
            nz1 += cnt1;
          }
          if (cnt2 > 0) {
            sum_expr2 += v0 * static_cast<double>(cnt2);
            nz2 += cnt2;
          }
          cur = nxt;
        }

        int64_t z1 = n1 - nz1;
        double R1 = sum_rank1 + static_cast<double>(z1) * zero_midrank;
        double U1 = R1 - 0.5 * static_cast<double>(n1) * static_cast<double>(n1 + 1);
        double auc = U1 / n1n2;
        double tie_corr = 1.0 - tie_term / (Nd * (Nd * Nd - 1.0));
        double var_U = (n1n2 * (Nd + 1.0) / 12.0) * std::max(0.0, tie_corr);

        double pval = 1.0, log10p = 0.0, z_signed = 0.0;
        if (var_U > 1e-18) {
          double diff = U1 - mu_U;
          double adj = continuity_correct ? std::max(0.0, std::abs(diff) - 0.5) : std::abs(diff);
          double abs_z = adj / std::sqrt(var_U);
          z_signed = (diff >= 0.0) ? abs_z : -abs_z;
          normal_twosided_p(abs_z, pval, log10p);
        }

        double m1 = seurat_v5_fc
                      ? ((sum_expr1 + pseudocount) / static_cast<double>(n1))
                      : (sum_expr1 / static_cast<double>(n1) + pseudocount);
        double m2 = seurat_v5_fc
                      ? ((sum_expr2 + pseudocount) / static_cast<double>(n2))
                      : (sum_expr2 / static_cast<double>(n2) + pseudocount);
        double lfc = std::log2(m1 / m2);

        p_auc[gg]    = auc;
        p_pval[gg]   = pval;
        p_log10p[gg] = log10p;
        p_zstat[gg]  = z_signed;
        p_lfc[gg]    = lfc;
        p_pct1[gg]   = static_cast<double>(nz1) / static_cast<double>(n1);
        p_pct2[gg]   = static_cast<double>(nz2) / static_cast<double>(n2);
      }
    }
    prog.set(g1, nullptr, false);
  }
  {
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%d genes (%lld vs %lld cells)",
                  G, static_cast<long long>(n1), static_cast<long long>(n2));
    prog.finish(sum_buf);
  }

  return DataFrame::create(
    _["gene_idx"]    = out_gene,
    _["p_val"]       = out_pval,
    _["log10_p_val"] = out_log10p,
    _["z_stat"]      = out_zstat,
    _["auc"]         = out_auc,
    _["avg_log2FC"]  = out_lfc,
    _["pct.1"]       = out_pct1,
    _["pct.2"]       = out_pct2
  );
}
