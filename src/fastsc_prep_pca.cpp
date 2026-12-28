// ============================================================================
// FastSC v3.3.1 — Multi-Layer Stats, Exact VST, Exact Unique-UMI NB-Pearson
// Residuals, Zero-Dense Sparse + Low-Rank SVD with Double-Precision FWL
// Covariate Regression & Free Exact Statistical Leverage Scores
// ============================================================================

#include "fastsc_common.h"
#include <cfloat>

using namespace Rcpp;
using namespace fastsc;

// ============================================================================
// 1. Multi-layer exact gene & cell stats (LogNorm + raw mean/var + MoM NB theta)
//    Immune to R 32-bit 2.14B nnz overflow; OpenMP parallel with zero atomics
//    v3.3.1: Validates finite non-negative counts and valid row indices (P0-04)
// ============================================================================
// [[Rcpp::export]]
List fast_multilayer_stats_cpp(const List& counts_list,
                               double scale_factor = 10000.0,
                               int n_threads = 24) {
  if (!std::isfinite(scale_factor) || scale_factor <= 0.0) {
    stop("scale_factor must be finite and positive");
  }
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());

  std::vector<int64_t> col_off(K + 1, 0);
  for (int k = 0; k < K; ++k) col_off[k + 1] = col_off[k] + views[k].ncol;

  NumericVector cell_umi(N);
  double* umi_ptr = cell_umi.begin();

  int T = effective_threads(n_threads);
  std::vector<std::vector<long double>> t_raw_sum(T, std::vector<long double>(G, 0.0L));
  std::vector<std::vector<long double>> t_raw_sq(T, std::vector<long double>(G, 0.0L));
  std::vector<std::vector<long double>> t_raw_cn(T, std::vector<long double>(G, 0.0L));
  std::vector<std::vector<long double>> t_log_sum(T, std::vector<long double>(G, 0.0L));
  std::vector<std::vector<long double>> t_log_sq(T, std::vector<long double>(G, 0.0L));
  std::vector<std::vector<int64_t>>     t_nnz(T, std::vector<int64_t>(G, 0));

  // 0 = OK, 1 = non-finite count/colsum, 2 = negative count, 3 = row index out of range
  std::atomic<int> bad_flag(0);

  for (int k = 0; k < K; ++k) {
    const auto& v = views[k];
    int64_t off = col_off[k];
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      int tid = current_thread_id();
      auto& rsum = t_raw_sum[tid];
      auto& rsq  = t_raw_sq[tid];
      auto& rcn  = t_raw_cn[tid];
      auto& lsum = t_log_sum[tid];
      auto& lsq  = t_log_sq[tid];
      auto& gnnz = t_nnz[tid];
      int local_err = 0;

#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 256)
#endif
      for (int j = 0; j < v.ncol; ++j) {
        if (local_err != 0) continue;
        int start = v.p[j];
        int end   = v.p[j + 1];
        // Pure auto-vectorizable pass 1: NaN poisons s, negative poisons mn (caught in O(1) after loop!)
        double s = 0.0;
        double mn = 0.0;
        for (int idx = start; idx < end; ++idx) {
          double c = v.x[idx];
          s += c;
          if (c < mn) mn = c;
        }
        if (!std::isfinite(s)) {
          local_err = 1;
          continue;
        }
        if (mn < 0.0) {
          local_err = 2;
          continue;
        }
        umi_ptr[off + j] = s;
        double inv_s = (s > 0.0) ? (scale_factor / s) : 0.0;
        for (int idx = start; idx < end; ++idx) {
          int g = v.i[idx];
          if (static_cast<unsigned>(g) >= static_cast<unsigned>(G)) {
            local_err = 3;
            break;
          }
          double c = v.x[idx];
          if (c == 0.0) continue;
          rsum[g] += static_cast<long double>(c);
          rsq[g]  += static_cast<long double>(c) * static_cast<long double>(c);
          rcn[g]  += static_cast<long double>(c) * static_cast<long double>(s);
          double lv = std::log1p(c * inv_s);
          lsum[g] += static_cast<long double>(lv);
          lsq[g]  += static_cast<long double>(lv) * static_cast<long double>(lv);
          gnnz[g] += 1;
        }
      }
      if (local_err != 0) {
        int expected = 0;
        bad_flag.compare_exchange_strong(expected, local_err, std::memory_order_relaxed);
      }
    }
  }

  int err = bad_flag.load(std::memory_order_relaxed);
  if (err == 1) stop("counts_list contains non-finite (NA/NaN/Inf) values or column sum overflow");
  if (err == 2) stop("counts_list contains negative count values");
  if (err == 3) stop("Corrupt dgCMatrix: row index out of [0, nrow)");

  long double S1 = 0.0L, S2 = 0.0L;
#ifdef _OPENMP
  #pragma omp parallel for reduction(+:S1,S2) num_threads(T)
#endif
  for (int64_t j = 0; j < N; ++j) {
    long double nj = static_cast<long double>(umi_ptr[j]);
    S1 += nj;
    S2 += nj * nj;
  }

  NumericVector raw_sum(G), raw_mean(G), raw_var(G), log_mean(G), log_var(G), mom_theta(G);
  NumericVector gene_nnz(G);
  long double Nd = static_cast<long double>(N);
  long double invNm1 = (N > 1) ? (1.0L / (Nd - 1.0L)) : 0.0L;

#ifdef _OPENMP
  #pragma omp parallel for num_threads(T)
#endif
  for (int g = 0; g < G; ++g) {
    long double rs = 0.0L, r2 = 0.0L, rcn = 0.0L, ls = 0.0L, l2 = 0.0L;
    int64_t nz = 0;
    for (int t = 0; t < T; ++t) {
      rs  += t_raw_sum[t][g];
      r2  += t_raw_sq[t][g];
      rcn += t_raw_cn[t][g];
      ls  += t_log_sum[t][g];
      l2  += t_log_sq[t][g];
      nz  += t_nnz[t][g];
    }
    raw_sum[g] = static_cast<double>(rs);
    gene_nnz[g] = static_cast<double>(nz);
    long double rm = (N > 0) ? (rs / Nd) : 0.0L;
    raw_mean[g] = static_cast<double>(rm);
    long double rv = (r2 - Nd * rm * rm) * invNm1;
    raw_var[g] = (rv > 0.0L) ? static_cast<double>(rv) : 0.0;

    long double lm = (N > 0) ? (ls / Nd) : 0.0L;
    log_mean[g] = static_cast<double>(lm);
    long double lv = (l2 - Nd * lm * lm) * invNm1;
    log_var[g] = (lv > 0.0L) ? static_cast<double>(lv) : 0.0;

    if (rs > 0.0L && S1 > 0.0L && S2 > 0.0L) {
      long double pg = rs / S1;
      long double p2S2 = pg * pg * S2;
      long double ss_res = r2 - 2.0L * pg * rcn + p2S2;
      long double alpha = (ss_res - rs) / p2S2;
      if (alpha > 1e-6L) {
        double th = static_cast<double>(1.0L / alpha);
        mom_theta[g] = std::min(1e4, std::max(1e-3, th));
      } else {
        mom_theta[g] = 1e4;
      }
    } else {
      mom_theta[g] = NA_REAL;
    }
  }

  return List::create(
    _["n_genes"]   = G,
    _["n_cells"]   = static_cast<double>(N),
    _["total_umi"] = static_cast<double>(S1),
    _["cell_umi"]  = cell_umi,
    _["raw_sum"]   = raw_sum,
    _["raw_mean"]  = raw_mean,
    _["raw_var"]   = raw_var,
    _["gene_nnz"]  = gene_nnz,
    _["log_mean"]  = log_mean,
    _["log_var"]   = log_var,
    _["mom_theta"] = mom_theta
  );
}

// ============================================================================
// 2. Exact Seurat VST standardized variance (multi-layer, O(nnz))
// ============================================================================
// [[Rcpp::export]]
NumericVector fast_multilayer_vst_varstd_cpp(const List& counts_list,
                                             const NumericVector& raw_mean,
                                             const NumericVector& exp_sd,
                                             double clip_max,
                                             int n_threads = 24) {
  if (!std::isfinite(clip_max) || clip_max <= 0.0) {
    stop("clip_max must be finite and positive");
  }
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());
  if (raw_mean.size() != G || exp_sd.size() != G) stop("raw_mean/exp_sd length mismatch");

  const double* mu = raw_mean.begin();
  const double* sd = exp_sd.begin();
  std::vector<double> inv_sd(G, 0.0), z0(G, 0.0), z0_sq(G, 0.0);
  for (int g = 0; g < G; ++g) {
    if (std::isfinite(mu[g]) && sd[g] > 0.0 && std::isfinite(sd[g])) {
      inv_sd[g] = 1.0 / sd[g];
      z0[g] = -mu[g] * inv_sd[g];
      z0_sq[g] = z0[g] * z0[g];
    }
  }

  int T = effective_threads(n_threads);
  std::vector<std::vector<long double>> t_delta(T, std::vector<long double>(G, 0.0L));
  std::atomic<int> bad_flag(0);

  for (int k = 0; k < K; ++k) {
    const auto& v = views[k];
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      int tid = current_thread_id();
      auto& del = t_delta[tid];
#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 256)
#endif
      for (int j = 0; j < v.ncol; ++j) {
        if (bad_flag.load(std::memory_order_relaxed) != 0) continue;
        int start = v.p[j], end = v.p[j + 1];
        for (int idx = start; idx < end; ++idx) {
          int g = v.i[idx];
          if (g < 0 || g >= G) {
            bad_flag.store(3, std::memory_order_relaxed);
            break;
          }
          double c = v.x[idx];
          if (!std::isfinite(c)) {
            bad_flag.store(1, std::memory_order_relaxed);
            break;
          }
          if (c < 0.0) {
            bad_flag.store(2, std::memory_order_relaxed);
            break;
          }
          double isd = inv_sd[g];
          if (isd == 0.0) continue;
          double z = (c - mu[g]) * isd;
          if (z > clip_max) z = clip_max;
          del[g] += static_cast<long double>(z * z - z0_sq[g]);
        }
      }
    }
  }

  int err = bad_flag.load(std::memory_order_relaxed);
  if (err == 1) stop("counts_list contains non-finite (NA/NaN/Inf) values");
  if (err == 2) stop("counts_list contains negative count values");
  if (err == 3) stop("Corrupt dgCMatrix: row index out of [0, nrow)");

  NumericVector var_std(G);
  long double Nd = static_cast<long double>(N);
  long double invNm1 = (N > 1) ? (1.0L / (Nd - 1.0L)) : 0.0L;
#ifdef _OPENMP
  #pragma omp parallel for num_threads(T)
#endif
  for (int g = 0; g < G; ++g) {
    if (inv_sd[g] == 0.0) { var_std[g] = 0.0; continue; }
    long double acc = Nd * static_cast<long double>(z0_sq[g]);
    for (int t = 0; t < T; ++t) acc += t_delta[t][g];
    var_std[g] = (acc > 0.0L) ? static_cast<double>(acc * invNm1) : 0.0;
  }
  return var_std;
}

// ============================================================================
// 3. Exact Analytical NB Pearson Residual Variance (SCT v2 / Lause-Kobak)
//    v3.3.1 P0-18 fix: Exact unique-UMI baseline summation (zero binning drift)
//    and strict non-negative finite validation (P0-04)
// ============================================================================
namespace {
// On e.g. Apple Silicon, long double only has double precision. A long
// stream of sparse corrections can then lose more than the entire residual.
// Carry the rounding error between additions on these targets only.
#if LDBL_MANT_DIG == DBL_MANT_DIG
struct SctSum {
  long double value = 0, error = 0;
  void operator+=(long double x) {
    const long double y = x - error;
    const long double next = value + y;
    error = (next - value) - y;
    value = next;
  }
  operator long double() const { return value; }
};
#else
using SctSum = long double;
#endif
}

// [[Rcpp::export]]
List fast_multilayer_sct_resvar_cpp(const List& counts_list,
                                    const NumericVector& cell_umi,
                                    const NumericVector& gene_umi,
                                    const NumericVector& theta,
                                    double clip_val,
                                    int n_threads = 24) {
  if (!std::isfinite(clip_val) || clip_val <= 0.0) {
    stop("clip_val must be finite and positive");
  }
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());
  if (static_cast<int64_t>(cell_umi.size()) != N) stop("cell_umi length mismatch");
  if (gene_umi.size() != G || theta.size() != G) stop("gene_umi/theta length mismatch");

  const double* umi = cell_umi.begin();
  std::vector<int64_t> col_off(K + 1, 0);
  for (int k = 0; k < K; ++k) col_off[k + 1] = col_off[k] + views[k].ncol;

  long double total_umi_ld = 0.0L;
  std::vector<double> pos_umi;
  pos_umi.reserve(static_cast<size_t>(N));
  for (int64_t j = 0; j < N; ++j) {
    double uj = umi[j];
    if (!std::isfinite(uj) || uj < 0.0) {
      stop("cell_umi must contain only finite non-negative values");
    }
    if (uj > 0.0) {
      total_umi_ld += static_cast<long double>(uj);
      pos_umi.push_back(uj);
    }
  }
  double total_umi = static_cast<double>(total_umi_ld);

  std::vector<double> pg(G, 0.0), inv_th(G, 0.0);
  for (int g = 0; g < G; ++g) {
    double gu = gene_umi[g];
    if (!std::isfinite(gu) || gu < 0.0) {
      stop("gene_umi must contain only finite non-negative values");
    }
    if (gu > 0.0 && total_umi > 0.0 && std::isfinite(theta[g]) && theta[g] > 0.0) {
      pg[g] = gu / total_umi;
      inv_th[g] = 1.0 / theta[g];
    }
  }

  // Group positive cell UMIs by exact unique values (u_val, count)
  std::sort(pos_umi.begin(), pos_umi.end());
  std::vector<double> uniq_u;
  std::vector<double> uniq_w;
  if (!pos_umi.empty()) {
    uniq_u.reserve(std::min<size_t>(pos_umi.size(), 65536));
    uniq_w.reserve(std::min<size_t>(pos_umi.size(), 65536));
    double cur_u = pos_umi[0];
    int64_t cur_c = 1;
    for (size_t idx = 1; idx < pos_umi.size(); ++idx) {
      if (pos_umi[idx] == cur_u) {
        cur_c++;
      } else {
        uniq_u.push_back(cur_u);
        uniq_w.push_back(static_cast<double>(cur_c));
        cur_u = pos_umi[idx];
        cur_c = 1;
      }
    }
    uniq_u.push_back(cur_u);
    uniq_w.push_back(static_cast<double>(cur_c));
  }

  // Exact unique-UMI baseline for <= 65536 (and chunked exact up to 262144);
  // high-resolution 16384-bin fallback only for extreme continuous float inputs
  bool exact_mode = true;
  std::vector<double> base_u;
  std::vector<double> base_w;
  if (uniq_u.size() <= 262144) {
    base_u = std::move(uniq_u);
    base_w = std::move(uniq_w);
  } else {
    exact_mode = false;
    const int NBINS = 16384;
    double min_u = uniq_u.front();
    double max_u = uniq_u.back();
    double lmin = std::log(std::max(1e-300, min_u));
    double lmax = std::log(std::max(min_u * (1.0 + 1e-12), max_u));
    double inv_span = (lmax > lmin) ? ((NBINS - 1) / (lmax - lmin)) : 0.0;
    std::vector<double> bin_cnt(NBINS, 0.0);
    std::vector<double> bin_sum(NBINS, 0.0);
    for (size_t idx = 0; idx < uniq_u.size(); ++idx) {
      double u = uniq_u[idx];
      double w = uniq_w[idx];
      double scaled = (std::log(std::max(1e-300, u)) - lmin) * inv_span;
      int b = std::isfinite(scaled) ? static_cast<int>(scaled) : 0;
      if (b < 0) b = 0;
      if (b >= NBINS) b = NBINS - 1;
      bin_cnt[b] += w;
      bin_sum[b] += w * u;
    }
    base_u.reserve(NBINS);
    base_w.reserve(NBINS);
    for (int b = 0; b < NBINS; ++b) {
      if (bin_cnt[b] > 0.0) {
        base_w.push_back(bin_cnt[b]);
        base_u.push_back(bin_sum[b] / bin_cnt[b]);
      }
    }
  }
  size_t n_base = base_u.size();

  int T = effective_threads(n_threads);
  std::vector<long double> base_s1(G, 0.0L), base_s2(G, 0.0L);

  // Use IDENTICAL r0 expression (inv_sd = 1 / sqrt(mu + mu^2 * ith); r0 = -mu * inv_sd)
  // in both baseline and nonzero delta pass so exact zero-variance genes cancel bit-for-bit
  static constexpr size_t UBLK = 16384;
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int g = 0; g < G; ++g) {
    double p = pg[g];
    if (p <= 0.0) continue;
    double ith = inv_th[g];
    SctSum s1{}, s2{};
    for (size_t b0 = 0; b0 < n_base; b0 += UBLK) {
      size_t b1 = std::min(n_base, b0 + UBLK);
      SctSum blk1{}, blk2{};
      for (size_t b = b0; b < b1; ++b) {
        double mu = p * base_u[b];
        if (mu <= 0.0) continue;
        double inv_sd = 1.0 / std::sqrt(mu + mu * mu * ith);
        double r0 = -mu * inv_sd;
        if (r0 < -clip_val) r0 = -clip_val;
        long double ld_w = static_cast<long double>(base_w[b]);
        long double ld_r0 = static_cast<long double>(r0);
        blk1 += ld_w * ld_r0;
        blk2 += ld_w * (ld_r0 * ld_r0);
      }
      s1 += blk1;
      s2 += blk2;
    }
    base_s1[g] = s1;
    base_s2[g] = s2;
  }

  std::vector<std::vector<SctSum>> t_d1(T, std::vector<SctSum>(G));
  std::vector<std::vector<SctSum>> t_d2(T, std::vector<SctSum>(G));
  std::atomic<int> bad_flag(0);

  for (int k = 0; k < K; ++k) {
    const auto& v = views[k];
    int64_t off = col_off[k];
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      int tid = current_thread_id();
      auto& d1 = t_d1[tid];
      auto& d2 = t_d2[tid];
#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 256)
#endif
      for (int j = 0; j < v.ncol; ++j) {
        if (bad_flag.load(std::memory_order_relaxed) != 0) continue;
        double nj = umi[off + j];
        if (nj <= 0.0) continue;
        int start = v.p[j], end = v.p[j + 1];
        for (int idx = start; idx < end; ++idx) {
          int g = v.i[idx];
          if (g < 0 || g >= G) {
            bad_flag.store(3, std::memory_order_relaxed);
            break;
          }
          double c = v.x[idx];
          if (!std::isfinite(c)) {
            bad_flag.store(1, std::memory_order_relaxed);
            break;
          }
          if (c < 0.0) {
            bad_flag.store(2, std::memory_order_relaxed);
            break;
          }
          double p = pg[g];
          if (p <= 0.0) continue;
          double mu = p * nj;
          if (mu <= 0.0) continue;
          double inv_sd = 1.0 / std::sqrt(mu + mu * mu * inv_th[g]);
          double r0 = -mu * inv_sd;
          if (r0 < -clip_val) r0 = -clip_val;
          double r = (c - mu) * inv_sd;
          if (r > clip_val) r = clip_val;
          else if (r < -clip_val) r = -clip_val;
          long double ld_r  = static_cast<long double>(r);
          long double ld_r0 = static_cast<long double>(r0);
          d1[g] += (ld_r - ld_r0);
          d2[g] += (ld_r * ld_r - ld_r0 * ld_r0);
        }
      }
    }
  }

  int err = bad_flag.load(std::memory_order_relaxed);
  if (err == 1) stop("counts_list contains non-finite (NA/NaN/Inf) values");
  if (err == 2) stop("counts_list contains negative count values");
  if (err == 3) stop("Corrupt dgCMatrix: row index out of [0, nrow)");

  NumericVector res_mean(G), res_var(G);
  long double Nd = static_cast<long double>(N);
  long double invNm1 = (N > 1) ? (1.0L / (Nd - 1.0L)) : 0.0L;
#ifdef _OPENMP
  #pragma omp parallel for num_threads(T)
#endif
  for (int g = 0; g < G; ++g) {
    if (pg[g] <= 0.0) { res_mean[g] = 0.0; res_var[g] = 0.0; continue; }
    long double s1 = base_s1[g], s2 = base_s2[g];
    for (int t = 0; t < T; ++t) { s1 += t_d1[t][g]; s2 += t_d2[t][g]; }
    long double m = (N > 0) ? (s1 / Nd) : 0.0L;
    long double vr = (s2 - Nd * m * m) * invNm1;
    long double base_scale = base_s2[g] * invNm1;
    // Eliminate ~1e-17 rounding dust when baseline & nonzero residuals cancel identically
    if (vr <= 0.0L || (exact_mode && base_scale > 0.0L && vr <= 1e-14L * base_scale)) {
      vr = 0.0L;
    }
    if (exact_mode && std::abs(m) <= 1e-14L * (std::abs(base_s1[g]) / std::max(1.0L, Nd))) {
      m = 0.0L;
    }
    res_mean[g] = static_cast<double>(m);
    res_var[g]  = static_cast<double>(vr);
  }

  return List::create(_["res_mean"] = res_mean, _["res_var"] = res_var);
}

// ============================================================================
// 4. FastSC v3.3.1 Zero-Dense Sparse + Low-Rank Randomized SVD
//    + Double-Precision Frisch-Waugh-Lovell Covariate Regression
//    + Templated HVG Index Width (uint16_t <= 65536, uint32_t > 65536)
//    + Exact Effective-Rank Cap (L <= N - r_eff) & Fused Embedding/Leverage Dot
// ============================================================================
namespace {

template <typename IdxT>
static List fast_zero_dense_pca_impl(const std::vector<CSCView>& views,
                                     int G,
                                     int64_t N,
                                     const IntegerVector& hvg_idx1,
                                     const NumericVector& cell_umi,
                                     int mode,
                                     const NumericVector& param1,
                                     const NumericVector& param2,
                                     const NumericVector& res_mean,
                                     const NumericMatrix& cov_mat,
                                     bool scale_after_regress,
                                     double scale_factor,
                                     double clip_val,
                                     int npcs,
                                     int oversample,
                                     int q_iter,
                                     int n_threads,
                                     int seed,
                                     bool show_progress) {
  int K = static_cast<int>(views.size());
  int H = hvg_idx1.size();
  int T = effective_threads(n_threads);
  BlasThreadGuard blas_guard(1);
  int total_steps = 3 + q_iter;
  FastSCProgress prog("PCA", total_steps, show_progress, false, "steps", 150, N >= 5000);

  std::vector<int> g2h(G, -1);
  for (int h = 0; h < H; ++h) {
    int g0 = hvg_idx1[h] - 1;
    if (g0 < 0 || g0 >= G) stop("hvg_idx1 out of bounds");
    g2h[g0] = h;
  }

  double total_umi = 0.0;
  const double* umi_d = cell_umi.begin();
  for (int64_t j = 0; j < N; ++j) {
    if (!std::isfinite(umi_d[j]) || umi_d[j] < 0.0) {
      stop("cell_umi must contain only finite non-negative values");
    }
    total_umi += umi_d[j];
  }

  std::vector<double> p1_d(H, 0.0), p2_d(H, 0.0), rm_d(H, 0.0);
  std::vector<float> z0_log(H, 0.0f);
  for (int h = 0; h < H; ++h) {
    if (mode == 0) {
      double m = param1[h];
      double s = param2[h];
      p1_d[h] = std::isfinite(m) ? m : 0.0;
      p2_d[h] = (s > 1e-12 && std::isfinite(s)) ? (1.0 / s) : 0.0;
      double z0 = std::max(-clip_val, std::min(clip_val, -p1_d[h] * p2_d[h]));
      z0_log[h] = static_cast<float>(z0);
    } else {
      double gu = param1[h];
      double th = param2[h];
      p1_d[h] = (std::isfinite(gu) && gu > 0.0 && total_umi > 0.0) ? (gu / total_umi) : 0.0;
      p2_d[h] = (th > 0.0 && std::isfinite(th)) ? (1.0 / th) : 0.0;
      rm_d[h] = std::isfinite(res_mean[h]) ? res_mean[h] : 0.0;
    }
  }

  // Step 1: Build low-rank baseline A_base = U_base (H x R) * V_cell^T (R x N)
  int R_rank = 1;
  bool implicit_v1 = (mode == 0);
  std::vector<float> U_base;
  std::vector<float> V_cell;

  if (mode == 0) {
    R_rank = 1;
    U_base = z0_log;
  } else {
    const int NGRID = 512;
    double min_u = 1e300, max_u = 0.0;
    for (int64_t j = 0; j < N; ++j) {
      if (umi_d[j] > 0.0) {
        if (umi_d[j] < min_u) min_u = umi_d[j];
        if (umi_d[j] > max_u) max_u = umi_d[j];
      }
    }
    if (min_u > max_u) { min_u = 1.0; max_u = 1.0; }
    double lmin = std::log(std::max(1.0, min_u));
    double lmax = std::log(std::max(min_u + 1.0, max_u));
    std::vector<double> u_grid(NGRID);
    for (int b = 0; b < NGRID; ++b) {
      double frac = static_cast<double>(b) / static_cast<double>(NGRID - 1);
      u_grid[b] = std::exp(lmin + frac * (lmax - lmin));
    }

    arma::mat M_grid(H, NGRID);
#ifdef _OPENMP
    #pragma omp parallel for num_threads(T)
#endif
    for (int b = 0; b < NGRID; ++b) {
      double ub = u_grid[b];
      double* col = M_grid.colptr(b);
      for (int h = 0; h < H; ++h) {
        double mu = p1_d[h] * ub;
        double r0 = 0.0;
        if (mu > 0.0) {
          double inv_sd = 1.0 / std::sqrt(mu + mu * mu * p2_d[h]);
          r0 = -mu * inv_sd;
          if (r0 < -clip_val) r0 = -clip_val;
        }
        col[h] = r0 - rm_d[h];
      }
    }
    arma::mat Ug, Vg;
    arma::vec sg;
    bool ok_grid = arma::svd_econ(Ug, sg, Vg, M_grid);
    if (!ok_grid || sg.n_elem == 0) {
      stop("SVD failed during SCT low-rank baseline construction");
    }
    int r_keep = 1;
    double s0 = sg[0];
    for (int r = 1; r < std::min(12, static_cast<int>(sg.n_elem)); ++r) {
      if (s0 > 0.0 && sg[r] > 1e-7 * s0) r_keep = r + 1;
    }
    R_rank = r_keep;
    U_base.resize(static_cast<size_t>(H) * R_rank);
    for (int h = 0; h < H; ++h)
      for (int r = 0; r < R_rank; ++r)
        U_base[static_cast<size_t>(h) * R_rank + r] = static_cast<float>(Ug(h, r) * sg[r]);

    std::vector<float> V_grid(static_cast<size_t>(NGRID) * R_rank);
    for (int b = 0; b < NGRID; ++b)
      for (int r = 0; r < R_rank; ++r)
        V_grid[static_cast<size_t>(b) * R_rank + r] = static_cast<float>(Vg(b, r));

    V_cell.assign(static_cast<size_t>(N) * R_rank, 0.0f);
    double inv_span = (lmax > lmin) ? (static_cast<double>(NGRID - 1) / (lmax - lmin)) : 0.0;
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(T)
#endif
    for (int64_t j = 0; j < N; ++j) {
      double nj = umi_d[j];
      if (nj <= 0.0) continue;
      double pos = (std::log(nj) - lmin) * inv_span;
      if (pos < 0.0) pos = 0.0;
      if (pos > static_cast<double>(NGRID - 1)) pos = static_cast<double>(NGRID - 1);
      int b0 = static_cast<int>(pos);
      int b1 = std::min(NGRID - 1, b0 + 1);
      float w1 = static_cast<float>(pos - static_cast<double>(b0));
      float w0 = 1.0f - w1;
      const float* vg0 = &V_grid[static_cast<size_t>(b0) * R_rank];
      const float* vg1 = &V_grid[static_cast<size_t>(b1) * R_rank];
      float* vc = &V_cell[static_cast<size_t>(j) * R_rank];
      for (int r = 0; r < R_rank; ++r) vc[r] = w0 * vg0[r] + w1 * vg1[r];
    }
  }

  // Step 2: Single parallel pass to extract HVG-only sparse Delta matrix
  std::vector<int64_t> col_off(K + 1, 0);
  for (int k = 0; k < K; ++k) col_off[k + 1] = col_off[k] + views[k].ncol;

  std::vector<int64_t> sub_p(N + 1, 0);
  std::atomic<int> bad_flag(0);
  for (int k = 0; k < K; ++k) {
    const auto& v = views[k];
    int64_t off = col_off[k];
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 512) num_threads(T)
#endif
    for (int j = 0; j < v.ncol; ++j) {
      if (bad_flag.load(std::memory_order_relaxed) != 0) continue;
      int64_t cnt = 0;
      for (int idx = v.p[j]; idx < v.p[j + 1]; ++idx) {
        int g = v.i[idx];
        if (g < 0 || g >= G) {
          bad_flag.store(3, std::memory_order_relaxed);
          break;
        }
        if (g2h[g] >= 0) cnt++;
      }
      sub_p[off + j + 1] = cnt;
    }
  }
  if (bad_flag.load(std::memory_order_relaxed) == 3) {
    stop("Corrupt dgCMatrix: row index out of [0, nrow)");
  }
  for (int64_t j = 0; j < N; ++j) sub_p[j + 1] += sub_p[j];
  int64_t total_sub_nnz = sub_p[N];

  std::vector<IdxT>  sub_i(total_sub_nnz);
  std::vector<float> sub_delta(total_sub_nnz);
  for (int k = 0; k < K; ++k) {
    const auto& v = views[k];
    int64_t off = col_off[k];
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 512) num_threads(T)
#endif
    for (int j = 0; j < v.ncol; ++j) {
      if (bad_flag.load(std::memory_order_relaxed) != 0) continue;
      int64_t gcell = off + j;
      double nj = umi_d[gcell];
      double isf = (nj > 0.0) ? (scale_factor / nj) : 0.0;
      int64_t pos = sub_p[gcell];
      for (int idx = v.p[j]; idx < v.p[j + 1]; ++idx) {
        int h = g2h[v.i[idx]];
        if (h < 0) continue;
        double c = v.x[idx];
        if (!std::isfinite(c)) {
          bad_flag.store(1, std::memory_order_relaxed);
          break;
        }
        if (c < 0.0) {
          bad_flag.store(2, std::memory_order_relaxed);
          break;
        }
        sub_i[pos] = static_cast<IdxT>(h);
        if (mode == 0) {
          double lv = std::log1p(c * isf);
          double z = (lv - p1_d[h]) * p2_d[h];
          if (z > clip_val) z = clip_val;
          else if (z < -clip_val) z = -clip_val;
          sub_delta[pos] = static_cast<float>(z - static_cast<double>(z0_log[h]));
        } else {
          double mu = p1_d[h] * nj;
          if (mu > 0.0) {
            double inv_sd = 1.0 / std::sqrt(mu + mu * mu * p2_d[h]);
            double r0 = -mu * inv_sd;
            if (r0 < -clip_val) r0 = -clip_val;
            double r = (c - mu) * inv_sd;
            if (r > clip_val) r = clip_val;
            else if (r < -clip_val) r = -clip_val;
            sub_delta[pos] = static_cast<float>(r - r0);
          } else {
            sub_delta[pos] = 0.0f;
          }
        }
        pos++;
      }
    }
  }
  int err = bad_flag.load(std::memory_order_relaxed);
  if (err == 1) stop("counts_list contains non-finite (NA/NaN/Inf) values");
  if (err == 2) stop("counts_list contains negative count values");

  // Double-precision helper for FWL projection W_cov = A * Q_cov (eliminates float cancellation)
  auto mul_A_Z_double = [&](const std::vector<double>& Zin, int L_in, std::vector<double>& Yout) {
    std::vector<std::vector<double>> VtZ_loc(T, std::vector<double>(static_cast<size_t>(R_rank) * L_in, 0.0));
    std::vector<std::vector<double>> Yloc(T, std::vector<double>(static_cast<size_t>(H) * L_in, 0.0));

#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      int tid = current_thread_id();
      double* vtz = VtZ_loc[tid].data();
      double* yl  = Yloc[tid].data();

#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 1024)
#endif
      for (int64_t j = 0; j < N; ++j) {
        const double* zr = &Zin[static_cast<size_t>(j) * L_in];
        if (implicit_v1) {
#ifdef _OPENMP
          #pragma omp simd
#endif
          for (int c = 0; c < L_in; ++c) vtz[c] += zr[c];
        } else {
          const float* vc = &V_cell[static_cast<size_t>(j) * R_rank];
          for (int r = 0; r < R_rank; ++r) {
            double vr = static_cast<double>(vc[r]);
            double* vr_row = vtz + static_cast<size_t>(r) * L_in;
#ifdef _OPENMP
            #pragma omp simd
#endif
            for (int c = 0; c < L_in; ++c) vr_row[c] += vr * zr[c];
          }
        }
        int64_t ps = sub_p[j], pe = sub_p[j + 1];
        for (int64_t pos = ps; pos < pe; ++pos) {
          int h = static_cast<int>(sub_i[pos]);
          double d = static_cast<double>(sub_delta[pos]);
          double* yh = yl + static_cast<size_t>(h) * L_in;
#ifdef _OPENMP
          #pragma omp simd
#endif
          for (int c = 0; c < L_in; ++c) yh[c] += d * zr[c];
        }
      }
    }

    std::vector<double> VtZ(static_cast<size_t>(R_rank) * L_in, 0.0);
    for (int t = 0; t < T; ++t)
      for (size_t i = 0; i < VtZ.size(); ++i) VtZ[i] += VtZ_loc[t][i];

    Yout.assign(static_cast<size_t>(H) * L_in, 0.0);
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(T)
#endif
    for (int h = 0; h < H; ++h) {
      double* yo = &Yout[static_cast<size_t>(h) * L_in];
      for (int c = 0; c < L_in; ++c) {
        double base = 0.0;
        for (int r = 0; r < R_rank; ++r)
          base += static_cast<double>(U_base[static_cast<size_t>(h) * R_rank + r]) *
                  VtZ[static_cast<size_t>(r) * L_in + c];
        double sp = 0.0;
        for (int t = 0; t < T; ++t) sp += Yloc[t][static_cast<size_t>(h) * L_in + c];
        yo[c] = base + sp;
      }
    }
  };

  // Step 2.5 (v3.3.1 Double-Precision FWL): Exact Zero-Dense Covariate Orthogonal Projection
  // A_perp = A * (I - Q_C * Q_C^T) = [U_base, -W_C] * [V_cell, Q_C]^T + Delta_sparse
  int cov_rank = 0;
  if (cov_mat.ncol() > 0) {
    std::vector<double> Q_cov_d;
    cov_rank = orthonormalize_covariates(cov_mat, N, T, Q_cov_d);
    if (cov_rank > 0) {
      std::vector<double> W_cov_d;
      mul_A_Z_double(Q_cov_d, cov_rank, W_cov_d);

      // Compute exact double-precision row squared norms ||a_h||_2^2 and residual RSS
      // Always detect near-zero residuals (rss < 1e-10 * orig_norm2) to prevent cancellation amplification!
      std::vector<double> Gv(static_cast<size_t>(R_rank) * R_rank, 0.0);
      if (implicit_v1) {
        Gv[0] = static_cast<double>(N);
      } else {
        std::vector<std::vector<double>> Gv_loc(T, std::vector<double>(static_cast<size_t>(R_rank) * R_rank, 0.0));
#ifdef _OPENMP
        #pragma omp parallel num_threads(T)
#endif
        {
          int tid = current_thread_id();
          double* gl = Gv_loc[tid].data();
#ifdef _OPENMP
          #pragma omp for schedule(static)
#endif
          for (int64_t j = 0; j < N; ++j) {
            const float* vc = &V_cell[static_cast<size_t>(j) * R_rank];
            for (int a = 0; a < R_rank; ++a) {
              double va = static_cast<double>(vc[a]);
              for (int b = a; b < R_rank; ++b) {
                gl[static_cast<size_t>(a) * R_rank + b] += va * static_cast<double>(vc[b]);
              }
            }
          }
        }
        for (int a = 0; a < R_rank; ++a) {
          for (int b = a; b < R_rank; ++b) {
            double s = 0.0;
            for (int t = 0; t < T; ++t) s += Gv_loc[t][static_cast<size_t>(a) * R_rank + b];
            Gv[static_cast<size_t>(a) * R_rank + b] = s;
            Gv[static_cast<size_t>(b) * R_rank + a] = s;
          }
        }
      }

      std::vector<std::vector<double>> sp_sq_loc(T, std::vector<double>(H, 0.0));
#ifdef _OPENMP
      #pragma omp parallel num_threads(T)
#endif
      {
        int tid = current_thread_id();
        double* sl = sp_sq_loc[tid].data();
#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 1024)
#endif
        for (int64_t j = 0; j < N; ++j) {
          int64_t ps = sub_p[j], pe = sub_p[j + 1];
          const float* vc = implicit_v1 ? nullptr : &V_cell[static_cast<size_t>(j) * R_rank];
          for (int64_t pos = ps; pos < pe; ++pos) {
            int h = static_cast<int>(sub_i[pos]);
            double d = static_cast<double>(sub_delta[pos]);
            double uv = 0.0;
            if (implicit_v1) {
              uv = static_cast<double>(U_base[h]);
            } else {
              const float* uh = &U_base[static_cast<size_t>(h) * R_rank];
              for (int r = 0; r < R_rank; ++r) uv += static_cast<double>(uh[r]) * static_cast<double>(vc[r]);
            }
            sl[h] += d * (2.0 * uv + d);
          }
        }
      }

      std::vector<double> row_scale(H, 1.0);
      bool need_delta_scale = scale_after_regress;
      double invNm1 = (N > 1) ? (1.0 / static_cast<double>(N - 1)) : 0.0;
      for (int h = 0; h < H; ++h) {
        double base_sq = 0.0;
        const float* uh = &U_base[static_cast<size_t>(h) * R_rank];
        for (int a = 0; a < R_rank; ++a)
          for (int b = 0; b < R_rank; ++b)
            base_sq += static_cast<double>(uh[a]) * Gv[static_cast<size_t>(a) * R_rank + b] * static_cast<double>(uh[b]);
        double sp_sq = 0.0;
        for (int t = 0; t < T; ++t) sp_sq += sp_sq_loc[t][h];
        double orig_norm2 = base_sq + sp_sq;
        double w_sq = 0.0;
        const double* wh = &W_cov_d[static_cast<size_t>(h) * cov_rank];
        for (int r = 0; r < cov_rank; ++r) w_sq += wh[r] * wh[r];
        double rss = orig_norm2 - w_sq;
        // Relative near-zero residual guard (P1-17)
        if (orig_norm2 <= 1e-24 || rss <= 1e-10 * orig_norm2) {
          row_scale[h] = 0.0;
          need_delta_scale = true;
        } else if (scale_after_regress) {
          double sd_post = std::sqrt(rss * invNm1);
          row_scale[h] = (sd_post > 1e-8) ? (1.0 / sd_post) : 0.0;
        } else {
          row_scale[h] = 1.0;
        }
      }

      // Augment low-rank factor: [U_base, -W_cov] and [V_cell, Q_cov], apply row_scale
      int R_new = R_rank + cov_rank;
      std::vector<float> U_new(static_cast<size_t>(H) * R_new);
      for (int h = 0; h < H; ++h) {
        double rs = row_scale[h];
        float* un = &U_new[static_cast<size_t>(h) * R_new];
        const float* uo = &U_base[static_cast<size_t>(h) * R_rank];
        const double* wo = &W_cov_d[static_cast<size_t>(h) * cov_rank];
        for (int r = 0; r < R_rank; ++r) un[r] = static_cast<float>(rs * static_cast<double>(uo[r]));
        for (int r = 0; r < cov_rank; ++r) un[R_rank + r] = static_cast<float>(-rs * wo[r]);
      }
      std::vector<float> V_new(static_cast<size_t>(N) * R_new);
#ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(T)
#endif
      for (int64_t j = 0; j < N; ++j) {
        float* vn = &V_new[static_cast<size_t>(j) * R_new];
        if (implicit_v1) {
          vn[0] = 1.0f;
        } else {
          const float* vo = &V_cell[static_cast<size_t>(j) * R_rank];
          for (int r = 0; r < R_rank; ++r) vn[r] = vo[r];
        }
        const double* qo = &Q_cov_d[static_cast<size_t>(j) * cov_rank];
        for (int r = 0; r < cov_rank; ++r) vn[R_rank + r] = static_cast<float>(qo[r]);
      }
      if (need_delta_scale) {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(T)
#endif
        for (int64_t pos = 0; pos < total_sub_nnz; ++pos) {
          sub_delta[pos] = static_cast<float>(static_cast<double>(sub_delta[pos]) * row_scale[static_cast<int>(sub_i[pos])]);
        }
      }
      U_base = std::move(U_new);
      V_cell = std::move(V_new);
      R_rank = R_new;
      implicit_v1 = false;
    }
  }

  // Step 3: Randomized SVD with strict effective-rank subspace cap (L <= min(H, max(1, N - r_eff), npcs + max(oversample, 20)))
  int64_t eff_rank = std::max<int64_t>(1, N - static_cast<int64_t>(cov_rank));
  int64_t L_64 = std::min<int64_t>(static_cast<int64_t>(H), eff_rank);
  L_64 = std::min<int64_t>(L_64, static_cast<int64_t>(npcs) + static_cast<int64_t>(std::max(oversample, 20)));
  int L = std::max<int>(1, static_cast<int>(L_64));

  std::vector<float> Z(static_cast<size_t>(N) * L);
  std::vector<float> Q(static_cast<size_t>(H) * L, 0.0f);

  // Reusable per-thread workspaces for mul_A_Z across power iterations
  std::vector<std::vector<double>> VtZ_loc(T, std::vector<double>(static_cast<size_t>(R_rank) * L, 0.0));
  std::vector<std::vector<float>>  Yloc(T, std::vector<float>(static_cast<size_t>(H) * L, 0.0f));
  std::vector<double> VtZ(static_cast<size_t>(R_rank) * L, 0.0);

  auto mul_A_Z = [&](const std::vector<float>& Zin, std::vector<float>& Yout) {
    for (int t = 0; t < T; ++t) {
      std::fill(VtZ_loc[t].begin(), VtZ_loc[t].end(), 0.0);
      std::fill(Yloc[t].begin(), Yloc[t].end(), 0.0f);
    }
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      int tid = current_thread_id();
      double* vtz = VtZ_loc[tid].data();
      float*  yl  = Yloc[tid].data();

#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 1024)
#endif
      for (int64_t j = 0; j < N; ++j) {
        const float* zr = &Zin[static_cast<size_t>(j) * L];
        if (implicit_v1) {
#ifdef _OPENMP
          #pragma omp simd
#endif
          for (int c = 0; c < L; ++c) vtz[c] += static_cast<double>(zr[c]);
        } else {
          const float* vc = &V_cell[static_cast<size_t>(j) * R_rank];
          for (int r = 0; r < R_rank; ++r) {
            double vr = static_cast<double>(vc[r]);
            double* vr_row = vtz + static_cast<size_t>(r) * L;
#ifdef _OPENMP
            #pragma omp simd
#endif
            for (int c = 0; c < L; ++c) vr_row[c] += vr * static_cast<double>(zr[c]);
          }
        }
        int64_t ps = sub_p[j], pe = sub_p[j + 1];
        for (int64_t pos = ps; pos < pe; ++pos) {
          int h = static_cast<int>(sub_i[pos]);
          float d = sub_delta[pos];
          float* yh = yl + static_cast<size_t>(h) * L;
#ifdef _OPENMP
          #pragma omp simd
#endif
          for (int c = 0; c < L; ++c) yh[c] += d * zr[c];
        }
      }
    }

    std::fill(VtZ.begin(), VtZ.end(), 0.0);
    for (int t = 0; t < T; ++t)
      for (size_t i = 0; i < VtZ.size(); ++i) VtZ[i] += VtZ_loc[t][i];

    Yout.assign(static_cast<size_t>(H) * L, 0.0f);
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(T)
#endif
    for (int h = 0; h < H; ++h) {
      float* yo = &Yout[static_cast<size_t>(h) * L];
      for (int c = 0; c < L; ++c) {
        double base = 0.0;
        for (int r = 0; r < R_rank; ++r)
          base += static_cast<double>(U_base[static_cast<size_t>(h) * R_rank + r]) *
                  VtZ[static_cast<size_t>(r) * L + c];
        double sp = 0.0;
        for (int t = 0; t < T; ++t) sp += static_cast<double>(Yloc[t][static_cast<size_t>(h) * L + c]);
        yo[c] = static_cast<float>(base + sp);
      }
    }
  };

  const int64_t RBLK = 4096;
  int64_t n_rblk = (N + RBLK - 1) / RBLK;
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int64_t bi = 0; bi < n_rblk; ++bi) {
    std::mt19937_64 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(bi) * 0x9e3779b97f4a7c15ULL);
    std::normal_distribution<float> nd(0.0f, 1.0f);
    int64_t j0 = bi * RBLK;
    int64_t j1 = std::min(N, j0 + RBLK);
    for (int64_t j = j0; j < j1; ++j) {
      float* zr = &Z[static_cast<size_t>(j) * L];
      for (int c = 0; c < L; ++c) zr[c] = nd(rng);
    }
  }

  // Helper 2: Zout (N x L) = A^T * Q = V_cell * (U_base^T * Q) + Delta_sparse^T * Q
  std::vector<float> UtQ(static_cast<size_t>(R_rank) * L, 0.0f);
  auto mul_At_Q = [&](const std::vector<float>& Qin, std::vector<float>& Zout) {
    for (int r = 0; r < R_rank; ++r) {
      for (int c = 0; c < L; ++c) {
        double acc = 0.0;
        for (int h = 0; h < H; ++h)
          acc += static_cast<double>(U_base[static_cast<size_t>(h) * R_rank + r]) *
                 static_cast<double>(Qin[static_cast<size_t>(h) * L + c]);
        UtQ[static_cast<size_t>(r) * L + c] = static_cast<float>(acc);
      }
    }

#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 1024) num_threads(T)
#endif
    for (int64_t j = 0; j < N; ++j) {
      float* zr = &Zout[static_cast<size_t>(j) * L];
      if (implicit_v1) {
        std::memcpy(zr, UtQ.data(), static_cast<size_t>(L) * sizeof(float));
      } else {
        const float* vc = &V_cell[static_cast<size_t>(j) * R_rank];
#ifdef _OPENMP
        #pragma omp simd
#endif
        for (int c = 0; c < L; ++c) zr[c] = vc[0] * UtQ[c];
        for (int r = 1; r < R_rank; ++r) {
          float vr = vc[r];
          const float* utq_r = &UtQ[static_cast<size_t>(r) * L];
#ifdef _OPENMP
          #pragma omp simd
#endif
          for (int c = 0; c < L; ++c) zr[c] += vr * utq_r[c];
        }
      }
      int64_t ps = sub_p[j], pe = sub_p[j + 1];
      for (int64_t pos = ps; pos < pe; ++pos) {
        int h = static_cast<int>(sub_i[pos]);
        float d = sub_delta[pos];
        const float* qh = &Qin[static_cast<size_t>(h) * L];
#ifdef _OPENMP
        #pragma omp simd
#endif
        for (int c = 0; c < L; ++c) zr[c] += d * qh[c];
      }
    }
  };

  mul_A_Z(Z, Q);
  cholqr2_rows_inplace(Q, static_cast<int64_t>(H), L, T, nullptr);
  prog.set(2, "SVD init");

  for (int it = 0; it < q_iter; ++it) {
    mul_At_Q(Q, Z);
    cholqr2_rows_inplace(Z, N, L, T, nullptr);
    mul_A_Z(Z, Q);
    cholqr2_rows_inplace(Q, static_cast<int64_t>(H), L, T, nullptr);
    char det[48];
    std::snprintf(det, sizeof(det), "power iter %d/%d", it + 1, q_iter);
    prog.set(2 + it + 1, det);
  }

  mul_At_Q(Q, Z);
  std::vector<double> Rz_vec;
  cholqr2_rows_inplace(Z, N, L, T, &Rz_vec);

  arma::mat Rz_d(L, L);
  for (int i = 0; i < L; ++i)
    for (int j = 0; j < L; ++j)
      Rz_d(i, j) = Rz_vec[static_cast<size_t>(i) * L + j];

  arma::mat Ur, Vr;
  arma::vec sval_all;
  bool ok_svd = arma::svd(Ur, sval_all, Vr, Rz_d);
  if (!ok_svd || sval_all.n_elem == 0) {
    stop("SVD failed on projected subspace matrix");
  }

  int k_valid = std::min<int>(npcs, static_cast<int>(sval_all.n_elem));
  arma::vec sval = sval_all.head(k_valid);
  arma::mat V_top = Vr.cols(0, k_valid - 1);
  arma::mat U_top = Ur.cols(0, k_valid - 1);

  NumericMatrix loadings(H, npcs);
  NumericMatrix embeddings(N, npcs);
  NumericVector leverage(N);
  double* ldg_ptr = loadings.begin();
  double* emb_ptr = embeddings.begin();
  double* lev_ptr = leverage.begin();

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int c = 0; c < k_valid; ++c) {
    const double* vc = V_top.colptr(c);
    double* lcol = ldg_ptr + static_cast<size_t>(c) * H;
    for (int h = 0; h < H; ++h) {
      const float* qh = &Q[static_cast<size_t>(h) * L];
      double acc = 0.0;
#ifdef _OPENMP
      #pragma omp simd reduction(+:acc)
#endif
      for (int k = 0; k < L; ++k) acc += static_cast<double>(qh[k]) * vc[k];
      lcol[h] = acc;
    }
  }

  // Row-major U_T (k_valid x L): fused embedding & leverage dot product (e = v * sigma)
  std::vector<double> U_T(static_cast<size_t>(k_valid) * L);
  std::vector<double> sval_v(k_valid);
  for (int c = 0; c < k_valid; ++c) {
    sval_v[c] = sval[c];
    for (int k = 0; k < L; ++k) {
      U_T[static_cast<size_t>(c) * L + k] = U_top(k, c);
    }
  }

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int64_t j = 0; j < N; ++j) {
    const float* zj = &Z[static_cast<size_t>(j) * L];
    double lev = 0.0;
    for (int c = 0; c < k_valid; ++c) {
      const double* uc = &U_T[static_cast<size_t>(c) * L];
      double acc_v = 0.0;
#ifdef _OPENMP
      #pragma omp simd reduction(+:acc_v)
#endif
      for (int k = 0; k < L; ++k) {
        acc_v += static_cast<double>(zj[k]) * uc[k];
      }
      emb_ptr[static_cast<size_t>(c) * N + j] = acc_v * sval_v[c];
      lev += acc_v * acc_v; // Exact statistical leverage score ||V_j||_2^2
    }
    lev_ptr[j] = lev;
  }

  // Deterministic sign convention (largest abs loading positive per PC)
  for (int c = 0; c < k_valid; ++c) {
    double* lcol = ldg_ptr + static_cast<size_t>(c) * H;
    int best_h = 0;
    double best_v = std::abs(lcol[0]);
    for (int h = 1; h < H; ++h) {
      double av = std::abs(lcol[h]);
      if (av > best_v) { best_v = av; best_h = h; }
    }
    if (lcol[best_h] < 0.0) {
      for (int h = 0; h < H; ++h) lcol[h] = -lcol[h];
      double* ecol = emb_ptr + static_cast<size_t>(c) * N;
#ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(T)
#endif
      for (int64_t j = 0; j < N; ++j) ecol[j] = -ecol[j];
    }
  }

  NumericVector stdev(npcs);
  double inv_sq = (N > 1) ? (1.0 / std::sqrt(static_cast<double>(N - 1))) : 1.0;
  for (int c = 0; c < k_valid; ++c) stdev[c] = sval_v[c] * inv_sq;

  {
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%lld cells x %d HVGs -> %d PCs",
                  static_cast<long long>(N), H, npcs);
    prog.finish(sum_buf);
  }

  return List::create(
    _["embeddings"]     = embeddings,
    _["loadings"]       = loadings,
    _["sdev"]           = stdev,
    _["leverage_score"] = leverage,
    _["sub_nnz"]        = static_cast<double>(total_sub_nnz),
    _["base_rank"]      = R_rank,
    _["cov_rank"]       = cov_rank
  );
}

} // anonymous namespace

// [[Rcpp::export]]
List fast_zero_dense_pca_cpp(const List& counts_list,
                             const IntegerVector& hvg_idx1,
                             const NumericVector& cell_umi,
                             int mode,
                             const NumericVector& param1,
                             const NumericVector& param2,
                             const NumericVector& res_mean,
                             Rcpp::Nullable<NumericMatrix> cov_mat = R_NilValue,
                             bool scale_after_regress = true,
                             double scale_factor = 10000.0,
                             double clip_val = 10.0,
                             int npcs = 50,
                             int oversample = 20,
                             int q_iter = 3,
                             int n_threads = 24,
                             int seed = 42,
                             bool show_progress = false) {
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  NumericMatrix cov_mat_use = cov_mat.isNotNull() ? NumericMatrix(cov_mat.get()) : NumericMatrix(0, 0);
  int H = hvg_idx1.size();
  if (H < 1 || npcs < 1) stop("HVG count and npcs must be >= 1");
  if (N < 2) stop("At least 2 cells are required for PCA");
  if (H < npcs) stop("HVG count < npcs");
  if (static_cast<int64_t>(cell_umi.size()) != N) stop("cell_umi length mismatch");
  if (param1.size() != H || param2.size() != H) stop("param1/param2 length mismatch");
  if (mode != 0 && res_mean.size() != H) stop("res_mean length mismatch");
  if (cov_mat_use.ncol() > 0 && static_cast<int64_t>(cov_mat_use.nrow()) != N) {
    stop("cov_mat row count must equal total cell count N");
  }
  if (!std::isfinite(scale_factor) || scale_factor <= 0.0) {
    stop("scale_factor must be finite and positive");
  }
  if (!std::isfinite(clip_val) || clip_val <= 0.0) {
    stop("clip_val must be finite and positive");
  }
  if (q_iter < 0) q_iter = 0;
  if (oversample < 0) oversample = 0;

  // P0-17 fix: dispatch uint16_t when H <= 65536 (bandwidth-optimal) and uint32_t when H > 65536
  if (H <= 65536) {
    return fast_zero_dense_pca_impl<uint16_t>(
      views, G, N, hvg_idx1, cell_umi, mode, param1, param2, res_mean, cov_mat_use,
      scale_after_regress, scale_factor, clip_val, npcs, oversample, q_iter,
      n_threads, seed, show_progress
    );
  }
  return fast_zero_dense_pca_impl<uint32_t>(
    views, G, N, hvg_idx1, cell_umi, mode, param1, param2, res_mean, cov_mat_use,
    scale_after_regress, scale_factor, clip_val, npcs, oversample, q_iter,
    n_threads, seed, show_progress
  );
}
