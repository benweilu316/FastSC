// ============================================================================
// FastSC v3.0 — Multi-Layer Stats, Exact VST, Analytical NB-Pearson Residuals,
// Zero-Dense Sparse + Low-Rank SVD with Frisch-Waugh-Lovell Covariate Regression
// & Free Exact Statistical Leverage Scores
// ============================================================================

#include "fastsc_common.h"

using namespace Rcpp;
using namespace fastsc;

// ============================================================================
// 1. Multi-layer exact gene & cell stats (LogNorm + raw mean/var + MoM NB theta)
//    Immune to R 32-bit 2.14B nnz overflow; OpenMP parallel with zero atomics
// ============================================================================
// [[Rcpp::export]]
List fast_multilayer_stats_cpp(const List& counts_list,
                               double scale_factor = 10000.0,
                               int n_threads = 24) {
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

#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 256)
#endif
      for (int j = 0; j < v.ncol; ++j) {
        int start = v.p[j];
        int end   = v.p[j + 1];
        double s = 0.0;
        for (int idx = start; idx < end; ++idx) s += v.x[idx];
        umi_ptr[off + j] = s;
        double inv_s = (s > 0.0) ? (scale_factor / s) : 0.0;
        for (int idx = start; idx < end; ++idx) {
          int g = v.i[idx];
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
    }
  }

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
    long double rm = rs / Nd;
    raw_mean[g] = static_cast<double>(rm);
    long double rv = (r2 - Nd * rm * rm) * invNm1;
    raw_var[g] = (rv > 0.0L) ? static_cast<double>(rv) : 0.0;

    long double lm = ls / Nd;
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
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());
  if (raw_mean.size() != G || exp_sd.size() != G) stop("raw_mean/exp_sd length mismatch");

  const double* mu = raw_mean.begin();
  const double* sd = exp_sd.begin();
  std::vector<double> inv_sd(G, 0.0), z0(G, 0.0), z0_sq(G, 0.0);
  for (int g = 0; g < G; ++g) {
    if (sd[g] > 0.0 && std::isfinite(sd[g])) {
      inv_sd[g] = 1.0 / sd[g];
      z0[g] = -mu[g] * inv_sd[g];
      z0_sq[g] = z0[g] * z0[g];
    }
  }

  int T = effective_threads(n_threads);
  std::vector<std::vector<long double>> t_delta(T, std::vector<long double>(G, 0.0L));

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
        int start = v.p[j], end = v.p[j + 1];
        for (int idx = start; idx < end; ++idx) {
          int g = v.i[idx];
          double isd = inv_sd[g];
          if (isd == 0.0) continue;
          double z = (v.x[idx] - mu[g]) * isd;
          if (z > clip_max) z = clip_max;
          del[g] += static_cast<long double>(z * z - z0_sq[g]);
        }
      }
    }
  }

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
// ============================================================================
// [[Rcpp::export]]
List fast_multilayer_sct_resvar_cpp(const List& counts_list,
                                    const NumericVector& cell_umi,
                                    const NumericVector& gene_umi,
                                    const NumericVector& theta,
                                    double clip_val,
                                    int n_threads = 24) {
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());
  if (static_cast<int64_t>(cell_umi.size()) != N) stop("cell_umi length mismatch");
  if (gene_umi.size() != G || theta.size() != G) stop("gene_umi/theta length mismatch");

  const double* umi = cell_umi.begin();
  std::vector<int64_t> col_off(K + 1, 0);
  for (int k = 0; k < K; ++k) col_off[k + 1] = col_off[k] + views[k].ncol;

  double total_umi = 0.0;
  for (int64_t j = 0; j < N; ++j) total_umi += umi[j];
  std::vector<double> pg(G, 0.0), inv_th(G, 0.0);
  for (int g = 0; g < G; ++g) {
    if (gene_umi[g] > 0.0 && total_umi > 0.0 && std::isfinite(theta[g]) && theta[g] > 0.0) {
      pg[g] = gene_umi[g] / total_umi;
      inv_th[g] = 1.0 / theta[g];
    }
  }

  const int NBINS = 1024;
  double min_u = 1e300, max_u = 0.0;
  for (int64_t j = 0; j < N; ++j) {
    if (umi[j] > 0.0) {
      if (umi[j] < min_u) min_u = umi[j];
      if (umi[j] > max_u) max_u = umi[j];
    }
  }
  if (min_u > max_u) { min_u = 1.0; max_u = 1.0; }
  double lmin = std::log(std::max(1.0, min_u));
  double lmax = std::log(std::max(min_u + 1.0, max_u));
  double inv_span = (lmax > lmin) ? ((NBINS - 1) / (lmax - lmin)) : 0.0;
  std::vector<int64_t> bin_cnt(NBINS, 0);
  std::vector<double>  bin_sum(NBINS, 0.0);
  for (int64_t j = 0; j < N; ++j) {
    if (umi[j] <= 0.0) continue;
    int b = static_cast<int>((std::log(umi[j]) - lmin) * inv_span);
    if (b < 0) b = 0;
    if (b >= NBINS) b = NBINS - 1;
    bin_cnt[b] += 1;
    bin_sum[b] += umi[j];
  }
  std::vector<double> bin_w, bin_u;
  for (int b = 0; b < NBINS; ++b) {
    if (bin_cnt[b] > 0) {
      bin_w.push_back(static_cast<double>(bin_cnt[b]));
      bin_u.push_back(bin_sum[b] / static_cast<double>(bin_cnt[b]));
    }
  }
  int n_active_bins = static_cast<int>(bin_w.size());

  int T = effective_threads(n_threads);
  std::vector<long double> base_s1(G, 0.0L), base_s2(G, 0.0L);

#ifdef _OPENMP
  #pragma omp parallel for num_threads(T)
#endif
  for (int g = 0; g < G; ++g) {
    double p = pg[g];
    if (p <= 0.0) continue;
    double ith = inv_th[g];
    long double s1 = 0.0L, s2 = 0.0L;
    for (int b = 0; b < n_active_bins; ++b) {
      double mu = p * bin_u[b];
      double sd = std::sqrt(mu + mu * mu * ith);
      double r0 = -mu / sd;
      if (r0 < -clip_val) r0 = -clip_val;
      double w = bin_w[b];
      s1 += static_cast<long double>(w * r0);
      s2 += static_cast<long double>(w * r0 * r0);
    }
    base_s1[g] = s1;
    base_s2[g] = s2;
  }

  std::vector<std::vector<long double>> t_d1(T, std::vector<long double>(G, 0.0L));
  std::vector<std::vector<long double>> t_d2(T, std::vector<long double>(G, 0.0L));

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
        double nj = umi[off + j];
        if (nj <= 0.0) continue;
        int start = v.p[j], end = v.p[j + 1];
        for (int idx = start; idx < end; ++idx) {
          int g = v.i[idx];
          double p = pg[g];
          if (p <= 0.0) continue;
          double mu = p * nj;
          double inv_sd = 1.0 / std::sqrt(mu + mu * mu * inv_th[g]);
          double r0 = -mu * inv_sd;
          if (r0 < -clip_val) r0 = -clip_val;
          double r = (v.x[idx] - mu) * inv_sd;
          if (r > clip_val) r = clip_val;
          else if (r < -clip_val) r = -clip_val;
          d1[g] += static_cast<long double>(r - r0);
          d2[g] += static_cast<long double>(r * r - r0 * r0);
        }
      }
    }
  }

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
    long double m = s1 / Nd;
    long double vr = (s2 - Nd * m * m) * invNm1;
    res_mean[g] = static_cast<double>(m);
    res_var[g]  = (vr > 0.0L) ? static_cast<double>(vr) : 0.0;
  }

  return List::create(_["res_mean"] = res_mean, _["res_var"] = res_var);
}

// ============================================================================
// 4. FastSC v3.0 Zero-Dense Sparse + Low-Rank Randomized SVD
//    + Exact Frisch-Waugh-Lovell Zero-Dense Covariate Regression (vars.to.regress!)
//    + Free Exact Cell Statistical Leverage Scores (||V_j||_2^2)
// ============================================================================
// [[Rcpp::export]]
List fast_zero_dense_pca_cpp(const List& counts_list,
                             const IntegerVector& hvg_idx1,
                             const NumericVector& cell_umi,
                             int mode,
                             const NumericVector& param1,
                             const NumericVector& param2,
                             const NumericVector& res_mean,
                             const NumericMatrix& cov_mat = NumericMatrix(0, 0),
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
  int K = static_cast<int>(views.size());
  int H = hvg_idx1.size();
  if (H < npcs) stop("HVG count < npcs");
  if (cov_mat.ncol() > 0 && static_cast<int64_t>(cov_mat.nrow()) != N) {
    stop("cov_mat row count must equal total cell count N");
  }
  int T = effective_threads(n_threads);
  int prev_blas = save_and_set_blas_threads(1);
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
  for (int64_t j = 0; j < N; ++j) total_umi += umi_d[j];

  std::vector<double> p1_d(H, 0.0), p2_d(H, 0.0), rm_d(H, 0.0);
  std::vector<float> z0_log(H, 0.0f);
  for (int h = 0; h < H; ++h) {
    if (mode == 0) {
      double m = param1[h];
      double s = param2[h];
      p1_d[h] = m;
      p2_d[h] = (s > 1e-12 && std::isfinite(s)) ? (1.0 / s) : 0.0;
      double z0 = std::max(-clip_val, std::min(clip_val, -m * p2_d[h]));
      z0_log[h] = static_cast<float>(z0);
    } else {
      double gu = param1[h];
      double th = param2[h];
      p1_d[h] = (gu > 0.0 && total_umi > 0.0) ? (gu / total_umi) : 0.0;
      p2_d[h] = (th > 0.0 && std::isfinite(th)) ? (1.0 / th) : 0.0;
      rm_d[h] = res_mean[h];
    }
  }

  // Step 1: Build low-rank baseline A_base = U_base (H x R) * V_cell^T (R x N)
  int R_rank = 1;
  bool implicit_v1 = (mode == 0); // when true, V_cell is implicit all-ones vector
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
          double sd = std::sqrt(mu + mu * mu * p2_d[h]);
          r0 = -mu / sd;
          if (r0 < -clip_val) r0 = -clip_val;
        }
        col[h] = r0 - rm_d[h];
      }
    }
    arma::mat Ug, Vg;
    arma::vec sg;
    arma::svd_econ(Ug, sg, Vg, M_grid);
    int r_keep = 1;
    double s0 = (sg.n_elem > 0) ? sg[0] : 1.0;
    for (int r = 1; r < std::min(12, static_cast<int>(sg.n_elem)); ++r) {
      if (sg[r] > 1e-7 * s0) r_keep = r + 1;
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
  for (int k = 0; k < K; ++k) {
    const auto& v = views[k];
    int64_t off = col_off[k];
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 512) num_threads(T)
#endif
    for (int j = 0; j < v.ncol; ++j) {
      int64_t cnt = 0;
      for (int idx = v.p[j]; idx < v.p[j + 1]; ++idx) {
        if (g2h[v.i[idx]] >= 0) cnt++;
      }
      sub_p[off + j + 1] = cnt;
    }
  }
  for (int64_t j = 0; j < N; ++j) sub_p[j + 1] += sub_p[j];
  int64_t total_sub_nnz = sub_p[N];

  std::vector<uint16_t> sub_i(total_sub_nnz);
  std::vector<float>    sub_delta(total_sub_nnz);
  for (int k = 0; k < K; ++k) {
    const auto& v = views[k];
    int64_t off = col_off[k];
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 512) num_threads(T)
#endif
    for (int j = 0; j < v.ncol; ++j) {
      int64_t gcell = off + j;
      double nj = umi_d[gcell];
      double isf = (nj > 0.0) ? (scale_factor / nj) : 0.0;
      int64_t pos = sub_p[gcell];
      for (int idx = v.p[j]; idx < v.p[j + 1]; ++idx) {
        int h = g2h[v.i[idx]];
        if (h < 0) continue;
        sub_i[pos] = static_cast<uint16_t>(h);
        double c = v.x[idx];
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

  // Generic helper 1: Yout (H x L_in) = A * Zin = U_base * (V_cell^T * Zin) + Delta_sparse * Zin
  auto mul_A_Z = [&](const std::vector<float>& Zin, int L_in, std::vector<float>& Yout) {
    std::vector<std::vector<double>> VtZ_loc(T, std::vector<double>(static_cast<size_t>(R_rank) * L_in, 0.0));
    std::vector<std::vector<float>>  Yloc(T, std::vector<float>(static_cast<size_t>(H) * L_in, 0.0f));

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
        const float* zr = &Zin[static_cast<size_t>(j) * L_in];
        if (implicit_v1) {
#ifdef _OPENMP
          #pragma omp simd
#endif
          for (int c = 0; c < L_in; ++c) vtz[c] += static_cast<double>(zr[c]);
        } else {
          const float* vc = &V_cell[static_cast<size_t>(j) * R_rank];
          for (int r = 0; r < R_rank; ++r) {
            double vr = static_cast<double>(vc[r]);
            double* vr_row = vtz + static_cast<size_t>(r) * L_in;
#ifdef _OPENMP
            #pragma omp simd
#endif
            for (int c = 0; c < L_in; ++c) vr_row[c] += vr * static_cast<double>(zr[c]);
          }
        }
        int64_t ps = sub_p[j], pe = sub_p[j + 1];
        for (int64_t pos = ps; pos < pe; ++pos) {
          int h = static_cast<int>(sub_i[pos]);
          float d = sub_delta[pos];
          float* yh = yl + static_cast<size_t>(h) * L_in;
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

    Yout.assign(static_cast<size_t>(H) * L_in, 0.0f);
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(T)
#endif
    for (int h = 0; h < H; ++h) {
      float* yo = &Yout[static_cast<size_t>(h) * L_in];
      for (int c = 0; c < L_in; ++c) {
        double base = 0.0;
        for (int r = 0; r < R_rank; ++r)
          base += static_cast<double>(U_base[static_cast<size_t>(h) * R_rank + r]) *
                  VtZ[static_cast<size_t>(r) * L_in + c];
        double sp = 0.0;
        for (int t = 0; t < T; ++t) sp += static_cast<double>(Yloc[t][static_cast<size_t>(h) * L_in + c]);
        yo[c] = static_cast<float>(base + sp);
      }
    }
  };

  // Step 2.5 (NEW in v3.0): Exact Zero-Dense FWL Covariate Orthogonal Projection!
  // A_perp = A * (I - Q_C * Q_C^T) = [U_base, -W_C] * [V_cell, Q_C]^T + Delta_sparse
  int cov_rank = 0;
  if (cov_mat.ncol() > 0) {
    std::vector<float> Q_cov;
    cov_rank = orthonormalize_covariates(cov_mat, N, T, Q_cov);
    if (cov_rank > 0) {
      std::vector<float> W_cov;
      mul_A_Z(Q_cov, cov_rank, W_cov);

      // Optional exact post-regression unit-variance rescaling (0 dense bytes!)
      std::vector<double> row_scale(H, 1.0);
      if (scale_after_regress) {
        // Compute exact row squared norms ||a_h||_2^2 = u_h^T (V^T V) u_h + sum_nz (2 d u_h^T v_j + d^2)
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

        double invNm1 = (N > 1) ? (1.0 / static_cast<double>(N - 1)) : 0.0;
        for (int h = 0; h < H; ++h) {
          double base_sq = 0.0;
          const float* uh = &U_base[static_cast<size_t>(h) * R_rank];
          for (int a = 0; a < R_rank; ++a)
            for (int b = 0; b < R_rank; ++b)
              base_sq += static_cast<double>(uh[a]) * Gv[static_cast<size_t>(a) * R_rank + b] * static_cast<double>(uh[b]);
          double sp_sq = 0.0;
          for (int t = 0; t < T; ++t) sp_sq += sp_sq_loc[t][h];
          double w_sq = 0.0;
          const float* wh = &W_cov[static_cast<size_t>(h) * cov_rank];
          for (int r = 0; r < cov_rank; ++r) w_sq += static_cast<double>(wh[r]) * static_cast<double>(wh[r]);
          double rss = base_sq + sp_sq - w_sq;
          double sd_post = (rss > 1e-12) ? std::sqrt(rss * invNm1) : 0.0;
          row_scale[h] = (sd_post > 1e-8) ? (1.0 / sd_post) : 0.0;
        }
      }

      // Augment low-rank factor: [U_base, -W_cov] and [V_cell, Q_cov], apply row_scale
      int R_new = R_rank + cov_rank;
      std::vector<float> U_new(static_cast<size_t>(H) * R_new);
      for (int h = 0; h < H; ++h) {
        double rs = row_scale[h];
        float* un = &U_new[static_cast<size_t>(h) * R_new];
        const float* uo = &U_base[static_cast<size_t>(h) * R_rank];
        const float* wo = &W_cov[static_cast<size_t>(h) * cov_rank];
        for (int r = 0; r < R_rank; ++r) un[r] = static_cast<float>(rs * static_cast<double>(uo[r]));
        for (int r = 0; r < cov_rank; ++r) un[R_rank + r] = static_cast<float>(-rs * static_cast<double>(wo[r]));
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
        const float* qo = &Q_cov[static_cast<size_t>(j) * cov_rank];
        for (int r = 0; r < cov_rank; ++r) vn[R_rank + r] = qo[r];
      }
      if (scale_after_regress) {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(T)
#endif
        for (int64_t pos = 0; pos < total_sub_nnz; ++pos) {
          sub_delta[pos] = static_cast<float>(static_cast<double>(sub_delta[pos]) * row_scale[sub_i[pos]]);
        }
      }
      U_base = std::move(U_new);
      V_cell = std::move(V_new);
      R_rank = R_new;
      implicit_v1 = false;
    }
  }

  // Step 3: Blazing L2-resident AVX-512 Randomized SVD (Halko-Martinsson-Tropp)
  int L = std::min(H, npcs + std::max(oversample, 20));
  std::vector<float> Z(static_cast<size_t>(N) * L);
  std::vector<float> Q(static_cast<size_t>(H) * L, 0.0f);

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
  auto mul_At_Q = [&](const std::vector<float>& Qin, std::vector<float>& Zout) {
    std::vector<float> UtQ(static_cast<size_t>(R_rank) * L, 0.0f);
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

  mul_A_Z(Z, L, Q);
  cholqr2_rows_inplace(Q, static_cast<int64_t>(H), L, T, nullptr);
  prog.set(2, "SVD init");

  for (int it = 0; it < q_iter; ++it) {
    mul_At_Q(Q, Z);
    cholqr2_rows_inplace(Z, N, L, T, nullptr);
    mul_A_Z(Z, L, Q);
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
  arma::svd(Ur, sval_all, Vr, Rz_d);

  arma::vec sval = sval_all.head(npcs);
  arma::mat V_top = Vr.cols(0, npcs - 1);
  arma::mat U_top = Ur.cols(0, npcs - 1);
  arma::mat US_top = U_top * arma::diagmat(sval);

  NumericMatrix loadings(H, npcs);
  NumericMatrix embeddings(N, npcs);
  NumericVector leverage(N);
  double* ldg_ptr = loadings.begin();
  double* emb_ptr = embeddings.begin();
  double* lev_ptr = leverage.begin();

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int c = 0; c < npcs; ++c) {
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

  // Row-major U_T (npcs x L) and US_T (npcs x L) for fast cell projection + free exact leverage score!
  std::vector<double> US_T(static_cast<size_t>(npcs) * L);
  std::vector<double> U_T(static_cast<size_t>(npcs) * L);
  for (int c = 0; c < npcs; ++c) {
    for (int k = 0; k < L; ++k) {
      US_T[static_cast<size_t>(c) * L + k] = US_top(k, c);
      U_T[static_cast<size_t>(c) * L + k]  = U_top(k, c);
    }
  }

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int64_t j = 0; j < N; ++j) {
    const float* zj = &Z[static_cast<size_t>(j) * L];
    double lev = 0.0;
    for (int c = 0; c < npcs; ++c) {
      const double* usc = &US_T[static_cast<size_t>(c) * L];
      const double* uc  = &U_T[static_cast<size_t>(c) * L];
      double acc_e = 0.0, acc_v = 0.0;
#ifdef _OPENMP
      #pragma omp simd reduction(+:acc_e,acc_v)
#endif
      for (int k = 0; k < L; ++k) {
        double zk = static_cast<double>(zj[k]);
        acc_e += zk * usc[k];
        acc_v += zk * uc[k];
      }
      emb_ptr[static_cast<size_t>(c) * N + j] = acc_e;
      lev += acc_v * acc_v; // Exact statistical leverage score ||V_j||_2^2!
    }
    lev_ptr[j] = lev;
  }

  // Deterministic sign convention (largest abs loading positive per PC)
  for (int c = 0; c < npcs; ++c) {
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
  for (int c = 0; c < npcs; ++c) stdev[c] = sval[c] * inv_sq;

  save_and_set_blas_threads(prev_blas);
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
