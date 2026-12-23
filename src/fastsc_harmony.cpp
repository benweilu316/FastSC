// ============================================================================
// FastSC v3.3.1 — Native OpenMP + AVX-512 FastHarmony2 (Schur-Complement Solver)
// Zero OpenBLAS calls (100% immune to libopenblasp+OpenMP deadlocks!)
// Supports:
//   - Single-variable O(B) closed-form Schur-complement ridge solver (0 inversion!)
//   - Multi-variable pure-C++ Cholesky ridge solver with unified pre-solve batch pruning
//   - Automatic pruning of constant (1-level) covariates so adding constants is invariant
//   - Per-covariate or scalar ridge penalty (lambda_vec / lambda_fixed)
//   - Harmony2 dynamic per-cluster-per-batch regularization (lambda_kb = alpha * E_kb)
//   - Memory-budgeted multi-covariate solver & zero per-cell heap allocations
// ============================================================================

#include "fastsc_common.h"

using namespace Rcpp;
using namespace fastsc;

namespace {

inline void l2_normalize_rows(const std::vector<float>& src,
                              std::vector<float>& dst,
                              int64_t N, int D, int T) {
  dst.resize(static_cast<size_t>(N) * D);
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int64_t i = 0; i < N; ++i) {
    const float* s = &src[static_cast<size_t>(i) * D];
    float* d = &dst[static_cast<size_t>(i) * D];
    float ss = 0.0f;
#ifdef _OPENMP
    #pragma omp simd reduction(+:ss)
#endif
    for (int c = 0; c < D; ++c) ss += s[c] * s[c];
    float inv = (ss > 1e-24f) ? (1.0f / std::sqrt(ss)) : 0.0f;
#ifdef _OPENMP
    #pragma omp simd
#endif
    for (int c = 0; c < D; ++c) d[c] = s[c] * inv;
  }
}

// Fast parallel spherical k-means++ initialization + 5-pass full Lloyd refinement
static void spherical_kmeans_init(const std::vector<float>& Z_cos,
                                  int64_t N, int D, int K, int T, int seed,
                                  std::vector<float>& Y_out) {
  Y_out.assign(static_cast<size_t>(K) * D, 0.0f);
  std::mt19937_64 rng(static_cast<uint64_t>(seed));

  // Subsample up to 50,000 cells for fast k-means++ seeding (exact for N <= 50,000)
  int64_t S = std::min<int64_t>(N, 50000);
  std::vector<int64_t> sub_idx(S);
  if (S == N) {
    for (int64_t i = 0; i < N; ++i) sub_idx[i] = i;
  } else {
    double step = static_cast<double>(N) / static_cast<double>(S);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    for (int64_t i = 0; i < S; ++i) {
      int64_t id = static_cast<int64_t>((static_cast<double>(i) + u01(rng)) * step);
      if (id >= N) id = N - 1;
      sub_idx[i] = id;
    }
  }

  std::vector<double> min_dist(S, 4.0);
  std::uniform_int_distribution<int64_t> pick0(0, S - 1);
  int64_t c0 = sub_idx[pick0(rng)];
  std::memcpy(&Y_out[0], &Z_cos[static_cast<size_t>(c0) * D], static_cast<size_t>(D) * sizeof(float));

  std::uniform_real_distribution<double> u01(0.0, 1.0);
  for (int k = 1; k < K; ++k) {
    const float* prev_c = &Y_out[static_cast<size_t>(k - 1) * D];
    double sum_d = 0.0;
#ifdef _OPENMP
    #pragma omp parallel for reduction(+:sum_d) schedule(static) num_threads(T)
#endif
    for (int64_t si = 0; si < S; ++si) {
      const float* z = &Z_cos[static_cast<size_t>(sub_idx[si]) * D];
      float dot = 0.0f;
#ifdef _OPENMP
      #pragma omp simd reduction(+:dot)
#endif
      for (int c = 0; c < D; ++c) dot += z[c] * prev_c[c];
      double dist = std::max(0.0, 2.0 * (1.0 - static_cast<double>(dot)));
      if (dist < min_dist[si]) min_dist[si] = dist;
      sum_d += min_dist[si];
    }
    int64_t chosen = sub_idx[pick0(rng)];
    if (sum_d > 1e-18) {
      double target = u01(rng) * sum_d;
      double acc = 0.0;
      for (int64_t si = 0; si < S; ++si) {
        acc += min_dist[si];
        if (acc >= target) { chosen = sub_idx[si]; break; }
      }
    }
    std::memcpy(&Y_out[static_cast<size_t>(k) * D],
                &Z_cos[static_cast<size_t>(chosen) * D],
                static_cast<size_t>(D) * sizeof(float));
  }

  // 5 full-dataset parallel spherical Lloyd refinement passes
  std::vector<std::vector<double>> Y_loc(T, std::vector<double>(static_cast<size_t>(K) * D, 0.0));
  std::vector<std::vector<int64_t>> C_loc(T, std::vector<int64_t>(K, 0));

  for (int it = 0; it < 5; ++it) {
    for (int t = 0; t < T; ++t) {
      std::fill(Y_loc[t].begin(), Y_loc[t].end(), 0.0);
      std::fill(C_loc[t].begin(), C_loc[t].end(), 0);
    }
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      int tid = current_thread_id();
      double* yl = Y_loc[tid].data();
      int64_t* cl = C_loc[tid].data();
#ifdef _OPENMP
      #pragma omp for schedule(static)
#endif
      for (int64_t i = 0; i < N; ++i) {
        const float* z = &Z_cos[static_cast<size_t>(i) * D];
        int best_k = 0;
        float best_sim = -1e30f;
        for (int k = 0; k < K; ++k) {
          const float* yk = &Y_out[static_cast<size_t>(k) * D];
          float dot = 0.0f;
#ifdef _OPENMP
          #pragma omp simd reduction(+:dot)
#endif
          for (int c = 0; c < D; ++c) dot += z[c] * yk[c];
          if (dot > best_sim) { best_sim = dot; best_k = k; }
        }
        cl[best_k]++;
        double* dst = yl + static_cast<size_t>(best_k) * D;
        for (int c = 0; c < D; ++c) dst[c] += static_cast<double>(z[c]);
      }
    }
    std::vector<double> tmp(D, 0.0);
    for (int k = 0; k < K; ++k) {
      int64_t cnt = 0;
      for (int t = 0; t < T; ++t) cnt += C_loc[t][k];
      if (cnt == 0) {
        int64_t rand_i = static_cast<int64_t>(rng() % static_cast<uint64_t>(N));
        std::memcpy(&Y_out[static_cast<size_t>(k) * D],
                    &Z_cos[static_cast<size_t>(rand_i) * D],
                    static_cast<size_t>(D) * sizeof(float));
        continue;
      }
      double ss = 0.0;
      for (int c = 0; c < D; ++c) {
        double s = 0.0;
        for (int t = 0; t < T; ++t) s += Y_loc[t][static_cast<size_t>(k) * D + c];
        tmp[c] = s;
        ss += s * s;
      }
      double inv = (ss > 1e-24) ? (1.0 / std::sqrt(ss)) : 0.0;
      float* yk = &Y_out[static_cast<size_t>(k) * D];
      for (int c = 0; c < D; ++c) yk[c] = static_cast<float>(tmp[c] * inv);
    }
  }
}

} // anonymous namespace

// [[Rcpp::export]]
List fast_harmony_cpp(const NumericMatrix& Z_in,       // N x D (PCA embeddings)
                      const IntegerMatrix& batch_mat,  // N x M (1-based batch levels per covariate)
                      const IntegerVector& n_levels,   // length M: number of levels per covariate
                      const NumericVector& theta_vec,  // length M: diversity penalty per covariate
                      int nclust = 100,
                      double sigma = 0.1,
                      double alpha = 0.2,              // Harmony2 dynamic ridge scale: lambda_kb = alpha * E_kb
                      double lambda_fixed = -1.0,      // if > 0, use fixed ridge lambda (Harmony1 mode)
                      double lambda_min = 1e-4,        // tiny numerical floor matching Harmony2 lambda_kb = alpha * E_kb
                      double tau = 0.0,                // small-cluster protection
                      double block_size = 0.05,
                      double batch_prop_cutoff = 1e-5, // Harmony2 automatic batch pruning
                      int max_iter_harmony = 10,
                      int max_iter_cluster = 20,
                      double eps_cluster = 1e-4,
                      double eps_harmony = 1e-4,
                      int n_threads = 24,
                      int seed = 42,
                      bool show_progress = false,
                      const NumericVector& lambda_vec = NumericVector::create()) {
  int64_t N = Z_in.nrow();
  int D = Z_in.ncol();
  int M_in = batch_mat.ncol();
  if (N < 2 || D < 1) stop("Z_in must have >= 2 cells and >= 1 dimension");
  if (batch_mat.nrow() != N) stop("batch_mat row count mismatch");
  if (n_levels.size() != M_in || theta_vec.size() != M_in) stop("n_levels/theta_vec length mismatch");
  if (!std::isfinite(sigma) || sigma <= 0.0) stop("sigma must be finite and > 0");
  if (!std::isfinite(alpha) || alpha < 0.0) stop("alpha must be finite and >= 0");
  if (!std::isfinite(lambda_min) || lambda_min <= 0.0) stop("lambda_min must be finite and > 0");
  if (!std::isfinite(tau) || tau < 0.0) stop("tau must be finite and >= 0");
  if (!std::isfinite(block_size) || block_size <= 0.0 || block_size > 1.0) {
    stop("block_size must be finite and in (0, 1]");
  }
  if (!std::isfinite(batch_prop_cutoff) || batch_prop_cutoff < 0.0 || batch_prop_cutoff >= 1.0) {
    stop("batch_prop_cutoff must be finite and in [0, 1)");
  }
  if (max_iter_harmony < 0 || max_iter_cluster < 1) stop("Invalid iteration counts");
  if (!std::isfinite(eps_cluster) || !std::isfinite(eps_harmony)) stop("eps_cluster/eps_harmony must be finite");
  if (lambda_vec.size() > 0 && lambda_vec.size() != 1 && lambda_vec.size() != M_in) {
    stop("lambda_vec must be empty, length 1, or length ncol(batch_mat)");
  }

  int K = std::max(2, std::min<int>(nclust, static_cast<int>(N - 1)));
  int T = effective_threads(n_threads);
  BlasThreadGuard blas_guard(1);

  // Validate all input batch columns and drop constant (1-level) uninformative covariates
  // (P0-20: guarantees adding constant covariates leaves Harmony results strictly invariant!)
  std::vector<int> eff_cols;
  eff_cols.reserve(M_in);
  for (int m = 0; m < M_in; ++m) {
    int Bm = n_levels[m];
    if (Bm < 1) stop("Each batch variable must have >= 1 level");
    if (!std::isfinite(theta_vec[m]) || theta_vec[m] < 0.0) {
      stop("theta_vec must be finite and >= 0");
    }
    const int* bm = batch_mat.begin() + static_cast<size_t>(m) * N;
    int first_b = -1;
    bool has_multi = false;
    for (int64_t i = 0; i < N; ++i) {
      int raw = bm[i];
      if (raw == NA_INTEGER || raw < 1 || raw > Bm) {
        stop("batch_mat index out of range or NA");
      }
      if (first_b < 0) first_b = raw;
      else if (raw != first_b) has_multi = true;
    }
    if (Bm > 1 && has_multi) {
      eff_cols.push_back(m);
    }
  }

  // Validate Z_in finiteness
  const double* zin_ptr = Z_in.begin();
  std::atomic<int> bad_z(0);
  int D_pad = ((D + 15) / 16) * 16;
  std::vector<float> Z_orig(static_cast<size_t>(N) * D_pad, 0.0f);
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int64_t i = 0; i < N; ++i) {
    if (bad_z.load(std::memory_order_relaxed) != 0) continue;
    float* zr = &Z_orig[static_cast<size_t>(i) * D_pad];
    for (int c = 0; c < D; ++c) {
      double v = zin_ptr[static_cast<size_t>(c) * N + i];
      if (!std::isfinite(v)) {
        bad_z.store(1, std::memory_order_relaxed);
        break;
      }
      zr[c] = static_cast<float>(v);
    }
  }
  if (bad_z.load(std::memory_order_relaxed) != 0) {
    stop("Z_in contains non-finite (NA/NaN/Inf) values");
  }

  // If all covariates are constant or max_iter_harmony == 0, return unmodified embedding
  if (eff_cols.empty() || max_iter_harmony == 0) {
    NumericMatrix Z_copy = Rcpp::clone(Z_in);
    return List::create(
      _["embeddings"]  = Z_copy,
      _["n_iter"]      = 0,
      _["obj_history"] = NumericVector(0),
      _["nclust"]      = K
    );
  }

  int M = static_cast<int>(eff_cols.size());
  std::vector<int> B_var(M), B_off(M + 1, 0);
  std::vector<double> eff_theta(M, 0.0);
  std::vector<double> eff_lambda(M, lambda_fixed);
  for (int m = 0; m < M; ++m) {
    int orig_m = eff_cols[m];
    B_var[m] = n_levels[orig_m];
    B_off[m + 1] = B_off[m] + B_var[m];
    eff_theta[m] = theta_vec[orig_m];
    if (lambda_vec.size() == M_in) {
      eff_lambda[m] = lambda_vec[orig_m];
    } else if (lambda_vec.size() == 1) {
      eff_lambda[m] = lambda_vec[0];
    } else {
      eff_lambda[m] = lambda_fixed;
    }
    if (!std::isfinite(eff_lambda[m])) stop("lambda must be finite");
  }
  int B_tot = B_off[M];

  // Store row-major batch_id[i * M + m] and variable ownership per global batch level
  std::vector<int> batch_id(static_cast<size_t>(N) * M);
  std::vector<double> Pr_b(B_tot, 0.0);
  std::vector<double> Nb_cnt(B_tot, 0.0);
  std::vector<double> bg_lambda(B_tot, -1.0);
  for (int m = 0; m < M; ++m) {
    int orig_m = eff_cols[m];
    const int* bm = batch_mat.begin() + static_cast<size_t>(orig_m) * N;
    int off = B_off[m];
    int Bm = B_var[m];
    for (int64_t i = 0; i < N; ++i) {
      int b = bm[i] - 1;
      batch_id[static_cast<size_t>(i) * M + m] = b;
      Nb_cnt[off + b] += 1.0;
    }
    for (int b = 0; b < Bm; ++b) {
      Pr_b[off + b] = Nb_cnt[off + b] / static_cast<double>(N);
      bg_lambda[off + b] = eff_lambda[m];
    }
  }

  // Effective theta per batch level (supports tau small-cluster protection)
  std::vector<double> theta_eff(B_tot, 0.0);
  for (int m = 0; m < M; ++m) {
    double th = eff_theta[m];
    int off = B_off[m];
    for (int b = 0; b < B_var[m]; ++b) {
      if (tau > 0.0) {
        double ratio = Nb_cnt[off + b] / (static_cast<double>(K) * tau);
        theta_eff[off + b] = th * (1.0 - std::exp(-ratio * ratio));
      } else {
        theta_eff[off + b] = th;
      }
    }
  }

  // For M == 1 (fast Schur path), build zero-conflict CSR index of cells per batch
  std::vector<int64_t> b_ptr;
  std::vector<int64_t> b_cells;
  if (M == 1) {
    int B = B_var[0];
    b_ptr.assign(B + 1, 0);
    for (int64_t i = 0; i < N; ++i) b_ptr[batch_id[i] + 1]++;
    for (int b = 0; b < B; ++b) b_ptr[b + 1] += b_ptr[b];
    b_cells.resize(N);
    std::vector<int64_t> cur = b_ptr;
    for (int64_t i = 0; i < N; ++i) b_cells[cur[batch_id[i]]++] = i;
  }

  // Working arrays
  std::vector<float> Z_corr = Z_orig;
  std::vector<float> Z_cos;
  l2_normalize_rows(Z_corr, Z_cos, N, D_pad, T);

  // Step 1: Parallel spherical k-means++ initialization
  std::vector<float> Y;
  spherical_kmeans_init(Z_cos, N, D_pad, K, T, seed, Y);

  // Soft cluster assignment matrix R (N x K, row-major float)
  std::vector<float> R(static_cast<size_t>(N) * K, 0.0f);
  std::vector<double> Nk(K, 0.0);
  std::vector<double> O(static_cast<size_t>(B_tot) * K, 0.0);
  std::vector<double> E(static_cast<size_t>(B_tot) * K, 0.0);

  const float inv_sigma2 = static_cast<float>(2.0 / sigma);

  // Initial R assignment (pure cosine softmax without penalty, matching Harmony)
  {
    std::vector<std::vector<double>> O_loc(T, std::vector<double>(static_cast<size_t>(B_tot) * K, 0.0));
    std::vector<std::vector<double>> Nk_loc(T, std::vector<double>(K, 0.0));
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      int tid = current_thread_id();
      double* Ol = O_loc[tid].data();
      double* Nl = Nk_loc[tid].data();
      std::vector<float> logits(K);
#ifdef _OPENMP
      #pragma omp for schedule(static)
#endif
      for (int64_t i = 0; i < N; ++i) {
        const float* z = &Z_cos[static_cast<size_t>(i) * D_pad];
        float max_l = -1e30f;
        for (int k = 0; k < K; ++k) {
          const float* yk = &Y[static_cast<size_t>(k) * D_pad];
          float dot = 0.0f;
#ifdef _OPENMP
          #pragma omp simd reduction(+:dot)
#endif
          for (int c = 0; c < D_pad; ++c) dot += z[c] * yk[c];
          float lg = inv_sigma2 * dot;
          logits[k] = lg;
          if (lg > max_l) max_l = lg;
        }
        float sum_e = 0.0f;
        float* ri = &R[static_cast<size_t>(i) * K];
        for (int k = 0; k < K; ++k) {
          float e = std::exp(logits[k] - max_l);
          ri[k] = e;
          sum_e += e;
        }
        float inv_s = 1.0f / sum_e;
        for (int k = 0; k < K; ++k) {
          float rk = ri[k] * inv_s;
          ri[k] = rk;
          Nl[k] += static_cast<double>(rk);
        }
        for (int m = 0; m < M; ++m) {
          int bg = B_off[m] + batch_id[static_cast<size_t>(i) * M + m];
          double* ob = Ol + static_cast<size_t>(bg) * K;
          for (int k = 0; k < K; ++k) ob[k] += static_cast<double>(ri[k]);
        }
      }
    }
    for (int k = 0; k < K; ++k) {
      double s = 0.0;
      for (int t = 0; t < T; ++t) s += Nk_loc[t][k];
      Nk[k] = s;
    }
    for (int bg = 0; bg < B_tot; ++bg) {
      double pb = Pr_b[bg];
      for (int k = 0; k < K; ++k) {
        double s = 0.0;
        for (int t = 0; t < T; ++t) s += O_loc[t][static_cast<size_t>(bg) * K + k];
        O[static_cast<size_t>(bg) * K + k] = s;
        E[static_cast<size_t>(bg) * K + k] = Nk[k] * pb;
      }
    }
  }

  // Reusable buffers for block E-step & objective evaluation
  std::vector<int64_t> perm(N);
  for (int64_t i = 0; i < N; ++i) perm[i] = i;
  std::mt19937_64 shuf_rng(static_cast<uint64_t>(seed) + 1337ULL);

  std::vector<float> log_pen(static_cast<size_t>(B_tot) * K, 0.0f);
  std::vector<std::vector<double>> O_loc(T, std::vector<double>(static_cast<size_t>(B_tot) * K, 0.0));
  std::vector<std::vector<double>> Nk_loc(T, std::vector<double>(K, 0.0));
  std::vector<std::vector<double>> Y_loc(T, std::vector<double>(static_cast<size_t>(K) * D_pad, 0.0));

  int n_blocks = std::max(1, static_cast<int>(std::ceil(1.0 / std::max(0.01, std::min(1.0, block_size)))));
  int64_t blk_sz = (N + n_blocks - 1) / n_blocks;

  // Helper: recompute centroids Y = row_normalize(R^T * Z_cos) and full Harmony objective
  auto update_centroids_and_objective = [&]() -> double {
    for (int t = 0; t < T; ++t) std::fill(Y_loc[t].begin(), Y_loc[t].end(), 0.0);
    double km_loss = 0.0;
    double ent_loss = 0.0;

#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      int tid = current_thread_id();
      double* yl = Y_loc[tid].data();
#ifdef _OPENMP
      #pragma omp for schedule(static)
#endif
      for (int64_t i = 0; i < N; ++i) {
        const float* z = &Z_cos[static_cast<size_t>(i) * D_pad];
        const float* ri = &R[static_cast<size_t>(i) * K];
        for (int k = 0; k < K; ++k) {
          float rk = ri[k];
          if (rk < 1e-6f) continue;
          double* yk = yl + static_cast<size_t>(k) * D_pad;
          double drk = static_cast<double>(rk);
#ifdef _OPENMP
          #pragma omp simd
#endif
          for (int c = 0; c < D_pad; ++c) yk[c] += drk * static_cast<double>(z[c]);
        }
      }
    }
    std::vector<double> tmp(D_pad, 0.0);
    for (int k = 0; k < K; ++k) {
      double ss = 0.0;
      for (int c = 0; c < D_pad; ++c) {
        double s = 0.0;
        for (int t = 0; t < T; ++t) s += Y_loc[t][static_cast<size_t>(k) * D_pad + c];
        tmp[c] = s;
        ss += s * s;
      }
      if (ss > 1e-24) {
        double inv = 1.0 / std::sqrt(ss);
        float* yk = &Y[static_cast<size_t>(k) * D_pad];
        for (int c = 0; c < D_pad; ++c) yk[c] = static_cast<float>(tmp[c] * inv);
      }
    }

#ifdef _OPENMP
    #pragma omp parallel for reduction(+:km_loss,ent_loss) schedule(static) num_threads(T)
#endif
    for (int64_t i = 0; i < N; ++i) {
      const float* z = &Z_cos[static_cast<size_t>(i) * D_pad];
      const float* ri = &R[static_cast<size_t>(i) * K];
      double lk = 0.0, le = 0.0;
      for (int k = 0; k < K; ++k) {
        float rk = ri[k];
        if (rk < 1e-9f) continue;
        const float* yk = &Y[static_cast<size_t>(k) * D_pad];
        float dot = 0.0f;
#ifdef _OPENMP
        #pragma omp simd reduction(+:dot)
#endif
        for (int c = 0; c < D_pad; ++c) dot += z[c] * yk[c];
        double drk = static_cast<double>(rk);
        lk += drk * 2.0 * (1.0 - static_cast<double>(dot));
        le += drk * std::log(drk);
      }
      km_loss += lk;
      ent_loss += le;
    }

    double div_loss = 0.0;
    for (int bg = 0; bg < B_tot; ++bg) {
      double th = theta_eff[bg];
      if (th <= 0.0) continue;
      for (int k = 0; k < K; ++k) {
        double okb = O[static_cast<size_t>(bg) * K + k];
        double ekb = E[static_cast<size_t>(bg) * K + k];
        div_loss += th * okb * std::log((okb + 1.0) / (ekb + 1.0));
      }
    }
    return km_loss + sigma * ent_loss + sigma * div_loss;
  };

  // Pre-allocate M-step buffer W_all [B_tot * K * D_pad]
  std::vector<double> W_all(static_cast<size_t>(B_tot) * K * D_pad, 0.0);

  std::vector<double> obj_history;
  double prev_harmony_obj = 1e300;
  int iter_done = 0;
  FastSCProgress prog("Harmony", max_iter_harmony, show_progress, false, "iter", 150, N >= 5000);

  // ==========================================================================
  // Main Harmony EM Loop
  // ==========================================================================
  for (int h_it = 0; h_it < max_iter_harmony; ++h_it) {
    Rcpp::checkUserInterrupt();

    // ------------------------------------------------------------------------
    // E-step: Block-wise Diversity-Penalized Soft Clustering
    // ------------------------------------------------------------------------
    double prev_cl_obj = 1e300;
    for (int cl_it = 0; cl_it < max_iter_cluster; ++cl_it) {
      std::shuffle(perm.begin(), perm.end(), shuf_rng);

      for (int blk = 0; blk < n_blocks; ++blk) {
        int64_t s0 = static_cast<int64_t>(blk) * blk_sz;
        int64_t s1 = std::min<int64_t>(N, s0 + blk_sz);
        if (s0 >= s1) break;

        // 1. Subtract old R contributions of this block from O and Nk
        for (int t = 0; t < T; ++t) {
          std::fill(O_loc[t].begin(), O_loc[t].end(), 0.0);
          std::fill(Nk_loc[t].begin(), Nk_loc[t].end(), 0.0);
        }
#ifdef _OPENMP
        #pragma omp parallel num_threads(T)
#endif
        {
          int tid = current_thread_id();
          double* Ol = O_loc[tid].data();
          double* Nl = Nk_loc[tid].data();
#ifdef _OPENMP
          #pragma omp for schedule(static)
#endif
          for (int64_t p = s0; p < s1; ++p) {
            int64_t i = perm[p];
            const float* ri = &R[static_cast<size_t>(i) * K];
            for (int k = 0; k < K; ++k) Nl[k] += static_cast<double>(ri[k]);
            for (int m = 0; m < M; ++m) {
              int bg = B_off[m] + batch_id[static_cast<size_t>(i) * M + m];
              double* ob = Ol + static_cast<size_t>(bg) * K;
              for (int k = 0; k < K; ++k) ob[k] += static_cast<double>(ri[k]);
            }
          }
        }
        for (int k = 0; k < K; ++k) {
          double sub = 0.0;
          for (int t = 0; t < T; ++t) sub += Nk_loc[t][k];
          Nk[k] = std::max(0.0, Nk[k] - sub);
        }
        for (int bg = 0; bg < B_tot; ++bg) {
          double pb = Pr_b[bg];
          double th = theta_eff[bg];
          for (int k = 0; k < K; ++k) {
            double sub = 0.0;
            for (int t = 0; t < T; ++t) sub += O_loc[t][static_cast<size_t>(bg) * K + k];
            double okb = std::max(0.0, O[static_cast<size_t>(bg) * K + k] - sub);
            double ekb = Nk[k] * pb;
            O[static_cast<size_t>(bg) * K + k] = okb;
            E[static_cast<size_t>(bg) * K + k] = ekb;
            log_pen[static_cast<size_t>(bg) * K + k] =
              (th > 0.0) ? static_cast<float>(th * std::log((ekb + 1.0) / (okb + 1.0))) : 0.0f;
          }
        }

        // 2. Recompute R for cells in [s0, s1) and accumulate new O / Nk
        for (int t = 0; t < T; ++t) {
          std::fill(O_loc[t].begin(), O_loc[t].end(), 0.0);
          std::fill(Nk_loc[t].begin(), Nk_loc[t].end(), 0.0);
        }
#ifdef _OPENMP
        #pragma omp parallel num_threads(T)
#endif
        {
          int tid = current_thread_id();
          double* Ol = O_loc[tid].data();
          double* Nl = Nk_loc[tid].data();
          std::vector<float> logits(K);
#ifdef _OPENMP
          #pragma omp for schedule(static)
#endif
          for (int64_t p = s0; p < s1; ++p) {
            int64_t i = perm[p];
            const float* z = &Z_cos[static_cast<size_t>(i) * D_pad];

            if (M == 1) {
              const float* lp = &log_pen[static_cast<size_t>(batch_id[i]) * K];
              float max_l = -1e30f;
              for (int k = 0; k < K; ++k) {
                const float* yk = &Y[static_cast<size_t>(k) * D_pad];
                float dot = 0.0f;
#ifdef _OPENMP
                #pragma omp simd reduction(+:dot)
#endif
                for (int c = 0; c < D_pad; ++c) dot += z[c] * yk[c];
                float lg = inv_sigma2 * dot + lp[k];
                logits[k] = lg;
                if (lg > max_l) max_l = lg;
              }
              float sum_e = 0.0f;
              float* ri = &R[static_cast<size_t>(i) * K];
              for (int k = 0; k < K; ++k) {
                float e = std::exp(logits[k] - max_l);
                ri[k] = e;
                sum_e += e;
              }
              float inv_s = 1.0f / sum_e;
              double* ob = Ol + static_cast<size_t>(batch_id[i]) * K;
              for (int k = 0; k < K; ++k) {
                float rk = ri[k] * inv_s;
                ri[k] = rk;
                double drk = static_cast<double>(rk);
                Nl[k] += drk;
                ob[k] += drk;
              }
            } else {
              float max_l = -1e30f;
              for (int k = 0; k < K; ++k) {
                const float* yk = &Y[static_cast<size_t>(k) * D_pad];
                float dot = 0.0f;
#ifdef _OPENMP
                #pragma omp simd reduction(+:dot)
#endif
                for (int c = 0; c < D_pad; ++c) dot += z[c] * yk[c];
                float lg = inv_sigma2 * dot;
                for (int m = 0; m < M; ++m) {
                  int bg = B_off[m] + batch_id[static_cast<size_t>(i) * M + m];
                  lg += log_pen[static_cast<size_t>(bg) * K + k];
                }
                logits[k] = lg;
                if (lg > max_l) max_l = lg;
              }
              float sum_e = 0.0f;
              float* ri = &R[static_cast<size_t>(i) * K];
              for (int k = 0; k < K; ++k) {
                float e = std::exp(logits[k] - max_l);
                ri[k] = e;
                sum_e += e;
              }
              float inv_s = 1.0f / sum_e;
              for (int k = 0; k < K; ++k) {
                float rk = ri[k] * inv_s;
                ri[k] = rk;
                Nl[k] += static_cast<double>(rk);
              }
              for (int m = 0; m < M; ++m) {
                int bg = B_off[m] + batch_id[static_cast<size_t>(i) * M + m];
                double* ob = Ol + static_cast<size_t>(bg) * K;
                for (int k = 0; k < K; ++k) ob[k] += static_cast<double>(ri[k]);
              }
            }
          }
        }

        // 3. Add updated block contributions back to O, Nk, E
        for (int k = 0; k < K; ++k) {
          double add = 0.0;
          for (int t = 0; t < T; ++t) add += Nk_loc[t][k];
          Nk[k] += add;
        }
        for (int bg = 0; bg < B_tot; ++bg) {
          double pb = Pr_b[bg];
          for (int k = 0; k < K; ++k) {
            double add = 0.0;
            for (int t = 0; t < T; ++t) add += O_loc[t][static_cast<size_t>(bg) * K + k];
            O[static_cast<size_t>(bg) * K + k] += add;
            E[static_cast<size_t>(bg) * K + k] = Nk[k] * pb;
          }
        }
      } // end blocks

      // P1-19 fix: always update prev_cl_obj BEFORE breaking on convergence
      double cur_cl_obj = update_centroids_and_objective();
      bool cl_conv = false;
      if (cl_it > 0 && std::isfinite(prev_cl_obj)) {
        double rel = (prev_cl_obj - cur_cl_obj) / std::max(1.0, std::abs(prev_cl_obj));
        if (rel >= 0.0 && rel < eps_cluster) cl_conv = true;
      }
      prev_cl_obj = cur_cl_obj;
      if (cl_conv) break;
    } // end E-step

    // Record accurate latest objective & check outer convergence (skip check on iter 0)
    obj_history.push_back(prev_cl_obj);
    if (h_it > 0 && std::isfinite(prev_harmony_obj)) {
      double rel_h = (prev_harmony_obj - prev_cl_obj) / std::max(1.0, std::abs(prev_harmony_obj));
      if (rel_h >= 0.0 && rel_h < eps_harmony) {
        break;
      }
    }
    prev_harmony_obj = prev_cl_obj;

    // ------------------------------------------------------------------------
    // M-step: Mixture-of-Experts Ridge Regression Correction (Zero OpenBLAS!)
    // ------------------------------------------------------------------------
    if (M == 1) {
      // ULTRA-FAST O(B) CLOSED-FORM SCHUR COMPLEMENT SOLVER (ZERO MATRIX INVERSION!)
      int B = B_var[0];
      double lam_var0 = eff_lambda[0];
      std::vector<double> n_kb(static_cast<size_t>(B) * K, 0.0);
      std::vector<double> S_kb(static_cast<size_t>(B) * K * D_pad, 0.0);

#ifdef _OPENMP
      #pragma omp parallel for schedule(dynamic, 1) num_threads(T)
#endif
      for (int b = 0; b < B; ++b) {
        int64_t ps = b_ptr[b], pe = b_ptr[b + 1];
        double* nb_row = &n_kb[static_cast<size_t>(b) * K];
        double* sb_mat = &S_kb[static_cast<size_t>(b) * K * D_pad];
        for (int64_t p = ps; p < pe; ++p) {
          int64_t i = b_cells[p];
          const float* ri = &R[static_cast<size_t>(i) * K];
          const float* zi = &Z_orig[static_cast<size_t>(i) * D_pad];
          for (int k = 0; k < K; ++k) {
            float rk = ri[k];
            if (rk < 1e-6f) continue;
            double drk = static_cast<double>(rk);
            nb_row[k] += drk;
            double* skb = sb_mat + static_cast<size_t>(k) * D_pad;
#ifdef _OPENMP
            #pragma omp simd
#endif
            for (int c = 0; c < D_pad; ++c) skb[c] += drk * static_cast<double>(zi[c]);
          }
        }
      }

#ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(T)
#endif
      for (int k = 0; k < K; ++k) {
        double n_k = 0.0;
        for (int b = 0; b < B; ++b) n_k += n_kb[static_cast<size_t>(b) * K + k];
        if (n_k < 1e-12) {
          // P0-21 fix: pointer arithmetic + std::fill_n (never forms &W_all[W_all.size()])
          for (int b = 0; b < B; ++b) {
            std::fill_n(W_all.data() + (static_cast<size_t>(b) * K + k) * D_pad, D_pad, 0.0);
          }
          continue;
        }

        std::vector<double> lam_b(B, 0.0);
        std::vector<uint8_t> active(B, 0);
        double denom = 0.0;
        std::vector<double> num(D_pad, 0.0);

        for (int b = 0; b < B; ++b) {
          double nb = n_kb[static_cast<size_t>(b) * K + k];
          if (nb / n_k < batch_prop_cutoff) {
            active[b] = 0;
            continue;
          }
          active[b] = 1;
          double ekb = n_k * Pr_b[b];
          double lam = (lam_var0 > 0.0) ? lam_var0 : std::max(lambda_min, alpha * ekb);
          lam_b[b] = lam;
          double w = lam / (nb + lam);
          denom += nb * w;
          const double* skb = &S_kb[(static_cast<size_t>(b) * K + k) * D_pad];
          for (int c = 0; c < D_pad; ++c) num[c] += w * skb[c];
        }

        std::vector<double> W0(D_pad, 0.0);
        if (denom > 1e-18) {
          double inv_den = 1.0 / denom;
          for (int c = 0; c < D_pad; ++c) W0[c] = num[c] * inv_den;
        }

        for (int b = 0; b < B; ++b) {
          double* w_dst = W_all.data() + (static_cast<size_t>(b) * K + k) * D_pad;
          if (!active[b]) {
            std::fill_n(w_dst, D_pad, 0.0);
          } else {
            double nb = n_kb[static_cast<size_t>(b) * K + k];
            double inv_nl = 1.0 / (nb + lam_b[b]);
            const double* skb = &S_kb[(static_cast<size_t>(b) * K + k) * D_pad];
            for (int c = 0; c < D_pad; ++c) {
              w_dst[c] = (skb[c] - nb * W0[c]) * inv_nl;
            }
          }
        }
      }

      // Thread-local pre-allocated shift buffer (zero per-cell heap allocation!)
#ifdef _OPENMP
      #pragma omp parallel num_threads(T)
#endif
      {
        std::vector<double> sh(D_pad, 0.0);
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int64_t i = 0; i < N; ++i) {
          int b = batch_id[i];
          const float* ri = &R[static_cast<size_t>(i) * K];
          const float* zo = &Z_orig[static_cast<size_t>(i) * D_pad];
          float* zc = &Z_corr[static_cast<size_t>(i) * D_pad];
          float* zn = &Z_cos[static_cast<size_t>(i) * D_pad];
          const double* wb_mat = W_all.data() + static_cast<size_t>(b) * K * D_pad;

          std::fill(sh.begin(), sh.end(), 0.0);
          for (int k = 0; k < K; ++k) {
            float rk = ri[k];
            if (rk < 1e-6f) continue;
            double drk = static_cast<double>(rk);
            const double* wk = wb_mat + static_cast<size_t>(k) * D_pad;
#ifdef _OPENMP
            #pragma omp simd
#endif
            for (int c = 0; c < D_pad; ++c) sh[c] += drk * wk[c];
          }
          float ss = 0.0f;
          for (int c = 0; c < D; ++c) {
            float v = static_cast<float>(static_cast<double>(zo[c]) - sh[c]);
            zc[c] = v;
            ss += v * v;
          }
          for (int c = D; c < D_pad; ++c) { zc[c] = 0.0f; zn[c] = 0.0f; }
          float inv = (ss > 1e-24f) ? (1.0f / std::sqrt(ss)) : 0.0f;
          for (int c = 0; c < D; ++c) zn[c] = zc[c] * inv;
        }
      }

    } else {
      // MULTI-COVARIATE PURE-C++ CHOLESKY SOLVER (Unified Pre-Solve Batch Pruning & Memory-Budgeted!)
      int P_max = B_tot + 1;
      // Budget <= 2 GiB across concurrent cluster Cholesky solves to prevent OpenMP OOM abort (P1-20)
      double per_thr_bytes = (2.0 * static_cast<double>(P_max) * static_cast<double>(P_max) +
                              static_cast<double>(P_max) * static_cast<double>(D_pad)) *
                             static_cast<double>(sizeof(double));
      int T_solve = T;
      if (per_thr_bytes > 0.0) {
        int max_by_mem = std::max(1, static_cast<int>(2147483648.0 / per_thr_bytes));
        T_solve = std::min(T, max_by_mem);
      }

      std::atomic<int> oom_flag(0);
#ifdef _OPENMP
      #pragma omp parallel num_threads(T_solve)
#endif
      {
        std::vector<double> nb_raw(B_tot, 0.0);
        std::vector<int> bg_to_col(B_tot, -1);
        std::vector<int> act_bgs;
        act_bgs.reserve(B_tot);
        std::vector<int> active_cols(M + 1, 0);
        std::vector<double> G_mat;
        std::vector<double> RHS;

#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 1)
#endif
        for (int k = 0; k < K; ++k) {
          if (oom_flag.load(std::memory_order_relaxed) != 0) continue;

          // Pass 1: compute per-batch soft counts nb_raw[bg] and total n_k for cluster k
          std::fill(nb_raw.begin(), nb_raw.end(), 0.0);
          double n_k = 0.0;
          for (int64_t i = 0; i < N; ++i) {
            float rk = R[static_cast<size_t>(i) * K + k];
            if (rk < 1e-6f) continue;
            double drk = static_cast<double>(rk);
            n_k += drk;
            const int* b_row = &batch_id[static_cast<size_t>(i) * M];
            for (int m = 0; m < M; ++m) {
              nb_raw[B_off[m] + b_row[m]] += drk;
            }
          }

          if (n_k < 1e-12) {
            for (int bg = 0; bg < B_tot; ++bg) {
              std::fill_n(W_all.data() + (static_cast<size_t>(bg) * K + k) * D_pad, D_pad, 0.0);
            }
            continue;
          }

          // P0-20 fix: prune low-proportion batches BEFORE forming the normal equations
          // so pruned batches never perturb intercept W0 or active batch coefficients
          std::fill(bg_to_col.begin(), bg_to_col.end(), -1);
          act_bgs.clear();
          for (int bg = 0; bg < B_tot; ++bg) {
            if ((nb_raw[bg] / n_k) >= batch_prop_cutoff) {
              bg_to_col[bg] = static_cast<int>(act_bgs.size()) + 1;
              act_bgs.push_back(bg);
            }
          }
          int n_act = static_cast<int>(act_bgs.size());
          if (n_act == 0) {
            for (int bg = 0; bg < B_tot; ++bg) {
              std::fill_n(W_all.data() + (static_cast<size_t>(bg) * K + k) * D_pad, D_pad, 0.0);
            }
            continue;
          }

          int P_act = n_act + 1;
          try {
            G_mat.assign(static_cast<size_t>(P_act) * P_act, 0.0);
            RHS.assign(static_cast<size_t>(P_act) * D_pad, 0.0);
          } catch (const std::bad_alloc&) {
            oom_flag.store(1, std::memory_order_relaxed);
            continue;
          }

          // Pass 2: assemble reduced normal equations exclusively on unpruned cells/columns
          double n_k_act = 0.0;
          active_cols[0] = 0;
          for (int64_t i = 0; i < N; ++i) {
            float rk = R[static_cast<size_t>(i) * K + k];
            if (rk < 1e-6f) continue;
            const int* b_row = &batch_id[static_cast<size_t>(i) * M];
            bool cell_active = true;
            for (int m = 0; m < M; ++m) {
              int col = bg_to_col[B_off[m] + b_row[m]];
              if (col < 0) { cell_active = false; break; }
              active_cols[m + 1] = col;
            }
            if (!cell_active) continue;
            double drk = static_cast<double>(rk);
            n_k_act += drk;
            const float* zo = &Z_orig[static_cast<size_t>(i) * D_pad];
            for (int a = 0; a <= M; ++a) {
              int ca = active_cols[a];
              for (int b = a; b <= M; ++b) {
                int cb = active_cols[b];
                G_mat[static_cast<size_t>(ca) * P_act + cb] += drk;
              }
              double* rhs_a = &RHS[static_cast<size_t>(ca) * D_pad];
              for (int c = 0; c < D; ++c) rhs_a[c] += drk * static_cast<double>(zo[c]);
            }
          }

          if (n_k_act < 1e-12) {
            for (int bg = 0; bg < B_tot; ++bg) {
              std::fill_n(W_all.data() + (static_cast<size_t>(bg) * K + k) * D_pad, D_pad, 0.0);
            }
            continue;
          }

          for (int a = 0; a < P_act; ++a) {
            for (int b = a + 1; b < P_act; ++b) {
              G_mat[static_cast<size_t>(b) * P_act + a] = G_mat[static_cast<size_t>(a) * P_act + b];
            }
          }
          G_mat[0] += 1e-12;
          for (int idx_a = 0; idx_a < n_act; ++idx_a) {
            int bg = act_bgs[idx_a];
            double ekb = n_k * Pr_b[bg];
            double lam = (bg_lambda[bg] > 0.0) ? bg_lambda[bg] : std::max(lambda_min, alpha * ekb);
            G_mat[static_cast<size_t>(idx_a + 1) * P_act + (idx_a + 1)] += lam;
          }

          try {
            tiny_chol_solve(G_mat, P_act, RHS, D_pad);
          } catch (const std::bad_alloc&) {
            oom_flag.store(1, std::memory_order_relaxed);
            continue;
          }

          for (int bg = 0; bg < B_tot; ++bg) {
            double* dst = W_all.data() + (static_cast<size_t>(bg) * K + k) * D_pad;
            int col = bg_to_col[bg];
            if (col < 0) {
              std::fill_n(dst, D_pad, 0.0);
            } else {
              std::memcpy(dst, &RHS[static_cast<size_t>(col) * D_pad],
                          static_cast<size_t>(D_pad) * sizeof(double));
            }
          }
        }
      }

      if (oom_flag.load(std::memory_order_relaxed) != 0) {
        stop("Out of memory while solving multi-covariate Harmony normal equations");
      }

      // Thread-local pre-allocated shift buffer (zero per-cell heap allocation!)
#ifdef _OPENMP
      #pragma omp parallel num_threads(T)
#endif
      {
        std::vector<double> sh(D_pad, 0.0);
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int64_t i = 0; i < N; ++i) {
          const float* ri = &R[static_cast<size_t>(i) * K];
          const float* zo = &Z_orig[static_cast<size_t>(i) * D_pad];
          float* zc = &Z_corr[static_cast<size_t>(i) * D_pad];
          float* zn = &Z_cos[static_cast<size_t>(i) * D_pad];
          std::fill(sh.begin(), sh.end(), 0.0);
          for (int m = 0; m < M; ++m) {
            int bg = B_off[m] + batch_id[static_cast<size_t>(i) * M + m];
            const double* wb_mat = W_all.data() + static_cast<size_t>(bg) * K * D_pad;
            for (int k = 0; k < K; ++k) {
              float rk = ri[k];
              if (rk < 1e-6f) continue;
              double drk = static_cast<double>(rk);
              const double* wk = wb_mat + static_cast<size_t>(k) * D_pad;
#ifdef _OPENMP
              #pragma omp simd
#endif
              for (int c = 0; c < D; ++c) sh[c] += drk * wk[c];
            }
          }
          float ss = 0.0f;
          for (int c = 0; c < D; ++c) {
            float v = static_cast<float>(static_cast<double>(zo[c]) - sh[c]);
            zc[c] = v;
            ss += v * v;
          }
          for (int c = D; c < D_pad; ++c) { zc[c] = 0.0f; zn[c] = 0.0f; }
          float inv = (ss > 1e-24f) ? (1.0f / std::sqrt(ss)) : 0.0f;
          for (int c = 0; c < D; ++c) zn[c] = zc[c] * inv;
        }
      }
    }

    iter_done = h_it + 1;
    char det[64];
    std::snprintf(det, sizeof(det), "iter %d/%d", iter_done, max_iter_harmony);
    prog.set(iter_done, det, false);
  } // end Harmony outer loop

  // Copy back to column-major R NumericMatrix
  NumericMatrix Z_out(N, D);
  double* zout_ptr = Z_out.begin();
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int64_t i = 0; i < N; ++i) {
    const float* zc = &Z_corr[static_cast<size_t>(i) * D_pad];
    for (int c = 0; c < D; ++c) {
      zout_ptr[static_cast<size_t>(c) * N + i] = static_cast<double>(zc[c]);
    }
  }

  {
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%lld cells x %d dims (%d iters)",
                  static_cast<long long>(N), D, iter_done);
    prog.finish(sum_buf);
  }

  return List::create(
    _["embeddings"]  = Z_out,
    _["n_iter"]      = iter_done,
    _["obj_history"] = wrap(obj_history),
    _["nclust"]      = K
  );
}
