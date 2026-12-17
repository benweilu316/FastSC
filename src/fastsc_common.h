#ifndef FASTSC_COMMON_H
#define FASTSC_COMMON_H

#include <RcppArmadillo.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <cmath>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <random>

namespace fastsc {

// Portable OpenMP thread count helper
inline int effective_threads(int n_threads) {
#ifdef _OPENMP
  int max_t = omp_get_max_threads();
  return std::max(1, std::min(n_threads, max_t));
#else
  (void)n_threads;
  return 1;
#endif
}

inline int current_thread_id() {
#ifdef _OPENMP
  return omp_get_thread_num();
#else
  return 0;
#endif
}

// Weak OpenBLAS control (Linux/GCC only, zero-op on macOS/Windows/non-OpenBLAS)
#if defined(__linux__) && defined(__GNUC__)
extern "C" {
  void openblas_set_num_threads(int num_threads) __attribute__((weak));
  int openblas_get_num_threads(void) __attribute__((weak));
}
inline int save_and_set_blas_threads(int n) {
  int prev = 1;
  if (openblas_get_num_threads) prev = openblas_get_num_threads();
  if (openblas_set_num_threads) openblas_set_num_threads(n);
  return prev;
}
#else
inline int save_and_set_blas_threads(int n) {
  (void)n;
  return 1;
}
#endif

// Zero-copy view into an R Matrix::dgCMatrix (64-bit safe col aggregation across K layers)
struct CSCView {
  int nrow;
  int ncol;
  const int* i;
  const int* p;
  const double* x;
};

inline std::vector<CSCView> extract_csc_list(const Rcpp::List& counts_list,
                                             int& G_out,
                                             int64_t& N_out) {
  int K = counts_list.size();
  if (K <= 0) Rcpp::stop("counts_list is empty");
  std::vector<CSCView> views(K);
  G_out = -1;
  N_out = 0;
  for (int k = 0; k < K; ++k) {
    Rcpp::S4 mat = counts_list[k];
    Rcpp::IntegerVector dims = mat.slot("Dim");
    if (G_out < 0) {
      G_out = dims[0];
    } else if (dims[0] != G_out) {
      Rcpp::stop("Row count mismatch across sparse count layers");
    }
    Rcpp::IntegerVector i_vec = mat.slot("i");
    Rcpp::IntegerVector p_vec = mat.slot("p");
    Rcpp::NumericVector x_vec = mat.slot("x");
    views[k].nrow = dims[0];
    views[k].ncol = dims[1];
    views[k].i = i_vec.begin();
    views[k].p = p_vec.begin();
    views[k].x = x_vec.begin();
    N_out += static_cast<int64_t>(dims[1]);
  }
  return views;
}

// Underflow-proof two-sided standard normal log10(p-value) for arbitrarily large |z|
// Matches log10(erfc(|z|/sqrt(2))) to ~14 digits when |z| <= 37, and uses asymptotic
// Mills-ratio series when |z| > 37 where IEEE-754 double erfc() underflows to 0.0.
inline void normal_twosided_p(double abs_z, double& p_out, double& log10_p_out) {
  static constexpr double INV_SQRT2 = 0.70710678118654752440084436210485;
  static constexpr double INV_LN10  = 0.43429448190325182765112891891661;
  static constexpr double HALF_LN_HALF_PI = 0.22579135264472743236309761494744; // 0.5*ln(pi/2)
  if (!std::isfinite(abs_z) || abs_z <= 0.0) {
    p_out = 1.0;
    log10_p_out = 0.0;
    return;
  }
  if (abs_z <= 36.0) {
    double p = std::erfc(abs_z * INV_SQRT2);
    if (p > 0.0) {
      p_out = p;
      log10_p_out = std::log10(p);
      return;
    }
  }
  // Asymptotic expansion: 2 * Phi(-z) = sqrt(2/pi) * exp(-z^2/2) / z * (1 - 1/z^2 + 3/z^4 - 15/z^6)
  double inv_z2 = 1.0 / (abs_z * abs_z);
  double series = 1.0 - inv_z2 * (1.0 - inv_z2 * (3.0 - inv_z2 * 15.0));
  if (series < 0.5) series = 0.5;
  double ln_p = -0.5 * abs_z * abs_z - std::log(abs_z) - HALF_LN_HALF_PI + std::log(series);
  log10_p_out = ln_p * INV_LN10;
  p_out = (ln_p > -745.0) ? std::exp(ln_p) : 0.0;
}

// Pure-C++ upper-triangular Cholesky factorization for tiny L x L SPD Gram matrices
// Zero OpenBLAS/LAPACK calls -> 100% immune to OpenMP + libopenblasp deadlocks.
inline bool tiny_chol_upper(const std::vector<double>& G, int L, std::vector<double>& R) {
  R.assign(static_cast<size_t>(L) * L, 0.0);
  double max_diag = 0.0;
  for (int i = 0; i < L; ++i) max_diag = std::max(max_diag, G[static_cast<size_t>(i) * L + i]);
  double jitter = std::max(1e-30, max_diag * 1e-14);
  for (int i = 0; i < L; ++i) {
    for (int j = i; j < L; ++j) {
      double s = G[static_cast<size_t>(i) * L + j];
      for (int k = 0; k < i; ++k) {
        s -= R[static_cast<size_t>(k) * L + i] * R[static_cast<size_t>(k) * L + j];
      }
      if (i == j) {
        if (s <= jitter) s = jitter;
        R[static_cast<size_t>(i) * L + i] = std::sqrt(s);
      } else {
        R[static_cast<size_t>(i) * L + j] = s / R[static_cast<size_t>(i) * L + i];
      }
    }
  }
  return true;
}

// Solve SPD linear system G * X = B in-place (G is L x L row-major, B is L x D row-major)
inline void tiny_chol_solve(const std::vector<double>& G, int L,
                            std::vector<double>& X, int D) {
  std::vector<double> R;
  tiny_chol_upper(G, L, R);
  // Forward substitution: R^T * Y = B
  for (int i = 0; i < L; ++i) {
    double inv_rii = 1.0 / R[static_cast<size_t>(i) * L + i];
    double* xi = &X[static_cast<size_t>(i) * D];
    for (int k = 0; k < i; ++k) {
      double rki = R[static_cast<size_t>(k) * L + i];
      const double* xk = &X[static_cast<size_t>(k) * D];
      for (int d = 0; d < D; ++d) xi[d] -= rki * xk[d];
    }
    for (int d = 0; d < D; ++d) xi[d] *= inv_rii;
  }
  // Back substitution: R * X = Y
  for (int i = L - 1; i >= 0; --i) {
    double inv_rii = 1.0 / R[static_cast<size_t>(i) * L + i];
    double* xi = &X[static_cast<size_t>(i) * D];
    for (int k = i + 1; k < L; ++k) {
      double rik = R[static_cast<size_t>(i) * L + k];
      const double* xk = &X[static_cast<size_t>(k) * D];
      for (int d = 0; d < D; ++d) xi[d] -= rik * xk[d];
    }
    for (int d = 0; d < D; ++d) xi[d] *= inv_rii;
  }
}

inline void invert_upper(const std::vector<double>& R, int L, std::vector<double>& Rinv) {
  Rinv.assign(static_cast<size_t>(L) * L, 0.0);
  for (int i = L - 1; i >= 0; --i) {
    double inv_rii = 1.0 / R[static_cast<size_t>(i) * L + i];
    Rinv[static_cast<size_t>(i) * L + i] = inv_rii;
    for (int j = i + 1; j < L; ++j) {
      double s = 0.0;
      for (int k = i + 1; k <= j; ++k) {
        s += R[static_cast<size_t>(i) * L + k] * Rinv[static_cast<size_t>(k) * L + j];
      }
      Rinv[static_cast<size_t>(i) * L + j] = -s * inv_rii;
    }
  }
}

inline void matmul_sq(const std::vector<double>& A, const std::vector<double>& B,
                      int L, std::vector<double>& C) {
  C.assign(static_cast<size_t>(L) * L, 0.0);
  for (int i = 0; i < L; ++i) {
    for (int k = 0; k < L; ++k) {
      double aik = A[static_cast<size_t>(i) * L + k];
      if (aik == 0.0) continue;
      for (int j = 0; j < L; ++j) {
        C[static_cast<size_t>(i) * L + j] += aik * B[static_cast<size_t>(k) * L + j];
      }
    }
  }
}

// Double-precision CholeskyQR2 for tall-skinny row-major float matrix Z (N x L)
inline void cholqr2_rows_inplace(std::vector<float>& Z, int64_t N, int L, int T,
                                 std::vector<double>* R_out = nullptr) {
  std::vector<double> R_tot(static_cast<size_t>(L) * L, 0.0);
  for (int i = 0; i < L; ++i) R_tot[static_cast<size_t>(i) * L + i] = 1.0;

  for (int pass = 0; pass < 2; ++pass) {
    std::vector<std::vector<double>> G_loc(T, std::vector<double>(static_cast<size_t>(L) * L, 0.0));
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      int tid = current_thread_id();
      double* Gl = G_loc[tid].data();
#ifdef _OPENMP
      #pragma omp for schedule(static)
#endif
      for (int64_t j = 0; j < N; ++j) {
        const float* zr = &Z[static_cast<size_t>(j) * L];
        for (int a = 0; a < L; ++a) {
          double za = static_cast<double>(zr[a]);
          double* row_g = Gl + static_cast<size_t>(a) * L;
#ifdef _OPENMP
          #pragma omp simd
#endif
          for (int b = a; b < L; ++b) {
            row_g[b] += za * static_cast<double>(zr[b]);
          }
        }
      }
    }
    std::vector<double> G(static_cast<size_t>(L) * L, 0.0);
    for (int a = 0; a < L; ++a) {
      for (int b = a; b < L; ++b) {
        double s = 0.0;
        for (int t = 0; t < T; ++t) s += G_loc[t][static_cast<size_t>(a) * L + b];
        G[static_cast<size_t>(a) * L + b] = s;
        G[static_cast<size_t>(b) * L + a] = s;
      }
    }
    std::vector<double> R_step, Rinv;
    tiny_chol_upper(G, L, R_step);
    invert_upper(R_step, L, Rinv);

    std::vector<double> Rinv_T(static_cast<size_t>(L) * L, 0.0);
    for (int i = 0; i < L; ++i)
      for (int j = i; j < L; ++j)
        Rinv_T[static_cast<size_t>(j) * L + i] = Rinv[static_cast<size_t>(i) * L + j];

#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      std::vector<float> tmp(L);
#ifdef _OPENMP
      #pragma omp for schedule(static)
#endif
      for (int64_t j = 0; j < N; ++j) {
        float* zr = &Z[static_cast<size_t>(j) * L];
        for (int c = 0; c < L; ++c) {
          const double* col_ri = &Rinv_T[static_cast<size_t>(c) * L];
          double acc = 0.0;
#ifdef _OPENMP
          #pragma omp simd reduction(+:acc)
#endif
          for (int k = 0; k <= c; ++k) acc += static_cast<double>(zr[k]) * col_ri[k];
          tmp[c] = static_cast<float>(acc);
        }
        std::memcpy(zr, tmp.data(), static_cast<size_t>(L) * sizeof(float));
      }
    }

    if (R_out != nullptr) {
      std::vector<double> R_new;
      matmul_sq(R_step, R_tot, L, R_new);
      R_tot = std::move(R_new);
    }
  }
  if (R_out != nullptr) *R_out = std::move(R_tot);
}

// Orthonormalize an N x P double matrix via modified Gram-Schmidt with rank pruning
// Returns row-major Q_out (N x r_eff, float) for zero-dense FWL covariate projection.
inline int orthonormalize_covariates(const Rcpp::NumericMatrix& cov_mat,
                                     int64_t N,
                                     int T,
                                     std::vector<float>& Q_out) {
  int P = cov_mat.ncol();
  if (P <= 0) {
    Q_out.clear();
    return 0;
  }
  // Build column-major double columns: [intercept, standardized cov_1, ..., cov_P]
  int M = P + 1;
  std::vector<std::vector<double>> cols;
  cols.reserve(M);

  // Column 0: constant intercept 1/sqrt(N)
  double inv_sqN = 1.0 / std::sqrt(static_cast<double>(N));
  cols.emplace_back(static_cast<size_t>(N), inv_sqN);

  const double* cptr = cov_mat.begin();
  for (int p = 0; p < P; ++p) {
    const double* col_in = cptr + static_cast<size_t>(p) * N;
    double mean = 0.0;
    int64_t n_fin = 0;
    for (int64_t j = 0; j < N; ++j) {
      if (std::isfinite(col_in[j])) { mean += col_in[j]; n_fin++; }
    }
    mean = (n_fin > 0) ? (mean / static_cast<double>(n_fin)) : 0.0;

    std::vector<double> v(static_cast<size_t>(N));
    double norm2 = 0.0;
    for (int64_t j = 0; j < N; ++j) {
      double val = std::isfinite(col_in[j]) ? (col_in[j] - mean) : 0.0;
      v[j] = val;
      norm2 += val * val;
    }
    if (norm2 <= 1e-24) continue;
    double inv_n = 1.0 / std::sqrt(norm2);
    for (int64_t j = 0; j < N; ++j) v[j] *= inv_n;

    // Two-pass Modified Gram-Schmidt against all previously accepted orthonormal columns
    for (int pass = 0; pass < 2; ++pass) {
      for (const auto& q : cols) {
        double dot = 0.0;
#ifdef _OPENMP
        #pragma omp parallel for reduction(+:dot) num_threads(T)
#endif
        for (int64_t j = 0; j < N; ++j) dot += v[j] * q[j];
#ifdef _OPENMP
        #pragma omp parallel for num_threads(T)
#endif
        for (int64_t j = 0; j < N; ++j) v[j] -= dot * q[j];
      }
    }
    double rem2 = 0.0;
#ifdef _OPENMP
    #pragma omp parallel for reduction(+:rem2) num_threads(T)
#endif
    for (int64_t j = 0; j < N; ++j) rem2 += v[j] * v[j];
    // Prune collinear / near-constant columns cleanly
    if (rem2 > 1e-10) {
      double inv_r = 1.0 / std::sqrt(rem2);
#ifdef _OPENMP
      #pragma omp parallel for num_threads(T)
#endif
      for (int64_t j = 0; j < N; ++j) v[j] *= inv_r;
      cols.push_back(std::move(v));
    }
  }

  int r_eff = static_cast<int>(cols.size());
  Q_out.resize(static_cast<size_t>(N) * r_eff);
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int64_t j = 0; j < N; ++j) {
    float* qrow = &Q_out[static_cast<size_t>(j) * r_eff];
    for (int r = 0; r < r_eff; ++r) qrow[r] = static_cast<float>(cols[r][j]);
  }
  return r_eff;
}

} // namespace fastsc

#endif // FASTSC_COMMON_H
