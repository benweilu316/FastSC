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
#include <cstdio>
#include <string>
#include <atomic>
#include <chrono>
#include <random>
#if defined(__unix__) || defined(__APPLE__)
#include <unistd.h>
#endif

namespace fastsc {

// Equal triangle counts alone do not prove symmetry. For sorted CSC, scan
// each transpose column once. The caller has already counted positive edges.
inline bool mirrored_positive_edges(int n, const int* p, const int* i, const double* x) {
  std::vector<int> cursor(p, p + n);
  for (int col = 0; col < n; ++col) {
    for (int k = p[col]; k < p[col + 1] && i[k] < col; ++k) {
      if (!(x[k] > 0.0) || !std::isfinite(x[k])) continue;
      const int row = i[k];
      int& pos = cursor[row];
      while (pos < p[row + 1] && i[pos] < col) ++pos;
      if (pos == p[row + 1] || i[pos] != col || x[pos] != x[k]) return false;
      ++pos;
    }
  }
  return true;
}

// Format byte count into compact human-readable string (e.g. "3.77 GB", "512.0 MB")
inline std::string format_bytes(double b) {
  char buf[48];
  if (b >= 1073741824.0) {
    std::snprintf(buf, sizeof(buf), "%.2f GB", b / 1073741824.0);
  } else if (b >= 1048576.0) {
    std::snprintf(buf, sizeof(buf), "%.1f MB", b / 1048576.0);
  } else if (b >= 1024.0) {
    std::snprintf(buf, sizeof(buf), "%.1f KB", b / 1024.0);
  } else {
    std::snprintf(buf, sizeof(buf), "%.0f B", b);
  }
  return std::string(buf);
}

// Detect whether R session is interactive() (called ONCE on R main thread before OpenMP)
inline bool r_session_is_interactive() {
  SEXP call = PROTECT(Rf_lang1(Rf_install("interactive")));
  SEXP res  = PROTECT(Rf_eval(call, R_BaseEnv));
  bool is_int = (TYPEOF(res) == LGLSXP && Rf_length(res) == 1 && LOGICAL(res)[0] == TRUE);
  UNPROTECT(2);
  return is_int;
}

inline bool stdout_is_tty() {
#if defined(__unix__) || defined(__APPLE__)
  return isatty(STDOUT_FILENO) == 1;
#else
  return false;
#endif
}

// ============================================================================
// FastSC v3.3.1 — Lock-Free, OpenMP-Safe Dual-Mode Console Progress Bar
//   * Interactive RStudio Console / TTY: smooth in-place `\r` refresh (>=150ms)
//     with zero trailing garbage, elapsed time, throughput & ETA.
//   * Non-interactive redirected log (Rscript > file.log with fastsc.progress=TRUE):
//     clean newline milestone lines (every 20% or >= 4s) with zero `\r` clutter.
//   * Strict OpenMP / R-API safety guarantee (v3.3.1 P0 fix):
//     - Worker threads (including thread 0 inside `#pragma omp parallel`) ONLY
//       touch `std::atomic<int64_t>` via `noexcept add()`.
//     - `Rprintf()` / `R_FlushConsole()` (which internally invoke
//       `R_CheckUserInterrupt()` every 100 calls in R's `printutils.c`) are NEVER
//       called inside OpenMP regions or destructors — ONLY via `set()`,
//       `render_current()`, or `finish()` on the R main thread at serial sync points!
// ============================================================================
class FastSCProgress {
public:
  FastSCProgress(const std::string& label,
                 int64_t total,
                 bool enabled,
                 bool is_bytes = false,
                 const std::string& unit_label = "",
                 int min_delay_ms = 150,
                 bool force_finish_line = false)
    : label_(label),
      total_(total),
      enabled_(enabled),
      is_bytes_(is_bytes),
      unit_label_(unit_label),
      min_delay_ms_(min_delay_ms),
      force_finish_(force_finish_line),
      cr_mode_(false),
      shown_(false),
      finished_(false),
      last_len_(0),
      last_log_pct_(-1),
      done_(0) {
    if (enabled_) {
      cr_mode_ = r_session_is_interactive() || stdout_is_tty();
      start_tp_ = std::chrono::steady_clock::now();
      last_tp_  = start_tp_;
    }
  }

  // Destructor must NEVER invoke Rprintf/R_FlushConsole (longjmp during unwind = UB)
  ~FastSCProgress() noexcept = default;

  // Thread-safe noexcept atomic increment ONLY (100% safe inside #pragma omp parallel!)
  inline void add(int64_t delta, const char* detail = nullptr) noexcept {
    (void)detail;
    if (!enabled_) return;
    done_.fetch_add(delta, std::memory_order_relaxed);
  }

  // Serial-point render of current atomic counter (call ONLY on R main thread
  // OUTSIDE OpenMP parallel regions and when no background thread holds R pointers!)
  inline void render_current(const char* detail = nullptr, bool do_check_interrupt = true) {
    if (do_check_interrupt) Rcpp::checkUserInterrupt();
    if (!enabled_) return;
    maybe_render(done_.load(std::memory_order_relaxed), detail);
  }

  // Serial-point update (call ONLY outside OpenMP regions; optionally checks R interrupt)
  inline void set(int64_t cur, const char* detail = nullptr, bool do_check_interrupt = true) {
    if (do_check_interrupt) Rcpp::checkUserInterrupt();
    if (!enabled_) return;
    done_.store(cur, std::memory_order_relaxed);
    maybe_render(cur, detail);
  }

  inline void set_total(int64_t new_total) {
    total_ = new_total;
  }

  // Call ONLY on main thread outside OpenMP parallel regions
  inline void finish(const char* summary = nullptr) {
    if (!enabled_ || finished_) return;
    finished_ = true;
    auto now = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(now - start_tp_).count();
    if (!shown_ && !force_finish_ && elapsed * 1000.0 < static_cast<double>(min_delay_ms_)) {
      return;
    }
    int64_t cur = (total_ > 0) ? total_ : done_.load(std::memory_order_relaxed);
    render_line(cur, elapsed, true, summary);
  }

private:
  void maybe_render(int64_t cur, const char* detail) {
    auto now = std::chrono::steady_clock::now();
    double since_start_ms = std::chrono::duration<double, std::milli>(now - start_tp_).count();
    if (!shown_ && since_start_ms < static_cast<double>(min_delay_ms_)) return;

    double since_last_ms = std::chrono::duration<double, std::milli>(now - last_tp_).count();
    if (cr_mode_) {
      if (shown_ && since_last_ms < 150.0) return;
    } else {
      // Non-TTY log mode: emit clean newline milestones every 20% or >= 4 seconds
      int pct = (total_ > 0) ? static_cast<int>(std::min<int64_t>(99, (cur * 100) / total_)) : -1;
      bool milestone = (pct >= 0 && (pct / 20) > (last_log_pct_ / 20)) || (since_last_ms >= 4000.0);
      if (shown_ && !milestone) return;
      if (pct >= 0) last_log_pct_ = pct;
    }
    last_tp_ = now;
    render_line(cur, since_start_ms / 1000.0, false, detail);
  }

  void render_line(int64_t cur, double elapsed, bool is_final, const char* extra) {
    static constexpr int BAR_W = 20;
    char bar[BAR_W + 1];
    double frac = 0.0;
    if (total_ > 0) {
      frac = is_final ? 1.0 : std::max(0.0, std::min(1.0, static_cast<double>(cur) / static_cast<double>(total_)));
      int filled = static_cast<int>(std::round(frac * BAR_W));
      for (int i = 0; i < BAR_W; ++i) {
        if (i < filled) bar[i] = '=';
        else if (i == filled && !is_final) bar[i] = '>';
        else bar[i] = ' ';
      }
    } else if (is_final) {
      for (int i = 0; i < BAR_W; ++i) bar[i] = '=';
    } else {
      // Streaming unknown-total sliding pulse bar
      int pos = static_cast<int>(elapsed * 6.0) % (BAR_W - 4);
      for (int i = 0; i < BAR_W; ++i) {
        bar[i] = (i >= pos && i < pos + 4) ? '=' : ' ';
      }
    }
    bar[BAR_W] = '\0';

    std::string line;
    line.reserve(160);
    char hdr[96];
    if (total_ > 0 || is_final) {
      int pct = is_final ? 100 : static_cast<int>(std::min(99.0, std::floor(frac * 100.0)));
      std::snprintf(hdr, sizeof(hdr), "[FastSC::%s] [%s] %3d%%", label_.c_str(), bar, pct);
    } else {
      std::snprintf(hdr, sizeof(hdr), "[FastSC::%s] [%s]  ...", label_.c_str(), bar);
    }
    line += hdr;

    if (extra != nullptr && extra[0] != '\0') {
      line += " | ";
      line += extra;
    } else if (is_bytes_) {
      line += " | ";
      if (total_ > 0 && !is_final) {
        line += format_bytes(static_cast<double>(cur)) + "/" + format_bytes(static_cast<double>(total_));
      } else {
        line += format_bytes(static_cast<double>(cur));
      }
      if (elapsed > 0.05 && cur > 0) {
        double mbps = (static_cast<double>(cur) / 1048576.0) / elapsed;
        char sp[40];
        if (mbps >= 1000.0) std::snprintf(sp, sizeof(sp), " | %.2f GB/s", mbps / 1024.0);
        else std::snprintf(sp, sizeof(sp), " | %.0f MB/s", mbps);
        line += sp;
      }
    } else if (total_ > 0) {
      char cnt[80];
      if (!unit_label_.empty()) {
        std::snprintf(cnt, sizeof(cnt), " | %lld/%lld %s",
                      static_cast<long long>(std::min(cur, total_)),
                      static_cast<long long>(total_), unit_label_.c_str());
      } else {
        std::snprintf(cnt, sizeof(cnt), " | %lld/%lld",
                      static_cast<long long>(std::min(cur, total_)),
                      static_cast<long long>(total_));
      }
      line += cnt;
    }

    char tm[64];
    if (!is_final && total_ > 0 && frac > 0.02 && frac < 0.995 && elapsed >= 0.3) {
      double eta = elapsed * (1.0 - frac) / frac;
      std::snprintf(tm, sizeof(tm), " | %.1fs (ETA %.1fs)", elapsed, eta);
    } else {
      std::snprintf(tm, sizeof(tm), " | %.1fs", elapsed);
    }
    line += tm;

    if (cr_mode_) {
      size_t cur_len = line.size();
      if (cur_len < last_len_) {
        line.append(last_len_ - cur_len, ' ');
      }
      last_len_ = cur_len;
      if (is_final) {
        Rprintf("\r%s\n", line.c_str());
      } else {
        Rprintf("\r%s", line.c_str());
      }
    } else {
      Rprintf("%s\n", line.c_str());
    }
    R_FlushConsole();
    shown_ = true;
  }

  std::string label_;
  int64_t total_;
  bool enabled_;
  bool is_bytes_;
  std::string unit_label_;
  int min_delay_ms_;
  bool force_finish_;
  bool cr_mode_;
  bool shown_;
  bool finished_;
  size_t last_len_;
  int last_log_pct_;
  std::atomic<int64_t> done_;
  std::chrono::steady_clock::time_point start_tp_;
  std::chrono::steady_clock::time_point last_tp_;
};

// Portable OpenMP thread count helper
// Respects explicit per-call n_threads, hardware procs, and OMP_THREAD_LIMIT.
inline int effective_threads(int n_threads) {
#ifdef _OPENMP
  int procs = std::max(1, omp_get_num_procs());
  int lim   = omp_get_thread_limit();
  int hw_max = (lim > 0 && lim < procs) ? lim : procs;
  if (n_threads <= 0) {
    int def_t = std::max(1, omp_get_max_threads());
    return std::max(1, std::min(def_t, hw_max));
  }
  return std::max(1, std::min(n_threads, hw_max));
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

// Exception-safe RAII guard for OpenBLAS thread count restoration
struct BlasThreadGuard {
  int prev;
  explicit BlasThreadGuard(int n) noexcept : prev(save_and_set_blas_threads(n)) {}
  ~BlasThreadGuard() noexcept { save_and_set_blas_threads(prev); }
  BlasThreadGuard(const BlasThreadGuard&) = delete;
  BlasThreadGuard& operator=(const BlasThreadGuard&) = delete;
};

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
    if (dims.size() < 2 || dims[0] < 0 || dims[1] < 0) {
      Rcpp::stop("Invalid dgCMatrix Dim slot in counts_list");
    }
    if (G_out < 0) {
      G_out = dims[0];
    } else if (dims[0] != G_out) {
      Rcpp::stop("Row count mismatch across sparse count layers");
    }
    Rcpp::IntegerVector i_vec = mat.slot("i");
    Rcpp::IntegerVector p_vec = mat.slot("p");
    Rcpp::NumericVector x_vec = mat.slot("x");
    if (p_vec.size() != dims[1] + 1) {
      Rcpp::stop("Corrupt dgCMatrix: length(p) != ncol + 1");
    }
    if (i_vec.size() != x_vec.size()) {
      Rcpp::stop("Corrupt dgCMatrix: length(i) != length(x)");
    }
    if (p_vec[0] != 0 || p_vec[dims[1]] != i_vec.size()) {
      Rcpp::stop("Corrupt dgCMatrix: p endpoints do not match nnz");
    }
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
  if (std::isnan(abs_z)) {
    p_out = NA_REAL;
    log10_p_out = NA_REAL;
    return;
  }
  if (std::isinf(abs_z)) {
    if (abs_z > 0.0) {
      p_out = 0.0;
      log10_p_out = R_NegInf;
    } else {
      p_out = 1.0;
      log10_p_out = 0.0;
    }
    return;
  }
  if (abs_z <= 0.0) {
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
// When strict = true, returns false on rank-deficient/non-SPD matrices instead of clamping jitter.
inline bool tiny_chol_upper(const std::vector<double>& G, int L, std::vector<double>& R,
                            bool strict = false) {
  R.assign(static_cast<size_t>(L) * L, 0.0);
  double max_diag = 0.0;
  for (int i = 0; i < L; ++i) {
    double d = G[static_cast<size_t>(i) * L + i];
    if (!std::isfinite(d)) return false;
    max_diag = std::max(max_diag, d);
  }
  if (strict && max_diag <= 0.0) return false;
  double jitter = std::max(1e-30, max_diag * 1e-14);
  for (int i = 0; i < L; ++i) {
    for (int j = i; j < L; ++j) {
      double s = G[static_cast<size_t>(i) * L + j];
      for (int k = 0; k < i; ++k) {
        s -= R[static_cast<size_t>(k) * L + i] * R[static_cast<size_t>(k) * L + j];
      }
      if (i == j) {
        if (!std::isfinite(s) || s <= jitter) {
          if (strict) return false;
          s = jitter;
        }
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
// Falls back to exact double-precision Householder QR (arma::qr_econ) if Gram is rank-deficient
// or L > N, preventing 1e7 jitter amplification on ill-conditioned inputs.
inline void cholqr2_rows_inplace(std::vector<float>& Z, int64_t N, int L, int T,
                                 std::vector<double>* R_out = nullptr) {
  if (L <= 0 || N <= 0) return;

  auto householder_fallback = [&]() {
    int64_t K = std::min<int64_t>(N, L);
    arma::mat A(static_cast<arma::uword>(N), static_cast<arma::uword>(L), arma::fill::zeros);
    for (int64_t j = 0; j < N; ++j) {
      const float* zr = &Z[static_cast<size_t>(j) * L];
      for (int c = 0; c < L; ++c) A(static_cast<arma::uword>(j), static_cast<arma::uword>(c)) = static_cast<double>(zr[c]);
    }
    arma::mat Q_arm, R_arm;
    bool qr_ok = arma::qr_econ(Q_arm, R_arm, A);
    if (!qr_ok) {
      // Zero-safe last resort
      std::fill(Z.begin(), Z.end(), 0.0f);
      if (R_out != nullptr) R_out->assign(static_cast<size_t>(L) * L, 0.0);
      return;
    }
    for (int64_t j = 0; j < N; ++j) {
      float* zr = &Z[static_cast<size_t>(j) * L];
      for (int c = 0; c < L; ++c) {
        zr[c] = (c < K && static_cast<arma::uword>(c) < Q_arm.n_cols)
          ? static_cast<float>(Q_arm(static_cast<arma::uword>(j), static_cast<arma::uword>(c)))
          : 0.0f;
      }
    }
    if (R_out != nullptr) {
      R_out->assign(static_cast<size_t>(L) * L, 0.0);
      for (arma::uword i = 0; i < R_arm.n_rows && i < static_cast<arma::uword>(L); ++i) {
        for (arma::uword c = 0; c < R_arm.n_cols && c < static_cast<arma::uword>(L); ++c) {
          (*R_out)[static_cast<size_t>(i) * L + c] = R_arm(i, c);
        }
      }
    }
  };

  if (static_cast<int64_t>(L) > N) {
    householder_fallback();
    return;
  }

  std::vector<double> R_tot(static_cast<size_t>(L) * L, 0.0);
  for (int i = 0; i < L; ++i) R_tot[static_cast<size_t>(i) * L + i] = 1.0;

  // Backup initial Z in case pass 0 fails strict Cholesky so Householder gets unmodified input
  std::vector<float> Z_backup;
  bool chol_ok = true;

  for (int pass = 0; pass < 2; ++pass) {
    std::vector<std::vector<double>> G_loc(T, std::vector<double>(static_cast<size_t>(L) * L, 0.0));
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      int tid = current_thread_id();
      if (tid < T) {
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
    if (!tiny_chol_upper(G, L, R_step, /*strict=*/true)) {
      chol_ok = false;
      break;
    }
    if (pass == 0 && R_out != nullptr) {
      Z_backup = Z;
    }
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

  if (!chol_ok) {
    if (!Z_backup.empty()) Z = std::move(Z_backup);
    householder_fallback();
    return;
  }
  if (R_out != nullptr) *R_out = std::move(R_tot);
}

// Orthonormalize an N x P double matrix via two-pass Modified Gram-Schmidt with rank pruning
// Double-precision overload (avoids catastrophic cancellation in FWL near-collinear regression)
inline int orthonormalize_covariates(const Rcpp::NumericMatrix& cov_mat,
                                     int64_t N,
                                     int T,
                                     std::vector<double>& Q_out) {
  int P = cov_mat.ncol();
  if (P <= 0) {
    Q_out.clear();
    return 0;
  }
  int M = P + 1;
  std::vector<std::vector<double>> cols;
  cols.reserve(M);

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
    double* qrow = &Q_out[static_cast<size_t>(j) * r_eff];
    for (int r = 0; r < r_eff; ++r) qrow[r] = cols[r][j];
  }
  return r_eff;
}

// Legacy float overload delegating to exact double-precision MGS
inline int orthonormalize_covariates(const Rcpp::NumericMatrix& cov_mat,
                                     int64_t N,
                                     int T,
                                     std::vector<float>& Q_out) {
  std::vector<double> Qd;
  int r_eff = orthonormalize_covariates(cov_mat, N, T, Qd);
  Q_out.resize(Qd.size());
  for (size_t i = 0; i < Qd.size(); ++i) Q_out[i] = static_cast<float>(Qd[i]);
  return r_eff;
}

} // namespace fastsc

#endif // FASTSC_COMMON_H
