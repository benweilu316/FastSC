// ============================================================================
// FastSC v3.0 — Parallel Exact Jaccard SNN Graph + Parallel Exact scIB LISI
// ============================================================================

#include "fastsc_common.h"

using namespace Rcpp;
using namespace fastsc;

// ============================================================================
// 1. OpenMP Exact Jaccard SNN Graph Builder from KNN index matrix
// ============================================================================
// [[Rcpp::export]]
List fast_snn_from_knn_cpp(const IntegerMatrix& knn_idx,
                           double prune_snn = 1.0 / 15.0,
                           int n_threads = 24) {
  int N = knn_idx.nrow();
  int K = knn_idx.ncol();
  if (N <= 0 || K <= 0) stop("Empty knn_idx");

  int T = effective_threads(n_threads);
  std::vector<int> nn(static_cast<size_t>(N) * K);
  const int* kptr = knn_idx.begin();
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int i = 0; i < N; ++i) {
    int* row = &nn[static_cast<size_t>(i) * K];
    for (int j = 0; j < K; ++j) {
      row[j] = kptr[static_cast<size_t>(j) * N + i] - 1;
    }
  }

  std::vector<int64_t> rev_cnt(N + 1, 0);
  for (size_t idx = 0; idx < nn.size(); ++idx) {
    int v = nn[idx];
    if (v >= 0 && v < N) rev_cnt[v + 1]++;
  }
  for (int i = 0; i < N; ++i) rev_cnt[i + 1] += rev_cnt[i];
  std::vector<int> rev_nodes(rev_cnt[N]);
  std::vector<int64_t> cursor = rev_cnt;
  for (int u = 0; u < N; ++u) {
    const int* row = &nn[static_cast<size_t>(u) * K];
    for (int j = 0; j < K; ++j) {
      int v = row[j];
      if (v >= 0 && v < N) rev_nodes[cursor[v]++] = u;
    }
  }

  std::vector<std::vector<int>>    t_from(T), t_to(T);
  std::vector<std::vector<double>> t_wt(T);

#ifdef _OPENMP
  #pragma omp parallel num_threads(T)
#endif
  {
    int tid = current_thread_id();
    auto& vf = t_from[tid];
    auto& vt = t_to[tid];
    auto& vw = t_wt[tid];
    size_t est = static_cast<size_t>(N) * K / static_cast<size_t>(T) + 64;
    vf.reserve(est);
    vt.reserve(est);
    vw.reserve(est);

    std::vector<int> stamp(N, -1);
    std::vector<int> cnt(N, 0);
    std::vector<int> touched;
    touched.reserve(1024);

#ifdef _OPENMP
    #pragma omp for schedule(dynamic, 256)
#endif
    for (int u = 0; u < N; ++u) {
      touched.clear();
      const int* u_nn = &nn[static_cast<size_t>(u) * K];
      for (int a = 0; a < K; ++a) {
        int nb = u_nn[a];
        if (nb < 0 || nb >= N) continue;
        int64_t rs = rev_cnt[nb], re = rev_cnt[nb + 1];
        for (int64_t r = rs; r < re; ++r) {
          int w = rev_nodes[r];
          if (w <= u) continue;
          if (stamp[w] != u) {
            stamp[w] = u;
            cnt[w] = 1;
            touched.push_back(w);
          } else {
            cnt[w]++;
          }
        }
      }
      for (int w : touched) {
        int shared = cnt[w];
        double jacc = static_cast<double>(shared) / static_cast<double>(2 * K - shared);
        if (jacc >= prune_snn) {
          vf.push_back(u + 1);
          vt.push_back(w + 1);
          vw.push_back(jacc);
        }
      }
    }
  }

  size_t total_edges = 0;
  for (int t = 0; t < T; ++t) total_edges += t_from[t].size();

  IntegerVector out_from(total_edges), out_to(total_edges);
  NumericVector out_wt(total_edges);
  size_t off = 0;
  for (int t = 0; t < T; ++t) {
    size_t sz = t_from[t].size();
    if (sz > 0) {
      std::memcpy(out_from.begin() + off, t_from[t].data(), sz * sizeof(int));
      std::memcpy(out_to.begin()   + off, t_to[t].data(),   sz * sizeof(int));
      std::memcpy(out_wt.begin()   + off, t_wt[t].data(),   sz * sizeof(double));
      off += sz;
    }
  }

  return List::create(
    _["from"]    = out_from,
    _["to"]      = out_to,
    _["weight"]  = out_wt,
    _["n_edges"] = static_cast<double>(total_edges)
  );
}

// ============================================================================
// 2. OpenMP Exact scIB Local Inverse Simpson's Index (iLISI / cLISI)
//    Exact Gaussian perplexity bisection matching Korsunsky et al. (2019) LISI!
// ============================================================================
// [[Rcpp::export]]
NumericVector fast_lisi_cpp(const IntegerMatrix& knn_idx,   // N x K (1-based)
                            const NumericMatrix& knn_dist,  // N x K (Euclidean distances)
                            const IntegerVector& label_id1, // length N (1..L)
                            int n_labels,
                            double perplexity = 30.0,
                            int n_threads = 24) {
  int N = knn_idx.nrow();
  int K = knn_idx.ncol();
  if (knn_dist.nrow() != N || knn_dist.ncol() != K) stop("knn_dist dimension mismatch");
  if (label_id1.size() != N) stop("label_id1 length mismatch");
  if (n_labels < 1) stop("n_labels must be >= 1");

  const int* idx_ptr = knn_idx.begin();
  const double* dst_ptr = knn_dist.begin();
  const int* lab_ptr = label_id1.begin();

  int T = effective_threads(n_threads);
  NumericVector lisi_out(N);
  double* out_ptr = lisi_out.begin();
  double target_H = std::log(std::max(1.01, std::min(perplexity, static_cast<double>(K) - 1.0)));

#ifdef _OPENMP
  #pragma omp parallel num_threads(T)
#endif
  {
    std::vector<double> d_row(K), p_row(K), class_p(n_labels, 0.0);
    std::vector<int> l_row(K), used_cls;
    used_cls.reserve(K);

#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (int i = 0; i < N; ++i) {
      int n_valid = 0;
      for (int j = 0; j < K; ++j) {
        int nb = idx_ptr[static_cast<size_t>(j) * N + i] - 1;
        if (nb == i || nb < 0 || nb >= N) continue; // exclude self like official LISI
        double d = dst_ptr[static_cast<size_t>(j) * N + i];
        int lb = lab_ptr[nb] - 1;
        if (lb < 0 || lb >= n_labels) continue;
        d_row[n_valid] = d;
        l_row[n_valid] = lb;
        n_valid++;
      }
      if (n_valid == 0) {
        out_ptr[i] = 1.0;
        continue;
      }

      // Binary search for Gaussian kernel precision beta matching target perplexity
      double beta = 1.0, beta_min = -1.0, beta_max = -1.0;
      double H = 0.0;
      for (int it = 0; it < 50; ++it) {
        double dmin = d_row[0];
        for (int j = 1; j < n_valid; ++j) if (d_row[j] < dmin) dmin = d_row[j];
        double sum_p = 0.0;
        double sum_dp = 0.0;
        for (int j = 0; j < n_valid; ++j) {
          double dd = d_row[j] - dmin;
          double e = std::exp(-dd * beta);
          p_row[j] = e;
          sum_p += e;
          sum_dp += dd * e;
        }
        if (sum_p <= 1e-300) {
          H = 0.0;
        } else {
          H = std::log(sum_p) + beta * (sum_dp / sum_p);
        }
        double H_diff = H - target_H;
        if (std::abs(H_diff) < 1e-5) break;
        if (H_diff > 0.0) {
          beta_min = beta;
          beta = (beta_max < 0.0) ? (beta * 2.0) : (0.5 * (beta + beta_max));
        } else {
          beta_max = beta;
          beta = (beta_min < 0.0) ? (beta * 0.5) : (0.5 * (beta + beta_min));
        }
      }

      // Normalize weights and compute inverse Simpson's index
      double dmin = d_row[0];
      for (int j = 1; j < n_valid; ++j) if (d_row[j] < dmin) dmin = d_row[j];
      double sum_p = 0.0;
      for (int j = 0; j < n_valid; ++j) {
        p_row[j] = std::exp(-(d_row[j] - dmin) * beta);
        sum_p += p_row[j];
      }
      double inv_sp = (sum_p > 1e-300) ? (1.0 / sum_p) : (1.0 / static_cast<double>(n_valid));

      used_cls.clear();
      for (int j = 0; j < n_valid; ++j) {
        int lb = l_row[j];
        if (class_p[lb] == 0.0) used_cls.push_back(lb);
        class_p[lb] += (sum_p > 1e-300) ? (p_row[j] * inv_sp) : inv_sp;
      }
      double simpson = 0.0;
      for (int lb : used_cls) {
        simpson += class_p[lb] * class_p[lb];
        class_p[lb] = 0.0;
      }
      out_ptr[i] = (simpson > 1e-18) ? (1.0 / simpson) : 1.0;
    }
  }
  return lisi_out;
}
