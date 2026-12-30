// ============================================================================
// FastSC v3.3.1 — Parallel Exact Jaccard SNN Graph, Multi-Label scIB LISI,
// Zero-Copy Shared-CSR Louvain, Exact Seurat GroupSingletons & Full Matrix Hash
// ============================================================================

#include "fastsc_common.h"
#include <utility>

using namespace Rcpp;
using namespace fastsc;

// ============================================================================
// 1. OpenMP Exact Jaccard SNN Graph Builder from KNN index matrix
//    v3.3.1: Safe NA_INTEGER checks before subtracting 1, deduplicates per-row
//    neighbors and computes exact Jaccard with true set sizes (P1-22)
// ============================================================================
// [[Rcpp::export]]
List fast_snn_from_knn_cpp(const IntegerMatrix& knn_idx,
                           double prune_snn = 1.0 / 15.0,
                           int n_threads = 24,
                           bool show_progress = false) {
  int N = knn_idx.nrow();
  int K = knn_idx.ncol();
  if (N <= 0 || K <= 0) stop("Empty knn_idx");

  int T = effective_threads(n_threads);
  const int* kptr = knn_idx.begin();

  // Deduplicate valid neighbors per row (0-based) and store true neighbor degrees
  std::vector<int> nn_dedup(static_cast<size_t>(N) * K, -1);
  std::vector<int> row_deg(N, 0);
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int i = 0; i < N; ++i) {
    int* row = &nn_dedup[static_cast<size_t>(i) * K];
    int deg = 0;
    for (int j = 0; j < K; ++j) {
      int raw = kptr[static_cast<size_t>(j) * N + i];
      if (raw == NA_INTEGER || raw < 1 || raw > N) continue;
      row[deg++] = raw - 1;
    }
    if (deg > 1) {
      std::sort(row, row + deg);
      deg = static_cast<int>(std::unique(row, row + deg) - row);
    }
    row_deg[i] = deg;
  }

  std::vector<int64_t> rev_cnt(N + 1, 0);
  for (int u = 0; u < N; ++u) {
    const int* row = &nn_dedup[static_cast<size_t>(u) * K];
    int deg = row_deg[u];
    for (int j = 0; j < deg; ++j) {
      rev_cnt[row[j] + 1]++;
    }
  }
  for (int i = 0; i < N; ++i) rev_cnt[i + 1] += rev_cnt[i];
  std::vector<int> rev_nodes(rev_cnt[N]);
  std::vector<int64_t> cursor = rev_cnt;
  for (int u = 0; u < N; ++u) {
    const int* row = &nn_dedup[static_cast<size_t>(u) * K];
    int deg = row_deg[u];
    for (int j = 0; j < deg; ++j) {
      rev_nodes[cursor[row[j]]++] = u;
    }
  }

  std::vector<std::vector<int>>    t_from(T), t_to(T);
  std::vector<std::vector<double>> t_wt(T);
  FastSCProgress prog("SNN", N, show_progress, false, "cells", 150, N >= 10000);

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
    int local_done = 0;

#ifdef _OPENMP
    // Thread buffers are concatenated by thread id. Keep rows in global order.
    #pragma omp for schedule(static)
#endif
    for (int u = 0; u < N; ++u) {
      int deg_u = row_deg[u];
      if (deg_u == 0) {
        if (++local_done >= 512) { prog.add(local_done); local_done = 0; }
        continue;
      }
      touched.clear();
      const int* u_nn = &nn_dedup[static_cast<size_t>(u) * K];
      for (int a = 0; a < deg_u; ++a) {
        int nb = u_nn[a];
        int64_t rs = rev_cnt[nb], re = rev_cnt[nb + 1];
        // rev_nodes[rs..re) is strictly increasing in u; binary search skips w <= u
        const int* it = std::upper_bound(rev_nodes.data() + rs, rev_nodes.data() + re, u);
        for (const int* ptr = it; ptr < rev_nodes.data() + re; ++ptr) {
          int w = *ptr;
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
        int denom = deg_u + row_deg[w] - shared;
        double jacc = (denom > 0) ? (static_cast<double>(shared) / static_cast<double>(denom)) : 0.0;
        if (jacc >= prune_snn) {
          vf.push_back(u + 1);
          vt.push_back(w + 1);
          vw.push_back(jacc);
        }
      }
      if (++local_done >= 512) {
        prog.add(local_done);
        local_done = 0;
      }
    }
    if (local_done > 0) prog.add(local_done);
  }

  size_t total_edges = 0;
  for (int t = 0; t < T; ++t) total_edges += t_from[t].size();
  {
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%d cells, %zu edges", N, total_edges);
    prog.finish(sum_buf);
  }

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
// 2. OpenMP Exact scIB Local Inverse Simpson's Index (Single & Multi-Label)
//    v3.3.1: Returns NA_REAL when no valid non-NA neighbor exists (P1-23),
//    safe NA_INTEGER checks, deduplicates neighbors, computes dmin once,
//    and shares perplexity bisection across multiple labels (fast_lisi_multi_cpp)
// ============================================================================
namespace {

inline void compute_gaussian_weights(const double* d_row,
                                     int n_valid,
                                     double target_H,
                                     std::vector<double>& dd_row,
                                     std::vector<double>& w_row) {
  if (n_valid <= 0) return;
  if (n_valid == 1) {
    w_row[0] = 1.0;
    return;
  }
  double dmin = d_row[0];
  for (int j = 1; j < n_valid; ++j) {
    if (d_row[j] < dmin) dmin = d_row[j];
  }
  for (int j = 0; j < n_valid; ++j) {
    dd_row[j] = d_row[j] - dmin;
  }

  double beta = 1.0, beta_min = -1.0, beta_max = -1.0;
  double sum_p = 0.0;
  bool converged = false;

  for (int it = 0; it < 50; ++it) {
    sum_p = 0.0;
    double sum_dp = 0.0;
    for (int j = 0; j < n_valid; ++j) {
      double dd = dd_row[j];
      double e = std::exp(-dd * beta);
      w_row[j] = e;
      sum_p += e;
      sum_dp += dd * e;
    }
    double H = (sum_p <= 1e-300) ? 0.0 : (std::log(sum_p) + beta * (sum_dp / sum_p));
    double H_diff = H - target_H;
    if (std::abs(H_diff) < 1e-5) {
      converged = true;
      break;
    }
    if (H_diff > 0.0) {
      beta_min = beta;
      beta = (beta_max < 0.0) ? (beta * 2.0) : (0.5 * (beta + beta_max));
    } else {
      beta_max = beta;
      beta = (beta_min < 0.0) ? (beta * 0.5) : (0.5 * (beta + beta_min));
    }
  }

  if (!converged) {
    sum_p = 0.0;
    for (int j = 0; j < n_valid; ++j) {
      double e = std::exp(-dd_row[j] * beta);
      w_row[j] = e;
      sum_p += e;
    }
  }

  if (sum_p > 1e-300) {
    double inv_sp = 1.0 / sum_p;
    for (int j = 0; j < n_valid; ++j) w_row[j] *= inv_sp;
  } else {
    double inv_n = 1.0 / static_cast<double>(n_valid);
    for (int j = 0; j < n_valid; ++j) w_row[j] = inv_n;
  }
}

inline double simpson_from_weights(const double* w_row,
                                   const int* l_row,
                                   int n_valid,
                                   std::vector<double>& class_p,
                                   std::vector<int>& used_cls) {
  used_cls.clear();
  for (int j = 0; j < n_valid; ++j) {
    int lb = l_row[j];
    if (class_p[lb] == 0.0) used_cls.push_back(lb);
    class_p[lb] += w_row[j];
  }
  double simpson = 0.0;
  for (int lb : used_cls) {
    simpson += class_p[lb] * class_p[lb];
    class_p[lb] = 0.0;
  }
  return (simpson > 1e-18) ? (1.0 / simpson) : 1.0;
}

} // anonymous namespace

// [[Rcpp::export]]
NumericVector fast_lisi_cpp(const IntegerMatrix& knn_idx,   // N x K (1-based)
                            const NumericMatrix& knn_dist,  // N x K (Euclidean distances)
                            const IntegerVector& label_id1, // length N (1..L, 0/NA = missing)
                            int n_labels,
                            double perplexity = 30.0,
                            int n_threads = 24) {
  int N = knn_idx.nrow();
  int K = knn_idx.ncol();
  if (knn_dist.nrow() != N || knn_dist.ncol() != K) stop("knn_dist dimension mismatch");
  if (label_id1.size() != N) stop("label_id1 length mismatch");
  if (n_labels < 1) stop("n_labels must be >= 1");
  if (!std::isfinite(perplexity) || perplexity <= 1.0) stop("perplexity must be finite and > 1");

  const int* idx_ptr = knn_idx.begin();
  const double* dst_ptr = knn_dist.begin();
  const int* lab_ptr = label_id1.begin();

  int T = effective_threads(n_threads);
  NumericVector lisi_out(N);
  double* out_ptr = lisi_out.begin();
  double target_H = std::log(std::max(1.01, std::min(perplexity, std::max(1.01, static_cast<double>(K) - 1.0))));

#ifdef _OPENMP
  #pragma omp parallel num_threads(T)
#endif
  {
    std::vector<double> d_row(K), dd_row(K), w_row(K), class_p(n_labels, 0.0);
    std::vector<int> l_row(K), nb_seen(K), used_cls;
    used_cls.reserve(K);

#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (int i = 0; i < N; ++i) {
      int n_valid = 0;
      for (int j = 0; j < K; ++j) {
        int raw_nb = idx_ptr[static_cast<size_t>(j) * N + i];
        if (raw_nb == NA_INTEGER || raw_nb < 1 || raw_nb > N) continue;
        int nb = raw_nb - 1;
        if (nb == i) continue; // exclude self like official LISI
        double d = dst_ptr[static_cast<size_t>(j) * N + i];
        if (!std::isfinite(d) || d < 0.0) continue;
        int raw_lb = lab_ptr[nb];
        if (raw_lb == NA_INTEGER || raw_lb < 1 || raw_lb > n_labels) continue;
        // Deduplicate repeated neighbor indices
        bool dup = false;
        for (int u = 0; u < n_valid; ++u) {
          if (nb_seen[u] == nb) { dup = true; break; }
        }
        if (dup) continue;
        nb_seen[n_valid] = nb;
        d_row[n_valid] = d;
        l_row[n_valid] = raw_lb - 1;
        n_valid++;
      }
      if (n_valid == 0) {
        out_ptr[i] = NA_REAL;
        continue;
      }
      if (n_valid == 1) {
        out_ptr[i] = 1.0;
        continue;
      }
      compute_gaussian_weights(d_row.data(), n_valid, target_H, dd_row, w_row);
      out_ptr[i] = simpson_from_weights(w_row.data(), l_row.data(), n_valid, class_p, used_cls);
    }
  }
  return lisi_out;
}

// [[Rcpp::export]]
NumericMatrix fast_lisi_multi_cpp(const IntegerMatrix& knn_idx,
                                  const NumericMatrix& knn_dist,
                                  const IntegerMatrix& label_mat1,
                                  const IntegerVector& n_labels_vec,
                                  double perplexity = 30.0,
                                  int n_threads = 24) {
  int N = knn_idx.nrow();
  int K = knn_idx.ncol();
  int M = label_mat1.ncol();
  if (knn_dist.nrow() != N || knn_dist.ncol() != K) stop("knn_dist dimension mismatch");
  if (label_mat1.nrow() != N) stop("label_mat1 row count mismatch");
  if (n_labels_vec.size() != M) stop("n_labels_vec length mismatch");
  if (M < 1) stop("label_mat1 must have >= 1 column");
  if (!std::isfinite(perplexity) || perplexity <= 1.0) stop("perplexity must be finite and > 1");

  int max_labels = 1;
  for (int m = 0; m < M; ++m) {
    if (n_labels_vec[m] < 1) stop("n_labels_vec entries must be >= 1");
    if (n_labels_vec[m] > max_labels) max_labels = n_labels_vec[m];
  }

  const int* idx_ptr = knn_idx.begin();
  const double* dst_ptr = knn_dist.begin();
  const int* lmat_ptr = label_mat1.begin();
  const int* nl_ptr = n_labels_vec.begin();

  int T = effective_threads(n_threads);
  NumericMatrix out_mat(N, M);
  double* out_ptr = out_mat.begin();
  double target_H = std::log(std::max(1.01, std::min(perplexity, std::max(1.01, static_cast<double>(K) - 1.0))));

#ifdef _OPENMP
  #pragma omp parallel num_threads(T)
#endif
  {
    std::vector<int> nb_base(K), l_row(K), used_cls;
    std::vector<double> d_base(K), d_sub(K), dd_row(K), w_full(K), w_sub(K);
    std::vector<double> class_p(max_labels, 0.0);
    used_cls.reserve(K);

#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (int i = 0; i < N; ++i) {
      // Collect valid deduplicated non-self neighbors ONCE for all M label columns
      int n_nb = 0;
      for (int j = 0; j < K; ++j) {
        int raw_nb = idx_ptr[static_cast<size_t>(j) * N + i];
        if (raw_nb == NA_INTEGER || raw_nb < 1 || raw_nb > N) continue;
        int nb = raw_nb - 1;
        if (nb == i) continue;
        double d = dst_ptr[static_cast<size_t>(j) * N + i];
        if (!std::isfinite(d) || d < 0.0) continue;
        bool dup = false;
        for (int u = 0; u < n_nb; ++u) {
          if (nb_base[u] == nb) { dup = true; break; }
        }
        if (dup) continue;
        nb_base[n_nb] = nb;
        d_base[n_nb] = d;
        n_nb++;
      }

      if (n_nb == 0) {
        for (int m = 0; m < M; ++m) out_ptr[static_cast<size_t>(m) * N + i] = NA_REAL;
        continue;
      }

      bool full_weights_ready = false;

      for (int m = 0; m < M; ++m) {
        const int* lab_col = lmat_ptr + static_cast<size_t>(m) * N;
        int n_lab = nl_ptr[m];
        int n_valid = 0;
        bool all_present = true;
        for (int u = 0; u < n_nb; ++u) {
          int raw_lb = lab_col[nb_base[u]];
          if (raw_lb == NA_INTEGER || raw_lb < 1 || raw_lb > n_lab) {
            all_present = false;
          } else {
            l_row[n_valid] = raw_lb - 1;
            if (!all_present) d_sub[n_valid] = d_base[u];
            n_valid++;
          }
        }
        if (n_valid == 0) {
          out_ptr[static_cast<size_t>(m) * N + i] = NA_REAL;
          continue;
        }
        if (n_valid == 1) {
          out_ptr[static_cast<size_t>(m) * N + i] = 1.0;
          continue;
        }
        if (all_present) {
          // Shared single perplexity bisection across all complete label columns
          if (!full_weights_ready) {
            compute_gaussian_weights(d_base.data(), n_nb, target_H, dd_row, w_full);
            full_weights_ready = true;
          }
          out_ptr[static_cast<size_t>(m) * N + i] =
            simpson_from_weights(w_full.data(), l_row.data(), n_nb, class_p, used_cls);
        } else {
          // Partial NA pattern: re-gather exact valid distances for this label column
          int pos = 0;
          for (int u = 0; u < n_nb; ++u) {
            int raw_lb = lab_col[nb_base[u]];
            if (raw_lb != NA_INTEGER && raw_lb >= 1 && raw_lb <= n_lab) {
              d_sub[pos] = d_base[u];
              l_row[pos] = raw_lb - 1;
              pos++;
            }
          }
          compute_gaussian_weights(d_sub.data(), n_valid, target_H, dd_row, w_sub);
          out_ptr[static_cast<size_t>(m) * N + i] =
            simpson_from_weights(w_sub.data(), l_row.data(), n_valid, class_p, used_cls);
        }
      }
    }
  }
  return out_mat;
}

// ============================================================================
// 3. Exact Seurat 5.4.0 GroupSingletons Semantics (Average Connectivity)
//    score(u, C) = sum_{v in C} w_{uv} / |C|, sequential update in original
//    cluster ID order, deterministic tie-breaking, O(N + nnz) directly on dgCMatrix
// ============================================================================
namespace {

template <typename NeighborForEach>
static void group_singletons_exact_inplace(int N,
                                           std::vector<int>& cl_vec,
                                           NeighborForEach&& for_each_nb,
                                           uint64_t seed_val,
                                           bool relabel) {
  if (N <= 0) return;

  // Map arbitrary cluster labels to dense IDs 0..C-1 sorted by original cluster ID ascending
  std::vector<int> uniq_ids = cl_vec;
  std::sort(uniq_ids.begin(), uniq_ids.end());
  uniq_ids.erase(std::unique(uniq_ids.begin(), uniq_ids.end()), uniq_ids.end());
  int n_cl = static_cast<int>(uniq_ids.size());
  if (n_cl <= 1) {
    if (relabel) std::fill(cl_vec.begin(), cl_vec.end(), 0);
    return;
  }

  std::vector<int> dense_cl(N, 0);
  std::vector<int> cl_sz(n_cl, 0);
  std::vector<int> single_cell_of(n_cl, -1);
  for (int i = 0; i < N; ++i) {
    int c = static_cast<int>(std::lower_bound(uniq_ids.begin(), uniq_ids.end(), cl_vec[i]) - uniq_ids.begin());
    dense_cl[i] = c;
    cl_sz[c]++;
    single_cell_of[c] = i;
  }

  std::vector<uint8_t> is_target(n_cl, 0);
  std::vector<int> single_cells;
  int n_targets = 0;
  for (int c = 0; c < n_cl; ++c) {
    if (cl_sz[c] > 1) {
      is_target[c] = 1;
      n_targets++;
    } else if (cl_sz[c] == 1) {
      // Ordered by ascending original cluster ID (matches R table() ordering)
      single_cells.push_back(single_cell_of[c]);
    }
  }

  if (n_targets > 0 && !single_cells.empty()) {
    std::vector<int>    s_stamp(n_cl, -1);
    std::vector<double> s_wt(n_cl, 0.0);
    std::vector<int>    s_touched;
    std::vector<int>    best_ties;
    s_touched.reserve(64);
    best_ties.reserve(8);
    std::mt19937_64 tie_rng(seed_val ^ 0x517cc1b727220a95ULL);

    for (size_t si = 0; si < single_cells.size(); ++si) {
      int u = single_cells[si];
      int stamp_val = static_cast<int>(si);
      s_touched.clear();

      for_each_nb(u, [&](int v, double w) {
        if (v == u || v < 0 || v >= N || w <= 0.0) return;
        int cv = dense_cl[v];
        if (!is_target[cv] || cl_sz[cv] <= 0) return;
        if (s_stamp[cv] != stamp_val) {
          s_stamp[cv] = stamp_val;
          s_wt[cv] = w;
          s_touched.push_back(cv);
        } else {
          s_wt[cv] += w;
        }
      });

      if (s_touched.empty()) continue;

      double best_conn = 0.0;
      best_ties.clear();
      for (int cv : s_touched) {
        double conn = s_wt[cv] / static_cast<double>(cl_sz[cv]);
        if (conn <= 0.0) continue;
        double tol = 1e-15 * std::max(1.0, std::max(conn, best_conn));
        if (best_ties.empty() || conn > best_conn + tol) {
          best_conn = conn;
          best_ties.clear();
          best_ties.push_back(cv);
        } else if (std::abs(conn - best_conn) <= tol) {
          best_ties.push_back(cv);
        }
      }

      if (!best_ties.empty()) {
        int chosen = best_ties[0];
        if (best_ties.size() > 1) {
          std::sort(best_ties.begin(), best_ties.end());
          chosen = best_ties[static_cast<size_t>(tie_rng() % static_cast<uint64_t>(best_ties.size()))];
        }
        int old_c = dense_cl[u];
        dense_cl[u] = chosen;
        cl_sz[old_c]--;
        cl_sz[chosen]++;
      }
    }
  }

  if (relabel) {
    std::vector<int> active;
    active.reserve(n_cl);
    for (int c = 0; c < n_cl; ++c) if (cl_sz[c] > 0) active.push_back(c);
    std::sort(active.begin(), active.end(), [&](int a, int b) {
      if (cl_sz[a] != cl_sz[b]) return cl_sz[a] > cl_sz[b];
      return a < b;
    });
    std::vector<int> remap(n_cl, 0);
    for (size_t k = 0; k < active.size(); ++k) remap[active[k]] = static_cast<int>(k);
    for (int i = 0; i < N; ++i) cl_vec[i] = remap[dense_cl[i]];
  } else {
    for (int i = 0; i < N; ++i) cl_vec[i] = uniq_ids[dense_cl[i]];
  }
}

} // anonymous namespace

// [[Rcpp::export]]
IntegerVector fast_group_singletons_cpp(const S4& snn_mat,
                                        const IntegerVector& clusters,
                                        int seed = 0,
                                        bool relabel = true) {
  IntegerVector dims = snn_mat.slot("Dim");
  int N = dims[0];
  if (N < 0 || dims[1] != N) stop("snn_mat must be a square dgCMatrix");
  if (clusters.size() != N) stop("clusters length must equal nrow(snn_mat)");

  std::vector<int> cl_vec(N);
  for (int i = 0; i < N; ++i) {
    if (clusters[i] == NA_INTEGER) stop("clusters cannot contain NA");
    cl_vec[i] = clusters[i];
  }

  // Fast check: identify singleton cells before scanning graph edges
  std::vector<int> uniq_ids = cl_vec;
  std::sort(uniq_ids.begin(), uniq_ids.end());
  uniq_ids.erase(std::unique(uniq_ids.begin(), uniq_ids.end()), uniq_ids.end());
  int n_cl = static_cast<int>(uniq_ids.size());
  std::vector<int> cl_sz(n_cl, 0);
  for (int i = 0; i < N; ++i) {
    int c = static_cast<int>(std::lower_bound(uniq_ids.begin(), uniq_ids.end(), cl_vec[i]) - uniq_ids.begin());
    cl_sz[c]++;
  }

  std::vector<int> cell_to_sidx(N, -1);
  int n_singles = 0;
  int n_non_singles = 0;
  for (int c = 0; c < n_cl; ++c) {
    if (cl_sz[c] > 1) n_non_singles++;
  }
  if (n_non_singles > 0) {
    for (int i = 0; i < N; ++i) {
      int c = static_cast<int>(std::lower_bound(uniq_ids.begin(), uniq_ids.end(), cl_vec[i]) - uniq_ids.begin());
      if (cl_sz[c] == 1) cell_to_sidx[i] = n_singles++;
    }
  }

  // Collect edges incident to singleton cells ONLY in a single O(N + nnz) CSC pass!
  // Deduplicates symmetric (u, v) and (v, u) while supporting upper/lower/full/asymmetric dgCMatrix
  std::vector<std::vector<std::pair<int, double>>> s_adj(n_singles);
  if (n_singles > 0) {
    IntegerVector i_vec = snn_mat.slot("i");
    IntegerVector p_vec = snn_mat.slot("p");
    NumericVector x_vec = snn_mat.slot("x");
    if (p_vec.size() != N + 1 || i_vec.size() != x_vec.size() ||
        p_vec[0] != 0 || p_vec[N] != i_vec.size()) {
      stop("Corrupt dgCMatrix in fast_group_singletons_cpp");
    }
    const int*    ci = i_vec.begin();
    const int*    cp = p_vec.begin();
    const double* cx = x_vec.begin();

    for (int j = 0; j < N; ++j) {
      int sj = cell_to_sidx[j];
      for (int idx = cp[j]; idx < cp[j + 1]; ++idx) {
        double w = cx[idx];
        if (!std::isfinite(w) || w <= 0.0) continue;
        int i = ci[idx];
        if (i == j || i < 0 || i >= N) continue;
        if (sj >= 0) s_adj[sj].emplace_back(i, w);
        int si = cell_to_sidx[i];
        if (si >= 0) s_adj[si].emplace_back(j, w);
      }
    }

    // Deduplicate identical neighbors per singleton (exact symmetric weight, zero double-counting)
    for (int s = 0; s < n_singles; ++s) {
      auto& vec = s_adj[s];
      if (vec.size() <= 1) continue;
      std::sort(vec.begin(), vec.end(), [](const std::pair<int, double>& a, const std::pair<int, double>& b) {
        if (a.first != b.first) return a.first < b.first;
        return a.second > b.second;
      });
      size_t out_k = 0;
      for (size_t idx = 0; idx < vec.size(); ++idx) {
        if (out_k == 0 || vec[idx].first != vec[out_k - 1].first) {
          vec[out_k++] = vec[idx];
        }
      }
      vec.resize(out_k);
    }
  }

  group_singletons_exact_inplace(
    N, cl_vec,
    [&](int u, auto&& cb) {
      int s = cell_to_sidx[u];
      if (s < 0) return;
      for (const auto& pr : s_adj[s]) cb(pr.first, pr.second);
    },
    static_cast<uint64_t>(seed),
    relabel
  );

  IntegerVector out(N);
  for (int i = 0; i < N; ++i) out[i] = cl_vec[i];
  return out;
}

// ============================================================================
// 4. Native C++17 Fast CSR Active-Queue Multi-Level Louvain Modularity Engine
//    v3.3.1:
//    - Zero-copy read-only shared Level-0 CSR across all restarts/resolutions!
//    - Keeps only best modularity solution per resolution immediately (low RSS)
//    - Uses exact Seurat average-connectivity GroupSingletons
//    - Handles symmetric, upper/lower-triangular, and asymmetric SNN graphs safely
// ============================================================================
namespace {

struct LouvainResult {
  std::vector<int> cl;
  double modularity;
};

static LouvainResult run_single_louvain(int N,
                                        const std::vector<int64_t>& adj_ptr,
                                        const std::vector<int>& adj_to,
                                        const std::vector<double>& adj_wt,
                                        const std::vector<double>& deg0,
                                        double m2,
                                        double resolution,
                                        int n_iter,
                                        uint64_t seed_val,
                                        bool group_singletons) {
  LouvainResult out;
  out.cl.resize(N);
  out.modularity = 0.0;
  if (N <= 0) return out;
  if (m2 <= 0.0) {
    for (int i = 0; i < N; ++i) out.cl[i] = i;
    return out;
  }

  std::vector<int> node_map(N);
  for (int i = 0; i < N; ++i) node_map[i] = i;

  // Level-0 uses const pointers directly to shared immutable CSR (ZERO copy of 900 MB graph!)
  int cur_n = N;
  const int64_t* cur_ptr_p = adj_ptr.data();
  const int*     cur_to_p  = adj_to.data();
  const double*  cur_wt_p  = adj_wt.data();
  const double*  cur_deg_p = deg0.data();
  size_t         cur_edges = adj_to.size();

  // Private coarsened graph buffers allocated ONLY after Level-0 coarsening
  std::vector<int64_t> priv_ptr;
  std::vector<int>     priv_to;
  std::vector<double>  priv_wt;
  std::vector<double>  priv_deg;

  const double inv_m2 = resolution / m2;
  std::mt19937_64 rng(seed_val);

  for (int level = 0; level < 32; ++level) {
    std::vector<int>    comm(cur_n);
    std::vector<double> sigma_tot(cur_n);
    std::vector<int>    comm_sz(cur_n, 1);
    for (int i = 0; i < cur_n; ++i) {
      comm[i] = i;
      sigma_tot[i] = cur_deg_p[i];
    }

    std::vector<int> order(cur_n);
    for (int i = 0; i < cur_n; ++i) order[i] = i;
    for (int i = cur_n - 1; i > 0; --i) {
      int j = static_cast<int>(rng() % static_cast<uint64_t>(i + 1));
      std::swap(order[i], order[j]);
    }

    int q_cap = cur_n + 1;
    std::vector<int>     q_buf(q_cap);
    std::vector<uint8_t> in_q(cur_n, 1);
    int q_head = 0, q_tail = 0;
    for (int i = 0; i < cur_n; ++i) {
      q_buf[q_tail++] = order[i];
    }

    std::vector<int>    stamp(cur_n, -1);
    std::vector<double> w_comm(cur_n, 0.0);
    std::vector<int>    touched;
    touched.reserve(256);

    int stamp_id = 0;
    bool level_moved = false;
    int64_t max_pops = static_cast<int64_t>(cur_n) * std::max(12, n_iter * 4);
    int64_t pops = 0;

    while (q_head != q_tail && pops < max_pops) {
      int u = q_buf[q_head++];
      if (q_head == q_cap) q_head = 0;
      in_q[u] = 0;
      pops++;

      double ku = cur_deg_p[u];
      if (ku <= 0.0) continue;
      int64_t es = cur_ptr_p[u], ee = cur_ptr_p[u + 1];
      if (es == ee) continue;

      int c0 = comm[u];
      sigma_tot[c0] -= ku;
      comm_sz[c0]--;

      stamp_id++;
      if (stamp_id == 0x7FFFFFF0) {
        std::fill(stamp.begin(), stamp.end(), -1);
        stamp_id = 1;
      }
      touched.clear();
      double w_c0 = 0.0;

      for (int64_t e = es; e < ee; ++e) {
        int v = cur_to_p[e];
        if (v == u) continue;
        int cv = comm[v];
        double w = cur_wt_p[e];
        if (cv == c0) {
          w_c0 += w;
        } else {
          if (stamp[cv] != stamp_id) {
            stamp[cv] = stamp_id;
            w_comm[cv] = w;
            touched.push_back(cv);
          } else {
            w_comm[cv] += w;
          }
        }
      }

      int best_c = c0;
      double base_score = w_c0 - inv_m2 * ku * sigma_tot[c0];
      double best_score = base_score;
      const double eps_gain = 1e-12 * std::max(1.0, ku);

      for (int cv : touched) {
        double sc = w_comm[cv] - inv_m2 * ku * sigma_tot[cv];
        if (sc > best_score + eps_gain) {
          best_score = sc;
          best_c = cv;
        }
      }

      comm[u] = best_c;
      sigma_tot[best_c] += ku;
      comm_sz[best_c]++;

      if (best_c != c0) {
        level_moved = true;
        for (int64_t e = es; e < ee; ++e) {
          int v = cur_to_p[e];
          if (v != u && comm[v] != best_c && !in_q[v]) {
            in_q[v] = 1;
            q_buf[q_tail++] = v;
            if (q_tail == q_cap) q_tail = 0;
          }
        }
      }
    }

    if (!level_moved) break;

    std::vector<int> new_id(cur_n, -1);
    int new_n = 0;
    for (int i = 0; i < cur_n; ++i) {
      int c = comm[i];
      if (new_id[c] < 0) new_id[c] = new_n++;
    }
    for (int i = 0; i < N; ++i) {
      node_map[i] = new_id[comm[node_map[i]]];
    }
    if (new_n >= cur_n) break;

    std::vector<int> grp_ptr(new_n + 1, 0);
    for (int i = 0; i < cur_n; ++i) grp_ptr[new_id[comm[i]] + 1]++;
    for (int c = 0; c < new_n; ++c) grp_ptr[c + 1] += grp_ptr[c];
    std::vector<int> grp_nodes(cur_n);
    std::vector<int> g_cur = grp_ptr;
    for (int i = 0; i < cur_n; ++i) {
      grp_nodes[g_cur[new_id[comm[i]]]++] = i;
    }

    std::vector<double>  next_deg(new_n, 0.0);
    std::vector<int64_t> next_ptr(new_n + 1, 0);
    std::vector<int>     next_to;
    std::vector<double>  next_wt;
    next_to.reserve(cur_edges / 2 + 16);
    next_wt.reserve(cur_edges / 2 + 16);

    std::vector<int>    c_stamp(new_n, -1);
    std::vector<double> c_wt(new_n, 0.0);
    std::vector<int>    c_touched;
    c_touched.reserve(256);

    for (int c = 0; c < new_n; ++c) {
      c_touched.clear();
      double d_sum = 0.0;
      for (int idx = grp_ptr[c]; idx < grp_ptr[c + 1]; ++idx) {
        int u = grp_nodes[idx];
        d_sum += cur_deg_p[u];
        for (int64_t e = cur_ptr_p[u]; e < cur_ptr_p[u + 1]; ++e) {
          int cv = new_id[comm[cur_to_p[e]]];
          if (cv == c) continue;
          if (c_stamp[cv] != c) {
            c_stamp[cv] = c;
            c_wt[cv] = cur_wt_p[e];
            c_touched.push_back(cv);
          } else {
            c_wt[cv] += cur_wt_p[e];
          }
        }
      }
      next_deg[c] = d_sum;
      for (int cv : c_touched) {
        next_to.push_back(cv);
        next_wt.push_back(c_wt[cv]);
      }
      next_ptr[c + 1] = static_cast<int64_t>(next_to.size());
    }

    cur_n = new_n;
    priv_ptr.swap(next_ptr);
    priv_to.swap(next_to);
    priv_wt.swap(next_wt);
    priv_deg.swap(next_deg);
    cur_ptr_p = priv_ptr.data();
    cur_to_p  = priv_to.data();
    cur_wt_p  = priv_wt.data();
    cur_deg_p = priv_deg.data();
    cur_edges = priv_to.size();
    if (cur_n <= 1) break;
  }

  // Exact Seurat 5.4.0 GroupSingletons (average connectivity) + size-descending relabel
  if (group_singletons) {
    group_singletons_exact_inplace(
      N, node_map,
      [&](int u, auto&& cb) {
        for (int64_t e = adj_ptr[u]; e < adj_ptr[u + 1]; ++e) {
          cb(adj_to[e], adj_wt[e]);
        }
      },
      seed_val,
      /*relabel=*/true
    );
    out.cl = std::move(node_map);
  } else {
    int max_cl = 0;
    for (int i = 0; i < N; ++i) if (node_map[i] > max_cl) max_cl = node_map[i];
    int n_cl = max_cl + 1;
    std::vector<int> cl_sz(n_cl, 0);
    for (int i = 0; i < N; ++i) cl_sz[node_map[i]]++;
    std::vector<int> active;
    active.reserve(n_cl);
    for (int c = 0; c < n_cl; ++c) if (cl_sz[c] > 0) active.push_back(c);
    std::sort(active.begin(), active.end(), [&](int a, int b) {
      if (cl_sz[a] != cl_sz[b]) return cl_sz[a] > cl_sz[b];
      return a < b;
    });
    std::vector<int> remap(n_cl, 0);
    for (size_t k = 0; k < active.size(); ++k) remap[active[k]] = static_cast<int>(k);
    for (int i = 0; i < N; ++i) out.cl[i] = remap[node_map[i]];
  }

  int final_C = 0;
  for (int i = 0; i < N; ++i) if (out.cl[i] >= final_C) final_C = out.cl[i] + 1;
  std::vector<double> sig_final(final_C, 0.0);
  double in_wt = 0.0;
  for (int u = 0; u < N; ++u) {
    int cu = out.cl[u];
    sig_final[cu] += deg0[u];
    for (int64_t e = adj_ptr[u]; e < adj_ptr[u + 1]; ++e) {
      if (out.cl[adj_to[e]] == cu) in_wt += adj_wt[e];
    }
  }
  double sq_sum = 0.0;
  for (int c = 0; c < final_C; ++c) sq_sum += sig_final[c] * sig_final[c];
  out.modularity = (in_wt - resolution * sq_sum / m2) / m2;
  return out;
}

} // anonymous namespace

// [[Rcpp::export]]
List fast_louvain_cpp(const S4& snn_mat,
                      const NumericVector& resolutions,
                      int n_start = 4,
                      int n_iter = 10,
                      int seed = 0,
                      bool group_singletons = true,
                      int n_threads = 24,
                      bool show_progress = false) {
  IntegerVector dims = snn_mat.slot("Dim");
  int N = dims[0];
  if (N < 0 || dims[1] != N) stop("snn_mat must be a square dgCMatrix");
  int R_cnt = resolutions.size();
  if (R_cnt < 1) stop("resolutions must be non-empty");
  if (n_start < 1) n_start = 1;

  IntegerVector i_vec = snn_mat.slot("i");
  IntegerVector p_vec = snn_mat.slot("p");
  NumericVector x_vec = snn_mat.slot("x");
  if (p_vec.size() != N + 1 || i_vec.size() != x_vec.size() ||
      p_vec[0] != 0 || p_vec[N] != i_vec.size()) {
    stop("Corrupt dgCMatrix in fast_louvain_cpp");
  }
  const int*    ci = i_vec.begin();
  const int*    cp = p_vec.begin();
  const double* cx = x_vec.begin();

  // Inspect upper vs lower triangle once (handles symmetric, upper/lower triangular, and asymmetric graphs)
  int64_t cnt_up = 0, cnt_lo = 0;
  for (int j = 0; j < N; ++j) {
    if (cp[j + 1] < cp[j] || cp[j + 1] > cp[N]) stop("Invalid CSC column pointers");
    for (int idx = cp[j]; idx < cp[j + 1]; ++idx) {
      if (ci[idx] < 0 || ci[idx] >= N || (idx > cp[j] && ci[idx] <= ci[idx - 1]))
        stop("Invalid CSC row indices");
      if (!std::isfinite(cx[idx]) || cx[idx] <= 0.0) continue;
      int i = ci[idx];
      if (i < j) cnt_up++;
      else if (i > j) cnt_lo++;
    }
  }

  std::vector<int64_t> adj_ptr(N + 1, 0);
  std::vector<int>     adj_to;
  std::vector<double>  adj_wt;
  std::vector<double>  deg0(N, 0.0);
  double m2 = 0.0;

  if (cnt_up == 0 || cnt_lo == 0 ||
      (cnt_up == cnt_lo && fastsc::mirrored_positive_edges(N, cp, ci, cx))) {
    bool use_upper = (cnt_up > 0) || (cnt_lo == 0);
    for (int j = 0; j < N; ++j) {
      for (int idx = cp[j]; idx < cp[j + 1]; ++idx) {
        if (!std::isfinite(cx[idx]) || cx[idx] <= 0.0) continue;
        int i = ci[idx];
        if ((use_upper && i < j) || (!use_upper && i > j)) {
          adj_ptr[i + 1]++;
          adj_ptr[j + 1]++;
        }
      }
    }
    for (int i = 0; i < N; ++i) adj_ptr[i + 1] += adj_ptr[i];

    adj_to.resize(adj_ptr[N]);
    adj_wt.resize(adj_ptr[N]);
    std::vector<int64_t> cur = adj_ptr;

    for (int j = 0; j < N; ++j) {
      for (int idx = cp[j]; idx < cp[j + 1]; ++idx) {
        double w = cx[idx];
        if (!std::isfinite(w) || w <= 0.0) continue;
        int i = ci[idx];
        if ((use_upper && i < j) || (!use_upper && i > j)) {
          int64_t pi = cur[i]++;
          adj_to[pi] = j; adj_wt[pi] = w;
          int64_t pj = cur[j]++;
          adj_to[pj] = i; adj_wt[pj] = w;
          deg0[i] += w;
          deg0[j] += w;
          m2 += 2.0 * w;
        }
      }
    }
  } else {
    // Asymmetric graph fallback: symmetrize union of upper & lower edges without dropping lower-only edges
    struct UndirEdge { int u; int v; double w; };
    std::vector<UndirEdge> edges;
    edges.reserve(static_cast<size_t>(cnt_up + cnt_lo));
    for (int j = 0; j < N; ++j) {
      for (int idx = cp[j]; idx < cp[j + 1]; ++idx) {
        double w = cx[idx];
        if (!std::isfinite(w) || w <= 0.0) continue;
        int i = ci[idx];
        if (i == j) continue;
        int u = (i < j) ? i : j;
        int v = (i < j) ? j : i;
        edges.push_back({u, v, w});
      }
    }
    std::sort(edges.begin(), edges.end(), [](const UndirEdge& a, const UndirEdge& b) {
      if (a.u != b.u) return a.u < b.u;
      return a.v < b.v;
    });
    size_t uniq_e = 0;
    for (size_t k = 0; k < edges.size(); ) {
      size_t k2 = k + 1;
      double w_sum = edges[k].w;
      while (k2 < edges.size() && edges[k2].u == edges[k].u && edges[k2].v == edges[k].v) {
        w_sum += edges[k2].w;
        k2++;
      }
      double w_eff = (k2 - k > 1) ? (w_sum / static_cast<double>(k2 - k)) : w_sum;
      edges[uniq_e++] = {edges[k].u, edges[k].v, w_eff};
      k = k2;
    }
    edges.resize(uniq_e);
    for (const auto& e : edges) {
      adj_ptr[e.u + 1]++;
      adj_ptr[e.v + 1]++;
    }
    for (int i = 0; i < N; ++i) adj_ptr[i + 1] += adj_ptr[i];
    adj_to.resize(adj_ptr[N]);
    adj_wt.resize(adj_ptr[N]);
    std::vector<int64_t> cur = adj_ptr;
    for (const auto& e : edges) {
      int64_t pu = cur[e.u]++;
      adj_to[pu] = e.v; adj_wt[pu] = e.w;
      int64_t pv = cur[e.v]++;
      adj_to[pv] = e.u; adj_wt[pv] = e.w;
      deg0[e.u] += e.w;
      deg0[e.v] += e.w;
      m2 += 2.0 * e.w;
    }
  }

  // Parallelize across all (resolution x n_start) runs, sharing read-only Level-0 CSR
  // and immediately retaining ONLY the best solution per resolution!
  int total_runs = R_cnt * n_start;
  int T = std::min(effective_threads(n_threads), total_runs);
  std::vector<std::vector<int>> best_cl(R_cnt);
  std::vector<double>           best_q(R_cnt, -1e300);
  std::vector<int>              best_sidx(R_cnt, 0x7FFFFFFF);
  FastSCProgress prog("Louvain", total_runs, show_progress, false, "runs", 150, N >= 10000);

#ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 1) num_threads(T)
#endif
  for (int task = 0; task < total_runs; ++task) {
    int r_idx = task / n_start;
    int s_idx = task % n_start;
    uint64_t sv = static_cast<uint64_t>(seed) + 1315423911ULL * static_cast<uint64_t>(s_idx + 1) +
                  2654435761ULL * static_cast<uint64_t>(r_idx + 1);
    LouvainResult res = run_single_louvain(
      N, adj_ptr, adj_to, adj_wt, deg0, m2,
      resolutions[r_idx], n_iter, sv, group_singletons
    );
#ifdef _OPENMP
    #pragma omp critical(fastsc_louvain_best)
#endif
    {
      if (best_cl[r_idx].empty() ||
          res.modularity > best_q[r_idx] ||
          (res.modularity == best_q[r_idx] && s_idx < best_sidx[r_idx])) {
        best_q[r_idx] = res.modularity;
        best_sidx[r_idx] = s_idx;
        best_cl[r_idx] = std::move(res.cl);
      }
    }
    prog.add(1);
  }
  {
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%d cells x %d res (%d starts)", N, R_cnt, n_start);
    prog.finish(sum_buf);
  }

  List cl_list(R_cnt);
  NumericVector mod_vec(R_cnt);
  for (int r = 0; r < R_cnt; ++r) {
    IntegerVector cv(N);
    const auto& src_cl = best_cl[r];
    for (int i = 0; i < N; ++i) cv[i] = src_cl[i];
    cl_list[r] = cv;
    mod_vec[r] = best_q[r];
  }

  return List::create(
    _["clusters"]   = cl_list,
    _["modularity"] = mod_vec
  );
}

// ============================================================================
// 5. Full-Matrix Deterministic Content Fingerprint (P0-22 Fix)
//    Scans EVERY numeric element + EVERY rowname in parallel O(N*D) with zero
//    allocations (single-element mutations anywhere immediately invalidate cache)
// ============================================================================
namespace {

inline uint64_t splitmix64_mix(uint64_t x) noexcept {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

} // anonymous namespace

// [[Rcpp::export]]
std::string fast_mat_fingerprint_cpp(const NumericMatrix& mat,
                                     const CharacterVector& row_names = CharacterVector::create(),
                                     int n_threads = 8) {
  int64_t nr = mat.nrow();
  int64_t nc = mat.ncol();
  if (nr <= 0 || nc <= 0) return "";

  const double* ptr = mat.begin();
  int T = std::min<int>(effective_threads(n_threads), static_cast<int>(nc));
  std::vector<uint64_t> col_h1(static_cast<size_t>(nc), 0ULL);
  std::vector<uint64_t> col_h2(static_cast<size_t>(nc), 0ULL);

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int64_t c = 0; c < nc; ++c) {
    const double* col = ptr + static_cast<size_t>(c) * nr;
    uint64_t h1 = 14695981039346656037ULL ^ static_cast<uint64_t>(c + 1);
    uint64_t h2 = 0x517cc1b727220a95ULL ^ static_cast<uint64_t>(nr);
    for (int64_t r = 0; r < nr; ++r) {
      double v = col[r];
      uint64_t bits = 0ULL;
      if (std::isnan(v)) {
        bits = 0x7ff8000000000000ULL; // canonical NaN
      } else if (v == 0.0) {
        bits = 0ULL; // canonicalize -0.0 and +0.0
      } else {
        std::memcpy(&bits, &v, sizeof(uint64_t));
      }
      h1 ^= bits;
      h1 *= 1099511628211ULL;
      h2 = splitmix64_mix(h2 ^ (bits + static_cast<uint64_t>(r) * 0x9e3779b97f4a7c15ULL));
    }
    col_h1[static_cast<size_t>(c)] = h1;
    col_h2[static_cast<size_t>(c)] = h2;
  }

  uint64_t tot1 = 14695981039346656037ULL;
  uint64_t tot2 = 0x9e3779b97f4a7c15ULL;
  tot1 ^= static_cast<uint64_t>(nr); tot1 *= 1099511628211ULL;
  tot1 ^= static_cast<uint64_t>(nc); tot1 *= 1099511628211ULL;
  for (int64_t c = 0; c < nc; ++c) {
    tot1 ^= col_h1[static_cast<size_t>(c)]; tot1 *= 1099511628211ULL;
    tot2 = splitmix64_mix(tot2 ^ col_h2[static_cast<size_t>(c)]);
  }

  // Hash ALL row names on main thread (safe SEXP access outside OpenMP!)
  uint64_t rn_hash = 14695981039346656037ULL;
  R_xlen_t n_rn = row_names.size();
  rn_hash ^= static_cast<uint64_t>(n_rn);
  rn_hash *= 1099511628211ULL;
  for (R_xlen_t i = 0; i < n_rn; ++i) {
    SEXP elt = STRING_ELT(row_names, i);
    if (elt == NA_STRING) {
      rn_hash ^= 0xFFULL;
      rn_hash *= 1099511628211ULL;
    } else {
      const char* s = CHAR(elt);
      while (*s) {
        rn_hash ^= static_cast<uint8_t>(*s++);
        rn_hash *= 1099511628211ULL;
      }
      rn_hash ^= 0x1FULL;
      rn_hash *= 1099511628211ULL;
    }
  }

  char buf[96];
  std::snprintf(buf, sizeof(buf), "%lldx%lld|%016llx%016llx|%016llx",
                static_cast<long long>(nr), static_cast<long long>(nc),
                static_cast<unsigned long long>(tot1),
                static_cast<unsigned long long>(tot2),
                static_cast<unsigned long long>(rn_hash));
  return std::string(buf);
}
