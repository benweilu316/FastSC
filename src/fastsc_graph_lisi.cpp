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
                           int n_threads = 24,
                           bool show_progress = false) {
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

// ============================================================================
// 3. Native C++17 Fast CSR Active-Queue Multi-Level Louvain Modularity Engine
//    Directly reads symmetric Seurat SNN dgCMatrix zero-copy (skips R edge
//    extraction & igraph overhead), runs Traag active-queue local moving +
//    multi-level coarsening + O(E) C++ singleton merging, and parallelizes
//    across resolutions and/or random restarts via OpenMP!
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

  int cur_n = N;
  std::vector<int64_t> cur_ptr = adj_ptr;
  std::vector<int>     cur_to  = adj_to;
  std::vector<double>  cur_wt  = adj_wt;
  std::vector<double>  cur_deg = deg0;

  const double inv_m2 = resolution / m2;
  std::mt19937_64 rng(seed_val);

  for (int level = 0; level < 32; ++level) {
    std::vector<int>    comm(cur_n);
    std::vector<double> sigma_tot(cur_n);
    std::vector<int>    comm_sz(cur_n, 1);
    for (int i = 0; i < cur_n; ++i) {
      comm[i] = i;
      sigma_tot[i] = cur_deg[i];
    }

    // Randomized initial traversal order (deterministic per seed_val)
    std::vector<int> order(cur_n);
    for (int i = 0; i < cur_n; ++i) order[i] = i;
    for (int i = cur_n - 1; i > 0; --i) {
      int j = static_cast<int>(rng() % static_cast<uint64_t>(i + 1));
      std::swap(order[i], order[j]);
    }

    // Traag active-node ring queue (skips already-converged nodes!)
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

      double ku = cur_deg[u];
      if (ku <= 0.0) continue;
      int64_t es = cur_ptr[u], ee = cur_ptr[u + 1];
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
        int v = cur_to[e];
        if (v == u) continue;
        int cv = comm[v];
        double w = cur_wt[e];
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
          int v = cur_to[e];
          if (v != u && comm[v] != best_c && !in_q[v]) {
            in_q[v] = 1;
            q_buf[q_tail++] = v;
            if (q_tail == q_cap) q_tail = 0;
          }
        }
      }
    }

    if (!level_moved) break;

    // Relabel active communities densely 0..new_n-1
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

    // Coarsen graph into new_n supernodes (preserving exact degrees & m2!)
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
    next_to.reserve(cur_to.size() / 2 + 16);
    next_wt.reserve(cur_wt.size() / 2 + 16);

    std::vector<int>    c_stamp(new_n, -1);
    std::vector<double> c_wt(new_n, 0.0);
    std::vector<int>    c_touched;
    c_touched.reserve(256);

    for (int c = 0; c < new_n; ++c) {
      c_touched.clear();
      double d_sum = 0.0;
      for (int idx = grp_ptr[c]; idx < grp_ptr[c + 1]; ++idx) {
        int u = grp_nodes[idx];
        d_sum += cur_deg[u];
        for (int64_t e = cur_ptr[u]; e < cur_ptr[u + 1]; ++e) {
          int cv = new_id[comm[cur_to[e]]];
          if (cv == c) continue; // self-loop absorbed in d_sum
          if (c_stamp[cv] != c) {
            c_stamp[cv] = c;
            c_wt[cv] = cur_wt[e];
            c_touched.push_back(cv);
          } else {
            c_wt[cv] += cur_wt[e];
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
    cur_ptr.swap(next_ptr);
    cur_to.swap(next_to);
    cur_wt.swap(next_wt);
    cur_deg.swap(next_deg);
    if (cur_n <= 1) break;
  }

  // Optional Seurat-exact O(E) singleton merging on original graph
  int max_cl = 0;
  for (int i = 0; i < N; ++i) if (node_map[i] > max_cl) max_cl = node_map[i];
  int n_cl = max_cl + 1;
  std::vector<int> cl_sz(n_cl, 0);
  for (int i = 0; i < N; ++i) cl_sz[node_map[i]]++;

  if (group_singletons) {
    int n_non_single = 0;
    for (int c = 0; c < n_cl; ++c) if (cl_sz[c] > 1) n_non_single++;
    if (n_non_single > 0) {
      std::vector<int>    s_stamp(n_cl, -1);
      std::vector<double> s_wt(n_cl, 0.0);
      std::vector<int>    s_touched;
      for (int u = 0; u < N; ++u) {
        int cu = node_map[u];
        if (cl_sz[cu] != 1) continue;
        s_touched.clear();
        for (int64_t e = adj_ptr[u]; e < adj_ptr[u + 1]; ++e) {
          int cv = node_map[adj_to[e]];
          if (cl_sz[cv] <= 1) continue;
          if (s_stamp[cv] != u) {
            s_stamp[cv] = u;
            s_wt[cv] = adj_wt[e];
            s_touched.push_back(cv);
          } else {
            s_wt[cv] += adj_wt[e];
          }
        }
        if (!s_touched.empty()) {
          int best_c = s_touched[0];
          double best_w = s_wt[best_c];
          for (int cv : s_touched) {
            if (s_wt[cv] > best_w) { best_w = s_wt[cv]; best_c = cv; }
          }
          node_map[u] = best_c;
        }
      }
    }
  }

  // Relabel clusters 0..C-1 sorted descending by size (exact Seurat convention)
  std::fill(cl_sz.begin(), cl_sz.end(), 0);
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
  int final_C = static_cast<int>(active.size());
  for (int i = 0; i < N; ++i) out.cl[i] = remap[node_map[i]];

  // Compute exact final modularity Q on original graph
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
  if (dims[1] != N) stop("snn_mat must be a square dgCMatrix");
  int R_cnt = resolutions.size();
  if (R_cnt < 1) stop("resolutions must be non-empty");
  if (n_start < 1) n_start = 1;

  IntegerVector i_vec = snn_mat.slot("i");
  IntegerVector p_vec = snn_mat.slot("p");
  NumericVector x_vec = snn_mat.slot("x");
  const int*    ci = i_vec.begin();
  const int*    cp = p_vec.begin();
  const double* cx = x_vec.begin();

  // Inspect upper vs lower triangle once (matches Seurat/igraph undirected SNN semantics)
  int64_t cnt_up = 0, cnt_lo = 0;
  for (int j = 0; j < N; ++j) {
    for (int idx = cp[j]; idx < cp[j + 1]; ++idx) {
      if (cx[idx] <= 0.0) continue;
      int i = ci[idx];
      if (i < j) cnt_up++;
      else if (i > j) cnt_lo++;
    }
  }
  bool use_upper = (cnt_up > 0) || (cnt_lo == 0);

  // Build symmetric CSR directly from CSC slots (zero R edgelist / igraph overhead!)
  std::vector<int64_t> adj_ptr(N + 1, 0);
  for (int j = 0; j < N; ++j) {
    for (int idx = cp[j]; idx < cp[j + 1]; ++idx) {
      if (cx[idx] <= 0.0) continue;
      int i = ci[idx];
      if ((use_upper && i < j) || (!use_upper && i > j)) {
        adj_ptr[i + 1]++;
        adj_ptr[j + 1]++;
      }
    }
  }
  for (int i = 0; i < N; ++i) adj_ptr[i + 1] += adj_ptr[i];

  std::vector<int>    adj_to(adj_ptr[N]);
  std::vector<double> adj_wt(adj_ptr[N]);
  std::vector<double> deg0(N, 0.0);
  std::vector<int64_t> cur = adj_ptr;
  double m2 = 0.0;

  for (int j = 0; j < N; ++j) {
    for (int idx = cp[j]; idx < cp[j + 1]; ++idx) {
      double w = cx[idx];
      if (w <= 0.0) continue;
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

  // Parallelize across all (resolution x n_start) runs via OpenMP and pick max-Q per resolution!
  int total_runs = R_cnt * n_start;
  int T = std::min(effective_threads(n_threads), total_runs);
  std::vector<LouvainResult> all_runs(total_runs);
  FastSCProgress prog("Louvain", total_runs, show_progress, false, "runs", 150, N >= 10000);

#ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 1) num_threads(T)
#endif
  for (int task = 0; task < total_runs; ++task) {
    int r_idx = task / n_start;
    int s_idx = task % n_start;
    uint64_t sv = static_cast<uint64_t>(seed) + 1315423911ULL * static_cast<uint64_t>(s_idx + 1) +
                  2654435761ULL * static_cast<uint64_t>(r_idx + 1);
    all_runs[task] = run_single_louvain(
      N, adj_ptr, adj_to, adj_wt, deg0, m2,
      resolutions[r_idx], n_iter, sv, group_singletons
    );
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
    int best_task = r * n_start;
    double best_q = all_runs[best_task].modularity;
    for (int s = 1; s < n_start; ++s) {
      int tk = r * n_start + s;
      if (all_runs[tk].modularity > best_q) {
        best_q = all_runs[tk].modularity;
        best_task = tk;
      }
    }
    IntegerVector cv(N);
    const auto& src_cl = all_runs[best_task].cl;
    for (int i = 0; i < N; ++i) cv[i] = src_cl[i];
    cl_list[r] = cv;
    mod_vec[r] = best_q;
  }

  return List::create(
    _["clusters"]   = cl_list,
    _["modularity"] = mod_vec
  );
}
