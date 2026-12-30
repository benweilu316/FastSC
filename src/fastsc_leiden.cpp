// ============================================================================
// FastSC v4.0.0 — Native C++17 OpenMP Shared-CSR Exact Traag (2019) Leiden
//
// Exact Algorithmic Faithfulness (Traag, Waltman & van Eck, Sci Rep 2019):
//   1. Shared immutable Level-0 CSR built in O(N + E) directly from dgCMatrix
//      or SNN edge lists (zero igraph object overhead, zero fork()-after-OpenMP!).
//   2. Unified objective supporting BOTH "modularity" (node_weight = k_u,
//      gamma_eff = resolution / (2m)) and "CPM" (node_weight = 1, gamma_eff = resolution),
//      strictly conserving vertex mass across all coarsening levels.
//   3. Exact 3-phase Leiden hierarchy per outer iteration:
//      * Phase 1 (Fast Local Moving): Strictly sequential queue-driven moves
//        guaranteeing monotonic quality gain (NO naive graph coloring!).
//        Allows moving into empty community when current gain < 0.
//      * Phase 2 (Exact Refinement): Strictly INSIDE each coarse community C,
//        well-connected singleton merges with stochastic beta sampling
//        (p ~ exp(delta / beta)). Because coarse communities are disjoint,
//        parallelizes across C with deterministic per-community RNG ->
//        100% guaranteed connected refined communities & thread-count invariant!
//      * Phase 3 (Dual-Partition Aggregation): Parallel supernode edge
//        coarsening building G_next on refined partition while inheriting
//        coarse partition membership as G_next's initial partition!
//   4. Multi-resolution OpenMP parallelism + deterministic single-resolution
//      parallel Refinement & Aggregation + exact Seurat GroupSingletons.
// ============================================================================

#include "fastsc_common.h"
#include <cmath>
#include <limits>
#include <utility>

using namespace Rcpp;
using namespace fastsc;

namespace {

inline uint64_t leiden_splitmix64(uint64_t x) noexcept {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

struct LeidenCSR {
  int N = 0;
  std::vector<int64_t> ptr;
  std::vector<int>     to;
  std::vector<double>  wt;
  std::vector<double>  deg;
  double m2 = 0.0;
};

// Build undirected CSR directly from dgCMatrix (mirrors fast_louvain_cpp symmetry handling)
static LeidenCSR build_csr_from_dgc(const S4& snn_mat) {
  IntegerVector dims = snn_mat.slot("Dim");
  int N = dims[0];
  if (N < 0 || dims[1] != N) stop("snn_mat must be a square dgCMatrix");

  LeidenCSR g;
  g.N = N;
  g.ptr.assign(N + 1, 0);
  g.deg.assign(N, 0.0);
  if (N <= 0) return g;

  IntegerVector i_vec = snn_mat.slot("i");
  IntegerVector p_vec = snn_mat.slot("p");
  NumericVector x_vec = snn_mat.slot("x");
  if (p_vec.size() != N + 1 || i_vec.size() != x_vec.size() ||
      p_vec[0] != 0 || p_vec[N] != i_vec.size()) {
    stop("Corrupt dgCMatrix in fast_leiden_cpp");
  }
  const int*    ci = i_vec.begin();
  const int*    cp = p_vec.begin();
  const double* cx = x_vec.begin();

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

  if (cnt_up == 0 || cnt_lo == 0 ||
      (cnt_up == cnt_lo && fastsc::mirrored_positive_edges(N, cp, ci, cx))) {
    bool use_upper = (cnt_up > 0) || (cnt_lo == 0);
    for (int j = 0; j < N; ++j) {
      for (int idx = cp[j]; idx < cp[j + 1]; ++idx) {
        if (!std::isfinite(cx[idx]) || cx[idx] <= 0.0) continue;
        int i = ci[idx];
        if ((use_upper && i < j) || (!use_upper && i > j)) {
          g.ptr[i + 1]++;
          g.ptr[j + 1]++;
        }
      }
    }
    for (int i = 0; i < N; ++i) g.ptr[i + 1] += g.ptr[i];
    g.to.resize(g.ptr[N]);
    g.wt.resize(g.ptr[N]);
    std::vector<int64_t> cur = g.ptr;
    for (int j = 0; j < N; ++j) {
      for (int idx = cp[j]; idx < cp[j + 1]; ++idx) {
        double w = cx[idx];
        if (!std::isfinite(w) || w <= 0.0) continue;
        int i = ci[idx];
        if ((use_upper && i < j) || (!use_upper && i > j)) {
          int64_t pi = cur[i]++;
          g.to[pi] = j; g.wt[pi] = w;
          int64_t pj = cur[j]++;
          g.to[pj] = i; g.wt[pj] = w;
          g.deg[i] += w;
          g.deg[j] += w;
          g.m2 += 2.0 * w;
        }
      }
    }
  } else {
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
      g.ptr[e.u + 1]++;
      g.ptr[e.v + 1]++;
    }
    for (int i = 0; i < N; ++i) g.ptr[i + 1] += g.ptr[i];
    g.to.resize(g.ptr[N]);
    g.wt.resize(g.ptr[N]);
    std::vector<int64_t> cur = g.ptr;
    for (const auto& e : edges) {
      int64_t pu = cur[e.u]++;
      g.to[pu] = e.v; g.wt[pu] = e.w;
      int64_t pv = cur[e.v]++;
      g.to[pv] = e.u; g.wt[pv] = e.w;
      g.deg[e.u] += e.w;
      g.deg[e.v] += e.w;
      g.m2 += 2.0 * e.w;
    }
  }
  return g;
}

// Build undirected CSR directly from 1-based upper-triangle SNN edge list (zero dgCMatrix/igraph!)
static LeidenCSR build_csr_from_edgelist(int N,
                                         const IntegerVector& from1,
                                         const IntegerVector& to1,
                                         const NumericVector& weight) {
  if (N < 0) stop("n_nodes must be non-negative");
  LeidenCSR g;
  g.N = N;
  g.ptr.assign(N + 1, 0);
  g.deg.assign(N, 0.0);
  R_xlen_t E = from1.size();
  if (to1.size() != E || weight.size() != E) {
    stop("from, to, weight must have equal lengths");
  }
  if (N <= 0 || E <= 0) return g;

  const int* fp = from1.begin();
  const int* tp = to1.begin();
  const double* wp = weight.begin();

  for (R_xlen_t e = 0; e < E; ++e) {
    if (fp[e] == NA_INTEGER || tp[e] == NA_INTEGER) continue;
    int u = fp[e] - 1;
    int v = tp[e] - 1;
    double w = wp[e];
    if (u < 0 || u >= N || v < 0 || v >= N || u == v) continue;
    if (!std::isfinite(w) || w <= 0.0) continue;
    g.ptr[u + 1]++;
    g.ptr[v + 1]++;
  }
  for (int i = 0; i < N; ++i) g.ptr[i + 1] += g.ptr[i];
  g.to.resize(g.ptr[N]);
  g.wt.resize(g.ptr[N]);
  std::vector<int64_t> cur = g.ptr;
  for (R_xlen_t e = 0; e < E; ++e) {
    if (fp[e] == NA_INTEGER || tp[e] == NA_INTEGER) continue;
    int u = fp[e] - 1;
    int v = tp[e] - 1;
    double w = wp[e];
    if (u < 0 || u >= N || v < 0 || v >= N || u == v) continue;
    if (!std::isfinite(w) || w <= 0.0) continue;
    int64_t pu = cur[u]++;
    g.to[pu] = v; g.wt[pu] = w;
    int64_t pv = cur[v]++;
    g.to[pv] = u; g.wt[pv] = w;
    g.deg[u] += w;
    g.deg[v] += w;
    g.m2 += 2.0 * w;
  }
  return g;
}

// Compute exact quality (Modularity or CPM) on Level-0 graph
static double compute_quality_level0(const LeidenCSR& g,
                                     const std::vector<int>& comm,
                                     double resolution,
                                     bool use_cpm) {
  const int N = g.N;
  if (N <= 0) return 0.0;
  if (!use_cpm && g.m2 <= 0.0) return 0.0;

  int max_c = 0;
  for (int i = 0; i < N; ++i) if (comm[i] > max_c) max_c = comm[i];
  int C = max_c + 1;
  std::vector<double> c_wt(C, 0.0);
  double in_wt = 0.0;

  for (int u = 0; u < N; ++u) {
    int cu = comm[u];
    c_wt[cu] += use_cpm ? 1.0 : g.deg[u];
    for (int64_t e = g.ptr[u]; e < g.ptr[u + 1]; ++e) {
      if (comm[g.to[e]] == cu) in_wt += g.wt[e];
    }
  }
  if (use_cpm) {
    // igraph CPM quality: sum_c (e_c / 2 - gamma * C(n_c, 2)) / m_or_1
    // Note: in_wt counts every undirected internal edge twice (u->v and v->u)
    double penalty = 0.0;
    for (int c = 0; c < C; ++c) {
      penalty += c_wt[c] * (c_wt[c] - 1.0) * 0.5;
    }
    return 0.5 * in_wt - resolution * penalty;
  } else {
    double sq_sum = 0.0;
    for (int c = 0; c < C; ++c) sq_sum += c_wt[c] * c_wt[c];
    return (in_wt - resolution * sq_sum / g.m2) / g.m2;
  }
}

// Exact Seurat 5.4.0 GroupSingletons on CSR (average connectivity, sequential in ID order)
static void leiden_group_singletons_csr(const LeidenCSR& g,
                                        std::vector<int>& cl_vec,
                                        uint64_t seed_val,
                                        bool relabel) {
  const int N = g.N;
  if (N <= 0) return;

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

      for (int64_t e = g.ptr[u]; e < g.ptr[u + 1]; ++e) {
        int v = g.to[e];
        double w = g.wt[e];
        if (v == u || w <= 0.0) continue;
        int cv = dense_cl[v];
        if (!is_target[cv] || cl_sz[cv] <= 0) continue;
        if (s_stamp[cv] != stamp_val) {
          s_stamp[cv] = stamp_val;
          s_wt[cv] = w;
          s_touched.push_back(cv);
        } else {
          s_wt[cv] += w;
        }
      }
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

static void relabel_size_desc(std::vector<int>& cl) {
  const int N = static_cast<int>(cl.size());
  if (N <= 0) return;
  int max_c = 0;
  for (int i = 0; i < N; ++i) if (cl[i] > max_c) max_c = cl[i];
  int C = max_c + 1;
  std::vector<int> sz(C, 0);
  for (int i = 0; i < N; ++i) sz[cl[i]]++;
  std::vector<int> active;
  active.reserve(C);
  for (int c = 0; c < C; ++c) if (sz[c] > 0) active.push_back(c);
  std::sort(active.begin(), active.end(), [&](int a, int b) {
    if (sz[a] != sz[b]) return sz[a] > sz[b];
    return a < b;
  });
  std::vector<int> remap(C, 0);
  for (size_t k = 0; k < active.size(); ++k) remap[active[k]] = static_cast<int>(k);
  for (int i = 0; i < N; ++i) cl[i] = remap[cl[i]];
}

// ----------------------------------------------------------------------------
// Core Single-Resolution Exact Traag 2019 Leiden Engine
//   * `inner_threads` parallelizes Refinement (across disjoint coarse communities)
//     and Aggregation (across supernodes) cleanly & deterministically!
//   * Local Moving stays strictly sequential to guarantee monotonic gain.
// ----------------------------------------------------------------------------
struct LeidenRunOut {
  std::vector<int> raw_cl;
  std::vector<int> final_cl;
  double quality = 0.0;
};

static LeidenRunOut run_single_leiden(const LeidenCSR& g0,
                                      double resolution,
                                      bool use_cpm,
                                      double beta,
                                      int n_iterations,
                                      uint64_t seed_val,
                                      bool group_singletons,
                                      int inner_threads) {
  LeidenRunOut res;
  const int N = g0.N;
  res.raw_cl.resize(N);
  for (int i = 0; i < N; ++i) res.raw_cl[i] = i;

  if (N <= 1 || (!use_cpm && g0.m2 <= 0.0)) {
    res.final_cl = res.raw_cl;
    res.quality = 0.0;
    return res;
  }

  const double gamma_eff = use_cpm ? resolution : (resolution / g0.m2);
  const int T_in = std::max(1, inner_threads);
  const int max_outer = (n_iterations <= 0) ? 100 : n_iterations;

  // Base Level-0 node weights (conserved through all coarsening levels!)
  std::vector<double> wt0(N, 1.0);
  if (!use_cpm) {
    for (int i = 0; i < N; ++i) wt0[i] = g0.deg[i];
  }

  // Current best Level-0 partition carried across outer iterations
  std::vector<int> cur_partition(N);
  for (int i = 0; i < N; ++i) cur_partition[i] = i;

  std::mt19937_64 rng(seed_val);

  for (int outer = 0; outer < max_outer; ++outer) {
    bool outer_improved = false;

    // Level-0 uses const pointers directly to shared read-only g0 (ZERO copy!)
    int cur_n = N;
    const int64_t* cur_ptr = g0.ptr.data();
    const int*     cur_to  = g0.to.data();
    const double*  cur_wt  = g0.wt.data();
    const double*  cur_nw  = wt0.data();

    // Private coarse graph buffers (allocated ONLY at level >= 1)
    std::vector<int64_t> priv_ptr;
    std::vector<int>     priv_to;
    std::vector<double>  priv_wt;
    std::vector<double>  priv_nw;

    // Mapping from original cell 0..N-1 to its current graph vertex 0..cur_n-1
    std::vector<int> orig_to_cur(N);
    for (int i = 0; i < N; ++i) orig_to_cur[i] = i;

    // Initial community assignment on Level 0 = cur_partition from previous outer iteration
    std::vector<int> comm = cur_partition;

    for (int level = 0; level < 64; ++level) {
      // Compact community IDs to 0 .. n_comm - 1
      int max_cid = 0;
      for (int u = 0; u < cur_n; ++u) if (comm[u] > max_cid) max_cid = comm[u];
      std::vector<int> cid_map(max_cid + 1, -1);
      int n_comm = 0;
      for (int u = 0; u < cur_n; ++u) {
        int c = comm[u];
        if (cid_map[c] < 0) cid_map[c] = n_comm++;
        comm[u] = cid_map[c];
      }

      // ----------------------------------------------------------------------
      // Phase 1: Fast Local Moving (strictly sequential, monotonic gain!)
      // ----------------------------------------------------------------------
      std::vector<double> comm_wt(cur_n, 0.0);
      std::vector<int>    comm_sz(cur_n, 0);
      for (int u = 0; u < cur_n; ++u) {
        comm_wt[comm[u]] += cur_nw[u];
        comm_sz[comm[u]]++;
      }

      // Free list of empty community IDs so a vertex can split into a new singleton community
      std::vector<int> empty_comms;
      empty_comms.reserve(cur_n);
      for (int c = n_comm; c < cur_n; ++c) empty_comms.push_back(c);

      // Random vertex visit order
      std::vector<int> order(cur_n);
      for (int u = 0; u < cur_n; ++u) order[u] = u;
      for (int i = cur_n - 1; i > 0; --i) {
        int j = static_cast<int>(rng() % static_cast<uint64_t>(i + 1));
        std::swap(order[i], order[j]);
      }

      int q_cap = cur_n + 1;
      std::vector<int>     q_buf(q_cap);
      std::vector<uint8_t> in_q(cur_n, 1);
      int q_head = 0, q_tail = 0;
      for (int i = 0; i < cur_n; ++i) q_buf[q_tail++] = order[i];

      std::vector<int>    stamp(cur_n, -1);
      std::vector<double> w_comm(cur_n, 0.0);
      std::vector<int>    touched;
      touched.reserve(256);
      int stamp_id = 0;

      bool level_moved = false;
      int64_t max_pops = static_cast<int64_t>(cur_n) * 32LL;
      int64_t pops = 0;

      while (q_head != q_tail && pops < max_pops) {
        int u = q_buf[q_head++];
        if (q_head == q_cap) q_head = 0;
        in_q[u] = 0;
        pops++;

        const int64_t es = cur_ptr[u], ee = cur_ptr[u + 1];
        const double wu = cur_nw[u];
        const int c0 = comm[u];
        const bool was_singleton = (comm_sz[c0] == 1);

        comm_wt[c0] -= wu;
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
          double ew = cur_wt[e];
          if (cv == c0) {
            w_c0 += ew;
          } else {
            if (stamp[cv] != stamp_id) {
              stamp[cv] = stamp_id;
              w_comm[cv] = ew;
              touched.push_back(cv);
            } else {
              w_comm[cv] += ew;
            }
          }
        }

        const double stay_score = w_c0 - gamma_eff * wu * comm_wt[c0];
        const double eps_gain = 1e-12 * std::max(1.0, wu);
        int best_c = c0;
        double best_score = stay_score;

        // Consider moving to an empty community (score = 0.0) if not already singleton
        bool use_empty = false;
        if (!was_singleton && 0.0 > best_score + eps_gain && !empty_comms.empty()) {
          best_score = 0.0;
          use_empty = true;
        }

        for (int cv : touched) {
          double sc = w_comm[cv] - gamma_eff * wu * comm_wt[cv];
          if (sc > best_score + eps_gain) {
            best_score = sc;
            best_c = cv;
            use_empty = false;
          }
        }

        if (use_empty) {
          best_c = empty_comms.back();
          empty_comms.pop_back();
        }

        if (best_c != c0) {
          if (comm_sz[c0] == 0) {
            comm_wt[c0] = 0.0;
            empty_comms.push_back(c0);
          }
          comm[u] = best_c;
          comm_wt[best_c] += wu;
          comm_sz[best_c]++;
          level_moved = true;

          for (int64_t e = es; e < ee; ++e) {
            int v = cur_to[e];
            if (v != u && comm[v] != best_c && !in_q[v]) {
              in_q[v] = 1;
              q_buf[q_tail++] = v;
              if (q_tail == q_cap) q_tail = 0;
            }
          }
        } else {
          comm_wt[c0] += wu;
          comm_sz[c0]++;
        }
      }

      if (level_moved) outer_improved = true;

      // Compact coarse community IDs 0 .. n_coarse - 1
      std::vector<int> coarse_map(cur_n, -1);
      int n_coarse = 0;
      for (int u = 0; u < cur_n; ++u) {
        int c = comm[u];
        if (coarse_map[c] < 0) coarse_map[c] = n_coarse++;
        comm[u] = coarse_map[c];
      }

      // Traag 2019 stopping condition: every node in current graph is its own community
      if (n_coarse == cur_n) {
        break;
      }

      // ----------------------------------------------------------------------
      // Phase 2: Exact Traag 2019 Refinement (PARALLEL across disjoint coarse C!)
      //   Each coarse community C is refined independently with deterministic
      //   per-community RNG -> 100% thread-invariant & guaranteed connected!
      // ----------------------------------------------------------------------
      std::vector<int> c_ptr(n_coarse + 1, 0);
      std::vector<double> C_wt(n_coarse, 0.0);
      for (int u = 0; u < cur_n; ++u) {
        int c = comm[u];
        c_ptr[c + 1]++;
        C_wt[c] += cur_nw[u];
      }
      for (int c = 0; c < n_coarse; ++c) c_ptr[c + 1] += c_ptr[c];
      std::vector<int> c_nodes(cur_n);
      {
        std::vector<int> c_cur = c_ptr;
        for (int u = 0; u < cur_n; ++u) c_nodes[c_cur[comm[u]]++] = u;
      }

      // refined[u] stores local representative global vertex id in [0..cur_n-1]
      std::vector<int> refined(cur_n);
      for (int u = 0; u < cur_n; ++u) refined[u] = u;

      // Map global vertex -> local index inside its coarse community C (O(cur_n))
      std::vector<int> local_pos(cur_n, 0);
      for (int c = 0; c < n_coarse; ++c) {
        for (int p = c_ptr[c]; p < c_ptr[c + 1]; ++p) {
          local_pos[c_nodes[p]] = p - c_ptr[c];
        }
      }

      const bool do_par_ref = (T_in > 1 && n_coarse >= 4 && cur_n >= 2000);
#ifdef _OPENMP
      #pragma omp parallel num_threads(do_par_ref ? T_in : 1) if(do_par_ref)
#endif
      {
        std::vector<int>    loc_order;
        std::vector<double> ext_in_C;
        std::vector<int>    sub_id;
        std::vector<int>    sub_sz;
        std::vector<double> sub_wt;
        std::vector<double> sub_cut;
        std::vector<int>    nb_stamp;
        std::vector<double> nb_wt;
        std::vector<int>    nb_subs;
        std::vector<int>    cand_subs;
        std::vector<double> cand_gains;

#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 1)
#endif
        for (int c = 0; c < n_coarse; ++c) {
          const int c_beg = c_ptr[c];
          const int c_sz  = c_ptr[c + 1] - c_beg;
          if (c_sz <= 1) continue;

          const double total_C_wt = C_wt[c];
          const int* nodes_c = c_nodes.data() + c_beg;

          ext_in_C.assign(c_sz, 0.0);
          sub_id.resize(c_sz);
          sub_sz.assign(c_sz, 1);
          sub_wt.resize(c_sz);
          sub_cut.resize(c_sz);
          nb_stamp.assign(c_sz, -1);
          nb_wt.assign(c_sz, 0.0);
          loc_order.resize(c_sz);

          for (int lu = 0; lu < c_sz; ++lu) {
            int u = nodes_c[lu];
            sub_id[lu] = lu;
            sub_wt[lu] = cur_nw[u];
            loc_order[lu] = lu;
            double e_in = 0.0;
            for (int64_t e = cur_ptr[u]; e < cur_ptr[u + 1]; ++e) {
              int v = cur_to[e];
              if (v != u && comm[v] == c) e_in += cur_wt[e];
            }
            ext_in_C[lu] = e_in;
            sub_cut[lu]  = e_in;
          }

          // Deterministic per-community RNG (100% invariant to thread count!)
          uint64_t c_seed = leiden_splitmix64(
            seed_val ^ (static_cast<uint64_t>(outer + 1) * 0x9e3779b97f4a7c15ULL) ^
            (static_cast<uint64_t>(level + 1) * 0xbf58476d1ce4e5b9ULL) ^
            static_cast<uint64_t>(nodes_c[0] + 1)
          );
          std::mt19937_64 crng(c_seed);
          for (int i = c_sz - 1; i > 0; --i) {
            int j = static_cast<int>(crng() % static_cast<uint64_t>(i + 1));
            std::swap(loc_order[i], loc_order[j]);
          }

          for (int idx_o = 0; idx_o < c_sz; ++idx_o) {
            int lu = loc_order[idx_o];
            int ru = sub_id[lu];
            // Only merge vertices that are still singletons
            if (sub_sz[ru] != 1) continue;

            int u = nodes_c[lu];
            double wu = cur_nw[u];
            // Well-connected check for singleton u inside C
            if (ext_in_C[lu] < gamma_eff * wu * (total_C_wt - wu) - 1e-12) continue;

            nb_subs.clear();
            for (int64_t e = cur_ptr[u]; e < cur_ptr[u + 1]; ++e) {
              int v = cur_to[e];
              if (v == u || comm[v] != c) continue;
              int rv = sub_id[local_pos[v]];
              if (rv == ru) continue;
              if (nb_stamp[rv] != idx_o) {
                nb_stamp[rv] = idx_o;
                nb_wt[rv] = cur_wt[e];
                nb_subs.push_back(rv);
              } else {
                nb_wt[rv] += cur_wt[e];
              }
            }
            if (nb_subs.empty()) continue;

            cand_subs.clear();
            cand_gains.clear();
            double max_gain = -1.0;

            for (int rv : nb_subs) {
              // Well-connected check for target sub-community rv inside C
              double wr = sub_wt[rv];
              if (sub_cut[rv] < gamma_eff * wr * (total_C_wt - wr) - 1e-12) continue;
              double gain = nb_wt[rv] - gamma_eff * wu * wr;
              if (gain >= -1e-12) {
                if (gain < 0.0) gain = 0.0;
                cand_subs.push_back(rv);
                cand_gains.push_back(gain);
                if (gain > max_gain) max_gain = gain;
              }
            }
            if (cand_subs.empty()) continue;

            int chosen_rv = cand_subs[0];
            if (cand_subs.size() > 1) {
              if (beta <= 1e-12) {
                size_t best_i = 0;
                for (size_t k = 1; k < cand_gains.size(); ++k) {
                  if (cand_gains[k] > cand_gains[best_i]) best_i = k;
                }
                chosen_rv = cand_subs[best_i];
              } else {
                // Exact Traag 2019 / igraph softmax sampling: P(rv) ~ exp(gain / beta)
                double sum_exp = 0.0;
                for (size_t k = 0; k < cand_gains.size(); ++k) {
                  double z = (cand_gains[k] - max_gain) / beta;
                  double p = (z > -700.0) ? std::exp(z) : 0.0;
                  cand_gains[k] = p;
                  sum_exp += p;
                }
                if (sum_exp > 0.0) {
                  double r_draw = (static_cast<double>(crng() >> 11) * (1.0 / 9007199254740992.0)) * sum_exp;
                  double acc = 0.0;
                  chosen_rv = cand_subs.back();
                  for (size_t k = 0; k < cand_gains.size(); ++k) {
                    acc += cand_gains[k];
                    if (r_draw <= acc) {
                      chosen_rv = cand_subs[k];
                      break;
                    }
                  }
                }
              }
            }

            // Merge singleton lu into chosen_rv
            sub_id[lu] = chosen_rv;
            sub_sz[ru] = 0;
            sub_sz[chosen_rv]++;
            sub_wt[chosen_rv] += wu;
            sub_cut[chosen_rv] += ext_in_C[lu] - 2.0 * nb_wt[chosen_rv];
          }

          for (int lu = 0; lu < c_sz; ++lu) {
            refined[nodes_c[lu]] = nodes_c[sub_id[lu]];
          }
        }
      }

      // Compact refined community IDs 0 .. new_n - 1
      std::vector<int> ref_map(cur_n, -1);
      int new_n = 0;
      for (int u = 0; u < cur_n; ++u) {
        int r = refined[u];
        if (ref_map[r] < 0) ref_map[r] = new_n++;
        refined[u] = ref_map[r];
      }

      // Guard: if refinement could not merge any nodes at all, stop coarsening
      if (new_n >= cur_n) {
        break;
      }

      // Update global mapping orig_to_cur -> refined supernodes (guaranteed connected!)
      for (int i = 0; i < N; ++i) {
        orig_to_cur[i] = refined[orig_to_cur[i]];
      }

      // Dual-partition inheritance: each refined supernode inherits its coarse community ID!
      std::vector<int> next_comm(new_n, 0);
      std::vector<int> r_ptr(new_n + 1, 0);
      for (int u = 0; u < cur_n; ++u) {
        int r = refined[u];
        r_ptr[r + 1]++;
        next_comm[r] = comm[u];
      }
      for (int r = 0; r < new_n; ++r) r_ptr[r + 1] += r_ptr[r];
      std::vector<int> r_nodes(cur_n);
      {
        std::vector<int> r_cur = r_ptr;
        for (int u = 0; u < cur_n; ++u) r_nodes[r_cur[refined[u]]++] = u;
      }

      // ----------------------------------------------------------------------
      // Phase 3: Deterministic Parallel Supernode Aggregation (Coarsening)
      // ----------------------------------------------------------------------
      std::vector<double> next_nw(new_n, 0.0);
      std::vector<int64_t> next_ptr(new_n + 1, 0);
      std::vector<std::vector<int>>    row_to(new_n);
      std::vector<std::vector<double>> row_wt(new_n);

      const bool do_par_agg = (T_in > 1 && new_n >= 64 && cur_n >= 2000);
#ifdef _OPENMP
      #pragma omp parallel num_threads(do_par_agg ? T_in : 1) if(do_par_agg)
#endif
      {
        std::vector<int>    a_stamp(new_n, -1);
        std::vector<double> a_wt(new_n, 0.0);
        std::vector<int>    a_touched;
        a_touched.reserve(256);

#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 16)
#endif
        for (int r = 0; r < new_n; ++r) {
          a_touched.clear();
          double w_sum = 0.0;
          for (int idx = r_ptr[r]; idx < r_ptr[r + 1]; ++idx) {
            int u = r_nodes[idx];
            w_sum += cur_nw[u];
            for (int64_t e = cur_ptr[u]; e < cur_ptr[u + 1]; ++e) {
              int rv = refined[cur_to[e]];
              if (rv == r) continue;
              if (a_stamp[rv] != r) {
                a_stamp[rv] = r;
                a_wt[rv] = cur_wt[e];
                a_touched.push_back(rv);
              } else {
                a_wt[rv] += cur_wt[e];
              }
            }
          }
          next_nw[r] = w_sum;
          if (!a_touched.empty()) {
            std::sort(a_touched.begin(), a_touched.end());
            row_to[r].resize(a_touched.size());
            row_wt[r].resize(a_touched.size());
            for (size_t k = 0; k < a_touched.size(); ++k) {
              row_to[r][k] = a_touched[k];
              row_wt[r][k] = a_wt[a_touched[k]];
            }
          }
          next_ptr[r + 1] = static_cast<int64_t>(a_touched.size());
        }
      }

      for (int r = 0; r < new_n; ++r) next_ptr[r + 1] += next_ptr[r];
      std::vector<int>    next_to(next_ptr[new_n]);
      std::vector<double> next_wt(next_ptr[new_n]);
      for (int r = 0; r < new_n; ++r) {
        size_t sz = row_to[r].size();
        if (sz > 0) {
          std::memcpy(next_to.data() + next_ptr[r], row_to[r].data(), sz * sizeof(int));
          std::memcpy(next_wt.data() + next_ptr[r], row_wt[r].data(), sz * sizeof(double));
        }
      }

      cur_n = new_n;
      priv_ptr.swap(next_ptr);
      priv_to.swap(next_to);
      priv_wt.swap(next_wt);
      priv_nw.swap(next_nw);
      cur_ptr = priv_ptr.data();
      cur_to  = priv_to.data();
      cur_wt  = priv_wt.data();
      cur_nw  = priv_nw.data();
      comm.swap(next_comm);

      if (cur_n <= 1) break;
    }

    // Current outer iteration finished; orig_to_cur holds the 100%-connected refined partition
    cur_partition = std::move(orig_to_cur);
    if (!outer_improved) break;
  }

  // Relabel raw Leiden partition size-descending (preserves 100% connectivity!)
  relabel_size_desc(cur_partition);
  res.raw_cl = cur_partition;
  res.final_cl = cur_partition;
  if (group_singletons) {
    leiden_group_singletons_csr(g0, res.final_cl, seed_val, /*relabel=*/true);
  }
  res.quality = compute_quality_level0(g0, res.final_cl, resolution, use_cpm);
  return res;
}

static List run_leiden_multi_res(const LeidenCSR& g0,
                                 const NumericVector& resolutions,
                                 const std::string& objective_function,
                                 double beta,
                                 int n_iterations,
                                 int seed,
                                 bool group_singletons,
                                 int n_threads,
                                 bool show_progress) {
  int R_cnt = resolutions.size();
  if (R_cnt < 1) stop("resolutions must be non-empty");
  bool use_cpm = false;
  if (objective_function == "CPM" || objective_function == "cpm") {
    use_cpm = true;
  } else if (objective_function != "modularity") {
    stop("objective_function must be 'modularity' or 'CPM'");
  }
  if (!std::isfinite(beta) || beta < 0.0) stop("beta must be finite and >= 0");

  int T_tot = effective_threads(n_threads);
  // Allocate outer threads across resolutions and remaining threads inside each resolution
  int T_outer = std::min(T_tot, R_cnt);
  int T_inner = std::max(1, T_tot / std::max(1, T_outer));

  std::vector<LeidenRunOut> outs(R_cnt);
  FastSCProgress prog("Leiden", R_cnt, show_progress, false, "res", 150, g0.N >= 10000);

  if (R_cnt == 1) {
    uint64_t sv = leiden_splitmix64(static_cast<uint64_t>(seed) ^ 0x9e3779b97f4a7c15ULL);
    outs[0] = run_single_leiden(
      g0, resolutions[0], use_cpm, beta, n_iterations, sv, group_singletons, T_tot
    );
    prog.add(1);
  } else {
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 1) num_threads(T_outer)
#endif
    for (int r = 0; r < R_cnt; ++r) {
      uint64_t sv = leiden_splitmix64(
        static_cast<uint64_t>(seed) ^ (static_cast<uint64_t>(r + 1) * 0x9e3779b97f4a7c15ULL)
      );
      outs[r] = run_single_leiden(
        g0, resolutions[r], use_cpm, beta, n_iterations, sv, group_singletons, T_inner
      );
      prog.add(1);
    }
  }

  {
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%d cells x %d res (%s)",
                  g0.N, R_cnt, use_cpm ? "CPM" : "modularity");
    prog.finish(sum_buf);
  }

  List cl_list(R_cnt);
  List raw_list(R_cnt);
  NumericVector qual_vec(R_cnt);
  for (int r = 0; r < R_cnt; ++r) {
    IntegerVector cv(g0.N), rv(g0.N);
    if (g0.N > 0) {
      std::memcpy(cv.begin(), outs[r].final_cl.data(), static_cast<size_t>(g0.N) * sizeof(int));
      std::memcpy(rv.begin(), outs[r].raw_cl.data(),   static_cast<size_t>(g0.N) * sizeof(int));
    }
    cl_list[r]  = cv;
    raw_list[r] = rv;
    qual_vec[r] = outs[r].quality;
  }

  return List::create(
    _["clusters"]     = cl_list,
    _["raw_clusters"] = raw_list,
    _["quality"]      = qual_vec,
    _["modularity"]   = qual_vec
  );
}

} // anonymous namespace

// ============================================================================
// Exported Rcpp Entrypoint 1: Native CSR Leiden directly on dgCMatrix SNN
// ============================================================================
// [[Rcpp::export]]
List fast_leiden_cpp(const S4& snn_mat,
                     const NumericVector& resolutions,
                     std::string objective_function = "modularity",
                     double beta = 0.01,
                     int n_iterations = 10,
                     int seed = 0,
                     bool group_singletons = true,
                     int n_threads = 24,
                     bool show_progress = false) {
  LeidenCSR g0 = build_csr_from_dgc(snn_mat);
  return run_leiden_multi_res(
    g0, resolutions, objective_function, beta, n_iterations,
    seed, group_singletons, n_threads, show_progress
  );
}

// ============================================================================
// Exported Rcpp Entrypoint 2: Native CSR Leiden directly on SNN edge list
//   (Eliminates dgCMatrix + igraph construction completely in cluster.R!)
// ============================================================================
// [[Rcpp::export]]
List fast_leiden_edgelist_cpp(int n_nodes,
                              const IntegerVector& from1,
                              const IntegerVector& to1,
                              const NumericVector& weight,
                              const NumericVector& resolutions,
                              std::string objective_function = "modularity",
                              double beta = 0.01,
                              int n_iterations = 2,
                              int seed = 0,
                              bool group_singletons = false,
                              int n_threads = 24,
                              bool show_progress = false) {
  LeidenCSR g0 = build_csr_from_edgelist(n_nodes, from1, to1, weight);
  return run_leiden_multi_res(
    g0, resolutions, objective_function, beta, n_iterations,
    seed, group_singletons, n_threads, show_progress
  );
}
