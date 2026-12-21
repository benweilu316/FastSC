// ============================================================================
// FastSC v3.0 — Zero-Copy Multi-Layer 40-Core Downstream Engines
// 1. fast_module_score_cpp : Exact Seurat AddModuleScore (collapsed linear weights)
// 2. fast_ucell_cpp        : Exact UCell Mann-Whitney U rank scoring (0-copy counts)
// 3. fast_pseudobulk_cpp   : Exact Multi-Layer Pseudobulk aggregation (counts+mean+pct)
// 4. fast_gene_cor_cpp     : Zero-Dense Exact Pearson & Tie-Corrected Spearman scan
// ============================================================================

#include "fastsc_common.h"

using namespace Rcpp;
using namespace fastsc;

// ============================================================================
// 1. Exact Seurat AddModuleScore via Collapsed Sparse Linear Weights
//    Pre-collapses all target (+1/|S|) and control (-1/(|S|*ctrl)) weights into
//    a CSR gene->module map, then computes ALL modules in ONE parallel pass!
// ============================================================================
// [[Rcpp::export]]
NumericMatrix fast_module_score_cpp(const List& counts_list,
                                    const NumericVector& cell_umi,
                                    const IntegerVector& gene_idx1,   // 1-based gene indices
                                    const IntegerVector& mod_idx1,    // 1-based module indices
                                    const NumericVector& weights,     // collapsed weight per (gene, mod)
                                    int n_modules,
                                    double scale_factor = 10000.0,
                                    int n_threads = 24,
                                    bool show_progress = false) {
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());
  if (static_cast<int64_t>(cell_umi.size()) != N) stop("cell_umi length mismatch");
  int E = gene_idx1.size();
  if (mod_idx1.size() != E || weights.size() != E) stop("gene/mod/weights length mismatch");
  if (n_modules < 1) stop("n_modules must be >= 1");

  // Build CSR index: gene g -> list of (mod_id, weight)
  std::vector<int> g_ptr(G + 1, 0);
  for (int e = 0; e < E; ++e) {
    int g = gene_idx1[e] - 1;
    if (g >= 0 && g < G) g_ptr[g + 1]++;
  }
  for (int g = 0; g < G; ++g) g_ptr[g + 1] += g_ptr[g];
  std::vector<int>    g_mod(g_ptr[G]);
  std::vector<double> g_wt(g_ptr[G]);
  std::vector<int>    cur = g_ptr;
  for (int e = 0; e < E; ++e) {
    int g = gene_idx1[e] - 1;
    int m = mod_idx1[e] - 1;
    if (g >= 0 && g < G && m >= 0 && m < n_modules) {
      int pos = cur[g]++;
      g_mod[pos] = m;
      g_wt[pos]  = weights[e];
    }
  }

  std::vector<int64_t> col_off(K + 1, 0);
  for (int k = 0; k < K; ++k) col_off[k + 1] = col_off[k] + views[k].ncol;

  int T = effective_threads(n_threads);
  const double* umi = cell_umi.begin();

  // Compute row-major scores (N x n_modules), then copy to R column-major matrix
  std::vector<double> scores(static_cast<size_t>(N) * n_modules, 0.0);
  FastSCProgress prog("ModuleScore", N, show_progress, false, "cells", 150, N >= 5000);

  for (int k = 0; k < K; ++k) {
    const auto& v = views[k];
    int64_t off = col_off[k];
    Rcpp::checkUserInterrupt();
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      int local_done = 0;
#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 256)
#endif
      for (int j = 0; j < v.ncol; ++j) {
        int64_t gcell = off + j;
        double u = umi[gcell];
        if (u > 0.0) {
          double inv_u = scale_factor / u;
          double* sc = &scores[static_cast<size_t>(gcell) * n_modules];
          int ps = v.p[j], pe = v.p[j + 1];
          for (int idx = ps; idx < pe; ++idx) {
            int g = v.i[idx];
            int gs = g_ptr[g], ge = g_ptr[g + 1];
            if (gs == ge) continue;
            double lv = std::log1p(v.x[idx] * inv_u);
            for (int p = gs; p < ge; ++p) {
              sc[g_mod[p]] += lv * g_wt[p];
            }
          }
        }
        if (++local_done >= 512) {
          prog.add(local_done);
          local_done = 0;
        }
      }
      if (local_done > 0) prog.add(local_done);
    }
  }
  {
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%lld cells x %d modules",
                  static_cast<long long>(N), n_modules);
    prog.finish(sum_buf);
  }

  NumericMatrix out(N, n_modules);
  double* optr = out.begin();
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int64_t j = 0; j < N; ++j) {
    const double* sc = &scores[static_cast<size_t>(j) * n_modules];
    for (int m = 0; m < n_modules; ++m) {
      optr[static_cast<size_t>(m) * N + j] = sc[m];
    }
  }
  return out;
}

// ============================================================================
// 2. Exact Parallel UCell Mann-Whitney U Rank Scoring (Andreatta & Carmona 2021)
//    Exact match to UCell::AddModuleScore_UCell (average ties, maxRank cutoff):
//    Since log1p(c * sf / u) is strictly monotonic in c within each cell,
//    ranking raw counts directly is 100% identical to ranking LogNorm data!
// ============================================================================
// [[Rcpp::export]]
NumericMatrix fast_ucell_cpp(const List& counts_list,
                             const List& pos_gene_lists, // list of 1-based integer vectors
                             const List& neg_gene_lists, // list of 1-based integer vectors (may be empty)
                             const IntegerVector& pos_n_missing,
                             const IntegerVector& neg_n_missing,
                             int max_rank = 1500,
                             double w_neg = 1.0,
                             int n_threads = 24,
                             bool show_progress = false) {
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());
  int M = pos_gene_lists.size();
  if (M < 1) stop("pos_gene_lists must contain >= 1 signature");
  if (neg_gene_lists.size() != M || pos_n_missing.size() != M || neg_n_missing.size() != M) {
    stop("neg_gene_lists / missing count length mismatch");
  }
  if (max_rank < 1) stop("max_rank must be >= 1");

  // Flatten positive & negative gene sets and build fast gene membership lookup
  std::vector<std::vector<int>> pos_sets(M), neg_sets(M);
  std::vector<uint8_t> gene_needed(G, 0);
  for (int m = 0; m < M; ++m) {
    IntegerVector pv = pos_gene_lists[m];
    for (int i = 0; i < pv.size(); ++i) {
      int g = pv[i] - 1;
      if (g >= 0 && g < G) { pos_sets[m].push_back(g); gene_needed[g] = 1; }
    }
    IntegerVector nv = neg_gene_lists[m];
    for (int i = 0; i < nv.size(); ++i) {
      int g = nv[i] - 1;
      if (g >= 0 && g < G) { neg_sets[m].push_back(g); gene_needed[g] = 1; }
    }
  }

  // Compact mapping for only genes appearing in at least one signature (tiny array -> L1 cache!)
  std::vector<int> g2loc(G, -1);
  int n_sig_genes = 0;
  for (int g = 0; g < G; ++g) {
    if (gene_needed[g]) g2loc[g] = n_sig_genes++;
  }
  for (int m = 0; m < M; ++m) {
    for (int& g : pos_sets[m]) g = g2loc[g];
    for (int& g : neg_sets[m]) g = g2loc[g];
  }

  std::vector<int64_t> col_off(K + 1, 0);
  for (int k = 0; k < K; ++k) col_off[k + 1] = col_off[k] + views[k].ncol;

  int T = effective_threads(n_threads);
  std::vector<double> scores(static_cast<size_t>(N) * M, 0.0);
  const double max_r_plus1 = static_cast<double>(max_rank) + 1.0;

  struct GeneVal { double val; int g_loc; };
  FastSCProgress prog("UCell", N, show_progress, false, "cells", 150, N >= 5000);

  for (int k = 0; k < K; ++k) {
    const auto& v = views[k];
    int64_t off = col_off[k];
    Rcpp::checkUserInterrupt();
#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      std::vector<GeneVal> buf;
      buf.reserve(4096);
      std::vector<double> ranks(std::max(1, n_sig_genes), max_r_plus1);
      std::vector<int> touched;
      touched.reserve(std::max(1, n_sig_genes));
      int local_done = 0;

#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 128)
#endif
      for (int j = 0; j < v.ncol; ++j) {
        int ps = v.p[j], pe = v.p[j + 1];
        int nz = pe - ps;
        double* sc = &scores[static_cast<size_t>(off + j) * M];
        if (nz > 0 && n_sig_genes > 0) {
          buf.clear();
          for (int idx = ps; idx < pe; ++idx) {
            double val = v.x[idx];
            if (val > 0.0) {
              buf.push_back({val, g2loc[v.i[idx]]});
            }
          }
          int n_pos = static_cast<int>(buf.size());
          if (n_pos > 0) {
            int sort_end = n_pos;
            if (n_pos > max_rank) {
              std::nth_element(buf.begin(), buf.begin() + (max_rank - 1), buf.end(),
                               [](const GeneVal& a, const GeneVal& b) { return a.val > b.val; });
              double cut_val = buf[max_rank - 1].val;
              auto mid = std::partition(buf.begin(), buf.end(),
                                        [cut_val](const GeneVal& a) { return a.val >= cut_val; });
              sort_end = static_cast<int>(mid - buf.begin());
            }
            std::sort(buf.begin(), buf.begin() + sort_end,
                      [](const GeneVal& a, const GeneVal& b) { return a.val > b.val; });

            touched.clear();
            int cur = 0;
            while (cur < sort_end) {
              double v0 = buf[cur].val;
              int nxt = cur + 1;
              while (nxt < sort_end && buf[nxt].val == v0) nxt++;
              double mr = 0.5 * static_cast<double>((cur + 1) + nxt);
              if (mr <= static_cast<double>(max_rank)) {
                for (int q = cur; q < nxt; ++q) {
                  int gl = buf[q].g_loc;
                  if (gl >= 0) {
                    ranks[gl] = mr;
                    touched.push_back(gl);
                  }
                }
              } else {
                break;
              }
              cur = nxt;
            }

            for (int m = 0; m < M; ++m) {
              auto calc_u = [&](const std::vector<int>& s, int n_miss) -> double {
                int ls_present = static_cast<int>(s.size());
                int ls = ls_present + std::max(0, n_miss);
                if (ls == 0) return 0.0;
                double rsum = static_cast<double>(std::max(0, n_miss)) * max_r_plus1;
                bool any_sig = false;
                for (int gl : s) {
                  double r = ranks[gl];
                  if (r <= static_cast<double>(max_rank)) any_sig = true;
                  rsum += r;
                }
                if (!any_sig) return 0.0;
                double u_val = rsum - 0.5 * static_cast<double>(ls) * static_cast<double>(ls + 1);
                double auc = 1.0 - u_val / (static_cast<double>(ls) * static_cast<double>(max_rank));
                return std::max(0.0, auc);
              };
              double up = calc_u(pos_sets[m], pos_n_missing[m]);
              double un = (neg_sets[m].empty() && neg_n_missing[m] <= 0) ? 0.0 : calc_u(neg_sets[m], neg_n_missing[m]);
              sc[m] = std::max(0.0, up - w_neg * un);
            }

            for (int gl : touched) ranks[gl] = max_r_plus1;
          }
        }
        if (++local_done >= 256) {
          prog.add(local_done);
          local_done = 0;
        }
      }
      if (local_done > 0) prog.add(local_done);
    }
  }
  {
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%lld cells x %d sigs",
                  static_cast<long long>(N), M);
    prog.finish(sum_buf);
  }

  NumericMatrix out(N, M);
  double* optr = out.begin();
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(T)
#endif
  for (int64_t j = 0; j < N; ++j) {
    const double* sc = &scores[static_cast<size_t>(j) * M];
    for (int m = 0; m < M; ++m) {
      optr[static_cast<size_t>(m) * N + j] = sc[m];
    }
  }
  return out;
}

// ============================================================================
// 3. Exact Multi-Layer Zero-Copy Pseudobulk Aggregation
//    Uses group CSR index -> ZERO write contention, handles 1,000s of groups!
// ============================================================================
// [[Rcpp::export]]
List fast_pseudobulk_cpp(const List& counts_list,
                         const IntegerVector& group_id1, // 1..M (0 or NA = skip)
                         int n_groups,
                         const NumericVector& cell_umi,
                         double scale_factor = 10000.0,
                         int n_threads = 24,
                         bool show_progress = false) {
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());
  if (static_cast<int64_t>(group_id1.size()) != N || static_cast<int64_t>(cell_umi.size()) != N)
    stop("group_id1/cell_umi length mismatch");
  if (n_groups < 1) stop("n_groups must be >= 1");

  std::vector<int64_t> col_off(K + 1, 0);
  for (int k = 0; k < K; ++k) col_off[k + 1] = col_off[k] + views[k].ncol;

  // Build group CSR: each entry stores (layer k, local column j, global cell idx)
  struct CellRef { int k; int j; int64_t gcell; };
  std::vector<int64_t> g_ptr(n_groups + 1, 0);
  const int* gptr_in = group_id1.begin();
  for (int64_t idx = 0; idx < N; ++idx) {
    int gr = gptr_in[idx];
    if (gr >= 1 && gr <= n_groups) g_ptr[gr]++;
  }
  for (int m = 0; m < n_groups; ++m) g_ptr[m + 1] += g_ptr[m];

  std::vector<CellRef> g_cells(g_ptr[n_groups]);
  std::vector<int64_t> cur = g_ptr;
  for (int k = 0; k < K; ++k) {
    int64_t off = col_off[k];
    int nc = views[k].ncol;
    for (int j = 0; j < nc; ++j) {
      int gr = gptr_in[off + j];
      if (gr >= 1 && gr <= n_groups) {
        g_cells[cur[gr - 1]++] = {k, j, off + j};
      }
    }
  }

  int T = effective_threads(n_threads);
  const double* umi = cell_umi.begin();

  NumericMatrix out_counts(G, n_groups);
  NumericMatrix out_mean_log(G, n_groups);
  NumericMatrix out_pct(G, n_groups);
  IntegerVector out_ncells(n_groups);

  double* cnt_ptr = out_counts.begin();
  double* log_ptr = out_mean_log.begin();
  double* pct_ptr = out_pct.begin();

  // Fast cell-parallel path when n_groups < T (e.g., 3-16 samples on 50k-500k cells):
  // keeps all 40 cores saturated instead of idling (T - n_groups) cores!
  size_t per_t_elems = static_cast<size_t>(G) * static_cast<size_t>(n_groups);
  bool use_cell_par = (T > 1) && (n_groups < T) && (n_groups <= 32) &&
                      (g_ptr[n_groups] >= 4096) &&
                      (per_t_elems * static_cast<size_t>(T) * 24ULL <= (512ULL << 20));
  FastSCProgress prog("Pseudobulk", g_ptr[n_groups], show_progress, false, "cells", 150, g_ptr[n_groups] >= 5000);

  if (use_cell_par) {
    for (int m = 0; m < n_groups; ++m) {
      out_ncells[m] = static_cast<int>(g_ptr[m + 1] - g_ptr[m]);
    }
    int64_t n_valid_cells = g_ptr[n_groups];
    std::vector<int> cell_grp(n_valid_cells);
    for (int m = 0; m < n_groups; ++m) {
      for (int64_t p = g_ptr[m]; p < g_ptr[m + 1]; ++p) cell_grp[p] = m;
    }

    std::vector<std::vector<double>>  t_cnt(T, std::vector<double>(per_t_elems, 0.0));
    std::vector<std::vector<double>>  t_log(T, std::vector<double>(per_t_elems, 0.0));
    std::vector<std::vector<int32_t>> t_nz(T,  std::vector<int32_t>(per_t_elems, 0));

#ifdef _OPENMP
    #pragma omp parallel num_threads(T)
#endif
    {
      int tid = current_thread_id();
      double*  lc = t_cnt[tid].data();
      double*  ll = t_log[tid].data();
      int32_t* ln = t_nz[tid].data();
      int local_done = 0;
#ifdef _OPENMP
      #pragma omp for schedule(dynamic, 256)
#endif
      for (int64_t p = 0; p < n_valid_cells; ++p) {
        int m = cell_grp[p];
        size_t off_m = static_cast<size_t>(m) * static_cast<size_t>(G);
        const auto& cr = g_cells[p];
        const auto& v = views[cr.k];
        double u = umi[cr.gcell];
        double inv_u = (u > 0.0) ? (scale_factor / u) : 0.0;
        int ps = v.p[cr.j], pe = v.p[cr.j + 1];
        for (int idx = ps; idx < pe; ++idx) {
          int g = v.i[idx];
          double val = v.x[idx];
          if (val == 0.0) continue;
          size_t pos = off_m + static_cast<size_t>(g);
          lc[pos] += val;
          ll[pos] += std::log1p(val * inv_u);
          ln[pos] += 1;
        }
        if (++local_done >= 512) {
          prog.add(local_done);
          local_done = 0;
        }
      }
      if (local_done > 0) prog.add(local_done);
    }

#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(T)
#endif
    for (int g = 0; g < G; ++g) {
      for (int m = 0; m < n_groups; ++m) {
        int64_t nc = g_ptr[m + 1] - g_ptr[m];
        if (nc == 0) continue;
        size_t pos = static_cast<size_t>(m) * static_cast<size_t>(G) + static_cast<size_t>(g);
        double sc = 0.0, sl = 0.0;
        int64_t sn = 0;
        for (int t = 0; t < T; ++t) {
          sc += t_cnt[t][pos];
          sl += t_log[t][pos];
          sn += t_nz[t][pos];
        }
        double inv_nc = 1.0 / static_cast<double>(nc);
        cnt_ptr[pos] = sc;
        log_ptr[pos] = sl * inv_nc;
        pct_ptr[pos] = static_cast<double>(sn) * inv_nc;
      }
    }
  } else {
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 1) num_threads(T)
#endif
    for (int m = 0; m < n_groups; ++m) {
      int64_t s = g_ptr[m], e = g_ptr[m + 1];
      int64_t nc = e - s;
      out_ncells[m] = static_cast<int>(nc);
      if (nc == 0) continue;

      double* col_c = cnt_ptr + static_cast<size_t>(m) * G;
      double* col_l = log_ptr + static_cast<size_t>(m) * G;
      double* col_p = pct_ptr + static_cast<size_t>(m) * G;
      std::vector<int64_t> nz_c(G, 0);

      for (int64_t p = s; p < e; ++p) {
        const auto& cr = g_cells[p];
        const auto& v = views[cr.k];
        double u = umi[cr.gcell];
        double inv_u = (u > 0.0) ? (scale_factor / u) : 0.0;
        int ps = v.p[cr.j], pe = v.p[cr.j + 1];
        for (int idx = ps; idx < pe; ++idx) {
          int g = v.i[idx];
          double val = v.x[idx];
          if (val == 0.0) continue;
          col_c[g] += val;
          col_l[g] += std::log1p(val * inv_u);
          nz_c[g]  += 1;
        }
      }
      double inv_nc = 1.0 / static_cast<double>(nc);
      for (int g = 0; g < G; ++g) {
        col_l[g] *= inv_nc;
        col_p[g]  = static_cast<double>(nz_c[g]) * inv_nc;
      }
      prog.add(nc);
    }
  }
  {
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%lld cells -> %d groups",
                  static_cast<long long>(g_ptr[n_groups]), n_groups);
    prog.finish(sum_buf);
  }

  return List::create(
    _["counts"]       = out_counts,
    _["mean_lognorm"] = out_mean_log,
    _["pct_expr"]     = out_pct,
    _["n_cells"]      = out_ncells
  );
}

// ============================================================================
// 4. Zero-Dense Exact Genome-Wide Gene Correlation (Pearson & Tie-Corrected Spearman)
//    Scans all G genes against Q continuous targets (e.g. target gene, module score,
//    pseudotime, microbial load) in O(nnz) RAM with 0 dense coercion!
// ============================================================================
// [[Rcpp::export]]
List fast_gene_cor_cpp(const List& counts_list,
                       const NumericMatrix& target_mat, // N x Q
                       const NumericVector& cell_umi,
                       int method = 0,                  // 0 = Pearson (log1p), 1 = Exact Spearman
                       double scale_factor = 10000.0,
                       int min_cells_gene = 10,
                       int n_threads = 24,
                       bool show_progress = false) {
  int G = 0;
  int64_t N = 0;
  auto views = extract_csc_list(counts_list, G, N);
  int K = static_cast<int>(views.size());
  int Q = target_mat.ncol();
  if (static_cast<int64_t>(target_mat.nrow()) != N || static_cast<int64_t>(cell_umi.size()) != N)
    stop("target_mat/cell_umi length mismatch");
  if (Q < 1) stop("target_mat must have >= 1 column");

  int T = effective_threads(n_threads);
  const double* umi = cell_umi.begin();
  std::vector<int64_t> col_off(K + 1, 0);
  for (int k = 0; k < K; ++k) col_off[k + 1] = col_off[k] + views[k].ncol;

  // Preprocess each target column y_q into zero-mean unit-L2-norm vector Y_norm (N x Q row-major)
  // For Spearman (method == 1), replace y_q with exact average mid-ranks first!
  std::vector<double> Y_norm(static_cast<size_t>(N) * Q, 0.0);
  std::vector<uint8_t> y_valid(Q, 0);
  const double* tptr = target_mat.begin();

  for (int q = 0; q < Q; ++q) {
    const double* y_col = tptr + static_cast<size_t>(q) * N;
    std::vector<double> yv(N);
    if (method == 0) {
      for (int64_t j = 0; j < N; ++j) yv[j] = std::isfinite(y_col[j]) ? y_col[j] : 0.0;
    } else {
      // Exact average mid-ranks for target column q
      std::vector<std::pair<double, int64_t>> pairs(N);
      for (int64_t j = 0; j < N; ++j) {
        pairs[j] = {std::isfinite(y_col[j]) ? y_col[j] : 0.0, j};
      }
      std::sort(pairs.begin(), pairs.end(),
                [](const auto& a, const auto& b) { return a.first < b.first; });
      int64_t cur = 0;
      while (cur < N) {
        double v0 = pairs[cur].first;
        int64_t nxt = cur + 1;
        while (nxt < N && pairs[nxt].first == v0) nxt++;
        double mr = 0.5 * static_cast<double>((cur + 1) + nxt);
        for (int64_t p = cur; p < nxt; ++p) yv[pairs[p].second] = mr;
        cur = nxt;
      }
    }
    long double sum_y = 0.0L;
    for (int64_t j = 0; j < N; ++j) sum_y += static_cast<long double>(yv[j]);
    double mean_y = static_cast<double>(sum_y / static_cast<long double>(N));
    long double ss_y = 0.0L;
    for (int64_t j = 0; j < N; ++j) {
      double d = yv[j] - mean_y;
      yv[j] = d;
      ss_y += static_cast<long double>(d) * static_cast<long double>(d);
    }
    if (ss_y > 1e-24L) {
      y_valid[q] = 1;
      double inv_norm = 1.0 / std::sqrt(static_cast<double>(ss_y));
      for (int64_t j = 0; j < N; ++j) {
        Y_norm[static_cast<size_t>(j) * Q + q] = yv[j] * inv_norm;
      }
    }
  }

  NumericMatrix out_r(G, Q);
  NumericMatrix out_p(G, Q);
  NumericMatrix out_log10p(G, Q);
  std::fill(out_r.begin(), out_r.end(), 0.0);
  std::fill(out_p.begin(), out_p.end(), 1.0);
  std::fill(out_log10p.begin(), out_log10p.end(), 0.0);
  double* r_ptr  = out_r.begin();
  double* p_ptr  = out_p.begin();
  double* lp_ptr = out_log10p.begin();

  auto r_to_pval = [&](double r, double& pval, double& log10p) {
    if (!std::isfinite(r) || N <= 2) { pval = 1.0; log10p = 0.0; return; }
    double ar = std::min(1.0 - 1e-15, std::abs(r));
    if (ar < 1e-15) { pval = 1.0; log10p = 0.0; return; }
    double df = static_cast<double>(N - 2);
    double t_stat = ar * std::sqrt(df / (1.0 - ar * ar));
    // For moderate df, use exact R::pt; when t is extreme or df large, underflow-proof normal/log-t!
    if (t_stat <= 30.0) {
      double log_p = std::log(2.0) + R::pt(t_stat, df, 0, 1); // log lower.tail=FALSE
      log10p = log_p / std::log(10.0);
      pval = (log_p > -745.0) ? std::exp(log_p) : 0.0;
    } else {
      // Exact Student-t tail log-p via Fisher-z / normal or R::pt log scale
      double log_p = std::log(2.0) + R::pt(t_stat, df, 0, 1);
      if (std::isfinite(log_p)) {
        log10p = log_p / std::log(10.0);
        pval = (log_p > -745.0) ? std::exp(log_p) : 0.0;
      } else {
        normal_twosided_p(t_stat, pval, log10p);
      }
    }
  };

  if (method == 0) {
    // EXACT ZERO-DENSE PEARSON CORRELATION (SINGLE PARALLEL PASS!)
    FastSCProgress prog("GeneCor(Pearson)", N, show_progress, false, "cells", 150, N >= 5000);
    std::vector<std::vector<long double>> t_sx(T, std::vector<long double>(G, 0.0L));
    std::vector<std::vector<long double>> t_sx2(T, std::vector<long double>(G, 0.0L));
    std::vector<std::vector<int64_t>>     t_nz(T, std::vector<int64_t>(G, 0));
    std::vector<std::vector<double>>      t_sxy(T, std::vector<double>(static_cast<size_t>(G) * Q, 0.0));

    for (int k = 0; k < K; ++k) {
      const auto& v = views[k];
      int64_t off = col_off[k];
      Rcpp::checkUserInterrupt();
#ifdef _OPENMP
      #pragma omp parallel num_threads(T)
#endif
      {
        int tid = current_thread_id();
        auto& sx  = t_sx[tid];
        auto& sx2 = t_sx2[tid];
        auto& nz  = t_nz[tid];
        double* sxy = t_sxy[tid].data();
        int local_done = 0;

#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 256)
#endif
        for (int j = 0; j < v.ncol; ++j) {
          int64_t gcell = off + j;
          double u = umi[gcell];
          if (u > 0.0) {
            double inv_u = scale_factor / u;
            const double* yj = &Y_norm[static_cast<size_t>(gcell) * Q];
            int ps = v.p[j], pe = v.p[j + 1];
            for (int idx = ps; idx < pe; ++idx) {
              int g = v.i[idx];
              double c = v.x[idx];
              if (c == 0.0) continue;
              double lv = std::log1p(c * inv_u);
              sx[g]  += static_cast<long double>(lv);
              sx2[g] += static_cast<long double>(lv) * static_cast<long double>(lv);
              nz[g]  += 1;
              double* dst = sxy + static_cast<size_t>(g) * Q;
              for (int q = 0; q < Q; ++q) dst[q] += lv * yj[q];
            }
          }
          if (++local_done >= 512) {
            prog.add(local_done);
            local_done = 0;
          }
        }
        if (local_done > 0) prog.add(local_done);
      }
    }

    long double Nd = static_cast<long double>(N);
    for (int g = 0; g < G; ++g) {
      int64_t nz = 0;
      long double sx = 0.0L, sx2 = 0.0L;
      for (int t = 0; t < T; ++t) { nz += t_nz[t][g]; sx += t_sx[t][g]; sx2 += t_sx2[t][g]; }
      if (nz < min_cells_gene) continue;
      long double ssx = sx2 - (sx * sx) / Nd;
      if (ssx <= 1e-24L) continue;
      double inv_nx = 1.0 / std::sqrt(static_cast<double>(ssx));
      for (int q = 0; q < Q; ++q) {
        if (!y_valid[q]) continue;
        double dot = 0.0;
        for (int t = 0; t < T; ++t) dot += t_sxy[t][static_cast<size_t>(g) * Q + q];
        double r = std::max(-1.0, std::min(1.0, dot * inv_nx));
        double pv = 1.0, lpv = 0.0;
        r_to_pval(r, pv, lpv);
        r_ptr[static_cast<size_t>(q) * G + g]  = r;
        p_ptr[static_cast<size_t>(q) * G + g]  = pv;
        lp_ptr[static_cast<size_t>(q) * G + g] = lpv;
      }
    }
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%d genes x %d target(s) (%lld cells)",
                  G, Q, static_cast<long long>(N));
    prog.finish(sum_buf);
  } else {
    // EXACT ZERO-DENSE TIE-CORRECTED SPEARMAN CORRELATION!
    // Identity: sum_j (r_gj - r_bar) * Y_norm[j,q] = sum_{nz} (r_gj - r_g0) * Y_norm[j,q]
    // because sum_j Y_norm[j,q] == 0!
    const int BG = 1024;
    struct ValCell { float val; int32_t cell; };
    std::vector<std::vector<int64_t>> t_cnt(T, std::vector<int64_t>(BG, 0));
    double Nd = static_cast<double>(N);
    FastSCProgress prog("GeneCor(Spearman)", G, show_progress, false, "genes", 150, N >= 5000);

    for (int g0 = 0; g0 < G; g0 += BG) {
      int g1 = std::min(G, g0 + BG);
      int bsz = g1 - g0;
      Rcpp::checkUserInterrupt();

      for (int t = 0; t < T; ++t) std::fill(t_cnt[t].begin(), t_cnt[t].begin() + bsz, 0);
      for (int k = 0; k < K; ++k) {
        const auto& v = views[k];
#ifdef _OPENMP
        #pragma omp parallel num_threads(T)
#endif
        {
          int tid = current_thread_id();
          auto& cnt = t_cnt[tid];
#ifdef _OPENMP
          #pragma omp for schedule(static)
#endif
          for (int j = 0; j < v.ncol; ++j) {
            int s = v.p[j], e = v.p[j + 1];
            int idx = static_cast<int>(std::lower_bound(v.i + s, v.i + e, g0) - v.i);
            for (; idx < e && v.i[idx] < g1; ++idx) {
              if (v.x[idx] != 0.0) cnt[v.i[idx] - g0]++;
            }
          }
        }
      }

      std::vector<int64_t> row_ptr(bsz + 1, 0);
      for (int b = 0; b < bsz; ++b) {
        int64_t cur = row_ptr[b];
        for (int t = 0; t < T; ++t) {
          int64_t c = t_cnt[t][b];
          t_cnt[t][b] = cur;
          cur += c;
        }
        row_ptr[b + 1] = cur;
      }
      int64_t batch_nnz = row_ptr[bsz];
      if (batch_nnz == 0) {
        prog.set(g1, nullptr, false);
        continue;
      }

      std::vector<ValCell> entries(batch_nnz);
      for (int k = 0; k < K; ++k) {
        const auto& v = views[k];
        int64_t coff = col_off[k];
#ifdef _OPENMP
        #pragma omp parallel num_threads(T)
#endif
        {
          int tid = current_thread_id();
          auto& pos = t_cnt[tid];
#ifdef _OPENMP
          #pragma omp for schedule(static)
#endif
          for (int j = 0; j < v.ncol; ++j) {
            double u = umi[coff + j];
            double inv_u = (u > 0.0) ? (scale_factor / u) : 0.0;
            int32_t cidx = static_cast<int32_t>(coff + j);
            int s = v.p[j], e = v.p[j + 1];
            int idx = static_cast<int>(std::lower_bound(v.i + s, v.i + e, g0) - v.i);
            for (; idx < e && v.i[idx] < g1; ++idx) {
              if (v.x[idx] == 0.0) continue;
              int b = v.i[idx] - g0;
              entries[pos[b]++] = {static_cast<float>(v.x[idx] * inv_u), cidx};
            }
          }
        }
      }

      // Parallel per-gene exact mid-rank + dot product (thread-safe; R::pt computed serially below!)
      std::vector<double> batch_r(static_cast<size_t>(bsz) * Q, 0.0);
#ifdef _OPENMP
      #pragma omp parallel num_threads(T)
#endif
      {
        std::vector<double> dots(Q);
#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 8)
#endif
        for (int b = 0; b < bsz; ++b) {
          int64_t s = row_ptr[b], e = row_ptr[b + 1];
          int64_t nz = e - s;
          if (nz < min_cells_gene) continue;

          std::sort(entries.begin() + s, entries.begin() + e,
                    [](const ValCell& a, const ValCell& c) { return a.val < c.val; });

          int64_t n_zero = N - nz;
          double r0 = 0.5 * static_cast<double>(n_zero + 1);
          double tie_term = static_cast<double>(n_zero) *
                            (static_cast<double>(n_zero) * static_cast<double>(n_zero) - 1.0);
          std::fill(dots.begin(), dots.end(), 0.0);

          int64_t cur = s;
          while (cur < e) {
            float v0 = entries[cur].val;
            int64_t nxt = cur + 1;
            while (nxt < e && entries[nxt].val == v0) nxt++;
            int64_t tlen = nxt - cur;
            double mr = static_cast<double>(n_zero) +
                        0.5 * static_cast<double>((cur - s + 1) + (nxt - s));
            if (tlen > 1) {
              tie_term += static_cast<double>(tlen) *
                          (static_cast<double>(tlen) * static_cast<double>(tlen) - 1.0);
            }
            double dr = mr - r0;
            for (int64_t p = cur; p < nxt; ++p) {
              const double* yj = &Y_norm[static_cast<size_t>(entries[p].cell) * Q];
              for (int q = 0; q < Q; ++q) dots[q] += dr * yj[q];
            }
            cur = nxt;
          }

          double sxx = (Nd * (Nd * Nd - 1.0) - tie_term) / 12.0;
          if (sxx <= 1e-18) continue;
          double inv_nx = 1.0 / std::sqrt(sxx);
          for (int q = 0; q < Q; ++q) {
            if (y_valid[q]) {
              batch_r[static_cast<size_t>(b) * Q + q] =
                std::max(-1.0, std::min(1.0, dots[q] * inv_nx));
            }
          }
        }
      }

      // Compute exact Student-t p-values serially (R::pt is not guaranteed thread-safe!)
      for (int b = 0; b < bsz; ++b) {
        int gg = g0 + b;
        for (int q = 0; q < Q; ++q) {
          double r = batch_r[static_cast<size_t>(b) * Q + q];
          double pv = 1.0, lpv = 0.0;
          r_to_pval(r, pv, lpv);
          r_ptr[static_cast<size_t>(q) * G + gg]  = r;
          p_ptr[static_cast<size_t>(q) * G + gg]  = pv;
          lp_ptr[static_cast<size_t>(q) * G + gg] = lpv;
        }
      }
      prog.set(g1, nullptr, false);
    }
    char sum_buf[96];
    std::snprintf(sum_buf, sizeof(sum_buf), "%d genes x %d target(s) (%lld cells)",
                  G, Q, static_cast<long long>(N));
    prog.finish(sum_buf);
  }

  return List::create(
    _["cor"]         = out_r,
    _["p_val"]       = out_p,
    _["log10_p_val"] = out_log10p
  );
}
