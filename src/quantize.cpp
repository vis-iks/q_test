// Integer edge counts per arc: opposite sides of every usable patch must have equal totals.
// 1) least squares near arc length / target with the side equations as a stiff penalty,
// 2) greedy rounding (fix the counts closest to whole numbers, re-solve, repeat),
// 3) repair leftover mismatches by pushing +-1 along a chain of patches (augmenting paths, the idea
//    that Bi-MDF turns into an exact min-cost flow).
#include "qg.h"
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <queue>
#include <array>
#include <cstdio>
#include <cstdlib>

using Row = std::vector<std::pair<int, int>>;

static std::vector<Row> constraints(const Layout& L, std::vector<std::array<int, 2>>& patchRows) {
  std::vector<Row> cons;
  patchRows.assign(L.patches.size(), {-1, -1});
  for (size_t p = 0; p < L.patches.size(); p++) {
    auto& P = L.patches[p];
    if (!P.bad.empty()) continue;
    for (int h = 0; h < 2; h++) {
      std::map<int, int> r;
      for (auto& [a, f] : P.sides[h]) r[a] += 1;
      for (auto& [a, f] : P.sides[h + 2]) r[a] -= 1;
      Row row; for (auto& [a, c] : r) if (c) row.push_back({a, c});
      patchRows[p][h] = (int)cons.size(); cons.push_back(row);
    }
  }
  return cons;
}

static int countViol(const std::vector<Row>& cons, const std::vector<std::array<int, 2>>& pr, const std::vector<int>& x) {
  int bad = 0;
  for (auto& r2 : pr) {
    if (r2[0] < 0) continue;
    bool ok = true;
    for (int h = 0; h < 2; h++) { long s = 0; for (auto& [a, c] : cons[r2[h]]) s += (long)c * x[a]; if (s) ok = false; }
    if (!ok) bad++;
  }
  return bad;
}

std::vector<int> quantize(const Layout& L, double target, int& vT, int& vN, std::vector<int>& naive) {
  int A = (int)L.arcs.size();
  std::vector<double> t(A), w(A);
  for (int a = 0; a < A; a++) { t[a] = L.arcs[a].L / target; w[a] = 1 / std::max(t[a], 1.0); }
  std::vector<std::array<int, 2>> pr;
  auto cons = constraints(L, pr);
  // short arcs may get 0 edges (their two end nodes merge), unless an arc is a whole side by itself
  std::vector<int> lb(A, 1);
  for (int a = 0; a < A; a++) if (t[a] < 0.5) lb[a] = 0;
  for (auto& P : L.patches) if (P.bad.empty()) for (auto& sd : P.sides) if (sd.size() == 1) lb[sd[0].first] = 1;
  naive.resize(A);
  for (int a = 0; a < A; a++) naive[a] = std::max(1, (int)std::lround(t[a]));
  std::vector<int> fx(A, -1);
  std::vector<char> used(A, 0);
  for (auto& r : cons) for (auto& [a, c] : r) used[a] = 1;
  for (int a = 0; a < A; a++) if (!used[a]) fx[a] = naive[a];
  const double mu = 1e4;
  for (int it = 0; it < 400; it++) {
    std::vector<int> fr, col(A, -1);
    for (int a = 0; a < A; a++) if (fx[a] < 0) { col[a] = (int)fr.size(); fr.push_back(a); }
    if (fr.empty()) break;
    int f = (int)fr.size();
    std::vector<Eigen::Triplet<double>> T;
    Eigen::VectorXd b(f);
    for (int i = 0; i < f; i++) { T.push_back({i, i, w[fr[i]]}); b(i) = w[fr[i]] * t[fr[i]]; }
    for (auto& r : cons) {
      double rhs = 0; std::vector<std::pair<int, int>> fv;
      for (auto& [a, c] : r) { if (col[a] >= 0) fv.push_back({col[a], c}); else rhs -= c * fx[a]; }
      for (auto& [i, ci] : fv) { b(i) += mu * ci * rhs; for (auto& [j, cj] : fv) T.push_back({i, j, mu * ci * cj}); }
    }
    Eigen::SparseMatrix<double> K(f, f); K.setFromTriplets(T.begin(), T.end());
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver(K);
    Eigen::VectorXd x = solver.solve(b);
    std::vector<std::array<double, 3>> c;
    for (int i = 0; i < f; i++) { double r = std::max((double)lb[fr[i]], std::round(x(i))); c.push_back({std::abs(x(i) - r), (double)fr[i], r}); }
    std::sort(c.begin(), c.end(), [](auto& p, auto& q) { return p[0] < q[0]; });
    int near = 0; for (auto& e : c) near += e[0] < (f <= 80 ? 0.02 : 0.1);
    int m = f <= 80 ? std::max(1, near) : std::max({1, (int)std::ceil(f * 0.1), std::min(near, (int)std::ceil(f * 0.3))});
    for (int i = 0; i < m && i < f; i++) fx[(int)c[i][1]] = (int)c[i][2];
  }
  // repair and improve with cost-aware augmenting paths. A path changes one arc per step by +-1;
  // each arc lies on at most one row of each of its two patches, so the change moves on to that row
  // until it reaches a row whose mismatch it reduces (or an arc no other patch uses).
  std::vector<std::vector<std::pair<int, int>>> inR(A);
  for (size_t ri = 0; ri < cons.size(); ri++) for (auto& [a, c] : cons[ri]) inR[a].push_back({(int)ri, c});
  int nr = (int)cons.size();
  std::vector<long> res(nr, 0);
  auto recompute = [&]() { std::fill(res.begin(), res.end(), 0); for (int ri = 0; ri < nr; ri++) for (auto& [a, c] : cons[ri]) res[ri] += (long)c * fx[a]; };
  recompute();
  auto cost = [&](int a, int x) { double d = x - t[a]; return d * d / std::max(t[a], 1.0); };
  auto apply = [&](int a, int D) { fx[a] += D; for (auto& [ri, v] : inR[a]) res[ri] += (long)v * D; };
  // cheapest path fixing one unit of row r0's mismatch; applies it and returns its cost (1e300 if none)
  auto augment = [&](int r0) -> double {
    int sgn = res[r0] > 0 ? -1 : 1;  // required change of r0
    // node = row*2 + (need > 0)
    std::vector<double> dist(2 * nr, 1e300); std::vector<std::array<int, 3>> par(2 * nr, {-1, -1, 0});
    using QE = std::pair<double, int>;
    std::priority_queue<QE, std::vector<QE>, std::greater<QE>> pq;
    int s0 = 2 * r0 + (sgn > 0); dist[s0] = 0; pq.push({0, s0});
    double best = 1e300; int bestNode = -1, bestK = -1, bestD = 0;
    while (!pq.empty()) {
      auto [dv, node] = pq.top(); pq.pop();
      if (dv > dist[node] || dv >= best) continue;
      int r = node / 2, need = (node & 1) ? 1 : -1;
      for (auto& [k, v] : cons[r]) {
        if (std::abs(v) != 1) continue;
        int D = need * v;
        if (fx[k] + D < lb[k]) continue;
        double c = std::max(0.0, cost(k, fx[k] + D) - cost(k, fx[k])) + 1e-3, nd = dv + c;
        int r2 = -1, v2 = 0; for (auto& [ri, vv] : inR[k]) if (ri != r) { r2 = ri; v2 = vv; }
        if (r2 < 0) { if (nd < best) { best = nd; bestNode = node; bestK = k; bestD = D; } continue; }
        int e = v2 * D;
        if (res[r2] != 0 && ((res[r2] > 0) != (e > 0))) { if (nd < best) { best = nd; bestNode = node; bestK = k; bestD = D; } continue; }
        int n2 = 2 * r2 + (-e > 0);
        if (nd < dist[n2]) { dist[n2] = nd; par[n2] = {node, k, D}; pq.push({nd, n2}); }
      }
    }
    if (bestNode < 0) return 1e300;
    apply(bestK, bestD);
    for (int node = bestNode, guard = 0; par[node][0] >= 0 && guard < 4 * nr; guard++) { apply(par[node][1], par[node][2]); node = par[node][0]; }
    return best;
  };
  auto fixAll = [&]() {
    for (int it = 0; it < 4000; it++) {
      bool any = false, progress = false;
      for (int i = 0; i < nr; i++) if (res[i] != 0) { any = true; if (augment(i) < 1e300) { progress = true; break; } }
      if (!any) return true;
      if (!progress) return false;  // what is left cannot be fixed by unit paths
    }
    return false;
  };
  auto total = [&]() { double c = 0; for (int a = 0; a < A; a++) c += cost(a, fx[a]); return c; };
  auto mism = [&]() { int m = 0; for (long r : res) m += r != 0; return m; };
  fixAll();
  // improvement: move a badly sized arc one step toward its ideal and re-balance; keep it if cheaper
  for (int round = 0; round < 30; round++) {
    bool improved = false;
    std::vector<int> order(A); for (int a = 0; a < A; a++) order[a] = a;
    std::sort(order.begin(), order.end(), [&](int x, int y) { return std::abs(fx[x] - t[x]) > std::abs(fx[y] - t[y]); });
    for (int a : order) {
      if (std::abs(fx[a] - t[a]) < 0.75) break;
      int D = t[a] > fx[a] ? 1 : -1;
      if (fx[a] + D < lb[a]) continue;
      auto saveX = fx; auto saveR = res; double before = total(); int mBefore = mism();
      apply(a, D); fixAll();
      if (mism() <= mBefore && total() < before - 1e-9) improved = true; else { fx = saveX; res = saveR; }
    }
    if (!improved) break;
  }
  if (getenv("QG_PATCH")) { size_t p = atoi(getenv("QG_PATCH")); for (int s2 = 0; s2 < 4; s2++) { fprintf(stderr, "side %d:", s2); for (auto& [a, f] : L.patches[p].sides[s2]) fprintf(stderr, " a%d x=%d t=%.2f", a, fx[a], t[a]); fprintf(stderr, "\n"); } }
  if (getenv("QG_DEBUG")) for (size_t p = 0; p < pr.size(); p++) for (int h = 0; h < 2; h++) if (pr[p][h] >= 0) {
    long sm = 0; for (auto& [a, c] : cons[pr[p][h]]) sm += (long)c * fx[a];
    if (!sm) continue;
    fprintf(stderr, "patch %zu row %d residual %ld:", p, h, sm);
    for (auto& [a, c] : cons[pr[p][h]]) fprintf(stderr, " a%d*%d(x=%d t=%.2f)", a, c, fx[a], t[a]);
    fprintf(stderr, "\n  sides:"); for (int s2 = 0; s2 < 4; s2++) { fprintf(stderr, " ["); for (auto& [a, f] : L.patches[p].sides[s2]) fprintf(stderr, " %d", a); fprintf(stderr, " ]"); }
    fprintf(stderr, " forced=%d\n", L.patches[p].forced);
  }
  vT = countViol(cons, pr, fx);
  vN = countViol(cons, pr, naive);
  return fx;
}
