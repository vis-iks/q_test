// Fill every usable patch with an n x m grid of quads.
// Boundary: each arc is subdivided once (shared by both neighbouring patches, so the mesh is conforming).
// Interior: the patch's refined triangles are mapped to the rectangle [0,n]x[0,m] with a Tutte embedding
// (convex boundary -> bijective), and integer grid points are looked up in that map.
#include "qg.h"
#include <igl/AABB.h>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <algorithm>
#include <functional>
#include <cmath>
#include <map>
#include <set>
#include <unordered_map>

static std::vector<Vec3> sampleArc(const Refined& R, const Arc& A, int n) {
  std::vector<double> cum{0};
  for (size_t i = 1; i < A.v.size(); i++) cum.push_back(cum.back() + (R.V.row(A.v[i]) - R.V.row(A.v[i - 1])).norm());
  std::vector<Vec3> o; size_t j = 0;
  for (int q = 0; q <= n; q++) {
    double s = cum.back() * q / n;
    while (j + 2 < A.v.size() && cum[j + 1] < s) j++;
    double sg = cum[j + 1] - cum[j]; double t = sg > 0 ? std::clamp((s - cum[j]) / sg, 0.0, 1.0) : 0;
    o.push_back((1 - t) * R.V.row(A.v[j]).transpose() + t * R.V.row(A.v[j + 1]).transpose());
  }
  return o;
}

static std::vector<std::vector<char>> fixedFlag;  // per quad-mesh vertex: on an arc (kept by smoothing)

void fillPatches(const Mesh& M, const Refined& R, const Layout& L, const std::vector<int>& n, QuadMesh& Q) {
  Q = QuadMesh();
  std::map<std::pair<int, int>, int> key;  // (-1,node) or (arc,q)
  std::vector<std::vector<Vec3>> S(L.arcs.size());
  for (size_t a = 0; a < L.arcs.size(); a++) S[a] = sampleArc(R, L.arcs[a], std::max(1, n[a]));
  std::vector<char> onArc;
  // arcs with 0 edges merge their end nodes
  std::map<int, int> uf;
  std::function<int(int)> find = [&](int v) { auto it = uf.find(v); if (it == uf.end() || it->second == v) return v; return uf[v] = find(it->second); };
  for (size_t a = 0; a < L.arcs.size(); a++) if (n[a] == 0) { int x = find(L.arcs[a].v.front()), y = find(L.arcs[a].v.back()); if (x != y) uf[x] = y; }
  auto sid = [&](int a, int q) -> int {
    const Arc& A = L.arcs[a];
    std::pair<int, int> k = q == 0 ? std::make_pair(-1, find(A.v.front())) : q == n[a] ? std::make_pair(-1, find(A.v.back())) : std::make_pair(a, q);
    auto it = key.find(k);
    if (it != key.end()) return it->second;
    int id = (int)Q.V.size(); Q.V.push_back(S[a][q]); onArc.push_back(1); key[k] = id; return id;
  };
  for (size_t pi = 0; pi < L.patches.size(); pi++) {
    const Patch& P = L.patches[pi];
    if (!P.bad.empty()) continue;
    int cnt[4] = {0, 0, 0, 0};
    for (int s = 0; s < 4; s++) for (auto& [a, f] : P.sides[s]) cnt[s] += n[a];
    // opposite sides should match; if quantization left a small difference, the shorter side repeats
    // a vertex in its middle (one degenerate quad = a triangle per missing edge) instead of leaving a hole
    int NN = std::max(cnt[0], cnt[2]), MM = std::max(cnt[1], cnt[3]);
    if (std::min(cnt[0], cnt[2]) < 1 || std::min(cnt[1], cnt[3]) < 1 || NN - std::min(cnt[0], cnt[2]) > 3 || MM - std::min(cnt[1], cnt[3]) > 3) continue;
    if (cnt[0] != cnt[2] || cnt[1] != cnt[3]) Q.patchesPadded++;
    int full[4] = {NN, MM, NN, MM};
    // local vertices
    std::unordered_map<int, int> loc; std::vector<int> glob;
    for (int f : P.faces) for (int k = 0; k < 3; k++) if (!loc.count(R.F(f, k))) { loc[R.F(f, k)] = (int)glob.size(); glob.push_back(R.F(f, k)); }
    int nl = (int)glob.size();
    std::vector<Vec2> uv(nl, Vec2::Zero()); std::vector<char> bnd(nl, 0);
    for (int s = 0; s < 4; s++) {
      int off = 0;
      for (auto& [a, fwd] : P.sides[s]) {
        const Arc& A = L.arcs[a];
        std::vector<int> v = A.v; if (!fwd) std::reverse(v.begin(), v.end());
        double tot = A.L, acc = 0;
        for (size_t i = 0; i + 1 < v.size(); i++) {
          if (i) acc += (R.V.row(v[i]) - R.V.row(v[i - 1])).norm();
          double pos = (off + (tot > 0 ? acc / tot : 0) * n[a]) * full[s] / cnt[s];
          Vec2 p = s == 0 ? Vec2(pos, 0) : s == 1 ? Vec2(NN, pos) : s == 2 ? Vec2(NN - pos, MM) : Vec2(0, MM - pos);
          auto it = loc.find(v[i]); if (it == loc.end()) continue;
          uv[it->second] = p; bnd[it->second] = 1;
        }
        off += n[a];
      }
    }
    // Tutte embedding of interior vertices
    std::vector<std::set<int>> nb(nl);
    for (int f : P.faces) for (int k = 0; k < 3; k++) { int a = loc[R.F(f, k)], b = loc[R.F(f, (k + 1) % 3)]; nb[a].insert(b); nb[b].insert(a); }
    std::vector<int> ix(nl, -1); int ni = 0;
    for (int i = 0; i < nl; i++) if (!bnd[i]) ix[i] = ni++;
    if (ni > 0) {
      std::vector<Eigen::Triplet<double>> T; Eigen::MatrixXd b = Eigen::MatrixXd::Zero(ni, 2);
      for (int i = 0; i < nl; i++) {
        if (bnd[i]) continue;
        T.push_back({ix[i], ix[i], (double)nb[i].size()});
        for (int j : nb[i]) { if (bnd[j]) b.row(ix[i]) += uv[j].transpose(); else T.push_back({ix[i], ix[j], -1.0}); }
      }
      Eigen::SparseMatrix<double> A(ni, ni); A.setFromTriplets(T.begin(), T.end());
      Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> sol(A);
      Eigen::MatrixXd x = sol.solve(b);
      for (int i = 0; i < nl; i++) if (!bnd[i]) uv[i] = x.row(ix[i]).transpose();
    }
    // grid
    std::vector<std::vector<int>> G(MM + 1, std::vector<int>(NN + 1, -1));
    auto sideId = [&](int s, int p) {
      int d = full[s] - cnt[s], mid = cnt[s] / 2;
      p = p <= mid ? p : std::max(mid, p - d);
      int off = 0;
      for (auto& [a, fwd] : P.sides[s]) { if (p <= off + n[a]) { int q = p - off; return sid(a, fwd ? q : n[a] - q); } off += n[a]; }
      auto& [a, fwd] = P.sides[s].back(); return sid(a, fwd ? n[a] : 0);
    };
    for (int p = 0; p <= NN; p++) { G[0][p] = sideId(0, p); G[MM][NN - p] = sideId(2, p); }
    for (int p = 0; p <= MM; p++) { G[p][NN] = sideId(1, p); G[MM - p][0] = sideId(3, p); }
    // bucket triangles by uv bounding box
    std::vector<std::vector<int>> buck((NN + 1) * (MM + 1));
    for (size_t t = 0; t < P.faces.size(); t++) {
      int f = P.faces[t]; Vec2 lo(1e9, 1e9), hi(-1e9, -1e9);
      for (int k = 0; k < 3; k++) { Vec2 q = uv[loc[R.F(f, k)]]; lo = lo.cwiseMin(q); hi = hi.cwiseMax(q); }
      for (int j = std::max(0, (int)std::ceil(lo.y() - 1e-9)); j <= std::min(MM, (int)std::floor(hi.y() + 1e-9)); j++)
        for (int i = std::max(0, (int)std::ceil(lo.x() - 1e-9)); i <= std::min(NN, (int)std::floor(hi.x() + 1e-9)); i++) buck[j * (NN + 1) + i].push_back((int)t);
    }
    for (int j = 1; j < MM; j++)
      for (int i = 1; i < NN; i++) {
        Vec2 g(i, j); double bestMin = -1e9; Vec3 bestP = Vec3::Zero();
        for (int t : buck[j * (NN + 1) + i]) {
          int f = P.faces[t];
          Vec2 a = uv[loc[R.F(f, 0)]], b = uv[loc[R.F(f, 1)]], c = uv[loc[R.F(f, 2)]];
          double den = (b - a).x() * (c - a).y() - (b - a).y() * (c - a).x();
          if (std::abs(den) < 1e-18) continue;
          double l1 = ((g - a).x() * (c - a).y() - (g - a).y() * (c - a).x()) / den;
          double l2 = ((b - a).x() * (g - a).y() - (b - a).y() * (g - a).x()) / den;
          double l0 = 1 - l1 - l2, mn = std::min({l0, l1, l2});
          if (mn > bestMin) {
            bestMin = mn;
            bestP = l0 * R.V.row(R.F(f, 0)).transpose() + l1 * R.V.row(R.F(f, 1)).transpose() + l2 * R.V.row(R.F(f, 2)).transpose();
          }
        }
        G[j][i] = (int)Q.V.size(); Q.V.push_back(bestP); onArc.push_back(0);
      }
    for (int j = 0; j < MM; j++) for (int i = 0; i < NN; i++) { Q.Q.push_back({G[j][i], G[j][i + 1], G[j + 1][i + 1], G[j + 1][i]}); Q.qp.push_back((int)pi); }
    Q.patchesFilled++;
  }
  fixedFlag.assign(1, onArc);
}

// Laplacian smoothing of the quad vertices inside patches, projected back onto the input surface.
void smoothQuads(const Mesh& M, const Layout&, QuadMesh& Q, int iters) {
  if (fixedFlag.empty() || iters <= 0) return;
  auto& fixd = fixedFlag[0];
  int nv = (int)Q.V.size();
  std::vector<std::set<int>> nb(nv);
  for (auto& q : Q.Q) for (int k = 0; k < 4; k++) { nb[q[k]].insert(q[(k + 1) % 4]); nb[q[(k + 1) % 4]].insert(q[k]); }
  igl::AABB<Eigen::MatrixXd, 3> tree; tree.init(M.V, M.F);
  for (int it = 0; it < iters; it++) {
    std::vector<int> mov; for (int v = 0; v < nv; v++) if (!fixd[v] && !nb[v].empty()) mov.push_back(v);
    Eigen::MatrixXd P(mov.size(), 3);
    for (size_t i = 0; i < mov.size(); i++) { Vec3 s = Vec3::Zero(); for (int w : nb[mov[i]]) s += Q.V[w]; P.row(i) = (s / nb[mov[i]].size()).transpose(); }
    Eigen::VectorXd sq; Eigen::VectorXi I; Eigen::MatrixXd C;
    tree.squared_distance(M.V, M.F, P, sq, I, C);
    for (size_t i = 0; i < mov.size(); i++) Q.V[mov[i]] = C.row(i).transpose();
  }
}
