// Mesh setup, feature lines, guides, cross field and singularities.
#include "qg.h"
#include <igl/read_triangle_mesh.h>
#include <igl/triangle_triangle_adjacency.h>
#include <igl/local_basis.h>
#include <igl/cotmatrix.h>
#include <igl/massmatrix.h>
#include <Eigen/SparseLU>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <complex>
#include <queue>
#include <cmath>
#include <cstdio>

using cd = std::complex<double>;
static const double PI = 3.14159265358979323846;

bool loadMesh(const std::string& path, Mesh& M) {
  if (!igl::read_triangle_mesh(path, M.V, M.F) || M.F.rows() == 0) return false;
  M.build();
  return true;
}

void Mesh::build() {
  igl::triangle_triangle_adjacency(F, TT, TTi);
  Eigen::MatrixXd B3;
  igl::local_basis(V, F, B1, B2, B3);
  N = B3;
  std::map<std::pair<int, int>, int> em;
  FE.resize(F.rows(), 3);
  EV.clear(); EF.clear();
  double sum = 0;
  for (int f = 0; f < F.rows(); f++)
    for (int i = 0; i < 3; i++) {
      int a = F(f, i), b = F(f, (i + 1) % 3);
      auto key = std::make_pair(std::min(a, b), std::max(a, b));
      auto it = em.find(key);
      int e;
      if (it == em.end()) {
        e = (int)EV.size(); em[key] = e;
        EV.push_back({key.first, key.second}); EF.push_back({-1, -1});
        sum += (P(a) - P(b)).norm();
      } else e = it->second;
      if (EF[e][0] < 0) EF[e][0] = f; else EF[e][1] = f;
      FE(f, i) = e;
    }
  avgLen = sum / EV.size();
  diag = (V.colwise().maxCoeff() - V.colwise().minCoeff()).norm();
  feat.assign(EV.size(), 0); guide.assign(EV.size(), 0);
  VFc.assign(V.rows(), {});
  for (int f = 0; f < F.rows(); f++) for (int i = 0; i < 3; i++) VFc[F(f, i)].push_back({f, i});
}

double Mesh::cornerAngle(int f, int c) const {
  Vec3 a = P(F(f, (c + 1) % 3)) - P(F(f, c)), b = P(F(f, (c + 2) % 3)) - P(F(f, c));
  return std::atan2(a.cross(b).norm(), a.dot(b));
}

std::vector<std::pair<int, int>> Mesh::ring(int v, bool& open) const {
  std::vector<std::pair<int, int>> out;
  open = false;
  if (VFc[v].empty()) return out;
  int f0 = VFc[v][0].first, f = f0;
  // rewind clockwise: the face before f shares edge (v, next vertex) = edge index c
  for (size_t k = 0; k < VFc[v].size() + 1; k++) {
    int c = corner(f, v), g = TT(f, c);
    if (g < 0) { open = true; break; }
    if (g == f0) break;
    f = g;
  }
  int start = f;
  for (size_t k = 0; k < VFc[v].size() + 1; k++) {
    int c = corner(f, v);
    out.push_back({f, c});
    int g = TT(f, (c + 2) % 3);  // counter-clockwise: across edge (prev vertex, v)
    if (g < 0 || g == start) break;
    f = g;
  }
  return out;
}

void markFeatures(Mesh& M, double angleDeg) {
  double ca = std::cos(angleDeg * PI / 180);
  for (size_t e = 0; e < M.EV.size(); e++) {
    if (M.EF[e][1] < 0) { M.feat[e] = 1; continue; }
    if (M.n(M.EF[e][0]).dot(M.n(M.EF[e][1])) < ca) M.feat[e] = 1;
  }
  // drop very short isolated feature fragments (noise): keep chains of >= 3 edges
  std::vector<std::vector<int>> ve(M.V.rows());
  for (size_t e = 0; e < M.EV.size(); e++) if (M.feat[e] && M.EF[e][1] >= 0) { ve[M.EV[e][0]].push_back(e); ve[M.EV[e][1]].push_back(e); }
  std::vector<int> comp(M.EV.size(), -1);
  for (size_t e0 = 0; e0 < M.EV.size(); e0++) {
    if (!M.feat[e0] || M.EF[e0][1] < 0 || comp[e0] >= 0) continue;
    std::vector<int> st{(int)e0}, mem; comp[e0] = (int)e0;
    while (!st.empty()) { int e = st.back(); st.pop_back(); mem.push_back(e);
      for (int s = 0; s < 2; s++) for (int g : ve[M.EV[e][s]]) if (comp[g] < 0) { comp[g] = (int)e0; st.push_back(g); } }
    if (mem.size() < 3) for (int e : mem) M.feat[e] = 0;
  }
}

void addGuides(Mesh& M, const std::vector<std::vector<int>>& guides) {
  std::vector<std::vector<std::pair<int, int>>> adj(M.V.rows());  // (neighbor, edge)
  for (size_t e = 0; e < M.EV.size(); e++) { adj[M.EV[e][0]].push_back({M.EV[e][1], (int)e}); adj[M.EV[e][1]].push_back({M.EV[e][0], (int)e}); }
  M.gdir.assign(M.EV.size(), Vec3::Zero());
  for (auto& g : guides) {
    std::vector<int> path{g[0]}, pedge;  // whole guide as one vertex path
    for (size_t k = 0; k + 1 < g.size(); k++) {
      int s = g[k], t = g[k + 1];
      std::vector<double> d(M.V.rows(), 1e300); std::vector<int> pe(M.V.rows(), -1);
      std::priority_queue<std::pair<double, int>, std::vector<std::pair<double, int>>, std::greater<>> q;
      d[s] = 0; q.push({0, s});
      while (!q.empty()) {
        auto [dv, v] = q.top(); q.pop();
        if (dv > d[v]) continue;
        if (v == t) break;
        for (auto [w, e] : adj[v]) { double nd = dv + (M.P(v) - M.P(w)).norm(); if (nd < d[w]) { d[w] = nd; pe[w] = e; q.push({nd, w}); } }
      }
      std::vector<int> seg;
      for (int v = t; v != s && pe[v] >= 0;) { int e = pe[v]; M.feat[e] = 1; M.guide[e] = 1; seg.push_back(e); v = M.EV[e][0] == v ? M.EV[e][1] : M.EV[e][0]; }
      for (auto it = seg.rbegin(); it != seg.rend(); ++it) { int e = *it, a = path.back(); pedge.push_back(e); path.push_back(M.EV[e][0] == a ? M.EV[e][1] : M.EV[e][0]); }
    }
    // tangent of edge i = chord over a window of +-W path vertices (a closed guide wraps around)
    int n = (int)pedge.size(), W = 3; bool closed = path.size() > 2 && path.front() == path.back();
    for (int i = 0; i < n; i++) {
      int a = i - W + 1, b = i + W;
      if (closed) { a = ((a % n) + n) % n; b = b % n; } else { a = std::max(a, 0); b = std::min(b, n); }
      Vec3 d = M.P(path[b]) - M.P(path[a]);
      if (d.dot(M.P(path[i + 1]) - M.P(path[i])) <= 0) d = M.P(path[i + 1]) - M.P(path[i]);
      M.gdir[pedge[i]] = d;
    }
  }
}

static double angIn(const Mesh& M, int f, const Vec3& v) { return std::atan2(v.dot(M.b2(f)), v.dot(M.b1(f))); }

Vec3 Field::dir(const Mesh& M, int f, int k) const {
  double a = theta[f] + k * PI / 2;
  return std::cos(a) * M.b1(f) + std::sin(a) * M.b2(f);
}
Vec3 Field::best(const Mesh& M, int f, const Vec3& h) const {
  Vec3 b; double bd = -1e9;
  for (int k = 0; k < 4; k++) { Vec3 d = dir(M, f, k); double s = d.dot(h); if (s > bd) { bd = s; b = d; } }
  return b;
}

// Smoothest 4-direction field in the "power" representation z = exp(4 i theta), with every face
// next to a feature or guide edge fixed to that edge's direction (Knoppel et al. 2013 style, hard constraints).
void crossField(const Mesh& M, Field& fld) {
  int nF = M.F.rows();
  std::vector<char> fixd(nF, 0);
  std::vector<cd> z(nF, cd(0, 0));
  std::vector<double> bestL(nF, 0);
  for (int f = 0; f < nF; f++)
    for (int i = 0; i < 3; i++) {
      int e = M.FE(f, i);
      if (!M.feat[e]) continue;
      Vec3 ev = M.P(M.F(f, (i + 1) % 3)) - M.P(M.F(f, i));
      double L = ev.norm() * (M.guide[e] ? 4 : 1);
      if (M.guide[e]) ev = M.gdir[e];  // guides win over creases in corner faces
      if (L > bestL[f]) { bestL[f] = L; fixd[f] = 1; z[f] = std::polar(1.0, 4 * angIn(M, f, ev)); }
    }
  std::vector<Eigen::Triplet<cd>> T;
  for (size_t e = 0; e < M.EV.size(); e++) {
    int f = M.EF[e][0], g = M.EF[e][1];
    if (f < 0 || g < 0) continue;
    Vec3 ev = M.P(M.EV[e][1]) - M.P(M.EV[e][0]);
    cd r = std::polar(1.0, 4 * (angIn(M, g, ev) - angIn(M, f, ev)));  // z_g ~ z_f * r
    T.push_back({f, f, 1}); T.push_back({g, g, 1});
    T.push_back({g, f, -r}); T.push_back({f, g, -std::conj(r)});
  }
  Eigen::SparseMatrix<cd> L(nF, nF);
  L.setFromTriplets(T.begin(), T.end());
  int nfix = 0; for (char c : fixd) nfix += c;
  if (nfix == 0) {
    // no constraints: smallest eigenvector of the connection Laplacian by inverse iteration
    Eigen::SparseMatrix<cd> I(nF, nF); I.setIdentity();
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<cd>> solver(L + 1e-6 * I);
    Eigen::VectorXcd x(nF);
    for (int f = 0; f < nF; f++) x(f) = cd(std::cos(0.37 * f), std::sin(1.3 * f));
    for (int it = 0; it < 30; it++) { x = solver.solve(x); x /= x.norm(); }
    for (int f = 0; f < nF; f++) z[f] = x(f);
  } else {
    std::vector<int> idx(nF, -1); int nfree = 0;
    for (int f = 0; f < nF; f++) if (!fixd[f]) idx[f] = nfree++;
    std::vector<Eigen::Triplet<cd>> A;
    Eigen::VectorXcd b = Eigen::VectorXcd::Zero(nfree);
    for (int k = 0; k < L.outerSize(); k++)
      for (Eigen::SparseMatrix<cd>::InnerIterator it(L, k); it; ++it) {
        int r = it.row(), c = it.col();
        if (idx[r] < 0) continue;
        if (idx[c] >= 0) A.push_back({idx[r], idx[c], it.value()}); else b(idx[r]) -= it.value() * z[c];
      }
    Eigen::SparseMatrix<cd> Aff(nfree, nfree); Aff.setFromTriplets(A.begin(), A.end());
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<cd>> solver(Aff);
    Eigen::VectorXcd x = solver.solve(b);
    for (int f = 0; f < nF; f++) if (idx[f] >= 0) z[f] = x(idx[f]);
  }
  fld.theta.resize(nF);
  for (int f = 0; f < nF; f++) fld.theta[f] = std::arg(z[f]) / 4;
}

static double wrapQ(double a) {  // to (-pi/4, pi/4]
  a = std::fmod(a + PI / 4, PI / 2); if (a <= 0) a += PI / 2; return a - PI / 4;
}

// emitted directions at vertex v: field directions strictly inside a corner wedge, with their
// angular position (accumulated corner angle) around v
struct Cand { int f; Vec3 d; double pos; };
static std::vector<Cand> wedgeCands(const Mesh& M, const Field& fld, const std::vector<std::pair<int, int>>& ring, int v) {
  std::vector<Cand> out; double acc = 0;
  for (auto [f, c] : ring) {
    Vec3 e1 = M.P(M.F(f, (c + 1) % 3)) - M.P(v), e2 = M.P(M.F(f, (c + 2) % 3)) - M.P(v);
    Vec3 nrm = M.n(f);
    double wa = std::atan2(e1.cross(e2).dot(nrm), e1.dot(e2));
    for (int k = 0; k < 4; k++) {
      Vec3 d = fld.dir(M, f, k);
      double a = std::atan2(e1.cross(d).dot(nrm), e1.dot(d));
      if (a > 1e-6 && a < wa - 1e-6) out.push_back({f, d, acc + a});
    }
    acc += wa;
  }
  return out;
}

void singularities(const Mesh& M, const Field& fld, std::vector<int>& qidx, std::vector<Emitter>& em) {
  int nV = M.V.rows();
  qidx.assign(nV, 0); em.clear();
  std::vector<int> featDeg(nV, 0);
  for (size_t e = 0; e < M.EV.size(); e++) if (M.feat[e]) { featDeg[M.EV[e][0]]++; featDeg[M.EV[e][1]]++; }
  // index = (sum of transported field jumps + angle defect) / (pi/2); pick the defect sign that
  // makes the values integral (robust against orientation conventions)
  std::vector<double> sd(nV, 0), K(nV, 0); std::vector<char> ok(nV, 0);
  double res[2] = {0, 0};
  for (int v = 0; v < nV; v++) {
    if (featDeg[v] || M.VFc[v].empty()) continue;
    bool open; auto r = M.ring(v, open);
    if (open || r.size() != M.VFc[v].size()) continue;
    double s = 0, ang = 0;
    for (size_t k = 0; k < r.size(); k++) {
      auto [f, c] = r[k]; int g = r[(k + 1) % r.size()].first;
      int e = M.FE(f, (c + 2) % 3);
      Vec3 ev = M.P(M.EV[e][1]) - M.P(M.EV[e][0]);
      s += wrapQ(fld.theta[g] - (fld.theta[f] - angIn(M, f, ev) + angIn(M, g, ev)));
      ang += M.cornerAngle(f, c);
    }
    sd[v] = s; K[v] = 2 * PI - ang; ok[v] = 1;
    for (int sg = 0; sg < 2; sg++) { double x = (s + (sg ? -1 : 1) * K[v]) / (PI / 2); res[sg] += std::abs(x - std::round(x)); }
  }
  double sgn = res[0] <= res[1] ? 1 : -1;
  const_cast<Field&>(fld).defectSign = (int)sgn;
  for (int v = 0; v < nV; v++) {
    if (!ok[v]) continue;
    int q = (int)std::lround((sd[v] + sgn * K[v]) / (PI / 2));
    qidx[v] = q;
    if (q == 0) continue;
    bool open; auto r = M.ring(v, open);
    auto c = wedgeCands(M, fld, r, v);
    double tot = 0; for (auto [f, cc] : r) tot += M.cornerAngle(f, cc);
    // merge candidates that are the same direction seen from two faces
    std::vector<Cand> u;
    for (auto& x : c) { bool dup = false; for (auto& y : u) { double d = std::abs(x.pos - y.pos); d = std::min(d, tot - d); if (d < 0.3) dup = true; } if (!dup) u.push_back(x); }
    Emitter E{v, 0, 4 - q, {}};
    for (auto& x : u) E.starts.push_back({x.f, x.d});
    em.push_back(E);
  }
  // feature corners and dangling feature ends
  for (int v = 0; v < nV; v++) {
    if (!featDeg[v]) continue;
    bool open; auto r = M.ring(v, open);
    if (r.size() != M.VFc[v].size()) continue;  // non-manifold vertex
    bool boundaryV = open;
    // rotate ring so that it starts right after a feature edge (or at the boundary start)
    int n = (int)r.size(), s0 = -1;
    auto edgeBefore = [&](int k) { auto [f, c] = r[k]; return M.FE(f, c); };  // edge (v, next) = clockwise side of face k
    if (!boundaryV) { for (int k = 0; k < n; k++) if (M.feat[edgeBefore(k)]) { s0 = k; break; } if (s0 < 0) continue; std::rotate(r.begin(), r.begin() + s0, r.end()); }
    // split into sectors at feature edges between consecutive faces
    std::vector<std::vector<std::pair<int, int>>> sectors(1);
    for (int k = 0; k < n; k++) {
      sectors.back().push_back(r[k]);
      auto [f, c] = r[k];
      int e = M.FE(f, (c + 2) % 3);
      if (k + 1 < n && M.feat[e]) sectors.push_back({});
    }
    bool dangling = featDeg[v] == 1 && !boundaryV;
    for (auto& sec : sectors) {
      double sig = 0; for (auto [f, c] : sec) sig += M.cornerAngle(f, c);
      int k = (int)std::lround(sig / (PI / 2));
      if (k < 3) continue;
      auto c = wedgeCands(M, fld, sec, v);
      Emitter E{v, dangling ? 2 : 1, 0, {}};
      std::vector<Cand> u;
      for (auto& x : c) {
        if (x.pos < 0.35 || x.pos > sig - 0.35) continue;
        bool dup = false; for (auto& y : u) if (std::abs(x.pos - y.pos) < 0.3) dup = true;
        if (!dup) u.push_back(x);
      }
      if (dangling) {  // only continue the feature line straight on
        Cand b{-1, Vec3::Zero(), 0}; double bd = 1e9;
        for (auto& x : u) if (std::abs(x.pos - sig / 2) < bd) { bd = std::abs(x.pos - sig / 2); b = x; }
        u.clear(); if (b.f >= 0) u.push_back(b);
      } else {
        // concave corners: continue both feature lines (candidates nearest to 180 degrees from each side)
        std::vector<Cand> keep;
        for (double target : {PI, sig - PI}) {
          Cand b{-1, Vec3::Zero(), 0}; double bd = 0.6;
          for (auto& x : u) if (std::abs(x.pos - target) < bd) { bd = std::abs(x.pos - target); b = x; }
          if (b.f >= 0) { bool dup = false; for (auto& y : keep) if (std::abs(y.pos - b.pos) < 1e-9) dup = true; if (!dup) keep.push_back(b); }
        }
        u = keep;
      }
      for (auto& x : u) E.starts.push_back({x.f, x.d});
      if (!E.starts.empty()) em.push_back(E);
    }
  }
}

void crossFieldSmoothed(const Mesh& M, double h, Field& fld) {
  if (h <= 0) { crossField(M, fld); return; }
  int nV = M.V.rows(), nF = M.F.rows();
  std::vector<char> fixv(nV, 0);
  for (size_t e = 0; e < M.EV.size(); e++) if (M.feat[e]) fixv[M.EV[e][0]] = fixv[M.EV[e][1]] = 1;
  Mesh S = M;
  const int steps = 4; double t = h * h / steps;
  for (int it = 0; it < steps; it++) {  // implicit fairing: (Mass - t Lcot) V' = Mass V
    Eigen::SparseMatrix<double> L, Ms;
    igl::cotmatrix(S.V, S.F, L);
    igl::massmatrix(S.V, S.F, igl::MASSMATRIX_TYPE_VORONOI, Ms);
    Eigen::SparseMatrix<double> A = Ms - t * L;
    Eigen::MatrixXd b = Ms * S.V;
    std::vector<Eigen::Triplet<double>> T;
    for (int k = 0; k < A.outerSize(); k++)
      for (Eigen::SparseMatrix<double>::InnerIterator q(A, k); q; ++q) if (!fixv[q.row()]) T.push_back({(int)q.row(), (int)q.col(), q.value()});
    for (int v = 0; v < nV; v++) if (fixv[v]) { T.push_back({v, v, 1.0}); b.row(v) = M.V.row(v); }
    Eigen::SparseMatrix<double> A2(nV, nV); A2.setFromTriplets(T.begin(), T.end());
    Eigen::SparseLU<Eigen::SparseMatrix<double>> lu; lu.compute(A2);
    if (lu.info() != Eigen::Success) break;
    Eigen::MatrixXd X = lu.solve(b);
    if (!X.allFinite()) break;
    S.V = X;
  }
  Eigen::MatrixXd B3; igl::local_basis(S.V, S.F, S.B1, S.B2, B3); S.N = B3;
  Field fs; crossField(S, fs);
  // map back keeping each cross's angle to the triangle's first edge: the field's turning around every
  // vertex then changes exactly by the change in angle defect, so the poles are the smoothed copy's poles
  fld.theta.assign(nF, 0);
  for (int f = 0; f < nF; f++) {
    Vec3 eS = S.P(S.F(f, 1)) - S.P(S.F(f, 0)), eO = M.P(M.F(f, 1)) - M.P(M.F(f, 0));
    fld.theta[f] = fs.theta[f] - std::atan2(eS.dot(S.b2(f)), eS.dot(S.b1(f))) + std::atan2(eO.dot(M.b2(f)), eO.dot(M.b1(f)));
  }
}

double Field::jump(const Mesh& M, int f, int g, const Vec3& ev) const {
  if (f == g) return 0;
  return wrapQ(theta[g] - (theta[f] - angIn(M, f, ev) + angIn(M, g, ev)));
}
