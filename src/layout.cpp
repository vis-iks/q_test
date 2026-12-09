// Patches = connected components of refined faces between cut edges. Nodes split cut lines into arcs.
// A patch is usable if it is a disk with exactly four corners; corners come from exact angle sums.
#include "qg.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <unordered_map>

static const double PI = 3.14159265358979323846;
static long long ek(int a, int b) { if (a > b) std::swap(a, b); return (long long)a * 4000000007LL + b; }

void buildLayout(const Mesh& M, const Field& fld, const Refined& R, const std::vector<Emitter>& em, const std::vector<int>& qidx, Layout& L) {
  int nV = R.V.rows(), nF = R.F.rows(), nV0 = M.V.rows();
  std::unordered_map<long long, int> cutSet;
  std::vector<std::vector<int>> cadj(nV);
  for (auto& c : R.cut) {
    if (c[0] == c[1]) continue;
    if (cutSet.emplace(ek(c[0], c[1]), 1).second) { cadj[c[0]].push_back(c[1]); cadj[c[1]].push_back(c[0]); }
  }
  auto isCut = [&](int a, int b) { return cutSet.count(ek(a, b)) > 0; };
  // corner angles
  std::vector<std::array<double, 3>> ang(nF);
  std::vector<double> total(nV, 0);
  for (int f = 0; f < nF; f++)
    for (int k = 0; k < 3; k++) {
      Vec3 p = R.V.row(R.F(f, k)), a = R.V.row(R.F(f, (k + 1) % 3)), b = R.V.row(R.F(f, (k + 2) % 3));
      Vec3 u = a - p, w = b - p;
      ang[f][k] = std::atan2(u.cross(w).norm(), u.dot(w));
      total[R.F(f, k)] += ang[f][k];
    }
  // patches by flood fill across non-cut edges
  std::unordered_map<long long, std::vector<int>> ef;
  for (int f = 0; f < nF; f++) for (int k = 0; k < 3; k++) ef[ek(R.F(f, k), R.F(f, (k + 1) % 3))].push_back(f);
  L.faceP.assign(nF, -1);
  int np = 0;
  for (int f0 = 0; f0 < nF; f0++) {
    if (L.faceP[f0] >= 0) continue;
    std::vector<int> st{f0}; L.faceP[f0] = np;
    while (!st.empty()) {
      int f = st.back(); st.pop_back();
      for (int k = 0; k < 3; k++) {
        int a = R.F(f, k), b = R.F(f, (k + 1) % 3);
        if (isCut(a, b)) continue;
        for (int g : ef[ek(a, b)]) if (L.faceP[g] < 0) { L.faceP[g] = np; st.push_back(g); }
      }
    }
    np++;
  }
  // nodes
  std::vector<int> val(nV0, 0);  // valence of interior singularities (0 = none)
  for (auto& E : em) if (E.kind == 0) val[E.v] = E.valence;
  std::vector<char> emV(nV, 0);
  for (auto& E : em) emV[E.v] = 1;
  L.isNode.assign(nV, 0);
  for (int v = 0; v < nV; v++) {
    int d = (int)cadj[v].size();
    if (d == 0) continue;
    if (d != 2 || emV[v]) { L.isNode[v] = 1; continue; }
    Vec3 p = R.V.row(v), a = R.V.row(cadj[v][0]), b = R.V.row(cadj[v][1]);
    if ((a - p).normalized().dot((b - p).normalized()) > std::cos(135 * PI / 180)) L.isNode[v] = 1;  // sharp turn
  }
  for (int pass = 0; pass < 4; pass++) {
  L.arcs.clear(); L.patches.clear();
  std::vector<int> addNode;
  // arcs: walk cut edges between nodes
  std::set<long long> used;
  auto walk = [&](int s, int nb) {
    Arc A; A.v = {s, nb}; used.insert(ek(s, nb));
    int prev = s, cur = nb;
    while (!L.isNode[cur]) {
      int nx = -1;
      for (int w : cadj[cur]) if (w != prev && !used.count(ek(cur, w))) { nx = w; break; }
      if (nx < 0) break;
      used.insert(ek(cur, nx)); A.v.push_back(nx); prev = cur; cur = nx;
    }
    for (size_t k = 1; k < A.v.size(); k++) A.L += (R.V.row(A.v[k]) - R.V.row(A.v[k - 1])).norm();
    L.arcs.push_back(A);
  };
  for (int v = 0; v < nV; v++) if (L.isNode[v]) for (int w : cadj[v]) if (!used.count(ek(v, w))) walk(v, w);
  for (int v = 0; v < nV; v++) for (int w : cadj[v]) if (!used.count(ek(v, w))) { L.isNode[v] = 1; walk(v, w); }
  std::map<std::pair<int, int>, std::pair<int, bool>> dirArc;
  for (size_t i = 0; i < L.arcs.size(); i++) {
    auto& v = L.arcs[i].v; int n = (int)v.size();
    dirArc[{v[0], v[1]}] = {(int)i, true}; dirArc[{v[n - 1], v[n - 2]}] = {(int)i, false};
  }
  // patches: boundary loop, disk test, corners, sides
  L.patches.assign(np, Patch());
  for (int f = 0; f < nF; f++) L.patches[L.faceP[f]].faces.push_back(f);
  for (int pi = 0; pi < np; pi++) {
    Patch& Pt = L.patches[pi];
    std::unordered_map<int, std::vector<int>> out;  // boundary half-edges a->b with the patch on the left
    std::set<int> pv; std::set<long long> pe;
    int nb = 0;
    for (int f : Pt.faces)
      for (int k = 0; k < 3; k++) {
        int a = R.F(f, k), b = R.F(f, (k + 1) % 3);
        pv.insert(a); pe.insert(ek(a, b));
        int cnt = 0; for (int g : ef[ek(a, b)]) cnt += (L.faceP[g] == pi);
        // a cut with this patch on both sides is a slit (a trace or guide that ends inside the patch):
        // it is not part of the patch outline, the quads simply run across it
        bool boundary = cnt < 2 || (isCut(a, b) && cnt < 2);
        if (boundary) { out[a].push_back(b); nb++; }
      }
    if (getenv("QG_DEBUG")) {
      int slit = 0; std::set<long long> seen;
      for (int f : Pt.faces) for (int k = 0; k < 3; k++) { int a = R.F(f, k), b = R.F(f, (k + 1) % 3); if (isCut(a, b) && seen.insert(ek(a, b)).second) { int c = 0; for (int g : ef[ek(a, b)]) c += (L.faceP[g] == pi); if (c >= 2) slit++; } }
      if (slit) fprintf(stderr, "pass %d patch %d: %d slit edges, %zu faces\n", pass, pi, slit, Pt.faces.size());
    }
    int chi = (int)pv.size() - (int)pe.size() + (int)Pt.faces.size();
    if (chi != 1) { Pt.bad = "not a disk"; continue; }
    bool pinched = false; for (auto& [a, v] : out) if (v.size() != 1) pinched = true;
    if (pinched || out.empty()) { Pt.bad = "pinched boundary"; continue; }
    // the single boundary loop, cut into arcs at nodes
    int start = -1; for (auto& [a, v] : out) if (L.isNode[a]) { start = a; break; }
    if (start < 0) { Pt.bad = "no nodes on boundary"; continue; }
    std::vector<std::pair<int, bool>> seq; std::vector<int> at;  // arc sequence and the node it starts from
    int cur = start, guard = 0; bool fail = false;
    do {
      int nx = out[cur][0];
      auto it = dirArc.find({cur, nx});
      if (it == dirArc.end()) { fail = true; break; }
      seq.push_back(it->second); at.push_back(cur);
      auto& av = L.arcs[it->second.first].v;
      cur = it->second.second ? av.back() : av.front();
    } while (cur != start && guard++ < 100000);
    int steps = 0; for (auto& s : seq) steps += (int)L.arcs[s.first].v.size() - 1;
    if (fail || cur != start || steps != nb) { Pt.bad = "boundary is not one loop"; continue; }
    // patch angle at a node; at poles every sector counts as 90 degrees in parameter space
    // (measuring the field's turning across the fan instead was tried and was not better)
    auto paramAngle = [&](int w, std::pair<int, bool>) -> double {
      double th = 0;
      for (int f : Pt.faces) for (int c = 0; c < 3; c++) if (R.F(f, c) == w) th += ang[f][c];
      return (w < nV0 && val[w]) ? th / total[w] * val[w] * PI / 2 : th;
    };
    // corner test at each node: angle of the patch at that vertex, measured in field terms
    std::vector<int> corners;
    for (size_t k = 0; k < seq.size(); k++) {
      double param = paramAngle(at[k], seq[k]);
      if (getenv("QG_CORN") && atoi(getenv("QG_CORN")) == pi) { int w = at[k]; double th = 0; for (int f : Pt.faces) for (int c = 0; c < 3; c++) if (R.F(f, c) == w) th += ang[f][c];
        fprintf(stderr, "pass %d node %d (orig %d, val %d): geo %.0f field %.0f  at %.2f %.2f %.2f\n", pass, w, w < nV0, w < nV0 ? val[w] : 0, th * 180 / PI, param * 180 / PI, R.V(w, 0), R.V(w, 1), R.V(w, 2)); }
      if (param < 0.75 * PI) corners.push_back((int)k);
    }
    if (corners.size() != 4) {
      int n = (int)seq.size();
      if (n < 4) {  // too few nodes: split this patch's longest arc at its middle and redo the layout
        int best = -1; for (int k = 0; k < n; k++) { auto& A = L.arcs[seq[k].first]; if (A.v.size() >= 3 && (best < 0 || A.L > L.arcs[seq[best].first].L)) best = k; }
        if (best >= 0) { auto& A = L.arcs[seq[best].first]; addNode.push_back(A.v[A.v.size() / 2]); }
        Pt.bad = std::to_string(corners.size()) + " corners"; continue;
      }
      // choose the 4 nodes that are most corner-like and give the most balanced rectangle;
      // the others become straight (180 degree) points on its sides
      std::vector<double> gain(n), len(n);
      for (int k = 0; k < n; k++) {
        double param = paramAngle(at[k], seq[k]);
        gain[k] = (param - PI / 2) * (param - PI / 2) - (param - PI) * (param - PI);
        len[k] = L.arcs[seq[k].first].L;
      }
      std::vector<double> cum(n + 1, 0); for (int k = 0; k < n; k++) cum[k + 1] = cum[k] + len[k];
      auto side = [&](int a, int b) { return cum[b] - cum[a]; };
      double bestC = 1e300; int bc[4] = {0, 1, 2, 3};
      for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) for (int c = b + 1; c < n; c++) for (int d = c + 1; d < n; d++) {
        double s0 = side(a, b), s1 = side(b, c), s2 = side(c, d), s3 = cum[n] - side(a, d);
        double i0 = (s0 - s2) / (s0 + s2), i1 = (s1 - s3) / (s1 + s3);
        double C = gain[a] + gain[b] + gain[c] + gain[d] + 2.0 * (i0 * i0 + i1 * i1);
        if (C < bestC) { bestC = C; bc[0] = a; bc[1] = b; bc[2] = c; bc[3] = d; }
      }
      Pt.forced = (int)corners.size() + 1;  // +1 so that 0 natural corners still reads as forced
      corners.assign(bc, bc + 4);
    }
    Pt.sides.assign(4, {});
    for (int s = 0; s < 4; s++) for (int k = corners[s]; k != corners[(s + 1) % 4]; k = (k + 1) % (int)seq.size()) Pt.sides[s].push_back(seq[k]);
  }
  int added = 0; for (int v : addNode) if (!L.isNode[v]) { L.isNode[v] = 1; added++; }
  L.split += added;
  if (!added) break;
  }
}
