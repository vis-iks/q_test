// Embed the traces into the mesh: every triangle is split along the trace segments that cross it.
// Points on mesh edges are shared between the two faces, so the refined mesh stays watertight.
// Chords are inserted in creation order; a chord that ends on an earlier chord (T-junction) finds
// its end point already on the boundary of the piece it splits.
#include "qg.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <unordered_map>

static double cross2(const Vec2& a, const Vec2& b) { return a.x() * b.y() - a.y() * b.x(); }

struct Chord { int order; std::vector<int> pts; };

void refine(const Mesh& M, const std::vector<Trace>& tr, Refined& R) {
  int nV = M.V.rows(), nF = M.F.rows();
  std::vector<Vec3> P; P.reserve(nV * 2);
  for (int v = 0; v < nV; v++) P.push_back(M.P(v));
  std::map<std::pair<int, long long>, int> ekey;
  std::vector<std::vector<std::pair<double, int>>> onEdge(M.EV.size());
  auto gidOf = [&](const TP& p) -> int {
    if (p.type == 0) return p.id;
    if (p.type == 1) {
      auto k = std::make_pair(p.id, (long long)std::llround(p.t * 1e9));
      auto it = ekey.find(k);
      if (it != ekey.end()) return it->second;
      int g = (int)P.size(); P.push_back(p.p); ekey[k] = g; onEdge[p.id].push_back({p.t, g});
      return g;
    }
    int g = (int)P.size(); P.push_back(p.p); return g;
  };
  // global ids of all trace points
  std::vector<std::vector<int>> gid(tr.size());
  for (size_t i = 0; i < tr.size(); i++) for (auto& p : tr[i].pts) gid[i].push_back(gidOf(p));
  // interior points of chords: end points of traces that hit them
  std::map<std::pair<int, int>, std::vector<std::pair<double, int>>> inter;
  for (size_t i = 0; i < tr.size(); i++)
    if (tr[i].end == 2 && tr[i].hitTrace >= 0) inter[{tr[i].hitTrace, tr[i].hitSeg}].push_back({tr[i].hitU, gid[i].back()});
  std::vector<std::vector<Chord>> chords(nF);
  for (size_t i = 0; i < tr.size(); i++)
    for (size_t s = 0; s < tr[i].segF.size(); s++) {
      Chord c; c.order = tr[i].segOrder[s];
      c.pts.push_back(gid[i][s]);
      auto it = inter.find({(int)i, (int)s});
      if (it != inter.end()) { auto v = it->second; std::sort(v.begin(), v.end()); for (auto& [u, g] : v) if (c.pts.back() != g) c.pts.push_back(g); }
      if (c.pts.back() != gid[i][s + 1]) c.pts.push_back(gid[i][s + 1]);
      if (c.pts.size() >= 2) chords[tr[i].segF[s]].push_back(c);
    }
  for (auto& v : onEdge) std::sort(v.begin(), v.end());
  // cut edges: trace pieces and feature edges split at their points
  std::vector<std::array<int, 2>> cut;
  for (auto& fc : chords) for (auto& c : fc) for (size_t k = 0; k + 1 < c.pts.size(); k++) cut.push_back({c.pts[k], c.pts[k + 1]});
  for (size_t e = 0; e < M.EV.size(); e++) {
    if (!M.feat[e]) continue;
    int prev = M.EV[e][0];
    for (auto& [t, g] : onEdge[e]) { cut.push_back({prev, g}); prev = g; }
    cut.push_back({prev, M.EV[e][1]});
  }
  std::vector<std::array<int, 3>> outF; std::vector<int> origF;
  R.failedChords = 0;
  for (int f = 0; f < nF; f++) {
    std::vector<int> poly;
    for (int i = 0; i < 3; i++) {
      int a = M.F(f, i), e = M.FE(f, i);
      poly.push_back(a);
      auto& v = onEdge[e];
      if (a == M.EV[e][0]) for (auto& x : v) poly.push_back(x.second);
      else for (auto it = v.rbegin(); it != v.rend(); ++it) poly.push_back(it->second);
    }
    std::unordered_map<int, Vec2> p2;
    auto pos = [&](int g) -> const Vec2& { auto it = p2.find(g); if (it == p2.end()) it = p2.emplace(g, M.to2(f, P[g])).first; return it->second; };
    std::vector<std::vector<int>> pieces{poly};
    auto& fc = chords[f];
    std::sort(fc.begin(), fc.end(), [](const Chord& a, const Chord& b) { return a.order < b.order; });
    for (auto& c : fc) {
      int a = c.pts.front(), b = c.pts.back();
      if (a == b) continue;
      Vec2 mid = 0.5 * (pos(c.pts[0]) + pos(c.pts[1]));
      int found = -1, ia = -1, ib = -1;
      for (size_t k = 0; k < pieces.size() && found < 0; k++) {
        auto& pc = pieces[k];
        auto fa = std::find(pc.begin(), pc.end(), a), fb = std::find(pc.begin(), pc.end(), b);
        if (fa == pc.end() || fb == pc.end()) continue;
        bool inside = true;  // convex piece, counter-clockwise
        double scale = M.avgLen * M.avgLen;
        for (size_t q = 0; q < pc.size(); q++) {
          const Vec2 &u = pos(pc[q]), &w = pos(pc[(q + 1) % pc.size()]);
          if (cross2(w - u, mid - u) < -1e-12 * scale) { inside = false; break; }
        }
        if (inside) { found = (int)k; ia = int(fa - pc.begin()); ib = int(fb - pc.begin()); }
      }
      if (found < 0) { R.failedChords++; continue; }
      auto pc = pieces[found]; int n = (int)pc.size();
      if (c.pts.size() == 2 && ((ia + 1) % n == ib || (ib + 1) % n == ia)) continue;  // already an edge
      std::vector<int> p1, p2v;
      for (int q = ia;; q = (q + 1) % n) { p1.push_back(pc[q]); if (q == ib) break; }
      for (int q = ib;; q = (q + 1) % n) { p2v.push_back(pc[q]); if (q == ia) break; }
      for (int q = (int)c.pts.size() - 2; q >= 1; q--) p1.push_back(c.pts[q]);
      for (int q = 1; q + 1 < (int)c.pts.size(); q++) p2v.push_back(c.pts[q]);
      pieces[found] = p1; pieces.push_back(p2v);
    }
    // ear clipping on each convex piece (collinear points are kept, never clipped as ears)
    for (auto pc : pieces) {
      double scale = M.avgLen * M.avgLen * 1e-12;
      int guard = 0;
      while (pc.size() > 3 && guard++ < 1000) {
        int n = (int)pc.size(), best = -1; double bestA = 0;
        for (int q = 0; q < n; q++) {
          double A = cross2(pos(pc[q]) - pos(pc[(q + n - 1) % n]), pos(pc[(q + 1) % n]) - pos(pc[q]));
          if (A > bestA) { bestA = A; best = q; }
        }
        if (best < 0 || bestA < scale) break;
        outF.push_back({pc[(best + n - 1) % n], pc[best], pc[(best + 1) % n]}); origF.push_back(f);
        pc.erase(pc.begin() + best);
      }
      if (pc.size() == 3) { outF.push_back({pc[0], pc[1], pc[2]}); origF.push_back(f); }
      else if (pc.size() > 3) for (size_t q = 1; q + 1 < pc.size(); q++) { outF.push_back({pc[0], pc[q], pc[q + 1]}); origF.push_back(f); }
    }
  }
  R.V.resize(P.size(), 3);
  for (size_t i = 0; i < P.size(); i++) R.V.row(i) = P[i].transpose();
  R.F.resize(outF.size(), 3);
  for (size_t i = 0; i < outF.size(); i++) for (int k = 0; k < 3; k++) R.F(i, k) = outF[i][k];
  R.origFace = origF; R.cut = cut;
}
