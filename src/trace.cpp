#include <cstdlib>
// Separatrix tracing on the surface as a motorcycle graph: every trace advances one face per round and
// stops at a feature line, at another trace (T-junction), on top of a parallel trace, or at a pole.
#include "qg.h"
#include <cmath>
#include <cstdio>

static double cross2(const Vec2& a, const Vec2& b) { return a.x() * b.y() - a.y() * b.x(); }

struct SegRef { int tr, seg; Vec2 a, b; TP ta, tb; };

static TP edgePoint(const Mesh& M, int f, int i, double u) {
  int e = M.FE(f, i), a = M.F(f, i), b = M.F(f, (i + 1) % 3);
  TP p; p.type = 1; p.id = e;
  p.t = (a == M.EV[e][0]) ? u : 1 - u;
  p.p = (1 - u) * M.P(a) + u * M.P(b);
  return p;
}

void traceAll(const Mesh& M, const Field& fld, const std::vector<Emitter>& em, std::vector<Trace>& tr) {
  int nF = M.F.rows();
  std::vector<std::vector<SegRef>> fs(nF);
  std::vector<char> isEm(M.V.rows(), 0);
  for (auto& E : em) isEm[E.v] = 1;
  struct St { int f; Vec3 h; bool alive; };
  std::vector<St> st;
  tr.clear();
  for (size_t ei = 0; ei < em.size(); ei++)
    for (auto& [f, d] : em[ei].starts) {
      Trace T; T.emitter = (int)ei;
      TP p; p.type = 0; p.id = em[ei].v; p.p = M.P(em[ei].v);
      T.pts.push_back(p);
      tr.push_back(T); st.push_back({f, d, true});
    }
  int order = 0, maxSteps = 20 * (int)std::sqrt((double)nF) + 200;
  for (int round = 0; round < maxSteps; round++) {
    bool any = false;
    for (size_t ti = 0; ti < tr.size(); ti++) {
      if (!st[ti].alive) continue;
      any = true;
      Trace& T = tr[ti]; St& S = st[ti];
      int f = S.f;
      const TP& cur = T.pts.back();
      Vec3 d = fld.best(M, f, S.h);
      Vec2 c[3]; for (int i = 0; i < 3; i++) c[i] = M.to2(f, M.P(M.F(f, i)));
      Vec2 p2 = M.to2(f, cur.p), d2(d.dot(M.b1(f)), d.dot(M.b2(f)));
      // 1) merge: another trace already crosses our entry edge right here, running the same way
      if (cur.type == 1) {
        bool merged = false;
        for (auto& s : fs[f]) {
          if (s.tr == (int)ti) continue;
          const TP* q = nullptr;
          if (s.ta.type == 1 && s.ta.id == cur.id) q = &s.ta; else if (s.tb.type == 1 && s.tb.id == cur.id) q = &s.tb;
          if (!q) continue;
          Vec2 sd = (s.b - s.a).normalized();
          if ((q->p - cur.p).norm() < 0.15 * M.avgLen && std::abs(cross2(sd, d2.normalized())) < 0.25) {
            T.pts.back() = *q; T.end = 3; S.alive = false; merged = true; break;
          }
        }
        if (merged) continue;
        // 1b) running alongside a feature/guide edge of this face, close to it: snap onto it
        // (otherwise a pole next to a guide cuts off a strip one or two triangles thin)
        if (T.segF.size() >= 2 && !getenv("QG_NOSNAP")) {
          int snapE = -1; double snapU = 0, snapD = 0.75 * M.avgLen;
          for (int i = 0; i < 3; i++) {
            int e = M.FE(f, i);
            if (!M.feat[e] || e == cur.id) continue;
            int a = M.F(f, i), b = M.F(f, (i + 1) % 3);
            if (a == em[T.emitter].v || b == em[T.emitter].v) continue;
            Vec2 ea = c[i], eb = c[(i + 1) % 3], ed = (eb - ea).normalized();
            if (std::abs(cross2(ed, d2.normalized())) > 0.3) continue;  // not parallel enough
            double u = std::min(1.0, std::max(0.0, (p2 - ea).dot(ed) / (eb - ea).norm()));
            double dist = (ea + u * (eb - ea) - p2).norm();
            if (dist < snapD) { snapD = dist; snapE = i; snapU = u; }
          }
          if (snapE >= 0) {
            TP nx = edgePoint(M, f, snapE, std::min(1 - 1e-4, std::max(1e-4, snapU)));
            T.segF.push_back(f); T.segOrder.push_back(order++);
            fs[f].push_back({(int)ti, (int)T.segF.size() - 1, p2, M.to2(f, nx.p), cur, nx});
            T.pts.push_back(nx); T.end = 1; S.alive = false; continue;
          }
        }
      }
      // 2) where does the straight segment leave the face?
      double bs = 1e300, bu = 0; int bi = -1;
      for (int i = 0; i < 3; i++) {
        if (cur.type == 1 && M.FE(f, i) == cur.id) continue;
        if (cur.type == 0 && (M.F(f, i) == cur.id || M.F(f, (i + 1) % 3) == cur.id)) continue;
        Vec2 a = c[i], e = c[(i + 1) % 3] - c[i];
        double den = cross2(d2, e);
        if (std::abs(den) < 1e-14) continue;
        double s = cross2(a - p2, e) / den, u = cross2(a - p2, d2) / den;
        if (s > 1e-12 && u >= -1e-9 && u <= 1 + 1e-9 && s < bs) { bs = s; bu = u; bi = i; }
      }
      if (bi < 0) { S.alive = false; T.end = 0; continue; }  // field turns back: give up here
      bu = std::min(1 - 1e-4, std::max(1e-4, bu));
      TP nx = edgePoint(M, f, bi, bu);
      Vec2 q2 = M.to2(f, nx.p);
      // 3) first collision along p2 -> q2
      double hs = 2; int hk = -1; double hu = 0;
      for (size_t k = 0; k < fs[f].size(); k++) {
        auto& s = fs[f][k];
        if (s.tr == (int)ti && s.seg >= (int)T.segF.size() - 1) continue;
        Vec2 e = s.b - s.a, dd = q2 - p2;
        double den = cross2(dd, e);
        if (std::abs(den) < 1e-14) continue;
        double t = cross2(s.a - p2, e) / den, u = cross2(s.a - p2, dd) / den;
        if (t > 1e-7 && t <= 1 && u >= 0 && u <= 1 && t < hs) { hs = t; hk = (int)k; hu = u; }
      }
      // 4) passing right next to another pole: end there
      int hv = -1; double vs = 2;
      for (int i = 0; i < 3; i++) {
        int w = M.F(f, i);
        if (!isEm[w] || (cur.type == 0 && cur.id == w) || w == em[T.emitter].v) continue;
        Vec2 dd = q2 - p2; double t = (c[i] - p2).dot(dd) / dd.squaredNorm();
        if (t <= 1e-6 || t > 1.2) continue;
        if ((p2 + std::min(t, 1.0) * dd - c[i]).norm() < 0.2 * M.avgLen && t < vs) { vs = t; hv = w; }
      }
      TP end = nx; int endType = -1;
      if (hv >= 0 && vs <= hs) { end.type = 0; end.id = hv; end.p = M.P(hv); endType = 4; }
      else if (hk >= 0) {
        auto& s = fs[f][hk];
        end.type = 2; end.id = f; end.p = cur.p + hs * (nx.p - cur.p);
        T.hitTrace = s.tr; T.hitSeg = s.seg; T.hitU = hu; endType = 2;
      }
      T.segF.push_back(f); T.segOrder.push_back(order++);
      fs[f].push_back({(int)ti, (int)T.segF.size() - 1, p2, M.to2(f, end.p), cur, end});
      T.pts.push_back(end);
      if (endType >= 0) { T.end = endType; S.alive = false; continue; }
      int e = nx.id;
      if (M.feat[e]) { T.end = 1; S.alive = false; continue; }
      int g = M.EF[e][0] == f ? M.EF[e][1] : M.EF[e][0];
      if (g < 0) { T.end = 1; S.alive = false; continue; }
      Vec3 h = d - d.dot(M.n(g)) * M.n(g);
      S.f = g; S.h = h.normalized();
    }
    if (!any) break;
  }
  for (auto& T : tr) if (T.end == 0 && T.pts.size() > 1 && T.pts.back().type == 1) { /* stopped on an edge: dangling */ }
}
