// quadguide: patch-based quad remeshing prototype.
//   quadguide mesh.(obj|off|ply) [--len 0.02] [--angle 35] [--guides g.txt] [--smooth 10] [--out prefix]
// --len    target quad edge length as a fraction of the bounding-box diagonal
// --angle  dihedral angle (degrees) above which an edge is a sharp feature
// --guides text file, one guide per line: vertex ids joined by shortest edge paths
// Writes prefix.obj (quads) and prefix.json (every stage, for the viewer).
#include "qg.h"
#include <Eigen/Sparse>
#include <set>
#include <igl/upsample.h>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <sstream>

struct Timer { std::chrono::steady_clock::time_point t = std::chrono::steady_clock::now();
  double lap() { auto n = std::chrono::steady_clock::now(); double s = std::chrono::duration<double>(n - t).count(); t = n; return s; } };

static void num(std::ostream& o, double x) { char b[32]; snprintf(b, 32, "%.5g", x); o << b; }
static void vec(std::ostream& o, const Vec3& p) { num(o, p.x()); o << ','; num(o, p.y()); o << ','; num(o, p.z()); }

int main(int argc, char** argv) {
  if (argc < 2) { fprintf(stderr, "usage: quadguide mesh [--len f] [--angle deg] [--guides file] [--smooth n] [--fieldsmooth k] [--subdiv n] [--out prefix]\n"); return 1; }
  std::string in = argv[1], out = "out", gfile; double lenF = 0.02, angle = 35; int smooth = 10; double fsm = 1; int subdiv = -1;
  for (int i = 2; i + 1 < argc; i += 2) {
    std::string k = argv[i];
    if (k == "--len") lenF = atof(argv[i + 1]); else if (k == "--angle") angle = atof(argv[i + 1]);
    else if (k == "--guides") gfile = argv[i + 1]; else if (k == "--smooth") smooth = atoi(argv[i + 1]);
    else if (k == "--out") out = argv[i + 1]; else if (k == "--fieldsmooth") fsm = atof(argv[i + 1]); else if (k == "--subdiv") subdiv = atoi(argv[i + 1]);
  }
  Timer T, total;
  Mesh M;
  if (!loadMesh(in, M)) { fprintf(stderr, "cannot read %s\n", in.c_str()); return 1; }
  printf("mesh        %d vertices, %d faces, avg edge %.4g, diag %.4g\n", (int)M.V.rows(), (int)M.F.rows(), M.avgLen, M.diag);
  markFeatures(M, angle);
  // the pipeline works at the input's resolution: split every triangle into 4 (midpoints, shape unchanged)
  // until triangles are well below the quad size. Creases found on the input are carried over;
  // original vertex ids are kept, so guide files still apply (guides are laid on the fine mesh).
  for (int it = 0; subdiv < 0 ? (M.avgLen > lenF * M.diag / 1.5 && it < 3) : it < subdiv; it++) {
    std::set<std::pair<int, int>> fe;
    for (size_t e = 0; e < M.EV.size(); e++) if (M.feat[e]) fe.insert({M.EV[e][0], M.EV[e][1]});
    Eigen::SparseMatrix<double> Sm; Eigen::MatrixXi F2;
    igl::upsample((int)M.V.rows(), M.F, Sm, F2);
    std::vector<std::vector<int>> par(Sm.rows());
    for (int k = 0; k < Sm.outerSize(); k++) for (Eigen::SparseMatrix<double>::InnerIterator q(Sm, k); q; ++q) if (q.value() != 0) par[q.row()].push_back((int)q.col());
    Eigen::MatrixXd V2 = Sm * M.V;
    M.V = V2; M.F = F2; M.build();
    for (size_t e = 0; e < M.EV.size(); e++) {
      std::set<int> u(par[M.EV[e][0]].begin(), par[M.EV[e][0]].end()); u.insert(par[M.EV[e][1]].begin(), par[M.EV[e][1]].end());
      if (u.size() == 2 && fe.count({*u.begin(), *u.rbegin()})) M.feat[e] = 1;
    }
    printf("subdivided  %d vertices, %d faces, avg edge %.4g\n", (int)M.V.rows(), (int)M.F.rows(), M.avgLen);
  }
  std::vector<std::vector<int>> guides;
  if (!gfile.empty()) {
    std::ifstream g(gfile); std::string line;
    while (std::getline(g, line)) { std::istringstream ss(line); std::vector<int> v; int x; while (ss >> x) v.push_back(x); if (v.size() >= 2) guides.push_back(v); }
  }
  addGuides(M, guides);
  int nfe = 0, nge = 0; for (size_t e = 0; e < M.EV.size(); e++) { nfe += M.feat[e]; nge += M.guide[e]; }
  printf("features    %d feature/boundary edges, %d guide edges (%d guides)   %.2fs\n", nfe, nge, (int)guides.size(), T.lap());
  Field fld; crossFieldSmoothed(M, fsm * lenF * M.diag, fld);
  printf("cross field solved   %.2fs\n", T.lap());
  std::vector<int> qidx; std::vector<Emitter> em; singularities(M, fld, qidx, em);
  int v3 = 0, v5 = 0, other = 0, corners = 0, dang = 0, qsum = 0;
  for (int q : qidx) qsum += q;
  for (auto& E : em) { if (E.kind == 0) { if (E.valence == 3) v3++; else if (E.valence == 5) v5++; else other++; } else if (E.kind == 1) corners++; else dang++; }
  printf("poles       %d valence-3, %d valence-5, %d other; sum of quarter indices %d; %d concave feature corners, %d dangling feature ends   %.2fs\n", v3, v5, other, qsum, corners, dang, T.lap());
  std::vector<Trace> tr; traceAll(M, fld, em, tr);
  int ends[5] = {0, 0, 0, 0, 0}; for (auto& t : tr) ends[t.end]++;
  printf("traces      %d (feature %d, T-junction %d, merged %d, at pole %d, stopped %d)   %.2fs\n", (int)tr.size(), ends[1], ends[2], ends[3], ends[4], ends[0], T.lap());
  Refined R; refine(M, tr, R);
  printf("refined     %d vertices, %d faces, %d chords could not be inserted   %.2fs\n", (int)R.V.rows(), (int)R.F.rows(), R.failedChords, T.lap());
  Layout L; buildLayout(M, fld, R, em, qidx, L);
  std::map<std::string, int> why; int good = 0;
  for (auto& p : L.patches) { if (p.bad.empty()) good++; else why[p.bad]++; }
  int forced = 0; for (auto& p : L.patches) forced += p.bad.empty() && p.forced;
  printf("layout      %d patches, %d usable (%d with chosen corners, %d arcs split), %d arcs", (int)L.patches.size(), good, forced, L.split, (int)L.arcs.size());
  for (auto& [k, v] : why) printf("; %d %s", v, k.c_str());
  printf("   %.2fs\n", T.lap());
  int vT = 0, vN = 0; std::vector<int> naive;
  double target = lenF * M.diag;
  auto n = quantize(L, target, vT, vN, naive);
  printf("quantize    target edge %.4g; patches with mismatched sides: %d together, %d rounding one by one   %.2fs\n", target, vT, vN, T.lap());
  QuadMesh Q; fillPatches(M, R, L, n, Q); smoothQuads(M, L, Q, smooth);
  // irregular interior vertices of the quad mesh
  std::vector<int> deg(Q.V.size(), 0); std::map<std::pair<int, int>, int> edgeUse;
  for (auto& q : Q.Q) for (int k = 0; k < 4; k++) { int a = q[k], b = q[(k + 1) % 4]; edgeUse[{std::min(a, b), std::max(a, b)}]++; }
  std::vector<char> onB(Q.V.size(), 0);
  for (auto& [e, c] : edgeUse) { deg[e.first]++; deg[e.second]++; if (c == 1) { onB[e.first] = 1; onB[e.second] = 1; } }
  int irr = 0; for (size_t v = 0; v < Q.V.size(); v++) if (!onB[v] && deg[v] && deg[v] != 4) irr++;
  printf("quads       %d quads, %d vertices, %d patches filled (%d with a triangle to absorb a mismatch), %d irregular interior vertices   %.2fs\n", (int)Q.Q.size(), (int)Q.V.size(), Q.patchesFilled, Q.patchesPadded, irr, T.lap());
  printf("total       %.2fs\n", total.lap());
  {
    std::ofstream o(out + ".obj");
    for (auto& p : Q.V) o << "v " << p.x() << ' ' << p.y() << ' ' << p.z() << '\n';
    for (auto& q : Q.Q) {  // a quad with a repeated vertex is written as a triangle
      std::vector<int> f; for (int k = 0; k < 4; k++) if (q[k] != q[(k + 3) % 4]) f.push_back(q[k]);
      if (f.size() < 3) continue;
      o << 'f'; for (int v : f) o << ' ' << v + 1; o << '\n';
    }
  }
  std::ofstream j(out + ".json");
  j << "{\"stats\":{\"V\":" << M.V.rows() << ",\"F\":" << M.F.rows() << ",\"v3\":" << v3 << ",\"v5\":" << v5 << ",\"traces\":" << tr.size()
    << ",\"patches\":" << L.patches.size() << ",\"usable\":" << good << ",\"arcs\":" << L.arcs.size() << ",\"violT\":" << vT << ",\"violN\":" << vN
    << ",\"quads\":" << Q.Q.size() << ",\"qverts\":" << Q.V.size() << ",\"irregular\":" << irr << ",\"failedChords\":" << R.failedChords << "},\n";
  j << "\"V\":["; for (int v = 0; v < M.V.rows(); v++) { if (v) j << ','; vec(j, M.P(v)); } j << "],\n";
  j << "\"F\":["; for (int f = 0; f < M.F.rows(); f++) { if (f) j << ','; j << M.F(f, 0) << ',' << M.F(f, 1) << ',' << M.F(f, 2); } j << "],\n";
  j << "\"feat\":["; bool first = true;
  for (size_t e = 0; e < M.EV.size(); e++) if (M.feat[e]) { if (!first) j << ','; first = false; j << M.EV[e][0] << ',' << M.EV[e][1] << ',' << (int)M.guide[e]; }
  j << "],\n\"cross\":[";
  int step = std::max(1, (int)M.F.rows() / 6000);
  for (int f = 0; f < M.F.rows(); f += step) {
    if (f) j << ',';
    Vec3 c = (M.P(M.F(f, 0)) + M.P(M.F(f, 1)) + M.P(M.F(f, 2))) / 3; vec(j, c); j << ','; vec(j, fld.dir(M, f, 0)); j << ','; vec(j, M.n(f));
  }
  j << "],\n\"sing\":["; first = true;
  for (auto& E : em) { if (!first) j << ','; first = false; vec(j, M.P(E.v)); j << ',' << (E.kind == 0 ? E.valence : E.kind == 1 ? -1 : -2); }
  j << "],\n\"traces\":[";
  for (size_t i = 0; i < tr.size(); i++) { if (i) j << ','; j << '['; for (size_t k = 0; k < tr[i].pts.size(); k++) { if (k) j << ','; vec(j, tr[i].pts[k].p); } j << ']'; }
  j << "],\n\"RV\":["; for (int v = 0; v < R.V.rows(); v++) { if (v) j << ','; vec(j, R.V.row(v).transpose()); } j << "],\n";
  j << "\"RF\":["; for (int f = 0; f < R.F.rows(); f++) { if (f) j << ','; j << R.F(f, 0) << ',' << R.F(f, 1) << ',' << R.F(f, 2); } j << "],\n";
  j << "\"QP\":["; for (size_t q = 0; q < Q.qp.size(); q++) { if (q) j << ','; j << Q.qp[q]; } j << "],\n";
  j << "\"pinfo\":["; for (size_t p = 0; p < L.patches.size(); p++) { if (p) j << ','; int c[4] = {0, 0, 0, 0}; for (int s = 0; s < 4 && s < (int)L.patches[p].sides.size(); s++) for (auto& [a, f] : L.patches[p].sides[s]) c[s] += n[a]; j << '[' << L.patches[p].forced << ',' << c[0] << ',' << c[1] << ',' << c[2] << ',' << c[3] << ']'; } j << "],\n";
  j << "\"faceP\":["; for (size_t f = 0; f < L.faceP.size(); f++) { if (f) j << ','; j << L.faceP[f]; } j << "],\n";
  j << "\"pbad\":["; for (size_t p = 0; p < L.patches.size(); p++) { if (p) j << ','; j << (L.patches[p].bad.empty() ? 0 : 1); } j << "],\n";
  j << "\"arcs\":[";
  for (size_t a = 0; a < L.arcs.size(); a++) { if (a) j << ','; j << "{\"n\":" << n[a] << ",\"r\":" << naive[a] << ",\"p\":["; for (size_t k = 0; k < L.arcs[a].v.size(); k++) { if (k) j << ','; vec(j, R.V.row(L.arcs[a].v[k]).transpose()); } j << "]}"; }
  j << "],\n\"QV\":["; for (size_t v = 0; v < Q.V.size(); v++) { if (v) j << ','; vec(j, Q.V[v]); } j << "],\n";
  j << "\"Q\":["; for (size_t q = 0; q < Q.Q.size(); q++) { if (q) j << ','; j << Q.Q[q][0] << ',' << Q.Q[q][1] << ',' << Q.Q[q][2] << ',' << Q.Q[q][3]; } j << "]}\n";
  return 0;
}
