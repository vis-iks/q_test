// QuadGuide 3D prototype: patch-based quad remeshing on triangle meshes.
// Pipeline: features + guides -> cross field -> singularities -> separatrix tracing (motorcycle graph)
//           -> mesh refinement along traces -> patches with 4 corners -> integer edge counts -> quads.
#pragma once
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <array>
#include <map>
#include <string>
#include <vector>

using Vec3 = Eigen::Vector3d;
using Vec2 = Eigen::Vector2d;

struct Mesh {
  Eigen::MatrixXd V;            // #V x 3
  Eigen::MatrixXi F;            // #F x 3
  Eigen::MatrixXd N, B1, B2;    // per-face normal and tangent basis (libigl local_basis)
  Eigen::MatrixXi TT, TTi;      // TT(f,i): face across edge F(f,i)->F(f,(i+1)%3), -1 on boundary
  Eigen::MatrixXi FE;           // FE(f,i): edge id of edge F(f,i)->F(f,(i+1)%3)
  std::vector<std::array<int, 2>> EV;  // edge vertices, EV[e][0] < EV[e][1]
  std::vector<std::array<int, 2>> EF;  // faces on each edge, -1 if none
  std::vector<std::vector<std::pair<int, int>>> VFc;  // per vertex: (face, corner)
  std::vector<char> feat;   // edge is a hard line: boundary, sharp crease or guide
  std::vector<char> guide;  // edge comes from a user guide
  std::vector<Vec3> gdir;   // guide edges: tangent smoothed along the guide (edge paths zigzag)
  double avgLen = 0, diag = 0;
  void build();
  Vec3 P(int v) const { return V.row(v).transpose(); }
  Vec3 b1(int f) const { return B1.row(f).transpose(); }
  Vec3 b2(int f) const { return B2.row(f).transpose(); }
  Vec3 n(int f) const { return N.row(f).transpose(); }
  Vec2 to2(int f, const Vec3& p) const { Vec3 d = p - P(F(f, 0)); return Vec2(d.dot(b1(f)), d.dot(b2(f))); }
  int corner(int f, int v) const { for (int i = 0; i < 3; i++) if (F(f, i) == v) return i; return -1; }
  double cornerAngle(int f, int c) const;
  // faces around v in counter-clockwise order; open = true if v is on the boundary
  std::vector<std::pair<int, int>> ring(int v, bool& open) const;
};

bool loadMesh(const std::string& path, Mesh& M);

// ---- features, guides, field
void markFeatures(Mesh& M, double angleDeg);
// guides: polylines given as vertex ids; consecutive ids are joined by shortest edge paths
void addGuides(Mesh& M, const std::vector<std::vector<int>>& guides);

struct Field {
  std::vector<double> theta;  // per face: angle of one cross direction in (B1, B2)
  Vec3 dir(const Mesh& M, int f, int k) const;  // k-th of the four directions
  Vec3 best(const Mesh& M, int f, const Vec3& h) const;  // direction closest to heading h
  int defectSign = -1;  // set by singularities(): sign convention for the angle defect
  // field rotation from face f to face g across the shared edge direction ev, relative to parallel transport
  double jump(const Mesh& M, int f, int g, const Vec3& ev) const;
};
void crossField(const Mesh& M, Field& fld);
// The same field, solved on a copy of the mesh smoothed at length scale h (feature and guide
// vertices held fixed) and mapped back. Detail smaller than h then no longer creates pole pairs.
void crossFieldSmoothed(const Mesh& M, double h, Field& fld);

struct Emitter {
  int v;
  int kind;      // 0 interior singularity, 1 feature corner, 2 dangling feature end
  int valence;   // for singularities: 3, 5, ...
  std::vector<std::pair<int, Vec3>> starts;  // (face, direction) of each separatrix
};
// quarter index per vertex (+1 = valence 3, -1 = valence 5), and separatrix emitters
void singularities(const Mesh& M, const Field& fld, std::vector<int>& qidx, std::vector<Emitter>& em);

// ---- tracing
struct TP {          // a point on the mesh
  int type;          // 0 vertex, 1 edge, 2 face interior
  int id;            // vertex id | edge id | face id
  double t = 0;      // param along EV[e][0] -> EV[e][1] for edge points
  Vec3 p;
};
struct Trace {
  int emitter;
  std::vector<TP> pts;         // pts[i] -> pts[i+1] lies in face segF[i]
  std::vector<int> segF, segOrder;
  int end = 0;                 // 0 stopped/limit, 1 feature line, 2 hit trace, 3 merged on edge, 4 reached emitter
  int hitTrace = -1, hitSeg = -1; double hitU = 0;
};
void traceAll(const Mesh& M, const Field& fld, const std::vector<Emitter>& em, std::vector<Trace>& tr);

// ---- refinement: split every triangle along the traces
struct Refined {
  Eigen::MatrixXd V; Eigen::MatrixXi F;
  std::vector<int> origFace;                 // refined face -> original face
  std::vector<std::array<int, 2>> cut;       // edges that lie on traces or feature lines
  int failedChords = 0;
};
void refine(const Mesh& M, const std::vector<Trace>& tr, Refined& R);

// ---- layout
struct Arc { std::vector<int> v; double L = 0; bool feature = false; };
struct Patch {
  std::vector<int> faces;                   // refined faces
  std::vector<std::vector<std::pair<int, bool>>> sides;  // 4 sides: (arc, forward)
  std::string bad;                          // empty if usable
  int forced = 0;                           // usable only after choosing 4 corners among its nodes (natural count)
};
struct Layout {
  std::vector<Arc> arcs; std::vector<Patch> patches; std::vector<int> faceP;
  std::vector<char> isNode;
  int split = 0;   // arcs split so that patches with fewer than 4 nodes get one
};
void buildLayout(const Mesh& M, const Field& fld, const Refined& R, const std::vector<Emitter>& em, const std::vector<int>& qidx, Layout& L);

// ---- quantization and quads
// returns per-arc integer counts; counts constraint violations of together/one-by-one
std::vector<int> quantize(const Layout& L, double target, int& violTogether, int& violNaive, std::vector<int>& naive);
struct QuadMesh { std::vector<Vec3> V; std::vector<std::array<int, 4>> Q; std::vector<int> qp; int patchesFilled = 0, patchesPadded = 0; };
void fillPatches(const Mesh& M, const Refined& R, const Layout& L, const std::vector<int>& n, QuadMesh& Q);
void smoothQuads(const Mesh& M, const Layout& L, QuadMesh& Q, int iters);
