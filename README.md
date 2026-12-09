# QuadGuide 3D prototype

A patch-based quad remesher for triangle meshes, written in C++ with libigl and Eigen (both header-only).
It is a port of the 2D pipeline from the interactive explainer.

```
features + guides -> cross field -> poles -> separatrices (motorcycle graph)
  -> split mesh along traces -> 4-corner patches -> integer edge counts -> quads
```

## Repository layout

| Folder | Contents |
|---|---|
| `src/` | the C++ prototype |
| `data/` | test meshes (from libigl-tutorial-data) and a guide file for the bumpy sphere |
| `viewer/` | three.js viewer for the stages, plus the JSON and OBJ results it shows |
| `PAPERS.md` | reading list of modern papers beyond QEx, mapped onto this prototype |
| `explainer-2d/` | the interactive 2D explainer of the same pipeline (open `index.html` in a browser) |

`deps/` and `build/` are not committed; the build steps below fetch and create them.

## Build

```
git clone --depth 1 -b v2.5.0 https://github.com/libigl/libigl deps/libigl
git clone --depth 1 -b 3.4.0 https://gitlab.com/libeigen/eigen deps/eigen
cmake -S . -B build && cmake --build build -j4
```

## Run

```
build/quadguide data/fandisk.off --len 0.02 --out viewer/fandisk
build/quadguide data/bumpy.off --len 0.02 --guides data/bumpy_guides.txt --out viewer/bumpy
```

| Option | Meaning | Default |
|---|---|---|
| `--len` | target quad edge length, as a fraction of the bounding-box diagonal | 0.02 |
| `--angle` | dihedral angle in degrees above which an edge counts as a sharp feature | 35 |
| `--guides` | text file with one guide per line, given as vertex ids; consecutive ids are joined by shortest edge paths | none |
| `--fieldsmooth` | solve the field on a copy of the mesh smoothed at k × target length, which removes pole pairs caused by small bumps; 0 turns it off. Above about 2 it adds poles instead | 1 |
| `--subdiv` | split every triangle into 4 this many times before starting; by default the input is split until its edges are under 2/3 of the quad size. Creases found on the input are kept | auto |
| `--smooth` | Laplacian smoothing iterations for the quads, projected back with an AABB tree | 10 |

Each run writes two files:
- `prefix.obj`: the quads.
- `prefix.json`: every stage. Open it with `viewer/index.html`, served over HTTP, for example with `python3 -m http.server` from `viewer/`.

## Files

| File | Contents |
|---|---|
| `src/mesh_field.cpp` | mesh connectivity, features, guides (with smoothed tangents), complex power cross field (Knöppel 2013 style, hard constraints), smoothed-geometry variant, pole indices including angle defect |
| `src/trace.cpp` | separatrices from poles, concave corners and dangling feature ends. Traces stop at features, at other traces (T-junctions), on parallel traces, at poles, or when they run alongside a feature |
| `src/refine.cpp` | splits triangles along the traces so the mesh stays watertight |
| `src/layout.cpp` | patches, nodes, arcs; checks that each patch is a disk with 4 corners, using sector angles at poles |
| `src/quantize.cpp` | integer edge counts: penalised least squares, greedy rounding, then cost-aware augmenting paths (Dijkstra over patch constraints) and an improvement pass; short arcs may get 0 edges |
| `src/fill.cpp` | Tutte map of each patch onto an n × m rectangle, grid lookup, shared arc sampling, smoothing |

## Results (each run takes about 0.1 s)

| Mesh | Poles | Usable patches | Quads |
|---|---|---|---|
| fandisk (creases) | 10 | 54 / 54 | 2,210 quads, 0 triangles, closed; 6 folded, 31 under 30° |
| bumpy sphere + 2 guides | 11 | 14 / 14 | 1,461 quads, 0 triangles, closed; 2 folded, 2 under 30° |

## Known gaps

- **Patches whose natural corner count is not 4** now get four corners chosen for them. The choice favours sharp angles and balanced opposite sides; when a patch has fewer than 4 nodes, its longest arc is split first. This fills the patch but adds stretched quads and irregular vertices. A trace or guide that ends inside a patch (a slit) is ignored by that patch, so the quads run across it. A parametrization back end (MIQ or QGP with QEx) avoids patches altogether.
- **Mismatched sides the repair cannot fix** (0 on fandisk, 2 on the bumpy sphere) are filled with one triangle each, so the mesh stays closed. The real fix is an exact solver for the edge counts (min-cost flow, as in Bi-MDF) instead of the greedy repair.
- **Poles sitting next to creases or guides** (one triangle away, as at the spike tips on the bumpy sphere) send separatrices along the line. Snapping those onto the line leaves 270° notches, and here they turn the band below the equator into one 13-corner patch, which folds its neighbours. The fix is to put such poles on the line itself (letting the guide turn there in field terms), or to split patches at their 270° corners with extra traces.
- **Coarse inputs.** When the input triangles are as big as the quads, every stage is too coarse: poles, traces and patch edges all snap to big triangles. The input is now subdivided first. On the bumpy sphere that changed the result from 13 folded quads to 2.
- **Fading creases** on fandisk still produce a fan of skinny quads where the crease ends.

## Licences

libigl is MPL-2.0, Eigen is MPL-2.0, and the test meshes come from libigl-tutorial-data.
