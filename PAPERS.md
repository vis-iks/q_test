# Reading list: modern quad remeshing beyond QEx (2013)

QEx (Ebke, Bommes, Campen, Kobbelt 2013) is still the standard *extraction* step. Since 2013 the progress has come in the stages before it:
- how the cross field is built, which is where guides enter,
- how the parametrization or layout is quantized to integers,
- how artist-like edge loops are obtained.

Papers marked ★ deal directly with user guides, strokes or interactive control. The last column says where a paper applies to this prototype (`src/…`).

> **Caveat.** This list was compiled from memory plus web searches. Many 2025–2026 entries, especially arXiv IDs from late 2026, come from abstracts or search listings only. Open each link and check the venue and year before citing.

## 1. Surveys (start here)

| Paper | Why |
|---|---|
| Bommes et al., *Quad-Mesh Generation and Processing: A Survey*, CGF 2013 | vocabulary and overview |
| Vaxman et al., *Directional Field Synthesis, Design, and Processing*, CGF 2016 | everything about cross fields and their constraints |
| Campen, *Partitioning Surfaces into Quadrilateral Patches: A Survey*, CGF 2017 | patch layouts, the route this prototype takes |

## 2. Cross fields (where guides go in)

| Paper | Notes | Here |
|---|---|---|
| ★ Bommes, Zimmer, Kobbelt, *Mixed-Integer Quadrangulation* (MIQ), SIGGRAPH 2009 | hard and soft alignment to feature lines and strokes; the base of most guide systems | guide constraints in `crossField` |
| Knöppel, Crane, Pinkall, Schröder, *Globally Optimal Direction Fields*, SIGGRAPH 2013 | fast, smooth, single sparse solve; guide alignment fits in as a soft term | the field solver in `mesh_field.cpp` |
| Diamanti et al., *Designing N-PolyVector Fields* (2014), *Integrable PolyVector Fields* (2015) | non-orthogonal and anisotropic fields that integrate better | |
| ★ Jakob et al., *Instant Field-Aligned Meshes*, SIGGRAPH Asia 2015 | interactive brush strokes for orientation and position; fast, open source | |
| Huang et al., *QuadriFlow*, SGP 2018 | Instant Meshes plus a flow formulation that removes bad singularities | |
| Dielen, Lim, Lyon, Kobbelt, *Learning Direction Fields for Quad Mesh Generation*, SGP 2021 | learns artist-like fields from data | |
| **NeurCross** (Dong et al., SIGGRAPH 2025, TOG 44(4)) | cross field optimized jointly with a neural SDF; follows curvature and is robust to noisy meshes | |
| **CrossGen** (SIGGRAPH Asia 2025, TOG 44(6)) | learned cross field generation; PyTorch code available | |
| ★ **CrossLift**, *Look Both Ways Before You Cross* (arXiv 2605.26062, 2026) | lifts cross fields from 2D image priors; interactive design from rough user-drawn lines, close to the guide concept | |
| *Surface Quadrilateral Meshing from Integrable Odeco Fields* (arXiv 2604.03889, 2026) | field representation that is integrable by construction | |

## 3. Parametrization and quantization (the biggest gain since QEx)

| Paper | Notes | Here |
|---|---|---|
| Bommes et al., *Integer-Grid Maps for Reliable Quad Meshing*, SIGGRAPH 2013 | companion to QEx | |
| Myles, Pietroni, Zorin, *Robust Field-Aligned Global Parametrization*, SIGGRAPH 2014 | | |
| **Campen, Bommes, Kobbelt, *Quantized Global Parametrization*, SIGGRAPH Asia 2015** | quantization on a T-mesh instead of MIQ's greedy rounding | idea behind `quantize.cpp` |
| Lyon, Campen, Kobbelt, *Quad Layouts via Constrained T-Mesh Quantization*, EG 2021 | | |
| Lyon, Campen, Kobbelt, *Simpler Quad Layouts using Relaxed Singularities*, SGP 2021 | fewer, better-placed poles | |
| **Heistermann, Warnett, Bommes, *Min-Deviation-Flow in Bi-directed Graphs for T-Mesh Quantization* (Bi-MDF), SIGGRAPH 2023** | current state of the art: a fast exact flow solver instead of integer programs. Code: [cgg-bern/quadwild-bimdf](https://github.com/cgg-bern/quadwild-bimdf) (GPL-3) | the exact version of the heuristic in `quantize.cpp`; the main upgrade to make |
| Coudert-Osmont et al., *Quad Mesh Quantization Without a T-Mesh*, CGF 2023/24 | | |
| Campen, Shen, Zhou, Zorin, *Seamless Parametrization with Arbitrary Cones for Arbitrary Genus*, TOG 2019 | parametrizations guaranteed valid | |
| Capouellez, Zorin, *Seamless Parametrization in Penner Coordinates*, SIGGRAPH 2024 | | |
| Lyon et al., *Parametrization Quantization with Free Boundaries for Trimmed Quad Meshing*, SIGGRAPH 2019 | | |
| *Direction-Guided Integer Cone Optimization via Hodge Decomposition* (arXiv 2611.39518, 2026) | singularity (cone) placement steered by directions; only the title was seen | pole placement near guides |

## 4. Extraction (the successor to QEx)

| Paper | Notes |
|---|---|
| Ebke, Bommes, Campen, Kobbelt, *QEx: Robust Quad Mesh Extraction*, SIGGRAPH Asia 2013. Code: [libQEx](https://github.com/hcebke/libQEx) | still the standard extractor |
| **Nicolas Ray, *On Quad Mesh Extraction From Messy Grid Preserving Maps*** (arXiv 2507.15404, 2025) | formalizes how real parametrizations differ from ideal ones; groundwork for a more robust extractor than QEx |

## 5. Practical retopology pipelines (closest to QuadGuide)

| Paper | Notes | Here |
|---|---|---|
| ★ **Pietroni, Nuvoli, Alderighi, Cignoni, Tarini, *Reliable Feature-Line Driven Quad-Remeshing* (QuadWild), SIGGRAPH 2021** | feature lines, then a traced patch layout, then quads per patch; open source. Combined with Bi-MDF in quadwild-bimdf, probably the strongest open baseline | the overall route of this prototype |
| ★ **Ebke, Schmidt, Campen, Kobbelt, *Interactively Controlled Quad Remeshing of High-Resolution 3D Models*, SIGGRAPH Asia 2016** | interactive guides, density and singularity control on top of MIQ/QEx; almost exactly the QuadGuide use case | |
| Ebke, Campen, Bommes, Kobbelt, *Level-of-Detail Quad Meshing*, SIGGRAPH Asia 2014 | | |
| Fang et al., *Quadrangulation through Morse-Parameterization Hybridization*, SIGGRAPH 2018 | | |
| **QRemeshify** (free Blender add-on, QuadWild + Bi-MDF) | edge flow guided by seams, sharp edges and material or face-set boundaries; symmetry. The open tool to benchmark against | |

## 6. Sketch and layout design (guides as the main input)

| Paper | Notes |
|---|---|
| ★ Takayama, Panozzo, Sorkine-Hornung, Sorkine, *Sketch-Based Generation and Editing of Quad Meshes*, SIGGRAPH 2013 | |
| ★ Campen, Kobbelt, *Dual Strip Weaving*, SIGGRAPH Asia 2014 | users design edge flow by placing strips |
| ★ Marcias et al., *Data-Driven Interactive Quadrangulation*, SIGGRAPH 2015 | |
| Takayama et al., *Pattern-Based Quadrangulation for N-Sided Patches*, SGP 2014 | fills patches with ≠ 4 corners properly (a known gap in `fill.cpp`) |
| Campen, Bommes, Kobbelt, *Dual Loops Meshing*, SIGGRAPH 2012 | |
| Learning-based conjugate direction fields from user strokes (arXiv 2511.11865, 2025), plus a related AAAI paper | aimed at architectural planar-quad meshes |

## 7. Artist-style layouts and learned or generative quads (2025–2026)

| Paper | Notes |
|---|---|
| **SQuadGen** (arXiv 2604.27329, 2026) | simple layouts with artist-friendly loops via chart distance fields |
| **QuadLoom** (arXiv 2612.09587, Dec 2026) | training-free multimodal LLM agent that retopologizes in a plan, build, check loop; introduces **RetopoBench** |
| **QuadGPT** (ICLR 2026) | autoregressive quad-dominant generation from point clouds, rewarded for edge loops; geometrically less accurate than the classic pipeline |
| Q-MAGIC (arXiv 2610.19777), QuadLink (2605.16813), Mesh-Pro (2603.00526), Strips as Tokens (2604.09132), TriFlow (2606.20131) | generative follow-ups; still low-poly and with little user control |

## How this maps onto QuadGuide

1. **Guides:** guides and feature lines become hard or soft alignment constraints on the cross field (MIQ-style constraints with a Knöppel-style energy), plus a sizing field for density. *Done in the prototype as hard constraints.*
2. **Singularities:** control them with Lyon 2021 (relaxed singularities) or the 2026 cone-optimization work, or let users place them. *Open: poles that end up next to guides are the prototype's main weakness.*
3. **Quantization:** Bi-MDF instead of rounding. *The prototype uses a heuristic version; swap in Bi-MDF.*
4. **Extraction:** QEx, or a patch-based fill as here; keep Ray 2025 in mind.
5. **Two back ends:** keep the QuadWild-style patch route for parts with creases, and add a global parametrization (MIQ or QGP) with QEx for smooth organic shapes.
6. **Evaluation:** compare against QRemeshify and Instant Meshes, and on RetopoBench if it is public.

## Links

- QuadWild: [paper (PDF)](https://vcg-legacy.isti.cnr.it/Publications/2021/PNACT21/ReliableQuad.pdf) · Bi-MDF code: [quadwild-bimdf](https://github.com/cgg-bern/quadwild-bimdf) · [Blender DevTalk thread](https://devtalk.blender.org/t/retopology-min-deviation-flow-in-bi-directed-graphs-for-t-mesh-quantization/30763)
- Interactively Controlled Quad Remeshing: [PDF](https://www.graphics.rwth-aachen.de/media/papers/esck2016_300dpi.pdf) · Level-of-Detail Quad Meshing: [PDF](https://www.graphics.rwth-aachen.de/media/papers/ecbk2014_print.pdf)
- Learning Direction Fields: [PDF](https://www.graphics.rwth-aachen.de/media/papers/337/learning_direction_fields.pdf) · Simpler Quad Layouts: [PDF](https://www.graphics.rwth-aachen.de/media/papers/336/SimplerQuadLayouts.pdf)
- Morse-Parameterization Hybridization: [PDF](https://geometry.caltech.edu/pubs/FBTDH18.pdf) · Quad-Mesh survey: [PDF](https://cims.nyu.edu/~dzorin/papers/bommes2013qmg.pdf)
- Ray 2025: [arXiv 2507.15404](https://arxiv.org/abs/2507.15404) · libQEx: [GitHub](https://github.com/hcebke/libQEx)
- NeurCross: [ACM DL](https://dl.acm.org/doi/10.1145/3731159) · [project page](https://qiujiedong.github.io/publications/NeurCross/) · CrossGen: [arXiv](https://arxiv.org/pdf/2506.07020) · [GitHub](https://github.com/QiujieDong/CrossGen/)
- CrossLift: [arXiv 2605.26062](https://arxiv.org/pdf/2605.26062) · Odeco fields: [arXiv 2604.03889](https://arxiv.org/pdf/2604.03889) · Cone optimization: [arXiv 2611.39518](https://arxiv.org/pdf/2611.39518)
- SQuadGen: [arXiv 2604.27329](https://arxiv.org/html/2604.27329) · QuadLoom: [arXiv 2612.09587](https://arxiv.org/html/2612.09587) · QuadGPT: [arXiv 2509.21420](https://arxiv.org/pdf/2509.21420)
- Q-MAGIC: [2610.19777](https://arxiv.org/pdf/2610.19777) · QuadLink: [2605.16813](https://arxiv.org/pdf/2605.16813) · Mesh-Pro: [2603.00526](https://arxiv.org/pdf/2603.00526) · Strips as Tokens: [2604.09132](https://arxiv.org/html/2604.09132v1) · TriFlow: [2606.20131](https://arxiv.org/pdf/2606.20131)
- Conjugate fields from strokes: [arXiv 2511.11865](https://arxiv.org/pdf/2511.11865v1) · [AAAI paper](https://ojs.aaai.org/index.php/AAAI/article/view/39786/43747)
- QRemeshify: [80.lv article](https://80.lv/articles/this-free-blender-tool-converts-tris-to-quads) · [Superhive](https://superhivemarket.com/products/qremeshify)
- Instant Meshes: [SIGGRAPH history entry](https://history.siggraph.org/?p=210382)
