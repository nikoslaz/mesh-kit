# MeshKit

[![CI](https://github.com/nikoslaz/mesh-kit/actions/workflows/ci.yml/badge.svg)](https://github.com/nikoslaz/mesh-kit/actions/workflows/ci.yml)
![C++20](https://img.shields.io/badge/C%2B%2B-20-blue)
![OpenMP](https://img.shields.io/badge/parallel-OpenMP-orange)
![Qt 6](https://img.shields.io/badge/GUI-Qt%206-41cd52)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

A C++20 mesh generation toolkit for **2D triangle** and **3D tetrahedral** meshes: robust Delaunay
triangulation, quality meshing with **Ruppert's algorithm**, **3D Delaunay refinement**, **sliver removal**,
**volume meshing of closed STL surfaces**, quality metrics, smoothing, and Gmsh / VTK / Nastran I/O.
The hot loops run in parallel with **OpenMP**, and every parallel result is tested against a serial reference.
A small **Qt 6 desktop app** drives the STL-to-tets pipeline from a window.

| Boundary only: min angle 4.4°, 40 triangles | After Ruppert refinement: min angle 24.8°, 196 triangles |
|---|---|
| ![coarse plate mesh](docs/images/plate_coarse_screenshot.png) | ![refined plate mesh](docs/images/plate_screenshot.png) |

*A 10×10 plate with a circular hole, meshed from its boundary alone (`meshkit_cli plate 1.2 32`).
Coloured by each triangle's smallest angle, same colour scale in both, viewed in ParaView.*

## Highlights

- **Robust geometry:** Shewchuk's exact predicates in 2D and 3D. On nearly collinear points a plain
  floating-point orientation test got the sign wrong in 21% of cases; the exact one in none.
- **Quality meshing:** Ruppert refinement in 2D and Delaunay refinement in 3D, with a guaranteed
  radius-edge ratio, plus sliver removal with 2-3 / 3-2 flips.
- **STL to tetrahedra:** reads a closed surface and fills it with tets, using a winding-number inside test.
- **Performance:** OpenMP gives **3.0× to 5.4× on 10 threads** on meshes of 1.35M tets / 2M triangles,
  3D smoothing is parallelised with **graph colouring**, and profiling-driven data-structure changes made
  boundary detection **5.4× faster** on a single thread.
- **Desktop GUI (Qt 6):** pick an STL, mesh it on a background thread (`QtConcurrent`) so the window
  stays responsive, and see point, tet and bad-tet counts when it finishes.
- **Tested:** 12 test suites in CI on Linux and macOS, covering geometry, Delaunay 2D/3D, refinement,
  sliver removal, topology, I/O, STL and parallel consistency.

## Contents

- [Quick start](#quick-start)
- [2D: Delaunay, quality meshing and smoothing](#2d-delaunay-quality-meshing-and-smoothing)
- [3D: Delaunay, refinement and sliver removal](#3d-delaunay-refinement-and-sliver-removal)
- [STL surface to tetrahedra](#stl-surface-to-tetrahedra)
- [Desktop GUI (Qt)](#desktop-gui-qt)
- [Parallelism (OpenMP)](#parallelism-openmp)
- [Mesh I/O and batch processing](#mesh-io-and-batch-processing)
- [Design notes](#design-notes)
- [Testing](#testing)
- [Project layout](#project-layout)
- [Limitations and roadmap](#limitations-and-roadmap)
- [Credits](#credits) · [License](#license)

## Quick start

Requires CMake ≥ 3.16 and a C++20 compiler. OpenMP is optional and on by default
(`-DMESHKIT_USE_OPENMP=OFF` builds serially). On macOS, install it with `brew install libomp` and add
`-DOpenMP_ROOT=$(brew --prefix libomp)`.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure   # or: ./test.sh
```

```bash
./build/meshkit_cli plate [ratio] [n]   # 2D quality mesh of a plate with an n-sided hole
./build/meshkit_cli demo                # 60 random points, before/after smoothing
./build/meshkit_cli tets [thr] [n]      # 3D: random points, then sliver removal
./build/meshkit_cli refine [ratio] [n]  # 3D: random points, then Delaunay refinement
./build/meshkit_cli tests/convert.cfg   # convert a mesh according to a config file
./build/meshkit_stl in.stl out.vtk [h]  # fill a closed STL surface with tets (grid spacing h)
```

All commands write VTK files to `output/` (open them in ParaView) and print a quality report.

The Qt GUI is optional and off by default, so the core library and CI do not need Qt
(macOS: `brew install qt`):

```bash
cmake -S . -B build-gui -DMESHKIT_BUILD_GUI=ON \
  -DCMAKE_PREFIX_PATH="$(brew --prefix qt);$(brew --prefix libomp)"
cmake --build build-gui --target meshkit_gui
./build-gui/meshkit_gui                 # run from the repo root: it writes to output/
```

From C++:

```cpp
#include "domain.hpp"
#include "refine.hpp"

Domain d = makePlateWithHole(32);   // or fill points / segments / holes yourself
Mesh mesh = meshDomain(d, 1.2);     // no triangle with radius-edge ratio above 1.2
```

## 2D: Delaunay, quality meshing and smoothing

### Delaunay triangulation

Incremental Bowyer-Watson. Each triangle stores its three neighbours, a new point is located by walking
across neighbours, and the cavity is replaced in place. The orientation and in-circle tests use Shewchuk's
adaptive-precision predicates. The result is checked against an independent convex hull on grids and random
point sets (`tests/test_geometry.cpp`).

![Delaunay triangulation of 60 random points](docs/images/delaunay_random60.png)

### Quality meshing (Ruppert's algorithm)

`meshDomain(domain, maxRatio)` turns a boundary into a mesh in which no triangle has a circumradius /
shortest-edge ratio above `maxRatio` (√2 corresponds to a minimum angle of about 20.7°). A `Domain` is a
list of points, segments (the walls) and one marker point inside each hole.

1. Triangulate the boundary points inside a large super-triangle that stays until the end, so point
   indices remain stable.
2. **Segment splitting:** a segment is *encroached* if a vertex lies inside its diametral circle. Encroached
   segments are split at their midpoint until every wall is a union of mesh edges, so no constrained
   Delaunay algorithm is needed.
3. **Interior detection:** a flood fill over neighbours starts outside and from each hole marker, blocked by
   segments. Triangles it does not reach are inside.
4. **Refinement:** while an interior triangle exceeds the limit, insert its circumcentre, or split the
   segment it would encroach. Only new triangles can be bad, so they go on a work list and nothing is
   rescanned.
5. Keep the interior triangles and renumber the points.

| hole sides | max ratio | triangles before → after | min angle before → after |
|---|---|---|---|
| 16 | √2 | 24 → 70 | 8.3° → 24.0° |
| 16 | 1.0 | 24 → 95 | 8.3° → 31.0° |
| 32 | 1.2 | 40 → 196 | 4.4° → 24.8° |

Ruppert's termination proof needs a ratio of at least √2 and walls that do not meet at small angles. With
smaller ratios it usually still finishes, as above, but refinement stops after at most 10,000 steps.
The tests check that the mesh area equals the exact area of the shape, that every wall is a mesh edge,
that no triangle exceeds the limit, and Euler's formula (V − E + F = 0 for a plate with one hole).

### Laplacian smoothing

Interior vertices move to the average of their neighbours; boundary vertices stay fixed.

| Before smoothing (min angle 0.28°) | After 10 iterations (min angle 12.3°) |
|---|---|
| ![before](docs/images/smoothing_before.png) | ![after](docs/images/smoothing_after.png) |

*60 random points triangulated with Bowyer-Watson, coloured by smallest angle (blue = poor, red = good).*

## 3D: Delaunay, refinement and sliver removal

### Delaunay tetrahedralization

Bowyer-Watson with face neighbours and Shewchuk's exact `orient3d` / `insphere`. Points are inserted along a
3D snake ordering, the walk starts at the last tet, and exact duplicates are ignored. A vertex at infinity
with ghost tets over the hull faces keeps the hull handling uniform. Tested on random points and on the
cospherical cube corners: all tets positive, neighbours symmetric, empty circumspheres (brute force), and
total volume equal to the convex hull. **100,000 random points give 672,000 tets in about 2 s.**

![Cross-section of a 3D Delaunay tetrahedralization, coloured by tet quality](docs/images/delaunay_3d_quality.png)

*The cube corners plus 300 random points (1,878 tets), cut through the middle and coloured by radius ratio
`3r/R` (1 = regular, red; 0 = flat, dark blue). Plain Delaunay leaves flat tets on the hull, which is what
refinement and sliver removal are for.*

### Delaunay refinement

Shewchuk's 3D refinement: a tet with radius-edge ratio above the limit (default 2) is split at its
circumcentre. If that point would encroach the boundary, the boundary is split instead (a box edge at its
midpoint, a hull triangle at its circumcentre), and encroached boundary elements are always split first.

| Plain Delaunay (6,556 tets) | After refinement (19,630 tets) |
|---|---|
| ![before refinement](docs/images/refine_before.png) | ![after refinement](docs/images/refine_after.png) |

*`meshkit_cli tets 0.1 1000` vs `meshkit_cli refine 2 1000`: same points, plane, camera and colour range.
After refinement every tet has radius-edge ratio ≤ 2 and the mesh is still Delaunay.*

Quality report for `meshkit_cli refine 2 2000`:

| | Plain Delaunay | After refinement |
|---|---|---|
| points | 2,008 | 8,153 |
| radius ratio, mean / worst | 0.48 / 7.7e-10 | 0.61 / 0.0091 |
| dihedral angle, min / max | 0.0009° / 179.998° | 0.45° / 179.26° |
| tets with radius ratio < 0.1 | 1,312 | 184 |

*Measured on macOS. On Linux the refined counts differ slightly (8,168 points, 191 slivers), because the
floating-point results of the insertions differ between platforms.*

Refinement bounds the radius-edge ratio, which removes every badly shaped tet except slivers (four nearly
coplanar points on a sphere). Their radius-edge ratio is fine, so they need the next step.

### Sliver removal

3-2 and 2-3 flips, each accepted only if the worst tet around it improves, alternated with guarded Laplacian
smoothing. Hull edges and faces are never changed, and neighbours are updated locally after each flip.

| Before (1,312 slivers) | After flips + smoothing (881 slivers) |
|---|---|
| ![slivers before](docs/images/tets_before.png) | ![slivers after](docs/images/tets_after.png) |

*`meshkit_cli tets 0.1 2000`, showing only tets with radius ratio below 0.1. Inside the cube, flips and
smoothing replace thin slivers with fewer, larger tets. The flat tets on the cube faces stay, because flips
never change the hull.* On 10,000 points, slivers fall from 4,181 to 2,494 in 3.6 s.

## STL surface to tetrahedra

| Input: closed STL surface (348 triangles) | Output: 4,959 tets, coloured by radius ratio |
|---|---|
| ![input STL surface](docs/images/bulbasaur_before.png) | ![volume mesh coloured by quality](docs/images/bulbasaur_after.png) |

*`meshkit_stl tests/data/bulbasaur.STL output/bulbasaur.vtk 3`: the tets fill 97% of the enclosed volume.
The flat tets (147 below radius ratio 0.1) sit against the large surface triangles; the inside is more regular.*

The pipeline (`stl.hpp`, `volume.hpp`):

1. **Read** ASCII or binary STL. The format is chosen from the file size (`84 + 50·n` bytes means binary), so a
   binary file whose header starts with `solid` is still read correctly.
2. **Weld** the triangle soup so identical corners share one index.
3. **Check** that the surface is watertight: every edge belongs to exactly two triangles.
4. **Inside test** with the generalised winding number (solid angle per triangle, summed and divided by 4π:
   1 inside, 0 outside). No special cases, unlike ray casting.
5. **Fill and carve:** surface points plus inside grid points go to `delaunay3d`, and tets whose centre is
   outside are removed.

The inside tests run with OpenMP and give an identical mesh for any thread count. They get about 3× faster
on 4 cores, after which the serial `delaunay3d` dominates (`meshkit_volume_bench`, 4-core Linux VM, `-O2`):

| spacing | tets | 1 thread | 2 threads | 4 threads | `delaunay3d` alone |
|---|---|---|---|---|---|
| 1.0 | 129,269 | 1.58 s | 1.27 s | 1.09 s | 0.77 s |
| 0.7 | 379,620 | 7.19 s | 6.44 s | 6.55 s | 4.58 s |

The mesh does not conform to the surface yet: only 121 of the 348 input triangles appear exactly as tet
faces, and carving can leave tets that poke slightly through narrow concave regions (see the roadmap).

## Desktop GUI (Qt)

`meshkit_gui` (`apps/gui.cpp`) is a Qt 6 Widgets front-end for the STL pipeline above:

1. **Select file** opens a file dialog filtered to `.stl`. Cancelling keeps the previous selection.
2. **Mesh** reads and welds the surface, refuses it with a message if it is not watertight, then runs
   `meshVolume` (spacing 1.0), computes tet quality and writes `output/gui_mesh.vtk` for ParaView.
   The label then shows the number of points, tets and bad tets (radius ratio below 0.1).
3. **Reset** clears the selection.

Meshing runs off the UI thread so the event loop keeps repainting and handling input:

- `QtConcurrent::run` starts the mesher on a worker thread with its own copy of the surface, so the
  two threads share no data.
- The worker never touches widgets. It returns a small `MeshResult`, and a `QFutureWatcher` emits
  `finished` on the UI thread, where the label is updated and the Mesh button is re-enabled.
- The Mesh button is disabled during a run, so a second run cannot start on top of the first.

## Parallelism (OpenMP)

Quality metrics, sliver detection, 2D smoothing and vertex-neighbour construction use `parallel for`. Each
loop is race-free by construction: every iteration writes only its own output slot, and `findSlivers` uses a
flag array plus a serial compaction so the output order does not change.

10-core Apple Silicon Mac, Release build, 1.35M tets (3D) and 2M triangles (2D), best of 3–5 runs, seconds:

| Function | 1 thread | 2 | 4 | 8 | 10 | Speedup |
|---|---|---|---|---|---|---|
| `minAngles` (2D) | 0.1096 | 0.0555 | 0.0293 | 0.0201 | 0.0204 | 5.4× |
| `tetQualities` | 0.0108 | 0.0059 | 0.0032 | 0.0026 | 0.0026 | 4.1× |
| `findSlivers` | 0.0172 | 0.0097 | 0.0058 | 0.0051 | 0.0049 | 3.5× |
| `vertexNeighbours` | 0.5461 | 0.3275 | 0.2179 | 0.1905 | 0.1839 | 3.0× |
| `laplacianSmooth` (2D), one pass | 0.0138 | 0.0124 | 0.0067 | 0.0069 | 0.0071 | 1.9× |
| `laplacianSmooth3d`, 5 sweeps (graph colouring) | 1.8097 | 1.0495 | 0.6916 | 0.5966 | 0.5772 | 3.1× |

Scaling flattens after 4 threads: these loops are short and limited by memory bandwidth.

**Profile first, then parallelise.** Before adding threads, the serial setup of `laplacianSmooth` was the
bottleneck, so the data structures were changed first (2M triangles, 1 thread):

| | before | after | change |
|---|---|---|---|
| `boundaryVertices` | 1.39 s | 0.26 s | `std::map` of edges → sorted packed 64-bit edge keys: 5.4× |
| `buildNeighbours` | 0.87 s | 0.45 s | `vector<set<int>>` → `vector<vector<int>>` + sort/unique: 1.9× (2.5× on 10 threads) |
| one smoothing pass | 0.081 s | 0.014 s | contiguous neighbour lists instead of tree nodes: 5.9× |
| `laplacianSmooth`, 1 iteration | 2.34 s | 0.74 s | 3.2× (0.61 s on 10 threads) |

**Graph colouring for 3D smoothing.** `laplacianSmooth3d` moves vertices in place (Gauss-Seidel), so two
neighbouring vertices must not move at the same time. Vertices are coloured greedily so no two neighbours
share a colour (about 15–25 colours), and each colour is processed with a `parallel for`. Vertices of one
colour never share a tet, so the result is the same for any thread count (`tests/test_parallel.cpp`:
identical points on 1 and 4 threads, no inverted tet, the worst tet never gets worse). The trade-off: the
colour order costs cache locality, so one thread is slower than the old index-order sweep (1.62 s vs 1.18 s
on a 100k-point mesh).

**Deliberately not parallel:** Delaunay insertion and sliver flips (they modify shared neighbourhoods), and
the fill loops of `buildNeighbours` and `boundaryVertices` (they write to shared structures).

To reproduce:

```bash
./build/meshkit_omp_bench 200000 1000000   # 3D points, 2D points; 1, 2, 4 ... all cores
./build/meshkit_smooth_split 1000000       # setup cost vs one smoothing pass
./build/meshkit_volume_bench               # STL volume meshing
```

More measurements are in [`docs/benchmarks.md`](docs/benchmarks.md).

## Mesh I/O and batch processing

Readers and writers sit behind abstract `MeshReader` / `MeshWriter` interfaces, created by factories:

- Gmsh MSH 2.2 ASCII reader (triangles; node ids with gaps are mapped to 0-based indices)
- VTK legacy writer, optionally with per-cell data for ParaView
- Nastran bulk data writer (`GRID` / `CTRIA3`, free format)

```cpp
#include "mesh_io.hpp"
#include "smoothing.hpp"

Mesh mesh = makeReader("gmsh")->read("part.msh");
laplacianSmooth(mesh, 10);
makeWriter("nastran")->write(mesh, "part.bdf");
```

The CLI can be driven by a config file:

```ini
reader  = gmsh
writer  = nastran                     # or vtk
input   = tests/data/square.msh
output  = output/square.bdf
smooth  = 0                           # optional: Laplacian iterations
quality = output/square_quality.csv   # optional: per-triangle min angle before/after
```

A Python script (standard library only) converts a folder of meshes and reports quality:

```bash
python3 scripts/make_samples.py     # jittered grid meshes in tests/data/
python3 scripts/batch_quality.py    # converts all .msh files with 10 smoothing iterations
```

```
mesh                    points    tris  min before  min after  mean before  mean after
grid_10_jitter.msh         121     200       15.02      44.64        37.78       44.93
grid_25_jitter.msh         676    1250        0.34      44.22        35.81       44.83
grid_50_jitter.msh        2601    5000        0.22      43.91        35.66       44.81
```

## Design notes

- **Storage:** face-vertex style, a vector of points and a vector of elements holding point indices.
- **Neighbours:** every triangle stores three neighbours (`n0` is across from vertex 0; -1 means none), every
  tet four (sharing a face). Triangles are counter-clockwise; a tet is positive when
  `orient3d(v0,v1,v2,v3) > 0`.
- **3D insertion:** the cavity of tets whose circumsphere contains the point is replaced by one tet per
  boundary face. There can be fewer new tets than old ones, so spare slots are removed.
- **Ghost tets:** a vertex at infinity (point 0) and ghost tets over the hull faces. `buildGhostMesh` keeps
  them, `refine3d` works on that mesh, and `stripGhosts` removes them at the end.
- **Stable indices:** 2D refinement keeps the super-triangle until the end and extracts the interior once.
- **Extensible I/O:** a new format is one `MeshReader` / `MeshWriter` subclass plus one line in its factory;
  the CLI and the batch script pick it up through the config file.

## Testing

`ctest` runs 12 test suites, on Linux and macOS in CI:

- **Geometry:** exact predicates against degenerate and nearly collinear inputs
- **Delaunay 2D/3D:** empty circumcircles / circumspheres (brute force), positive orientation, symmetric
  neighbours, area / volume equal to the convex hull
- **Quality meshing:** exact area, every wall kept as edges, no element above the limit, Euler's formula
- **Sliver removal and refinement:** no inverted tets, the worst tet never gets worse, the bound is respected
- **I/O and STL:** round trips, gaps in node ids, ASCII and binary STL, watertightness
- **Parallel:** every OpenMP routine compared with a serial reference across thread counts

## Project layout

```
include/            public headers (mesh, geometry, delaunay, delaunay3d, domain, refine, refine3d,
                    topology, quality, smoothing, mesh_io, vtk_writer, predicate, stl, volume)
src/                library implementation (libmeshkit); predicate.c is Shewchuk's code
apps/               meshkit_cli, meshkit_stl, meshkit_gui (Qt) and the benchmarks
tests/              unit tests, sample config and meshes in tests/data/
scripts/            Python sample generator and batch quality report
docs/               benchmarks and the screenshots used here
output/             generated files (VTK, Nastran, CSV); not committed
```

## Limitations and roadmap

- **STL meshing:** boundary recovery so every input triangle is kept, point-to-triangle distances when
  placing grid points, and sliver removal on the result
- **3D refinement:** re-check only what each insertion changed (it is about quadratic now)
- **Sliver removal:** restore the Delaunay property afterwards, handle slivers next to the hull, and insert
  points for slivers that flips cannot fix
- **2D:** a maximum triangle area for size grading, and reading a domain from a file
- **Formats:** a Gmsh writer, a Nastran reader, quad elements
- **GUI:** a spacing input, a progress bar and cancel button, and an embedded 3D view of the result

## Credits

`src/predicate.c` is Jonathan Richard Shewchuk's robust predicates code (public domain), from
<https://www.cs.cmu.edu/~quake/robust.html>. It is compiled as C and left unmodified.

`tests/data/bulbasaur.STL` is [Low-Poly Bulbasaur](https://www.thingiverse.com/thing:327753) by
[flowalistik](https://www.thingiverse.com/flowalistik/designs), licensed under
[CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). It is included unmodified, used only as
test input and for the screenshots, and is not covered by this project's MIT license.
Bulbasaur and Pokémon are trademarks of Nintendo, Creatures Inc. and GAME FREAK inc.;
this project is not affiliated with or endorsed by them.

## License

MIT, see [`LICENSE`](LICENSE), except for `src/predicate.c` (public domain) and `tests/data/bulbasaur.STL`
(CC BY-NC-SA 4.0); see [Credits](#credits).
