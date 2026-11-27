# meshkit

[![CI](https://github.com/nikoslaz/mesh-kit/actions/workflows/ci.yml/badge.svg)](https://github.com/nikoslaz/mesh-kit/actions/workflows/ci.yml)

A small C++20 toolkit for 2D triangle meshes and 3D tetrahedral meshes: Delaunay
triangulation in 2D and 3D, **quality mesh generation from a boundary (Ruppert's algorithm)**
in 2D, mesh quality metrics, Laplacian
smoothing, and pluggable mesh readers/writers (Gmsh in, VTK and Nastran out) selected from
a config file. A Python script runs it in batch and reports mesh quality.

| Boundary only (min angle 4.4°, 40 triangles) | After Ruppert refinement (min angle 24.6°, 172 triangles) |
|---|---|
| ![coarse plate mesh](docs/images/plate_coarse_screenshot.png) | ![refined plate mesh](docs/images/plate_screenshot.png) |

*A 10×10 plate with a circular hole, meshed from its boundary alone
(`meshkit_cli plate 1.2 32`). Coloured by each triangle's smallest angle, same colour scale
in both pictures, viewed in ParaView.*

**Performance highlights** (10-core Apple Silicon, Release build; details in
[Parallelism (OpenMP)](#parallelism-openmp)):

- OpenMP over quality metrics, sliver detection and neighbour construction:
  **3.0x to 5.4x** on 10 threads, on meshes of 1.35M tets / 2M triangles
- 3D Laplacian smoothing parallelised with **graph colouring**: 3.1x, same result for any thread count
- Profiling first: replacing `std::map`/`std::set` with sorted flat arrays made boundary detection
  **5.4x faster** and a full 2D smoothing call **3.2x faster**, on a single thread
- Every parallel loop is tested against a serial reference and across thread counts (CI on Linux and macOS)

## Smoothing and Delaunay

| Before smoothing (min angle 0.28°) | After 10 Laplacian iterations (min angle 12.3°) |
|---|---|
| ![before](docs/images/smoothing_before.png) | ![after](docs/images/smoothing_after.png) |

*60 random points triangulated with Bowyer-Watson, coloured by each triangle's
smallest angle (blue = poor, red = good), viewed in ParaView.*

![Delaunay triangulation of 60 random points](docs/images/delaunay_random60.png)

*Delaunay triangulation of the same 60 points (wireframe).*

## 3D Delaunay tetrahedralization

![Cross-section of a 3D Delaunay tetrahedralization, coloured by tet quality](docs/images/delaunay_3d_quality.png)

*`delaunay3d` on the 8 corners of a unit cube plus 300 random points (1,878 tetrahedra): a
cut through the middle, written with `writeVTK` (cell type 10, with per-tet cell data) and viewed
in ParaView. Coloured by MeshKit's own radius ratio `3r/R` (`tetQualities`): 1 is a regular tet
(red), 0 is flat (dark blue). Mean 0.45; 277 tets (15%) are below 0.1. The worst are the flat
tets on the outer skin of the convex hull. Plain Delaunay does not remove these slivers, which is
what a quality 3D mesher has to add.*

### Sliver removal

| Before (1,312 slivers) | After flips + smoothing (881 slivers) |
|---|---|
| ![slivers before](docs/images/tets_before.png) | ![slivers after](docs/images/tets_after.png) |

*`meshkit_cli tets 0.1 2000`: the cube corners plus 2,000 random points, showing only the tets
with radius ratio below 0.1, cut open with a crinkle clip (same camera and colour range in both).
Inside the cube, flips and smoothing replace many thin slivers with fewer, larger tets. The dark
skin on the cube faces is the same in both: those flat tets lie against the hull, which the flips
never change.*

### Delaunay refinement

| Plain Delaunay (6,556 tets) | After refinement (19,630 tets) |
|---|---|
| ![before refinement](docs/images/refine_before.png) | ![after refinement](docs/images/refine_after.png) |

*`meshkit_cli tets 0.1 1000` and `meshkit_cli refine 2 1000`: the cube corners plus the same 1,000
random points, cut through the middle with a crinkle clip (same plane, camera and colour range 0-1
in both). Plain Delaunay leaves flat tets (dark blue) all over the outer skin of the cube.
Refinement splits the hull triangles and inserts circumcentres until every tet has radius-edge
ratio at most 2: the skin is no longer dark, and 4,441 points and 19,630 tets come out.*

Both commands print a quality report (`tetMeshQuality`): total volume, smallest and largest dihedral angle,
mean and worst radius ratio, and a histogram of the radius ratio in bins of 0.1. For
`meshkit_cli refine 2 2000`:

| | Plain Delaunay | After refinement |
|---|---|---|
| points | 2,008 | 8,153 |
| volume | 1 | 1 |
| radius ratio, mean / worst | 0.48 / 7.7e-10 | 0.61 / 0.0091 |
| dihedral angle, min / max | 0.0009° / 179.998° | 0.45° / 179.26° |
| tets with radius ratio < 0.1 | 1,312 | 184 |

Refinement bounds the radius-edge ratio, which removes the badly shaped tets except slivers (four nearly
coplanar vertices on a sphere): their radius-edge ratio is fine, so the extreme dihedral angles remain.
Sliver removal (`meshkit_cli tets`) is the step that targets them.

## STL surface to tetrahedra

| Input: closed STL surface (348 triangles) | Output: 4,959 tets, coloured by radius ratio |
|---|---|
| ![input STL surface](docs/images/bulbasaur_before.png) | ![volume mesh coloured by quality](docs/images/bulbasaur_after.png) |

*`meshkit_stl tests/data/bulbasaur.STL output/bulbasaur.vtk 3`: a low-poly binary STL filled with
tets at grid spacing 3. The tets fill 97% of the enclosed volume. Most of the outer skin is dark blue:
grid points meet the large surface triangles there, and the flat tets (147 below radius ratio 0.1)
sit against the surface. The inside, where the grid points are, is more regular.*

The pipeline (`stl.hpp`, `volume.hpp`):

1. **Read** ASCII or binary STL (`readSTL` picks the format from the file size, `84 + 50·n` bytes
   means binary, so a binary file whose header starts with `solid` is still read correctly).
2. **Weld** the triangle soup: identical corners get one index (`std::map` from coordinates to index).
3. **Check** the surface is watertight: every edge belongs to exactly two triangles.
4. **Inside test** with the generalised winding number (Van Oosterom-Strackee solid angle per
   triangle, summed and divided by 4π: 1 inside, 0 outside). No special cases, unlike ray casting.
5. **Fill and carve**: surface points plus the grid points that are inside and not too close to a
   surface point go to `delaunay3d`, which fills the convex hull; tets whose centre is outside are removed.

The inside tests in steps 4 and 5 run with OpenMP (a flag array per candidate, then a serial
compaction, so the mesh is identical for any thread count). They get about 3x faster on 4 cores; the
serial `delaunay3d` is then most of the time (`meshkit_volume_bench`):

| spacing | tets | 1 thread | 2 threads | 4 threads | `delaunay3d` alone |
|---|---|---|---|---|---|
| 1.0 | 129,269 | 1.58 s | 1.27 s | 1.09 s | 0.77 s |
| 0.7 | 379,620 | 7.19 s | 6.44 s | 6.55 s | 4.58 s |

*Measured on a 4-core Linux VM, `-O2`.*

The mesh does not conform to the input surface: Delaunay is free to cut across it, so only 121 of
the 348 input triangles appear exactly as tet faces, and carving can leave tets that poke slightly
through the skin in narrow concave regions. Recovering the surface triangles (boundary recovery)
is the next step.

## Features

- **Delaunay triangulation** (Bowyer-Watson) using robust adaptive-precision orientation and
  in-circumcircle predicates (Shewchuk), tested against an independent convex hull on grids
  and random point sets. On a set of nearly collinear points, a plain floating-point
  orientation test gave a vertex-order-dependent sign in 13,968 of 65,536 cases (21%); the
  robust predicates gave 0 (see `tests/test_geometry.cpp`).
- **3D Delaunay tetrahedralization** (Bowyer-Watson with face neighbours) using Shewchuk's exact
  `orient3d` / `insphere`. Points are inserted along a 3D snake ordering, the walk starts at the
  last tet, and exact duplicates are ignored. Checked on random points and on the cospherical
  cube corners: all tets positive, neighbours symmetric, empty circumspheres (brute force),
  and total volume equal to the convex hull (see `tests/test_delaunay3d.cpp`). Tet quality is
  measured with the radius ratio `3r/R` and can be written to VTK as cell data. 100,000 random
  points give 672,000 tets in about 2 s (`docs/benchmarks.md`).
- **3D Delaunay refinement** (Shewchuk): the convex hull of the input (a box) is refined until
  every tet has radius-edge ratio `R / shortest edge` at most a given limit (default 2). A bad tet
  is split at its circumcentre; if that point would encroach the boundary, the boundary is split
  instead (a box edge at its midpoint, a hull triangle at its circumcentre), and boundary elements
  encroached by existing vertices are always split first. On 1,000 random points plus the cube
  corners: 4,441 points and 19,630 tets in 0.4 s, every tet within the limit, the mesh still
  Delaunay, and slivers below 0.1 down from 803 to 132 (see `docs/benchmarks.md`).
- **STL to tetrahedra**: ASCII and binary STL reader, vertex welding, watertightness check,
  inside test with the generalised winding number, and volume meshing by Delaunay fill and carve
  (inside tests parallelised with OpenMP). See *STL surface to tetrahedra* above.
- **Quality mesh generation** (Ruppert's algorithm): give it a boundary (points, segments,
  holes) and a limit on the radius-edge ratio, and it returns a mesh whose triangles all
  respect the limit, with every boundary segment kept as mesh edges (see below).
- **Quality metrics**: per-triangle minimum angle and radius-edge ratio; per-tet radius ratio
  and radius-edge ratio.
- **Sliver removal** (3D): 3-2 and 2-3 flips, each accepted only if the worst tet around it gets
  better, alternated with guarded Laplacian smoothing. Edges and faces on the hull are never
  changed, and neighbours are updated locally after each flip. On 10,000 random points plus the
  cube corners, slivers below 0.1 fall from 4,181 to 2,494 in 3.6 s (the ones away from the hull
  roughly halve), while the mesh stops being Delaunay (see `docs/benchmarks.md`).
- **Laplacian smoothing**: interior vertices move to the average of their neighbours;
  boundary vertices stay fixed.
- **Mesh I/O** behind abstract `MeshReader` / `MeshWriter` interfaces, created by
  factory functions (`makeReader("gmsh")`, `makeWriter("vtk" | "nastran")`):
  - Gmsh MSH 2.2 ASCII reader (triangles; arbitrary node ids)
  - VTK legacy writer (optionally with per-cell data, for ParaView)
  - Nastran bulk data writer (`GRID` / `CTRIA3`, free format)
- **Config-driven CLI**: a `key = value` file chooses reader, writer, files and smoothing.
- **Python batch script** that converts a folder of meshes and prints quality histograms.

## Quality meshing (Ruppert's algorithm)

`meshDomain(domain, maxRatio)` turns a boundary description into a mesh. A `Domain` is a
list of points, a list of segments (the walls, as pairs of point indices) and one marker
point inside each hole. The result has no triangle whose circumradius divided by its
shortest edge exceeds `maxRatio`. A radius-edge ratio of √2 corresponds to a minimum angle
of about 20.7°. Ruppert's termination proof needs a ratio of at least √2 and walls that do
not meet at very small angles (the 90° corners of the plate are fine); with smaller ratios
the program still often finishes, as in the table below, but without that guarantee, so
refinement stops after at most 10,000 steps.

How it works:

1. Triangulate the boundary points with incremental Bowyer-Watson, inside a large
   super-triangle that stays in the mesh until the end.
2. **Segment splitting**: a segment is *encroached* if another vertex lies inside the circle
   that has it as diameter. Encroached segments are split at their midpoint until none is
   left, so every wall ends up as a union of mesh edges, with no constrained Delaunay
   algorithm needed.
3. **Interior detection**: a flood fill over triangle neighbours starts from the
   super-triangle corners (outside) and from each hole marker, and is blocked by segments.
   Triangles it does not reach are inside the shape.
4. **Refinement**: while some interior triangle has a radius-edge ratio above the limit,
   insert its circumcenter. If that point would encroach a segment, split the segment
   instead. Nothing is rescanned: only new triangles can be bad, so they go on a work list;
   a new triangle takes the inside/outside flag of the triangle it replaced; and a segment
   is checked for encroachment only against the two vertices opposite it.
5. Keep only the interior triangles and renumber the points.

Orientation and in-circle tests use Shewchuk's exact predicates, so nearly degenerate
inputs do not break the triangulation.

```bash
./build/meshkit_cli plate              # 10x10 plate, 16-sided hole, ratio sqrt(2)
./build/meshkit_cli plate 1.0          # stricter limit: finer mesh
./build/meshkit_cli plate 1.2 32       # ratio 1.2, 32-sided hole (the pictures above)
```

It writes `output/plate_coarse.vtk` (boundary fixed, no quality refinement) and
`output/plate.vtk` (refined), both with the minimum angle of each triangle as cell data.

| hole sides | max ratio | triangles before → after | min angle before → after |
|---|---|---|---|
| 16 | √2 | 24 → 70 | 8.3° → 24.0° |
| 16 | 1.0 | 24 → 95 | 8.3° → 31.0° |
| 32 | 1.2 | 40 → 196 | 4.4° → 24.8° |

From C++:

```cpp
#include "domain.hpp"
#include "refine.hpp"

Domain d = makePlateWithHole(32);        // or fill points / segments / holes yourself
Mesh mesh = meshDomain(d, 1.2);
```

The tests check, among other things, that the area of the result equals the exact area of
the shape, that every wall is a mesh edge, that no triangle exceeds the limit, and that the
topology is consistent (Euler's formula V − E + F = 0 for a plate with one hole).

## Build and test

Requires CMake ≥ 3.16 and a C++20 compiler. OpenMP is optional but on by default: without it the
library builds serially (and the OpenMP benchmarks are skipped); `-DMESHKIT_USE_OPENMP=OFF` turns it off.
On macOS, install it with `brew install libomp` and configure with `-DOpenMP_ROOT=$(brew --prefix libomp)`.

```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure   # or: ./test.sh
```

## Parallelism (OpenMP)

Per-element quality metrics, sliver detection, 2D Laplacian smoothing and the vertex-neighbour
construction are parallelised with OpenMP (`parallel for`). Each one is race-free by construction:
every iteration writes only its own output slot (results are collected into a pre-sized vector, and
`findSlivers` uses a flag array followed by a serial compaction so the output order is unchanged).
The number of threads follows `OMP_NUM_THREADS`.

Measured on a 10-core Apple Silicon Mac, Release build, 1.35M tets (3D) and 2M triangles (2D),
best of 3-5 runs, in seconds:

| Function | 1 thread | 2 | 4 | 8 | 10 | Speedup (10 vs 1) |
|---|---|---|---|---|---|---|
| `minAngles` (2D) | 0.1096 | 0.0555 | 0.0293 | 0.0201 | 0.0204 | 5.4x |
| `tetQualities` | 0.0108 | 0.0059 | 0.0032 | 0.0026 | 0.0026 | 4.1x |
| `findSlivers` | 0.0172 | 0.0097 | 0.0058 | 0.0051 | 0.0049 | 3.5x |
| `vertexNeighbours` | 0.5461 | 0.3275 | 0.2179 | 0.1905 | 0.1839 | 3.0x |
| `laplacianSmooth` (2D), one smoothing pass | 0.0138 | 0.0124 | 0.0067 | 0.0069 | 0.0071 | 1.9x |
| `laplacianSmooth3d`, 5 sweeps (graph colouring, incl. setup) | 1.8097 | 1.0495 | 0.6916 | 0.5966 | 0.5772 | 3.1x |

Scaling flattens beyond 4 threads, as these loops are short and limited by memory bandwidth.

For `laplacianSmooth` the table shows the cost of one smoothing pass (time of 6 iterations minus
time of 1, divided by 5), because the call also does serial setup. The setup was optimised first,
with the same 2M-triangle mesh (1 thread, seconds):

| | before | after | change |
|---|---|---|---|
| `boundaryVertices` | 1.39 | 0.26 | `std::map` of edges replaced by sorting packed 64-bit edge keys: 5.4x |
| `buildNeighbours` | 0.87 | 0.45 | `vector<set<int>>` replaced by `vector<vector<int>>` + sort/unique per vertex (parallel): 1.9x, 2.5x at 10 threads |
| one smoothing pass | 0.081 | 0.014 | contiguous neighbour lists instead of tree nodes: 5.9x |
| `laplacianSmooth`, 1 iteration | 2.34 | 0.74 | 3.2x (3.8x on 10 threads: 0.61 s) |

The parallel speedup of a single pass looks lower than before (1.9x vs 3.3x) only because the pass
itself became much faster: it now takes 7 ms on 10 threads against 25 ms before, which is too short to
amortise thread startup and is limited by memory bandwidth. The remaining serial part of the setup is the
fill loop of `buildNeighbours` and `boundaryVertices`.

To reproduce on your machine (Release build, see above for the macOS `libomp` flag):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/meshkit_omp_bench 200000 1000000    # 3D points, 2D points; thread counts 1, 2, 4 ... all cores
./build/meshkit_smooth_split 1000000        # setup cost vs one smoothing pass of laplacianSmooth
```

`laplacianSmooth3d` updates vertices in place (Gauss-Seidel): moving a vertex rewrites its position and
re-checks the tets around it, so two *neighbouring* vertices cannot be moved at the same time. It is
parallelised with **graph colouring**: the vertices are coloured greedily so that no two neighbours share a
colour (about 15-25 colours on a random Delaunay mesh), and the sweep goes colour by colour, with a
`parallel for` over the vertices of each colour. Vertices of one colour never share a tet, so they cannot
interfere, and the result does not depend on the number of threads (checked in `tests/test_parallel.cpp`:
identical points on 1 and 4 threads, no inverted tet, the worst tet never gets worse). It is not bit-identical
to the old index-order sweep, because the order of the moves differs; the number of kept moves and the mesh
quality are within about 1% of it. On the 1.35M-tet mesh of the table above it takes 1.81 s on one thread and 0.58 s on ten
(setup and colouring included). The colouring and the colour-ordered visiting cost some cache locality, so the
single-thread time is higher than the old serial sweep (measured on a 100k-point mesh, 10 sweeps: 1.62 s
coloured vs 1.18 s old order, both on one thread).

What is deliberately **not** parallel: Delaunay insertion and sliver flips (they modify shared neighbourhoods),
and the fill loops of `buildNeighbours` and `boundaryVertices` (they write to shared structures).

## Usage

```bash
./build/meshkit_cli tests/convert.cfg   # convert according to a config file
./build/meshkit_cli demo                # writes output/random60_before/after.vtk
./build/meshkit_cli plate [ratio] [n]   # quality mesh of a plate with a hole, see above
./build/meshkit_cli tets [thr] [n]      # 3D: random points, then sliver removal; writes output/tets_before/after.vtk
./build/meshkit_cli refine [ratio] [n]  # 3D: random points, then Delaunay refinement; writes output/refine.vtk
```

Config file (`tests/convert.cfg`):

```ini
reader  = gmsh
writer  = nastran          # or vtk
input   = tests/data/square.msh
output  = output/square.bdf
smooth  = 0                # optional: Laplacian iterations
quality = output/square_quality.csv   # optional: per-triangle min angle before/after
```

From C++:

```cpp
#include "mesh_io.hpp"
#include "smoothing.hpp"

Mesh mesh = makeReader("gmsh")->read("part.msh");
laplacianSmooth(mesh, 10);
makeWriter("nastran")->write(mesh, "part.bdf");
```

## Batch quality report (Python)

Uses only the Python standard library.

```bash
python3 scripts/make_samples.py     # generates jittered grid meshes in tests/data/
python3 scripts/batch_quality.py    # converts all .msh files, smoothing 10 iterations
```

```
mesh                    points    tris  min before  min after  mean before  mean after
grid_10_jitter.msh         121     200       15.02      44.64        37.78       44.93
grid_10_regular.msh        121     200       45.00      45.00        45.00       45.00
grid_25_jitter.msh         676    1250        0.34      44.22        35.81       44.83
grid_50_jitter.msh        2601    5000        0.22      43.91        35.66       44.81
square.msh                   4       2       45.00      45.00        45.00       45.00
```

It also prints a histogram of the minimum angles before and after smoothing for each mesh.

## Project layout

```
include/        public headers (mesh, geometry, delaunay, delaunay3d, domain, refine, refine3d, topology, quality,
                smoothing, mesh_io, vtk_writer, predicate, stl, volume)
src/            library implementation (libmeshkit); predicate.c is Shewchuk's C code
apps/main.cpp   meshkit_cli
apps/stl_mesh.cpp  meshkit_stl: STL surface to tets, VTK coloured by radius ratio
tests/          unit tests (geometry, Delaunay 2D/3D, sliver removal, domain, refinement 2D/3D, topology, I/O, STL),
                sample config and meshes in tests/data/
scripts/        Python sample generator and batch quality report
docs/images/    screenshots used in this README
output/         generated files (VTK, Nastran, CSV); not committed
```

## Design notes

- A mesh is stored face-vertex style: a vector of points and a vector of triangles holding
  three point indices.
- File formats use 1-based ids; the reader maps Gmsh node ids to internal 0-based indices
  with a lookup table, so meshes with gaps in their numbering load correctly.
- Every triangle stores its three neighbours (`n0` is across from vertex 0, and so on; -1 means
  no neighbour). All triangles are counter-clockwise. Delaunay insertion locates the point by
  walking across neighbours and replaces the cavity in place, keeping the neighbours valid.
- Tetrahedra store four neighbours the same way (`n_i` is across from vertex `i`; they share a
  face, not an edge). A tet is positive when `orient3d(v0,v1,v2,v3) > 0`. 3D insertion finds the
  cavity of tets whose circumsphere contains the point, then fills it with one tet per boundary
  face; there can be fewer new tets than old ones, so spare slots are removed.
- 3D insertion uses a vertex at infinity (point 0) and ghost tets over the hull faces.
  `buildGhostMesh` keeps them, `refine3d` works on that mesh (the hull triangles are the real faces
  of the ghost tets), and `stripGhosts` removes them at the end.
- Refinement keeps the super-triangle in the mesh until the end, so point indices stay
  stable while points are inserted; the interior is extracted once, at the end.
- Adding a format means adding one `MeshReader`/`MeshWriter` subclass and one line in its
  factory; the CLI and the batch script pick it up through the config file.

## Roadmap

- 3D refinement: check only what each insertion changed (now about quadratic)
- STL meshing: boundary recovery so every input triangle is kept, a point-to-triangle distance
  instead of point-to-vertex when placing grid points, and sliver removal on the result
- Restoring the Delaunay property after sliver removal (currently many tets are not Delaunay afterwards)
- Sliver removal next to the hull, and point insertion for slivers that flips cannot fix
- Multithreaded 3D smoothing (graph colouring) and parallel neighbour-list construction
- A maximum triangle area, so the mesh can also be graded by size and not only by shape
- Reading a domain (points, segments, holes) from a file instead of the built-in plate
- More formats (Gmsh writer, Nastran reader) and quad elements

## Credits

`src/predicate.c` is Jonathan Richard Shewchuk's robust predicates code (public domain),
from <https://www.cs.cmu.edu/~quake/robust.html>. It is compiled as C and left unmodified.

`tests/data/bulbasaur.STL` is a low-poly Bulbasaur model from Thingiverse
(<https://www.thingiverse.com/thing:327753/files>), used only as test input and for the
screenshots. Bulbasaur and Pokémon are trademarks of Nintendo, Creatures Inc. and GAME FREAK inc.;
this project is not affiliated with or endorsed by them.

## License

MIT, see `LICENSE`. `src/predicate.c` is in the public domain (see Credits).
