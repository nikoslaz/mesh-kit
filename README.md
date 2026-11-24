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

Requires CMake ≥ 3.16 and a C++20 compiler.

```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure   # or: ./test.sh
```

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
                smoothing, mesh_io, vtk_writer, predicate)
src/            library implementation (libmeshkit); predicate.c is Shewchuk's C code
apps/main.cpp   meshkit_cli
tests/          unit tests (geometry, Delaunay 2D/3D, sliver removal, domain, refinement 2D/3D, topology, I/O),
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

- 3D refinement: check only what each insertion changed (now about quadratic), then meshing a
  closed STL surface (boundary recovery, removing the outside tets)
- Restoring the Delaunay property after sliver removal (currently many tets are not Delaunay afterwards)
- Sliver removal next to the hull, and point insertion for slivers that flips cannot fix
- Multithreaded smoothing and quality evaluation, with benchmarks on large meshes
- A maximum triangle area, so the mesh can also be graded by size and not only by shape
- Reading a domain (points, segments, holes) from a file instead of the built-in plate
- More formats (Gmsh writer, Nastran reader) and quad elements

## Credits

`src/predicate.c` is Jonathan Richard Shewchuk's robust predicates code (public domain),
from <https://www.cs.cmu.edu/~quake/robust.html>. It is compiled as C and left unmodified.

## License

MIT, see `LICENSE`. `src/predicate.c` is in the public domain (see Credits).
