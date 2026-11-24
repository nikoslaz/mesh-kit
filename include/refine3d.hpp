#ifndef REFINE3D_HPP
#define REFINE3D_HPP

#include "mesh.hpp"
#include <vector>

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

// Delaunay refinement (Shewchuk) of a ghost mesh from buildGhostMesh. The domain is the convex hull,
// e.g. a box: its boundary is the hull triangles, and its segments are the hull edges where the hull bends.
// Every real tet with radius-edge ratio > maxRatio is split at its circumcentre. If that point encroaches
// the boundary, the boundary is split instead: a segment at its midpoint, a hull triangle at its circumcentre.
// Termination is guaranteed for a box with maxRatio > 2; maxPoints caps the work in any case.
// Returns the number of inserted points.
int refine3d(TetMesh& mesh, double maxRatio, int maxPoints);

// buildGhostMesh + refine3d + stripGhosts. Points 0..n-1 are the input points, new points come after.
TetMesh refinedDelaunay3d(const std::vector<Point3>& points, double maxRatio, int maxPoints);

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

#endif
