#ifndef DELAUNAY3D_HPP
#define DELAUNAY3D_HPP

#include "mesh.hpp"

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

TetMesh delaunay3d(const std::vector<Point3>& points);

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

// Inserts p (Bowyer-Watson 3D) into a closed mesh with ghost tets (point 0 = the vertex at infinity),
// as built inside delaunay3d. Needs valid neighbours and keeps them valid. Returns the index of p.
int insertPoint3d(TetMesh& mesh, Point3 p);

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

// For a ghost mesh: a real tet that contains p (or has p on a face), or, if p is outside the hull,
// the ghost tet over the hull face p sees. -1 only if the neighbours are broken.
int locateTet3d(const TetMesh& mesh, const Point3& p);

bool isGhost(const Tet& t);   // true if t has the vertex at infinity

// Delaunay mesh that keeps its ghost tets (point 0 = vertex at infinity), ready for insertPoint3d.
// seq[i] = input index of mesh point i + 1. Coplanar input (or < 4 points): no tets, seq empty.
TetMesh buildGhostMesh(const std::vector<Point3>& points, std::vector<int>& seq);

// Drops the ghost tets and point 0: vertex v becomes v - 1. Neighbours rebuilt (hull faces -1).
TetMesh stripGhosts(const TetMesh& g);

#endif
