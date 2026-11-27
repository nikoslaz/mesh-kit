#ifndef VOLUME_HPP
#define VOLUME_HPP

#include "mesh.hpp"
#include "stl.hpp"

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

// Fills a closed surface with tets: surface points + inside grid points,
// Delaunay, then keeps only the tets whose centre is inside.
TetMesh meshVolume(const SurfaceMesh& surface, double spacing);

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

#endif