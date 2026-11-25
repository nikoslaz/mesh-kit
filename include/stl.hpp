#ifndef STL_HPP
#define STL_HPP

#include "mesh.hpp"

struct SurfaceMesh {
    std::vector<Point3> points;               // shared vertices (deduplicated)
    std::vector<std::array<int, 3>> tris;     // indices into points
};
SurfaceMesh readSTL(const std::string& path);

#endif