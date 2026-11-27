#ifndef STL_HPP
#define STL_HPP

#include "mesh.hpp"
#include <string>
#include <vector>

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

struct Face {
    int v0;
    int v1;
    int v2;
};

class SurfaceMesh {
public: 
    std::vector<Point3> points;
    std::vector<Face> faces;

    std::size_t addPoint(Point3 point) {
        points.push_back(point);
        return points.size() - 1; // index
    }

    void addFace(Face face) {
        faces.push_back(face);
    }
};

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

// Read file and add it on surface
SurfaceMesh readSTL(const std::string& path);          // ASCII or binary, picked automatically
SurfaceMesh readSTLBinary(const std::string& path);
// Use a dictionary that maps coordinates to an index
SurfaceMesh weld(const SurfaceMesh& soup);
// Every edge must belong to exactly 2 faces
bool isWatertight(const SurfaceMesh& mesh);

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

// Van Oosterom–Strackee formula
double windingNumber(const SurfaceMesh& mesh, const Point3& p);
// windingNumber > 0.5
bool   isInside(const SurfaceMesh& mesh, const Point3& p);   

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

#endif