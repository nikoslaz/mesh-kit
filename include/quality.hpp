#ifndef QUALITY
#define QUALITY

#include "mesh.hpp"
#include "geometry.hpp"
#include <array>
#include <cstddef>

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

double angleAt(const Point& corner, const Point& p, const Point& q);
double minAngle(const Point& a, const Point& b, const Point& c);
std::vector<double> minAngles(const Mesh& mesh);

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

Point3 sub(const Point3& p, const Point3& q);
double dot(const Point3& p, const Point3& q);
Point3 cross(const Point3& p, const Point3& q);
double norm(const Point3& p);
double radiusEdgeRatio(const Point& a, const Point& b, const Point& c); // 2D
double tetRadiusRatio(const Point3& a, const Point3& b, const Point3& c, const Point3& d); // 3D, 3r/R in [0,1]
double tetRadiusEdgeRatio(const Point3& a, const Point3& b, const Point3& c, const Point3& d);
std::vector<double> tetQualities(const TetMesh& mesh);                                     // one radius ratio per tet

// The six dihedral angles of tet abcd, in degrees, one per edge (ab, ac, ad, bc, bd, cd).
// 70.53 for every edge of a regular tet; near 0 or 180 for a sliver. A flat face gives 0.
std::array<double, 6> tetDihedralAngles(const Point3& a, const Point3& b, const Point3& c, const Point3& d);

// Summary of a tet mesh, as reported by meshkit_cli. All zero for an empty mesh.
struct TetMeshQuality {
    std::size_t tets = 0;
    double volume = 0;                                   // sum of the tet volumes
    double minDihedral = 0;                              // degrees, over all tets
    double maxDihedral = 0;
    double meanRadiusRatio = 0;                          // radius ratio 3r/R in [0,1]
    double worstRadiusRatio = 0;
    std::array<std::size_t, 10> radiusRatioHistogram{};  // bin i counts ratios in [i/10, (i+1)/10); 1.0 goes in bin 9
};
TetMeshQuality tetMeshQuality(const TetMesh& mesh);

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

std::vector<int> findSlivers(const TetMesh& mesh, double threshold);
double worstQuality(const TetMesh& mesh, const Tet* tets, int count); // smallest radius ratio among count tets (1.0 if count is 0)
int removeSlivers(TetMesh& mesh, double threshold, int maxPasses);
int improveSlivers(TetMesh& mesh, double threshold, int rounds); // removeSlivers + smoothing, repeated

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

#endif