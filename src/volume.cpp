#include "volume.hpp"
#include "delaunay3d.hpp"
#include "topology.hpp"
#include "quality.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

TetMesh meshVolume(const SurfaceMesh& surface, double spacing) {
    if (spacing <= 0) throw std::runtime_error("meshVolume: spacing must be > 0");
    if (!isWatertight(surface)) throw std::runtime_error("meshVolume: surface is not watertight");

    // surface points
    std::vector<Point3> points = surface.points;

    // bounding box: start min/max at the first point, then grow
    Point3 lo = points[0], hi = points[0];
    for (const Point3& p : points) {
        lo.x = std::min(lo.x, p.x);  hi.x = std::max(hi.x, p.x);
        lo.y = std::min(lo.y, p.y);  hi.y = std::max(hi.y, p.y);
        lo.z = std::min(lo.z, p.z);  hi.z = std::max(hi.z, p.z);
    }

    // grid points: keep the ones inside and not too close to a surface point
    double minDist = 0.5 * spacing;

    // all grid positions first 
    std::vector<Point3> candidates;
    for (double x = lo.x + spacing / 2; x < hi.x; x += spacing) {
        for (double y = lo.y + spacing / 2; y < hi.y; y += spacing) {
            for (double z = lo.z + spacing / 2; z < hi.z; z += spacing) {
                candidates.push_back(Point3{x, y, z});
            }
        }
    }

    // decide in parallel: each thread writes only its own keep[i] slot
    // (char, not bool: vector<bool> packs bits, so neighbouring slots would share a byte)
    std::vector<char> keep(candidates.size(), 0);
    #pragma omp parallel for schedule(dynamic, 256)
    for (std::size_t i = 0; i < candidates.size(); i++) {
        const Point3& g = candidates[i];

        if (!isInside(surface, g)) continue; // outside -> skip

        bool tooClose = false;
        for (const Point3& s : surface.points) {
            if (norm(sub(g, s)) < minDist) { tooClose = true; break; }
        }
        if (tooClose) continue; // would make a flat tet

        keep[i] = 1;
    }

    // add the kept ones in order (same order as the serial version)
    for (std::size_t i = 0; i < candidates.size(); i++) {
        if (keep[i]) points.push_back(candidates[i]);
    }

    TetMesh full = delaunay3d(points);

    // keep only the tets whose centre is inside
    TetMesh out;
    out.points = full.points;

    // decide in parallel, then add the kept tets in order
    std::vector<char> keepTet(full.tets.size(), 0);
    #pragma omp parallel for schedule(dynamic, 256)
    for (std::size_t i = 0; i < full.tets.size(); i++) {
        const Tet& t = full.tets[i];
        const Point3& a = full.points[t.v0];
        const Point3& b = full.points[t.v1];
        const Point3& c = full.points[t.v2];
        const Point3& d = full.points[t.v3];
        Point3 centre{(a.x + b.x + c.x + d.x) / 4,
                      (a.y + b.y + c.y + d.y) / 4,
                      (a.z + b.z + c.z + d.z) / 4};

        if (isInside(surface, centre)) keepTet[i] = 1;
    }

    for (std::size_t i = 0; i < full.tets.size(); i++) {
        const Tet& t = full.tets[i];
        if (keepTet[i]) out.addTet(Tet{t.v0, t.v1, t.v2, t.v3});
    }

    buildNeighbours(out);
    return out;
}