// Tests for the 3D quality report: tetDihedralAngles and tetMeshQuality.
// Exact answers on hand-built tets, and whole-mesh invariants on a random Delaunay mesh of the unit cube.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#include "delaunay3d.hpp"
#include "quality.hpp"

static int failures = 0;

static void checkNear(const char* name, double got, double expected, double tol = 1e-9) {
    bool ok = std::fabs(got - expected) < tol;
    std::cout << (ok ? "PASS  " : "FAIL  ") << name << "  (got " << got << ", expected " << expected << ")\n";
    if (!ok) ++failures;
}

static void checkBool(const char* name, bool got, bool expected) {
    bool ok = (got == expected);
    std::cout << (ok ? "PASS  " : "FAIL  ") << name << "\n";
    if (!ok) ++failures;
}

static TetMesh oneTet(Point3 a, Point3 b, Point3 c, Point3 d) {
    TetMesh m;
    m.addPoint(a);
    m.addPoint(b);
    m.addPoint(c);
    m.addPoint(d);
    m.addTet({0, 1, 2, 3});
    return m;
}

int main() {
    const double regular = std::acos(1.0 / 3.0) * 180.0 / std::acos(-1.0);   // 70.5288 degrees
    const double corner  = std::acos(1.0 / std::sqrt(3.0)) * 180.0 / std::acos(-1.0);  // 54.7356 degrees

    std::cout << "--- tetDihedralAngles: regular tet ---\n";
    {
        const double s = 1.0 / std::sqrt(2.0);
        auto a = tetDihedralAngles({1, 0, -s}, {-1, 0, -s}, {0, 1, s}, {0, -1, s});
        bool all = std::all_of(a.begin(), a.end(), [&](double x) { return std::fabs(x - regular) < 1e-9; });
        checkBool("all six angles are acos(1/3) = 70.53 degrees", all, true);
    }

    std::cout << "\n--- tetDihedralAngles: corner of the unit cube ---\n";
    {
        // Edges along the axes (ab, ac, ad) have 90 degrees; the three edges of the slanted face have 54.74.
        auto a = tetDihedralAngles({0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
        checkNear("edge ab (x axis)", a[0], 90.0);
        checkNear("edge ac (y axis)", a[1], 90.0);
        checkNear("edge ad (z axis)", a[2], 90.0);
        checkNear("edge bc (slanted face)", a[3], corner);
        checkNear("edge bd (slanted face)", a[4], corner);
        checkNear("edge cd (slanted face)", a[5], corner);

        auto b = tetDihedralAngles({0, 0, 0}, {0, 1, 0}, {1, 0, 0}, {0, 0, 1});   // other orientation
        std::sort(a.begin(), a.end());
        std::sort(b.begin(), b.end());
        bool same = true;
        for (int i = 0; i < 6; i++) same = same && std::fabs(a[i] - b[i]) < 1e-12;
        checkBool("vertex order (orientation) does not change the angles", same, true);
    }

    std::cout << "\n--- tetDihedralAngles: flat tet ---\n";
    {
        auto a = tetDihedralAngles({0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0});
        bool degenerate = std::all_of(a.begin(), a.end(), [](double x) { return x < 1e-9 || x > 180 - 1e-9; });
        checkBool("all angles are 0 or 180", degenerate, true);
    }

    std::cout << "\n--- tetMeshQuality: single tets ---\n";
    {
        TetMeshQuality e = tetMeshQuality(TetMesh{});
        checkBool("empty mesh: everything is zero",
                  e.tets == 0 && e.volume == 0 && e.minDihedral == 0 && e.maxDihedral == 0 &&
                  e.meanRadiusRatio == 0 && e.worstRadiusRatio == 0 &&
                  std::accumulate(e.radiusRatioHistogram.begin(), e.radiusRatioHistogram.end(), std::size_t{0}) == 0, true);

        const double s = 1.0 / std::sqrt(2.0);
        TetMeshQuality r = tetMeshQuality(oneTet({1, 0, -s}, {-1, 0, -s}, {0, 1, s}, {0, -1, s}));
        checkNear("regular tet: radius ratio 1", r.meanRadiusRatio, 1.0);
        checkBool("regular tet: counted in the last histogram bin", r.radiusRatioHistogram[9] == 1, true);
        checkNear("regular tet: min dihedral", r.minDihedral, regular);
        checkNear("regular tet: max dihedral", r.maxDihedral, regular);
        checkNear("regular tet (edge 2): volume 2*sqrt(2)/3", r.volume, 2.0 * std::sqrt(2.0) / 3.0);

        TetMeshQuality c = tetMeshQuality(oneTet({0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}));
        checkNear("cube corner: volume 1/6", c.volume, 1.0 / 6.0);
        checkNear("cube corner: min dihedral 54.74", c.minDihedral, corner);
        checkNear("cube corner: max dihedral 90",    c.maxDihedral, 90.0);

        TetMeshQuality f = tetMeshQuality(oneTet({0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}));
        checkNear("flat tet: volume 0", f.volume, 0.0);
        checkNear("flat tet: radius ratio 0", f.worstRadiusRatio, 0.0);
        checkBool("flat tet: counted in the first histogram bin", f.radiusRatioHistogram[0] == 1, true);
    }

    std::cout << "\n--- tetMeshQuality: random Delaunay mesh of the unit cube ---\n";
    {
        std::vector<Point3> pts;
        for (int i = 0; i < 8; i++) pts.push_back({double(i & 1), double((i >> 1) & 1), double((i >> 2) & 1)});
        std::mt19937 rng(3);
        for (int i = 0; i < 2000; i++) pts.push_back({rng() / 4294967296.0, rng() / 4294967296.0, rng() / 4294967296.0});
        TetMesh m = delaunay3d(pts);
        TetMeshQuality r = tetMeshQuality(m);

        checkNear("the tets fill the cube exactly: volume 1", r.volume, 1.0, 1e-9);
        checkBool("one entry per tet", r.tets == m.tets.size(), true);
        checkBool("histogram counts add up to the number of tets",
                  std::accumulate(r.radiusRatioHistogram.begin(), r.radiusRatioHistogram.end(), std::size_t{0}) == r.tets, true);
        checkBool("0 < min dihedral <= max dihedral < 180",
                  r.minDihedral > 0 && r.minDihedral <= r.maxDihedral && r.maxDihedral < 180, true);
        checkBool("0 < worst ratio <= mean ratio <= 1",
                  r.worstRadiusRatio > 0 && r.worstRadiusRatio <= r.meanRadiusRatio && r.meanRadiusRatio <= 1, true);

        std::vector<double> q = tetQualities(m);
        checkBool("worst ratio is exactly the minimum of tetQualities", r.worstRadiusRatio == *std::min_element(q.begin(), q.end()), true);
    }

    std::cout << "\n" << (failures == 0 ? "ALL QUALITY3D TESTS PASSED" : "SOME TESTS FAILED")
              << " (" << failures << " failure(s))\n";
    return failures == 0 ? 0 : 1;
}
