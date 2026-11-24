// 3D Delaunay refinement (refine3d / refinedDelaunay3d) on the unit cube.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "delaunay3d.hpp"
#include "geometry.hpp"
#include "quality.hpp"
#include "refine3d.hpp"

static int failures = 0;

static void checkBool(const std::string& name, bool got, bool expected) {
    bool ok = (got == expected);
    std::cout << (ok ? "PASS  " : "FAIL  ") << name << "\n";
    if (!ok) ++failures;
}

static const Point3& P(const TetMesh& m, int i) { return m.points[i]; }

static std::vector<Point3> cubeCorners() {
    std::vector<Point3> pts;
    for (int i = 0; i < 8; i++) pts.push_back({double(i & 1), double((i >> 1) & 1), double((i >> 2) & 1)});
    return pts;
}

static std::vector<Point3> cubeWithRandom(int n, unsigned seed) {
    std::vector<Point3> pts = cubeCorners();
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (int i = 0; i < n; i++) pts.push_back({u(rng), u(rng), u(rng)});
    return pts;
}

static double totalVolume(const TetMesh& m) {
    double v = 0;
    for (const auto& t : m.tets)
        v += std::fabs(dot(sub(P(m, t.v1), P(m, t.v0)), cross(sub(P(m, t.v2), P(m, t.v0)), sub(P(m, t.v3), P(m, t.v0))))) / 6;
    return v;
}

static int countBadNeighbours(const TetMesh& m) {
    int bad = 0;
    for (int t = 0; t < (int)m.tets.size(); ++t) {
        const Tet& k = m.tets[t];
        int ns[4] = {k.n0, k.n1, k.n2, k.n3};
        for (int n : ns) {
            if (n == -1) continue;
            const Tet& o = m.tets[n];
            if (o.n0 != t && o.n1 != t && o.n2 != t && o.n3 != t) ++bad;
        }
    }
    return bad;
}

static int countNotDelaunay(const TetMesh& m) {
    int n = 0;
    for (const auto& t : m.tets) {
        for (int v = 0; v < (int)m.points.size(); ++v) {
            if (v == t.v0 || v == t.v1 || v == t.v2 || v == t.v3) continue;
            if (inCircumcircle(P(m, t.v0), P(m, t.v1), P(m, t.v2), P(m, t.v3), P(m, v))) { ++n; break; }
        }
    }
    return n;
}

static double worstRatio(const TetMesh& m) {
    double w = 0;
    for (const auto& t : m.tets) w = std::max(w, tetRadiusEdgeRatio(P(m, t.v0), P(m, t.v1), P(m, t.v2), P(m, t.v3)));
    return w;
}

static void checkRefined(const std::string& label, const std::vector<Point3>& input, double B, bool bruteForce) {
    TetMesh m = refinedDelaunay3d(input, B, 1000000);
    std::cout << "--- " << label << ": " << input.size() << " -> " << m.points.size() << " points, "
              << m.tets.size() << " tets, worst ratio " << worstRatio(m) << " ---\n";

    int nonPositive = 0, outside = 0, bad = 0;
    for (const auto& t : m.tets) {
        if (orientation(P(m, t.v0), P(m, t.v1), P(m, t.v2), P(m, t.v3)) <= 0) ++nonPositive;
        if (tetRadiusEdgeRatio(P(m, t.v0), P(m, t.v1), P(m, t.v2), P(m, t.v3)) > B) ++bad;
    }
    for (const auto& p : m.points)
        if (p.x < 0 || p.x > 1 || p.y < 0 || p.y > 1 || p.z < 0 || p.z > 1) ++outside;

    bool inputKept = true;   // points 0..n-1 are the input, unchanged
    for (std::size_t i = 0; i < input.size(); i++)
        if (m.points[i].x != input[i].x || m.points[i].y != input[i].y || m.points[i].z != input[i].z) inputKept = false;

    checkBool("all tets positive", nonPositive == 0, true);
    checkBool("neighbours symmetric", countBadNeighbours(m) == 0, true);
    checkBool("volume is 1", std::fabs(totalVolume(m) - 1) < 1e-9, true);
    checkBool("all points inside the cube", outside == 0, true);
    checkBool("input points first, unchanged", inputKept, true);
    checkBool("every tet has radius-edge ratio <= " + std::to_string(B), bad == 0, true);
    if (bruteForce) checkBool("still Delaunay (brute force)", countNotDelaunay(m) == 0, true);
}

int main() {
    // ---------------------------------------------------------------- circumcentre and radius-edge ratio
    std::cout << "--- tet circumcentre and radius-edge ratio ---\n";
    {
        Point3 o{0, 0, 0}, x{1, 0, 0}, y{0, 1, 0}, z{0, 0, 1};
        auto at = [](const Point3& c, double cx, double cy, double cz) {
            return std::fabs(c.x - cx) < 1e-12 && std::fabs(c.y - cy) < 1e-12 && std::fabs(c.z - cz) < 1e-12;
        };
        checkBool("corner tet: centre (0.5, 0.5, 0.5)", at(circumcenter(o, x, y, z), 0.5, 0.5, 0.5), true);
        checkBool("swapped vertices: same centre", at(circumcenter(o, y, x, z), 0.5, 0.5, 0.5), true);
        checkBool("first vertex not at the origin: same centre", at(circumcenter(x, o, y, z), 0.5, 0.5, 0.5), true);
        checkBool("corner tet: ratio sqrt(3)/2", std::fabs(tetRadiusEdgeRatio(o, x, y, z) - std::sqrt(3.0) / 2) < 1e-12, true);

        Point3 r0{1, 1, 1}, r1{1, -1, -1}, r2{-1, 1, -1}, r3{-1, -1, 1};
        checkBool("regular tet: centre at the origin", at(circumcenter(r0, r1, r2, r3), 0, 0, 0), true);
        checkBool("regular tet: ratio sqrt(6)/4", std::fabs(tetRadiusEdgeRatio(r0, r1, r2, r3) - std::sqrt(6.0) / 4) < 1e-12, true);

        std::mt19937 rng(42);
        std::uniform_real_distribution<double> u(-10, 10);
        int bad = 0;
        for (int i = 0; i < 1000; i++) {
            Point3 p[4];
            for (auto& q : p) q = {u(rng), u(rng), u(rng)};
            Point3 c = circumcenter(p[0], p[1], p[2], p[3]);
            double d0 = norm(sub(c, p[0]));
            for (int k = 1; k < 4; k++)
                if (std::fabs(norm(sub(c, p[k])) - d0) > 1e-9 * d0) { bad++; break; }
        }
        checkBool("1000 random tets: centre equally far from all 4 vertices", bad == 0, true);
        checkBool("flat tet: ratio is infinite", std::isinf(tetRadiusEdgeRatio(o, x, y, Point3{1, 1, 0})), true);
    }

    // ---------------------------------------------------------------- ghost mesh split
    std::cout << "--- buildGhostMesh / stripGhosts ---\n";
    {
        std::vector<Point3> pts = cubeWithRandom(300, 1);
        std::vector<int> seq;
        TetMesh g = buildGhostMesh(pts, seq);
        int ghosts = 0;
        for (const auto& t : g.tets) if (isGhost(t)) ++ghosts;
        TetMesh s = stripGhosts(g);
        checkBool("ghost mesh has ghost tets", ghosts > 0, true);
        checkBool("seq covers every input point", seq.size() == pts.size(), true);
        checkBool("stripped mesh = delaunay3d (tet count)", s.tets.size() == delaunay3d(pts).tets.size(), true);
        checkBool("stripped mesh has no ghost point", s.points.size() + 1 == g.points.size(), true);

        std::vector<Point3> flat = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}};
        buildGhostMesh(flat, seq);
        checkBool("coplanar input: no tets, empty seq", delaunay3d(flat).tets.empty() && seq.empty(), true);
        checkBool("empty input: no tets", refinedDelaunay3d({}, 2.0, 100).tets.empty(), true);
    }

    // ---------------------------------------------------------------- refinement
    checkRefined("cube corners, B = 2", cubeCorners(), 2.0, true);
    checkRefined("cube + 50 random points, B = 2", cubeWithRandom(50, 7), 2.0, true);
    checkRefined("cube + 500 random points, B = 2", cubeWithRandom(500, 7), 2.0, false);
    checkRefined("cube + 300 random points, B = 1.5 (no guarantee, but it converges)", cubeWithRandom(300, 7), 1.5, false);

    std::cout << "--- maxPoints cap ---\n";
    {
        std::vector<Point3> pts = cubeWithRandom(200, 3);
        TetMesh m = refinedDelaunay3d(pts, 2.0, 10);
        checkBool("at most 10 points added", m.points.size() <= pts.size() + 10, true);
        checkBool("still all tets positive", std::none_of(m.tets.begin(), m.tets.end(), [&](const Tet& t) {
            return orientation(P(m, t.v0), P(m, t.v1), P(m, t.v2), P(m, t.v3)) <= 0; }), true);
    }

    std::cout << "\n" << (failures == 0 ? "ALL REFINE3D TESTS PASSED" : "SOME REFINE3D TESTS FAILED")
              << " (" << failures << " failure(s))\n";
    return failures == 0 ? 0 : 1;
}
