// The OpenMP loops must give exactly the same results as a plain serial computation, and the same
// results whatever the number of threads. All comparisons are exact (==), not approximate: every
// iteration writes its own slot, so there is no reason for any difference.
#include <algorithm>
#include <iostream>
#include <numbers>
#include <random>
#include <set>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "delaunay.hpp"
#include "delaunay3d.hpp"
#include "geometry.hpp"
#include "quality.hpp"
#include "smoothing.hpp"

static int failures = 0;

static void checkBool(const char* name, bool got, bool expected) {
    bool ok = (got == expected);
    std::cout << (ok ? "PASS  " : "FAIL  ") << name << "\n";
    if (!ok) ++failures;
}

static void setThreads(int n) {
#ifdef _OPENMP
    omp_set_num_threads(n);
#else
    (void)n;
#endif
}

static bool samePoints(const std::vector<Point>& a, const std::vector<Point>& b) {
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); i++)
        if (a[i].x != b[i].x || a[i].y != b[i].y) return false;
    return true;
}

int main() {
#ifdef _OPENMP
    std::cout << "(built with OpenMP, " << omp_get_max_threads() << " threads available)\n\n";
#else
    std::cout << "(built WITHOUT OpenMP: the loops run serially, so this only checks the logic)\n\n";
#endif

    std::mt19937 rng(42);
    auto u = [&] { return rng() / 4294967296.0; };

    std::vector<Point> p2;
    for (int i = 0; i < 5000; i++) p2.push_back({u(), u()});
    Mesh m2 = delaunay(p2);

    std::vector<Point3> p3;
    for (int i = 0; i < 3000; i++) p3.push_back({u(), u(), u()});
    TetMesh tm = delaunay3d(p3);

    std::cout << "--- minAngles ---\n";
    {
        std::vector<double> serial;
        for (const auto& t : m2.meshTriangle)
            serial.push_back(minAngle(m2.meshPoint[t.v0], m2.meshPoint[t.v1], m2.meshPoint[t.v2]) * 180.0 / std::numbers::pi);
        setThreads(1);
        auto one = minAngles(m2);
        setThreads(4);
        auto four = minAngles(m2);
        checkBool("equals the serial computation", one == serial, true);
        checkBool("1 thread and 4 threads agree",  one == four, true);
        checkBool("one value per triangle",        four.size() == m2.meshTriangle.size(), true);
    }

    std::cout << "\n--- tetQualities ---\n";
    {
        std::vector<double> serial;
        for (const auto& t : tm.tets)
            serial.push_back(tetRadiusRatio(tm.points[t.v0], tm.points[t.v1], tm.points[t.v2], tm.points[t.v3]));
        setThreads(1);
        auto one = tetQualities(tm);
        setThreads(4);
        auto four = tetQualities(tm);
        checkBool("equals the serial computation", one == serial, true);
        checkBool("1 thread and 4 threads agree",  one == four, true);
        checkBool("one value per tet",             four.size() == tm.tets.size(), true);
    }

    std::cout << "\n--- findSlivers ---\n";
    {
        const double threshold = 0.3;
        std::vector<int> serial;
        for (std::size_t i = 0; i < tm.tets.size(); i++) {
            const Tet& t = tm.tets[i];
            if (tetRadiusRatio(tm.points[t.v0], tm.points[t.v1], tm.points[t.v2], tm.points[t.v3]) < threshold)
                serial.push_back(static_cast<int>(i));
        }
        setThreads(1);
        auto one = findSlivers(tm, threshold);
        setThreads(4);
        auto four = findSlivers(tm, threshold);
        checkBool("the test is meaningful: some slivers, not all tets", !serial.empty() && serial.size() < tm.tets.size(), true);
        checkBool("equals the serial computation, same order", one == serial, true);
        checkBool("1 thread and 4 threads agree",              one == four, true);
        checkBool("indices are increasing",                    std::is_sorted(four.begin(), four.end()), true);
    }

    std::cout << "\n--- vertexNeighbours ---\n";
    {
        auto vt = vertexTets(tm);
        std::vector<std::set<int>> serial(tm.points.size());
        for (const auto& t : tm.tets) {
            int c[4] = {t.v0, t.v1, t.v2, t.v3};
            for (int a : c)
                for (int b : c)
                    if (a != b) serial[a].insert(b);
        }
        setThreads(1);
        auto one = vertexNeighbours(tm, vt);
        setThreads(4);
        auto four = vertexNeighbours(tm, vt);
        checkBool("equals the serial computation", one == serial, true);
        checkBool("1 thread and 4 threads agree",  one == four, true);
    }

    std::cout << "\n--- buildNeighbours (2D) ---\n";
    {
        setThreads(1);
        auto one = buildNeighbours(m2);
        setThreads(4);
        auto four = buildNeighbours(m2);
        checkBool("1 thread and 4 threads agree", one == four, true);
    }

    std::cout << "\n--- laplacianSmooth (2D) ---\n";
    {
        Mesh a = m2, b = m2;
        setThreads(1);
        laplacianSmooth(a, 10);
        setThreads(4);
        laplacianSmooth(b, 10);
        checkBool("1 thread and 4 threads: identical points after 10 iterations (Jacobi update)",
                  samePoints(a.meshPoint, b.meshPoint), true);
        checkBool("smoothing actually changed the mesh", !samePoints(a.meshPoint, m2.meshPoint), true);
    }

    std::cout << "\n--- laplacianSmooth3d ---\n";
    {
        // Whatever the thread count, the result must be the same, and the guard of tryMoveVertex must hold:
        // no tet gets inverted and the worst tet never gets worse.
        auto worst = [](const TetMesh& m) {
            double w = 1.0;
            for (const auto& t : m.tets)
                w = std::min(w, tetRadiusRatio(m.points[t.v0], m.points[t.v1], m.points[t.v2], m.points[t.v3]));
            return w;
        };
        auto allPositive = [](const TetMesh& m) {
            for (const auto& t : m.tets)
                if (orientation(m.points[t.v0], m.points[t.v1], m.points[t.v2], m.points[t.v3]) <= 0) return false;
            return true;
        };
        TetMesh a = tm, b = tm;
        setThreads(1);
        int movesA = laplacianSmooth3d(a, 5);
        setThreads(4);
        int movesB = laplacianSmooth3d(b, 5);
        bool same = a.points.size() == b.points.size();
        for (std::size_t i = 0; same && i < a.points.size(); i++)
            same = a.points[i].x == b.points[i].x && a.points[i].y == b.points[i].y && a.points[i].z == b.points[i].z;
        checkBool("some moves were kept",                              movesA > 0, true);
        checkBool("1 thread and 4 threads: same number of moves",      movesA == movesB, true);
        checkBool("1 thread and 4 threads: identical points",          same, true);
        checkBool("no tet is inverted afterwards",                     allPositive(b), true);
        checkBool("the worst tet did not get worse",                   worst(b) >= worst(tm), true);
        bool moved = false;
        for (std::size_t i = 0; i < tm.points.size(); i++)
            if (tm.points[i].x != b.points[i].x) moved = true;
        checkBool("the mesh actually changed",                         moved, true);
    }

    std::cout << "\n" << (failures == 0 ? "ALL PARALLEL TESTS PASSED" : "SOME TESTS FAILED")
              << " (" << failures << " failure(s))\n";
    return failures == 0 ? 0 : 1;
}
