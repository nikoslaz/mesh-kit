// Tests for boundaryVertices, buildNeighbours (the 2D smoothing helpers) and laplacianSmooth.
// Small hand-built meshes with known answers, plus brute-force references on random Delaunay meshes.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <vector>

#include "delaunay.hpp"
#include "smoothing.hpp"

static int failures = 0;

static void checkBool(const char* name, bool got, bool expected) {
    bool ok = (got == expected);
    std::cout << (ok ? "PASS  " : "FAIL  ") << name << "\n";
    if (!ok) ++failures;
}

static void checkNear(const char* name, double got, double expected) {
    bool ok = std::fabs(got - expected) < 1e-12;
    std::cout << (ok ? "PASS  " : "FAIL  ") << name
              << "  (got " << got << ", expected " << expected << ")\n";
    if (!ok) ++failures;
}

// Unit square, corners 0..3 counter-clockwise, vertex 4 in the middle, as four triangles around it.
static Mesh makeFan(Point centre) {
    Mesh m;
    m.addPoint({0, 0});
    m.addPoint({1, 0});
    m.addPoint({1, 1});
    m.addPoint({0, 1});
    m.addPoint(centre);
    m.addTriangle({0, 1, 4});
    m.addTriangle({1, 2, 4});
    m.addTriangle({2, 3, 4});
    m.addTriangle({3, 0, 4});
    return m;
}

static Mesh randomMesh(int n, unsigned seed) {
    std::mt19937 rng(seed);
    std::vector<Point> pts;
    for (int i = 0; i < n; i++) pts.push_back({rng() / 4294967296.0, rng() / 4294967296.0});
    return delaunay(pts);
}

// Reference: an edge that belongs to exactly one triangle is a boundary edge.
static std::vector<bool> referenceBoundary(const Mesh& mesh) {
    std::map<std::pair<int, int>, int> count;
    auto add = [&](int a, int b) { count[{std::min(a, b), std::max(a, b)}]++; };
    for (const auto& t : mesh.meshTriangle) {
        add(t.v0, t.v1);
        add(t.v1, t.v2);
        add(t.v2, t.v0);
    }
    std::vector<bool> result(mesh.meshPoint.size(), false);
    for (const auto& e : count)
        if (e.second == 1) {
            result[e.first.first]  = true;
            result[e.first.second] = true;
        }
    return result;
}

static std::vector<std::vector<int>> referenceNeighbours(const Mesh& mesh) {
    std::vector<std::set<int>> sets(mesh.meshPoint.size());
    for (const auto& t : mesh.meshTriangle) {
        sets[t.v0].insert({t.v1, t.v2});
        sets[t.v1].insert({t.v0, t.v2});
        sets[t.v2].insert({t.v0, t.v1});
    }
    std::vector<std::vector<int>> result;
    for (const auto& s : sets) result.emplace_back(s.begin(), s.end());
    return result;
}

int main() {
    std::cout << "--- boundaryVertices: square with a centre vertex ---\n";
    {
        Mesh m = makeFan({0.5, 0.5});
        auto b = boundaryVertices(m);
        checkBool("one flag per point", b.size() == 5, true);
        checkBool("corner 0 is boundary", b[0], true);
        checkBool("corner 1 is boundary", b[1], true);
        checkBool("corner 2 is boundary", b[2], true);
        checkBool("corner 3 is boundary", b[3], true);
        checkBool("centre is interior",   b[4], false);
    }

    std::cout << "\n--- boundaryVertices: edge cases ---\n";
    {
        Mesh one;                       // fewer triangles than points: used to break index-by-triangle code
        one.addPoint({0, 0});
        one.addPoint({1, 0});
        one.addPoint({0, 1});
        one.addTriangle({0, 1, 2});
        auto b = boundaryVertices(one);
        checkBool("single triangle: all 3 on the boundary", b.size() == 3 && b[0] && b[1] && b[2], true);

        Mesh cw;                        // same triangle, clockwise: orientation must not matter
        cw.addPoint({0, 0});
        cw.addPoint({1, 0});
        cw.addPoint({0, 1});
        cw.addTriangle({0, 2, 1});
        auto bc = boundaryVertices(cw);
        checkBool("clockwise triangle gives the same result", bc.size() == 3 && bc[0] && bc[1] && bc[2], true);

        Mesh iso = makeFan({0.5, 0.5});
        iso.addPoint({7, 7});           // not part of any triangle
        auto bi = boundaryVertices(iso);
        checkBool("point that is in no triangle is not boundary", bi.size() == 6 && !bi[5], true);

        Mesh empty;
        checkBool("empty mesh gives an empty result", boundaryVertices(empty).empty(), true);
    }

    std::cout << "\n--- boundaryVertices: random Delaunay meshes vs brute force ---\n";
    for (int n : {3, 4, 10, 200, 3000}) {
        Mesh m = randomMesh(n, 100 + n);
        std::string name = "n=" + std::to_string(n) + " matches the edge-count reference";
        checkBool(name.c_str(), boundaryVertices(m) == referenceBoundary(m), true);
    }

    std::cout << "\n--- buildNeighbours: square with a centre vertex ---\n";
    {
        Mesh m = makeFan({0.5, 0.5});
        auto nb = buildNeighbours(m);
        checkBool("one list per point", nb.size() == 5, true);
        checkBool("centre sees the four corners, sorted", nb[4] == std::vector<int>({0, 1, 2, 3}), true);
        checkBool("corner 0: neighbours 1, 3, 4",         nb[0] == std::vector<int>({1, 3, 4}), true);
        checkBool("corner 2: neighbours 1, 3, 4",         nb[2] == std::vector<int>({1, 3, 4}), true);
    }

    std::cout << "\n--- buildNeighbours: edge cases ---\n";
    {
        Mesh one;
        one.addPoint({0, 0});
        one.addPoint({1, 0});
        one.addPoint({0, 1});
        one.addTriangle({0, 1, 2});
        auto nb = buildNeighbours(one);
        checkBool("single triangle (more points than triangles): one list per point", nb.size() == 3, true);
        checkBool("single triangle: lists are right",
                  nb.size() == 3 && nb[0] == std::vector<int>({1, 2}) && nb[1] == std::vector<int>({0, 2}) &&
                  nb[2] == std::vector<int>({0, 1}), true);

        Mesh iso = makeFan({0.5, 0.5});
        iso.addPoint({7, 7});
        auto ni = buildNeighbours(iso);
        checkBool("point in no triangle has an empty list", ni.size() == 6 && ni[5].empty(), true);
    }

    std::cout << "\n--- buildNeighbours: random Delaunay meshes vs a std::set reference ---\n";
    for (int n : {3, 4, 10, 200, 3000}) {
        Mesh m = randomMesh(n, 200 + n);
        std::string name = "n=" + std::to_string(n) + " lists are sorted, without duplicates, equal to the reference";
        checkBool(name.c_str(), buildNeighbours(m) == referenceNeighbours(m), true);
    }

    std::cout << "\n--- laplacianSmooth ---\n";
    {
        Mesh m = makeFan({0.3, 0.4});
        laplacianSmooth(m, 1);
        checkNear("centre moves to the average of its 4 neighbours (x)", m.meshPoint[4].x, 0.5);
        checkNear("centre moves to the average of its 4 neighbours (y)", m.meshPoint[4].y, 0.5);
        checkBool("corners stay fixed",
                  m.meshPoint[0].x == 0 && m.meshPoint[0].y == 0 && m.meshPoint[1].x == 1 && m.meshPoint[1].y == 0 &&
                  m.meshPoint[2].x == 1 && m.meshPoint[2].y == 1 && m.meshPoint[3].x == 0 && m.meshPoint[3].y == 1, true);

        Mesh zero = makeFan({0.3, 0.4});
        laplacianSmooth(zero, 0);
        checkBool("0 iterations changes nothing", zero.meshPoint[4].x == 0.3 && zero.meshPoint[4].y == 0.4, true);

        Mesh iso = makeFan({0.3, 0.4});
        iso.addPoint({7, 7});
        laplacianSmooth(iso, 3);
        checkBool("point in no triangle stays where it is", iso.meshPoint[5].x == 7 && iso.meshPoint[5].y == 7, true);
    }
    {
        Mesh m = randomMesh(2000, 7);
        Mesh before = m;
        auto boundary = referenceBoundary(m);
        laplacianSmooth(m, 5);
        bool boundaryFixed = true, interiorMoved = false, inBox = true;
        for (std::size_t i = 0; i < m.meshPoint.size(); i++) {
            bool same = m.meshPoint[i].x == before.meshPoint[i].x && m.meshPoint[i].y == before.meshPoint[i].y;
            if (boundary[i] && !same) boundaryFixed = false;
            if (!boundary[i] && !same) interiorMoved = true;
            if (m.meshPoint[i].x < 0 || m.meshPoint[i].x > 1 || m.meshPoint[i].y < 0 || m.meshPoint[i].y > 1) inBox = false;
        }
        checkBool("random mesh: boundary points never move", boundaryFixed, true);
        checkBool("random mesh: interior points do move",    interiorMoved, true);
        checkBool("random mesh: points stay inside the unit square (averages of neighbours)", inBox, true);
        checkBool("random mesh: connectivity is untouched",  m.meshTriangle.size() == before.meshTriangle.size(), true);
    }

    std::cout << "\n" << (failures == 0 ? "ALL SMOOTHING TESTS PASSED" : "SOME TESTS FAILED")
              << " (" << failures << " failure(s))\n";
    return failures == 0 ? 0 : 1;
}
