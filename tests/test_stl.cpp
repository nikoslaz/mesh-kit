// Unit tests for the STL reader (ASCII).
#include <filesystem>
#include <fstream>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>

#include "quality.hpp"
#include "stl.hpp"
#include "volume.hpp"
#ifdef _OPENMP
#include <omp.h>
#endif

namespace fs = std::filesystem;

static int failures = 0;

static void check(const std::string& name, bool ok) {
    std::cout << (ok ? "  PASS  " : "  FAIL  ") << name << "\n";
    if (!ok) ++failures;
}

static std::string writeText(const std::string& name, const std::string& text) {
    fs::path d = fs::temp_directory_path() / "meshkit_test_stl";
    fs::create_directories(d);
    fs::path p = d / name;
    std::ofstream(p) << text;
    return p.string();
}

// Runs f and reports whether it threw an exception of type E
template <typename E, typename F>
static bool throws(F f) {
    try { f(); } catch (const E&) { return true; } catch (...) { return false; }
    return false;
}

static bool samePoint(const Point3& p, double x, double y, double z) {
    return p.x == x && p.y == y && p.z == z;
}

int main() {
    std::cout << "readSTL (ASCII)\n";

    SurfaceMesh m = readSTL("tests/data/tetra.stl");
    check("tetra: 4 faces", m.faces.size() == 4);
    check("tetra: 12 points (not welded yet)", m.points.size() == 12);
    check("tetra: face 0 uses points 0 1 2", m.faces[0].v0 == 0 && m.faces[0].v1 == 1 && m.faces[0].v2 == 2);
    check("tetra: face 3 uses points 9 10 11", m.faces[3].v0 == 9 && m.faces[3].v1 == 10 && m.faces[3].v2 == 11);
    check("tetra: corner order kept (0,0,0) (0,1,0) (1,0,0)",
          samePoint(m.points[0], 0, 0, 0) && samePoint(m.points[1], 0, 1, 0) && samePoint(m.points[2], 1, 0, 0));
    check("tetra: normal is skipped (no point at 0.57735)", samePoint(m.points[9], 1, 0, 0));

    check("missing file throws",
          throws<std::runtime_error>([] { readSTL("tests/data/does_not_exist.stl"); }));

    std::string twoVerts = writeText("incomplete.stl",
        "solid x\n facet normal 0 0 1\n outer loop\n vertex 0 0 0\n vertex 1 0 0\n endloop\n endfacet\nendsolid x\n");
    check("incomplete triangle throws",
          throws<std::runtime_error>([&] { readSTL(twoVerts); }));

    std::string badVert = writeText("bad.stl",
        "solid x\n facet normal 0 0 1\n outer loop\n vertex 0 abc 0\n vertex 1 0 0\n vertex 0 1 0\n endloop\n endfacet\nendsolid x\n");
    check("bad vertex number throws",
          throws<std::runtime_error>([&] { readSTL(badVert); }));

    std::string empty = writeText("empty.stl", "solid x\nendsolid x\n");
    SurfaceMesh e = readSTL(empty);
    check("empty solid: no faces, no points", e.faces.empty() && e.points.empty());

    std::cout << "weld\n";

    SurfaceMesh w = weld(m);
    check("weld tetra: 4 points", w.points.size() == 4);
    check("weld tetra: 4 faces", w.faces.size() == 4);
    auto faceIs = [&](int i, int a, int b, int c) {
        return w.faces[i].v0 == a && w.faces[i].v1 == b && w.faces[i].v2 == c;
    };
    check("weld tetra: faces {0,1,2} {0,2,3} {0,3,1} {2,1,3}",
          faceIs(0, 0, 1, 2) && faceIs(1, 0, 2, 3) && faceIs(2, 0, 3, 1) && faceIs(3, 2, 1, 3));
    check("weld tetra: points in first-seen order",
          samePoint(w.points[0], 0, 0, 0) && samePoint(w.points[1], 0, 1, 0) &&
          samePoint(w.points[2], 1, 0, 0) && samePoint(w.points[3], 0, 0, 1));
    check("weld leaves the soup unchanged", m.points.size() == 12 && m.faces.size() == 4);

    SurfaceMesh we = weld(e);
    check("weld empty mesh: still empty", we.points.empty() && we.faces.empty());

    SurfaceMesh w2 = weld(w);
    check("weld twice changes nothing", w2.points.size() == 4 && w2.faces.size() == 4);

    std::cout << "isWatertight\n";

    check("welded tetra is watertight", isWatertight(w));

    SurfaceMesh holed = w;
    holed.faces.pop_back();
    check("tetra with one face removed is not watertight", !isWatertight(holed));

    check("soup (not welded) is not watertight", !isWatertight(m));
    check("empty mesh is not watertight", !isWatertight(we));

    SurfaceMesh extra = w;
    extra.addFace(Face{0, 1, 2});   // edge (0,1) now used by 3 faces
    check("edge shared by 3 faces is not watertight", !isWatertight(extra));

    std::cout << "readSTL (binary)\n";

    SurfaceMesh bulb = readSTL("tests/data/bulbasaur.STL");
    check("bulbasaur: 348 faces", bulb.faces.size() == 348);
    check("bulbasaur: 1044 points before weld", bulb.points.size() == 1044);
    SurfaceMesh bulbW = weld(bulb);
    check("bulbasaur: 176 points after weld", bulbW.points.size() == 176);
    check("bulbasaur: watertight", isWatertight(bulbW));

    // Binary copy of the tetrahedron: must read the same as the ASCII one
    std::string tetraBin = (fs::temp_directory_path() / "meshkit_test_stl" / "tetra_bin.stl").string();
    {
        std::ofstream out(tetraBin, std::ios::binary);
        char header[80] = {};
        out.write(header, 80);
        std::uint32_t n = static_cast<std::uint32_t>(m.faces.size());
        out.write(reinterpret_cast<const char*>(&n), 4);
        for (const Face& f : m.faces) {
            float v[12] = {0, 0, 0};
            int idx[3] = {f.v0, f.v1, f.v2};
            for (int k = 0; k < 3; k++) {
                v[3 + 3 * k] = static_cast<float>(m.points[idx[k]].x);
                v[4 + 3 * k] = static_cast<float>(m.points[idx[k]].y);
                v[5 + 3 * k] = static_cast<float>(m.points[idx[k]].z);
            }
            out.write(reinterpret_cast<const char*>(v), sizeof(v));
            std::uint16_t attr = 0;
            out.write(reinterpret_cast<const char*>(&attr), 2);
        }
    }
    SurfaceMesh mb = readSTL(tetraBin);
    bool same = mb.points.size() == m.points.size() && mb.faces.size() == m.faces.size();
    for (std::size_t i = 0; same && i < m.points.size(); i++)
        same = samePoint(mb.points[i], m.points[i].x, m.points[i].y, m.points[i].z);
    check("binary tetra reads the same as ASCII tetra", same);
    check("binary tetra: welded and watertight", isWatertight(weld(mb)));

    // Header that starts with "solid" but is really binary
    {
        std::ifstream in(tetraBin, std::ios::binary);
        std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        bytes.replace(0, 5, "solid");
        std::ofstream(writeText("solid_header.stl", ""), std::ios::binary) << bytes;
    }
    SurfaceMesh sh = readSTL((fs::temp_directory_path() / "meshkit_test_stl" / "solid_header.stl").string());
    check("binary file with 'solid' header still read as binary", sh.faces.size() == 4);

    // Binary file cut short: count says 4 but data is missing
    {
        std::ifstream in(tetraBin, std::ios::binary);
        std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        bytes.resize(84 + 50 * 2);
        std::ofstream(writeText("cut.stl", ""), std::ios::binary) << bytes;
    }
    std::string cut = (fs::temp_directory_path() / "meshkit_test_stl" / "cut.stl").string();
    check("truncated binary throws (readSTLBinary)",
          throws<std::runtime_error>([&] { readSTLBinary(cut); }));

    std::cout << "windingNumber / isInside\n";

    auto near = [](double v, double target) { return std::fabs(v - target) < 1e-9; };
    check("tetra: (0.1,0.1,0.1) has winding 1", near(windingNumber(w, {0.1, 0.1, 0.1}), 1.0));
    check("tetra: (1,1,1) has winding 0", near(windingNumber(w, {1, 1, 1}), 0.0));
    check("tetra: (-0.5,0.2,0.2) is outside", !isInside(w, {-0.5, 0.2, 0.2}));
    check("tetra: point near the slanted face, inside", isInside(w, {0.33, 0.33, 0.33}));
    check("tetra: point near the slanted face, outside", !isInside(w, {0.34, 0.34, 0.34}));
    check("tetra: soup gives the same answer as welded", near(windingNumber(m, {0.1, 0.1, 0.1}), 1.0));

    // Bulbasaur: a point just behind every face (against its normal) is inside,
    // a point just in front of it is outside. Also shows the normals point outward.
    int inBehind = 0, outFront = 0;
    for (const Face& f : bulbW.faces) {
        const Point3& A = bulbW.points[f.v0];
        const Point3& B = bulbW.points[f.v1];
        const Point3& C = bulbW.points[f.v2];
        Point3 nrm = cross(sub(B, A), sub(C, A));
        double L = norm(nrm);
        Point3 g{(A.x + B.x + C.x) / 3, (A.y + B.y + C.y) / 3, (A.z + B.z + C.z) / 3};
        double e = 1e-3 / L;
        if (isInside(bulbW, {g.x - e * nrm.x, g.y - e * nrm.y, g.z - e * nrm.z})) ++inBehind;
        if (!isInside(bulbW, {g.x + e * nrm.x, g.y + e * nrm.y, g.z + e * nrm.z})) ++outFront;
    }
    check("bulbasaur: just behind every face is inside (348/348)", inBehind == 348);
    check("bulbasaur: just in front of every face is outside (348/348)", outFront == 348);
    check("bulbasaur: far point is outside", !isInside(bulbW, {100, 100, 100}));
    check("bulbasaur: below the base (z < 0) is outside", !isInside(bulbW, {5, 5, -1}));

    std::cout << "meshVolume\n";

    TetMesh vol = meshVolume(bulbW, 3.0);
    check("bulbasaur volume: has tets", vol.tets.size() > 1000);
    bool allCentresInside = true;
    for (const Tet& t : vol.tets) {
        const Point3& a = vol.points[t.v0];
        const Point3& b = vol.points[t.v1];
        const Point3& c = vol.points[t.v2];
        const Point3& d = vol.points[t.v3];
        Point3 g{(a.x + b.x + c.x + d.x) / 4, (a.y + b.y + c.y + d.y) / 4, (a.z + b.z + c.z + d.z) / 4};
        if (!isInside(bulbW, g)) { allCentresInside = false; break; }
    }
    check("bulbasaur volume: every tet centre is inside", allCentresInside);
    check("meshVolume rejects a surface with a hole",
          throws<std::runtime_error>([&] { meshVolume(holed, 1.0); }));
    check("meshVolume rejects spacing 0",
          throws<std::runtime_error>([&] { meshVolume(w, 0.0); }));
    {
        TetMesh imp = meshVolume(bulbW, 3.0);
        auto countBad = [&] { int b = 0; for (double q : tetQualities(imp)) if (q < 0.1) ++b; return b; };
        int badBefore = countBad();
        improveSlivers(imp, 0.1, 3);
        int badAfter = countBad();
        check("improveSlivers on the STL volume: fewer tets below 0.1", badAfter < badBefore);
    }
#ifdef _OPENMP
    {
        int before = omp_get_max_threads();
        omp_set_num_threads(1);
        TetMesh one = meshVolume(bulbW, 3.0);
        omp_set_num_threads(before > 1 ? before : 4);
        TetMesh many = meshVolume(bulbW, 3.0);
        omp_set_num_threads(before);
        bool same = one.points.size() == many.points.size() && one.tets.size() == many.tets.size();
        for (std::size_t i = 0; same && i < one.tets.size(); i++)
            same = one.tets[i].v0 == many.tets[i].v0 && one.tets[i].v1 == many.tets[i].v1 &&
                   one.tets[i].v2 == many.tets[i].v2 && one.tets[i].v3 == many.tets[i].v3;
        check("meshVolume: same mesh with 1 thread and many threads", same);
    }
#endif

    std::cout << (failures == 0 ? "All STL tests passed\n" : "Some STL tests FAILED\n");
    return failures == 0 ? 0 : 1;
}
