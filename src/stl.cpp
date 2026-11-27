#include "stl.hpp"
#include "quality.hpp"
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <map>
#include <array>
#include <utility>
#include <cstdint>
#include <filesystem>


// ------------------------------------------------------------------------------------------------------------------------------------------------ //

// ASCII STL: reads word by word, every 3 "vertex" lines make one face
static SurfaceMesh readSTLAscii(const std::string& path) {
    std::ifstream file(path);

    if (!file.is_open()) {
        throw std::runtime_error("readSTL: cannot open " + path);
    }

    SurfaceMesh surfMesh;
    std::string word;
    std::vector<int> idxs;

    while (file >> word) {
        // Points
        if (word == "vertex") {
            Point3 point;
            file >> point.x >> point.y >> point.z;
            if (!file) throw std::runtime_error("readSTL: bad vertex in " + path);
            // add point and keep index
            idxs.push_back(surfMesh.addPoint(point));

            if (idxs.size() == 3) {
                surfMesh.addFace(Face{idxs[0], idxs[1], idxs[2]});
                idxs.clear();
            }
        }
    }

    if (!idxs.empty()) throw std::runtime_error("readSTL: incomplete triangle in " + path);

    return surfMesh;
}

// Binary STL: 80-byte header, uint32 count, then 50 bytes per triangle
SurfaceMesh readSTLBinary(const std::string& path) {
    std::ifstream file(path, std::ios::binary);
    if (!file.is_open()) {
        throw std::runtime_error("readSTL: cannot open " + path);
    }
    // skip the 80 header byte
    file.seekg(80);

    SurfaceMesh surfMesh;
    std::vector<int> idxs;
    std::uint32_t n;
    file.read(reinterpret_cast<char*>(&n), 4);

    for (std::uint32_t t = 0; t < n; t++) {
        // skip 12 bytes
        file.seekg(12, std::ios::cur);

        for (int k = 0; k < 3; k++) {
            Point3 point;
            float x, y, z;
            file.read(reinterpret_cast<char*>(&x), 4);
            file.read(reinterpret_cast<char*>(&y), 4);
            file.read(reinterpret_cast<char*>(&z), 4);
            if (!file) throw std::runtime_error("readSTL: file too short " + path);
            point.x = x;
            point.y = y;
            point.z = z;

            idxs.push_back(surfMesh.addPoint(point));
            if (idxs.size() == 3) {
                surfMesh.addFace(Face{idxs[0], idxs[1], idxs[2]});
                idxs.clear();
            }
        }

        // skip 2 bytes
        file.seekg(2, std::ios::cur);
    }

    if (!file) throw std::runtime_error("readSTL: file too short " + path);

    return surfMesh;
}

// Picks the format: binary if the size is exactly 84 + 50 * n, otherwise ASCII
SurfaceMesh readSTL(const std::string& path) {
    std::ifstream file(path, std::ios::binary);
    if (!file.is_open()) {
        throw std::runtime_error("readSTL: cannot open " + path);
    }
    std::uintmax_t size = std::filesystem::file_size(path);
    if (size >= 84) {
        std::uint32_t n = 0;
        file.seekg(80);
        file.read(reinterpret_cast<char*>(&n), 4);
        if (file && size == 84 + 50 * static_cast<std::uintmax_t>(n)) {
            return readSTLBinary(path);
        }
    }
    return readSTLAscii(path);
}

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

SurfaceMesh weld(const SurfaceMesh& soup) {
    SurfaceMesh out;
    std::map<std::array<double, 3>, int> seen; // coordinates -> new index

    auto newIndex = [&](int oldIdx) -> int {
        Point3 p = soup.points[oldIdx];
        std::array<double,3> key = {p.x, p.y, p.z};
        auto it = seen.find(key);
        if (it != seen.end()) { return it->second; }
        int n = out.addPoint(p);
        seen[key] = n;
        return n;
    };

    for (const Face& f : soup.faces){
        int a = newIndex(f.v0);
        int b = newIndex(f.v1);
        int c = newIndex(f.v2);
        out.addFace(Face{a,b,c});
    }

    return out;
}

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

bool isWatertight(const SurfaceMesh& mesh) {
    if (mesh.faces.empty()) return false;
    std::map<std::pair<int,int>, int> edgeCount;

    auto addEdge = [&] (int a, int b) {
        if (a > b) { std::swap(a,b); }
        edgeCount[{a,b}]++;
    };

    for (const auto& f : mesh.faces) {
        addEdge(f.v0, f.v1);
        addEdge(f.v1, f.v2);
        addEdge(f.v2, f.v0);
    }

    for (const auto& [edge, count] : edgeCount) {
        if (count != 2) { return false; }
    }

    return true;
}

// ------------------------------------------------------------------------------------------------------------------------------------------------ //

double windingNumber(const SurfaceMesh& mesh, const Point3& p) {
    double total = 0.0;

    for (const auto& f : mesh.faces) {
        const Point3& A = mesh.points[f.v0];
        const Point3& B = mesh.points[f.v1];
        const Point3& C = mesh.points[f.v2];

        Point3 a = sub(A, p);
        Point3 b = sub(B, p);
        Point3 c = sub(C, p);

        double la = norm(a);
        double lb = norm(b);
        double lc = norm(c);

        double num = dot(a, cross(b, c));
        double den = la*lb*lc + dot(a,b)*lc + dot(b,c)*la + dot(c,a)*lb;
        total += 2.0 * std::atan2(num, den);
    }

    double pi = 2 * acos(0.0);
    return total / (4.0 * pi); 
}

bool isInside(const SurfaceMesh& mesh, const Point3& p) {
    return windingNumber(mesh, p) > 0.5;
}

// ------------------------------------------------------------------------------------------------------------------------------------------------ //