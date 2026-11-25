// meshkit_cli
//   meshkit_cli <config.cfg>   read -> (smooth) -> write, as described by a key=value config file
//   meshkit_cli demo           random 60-point example, writes before/after VTK files to output/
//   meshkit_cli tets [threshold] [points]
//                              random 3D points plus the cube corners, Delaunay tetrahedralized, then sliver
//                              removal (flips + smoothing); writes output/tets_before.vtk and tets_after.vtk
//   meshkit_cli refine [ratio] [points]
//                              random 3D points plus the cube corners, Delaunay refinement until every tet has
//                              radius-edge ratio <= ratio (default 2); writes output/refine.vtk
//   meshkit_cli plate [ratio] [n]
//                              10x10 plate with a circular hole (n boundary segments, default 16),
//                              meshed with Ruppert refinement (max radius-edge ratio, default sqrt(2));
//                              writes output/plate_coarse.vtk and output/plate.vtk
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "delaunay.hpp"
#include "delaunay3d.hpp"
#include "domain.hpp"
#include "mesh_io.hpp"
#include "quality.hpp"
#include "refine.hpp"
#include "refine3d.hpp"
#include "smoothing.hpp"
#include "topology.hpp"
#include "vtk_writer.hpp"

using Config = std::map<std::string, std::string>;

// Value of a required key, with a clear error instead of map::at's
static std::string need(const Config& cfg, const std::string& key) {
    auto it = cfg.find(key);
    if (it == cfg.end()) throw std::runtime_error("missing config key: " + key);
    return it->second;
}

// Prints "<label>_min X" and "<label>_mean Y" (easy for scripts to parse)
static void printStats(const std::string& label, const std::vector<double>& angles) {
    if (angles.empty()) return;
    double mn = *std::min_element(angles.begin(), angles.end());
    double mean = std::accumulate(angles.begin(), angles.end(), 0.0) / angles.size();
    std::cout << label << "_min " << mn << "\n" << label << "_mean " << mean << "\n";
}

static void runConfig(const std::string& cfgPath) {
    Config cfg = readConfig(cfgPath);

    auto reader = makeReader(need(cfg, "reader"));
    auto writer = makeWriter(need(cfg, "writer"));
    Mesh mesh = reader->read(need(cfg, "input"));
    std::cout << "points " << mesh.meshPoint.size() << "\n"
              << "triangles " << mesh.meshTriangle.size() << "\n";

    std::vector<double> before = minAngles(mesh);

    int iterations = cfg.count("smooth") ? std::stoi(cfg.at("smooth")) : 0;
    if (iterations > 0) laplacianSmooth(mesh, iterations);
    std::vector<double> after = minAngles(mesh);

    printStats("min_angle_before", before);
    printStats("min_angle_after", after);

    std::filesystem::path out = need(cfg, "output");
    if (out.has_parent_path()) std::filesystem::create_directories(out.parent_path());
    writer->write(mesh, out.string());

    // Optional: per-triangle quality as CSV
    if (cfg.count("quality")) {
        std::ofstream q(cfg.at("quality"));
        if (!q) throw std::runtime_error("cannot open " + cfg.at("quality"));
        q << "triangle,min_angle_before,min_angle_after\n";
        for (std::size_t i = 0; i < before.size(); i++)
            q << i << "," << before[i] << "," << after[i] << "\n";
    }
}

static void demo() {
    std::filesystem::create_directories("output");
    std::mt19937 rng(42);
    std::vector<Point> pts;
    for (int i = 0; i < 60; i++)
        pts.push_back({rng() / 4294967296.0, rng() / 4294967296.0});

    Mesh mesh = delaunay(pts);
    auto before = minAngles(mesh);
    std::cout << "smallest angle before: " << *std::min_element(before.begin(), before.end()) << "\n";
    writeVTK(mesh, "output/random60_before.vtk", "min_angle", before);

    laplacianSmooth(mesh, 10);
    auto after = minAngles(mesh);
    std::cout << "smallest angle after:  " << *std::min_element(after.begin(), after.end()) << "\n";
    writeVTK(mesh, "output/random60_after.vtk", "min_angle", after);
}

// Meshes the plate-with-hole twice and writes both as VTK, coloured by minimum angle:
//   plate_coarse.vtk  only the boundary is fixed (encroached segments split), no quality refinement
//   plate.vtk         full Ruppert refinement up to the given radius-edge ratio
static void plate(double ratio, int circleSegments) {
    std::filesystem::create_directories("output");
    Domain d = makePlateWithHole(circleSegments);

    // coarse mesh: Delaunay of the domain points, then only fix the encroached boundary segments
    Mesh base = makeSuperTriangle(d.points);
    for (const auto& p : d.points) insertPoint(base, p);
    std::vector<Segment> segs;
    for (const auto& sg : d.segments) segs.push_back({sg.a + 3, sg.b + 3});
    segs = splitEncroachedSegments(base, segs);
    Mesh coarse = extractInside(base, insideTriangles(base, segs, d.holes));
    std::vector<double> coarseAngles = minAngles(coarse);
    writeVTK(coarse, "output/plate_coarse.vtk", "min_angle", coarseAngles);

    // refined mesh
    Mesh fine = meshDomain(d, ratio);
    std::vector<double> fineAngles = minAngles(fine);
    writeVTK(fine, "output/plate.vtk", "min_angle", fineAngles);

    std::cout << "plate with " << circleSegments << "-segment hole, max radius-edge ratio " << ratio << "\n"
              << "coarse:  " << coarse.meshPoint.size() << " points, " << coarse.meshTriangle.size()
              << " triangles, min angle " << *std::min_element(coarseAngles.begin(), coarseAngles.end()) << "\n"
              << "refined: " << fine.meshPoint.size() << " points, " << fine.meshTriangle.size()
              << " triangles, min angle " << *std::min_element(fineAngles.begin(), fineAngles.end()) << "\n"
              << "wrote output/plate_coarse.vtk and output/plate.vtk\n";
}

// Prints "<label>_slivers", "<label>_mean", "<label>_worst" for the radius ratio of every tet
static void printTetStats(const std::string& label, const TetMesh& mesh, double threshold) {
    std::vector<double> q = tetQualities(mesh);
    double mean = q.empty() ? 0 : std::accumulate(q.begin(), q.end(), 0.0) / q.size();
    double worst = q.empty() ? 0 : *std::min_element(q.begin(), q.end());
    std::cout << label << "_tets " << mesh.tets.size() << "\n"
              << label << "_slivers " << findSlivers(mesh, threshold).size() << "\n"
              << label << "_mean " << mean << "\n"
              << label << "_worst " << worst << "\n";

    TetMeshQuality r = tetMeshQuality(mesh);
    std::cout << label << "_volume " << r.volume << "\n"
              << label << "_min_dihedral " << r.minDihedral << "\n"
              << label << "_max_dihedral " << r.maxDihedral << "\n"
              << label << "_radius_ratio_histogram";       // 10 counts, bins of width 0.1 from 0 to 1
    for (std::size_t n : r.radiusRatioHistogram) std::cout << " " << n;
    std::cout << "\n";
}

// Random points in the unit cube plus its 8 corners, Delaunay tetrahedralized, then sliver removal.
static void tets(double threshold, int n) {
    std::filesystem::create_directories("output");
    std::vector<Point3> pts;
    for (int i = 0; i < 8; i++) pts.push_back({double(i & 1), double((i >> 1) & 1), double((i >> 2) & 1)});
    std::mt19937 rng(42);
    for (int i = 0; i < n; i++)
        pts.push_back({rng() / 4294967296.0, rng() / 4294967296.0, rng() / 4294967296.0});

    TetMesh mesh = delaunay3d(pts);
    printTetStats("before", mesh, threshold);
    writeVTK(mesh, "output/tets_before.vtk", "radius_ratio", tetQualities(mesh));

    auto t0 = std::chrono::steady_clock::now();
    int flips = improveSlivers(mesh, threshold, 20);
    double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    printTetStats("after", mesh, threshold);
    std::cout << "flips " << flips << "\nseconds " << seconds << "\n"
              << "wrote output/tets_before.vtk and output/tets_after.vtk\n";
    writeVTK(mesh, "output/tets_after.vtk", "radius_ratio", tetQualities(mesh));
}

// Random points in the unit cube plus its 8 corners, then 3D Delaunay refinement (refine3d).
static void refine(double ratio, int n) {
    std::filesystem::create_directories("output");
    std::vector<Point3> pts;
    for (int i = 0; i < 8; i++) pts.push_back({double(i & 1), double((i >> 1) & 1), double((i >> 2) & 1)});
    std::mt19937 rng(42);
    for (int i = 0; i < n; i++)
        pts.push_back({rng() / 4294967296.0, rng() / 4294967296.0, rng() / 4294967296.0});

    auto worstRadiusEdge = [](const TetMesh& m) {
        double w = 0;
        for (const auto& t : m.tets)
            w = std::max(w, tetRadiusEdgeRatio(m.points[t.v0], m.points[t.v1], m.points[t.v2], m.points[t.v3]));
        return w;
    };

    TetMesh before = delaunay3d(pts);
    std::cout << "before_points " << before.points.size() << "\n"
              << "before_worst_radius_edge " << worstRadiusEdge(before) << "\n";
    printTetStats("before", before, 0.1);

    auto t0 = std::chrono::steady_clock::now();
    TetMesh mesh = refinedDelaunay3d(pts, ratio, 10000000);
    double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    std::cout << "after_points " << mesh.points.size() << "\n"
              << "after_worst_radius_edge " << worstRadiusEdge(mesh) << "\n";
    printTetStats("after", mesh, 0.1);
    std::cout << "seconds " << seconds << "\n"
              << "wrote output/refine.vtk\n";
    writeVTK(mesh, "output/refine.vtk", "radius_ratio", tetQualities(mesh));
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: meshkit_cli <config.cfg>\n"
                  << "       meshkit_cli demo\n"
                  << "       meshkit_cli tets [threshold] [points]\n"
                  << "       meshkit_cli refine [max_ratio] [points]\n"
                  << "       meshkit_cli plate [max_ratio] [hole_segments]\n";
        return 1;
    }
    try {
        std::string arg = argv[1];
        if (arg == "demo") demo();
        else if (arg == "tets") {
            double threshold = 0.1;
            int n = 300;
            try {
                if (argc > 2) threshold = std::stod(argv[2]);
                if (argc > 3) n = std::stoi(argv[3]);
            } catch (const std::exception&) {
                throw std::runtime_error("usage: meshkit_cli tets [threshold] [points] (both numbers)");
            }
            if (threshold <= 0 || threshold > 1) throw std::runtime_error("threshold must be in (0, 1]");
            if (n < 0) throw std::runtime_error("points must not be negative");
            tets(threshold, n);
        }
        else if (arg == "refine") {
            double ratio = 2.0;
            int n = 300;
            try {
                if (argc > 2) ratio = std::stod(argv[2]);
                if (argc > 3) n = std::stoi(argv[3]);
            } catch (const std::exception&) {
                throw std::runtime_error("usage: meshkit_cli refine [max_ratio] [points] (both numbers)");
            }
            if (!(ratio > 0)) throw std::runtime_error("max_ratio must be positive");
            if (n < 0) throw std::runtime_error("points must not be negative");
            refine(ratio, n);
        }
        else if (arg == "plate") {
            double ratio = std::sqrt(2.0);
            int n = 16;
            try {
                if (argc > 2) ratio = std::stod(argv[2]);
                if (argc > 3) n = std::stoi(argv[3]);
            } catch (const std::exception&) {
                throw std::runtime_error("usage: meshkit_cli plate [max_ratio] [hole_segments] (both numbers)");
            }
            if (ratio <= 0) throw std::runtime_error("max_ratio must be positive");
            if (n < 3) throw std::runtime_error("hole_segments must be at least 3");
            plate(ratio, n);
        }
        else runConfig(arg);
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
