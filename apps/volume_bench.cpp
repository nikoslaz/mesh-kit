// Benchmark for meshVolume (STL -> tets) with OpenMP: time vs thread count.
// usage: meshkit_volume_bench input.stl [spacing ...]
// Also times delaunay3d alone on the same points: that part is serial,
// so it is the floor the OpenMP speed-up cannot go below.
#include "delaunay3d.hpp"
#include "stl.hpp"
#include "volume.hpp"
#include <omp.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>

static double seconds(auto f) {
    double best = 1e30;
    for (int rep = 0; rep < 3; rep++) {          // best of 3
        auto t0 = std::chrono::steady_clock::now();
        f();
        auto t1 = std::chrono::steady_clock::now();
        best = std::min(best, std::chrono::duration<double>(t1 - t0).count());
    }
    return best;
}

static bool sameMesh(const TetMesh& a, const TetMesh& b) {
    if (a.points.size() != b.points.size() || a.tets.size() != b.tets.size()) return false;
    for (std::size_t i = 0; i < a.tets.size(); i++) {
        const Tet& s = a.tets[i];
        const Tet& t = b.tets[i];
        if (s.v0 != t.v0 || s.v1 != t.v1 || s.v2 != t.v2 || s.v3 != t.v3) return false;
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: meshkit_volume_bench input.stl [spacing ...]\n");
        return 1;
    }
    SurfaceMesh surface = weld(readSTL(argv[1]));
    std::vector<double> spacings;
    for (int i = 2; i < argc; i++) spacings.push_back(std::stod(argv[i]));
    if (spacings.empty()) spacings = {1.0, 0.7};

    int maxThreads = omp_get_max_threads();
    std::vector<int> threads;
    for (int t = 1; t <= maxThreads; t *= 2) threads.push_back(t);
    if (threads.back() != maxThreads) threads.push_back(maxThreads);

    std::printf("%s: %zu faces, up to %d threads\n\n", argv[1], surface.faces.size(), maxThreads);
    std::printf("| spacing | tets | threads | meshVolume (s) | speed-up | delaunay3d alone (s) | same result |\n");
    std::printf("|---|---|---|---|---|---|---|\n");

    for (double sp : spacings) {
        omp_set_num_threads(1);
        TetMesh ref = meshVolume(surface, sp);
        double tDel = seconds([&] { delaunay3d(ref.points); });
        double t1 = 0;
        for (int t : threads) {
            omp_set_num_threads(t);
            TetMesh m;
            double tt = seconds([&] { m = meshVolume(surface, sp); });
            if (t == 1) t1 = tt;
            std::printf("| %.2f | %zu | %d | %.3f | %.2fx | %.3f | %s |\n",
                        sp, m.tets.size(), t, tt, t1 / tt, tDel, sameMesh(m, ref) ? "yes" : "NO");
        }
    }
    return 0;
}
