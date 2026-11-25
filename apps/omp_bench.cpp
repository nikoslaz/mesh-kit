#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <omp.h>
#include "delaunay.hpp"
#include "delaunay3d.hpp"
#include "quality.hpp"
#include "smoothing.hpp"

using Clock = std::chrono::steady_clock;
static double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }

template <class F> static double best(int reps, F f) {
    double b = 1e30;
    for (int r = 0; r < reps; r++) { auto t = Clock::now(); f(); b = std::min(b, since(t)); }
    return b;
}

int main(int argc, char** argv) {
    int n3 = argc > 1 ? std::atoi(argv[1]) : 200000;   // 3D points
    int n2 = argc > 2 ? std::atoi(argv[2]) : 1000000;  // 2D points
    std::mt19937 rng(1);
    auto u = [&] { return rng() / 4294967296.0; };

    std::vector<Point3> p3; for (int i = 0; i < n3; i++) p3.push_back({u(), u(), u()});
    std::vector<Point>  p2; for (int i = 0; i < n2; i++) p2.push_back({u(), u()});

    auto t = Clock::now();
    TetMesh tm = delaunay3d(p3);
    std::printf("3D mesh: %zu points, %zu tets (built in %.1fs, serial)\n", tm.points.size(), tm.tets.size(), since(t));
    t = Clock::now();
    Mesh m2 = delaunay(p2);
    std::printf("2D mesh: %zu points, %zu triangles (built in %.1fs, serial)\n\n", m2.meshPoint.size(), m2.meshTriangle.size(), since(t));

    auto vt = vertexTets(tm);
    std::vector<int> threads;
    for (int t = 1; t < omp_get_num_procs(); t *= 2) threads.push_back(t);
    threads.push_back(omp_get_num_procs());
    const int K = (int)threads.size();
    std::printf("%-18s", "seconds (best of 5)");
    for (int th : threads) std::printf("  %2d thr", th);
    std::printf("   speedup@max\n");

    const char* names[] = {"minAngles 2D", "tetQualities", "findSlivers", "vertexNeighbours", "laplacianSmooth 2D", "laplacianSmooth3d x5"};
    std::vector<std::vector<double>> res(6, std::vector<double>(K));
    for (int k = 0; k < K; k++) {
        omp_set_num_threads(threads[k]);
        res[0][k] = best(5, [&] { volatile auto r = minAngles(m2).size(); (void)r; });
        res[1][k] = best(5, [&] { volatile auto r = tetQualities(tm).size(); (void)r; });
        res[2][k] = best(5, [&] { volatile auto r = findSlivers(tm, 0.3).size(); (void)r; });
        res[3][k] = best(3, [&] { volatile auto r = vertexNeighbours(tm, vt).size(); (void)r; });
        res[4][k] = best(3, [&] { Mesh c = m2; laplacianSmooth(c, 5); });
        res[5][k] = best(2, [&] { TetMesh c = tm; laplacianSmooth3d(c, 5); });   // includes the serial setup + colouring
    }
    for (int i = 0; i < 6; i++) {
        std::printf("%-18s", names[i]);
        for (int k = 0; k < K; k++) std::printf("  %7.4f", res[i][k]);
        std::printf("   %.2fx\n", res[i][0] / res[i][K-1]);
    }
}
