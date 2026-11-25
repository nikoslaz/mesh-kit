#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <omp.h>
#include "delaunay.hpp"
#include "smoothing.hpp"

using Clock = std::chrono::steady_clock;
static double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }
template <class F> static double best(int reps, F f) {
    double b = 1e30;
    for (int r = 0; r < reps; r++) { auto t = Clock::now(); f(); b = std::min(b, since(t)); }
    return b;
}

int main(int argc, char** argv) {
    int n = argc > 1 ? std::atoi(argv[1]) : 1000000;
    std::mt19937 rng(1);
    std::vector<Point> p;
    for (int i = 0; i < n; i++) p.push_back({rng() / 4294967296.0, rng() / 4294967296.0});
    Mesh m = delaunay(p);
    std::printf("2D mesh: %zu points, %zu triangles\n\n", m.meshPoint.size(), m.meshTriangle.size());

    std::vector<int> threads;
    for (int t = 1; t < omp_get_num_procs(); t *= 2) threads.push_back(t);
    threads.push_back(omp_get_num_procs());

    std::printf("%-26s", "seconds (best of 3)");
    for (int th : threads) std::printf("  %2d thr", th);
    std::printf("   speedup@max\n");

    std::vector<double> bv, bn, one, six;
    for (int th : threads) {
        omp_set_num_threads(th);
        bv.push_back(best(3, [&] { volatile auto r = boundaryVertices(m).size(); (void)r; }));
        bn.push_back(best(3, [&] { volatile auto r = buildNeighbours(m).size(); (void)r; }));
        one.push_back(best(3, [&] { Mesh c = m; laplacianSmooth(c, 1); }));
        six.push_back(best(3, [&] { Mesh c = m; laplacianSmooth(c, 6); }));
    }
    auto row = [&](const char* name, const std::vector<double>& v) {
        std::printf("%-26s", name);
        for (double x : v) std::printf("  %7.4f", x);
        std::printf("   %.2fx\n", v.front() / v.back());
    };
    row("boundaryVertices (serial)", bv);
    row("buildNeighbours (serial)", bn);
    row("laplacianSmooth, 1 iter", one);
    row("laplacianSmooth, 6 iter", six);
    std::vector<double> pass;
    for (size_t k = 0; k < threads.size(); k++) pass.push_back((six[k] - one[k]) / 5.0);
    row("one smoothing pass", pass);
}
