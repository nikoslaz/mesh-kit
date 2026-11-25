#include "smoothing.hpp"

static std::vector<std::vector<int>> colourClasses(const std::vector<std::set<int>>& nb) {
    std::vector<int> colour(nb.size(), -1);           

    for (std::size_t v = 0; v < nb.size(); v++) {
        // used[c] == 1 means "some neighbour of v already has colour c"
        // v has nb[v].size() neighbours, so it never needs a colour above that number
        std::vector<char> used(nb[v].size() + 1, 0);

        for (int w : nb[v]) {
            // if neighbour w already has a colour, and that colour is a valid
            // index into `used`, then mark it as used.
            if(colour[w] != -1 && static_cast<std::size_t>(colour[w]) < used.size()) {
                used[colour[w]] = 1;
            }
        }

        int c = 0;
        // increase c while used[c] is set (the first free colour)
        while (used[c]) c++;
        colour[v] = c;
    }

    int numColours = nb.empty() ? 0 : *std::max_element(colour.begin(), colour.end()) + 1;
    std::vector<std::vector<int>> classes(numColours);
    for (std::size_t v = 0; v < colour.size(); v++) {
        classes[colour[v]].push_back(static_cast<int>(v));
    }

    return classes;
}

// 3D guarded Laplacian smoothing
int laplacianSmooth3d(TetMesh& mesh, int iterations) {
    // moving vertices does not change the connectivity, so these are built once
    auto vt   = vertexTets(mesh);
    auto nb   = vertexNeighbours(mesh, vt);
    auto hull = hullVertices(mesh);
    auto classes = colourClasses(nb);

    int count = 0;
    for (int iter = 0; iter < iterations; iter++) {
        for (const auto& cls : classes) {
            #pragma omp parallel for reduction(+:count)
            for (std::size_t k = 0; k < cls.size(); k++) {
                int v = cls[k];
                if (hull[v]) continue;
                if (nb[v].empty()) continue;

                double sx = 0, sy = 0, sz = 0;
                for (int w : nb[v]) {
                    sx += mesh.points[w].x;
                    sy += mesh.points[w].y;
                    sz += mesh.points[w].z;
                }
                const double n = static_cast<double>(nb[v].size());
                Point3 target{sx / n, sy / n, sz / n};

                if (tryMoveVertex(mesh, static_cast<int>(v), target, vt[v])) count++;
            }
        }
    }

    return count;
}
