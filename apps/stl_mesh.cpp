// Fills a closed STL surface with tetrahedra and writes a VTK file for ParaView.
// usage: meshkit_stl input.stl output.vtk [spacing] [improve]
// "improve" runs sliver removal (flips + smoothing) on the result.
#include "stl.hpp"
#include "quality.hpp"
#include "volume.hpp"
#include "vtk_writer.hpp"
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "usage: meshkit_stl input.stl output.vtk [spacing] [improve]\n";
        return 1;
    }
    double spacing = (argc > 3) ? std::stod(argv[3]) : 3.0;
    bool improve = (argc > 4) && std::string(argv[4]) == "improve";

    SurfaceMesh surface = weld(readSTL(argv[1]));
    std::cout << "surface: " << surface.points.size() << " points, "
              << surface.faces.size() << " faces\n";

    TetMesh mesh = meshVolume(surface, spacing);
    std::cout << "volume:  " << mesh.points.size() << " points, "
              << mesh.tets.size() << " tets\n";

    // bad tets: radius ratio 3r/R below 0.1 (1 = regular, 0 = flat)
    auto countBad = [&]() {
        int bad = 0;
        for (double v : tetQualities(mesh)) if (v < 0.1) ++bad;
        return bad;
    };

    int before = countBad();
    std::cout << "quality: " << before << " tets with radius ratio < 0.1\n";

    if (improve) {
        improveSlivers(mesh, 0.1, 3);   // flips + smoothing, 3 rounds; boundary faces are kept
        std::cout << "improve: bad tets " << before << " -> " << countBad()
                  << ", " << mesh.tets.size() << " tets\n";
    }

    // colour by tet quality, like the other screenshots (computed after improving)
    std::vector<double> q = tetQualities(mesh);
    writeVTK(mesh, argv[2], "radius_ratio", q);
    std::cout << "wrote " << argv[2] << "\n";
    return 0;
}
