// Fills a closed STL surface with tetrahedra and writes a VTK file for ParaView.
// usage: meshkit_stl input.stl output.vtk [spacing]
#include "stl.hpp"
#include "quality.hpp"
#include "volume.hpp"
#include "vtk_writer.hpp"
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "usage: meshkit_stl input.stl output.vtk [spacing]\n";
        return 1;
    }
    double spacing = (argc > 3) ? std::stod(argv[3]) : 3.0;

    SurfaceMesh surface = weld(readSTL(argv[1]));
    std::cout << "surface: " << surface.points.size() << " points, "
              << surface.faces.size() << " faces\n";

    TetMesh mesh = meshVolume(surface, spacing);
    std::cout << "volume:  " << mesh.points.size() << " points, "
              << mesh.tets.size() << " tets\n";

    // colour by tet quality, like the other screenshots: radius ratio 3r/R, 1 = regular, 0 = flat
    std::vector<double> q = tetQualities(mesh);
    int bad = 0;
    for (double v : q) if (v < 0.1) ++bad;
    std::cout << "quality: " << bad << " tets with radius ratio < 0.1\n";

    writeVTK(mesh, argv[2], "radius_ratio", q);
    std::cout << "wrote " << argv[2] << "\n";
    return 0;
}
