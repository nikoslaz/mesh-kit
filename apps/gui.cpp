#include <QApplication>
#include <QWidget>
#include <QLabel>
#include <QPushButton>
#include <QVBoxLayout>
#include <QFileDialog>
#include <QFileInfo>
#include <QtConcurrent>
#include <QFutureWatcher>
#include "stl.hpp"
#include "volume.hpp"
#include "quality.hpp"
#include "vtk_writer.hpp"

struct MeshResult {
    size_t points = 0;
    size_t tets   = 0;
    int    bad    = 0;
};

MeshResult runMesher(SurfaceMesh surface, double spacing) {        
    TetMesh mesh = meshVolume(surface, spacing);
    std::vector<double> q = tetQualities(mesh);

    MeshResult r;
    r.points = mesh.points.size();
    r.tets   = mesh.tets.size();
    for (double v : q) if (v < 0.1) ++r.bad;

    writeVTK(mesh, "output/gui_mesh.vtk", "radius_ratio", q);
    return r;
}

int main(int argc, char* argv[]) {
    QApplication app(argc, argv);          

    QWidget window;                        
    window.setWindowTitle("MeshKit");

    auto* label       = new QLabel("No mesh loaded");   
    auto* openButton  = new QPushButton("Select file");
    auto* meshButton  = new QPushButton("Mesh");
    auto* resetButton = new QPushButton("Reset");

    auto* layout = new QVBoxLayout;        
    layout->addWidget(label);
    layout->addWidget(openButton);
    layout->addWidget(meshButton);
    layout->addWidget(resetButton);
    window.setLayout(layout);              

    QString currentPath;

    // Open file
    QObject::connect(openButton, &QPushButton::clicked, [label, &window, &currentPath] {
        QString path = QFileDialog::getOpenFileName(
            &window, "Open STL", "", "STL files (*.stl *.STL)");

        if (path.isEmpty())
            return;

        currentPath = path;
        label->setText("Loaded: " + QFileInfo(currentPath).fileName());
    });

    auto* watcher = new QFutureWatcher<MeshResult>(&window);           

    QObject::connect(watcher, &QFutureWatcher<MeshResult>::finished,
                    [label, meshButton, watcher] {                     
        MeshResult r = watcher->result();
        label->setText(QString("%1 points, %2 tets, %3 bad tets")
                        .arg(r.points).arg(r.tets).arg(r.bad));
        meshButton->setEnabled(true);
    });

    // Mesh
    QObject::connect(meshButton, &QPushButton::clicked, [label, meshButton, watcher, &currentPath] {
        if (currentPath.isEmpty()) {
            label->setText("No file selected!");
            return;
        }

        SurfaceMesh surface = weld(readSTL(currentPath.toStdString()));  
        if (!isWatertight(surface)) {
            label->setText("Surface is not watertight, add another .stl file!");
            return;
        } 
        label->setText("Meshing...");
        meshButton->setEnabled(false);                                  
        watcher->setFuture(QtConcurrent::run(runMesher, surface, 1.0));
    });

    // Clear currentPath
    QObject::connect(resetButton, &QPushButton::clicked, [label, &currentPath] {
            currentPath.clear();
            label->setText("No mesh loaded");
        });


    window.show();
    return app.exec();                     
}