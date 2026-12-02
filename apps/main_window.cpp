#include "main_window.hpp"
#include <QLabel>
#include <QPushButton>
#include <QVBoxLayout>
#include <QFileDialog>
#include <QFileInfo>
#include <QtConcurrent>
#include "stl.hpp"
#include "volume.hpp"
#include "quality.hpp"
#include "vtk_writer.hpp"

static MeshResult runMesher(SurfaceMesh surface, double spacing) {        
    TetMesh mesh = meshVolume(surface, spacing);
    std::vector<double> q = tetQualities(mesh);

    MeshResult r;
    r.points = mesh.points.size();
    r.tets   = mesh.tets.size();
    for (double v : q) if (v < 0.1) ++r.bad;

    writeVTK(mesh, "output/gui_mesh.vtk", "radius_ratio", q);
    return r;
}

MainWindow::MainWindow(QWidget* parent) : QMainWindow(parent) {
    setWindowTitle("Meshkit");

    label_       = new QLabel("No mesh loaded");
    openButton_  = new QPushButton("Select file");
    meshButton_  = new QPushButton("Mesh");
    resetButton_ = new QPushButton("Reset");

    auto* central = new QWidget;
    auto* layout  = new QVBoxLayout(central);   // passing central = central->setLayout(layout)
    layout->addWidget(label_);
    layout->addWidget(openButton_);
    layout->addWidget(meshButton_);
    layout->addWidget(resetButton_);
    setCentralWidget(central);

    watcher_ = new QFutureWatcher<MeshResult>(this);   // the window is its parent

    connect(openButton_,  &QPushButton::clicked, this, &MainWindow::openFile);
    connect(meshButton_,  &QPushButton::clicked, this, &MainWindow::startMesh);
    connect(resetButton_, &QPushButton::clicked, this, &MainWindow::reset);
    connect(watcher_, &QFutureWatcher<MeshResult>::finished, this, &MainWindow::meshFinished);
}

void MainWindow::openFile()     {
    QString path = QFileDialog::getOpenFileName(this, "Open STL", "", "STL files (*.stl *.STL)");
    if (path.isEmpty()) return;
    currentPath_ = path;
    label_->setText("Loaded: " + QFileInfo(currentPath_).fileName());
}

void MainWindow::startMesh()    {
    if (currentPath_.isEmpty()) {
        label_->setText("No file selected!");
        return;
    }

    SurfaceMesh surface = weld(readSTL(currentPath_.toStdString()));  
    if (!isWatertight(surface)) {
        label_->setText("Surface is not watertight, add another .stl file!");
        return;
    } 
    label_->setText("Meshing...");
    setBusy(true);  
    watcher_->setFuture(QtConcurrent::run(runMesher, surface, 1.0));
}

void MainWindow::meshFinished() {
    MeshResult r = watcher_->result();
    label_->setText(QString("%1 points, %2 tets, %3 bad tets")
                    .arg(r.points).arg(r.tets).arg(r.bad));
    setBusy(false);
}

void MainWindow::reset()        {
    currentPath_.clear();
    label_->setText("No mesh loaded");
}

void MainWindow::setBusy(bool busy) {
    meshButton_->setEnabled(!busy);   
    openButton_->setEnabled(!busy);  
    resetButton_->setEnabled(!busy);
}