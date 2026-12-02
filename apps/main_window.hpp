#ifndef MAIN_WINDOW_HPP
#define MAIN_WINDOW_HPP

#include <QMainWindow>
#include <QFutureWatcher>
#include <QString>

#include <QMainWindow>
#include <QFutureWatcher>
#include <QString>

class QLabel;          
class QPushButton;

struct MeshResult {
    size_t points = 0;
    size_t tets   = 0;
    int    bad    = 0;
};

class MainWindow : public QMainWindow {
    Q_OBJECT
public:
    explicit MainWindow(QWidget* parent = nullptr);

private slots:
    void openFile();
    void startMesh();
    void meshFinished();
    void reset();

private:
    void setBusy(bool busy);                    

    QLabel*      label_       = nullptr;        
    QPushButton* openButton_  = nullptr;
    QPushButton* meshButton_  = nullptr;
    QPushButton* resetButton_ = nullptr;
    QFutureWatcher<MeshResult>* watcher_ = nullptr;
    QString      currentPath_;
};

#endif