/*
This file is part of Agave software.
*/
#if not defined(BATCH)
#ifndef AGV_WINANGULAR_H
#define AGV_WINANGULAR_H

#include <QWidget>
#include <QFutureWatcher>
#include <atomic>
#include <map>
#include <string>
#include <vector>
#include <StaticAnalysis.h>
#include <TelemetrySnapshots.h>

class Agave;
class QM;
class QDoubleSpinBox;
class QProgressBar;
class QTimer;
class QComboBox;
class QToolButton;
class QVBoxLayout;
class QLabel;
class QPushButton;

// Angular and spatial determinant observables deliberately live outside
// SCF, OPT and Properties.  The page consumes a converged SCF reference;
// it never enables MP2 merely to obtain a static observable.

class WinAngular : public QWidget
{
  Q_OBJECT
public:
  WinAngular(Agave*,QM*);
  ~WinAngular();

signals:
  void progressChanged(const AngularSnapshot&);

public slots:
  void Evaluate(void);
  void Cancel(void);
  void EvaluationFinished(void);
  void Save(void);
  void LoadedCheckpoint(void);   // the Radial tab shows the tables the archive carries

protected:
  void changeEvent(QEvent*) override;
  Agave *agv;
  QM *qm;
  void CheckRequirement(void);
  void Take(const std::vector<StaticObservable>&);
  void Render(void);   // grupos de la particula elegida
  std::map<std::string,StaticObservable> values;
  std::vector<StaticOrbitalRow> orbitals;
  double tolerance=1.0e-5;   // la de la corrida
  QProgressBar *progress;
  QLabel *convergence;
  QTimer *ticker;
  QWidget *radial;   // GuiRadial
  QLabel *status,*requirement,*parameters;
  QComboBox *pick;
  QWidget *groups=nullptr;
  QToolButton *verdict;
  QVBoxLayout *distance,*shape,*density,*kinetic,*momentum,*deformation,*trust,*shapeClusters;
  QPushButton *runButton;
  QPushButton *cancelButton;
  QPushButton *saveButton;
  QFutureWatcher<bool> *watcher;
  StaticReport *pendingReport;
  std::atomic<bool> cancelRequested;
  std::atomic<int> stage; // 0 idle, 1 main grid, 2 independent check grid
};

#endif
#endif
