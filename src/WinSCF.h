/*
This file is part of Agave software.

    Agave is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, version 3 of the License.

    Agave is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Agave.  If not, see <http://www.gnu.org/licenses/>.

Cite as follows:

R. Flores-Moreno, Agave 2, Guadalajara Jal. (2026)
*/
#if not defined(BATCH)

#ifndef AGV_WINSCF_H
#define AGV_WINSCF_H

#include <vector>

#include <QtGui>
//Qt5 port
#include <QVBoxLayout>
#include <QToolButton>
#include <QCheckBox>
#include <SCFWorker.h>
#include <GuiCriteria.h>
using namespace std;

class QComboBox;
class QLabel;
class QDoubleSpinBox;
class QDialog;
class QButtonGroup;
class QSpinBox;

class Agave;
class QM;
class QThread;

class WinSCF : public QWidget
{
  Q_OBJECT

  public:
    WinSCF( Agave*, QM* );
    ~WinSCF();

    Agave *agv;
    QM *qm;

    void Enabled( bool );

    // True while an SCF run owns qm->scf on the worker thread.
    bool Running(void) const { return running; }

  public slots:

    void Go(void);
    void Setup(void);
    void Step(void);
    void Start(void);
    void Stop(void);
    void ChangeMethod( const QString & );
    void ApplyMermin(void);
    void SaveResults(void);
    void ResetForNewGeometry(void);
    void LoadedCheckpoint(void);
    void OpenTheoryDialog(void);
    void Pause(bool);
    // controles y filas visibles segun el modelo vivo
    void Sync(void);

  signals:
    void runStateChanged(bool running);
    void snapshotAccepted(SCFSnapshotPtr);   // Already filtered by run id.
    void historyCleared(void);
    void layersUpdated(const QString&);

  private slots:
    void OnSnapshot(SCFSnapshotPtr);
    void OnRunFinished(int,int);
    void FlushView(void);
    void ShutdownWorker(void);

  protected:

    // Background SCF (Phase 1): the engine runs on workerThread; the GUI
    // consumes immutable snapshots and never reads qm->scf during a run.
    QThread *workerThread;
    SCFWorker *worker;
    int run_id;
    bool running;
    bool refresh_pending;
    SCFSnapshotPtr latest;

    bool PrepareRun(void);
    void LaunchRun(int max_steps);
    void StopAndWait(void);
    void SetRunningUI(bool);

    vector<double> energies;
    GuiCriteria::Cells *cells;
    QToolButton *merminButton[2];   // no, si
    QWidget *merminBox;
    QLabel *merminNote;
    QButtonGroup *stability;
    QSpinBox *stabilityEvery;
    QLabel *protonNote;
    QDoubleSpinBox *temperature,*mu[2];
    QComboBox *ensemble,*spinConstraint,*methodBox;
    class QSpinBox *layerEvery;
    QDialog *convergence,*certification;
    std::vector<QWidget*> gHead;    // titulo del bloque de la matriz g
    QDialog *CriteriaDialog(const QString& title,const char *name,const std::vector<std::pair<QString,int> >& groups);

    QToolButton *setButton;
    QToolButton *stepButton;
    QToolButton *startButton;
    QToolButton *stopButton;
    QToolButton *goButton;
    QToolButton *pauseButton;
    QToolButton *saveButton;
    QToolButton *convergenceButton;
    QToolButton *certificationButton;
    QToolButton *theoryButton;
    QLabel *statusLabel;

};

#endif // AGV_WINSCF_H

#endif
