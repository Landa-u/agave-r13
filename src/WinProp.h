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

#ifndef AGV_WINPROP_H
#define AGV_WINPROP_H

#include <atomic>
#include <vector>

#include <QtGui>

#include <Parameter.h>
//Qt5 port
#include <QtWidgets/QToolButton>
#include <QComboBox>
#include <QVBoxLayout>
#include <QListWidget>
#include <QTabWidget>
#include <QTreeWidget>
#include <QCheckBox>
#include <QTableWidget>
#include <QShowEvent>
#include <QFutureWatcher>
#include <TelemetrySnapshots.h>

using namespace std;

class Agave;
class QM;
class Curve;
class QSpinBox;
class QTableWidget;
class QLabel;
class QPushButton;

class GuiSection;
class WinAngular;
class WinProp : public QWidget
{
  Q_OBJECT

  public:
  void AddAngular(WinAngular*);
  GuiSection *energies,*correlation,*spatial;
    WinProp( Agave*, QM* );

    Agave *agv;
    QM *qm;

  signals:
    void mp2Progress(const MP2Snapshot&);   // Telemetry: one when the run starts, one when it ends
    void propagatorEvent(const QString& event,const QString& a,const QString& b);   // a G1PP run of the panel, as GuiPropagator::Tell says it
    void checkpointLoaded();   // an .agvchk was read into qm: Telemetry shows the propagator tables it carries

  public slots:

    void ChangeSpecies(const QString &);
    void ChangeSpin( const QString &);
    void ChangeOrbitalNumber( int );
    void ChangeProperty( const QString & );
    void ChangeTheory( const QString & );
    void UpdateEquation(void);
    void Evaluate(void);
    void StopEvaluate(void);
    void MP2Toggled(bool);
    void ChangeMP2Core(const QString&);
    void RunMP2(void);
    void CancelMP2(void);
    void MP2Finished(void);

  protected:

    void SetSpecies(const QString &, int*);
    void SetSpin( const QString &,int*);
    void SetOrbitalNumber( int,int* );

    // el propagador diagonal corre en su hilo
    void LockEvaluate(bool);
    void ShowBinding(double);
    void KeepBinding(void);
    QFutureWatcher<bool> *greenWatcher;
    std::atomic<bool> greenCancel{false};
    std::atomic<int> greenCycle{0};
    double greenValue=0.0,greenDw=0.0,greenResidual=0.0,greenZ=0.0,greenKoopmans=0.0;
    int greenCycles=0;
    QString greenTag;                     // orbital, espin y metodo de lo calculado
    QComboBox *specBox=nullptr,*spinBox=nullptr;
    QLabel *orbMark=nullptr;
    void SyncSelectors(void);             // especies presentes y marca HOMO/LUMO
    QTimer *greenClock;
    QElapsedTimer greenSince;
    QWidget *greenSelectors;
    QPushButton *greenStop;

    char theory[MAXSTR];
    char property[MAXSTR];

    int ida;
    QSpinBox *orbBox=nullptr;
    bool picked=false;   // el usuario eligio orbital
    void DefaultOrbitals(void);
    int spina;
    int typea;

    QToolButton *mp2Button;
    bool mp2SetU=false;
    QComboBox *mp2CoreBox;
    QLabel *mp2Status;
    QPushButton *mp2RunButton;
    QPushButton *mp2CancelButton;
    QFutureWatcher<bool> *mp2Watcher;
    QString mp2OutputBase;
    QComboBox *theoryBox;
    QTabWidget *tabWidget;
    QVBoxLayout *layout;
    QWidget* frame;
    QListWidget *SCFListBox=nullptr;
    QLabel *equationLabel=nullptr;
    QWidget *eqHost=nullptr;

    void showEvent(QShowEvent*);
    void SyncMP2FromModel(void);

};

#endif // AGV_WINPROP_H

#endif
