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

#ifndef AGV_WINRT_H
#define AGV_WINRT_H

#include <vector>

#include <QtGui>

#include <Parameter.h>
#include <GuiCriteria.h>
//Qt5 port
#include <QtWidgets/QToolButton>
#include <QComboBox>
#include <QVBoxLayout>
#include <QListWidget>
#include <QCheckBox>
#include <QDoubleSpinBox>
#include <QLabel>
#include <QFormLayout>

using namespace std;

class Agave;
class QM;
class Curve;

class WinRT : public QWidget
{
  Q_OBJECT

  public:
    WinRT( Agave*, QM* );

    Agave *agv;
    QM *qm;
    Curve* plotter;
    QWidget* results;   // pasos, curva y observable

  public slots:

    void SetGraphical(void);
    void Setup(void);
    void Step(void);
    void Start(void);
    void Stop(void);
    void SaveField(void);
    void SyncField(void);   // desde la sesion
    void RefreshCurve(void);
    void Propagate(void);
    void KickEdited(void);
    void SaveTrace(void);

  protected:

    QString Signature(void) const;   // parametros con los que se preparo
    QString Missing(void) const;     // requisitos que faltan
    QString prepared,kickLine;       // kickLine: RT_FIELD escrito desde kappa
    bool kappaTyped=false;
    double lastDt=0.0;
    QLabel *ready,*span,*kickNote;
    QComboBox *axisBox;
    QDoubleSpinBox *kappaBox;
    QToolButton *goScf,*startButton;
    QFormLayout *fieldForm;
    bool graphical;
    bool running;
    int completedSteps;

    vector<double> times;
    vector<double> energies;
    vector<double> dipolex;
    vector<double> dipoley;
    vector<double> dipolez;
    vector<double> fieldx;
    vector<double> fieldy;
    vector<double> fieldz;
    vector<double> particles;
    vector<int> innerIterations;

    QTimer* timer;
    QToolButton *setButton;
    QToolButton *stepButton;
    QCheckBox* gbox;
    QComboBox *fieldBox;
    QComboBox *observableBox;
    QDoubleSpinBox *field[6];   // ex ey ez, centro sigma omega
    GuiCriteria::Cells *cells;

    QListWidget *RTListBox;

};

#endif // AGV_WINRT_H

#endif
