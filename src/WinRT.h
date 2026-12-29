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

#include <thread>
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
#include <QSpinBox>
#include <QFormLayout>

using namespace std;

class Agave;
class QM;
class RtResults;

class WinRT : public QWidget
{
  Q_OBJECT

  public:
    WinRT( Agave*, QM* );
    ~WinRT();

    Agave *agv;
    QM *qm;
    RtResults *results;   // Observatory la pone en Telemetry
    QDoubleSpinBox *dampBox;

  public slots:

    void Setup(void);
    void Step(void);
    void Stop(void);
    void SaveField(void);
    void SyncField(void);   // desde la sesion
    void Propagate(void);
    void KickEdited(void);
    void DeltaArrow(void);
    void Lock(bool);
    void SaveTrace(void);

  protected:

    // cada preparacion o paso corre en su hilo; la ventana solo recoge el resultado
    void Prepare(int next);       // next: 0 nada, 1 un paso, 2 propagar
    void Launch(bool setup);
    void Done(bool setup,bool ok);
    void Prepared(bool ok);
    void Stepped(bool ok);
    std::thread worker;
    bool inFlight=false,propagating=false;
    int after=0;
    QToolButton *saveButton;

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
    QSpinBox *refreshBox;
    QCheckBox *deltaCheck;
    double deltaMax=0.0;
    bool running;
    int completedSteps;

    QTimer* timer;
    QToolButton *setButton;
    QToolButton *stepButton;
    QComboBox *fieldBox;
    QDoubleSpinBox *field[6];   // ex ey ez, centro sigma omega
    GuiCriteria::Cells *cells;


};

#endif // AGV_WINRT_H

#endif
