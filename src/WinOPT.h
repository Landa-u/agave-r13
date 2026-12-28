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

#ifndef AGV_WINOPT_H
#define AGV_WINOPT_H

#include <vector>

#include <QtGui>

#include <Parameter.h>
#include <TelemetrySnapshots.h>
#include <GuiCriteria.h>
//Qt5 port
#include <QtWidgets/QToolButton>
#include <QComboBox>
#include <QVBoxLayout>
#include <QCheckBox>
#include <QLabel>

using namespace std;

class Agave;
class QM;

class WinOPT : public QWidget
{
  Q_OBJECT

  public:
    WinOPT( Agave*, QM* );

    Agave *agv;
    QM *qm;
    QLabel* status;
    bool running;
    bool busy=false;   // un paso corre en otro hilo

  signals:
    void stepDone(const OptSnapshot&);
    void reset(void);
    void runStateChanged(bool);

  public slots:

    void SetGraphical(void);
    void Setup(void);
    void Step(void);
    void Start(void);
    void Stop(void);
    void ConfigureScan(const std::vector<size_t>& pick=std::vector<size_t>());   // pick: atoms prefilled in one row
    void SaveResults();
    void Refresh(void);

  protected:

    bool graphical;
    bool locked=false;
    int shown=-1;   // algoritmo cuyas filas se ven
    void Lock(bool on);

    GuiCriteria::Cells* cells;
    QTimer* timer;
    QCheckBox* gbox;

};

#endif // AGV_WINOPT_H

#endif
