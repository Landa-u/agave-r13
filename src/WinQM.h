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

#ifndef AGV_WINQM_H
#define AGV_WINQM_H

#include <QtGui>

#include <Parameter.h>
//Qt5 port
#include <QtWidgets/QToolButton>
#include <QCheckBox>

class QTabWidget;

class System;
class Agave;
class QM;
class WinAngular;
class WinADPT;
class WinFreq;
class WinOPT;
class GuiMD;
class WinProp;
class WinRT;
class WinSCF;
class WinSpecies;
class WinTDDFT;

class WinQM : public QWidget 
{
  Q_OBJECT

  public:

    WinQM(Agave*,System*);

    Agave *agv;
    WinAngular *winangular;
    WinADPT *winadpt;
    WinFreq *winfreq;
    WinOPT *winopt;
    GuiMD *winmd;
    WinSCF *winscf;
    WinProp *winprop;
    WinRT *winrt;
    bool taskRunning=false;
    WinSpecies *winelectron;
    WinSpecies *winhydrogen;
    WinSpecies *winpositron;
    WinSpecies *winproton;
    WinTDDFT *wintddft;
    //WinSpecies *winm;
    //WinSpecies *wino;
    QM *qm;

    // Keep the viewer and navigation responsive while one scientific page
    // owns the immutable calculation state.  Other calculator editors are
    // disabled to prevent a geometry/reference race.
    void SetTaskMode(QWidget *activePage,bool running);
    bool TaskRunning() const { return taskRunning; }
    // Species pages (ELECTRON/POSITRON/HYDROGEN/PROTON); the Observatory
    // shell re-hosts this widget in its Input Builder.
    QTabWidget *SpeciesTabs(void) const { return tabSpecies; }
    // Calculation pages (SCF/OPT/Angular/Properties/...) and PBC, re-hosted likewise.
    QTabWidget *CalculationTabs(void) const { return tabWidget; }
    QCheckBox *PBCBox(void) const { return pbcbox; }


  signals:
    // Emitted by SetTaskMode: any page (SCF, MP2, Angular) started/stopped a task.
    void taskModeChanged(bool running);

  public slots:
    void SetPBC(void);
 
  protected:

    System* sys;
    bool pbc;

    // QToolButton *stepButton;

    QTabWidget *tabWidget;
    QTabWidget *tabSpecies;
    QCheckBox* pbcbox;
};

#endif // AGV_WINQM_H

#endif
