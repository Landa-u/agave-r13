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
#include <fstream>
#include <iomanip>

#include <Global.h>   
#include <QM.h>   
#include <Agave.h>   
#include <System.h>   
#include <WinAngular.h>
#include <WinOPT.h>
#include <WinProp.h>
#include <WinADPT.h>
#include <WinFreq.h>
#include <WinQM.h>   
#include <WinRT.h>
#include <WinSCF.h>
#include <WinSpecies.h>
#include <WinTDDFT.h>
#include <GuiCriteria.h>
#include <GuiMD.h>
#include <QTabBar>
#include <QTabWidget>

namespace {
// la altura sigue a la pagina visible, no a la mas alta
class FitTabs : public QTabWidget
{
public:
  bool hasHeightForWidth() const override { return true; }
  bool event(QEvent* e) override { if (e->type()==QEvent::LayoutRequest) updateGeometry(); return QTabWidget::event(e); }
  int heightForWidth(int w) const override {
    QWidget *p=currentWidget();
    if (!p) return QTabWidget::heightForWidth(w);
    const int h=p->hasHeightForWidth()?p->heightForWidth(w):p->sizeHint().height();
    return h+tabBar()->sizeHint().height()+4; }
  QSize sizeHint() const override { return QSize(QTabWidget::sizeHint().width(),heightForWidth(width())); }
  QSize minimumSizeHint() const override { return QSize(QTabWidget::minimumSizeHint().width(),heightForWidth(width())); }
};
}

using namespace std;

WinQM::WinQM(Agave* ix,System* isys)
     : QWidget( 0 )
{
  agv = ix;
  sys = isys;
  qm = agv->qm;
  winscf = 0;

  QGridLayout *mainLayout = new QGridLayout;

  tabSpecies = new QTabWidget;
  tabWidget = new FitTabs;

  pbc = false;
  pbcbox = new QCheckBox( this );
  pbcbox->setText( QString("PBC") ); 
  pbcbox->hide();   // pbc sin terminar: no se ofrece
  connect(pbcbox,SIGNAL(clicked()),this,SLOT(SetPBC()));


  mainLayout->addWidget( tabSpecies ,      1 , 0 , 1 , 4);
  // PROTON keeps its established global-basis controls in its own tab.
  // Geometry-centred quantum H selection belongs only to the HYDROGEN tab.
  // Do not expose the deprecated FIXED_PROTON_H compatibility route here:
  // it remains readable from historical checkpoints and batch inputs only.
  mainLayout->addWidget( pbcbox     ,      2 , 0 , 1 , 1);
  mainLayout->addWidget( tabWidget  ,      3 , 0 , 1 , 4);

  setLayout( mainLayout );

  tabSpecies->clear();
  winelectron = new WinSpecies(qm,ELECTRON);
  tabSpecies->addTab( winelectron , QString("ELECTRON") );
  winpositron = new WinSpecies(qm,POSITRON);
  tabSpecies->addTab( winpositron , QString("POSITRON") );
  winhydrogen = new WinSpecies(qm,HYDROGEN);
  tabSpecies->addTab( winhydrogen , QString("HYDROGEN") );
  winproton = new WinSpecies(qm,PROTON);
  tabSpecies->addTab( winproton , QString("PROTON") );

  tabWidget->clear(); tabWidget->setObjectName("MethodTabs");
  winscf = new WinSCF( agv , qm );
  tabWidget->addTab( winscf , QString("SCF") );
  winopt = new WinOPT( agv , qm );
  tabWidget->addTab( winopt , QString("OPT") );
  winmd = new GuiMD( agv , this );
  tabWidget->addTab( winmd , QString("MD") );
  winangular = new WinAngular( agv , qm );
  winprop = new WinProp( agv , qm );
  winprop->AddAngular( winangular );
  tabWidget->addTab( winprop , QString("Properties") );
  tabWidget->addTab( GuiCriteria::PostSCF( agv ) , QString("Post-SCF") );
  winadpt = new WinADPT( agv , qm );
  tabWidget->addTab( winadpt , QString("ADPT") );
  winfreq = new WinFreq( agv , qm );
  tabWidget->addTab( winfreq , QString("Frequencies") );
  winrt = new WinRT( agv , qm );
  tabWidget->addTab( winrt , QString("RT-ADFT") );
  wintddft = new WinTDDFT( agv , qm );
  tabWidget->addTab( wintddft , QString("TD-DFT") );

  connect(tabWidget,&QTabWidget::currentChanged,this,[this](){ tabWidget->updateGeometry(); });

  setWindowTitle( "Run calculation" );
  hide();
}

void WinQM::SetPBC( )
{ 
  if (pbc) pbc = false;
  else pbc = true;

  qm->SetPBC(pbc);
}

void WinQM::SetTaskMode(QWidget *activePage,bool running)
{
  taskRunning=running;
  GuiCriteria::Cells::LockAll(running);
  tabSpecies->setEnabled(!running);
  pbcbox->setEnabled(!running);
  for (int i=0;i<tabWidget->count();++i)
  {
    QWidget *page=tabWidget->widget(i);
    if (page!=activePage && !(activePage && page->isAncestorOf(activePage))) page->setEnabled(!running);
  }
  emit taskModeChanged(running);
}
#endif
