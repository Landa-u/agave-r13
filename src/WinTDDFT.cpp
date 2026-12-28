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
#include <iostream>

#include <QtWidgets>

#include <Curve.h>
#include <TDDFT.h>   
#include <Math.h>
#include <Parameter.h>   
#include <QM.h>   
#include <Agave.h>
#include <Structure.h>
#include <System.h>
#include <Units.h>
#include <Viewer.h>
#include <WinTDDFT.h>   
#include <WinPlot.h>

using namespace std;

WinTDDFT::WinTDDFT( Agave *ix , QM *iqm)
      : QWidget( 0 )
{
  agv = ix;
  qm = iqm;
  timer = new QTimer(this);

  setWindowTitle( "TD-DFT" );
  tabWidget = new QTabWidget;

  setButton =  new QToolButton( this );  
  setButton->setText( "Setup" );
  connect( setButton,SIGNAL(clicked()),this,SLOT(Setup()));

  stepButton =  new QToolButton( this );  
  stepButton->setText( "Step" );
  stepButton->setEnabled(false);
  stepButton->setToolTip("TD-DFT linear-response propagation is not implemented in this baseline.");
  connect( stepButton,SIGNAL(clicked()),this,SLOT(Step()));

  QGridLayout *mainLayout = new QGridLayout;

  QToolButton *startButton =  new QToolButton( this );
  startButton->setText( "Start" ); 
  startButton->setEnabled(false);
  startButton->setToolTip("TD-DFT linear-response propagation is not implemented in this baseline.");
  connect(startButton,SIGNAL(clicked()), this,SLOT(Start())); 

  QToolButton *stopButton =  new QToolButton( this );
  stopButton->setText( "Stop" ); 
  connect(stopButton,SIGNAL(clicked()), this,SLOT(Stop())); 

  graphical = false;
  gbox = new QCheckBox( this );
  gbox->setText( QString("Graphical TD-DFT") ); 
  gbox->setEnabled(false);
  connect( gbox , SIGNAL( clicked() ) , this , SLOT( SetGraphical() ) );

  methodBox = new QComboBox;
  methodBox->addItem(QString("G0"));
  methodBox->addItem(QString("G0tAG0"));
  ChangeMethod( methodBox->currentText() );
  methodBox->setEnabled(false);
  connect(methodBox, SIGNAL(activated(const QString &)),
          this, SLOT(ChangeMethod(const QString &)));

  frame = new QWidget( 0 );
  tabWidget->addTab( frame , tr("TD-DFT Energy") );

  TDDFTPlotter = new Curve( this );
  TDDFTPlotter->resize( 300 , 200 ); 

  mainLayout->addWidget( tabWidget         , 1 , 0 , 5, 5 );
  mainLayout->addWidget( setButton         , 6 , 0 , 1, 1 );
  mainLayout->addWidget( stepButton        , 6 , 1 , 1, 1 );
  mainLayout->addWidget( startButton       , 6 , 2 , 1, 1 );
  mainLayout->addWidget( stopButton        , 6 , 3 , 1, 1 );
  mainLayout->addWidget( gbox              , 6 , 4 , 1, 1 );
  mainLayout->addWidget( methodBox         , 6 , 5 , 1, 1 );
  mainLayout->addWidget( TDDFTPlotter      , 9 , 0 , 6, 5 );
  setLayout( mainLayout );

  TDDFTListBox = new QListWidget;
  layout = new QVBoxLayout;
  layout->addWidget( TDDFTListBox );
  frame->setLayout( layout );
}

void WinTDDFT::Setup()
{
  TDDFTListBox->clear();
  TDDFTListBox->addItem("TD-DFT is an interface placeholder in this baseline: no Casida/LR kernel, excitation energies, oscillator strengths, or propagation are calculated.");
  QMessageBox::information(this,"TD-DFT status","TD-DFT is not operational in this baseline. Use RT-ADFT for the implemented real-time electronic route.");
}

void WinTDDFT::Step()
{
  qm->tddft->Step();

  energies.push_back( qm->tddft->Energy() );
  intensities.push_back( qm->tddft->Intensity() );

  int ncycle = energies.size();

  int i;
  char str[MAXSTR];
  i = ncycle - 1;
  sprintf( str,"%d: energy = %20.8f , intensity = %20.8f\n", 
      i, HartreeToeV(energies[i]), intensities[i]);
  TDDFTListBox->insertItem( 0, QString(str) );

  int top = 100000;

  int ll;
  if (ncycle>top) ll = ncycle - top;
  else ll = 0;
  double *cval;
  cval = new double[top];
  for (i=ll;i<ncycle;i++)
    cval[i-ll] = energies[i];
  double *eval;
  eval = new double[top];
  for (i=ll;i<ncycle;i++)
    eval[i-ll] = intensities[i];
  TDDFTPlotter->SetData( cval , eval ,  ncycle-ll );
  delete[] cval;
  delete[] eval;
  if (graphical) 
  {
    agv->winplot->SetupPlot();
    agv->winplot->RebuildLayers(true);
  }
  agv->viewer->Redraw();
  timer->start(40);
}

void WinTDDFT::Start()
{
  connect(timer,SIGNAL(timeout()),this,SLOT(Step()));
  Step();
}

void WinTDDFT::Stop()
{
  disconnect(timer,SIGNAL(timeout()), this,SLOT(Step()));
}

void WinTDDFT::SetGraphical( )
{ 
  if (graphical) graphical = false;
  else graphical = true;
}

void WinTDDFT::ChangeMethod( const QString &newmethod )
{
  qm->tddft->ChangeMethod( (newmethod.toLatin1()).data() );
}


#endif
