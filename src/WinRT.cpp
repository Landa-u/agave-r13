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
#include <iomanip>
#include <fstream>

#include <QtWidgets>

#include <Curve.h>
#include <GuiInput.h>
#include <GuiReflow.h>
#include <QM.h>
#include <SCF.h>
#include <Agave.h>
#include <RTADFT.h>
#include <Species.h>
#include <System.h>
#include <Units.h>   
#include <Viewer.h>   
#include <WinPlot.h>
#include <WinRT.h>   

using namespace std;

WinRT::WinRT( Agave *ix , QM *iqm)
     : QWidget( 0 )
{
  agv = ix;
  qm = iqm;
  timer = new QTimer(this);
  connect(timer,SIGNAL(timeout()),this,SLOT(Step()));
  running=false;
  completedSteps=0;

  setWindowTitle( "RT-ADFT" );
  setButton =  new QToolButton( this );  
  setButton->setText( "Setup" ); setButton->setObjectName("RtSetup");
  connect( setButton,SIGNAL(clicked()),this,SLOT(Setup()));

  stepButton =  new QToolButton( this );  
  stepButton->setText( "Step" ); stepButton->setObjectName("RtStep");
  connect( stepButton,SIGNAL(clicked()),this,SLOT(Step()));

  QToolButton *startButton =  new QToolButton( this );
  startButton->setText( "Start" ); startButton->setObjectName("RtStart"); 
  connect(startButton,SIGNAL(clicked()), this,SLOT(Start())); 

  QToolButton *stopButton =  new QToolButton( this );
  stopButton->setText( "Stop" ); stopButton->setObjectName("RtStop"); 
  connect(stopButton,SIGNAL(clicked()), this,SLOT(Stop())); 

  QToolButton *saveButton = new QToolButton(this);
  saveButton->setText(tr("Save results")); saveButton->setObjectName("RtSave");
  connect(saveButton,SIGNAL(clicked()),this,SLOT(SaveTrace()));

  graphical = false;
  gbox = new QCheckBox( this );
  gbox->setText( tr("Graphical RT") ); 
  connect( gbox , SIGNAL( clicked() ) , this , SLOT( SetGraphical() ) );

  plotter = new Curve( this ); plotter->setObjectName("RTPlot");
  plotter->setMinimumHeight(220);
  plotter->setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Expanding);
  plotter->SetLabels("RT-ADFT induced dipole","Time / as","Delta dipole / a.u.");

  RTListBox = new QListWidget(this); RTListBox->setObjectName("RTSteps");
  observableBox=new QComboBox(this); observableBox->setObjectName("RTObservable");
  observableBox->addItems(QStringList() << "Induced dipole X" << "Induced dipole Y"
                           << "Induced dipole Z" << "Total energy" << "Field X"
                           << "Field Y" << "Field Z" << "Particle number");
  const auto text=[this](const QString& s,const char *name){ QLabel *l=new QLabel(s,this); l->setObjectName(name); l->setWordWrap(true); return l; };
  QVBoxLayout *main=new QVBoxLayout(this);
  main->addWidget(text(tr("Propagator: MAGNUS2 midpoint predictor-corrector"),"MetricCaption"));
  cells=new GuiCriteria::Cells(agv,this,nullptr);
  cells->Block(tr("PROPAGATION"),"RT",GuiCriteria::Method,main);
  cells->Block(tr("CONVERGENCE (inner loop)"),"RT",GuiCriteria::Convergence,main);
  main->addWidget(text(tr("FIELD"),"SectionHeader"));
  QFormLayout *form=new QFormLayout; form->setRowWrapPolicy(QFormLayout::WrapLongRows); main->addLayout(form);
  fieldBox=new QComboBox(this); fieldBox->setObjectName("RtField"); fieldBox->setToolTip("RT_FIELD");
  fieldBox->addItems(QStringList() << "NONE" << "KICK" << "GAUSSIAN"); form->addRow(tr("Field"),fieldBox);
  const struct { const char *name,*label; double low,high,value; int decimals; const char *suffix; } f[6]={
    {"RtEx","Ex",-10,10,0,8," a.u."},{"RtEy","Ey",-10,10,0,8," a.u."},{"RtEz","Ez",-10,10,0,8," a.u."},
    {"RtCenter",QT_TR_NOOP("Gaussian center"),0,1e6,10,4," as"},{"RtSigma",QT_TR_NOOP("Gaussian sigma"),1e-6,1e6,2,4," as"},
    {"RtOmega",QT_TR_NOOP("Gaussian omega"),0,1e4,0.1,8," a.u."}};
  for (int i=0;i<6;i++)
  {
    QDoubleSpinBox *b=field[i]=new QDoubleSpinBox(this); b->setObjectName(f[i].name); b->setToolTip("RT_FIELD");
    b->setDecimals(f[i].decimals); b->setRange(f[i].low,f[i].high); b->setValue(f[i].value); b->setSuffix(f[i].suffix); b->setKeyboardTracking(false);
    if (i<3) b->setSingleStep(0.0001);
    form->addRow(tr(f[i].label),b);
    connect(b,QOverload<double>::of(&QDoubleSpinBox::valueChanged),this,&WinRT::SaveField);
  }
  connect(fieldBox,QOverload<int>::of(&QComboBox::activated),this,&WinRT::SaveField);
  main->addWidget(text(tr("CERTIFICATION"),"SectionHeader"));
  main->addWidget(text(tr("Current RT scope: electronic ADFT only. A certified stationary reference is required (SCF tab)."),"MetricCaption"));
  Reflow *buttons=new Reflow; main->addLayout(buttons);
  for (QWidget *w:{(QWidget*)setButton,(QWidget*)stepButton,(QWidget*)startButton,(QWidget*)stopButton,(QWidget*)gbox}) buttons->addWidget(w,0);
  results=new QWidget(this); results->hide();   // Observatory la pone en Telemetry
  { QVBoxLayout *col=new QVBoxLayout(results);
    QFormLayout *plot=new QFormLayout; plot->addRow(tr("Plot observable"),observableBox); col->addLayout(plot);
    col->addWidget(plotter,3); col->addWidget(RTListBox,2); }
  main->addWidget(saveButton,0,Qt::AlignLeft);
  main->addStretch(1);
  connect(observableBox,SIGNAL(currentIndexChanged(int)),this,SLOT(RefreshCurve()));
  QTimer *live=new QTimer(this); live->start(800);
  connect(live,&QTimer::timeout,this,&WinRT::SyncField);
  SyncField();
}

// un numero de la sesion, o el de fabrica
static double Number(const char *key,double def)
{
  const string v=GuiInput::Remembered(key); return v.empty()?def:atof(v.c_str());
}

// RT_FIELD: tipo, Ex Ey Ez y, si es gaussiano, centro sigma omega
void WinRT::SaveField()
{
  const QString type=fieldBox->currentText();
  QString line=type;
  for (int i=0;i<(type=="GAUSSIAN"?6:3);i++) line+=" "+QString::number(field[i]->value(),'g',10);
  GuiInput::Remember("RT_FIELD",type=="NONE"?string():line.toStdString());
  SyncField();
}

void WinRT::SyncField()
{
  const QStringList t=QString::fromStdString(GuiInput::Remembered("RT_FIELD")).split(' ',Qt::SkipEmptyParts);
  const QString type=t.isEmpty()?QString("NONE"):t[0].toUpper();
  { QSignalBlocker b(fieldBox); fieldBox->setCurrentText(type); }
  for (int i=0;i<6;i++)
  {
    QSignalBlocker b(field[i]);
    if (i+1<t.size() && !field[i]->hasFocus()) field[i]->setValue(t[i+1].toDouble());
    field[i]->setEnabled(type=="GAUSSIAN" || (type=="KICK" && i<3));
  }
}

void WinRT::Setup()
{
  Stop();
  qm->PrepareForRT();
  if (!qm->rtadft)
  {
    QMessageBox::warning(this,"RT-ADFT",tr("RT-ADFT needs a converged ADFT SCF (DFT / ADFT). Run it first."));
    return;
  }
  SyncField();
  qm->rtadft->SetTimeStepAttoseconds(Number("RT_TIMESTEP_AS",0.1));
  qm->rtadft->SetInnerMaxIterations(int(Number("RT_INNER_MAX",50)));
  qm->rtadft->SetFockTolerance(Number("RT_FOCK_TOLERANCE",1.0e-8));
  qm->rtadft->SetEnergyTolerance(Number("RT_ENERGY_TOLERANCE",1.0e-7));
  if (fieldBox->currentText()=="KICK")
    qm->rtadft->SetFieldKick(field[0]->value(),field[1]->value(),field[2]->value());
  else if (fieldBox->currentText()=="GAUSSIAN")
    qm->rtadft->SetFieldGaussian(field[0]->value(),field[1]->value(),field[2]->value(),
                                 field[3]->value(),field[4]->value(),field[5]->value());
  else qm->rtadft->SetFieldNone();
  if (!qm->rtadft->Setup())
  {
    QMessageBox::warning(this,"RT-ADFT",tr("RT setup failed. It needs a certified electronic ADFT state; after a propagation, run the SCF again."));
    return;
  }
  GuiInput::Remember("RTADFT","ON");   // el .inp guardado tambien propaga
  times.clear(); energies.clear(); dipolex.clear(); dipoley.clear(); dipolez.clear();
  fieldx.clear(); fieldy.clear(); fieldz.clear(); particles.clear(); innerIterations.clear();
  completedSteps=0;
  RTListBox->clear();
  RefreshCurve();
}

void WinRT::Step()
{
	/*
  double da;
  double dipole[3];
  */

  if (!qm->rtadft || !qm->rtadft->Ready()) return;
  const bool ok=qm->rtadft->Step();

  double dipole[3]={0.0,0.0,0.0};
  qm->rtadft->Dipole(dipole);
  times.push_back(AUToAttosecond(qm->rtadft->TotalTime()));
  energies.push_back(qm->rtadft->Energy());
  dipolex.push_back(dipole[0]-qm->rtadft->InitialDipole(0));
  dipoley.push_back(dipole[1]-qm->rtadft->InitialDipole(1));
  dipolez.push_back(dipole[2]-qm->rtadft->InitialDipole(2));
  fieldx.push_back(qm->rtadft->Field(0));
  fieldy.push_back(qm->rtadft->Field(1));
  fieldz.push_back(qm->rtadft->Field(2));
  particles.push_back(qm->rtadft->ParticleNumber());
  innerIterations.push_back(qm->rtadft->LastInnerIterations());
  completedSteps=(int)times.size();
  const double nelec=particles.back();

  int ncycle = energies.size();

  int i;
  char str[MAXSTR];
  i = ncycle - 1;
  sprintf( str,"%d: t(as)=%10.3f N=%14.8f Fz=%12.5e inner=%d %s\n",
      i+1, times[i], nelec,fieldz[i],
      qm->rtadft->LastInnerIterations(),ok?"OK":"FAILED");
  RTListBox->insertItem( 0, QString(str) );

  RefreshCurve();
  if (graphical) 
  {
    agv->winplot->RebuildLayers(true);
  }
  agv->viewer->Redraw();
  if (!ok) { Stop(); return; }
  if (running && completedSteps>=Number("RT_STEPS",1000)) Stop();
}

void WinRT::Start()
{
  if (!qm->rtadft || !qm->rtadft->Ready()) return;
  running=true;
  timer->start(40);
  Step();
}

void WinRT::Stop()
{
  running=false;
  timer->stop();
}

void WinRT::SetGraphical( )
{ graphical=gbox->isChecked(); }

void WinRT::RefreshCurve()
{
  if (!plotter) return;
  vector<double> values;
  QString title,ylabel;
  const int index=observableBox ? observableBox->currentIndex() : 0;
  if (index==0) { values=dipolex; title="RT-ADFT induced dipole X"; ylabel="Delta dipole X / a.u."; }
  else if (index==1) { values=dipoley; title="RT-ADFT induced dipole Y"; ylabel="Delta dipole Y / a.u."; }
  else if (index==2) { values=dipolez; title="RT-ADFT induced dipole Z"; ylabel="Delta dipole Z / a.u."; }
  else if (index==3) { values=energies; title="RT-ADFT total energy"; ylabel="Energy / hartree"; }
  else if (index==4) { values=fieldx; title="Applied electric field X"; ylabel="Field X / a.u."; }
  else if (index==5) { values=fieldy; title="Applied electric field Y"; ylabel="Field Y / a.u."; }
  else if (index==6) { values=fieldz; title="Applied electric field Z"; ylabel="Field Z / a.u."; }
  else { values=particles; title="RT-ADFT particle conservation"; ylabel="Particle number"; }
  plotter->SetLabels(title,"Time / as",ylabel);
  if (times.empty() || values.size()!=times.size())
  {
    plotter->SetData(0,0,0);
    return;
  }
  plotter->SetData(&times[0],&values[0],(int)times.size());
}

void WinRT::SaveTrace()
{
  if (times.empty())
  {
    QMessageBox::information(this,"RT-ADFT","There are no propagated RT points to save.");
    return;
  }
  const QString filename=QFileDialog::getSaveFileName(this,"Save calculation",
    QDir::currentPath()+"/rtadft","AGAVE checkpoint (*.agvchk)");
  if (filename.isEmpty()) return;
  QString base=filename;if(base.endsWith(".agvchk",Qt::CaseInsensitive))base.chop(7);
  if(!qm->scf->SaveResults(QFile::encodeName(base).constData()))
    QMessageBox::warning(this,"RT-ADFT","Could not save all calculation results.");
  else agv->Report("RT-ADFT results saved to %s",QFile::encodeName(base).constData());
}


#endif
