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

#include <GuiRtResults.h>
#include <GuiInput.h>
#include <GuiReflow.h>
#include <QM.h>
#include <SCF.h>
#include <Agave.h>
#include <RTADFT.h>
#include <Species.h>
#include <System.h>
#include <Atom.h>
#include <Structure.h>
#include <Units.h>   
#include <Viewer.h>   
#include <WinGeo.h>
#include <WinPlot.h>
#include <WinQM.h>
#include <WinRT.h>   

using namespace std;

WinRT::WinRT( Agave *ix , QM *iqm)
     : QWidget( 0 )
{
  agv = ix;
  qm = iqm;
  timer = new QTimer(this);
  timer->setSingleShot(true);
  connect(timer,&QTimer::timeout,this,[this]{ if (propagating && !inFlight) Launch(false); });
  running=false;
  completedSteps=0;

  setWindowTitle( "RT-ADFT" );
  setButton =  new QToolButton( this );  
  setButton->setText( tr("Restart (t = 0)") ); setButton->setObjectName("RtSetup");
  connect( setButton,SIGNAL(clicked()),this,SLOT(Setup()));

  stepButton =  new QToolButton( this );  
  stepButton->setText( tr("One step") ); stepButton->setObjectName("RtStep");
  connect( stepButton,SIGNAL(clicked()),this,SLOT(Step()));

  startButton = new QToolButton( this );
  startButton->setText( tr("▶ Propagate") ); startButton->setObjectName("RtStart"); 
  connect(startButton,SIGNAL(clicked()), this,SLOT(Propagate()));

  QToolButton *stopButton =  new QToolButton( this );
  stopButton->setText( tr("Stop") ); stopButton->setObjectName("RtStop"); 
  connect(stopButton,SIGNAL(clicked()), this,SLOT(Stop())); 

  saveButton = new QToolButton(this);
  saveButton->setText(tr("Save results")); saveButton->setObjectName("RtSave");
  connect(saveButton,SIGNAL(clicked()),this,SLOT(SaveTrace()));

  refreshBox=new QSpinBox(this); refreshBox->setObjectName("RtRefresh"); refreshBox->setRange(0,100000); refreshBox->setValue(5);
  refreshBox->setSpecialValueText(tr("never")); refreshBox->setToolTip(tr("The layers of the viewer are redrawn every this many steps."));
  deltaCheck=new QCheckBox(tr("Arrow of Δμ(t) in the viewer (scaled to its maximum)"),this); deltaCheck->setObjectName("RtArrow"); deltaCheck->setChecked(true);
  connect(deltaCheck,&QCheckBox::toggled,this,[this](bool on){ if (!on) { agv->viewer->moments.show_delta=false; agv->viewer->Redraw(); } });

  const auto text=[this](const QString& s,const char *name){ QLabel *l=new QLabel(s,this); l->setObjectName(name); l->setWordWrap(true); return l; };
  QVBoxLayout *main=new QVBoxLayout(this);
  main->addWidget(text(tr("Propagator: MAGNUS2 midpoint predictor-corrector"),"MetricCaption"));
  ready=text("","RtReady"); main->addWidget(ready);
  goScf=new QToolButton(this); goScf->setText(tr("Go to SCF")); goScf->setObjectName("RtGoScf"); main->addWidget(goScf,0,Qt::AlignLeft);
  connect(goScf,&QToolButton::clicked,this,[this]{
    for (QWidget *w=this;w;w=w->parentWidget()) if (QTabWidget *t=qobject_cast<QTabWidget*>(w)) { t->setCurrentIndex(0); break; } });
  cells=new GuiCriteria::Cells(agv,this,nullptr);
  cells->Block(tr("PROPAGATION"),"RT",GuiCriteria::Method,main);
  cells->Block(tr("CONVERGENCE (inner loop)"),"RT",GuiCriteria::Convergence,main);
  main->addWidget(text(tr("FIELD"),"SectionHeader"));
  QFormLayout *form=fieldForm=new QFormLayout; form->setRowWrapPolicy(QFormLayout::WrapLongRows); main->addLayout(form);
  fieldBox=new QComboBox(this); fieldBox->setObjectName("RtField"); fieldBox->setToolTip("RT_FIELD");
  fieldBox->addItems(QStringList() << "NONE" << "KICK" << "GAUSSIAN"); form->addRow(tr("Field"),fieldBox);
  axisBox=new QComboBox(this); axisBox->setObjectName("RtAxis"); axisBox->addItems(QStringList()<<"x"<<"y"<<"z"<<tr("other…")); axisBox->setCurrentIndex(2);
  form->addRow(tr("Direction"),axisBox);
  kappaBox=new QDoubleSpinBox(this); kappaBox->setObjectName("RtKappa"); kappaBox->setDecimals(8); kappaBox->setRange(-10,10); kappaBox->setValue(0.001);
  kappaBox->setSingleStep(0.0001); kappaBox->setSuffix(" a.u."); kappaBox->setKeyboardTracking(false);
  kappaBox->setToolTip(tr("What the molecule receives: κ = E₀·Δt. For a spectrum keep it small."));
  form->addRow(tr("Intensity κ"),kappaBox);
  kickNote=text("","RtKickNote"); form->addRow(kickNote);
  connect(kappaBox,QOverload<double>::of(&QDoubleSpinBox::valueChanged),this,&WinRT::KickEdited);
  connect(axisBox,QOverload<int>::of(&QComboBox::activated),this,&WinRT::KickEdited);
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
  connect(fieldBox,QOverload<int>::of(&QComboBox::activated),this,[this]{
    const bool empty=field[0]->value()==0.0 && field[1]->value()==0.0 && field[2]->value()==0.0;
    if (fieldBox->currentText()=="KICK" && empty && axisBox->currentIndex()<3) KickEdited();   // kappa visible es la aplicada
    else SaveField(); });
  span=text("","RtSpan"); main->addWidget(span);
  Reflow *buttons=new Reflow; main->addLayout(buttons);
  for (QWidget *w:{(QWidget*)setButton,(QWidget*)stepButton,(QWidget*)startButton,(QWidget*)stopButton}) buttons->addWidget(w,0);
  { QFormLayout *view=new QFormLayout; view->setRowWrapPolicy(QFormLayout::WrapLongRows); view->addRow(tr("Update the density every (steps)"),refreshBox); main->addLayout(view); }
  main->addWidget(deltaCheck);
  results=new RtResults(this); results->hide();   // Observatory la pone en Telemetry
  dampBox=new QDoubleSpinBox(this); dampBox->setObjectName("RtDamping"); dampBox->setDecimals(4); dampBox->setRange(0.0,1.0);
  dampBox->setSingleStep(0.005); dampBox->setValue(0.036); dampBox->setSuffix(" Eh");
  dampBox->setToolTip(tr("Damping of the Fourier transform: it only widens the lines."));
  { QFormLayout *sp=new QFormLayout; sp->addRow(tr("Spectrum damping γ"),dampBox); main->addLayout(sp); }
  connect(dampBox,QOverload<double>::of(&QDoubleSpinBox::valueChanged),this,[this](double g){ results->SetDamping(g); });
  main->addWidget(saveButton,0,Qt::AlignLeft);
  main->addStretch(1);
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
QString WinRT::Missing() const
{
  QStringList no;
  if (!qm->setup || !qm->adft) no<<tr("ADFT method");
  if (!qm->setup || !qm->scf || !qm->scf->Converged()) no<<tr("certified SCF");
  else if (qm->scf->Fractional()) no<<tr("integer occupations");
  if (qm->setup && !agv->sys->OnlyElectrons()) no<<tr("electrons only");
  return no.join(", ");
}

QString WinRT::Signature() const
{
  QString s;
  for (const char *k:{"RT_TIMESTEP_AS","RT_INNER_MAX","RT_FOCK_TOLERANCE","RT_ENERGY_TOLERANCE","RT_FIELD"})
    s+=QString::fromStdString(GuiInput::Remembered(k))+"|";
  return s;
}

// kappa y direccion -> E0 = kappa/dt
void WinRT::KickEdited()
{
  kappaTyped=true;
  const int a=axisBox->currentIndex();
  if (a<3)
    for (int i=0;i<3;i++)
    { QSignalBlocker b(field[i]); field[i]->setValue(i==a ? kappaBox->value()/AttosecondToAU(Number("RT_TIMESTEP_AS",4.0)) : 0.0); }
  SaveField();
  if (a<3) kickLine=QString::fromStdString(GuiInput::Remembered("RT_FIELD"));
}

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
  const bool kick=type=="KICK";
  const double dtAs=Number("RT_TIMESTEP_AS",4.0),dt=AttosecondToAU(dtAs);
  const QString line=t.join(' ');
  if (kick && kappaTyped && line==kickLine && lastDt>0.0 && dtAs!=lastDt && axisBox->currentIndex()<3)
  { lastDt=dtAs; KickEdited(); return; }   // cambia dt: kappa se queda
  if (line!=kickLine) kappaTyped=false;   // vino de un .inp o de Ex Ey Ez
  lastDt=dtAs;
  if (kick && !axisBox->hasFocus() && !kappaBox->hasFocus())
  {
    int n=0,a=-1; for (int i=0;i<3;i++) if (field[i]->value()!=0.0) { n++; a=i; }
    if (n==1) { QSignalBlocker b(axisBox),c(kappaBox); axisBox->setCurrentIndex(a); kappaBox->setValue(field[a]->value()*dt); }
    else if (n>1) { QSignalBlocker b(axisBox); axisBox->setCurrentIndex(3); }
  }
  const bool other=axisBox->currentIndex()==3;
  const auto row=[this](QWidget *w,bool on){ w->setVisible(on); if (QWidget *l=fieldForm->labelForField(w)) l->setVisible(on); };
  row(axisBox,kick); row(kappaBox,kick && !other); row(kickNote,kick && !other);
  for (int i=0;i<6;i++) row(field[i],type=="GAUSSIAN" || (kick && i<3 && other));
  kickNote->setText(tr("Applied field E₀ = κ/Δt = %1 a.u.").arg(kappaBox->value()/dt,0,'g',4));
  const double T=Number("RT_STEPS",1000)*dtAs,eV=27.211386;
  span->setText(tr("T = %1 fs · resolution ≈ %2 eV · highest energy ≈ %3 eV").arg(T/1000.0,0,'f',2)
                .arg(2.0*M_PI/AttosecondToAU(T)*eV,0,'f',1).arg(M_PI/dt*eV,0,'f',0));
  const QString no=running?QString():Missing();   // propagando, el hilo escribe el scf
  ready->setText(running ? tr("… Propagating: geometry, basis and SCF are locked") : no.isEmpty() ? tr("✓ Ready to propagate") : tr("✕ Missing: %1").arg(no));
  for (QWidget *w:{(QWidget*)fieldBox,(QWidget*)axisBox,(QWidget*)kappaBox}) w->setEnabled(!running);
  if (running) for (int i=0;i<6;i++) field[i]->setEnabled(false);
  goScf->setVisible(!no.isEmpty());
  for (QWidget *w:{(QWidget*)startButton,(QWidget*)stepButton,(QWidget*)setButton}) w->setEnabled(!running && no.isEmpty());
}

WinRT::~WinRT()
{
  if (worker.joinable()) worker.join();
}

// prepara si hace falta; continua si nada cambio
void WinRT::Propagate()
{
  if (inFlight || propagating) return;
  const bool stale=!qm->rtadft || !qm->rtadft->Ready() || prepared!=Signature() || (completedSteps>0 && !qm->scf->propagated);
  if (stale) Prepare(2);
  else if (completedSteps<Number("RT_STEPS",1000)) { propagating=true; Launch(false); }
}

void WinRT::Setup()
{
  Prepare(0);
}

void WinRT::Prepare(int next)
{
  if (inFlight) return;
  Stop();
  qm->PrepareForRT();
  if (!qm->rtadft)
  {
    QMessageBox::warning(this,"RT-ADFT",tr("RT-ADFT needs a converged ADFT SCF (DFT / ADFT). Run it first."));
    return;
  }
  SyncField();
  qm->rtadft->SetTimeStepAttoseconds(Number("RT_TIMESTEP_AS",4.0));
  qm->rtadft->SetInnerMaxIterations(int(Number("RT_INNER_MAX",50)));
  qm->rtadft->SetFockTolerance(Number("RT_FOCK_TOLERANCE",1.0e-8));
  qm->rtadft->SetEnergyTolerance(Number("RT_ENERGY_TOLERANCE",1.0e-7));
  if (fieldBox->currentText()=="KICK")
    qm->rtadft->SetFieldKick(field[0]->value(),field[1]->value(),field[2]->value());
  else if (fieldBox->currentText()=="GAUSSIAN")
    qm->rtadft->SetFieldGaussian(field[0]->value(),field[1]->value(),field[2]->value(),
                                 field[3]->value(),field[4]->value(),field[5]->value());
  else qm->rtadft->SetFieldNone();
  after=next; propagating=next==2;
  Launch(true);
}

void WinRT::Launch(bool setup)
{
  inFlight=true;
  Lock(true);
  RTADFT *rt=qm->rtadft;
  worker=std::thread([this,rt,setup]{
    bool ok=false;
    try { ok=setup ? rt->Setup() : rt->Step(); }
    catch (const exception& e) { cerr << "RT-ADFT ERROR: " << e.what() << endl; }
    QMetaObject::invokeMethod(this,[this,setup,ok]{ Done(setup,ok); },Qt::QueuedConnection);
  });
}

void WinRT::Done(bool setup,bool ok)
{
  if (worker.joinable()) worker.join();
  inFlight=false;
  if (setup) Prepared(ok); else Stepped(ok);
  if (!inFlight && !propagating) Lock(false);
}

void WinRT::Prepared(bool ok)
{
  const int next=after; after=0;
  if (!ok)
  {
    propagating=false; Lock(false);
    QMessageBox::warning(this,"RT-ADFT",tr("RT setup failed. It needs a certified electronic ADFT state."));
    return;
  }
  GuiInput::Remember("RTADFT","ON");   // el .inp guardado tambien propaga
  prepared=Signature();
  completedSteps=0;
  deltaMax=0.0; agv->viewer->moments.show_delta=false;
  agv->sys->field_revision++;   // la densidad volvio a t=0
  agv->winplot->RebuildLayers(false);
  agv->viewer->Redraw();
  double kick[3]={0.0,0.0,0.0};
  if (fieldBox->currentText()=="KICK") for (int i=0;i<3;i++) kick[i]=field[i]->value();
  results->SetField(fieldBox->currentText()=="GAUSSIAN");
  results->SetSignChanges(0);
  results->SetTolerances(qm->rtadft->FockTolerance(),qm->rtadft->EnergyTolerance(),qm->rtadft->InnerMaxIterations());
  results->Reset(qm->rtadft->FieldFreeEnergy(),qm->rtadft->ParticleNumber(),qm->rtadft->TimeStepAttoseconds(),kick,
                 QString("%1 · dt %2 as").arg(fieldBox->currentText()).arg(qm->rtadft->TimeStepAttoseconds(),0,'g',6));
  if (next==1 || (next==2 && propagating && Number("RT_STEPS",1000)>0)) Launch(false);
  else propagating=false;
}

void WinRT::DeltaArrow()
{
  Viewer::Moments &m=agv->viewer->moments;
  double dipole[3]={0.0,0.0,0.0},d[3],z=0.0,o[3]={0.0,0.0,0.0};
  qm->rtadft->Dipole(dipole);
  for (int i=0;i<3;i++) d[i]=dipole[i]-qm->rtadft->InitialDipole(i);
  deltaMax=std::max(deltaMax,std::sqrt(d[0]*d[0]+d[1]*d[1]+d[2]*d[2]));
  for (const Atom *a:agv->sys->mol->atom) { z+=a->zeff; o[0]+=a->zeff*a->x; o[1]+=a->zeff*a->y; o[2]+=a->zeff*a->z; }
  for (int i=0;i<3;i++) { m.delta[i]=deltaMax>0.0?d[i]/deltaMax:0.0; m.delta_origin[i]=z>0.0?o[i]/z:0.0; }
  m.show_delta=deltaCheck->isChecked() && deltaMax>0.0;
}

void WinRT::Step()
{
  if (inFlight || propagating) return;
  if (!qm->rtadft || !qm->rtadft->Ready() || prepared!=Signature()) Prepare(1);
  else Launch(false);
}

void WinRT::Stepped(bool ok)
{
  RTADFT *rt=qm->rtadft;
  if (ok)
  {
    RtResults::Step s;
    double dipole[3]={0.0,0.0,0.0};
    rt->Dipole(dipole);
    s.t=AUToAttosecond(rt->TotalTime());
    for (int i=0;i<3;i++) { s.dmu[i]=dipole[i]-rt->InitialDipole(i); s.field[i]=rt->Field(i); }
    s.energy=rt->Energy(); s.particles=rt->ParticleNumber(); s.inner=rt->LastInnerIterations();
    s.fockRms=rt->LastFockError(); s.innerDE=rt->LastEnergyError();
    s.herm=rt->MaximumHermiticityError(); s.idem=rt->MaximumIdempotencyError(); s.imag=rt->MaximumImaginaryTraceError();
    completedSteps++;
    results->Add(s,int(Number("RT_STEPS",1000)));
    results->SetSignChanges(rt->SignChanges());
  }
  else results->Fail(rt->LastInnerIterations(),rt->LastFockError());
  if (ok)
  {
    agv->sys->field_revision++;   // la densidad cambio
    const int every=refreshBox->value();
    if (every>0 && (completedSteps%every==0 || completedSteps>=Number("RT_STEPS",1000)))
    {
      agv->winplot->setEnabled(true);   // Build es un boton: apagado no responde
      agv->winplot->RebuildLayers(false);
      agv->winplot->setEnabled(false);
    }
    DeltaArrow();
  }
  agv->viewer->Redraw();
  if (!ok || completedSteps>=Number("RT_STEPS",1000)) propagating=false;
  if (propagating) timer->start(40);
}

// el paso en curso termina; al recogerlo se libera la ventana
void WinRT::Stop()
{
  timer->stop();
  propagating=false; after=0;
  if (!inFlight) Lock(false);
}

// geometria, base y las demas pestañas quedan fijas mientras propaga
void WinRT::Lock(bool on)
{
  if (on==running) return;
  running=on;
  if (agv->wingeo) agv->wingeo->setEnabled(!on);
  if (agv->winplot) agv->winplot->setEnabled(!on);   // el hilo escribe las matrices
  saveButton->setEnabled(!on);
  if (agv->winqm) agv->winqm->SetTaskMode(this,on);
  SyncField();
}

void WinRT::SaveTrace()
{
  if (!completedSteps)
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
