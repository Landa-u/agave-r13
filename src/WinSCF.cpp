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
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <strings.h>

#include <QtWidgets>

#include <Atom.h>
#include <Math.h>
#include <Parameter.h>
#include <QM.h>
#include <Agave.h>
#include <WinQM.h>
#include <SCF.h>
#include <ADFT.h>
#include <Basis.h>
#include <Species.h>
#include <Matrix.h>
#include <EPCFunctional.h>
#include <XFunctional.h>
#include <CFunctional.h>
#include <Structure.h>
#include <System.h>
#include <Vector.h>
#include <Viewer.h>
#include <WinSCF.h>
#include <GuiInput.h>
#include <WinSpecies.h>
#include <WinPlot.h>
#include <Plotter.h>
#include <Grid.h>
#include <Surface.h>
#include <WinGeo.h>
#include <GuiReflow.h>
#include <SCFWorker.h>

using namespace std;

namespace
{
bool ValidateSCFSelection(QWidget *parent,QM *qm,QString *reason)
{
  if (!qm || !qm->sys || !qm->sys->mol || qm->sys->mol->Natom()<1)
  {
    if (reason) *reason=QObject::tr("No valid geometry is loaded.");
    return false;
  }

  bool any=false;
  for (size_t i=0;i<qm->species.size();++i)
  {
    Species *sp=qm->species[i];
    if (!sp || sp->ParticleTarget(ALPHA)+sp->ParticleTarget(BETA)<=0) continue;
    any=true;
    if (strcasecmp(sp->basisname,"NONE")==0 || strlen(sp->basisname)==0)
    {
      if (reason)
        *reason=QObject::tr("An active species has no basis. Select a basis for species type %1.")
                    .arg(sp->type);
      return false;
    }
  }
  if (!any)
  {
    if (reason) *reason=QObject::tr("The total number of quantum particles is zero. Use Count or enter alpha/beta populations.");
    return false;
  }
  std::string reference_error;
  if (qm->scf && !qm->scf->ValidateReferenceSelection(qm->species,reference_error))
  {
    if (reason) *reason=QString::fromStdString(reference_error);
    return false;
  }
  (void)parent;
  std::string proton_error;
  if (!qm->sys->ValidateProtonConfiguration(qm->species,proton_error))
  {
    if (reason) *reason=QString::fromStdString(proton_error);
    return false;
  }
  return true;
}


}

WinSCF::WinSCF( Agave *ix , QM *iqm)
      : QWidget( 0 )
{
  agv = ix;
  qm = iqm;
  run_id = 0;
  running = false;
  refresh_pending = false;

  qRegisterMetaType<SCFSnapshotPtr>("SCFSnapshotPtr");
  workerThread = new QThread(this);
  worker = new SCFWorker(qm);
  worker->moveToThread(workerThread);
  connect(workerThread,&QThread::finished,worker,&QObject::deleteLater);
  connect(worker,&SCFWorker::snapshotReady,this,&WinSCF::OnSnapshot,Qt::QueuedConnection);
  connect(worker,&SCFWorker::runFinished,this,&WinSCF::OnRunFinished,Qt::QueuedConnection);
  connect(qApp,&QCoreApplication::aboutToQuit,this,&WinSCF::ShutdownWorker);
  workerThread->start();

  setWindowTitle( "SCF" );
  setButton =  new QToolButton( this );
  setButton->setText( "Setup" ); setButton->setObjectName("ScfSetup");
  connect( setButton,SIGNAL(clicked()),this,SLOT(Setup()));

  stepButton =  new QToolButton( this );
  stepButton->setText( "Step" ); stepButton->setObjectName("ScfStep");
  connect( stepButton,SIGNAL(clicked()),this,SLOT(Step()));

  saveButton = new QToolButton(this);
  saveButton->setText(tr("Save results")); saveButton->setObjectName("ScfSave");
  saveButton->setEnabled(false);
  connect(saveButton,SIGNAL(clicked()),this,SLOT(SaveResults()));

  startButton =  new QToolButton( this );
  startButton->setText( "Start" ); startButton->setObjectName("ScfStart");
  connect(startButton,SIGNAL(clicked()), this,SLOT(Start()));

  stopButton =  new QToolButton( this );
  stopButton->setText( "Stop" ); stopButton->setObjectName("ScfStop");
  stopButton->setEnabled(false);
  stopButton->setToolTip(tr("Cancel the run. The cycle in progress finishes first, so the SCF state stays consistent."));
  connect(stopButton,SIGNAL(clicked()), this,SLOT(Stop()));

  pauseButton = new QToolButton( this );
  pauseButton->setText( "Pause" ); pauseButton->setObjectName("ScfPause");
  pauseButton->setCheckable(true);
  pauseButton->setEnabled(false);
  pauseButton->setToolTip(tr("Pause after the cycle in progress; press again to resume."));
  connect(pauseButton,SIGNAL(toggled(bool)), this,SLOT(Pause(bool)));

  goButton =  new QToolButton( this );
  goButton->setText( "Go" ); goButton->setObjectName("ScfGo");
  connect(goButton,SIGNAL(clicked()), this,SLOT(Go()));


  QVBoxLayout *main=new QVBoxLayout(this);
  // 1: mermin
  const auto caption=[this](const QString& text,const char *name="MetricCaption"){
    QLabel *l=new QLabel(text,this); l->setObjectName(name); l->setWordWrap(!strcmp(name,"MetricCaption")); return l; };
  Reflow *first=new Reflow; first->addWidget(caption(tr("1 · Mermin?"),"SectionHeader"),0);
  QButtonGroup *choice=new QButtonGroup(this);
  for (int i=0;i<2;++i)
  {
    merminButton[i]=new QToolButton(this); merminButton[i]->setText(i?tr("Yes"):tr("No")); merminButton[i]->setCheckable(true);
    merminButton[i]->setObjectName(i?"MerminYes":"MerminNo"); merminButton[i]->setToolTip("MERMIN");
    choice->addButton(merminButton[i]); first->addWidget(merminButton[i],0);
  }
  first->addWidget(new QWidget(this)); main->addLayout(first);
  main->addWidget(merminNote=caption(QString()));
  merminBox=new QWidget(this); QFormLayout *form=new QFormLayout(merminBox); form->setContentsMargins(0,0,0,0); form->setRowWrapPolicy(QFormLayout::WrapLongRows);
  const auto spin=[this](const char *name,const char *key,double low,double high,int decimals){
    QDoubleSpinBox *b=new QDoubleSpinBox(merminBox); b->setObjectName(name); b->setToolTip(key); b->setRange(low,high); b->setDecimals(decimals); b->setKeyboardTracking(false);
    connect(b,QOverload<double>::of(&QDoubleSpinBox::valueChanged),this,&WinSCF::ApplyMermin); return b; };
  temperature=spin("MerminTemperature","TEMPERATURE",0.0,1.0e9,4);
  ensemble=new QComboBox(merminBox); ensemble->setObjectName("MerminEnsemble"); ensemble->setToolTip("MERMIN_ENSEMBLE");
  ensemble->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon); ensemble->setMinimumContentsLength(10);
  for (const char *e:{"CANON_FD","MACROCANON","CANONICO"}) ensemble->addItem(e,QString(e));
  ensemble->setItemText(2,"CANONICO · "+tr("Not implemented"));
  static_cast<QStandardItemModel*>(ensemble->model())->item(2)->setEnabled(false);
  spinConstraint=new QComboBox(merminBox); spinConstraint->setObjectName("MerminConstraint"); spinConstraint->setToolTip("SPIN_CONSTRAINT");
  spinConstraint->addItems(QStringList() << "FIXED" << "FREE");
  for (QComboBox *b:{ensemble,spinConstraint}) connect(b,QOverload<int>::of(&QComboBox::activated),this,&WinSCF::ApplyMermin);
  mu[0]=spin("MerminMuAlpha","CHEMICAL_POTENTIAL",-1.0e4,1.0e4,12); mu[1]=spin("MerminMuBeta","CHEMICAL_POTENTIAL",-1.0e4,1.0e4,12);
  form->addRow(tr("Temperature (K)"),temperature); form->addRow(tr("Ensemble"),ensemble);
  form->addRow(tr("Magnetization constraint"),spinConstraint);
  form->addRow(tr("Chemical potential alpha"),mu[0]); form->addRow(tr("Chemical potential beta"),mu[1]);
  main->addWidget(merminBox);
  connect(merminButton[1],&QToolButton::toggled,this,&WinSCF::ApplyMermin);
  // 2: metodo
  methodBox=new QComboBox(this); methodBox->setObjectName("ScfMethod"); methodBox->setToolTip("SCF");
  methodBox->addItems(QStringList() << "Hartree-Fock" << "Hartree-None" << "Dirac-VWN" << "Dirac-None" << "None-None");
  connect(methodBox,QOverload<int>::of(&QComboBox::activated),this,[this](int){ ChangeMethod(methodBox->currentText()); });
  Reflow *second=new Reflow; second->addWidget(caption(tr("2 · Method"),"SectionHeader"),0); second->addWidget(methodBox); main->addLayout(second);
  main->addWidget(caption(tr("It decides which criteria appear in Convergence and Certification.")));
  layerEvery=new QSpinBox(this); layerEvery->setObjectName("LayerEvery");
  layerEvery->setRange(0,999); layerEvery->setValue(10);
  layerEvery->setPrefix(tr("Update layers every ")); layerEvery->setSuffix(tr(" cycles")); layerEvery->setSpecialValueText(tr("Update layers at the end"));
  layerEvery->setToolTip(tr("LAYER_EVERY: during an SCF the 3D layers are computed again every this many cycles, while the SCF waits. 0: only when it ends."));
  connect(layerEvery,QOverload<int>::of(&QSpinBox::valueChanged),this,[](int n){ GuiInput::Remember("LAYER_EVERY",n==10?std::string():std::to_string(n)); });
  main->addWidget(layerEvery,0,Qt::AlignLeft);

  // 3: algoritmo (hoja estabilidad-scf)
  main->addWidget(caption(tr("3 · SCF algorithm"),"SectionHeader"));
  stability=new QButtonGroup(this);
  const QString option[3]={tr("Diagonalization"),tr("Diagonalization and check stability"),tr("Second order with orbital Hessian")};
  const QString use[3]={tr("Use it if your system usually converges well and you do not need to know whether another solution exists."),
                        tr("Use it to know whether a lower solution exists, without changing the calculation."),
                        tr("Use it if the result is unstable, the SCF oscillates or you want the lowest solution.")};
  for (int i=0;i<3;i++)
  {
    QRadioButton *b=new QRadioButton(option[i],this); b->setObjectName(i==0?"StabilityOff":i==1?"StabilityCheck":"StabilityFollow");
    b->setToolTip(QString("SCF_STABILITY %1").arg(i==0?"OFF":i==1?"CHECK":"FOLLOW")); stability->addButton(b,i);
    main->addWidget(b); main->addWidget(caption(use[i]));
  }
  protonNote=caption(tr("! There are protons: diagonalization can stay in a solution that is not the lowest one."));
  main->addWidget(protonNote);
  stabilityEvery=new QSpinBox(this); stabilityEvery->setObjectName("StabilityEvery"); stabilityEvery->setRange(0,1000); stabilityEvery->setValue(10);
  stabilityEvery->setKeyboardTracking(false); stabilityEvery->setToolTip(tr("SCF_STABILITY_EVERY: 0 = only at convergence"));
  Reflow *every=new Reflow; every->addWidget(caption(tr("Review every")),0); every->addWidget(stabilityEvery,0); every->addWidget(caption(tr("cycles")),0);
  every->addWidget(new QWidget(this)); main->addLayout(every);
  const auto apply=[this](){
    if (!qm || !qm->scf || running) return;
    qm->scf->stability=stability->checkedId();
    qm->scf->stability_every=qm->scf->stability ? stabilityEvery->value() : 0;
    Sync();
  };
  connect(stability,QOverload<QAbstractButton*>::of(&QButtonGroup::buttonClicked),this,apply);
  connect(stabilityEvery,QOverload<int>::of(&QSpinBox::valueChanged),this,apply);

  cells=new GuiCriteria::Cells(agv,this,[this](){ Sync(); },true);
  convergence=CriteriaDialog(tr("SCF convergence criteria"),"ConvergenceDialog",{{QString(),GuiCriteria::Convergence},{tr("DIIS / DAMPING"),GuiCriteria::Acceleration}});
  certification=CriteriaDialog(tr("SCF certification"),"CertificationDialog",{{tr("G MATRIX AND AUXILIARY BASIS"),GuiCriteria::GMatrix},{tr("SCF CERTIFICATION CRITERIA"),GuiCriteria::Certification}});
  Reflow *icons=new Reflow;
  const auto icon=[&](const QString& text,const char *name,QStyle::StandardPixmap pixmap){
    QToolButton *b=new QToolButton(this); b->setText(text); b->setObjectName(name); b->setIcon(style()->standardIcon(pixmap));
    b->setToolButtonStyle(Qt::ToolButtonTextBesideIcon); icons->addWidget(b,0); return b; };
  convergenceButton=icon(tr("Convergence"),"ScfConvergence",QStyle::SP_DialogApplyButton);
  certificationButton=icon(tr("Certification"),"ScfCertification",QStyle::SP_FileDialogDetailedView);
  theoryButton=icon(tr("Theory"),"ScfTheory",QStyle::SP_ComputerIcon);
  connect(convergenceButton,&QToolButton::clicked,this,[this](){ Sync(); convergence->adjustSize(); convergence->show(); convergence->raise(); });
  connect(certificationButton,&QToolButton::clicked,this,[this](){ Sync(); certification->adjustSize(); certification->show(); certification->raise(); });
  connect(theoryButton,SIGNAL(clicked()),this,SLOT(OpenTheoryDialog()));
  main->addLayout(icons);
  Reflow *keys=new Reflow;
  for (QToolButton *b:{setButton,stepButton,startButton,stopButton,goButton,pauseButton}) keys->addWidget(b,0);
  main->addLayout(keys);
  statusLabel = new QLabel(tr("Load a geometry and press Setup."),this);
  statusLabel->setObjectName("SCFStatus"); statusLabel->setWordWrap(true);
  main->addWidget(statusLabel);
  main->addWidget(saveButton,0,Qt::AlignLeft);
  main->addStretch(1);
  QTimer *live=new QTimer(this); live->start(800);
  connect(live,&QTimer::timeout,this,&WinSCF::Sync);
  Sync();
}

// dialogo no modal: cada umbral se aplica al editarlo
QDialog *WinSCF::CriteriaDialog(const QString& title,const char *name,const std::vector<std::pair<QString,int> >& groups)
{
  QDialog *d=new QDialog(this); d->setObjectName(name); d->setWindowTitle(title);
  QVBoxLayout *col=new QVBoxLayout(d); QGridLayout *g=new QGridLayout; col->addLayout(g); g->setColumnStretch(4,1);
  QLabel *error=new QLabel(d); error->setObjectName("CriteriaStatus"); error->setWordWrap(true); error->hide(); col->addWidget(error);
  int line=0;
  for (const auto& group:groups)
  {
    if (!group.first.isEmpty())
    {
      QLabel *head=new QLabel(group.first,d); head->setObjectName("SectionHeader"); g->addWidget(head,2*line++,0,1,5);
      if (group.second==GuiCriteria::GMatrix) gHead.push_back(head);
    }
    line=cells->AttachRest("SCF",group.second,g,line,error,d);
  }
  QDialogButtonBox *close=new QDialogButtonBox(QDialogButtonBox::Close,d); col->addWidget(close);
  connect(close,&QDialogButtonBox::rejected,d,&QDialog::hide);
  return d;
}

void WinSCF::Sync()
{
  if (!qm || !qm->scf || !isEnabled() || (agv->winqm && agv->winqm->TaskRunning())) return;
  const std::string every=GuiInput::Remembered("LAYER_EVERY");
  { QSignalBlocker b(layerEvery); layerEvery->setValue(every.empty()?10:atoi(every.c_str())); }
  const bool on=qm->scf->MerminEnabled();
  const QString method=qm->scf->method,ens=qm->scf->MerminEnsembleName();
  const bool adft=!method.startsWith("Hartree-",Qt::CaseInsensitive),macro=on && ens=="MACROCANON";
  const bool free=QString(qm->scf->MerminSpinConstraintName())=="FREE";
  for (int i=0;i<2;++i) { QSignalBlocker b(merminButton[i]); merminButton[i]->setChecked(on==(i==1)); }
  const auto put=[](QDoubleSpinBox *w,double v){ QSignalBlocker b(w); if (!w->hasFocus()) w->setValue(v); };
  put(temperature,qm->scf->MerminTemperature()); put(mu[0],qm->scf->MerminChemicalPotential(ALPHA)); put(mu[1],qm->scf->MerminChemicalPotential(BETA));
  { QSignalBlocker b(ensemble); const int k=ensemble->findData(ens); if (k>=0) ensemble->setCurrentIndex(k); }
  { QSignalBlocker b(spinConstraint); spinConstraint->setCurrentIndex(free); }
  { QSignalBlocker b(methodBox); const int k=methodBox->findText(method,Qt::MatchFixedString); if (k>=0) methodBox->setCurrentIndex(k); }
  merminBox->setVisible(on);
  QFormLayout *form=static_cast<QFormLayout*>(merminBox->layout());
  for (int i=0;i<2;++i) { const bool shown=macro && !(i && free); mu[i]->setVisible(shown); form->labelForField(mu[i])->setVisible(shown); }
  merminNote->setText(!on?(qm->scf->Fractional()
      ?tr("SMEAR left fractional occupations; see the output.")
      :tr("Fractional occupations off: their fields are not shown.")):macro
    ?tr("MACROCANON = fixed spin-resolved chemical potentials. N is an ensemble average; convergence uses Omega = E - T S - sum_sigma mu_sigma N_sigma. At low temperature, begin with mixing 0.05-0.10 and DIIS off until N and Omega are stable.")
    :tr("CANON_FD = pseudo-canonical Fermi-Dirac route. Chemical potentials are solved internally. Convergence uses Helmholtz A = E - T S."));
  for (const char *k:{"FIT_TOLERANCE","MINMAX_TOLERANCE","G_THRESHOLD","AUX_METRIC_THRESHOLD","SOLVER","CERTIFY_SOLVER","AUX_BASIS"}) cells->ShowRow(k,adft);
  cells->ShowRow("MU_TOLERANCE",on);
  { QSignalBlocker b(stabilityEvery); stability->button(qm->scf->stability)->setChecked(true);
    if (qm->scf->stability && !stabilityEvery->hasFocus()) stabilityEvery->setValue(qm->scf->stability_every);
    stabilityEvery->setEnabled(qm->scf->stability); }
  protonNote->setVisible(!qm->scf->stability && qm->sys && qm->sys->FindSpeciesIndex(PROTON)>=0);
  for (QWidget *w:gHead) w->setVisible(adft);
}

void WinSCF::ApplyMermin()
{
  if (!qm || !qm->scf || running) return;
  qm->scf->SetMerminTemperature(temperature->value());
  qm->scf->SetMerminEnsemble(ensemble->currentData().toString().toLatin1().constData());
  qm->scf->SetMerminSpinConstraint(spinConstraint->currentText().toLatin1().constData());
  qm->scf->SetMerminChemicalPotential(mu[0]->value(),spinConstraint->currentText()=="FREE"?mu[0]->value():mu[1]->value());
  qm->scf->SetMermin(merminButton[1]->isChecked());
  qm->setup=false;
  statusLabel->setText(tr("Theory parameters updated. Press Setup to rebuild the calculation."));
  Sync();
}

void WinSCF::LoadedCheckpoint()
{
  StopAndWait();
  if (agv && agv->winqm)
    for (WinSpecies *page:{agv->winqm->winelectron,agv->winqm->winpositron,agv->winqm->winhydrogen,agv->winqm->winproton})
    { page->SyncFromSystem(); page->RefreshHydrogenCenters(); }
  energies.clear();
  emit historyCleared();
  if (!qm || !qm->setup)
  {
    statusLabel->setText(tr("Checkpoint load failed."));
    saveButton->setEnabled(false);
    return;
  }
  energies.push_back(qm->scf->PhysicalEnergy());
  saveButton->setEnabled(true);
  statusLabel->setText(qm->scf->Failed()
    ? tr("Last-cycle checkpoint loaded (%1). Density, orbitals and potentials are available for diagnosis.")
        .arg(qm->scf->FailureReason())
    : tr("Visualization checkpoint loaded. Density, orbital and potential fields are available."));
}

void WinSCF::ResetForNewGeometry()
{
  StopAndWait();
  energies.clear();
  emit historyCleared();
  saveButton->setEnabled(false);
  if (qm) qm->setup=false;
  statusLabel->setText(tr("Geometry changed. Press Setup before starting a new SCF."));
}

void WinSCF::Setup()
{
  StopAndWait();
  qm->results.Clear();
  energies.clear();
  emit historyCleared();
  saveButton->setEnabled(false);

  QString reason;
  if (!ValidateSCFSelection(this,qm,&reason))
  {
    if (qm) qm->setup=false;
    statusLabel->setText(tr("SCF setup failed: %1").arg(reason));
    QMessageBox::warning(this,tr("SCF setup"),reason);
    return;
  }

  const QString bad=GuiInput::Warnings(GuiInput::Current(agv,"geometry.xyz","job"),true);
  if (!bad.isEmpty())
  {
    qm->setup=false;
    statusLabel->setText(bad);
    QMessageBox::warning(this,tr("SCF setup"),bad);
    return;
  }

  if (agv && agv->winplot)
    agv->winplot->NewRun();

  qm->PrepareForSCF(true);
  if (!qm->setup)
  {
    const QString msg=qm->sys->preparation_error.empty()
      ? tr("SCF setup failed while reading bases or constructing matrices. Check the terminal for the exact basis/library error.")
      : QString::fromStdString(qm->sys->preparation_error);
    statusLabel->setText(msg);
    QMessageBox::critical(this,tr("SCF setup"),msg);
    return;
  }
  statusLabel->setText(tr("SCF prepared: %1 active quantum species. Press Start or Go.")
                       .arg(qm->sys->species.size()));
  const string warning=RunArchive::ModelWarning(qm);
  if (!warning.empty()) statusLabel->setText(statusLabel->text()+" "+tr("Warning:")+" "+QString::fromStdString(warning));
}

// ---------------------------------------------------------------------------
// Background SCF execution (AGAVE-2 Phase 1).
//
// qm->scf->Step() runs on workerThread.  While `running` is true the GUI
// thread must not read or modify qm->scf, qm->sys or the density matrices:
// it only consumes SCFSnapshot copies.  Every editor that could touch that
// state (setup, theory dialogs, geometry, plotter, other calculators) is
// disabled through SetRunningUI().  Surfaces are rebuilt on the GUI thread
// after the run has finished and, for the shown Rendering layers, while the
// worker holds between cycles (SCFSnapshot::hold, gate U3c-1b).
// ---------------------------------------------------------------------------

bool WinSCF::PrepareRun(void)
{
  if (!qm || running) return false;
  if (!qm->setup)
  {
    Setup();
    if (!qm->setup) return false;
  }
  if (qm->scf->Failed())
  {
    statusLabel->setText(tr("SCF cannot continue: %1").arg(qm->scf->FailureReason()));
    return false;
  }
  return true;
}

void WinSCF::LaunchRun(int max_steps)
{
  ++run_id;
  running=true;
  refresh_pending=false;
  latest.reset();
  worker->RequestPause(false);
  worker->SetViewEvery(agv && agv->winplot ? agv->winplot->LiveEvery() : 0);
  SetRunningUI(true);
  QMetaObject::invokeMethod(worker,"Run",Qt::QueuedConnection,
                            Q_ARG(int,run_id),Q_ARG(int,max_steps));
}

void WinSCF::Step()
{
  if (!PrepareRun()) return;
  statusLabel->setText(tr("Running one SCF cycle..."));
  LaunchRun(1);
}

void WinSCF::Start()
{
  if (!PrepareRun()) return;
  statusLabel->setText(tr("SCF running in the background..."));
  LaunchRun(-1);
}

void WinSCF::Go()
{
  if (!PrepareRun()) return;
  statusLabel->setText(tr("SCF running to convergence in the background..."));
  LaunchRun(-1);
}

void WinSCF::Pause(bool on)
{
  if (!running) return;
  worker->RequestPause(on);
  pauseButton->setText(on?tr("Resume"):tr("Pause"));
  statusLabel->setText(on
    ? tr("Pausing: the cycle in progress finishes, then the SCF waits.")
    : tr("SCF resumed."));
}

// Non-blocking: the worker stops after the cycle in progress and reports
// back through OnRunFinished().
void WinSCF::Stop()
{
  if (!running) return;
  worker->RequestCancel(run_id);
  stopButton->setEnabled(false);
  pauseButton->setEnabled(false);
  statusLabel->setText(tr("Cancelling: waiting for the current SCF cycle to finish..."));
}

// Blocking: used before anything that rebuilds or frees SCF matrices
// (Setup, geometry change, checkpoint load).  Waits at most one cycle.
void WinSCF::StopAndWait()
{
  if (!worker || !running) return;
  worker->RequestCancel(run_id);
  worker->RequestPause(false);
  QApplication::setOverrideCursor(Qt::WaitCursor);
  worker->WaitUntilIdle();
  QApplication::restoreOverrideCursor();
  ++run_id;            // Drop snapshots/finish events still in the queue.
  running=false;
  SetRunningUI(false);
}

void WinSCF::ShutdownWorker()
{
  if (!workerThread || !workerThread->isRunning()) return;
  worker->RequestCancel(run_id);
  worker->RequestPause(false);
  workerThread->quit();     // Processed once Run() returns.
  workerThread->wait();
}

WinSCF::~WinSCF()
{
  ShutdownWorker();
}

void WinSCF::SetRunningUI(bool on)
{
  setButton->setEnabled(!on);
  stepButton->setEnabled(!on);
  startButton->setEnabled(!on);
  goButton->setEnabled(!on);
  stopButton->setEnabled(on);
  {
    QSignalBlocker block(pauseButton);
    pauseButton->setChecked(false);
    pauseButton->setText(tr("Pause"));
  }
  pauseButton->setEnabled(on);
  for (QWidget *w:{(QWidget*)merminButton[0],(QWidget*)merminButton[1],merminBox,(QWidget*)methodBox}) w->setEnabled(!on);
  for (QAbstractButton *b:stability->buttons()) b->setEnabled(!on);
  stabilityEvery->setEnabled(!on && qm->scf->stability);
  convergenceButton->setEnabled(!on);
  certificationButton->setEnabled(!on);
  theoryButton->setEnabled(!on);
  saveButton->setEnabled(!on && !energies.empty());
  if (agv && agv->winqm) agv->winqm->SetTaskMode(this,on);
  if (agv && agv->wingeo) agv->wingeo->setEnabled(!on);
  // The plotter evaluates fields from the live density matrices.
  if (agv && agv->winplot) agv->winplot->setEnabled(!on);
  emit runStateChanged(on);
}

void WinSCF::OnSnapshot(SCFSnapshotPtr snap)
{
  if (!snap || snap->run_id!=run_id) return;
  energies.push_back(snap->energy);
  emit snapshotAccepted(snap);

  if (snap->hold)   // the worker waits between cycles: the one safe moment to read the densities during a run
  {
    if (agv && agv->winplot)
    {
      const double seconds=agv->winplot->LiveFrame(tr("SCF cycle %1").arg(snap->cycle));
      // The engine's own counter, read after the update: it shows the worker stood still meanwhile.
      emit layersUpdated(tr("Layers updated at cycle %1: %2 s").arg(qm->scf->Cycle()).arg(seconds,0,'f',2));
    }
    worker->ReleaseView();
  }

  // Latest state wins: the status line changes at most every 30 ms however fast
  // snapshots arrive.
  latest=snap;
  if (!refresh_pending)
  {
    refresh_pending=true;
    QTimer::singleShot(30,this,SLOT(FlushView()));
  }
}

void WinSCF::FlushView()
{
  refresh_pending=false;
  if (running && latest && !pauseButton->isChecked() && stopButton->isEnabled())
    statusLabel->setText(tr("SCF running: cycle %1, %2 s/cycle.")
                         .arg(latest->cycle).arg(latest->cycle_seconds,0,'f',2));
}

void WinSCF::OnRunFinished(int id,int reason)
{
  if (id!=run_id) return;
  running=false;
  FlushView();
  SetRunningUI(false);
  const int ncycle=qm->scf->Cycle();   // como batch: el ultimo intento
  switch (reason)
  {
    case SCFWorker::CONVERGED:
      statusLabel->setText(tr("SCF converged in %1 cycles. Results can be saved.").arg(ncycle));
      if (*qm->scf->RetryName()) statusLabel->setText(statusLabel->text()+" "+
          tr("Certified by an automatic retry with %1.").arg(qm->scf->RetryName()));
      if (!qm->scf->AufbauWarning().empty()) statusLabel->setText(statusLabel->text()+" "+
          tr("Warning: non-aufbau solution; a lower state may exist."));
      break;
    case SCFWorker::FAILED:
      statusLabel->setText(tr("SCF stopped: %1").arg(qm->scf->FailureReason()));
      break;
    case SCFWorker::CANCELLED:
      statusLabel->setText(tr("SCF cancelled after cycle %1. Press Start or Go to continue from this state.").arg(ncycle));
      break;
    default:
      statusLabel->setText(tr("SCF cycle %1 completed.").arg(ncycle));
      break;
  }
  // The shown layers are built from the SCF as it stands, also after Step or Stop
  // (unless the last cycle already left its frame).
  const bool finished=(reason==SCFWorker::CONVERGED || reason==SCFWorker::FAILED);
  if (agv->winplot && !(latest && latest->hold))
    agv->winplot->LiveFrame(finished ? tr("SCF cycle %1, final").arg(ncycle) : tr("SCF cycle %1").arg(ncycle));
  if (agv->viewer) agv->viewer->Redraw();
}

void WinSCF::SaveResults()
{
  if (energies.empty() || !qm || !qm->sys) return;
  QString base=QFileDialog::getSaveFileName(this,tr("Save SCF results"),"scf_result",tr("SCF result base name (*)"));
  if (base.isEmpty()) return;
  if (base.endsWith(".png") || base.endsWith(".csv") || base.endsWith(".txt"))
    base=base.left(base.lastIndexOf('.'));

  bool ok=true;
  ok=qm->scf->SaveResults(base.toLocal8Bit().constData());
  if(ok) QMessageBox::information(this,tr("Results saved"),
    tr("Saved the R10.1 .agvchk and the SCF, Angular, Properties, OPT, timers and conditions .tex reports.\nCompatibility CSV files are also retained; every result keeps its certification status."));
  else QMessageBox::warning(this,tr("SCF"),tr("One or more result files could not be saved."));
}


void WinSCF::OpenTheoryDialog()
{
  if (!qm || !qm->scf || !qm->sys) return;
  QDialog dialog(this);
  dialog.setWindowTitle(tr("Theory parameters"));
  QFormLayout *form=new QFormLayout(&dialog);
  QLabel *method=new QLabel(qm->scf->method,&dialog); method->setObjectName("TheoryMethod"); method->setToolTip(tr("Chosen on the SCF tab."));
  QComboBox *reference=new QComboBox(&dialog); reference->setObjectName("TheoryReference");   // referencia de espin: ROKS/ROHF usa un solo juego de orbitales (alfa >= beta)
  reference->addItem(tr("Automática"),QString("AUTO")); reference->addItem(tr("Restringida (R)"),QString("R"));
  reference->addItem(tr("No restringida (U)"),QString("U")); reference->addItem(tr("Capa abierta restringida (ROHF/ROKS)"),QString("ROKS"));
  { const int ri=reference->findData(QString(qm->scf->ReferenceModeName())); if (ri>=0) reference->setCurrentIndex(ri); }
  QComboBox *epc=new QComboBox(&dialog); epc->setObjectName("TheoryEPC");
  epc->addItem("NONE",QString("NONE")); epc->addItem("EPC17-2",QString("EPC17-2"));
  epc->addItem(tr("BN (positron, experimental)"),QString("BN"));
  epc->addItem(tr("BN-GGA (positron, experimental)"),QString("BN-GGA"));
  for (int i=0;i<epc->count();i++)
    epc->setItemData(i,QString::fromStdString(EPCFunctional::Warning(epc->itemData(i).toString().toLatin1().constData())),Qt::ToolTipRole);
  QString epcName=QString(qm->epc_functional).toUpper(); if (epcName=="EPC-BN") epcName="BN";
  int epcIndex=epc->findData(epcName); if (epcIndex>=0) epc->setCurrentIndex(epcIndex);
  QComboBox *grid=new QComboBox(&dialog); grid->setObjectName("TheoryGrid");
  grid->addItems(QStringList() << "75x302" << "99x590" << "150x974");
  grid->setCurrentText(QString("%1x%2").arg(qm->grid_radial).arg(qm->grid_angular));
  QComboBox *radial=new QComboBox(&dialog); radial->setObjectName("TheoryGridRadial");
  radial->addItems(QStringList() << "TSKGC" << "EULER-MACLAURIN");
  radial->setCurrentText(qm->GridRadialName());
  radial->setToolTip(tr("EULER-MACLAURIN scales the radial nodes by element (H-Ar only)."));
  QComboBox *block=new QComboBox(&dialog); block->setObjectName("TheoryGridBlock");
  block->addItems(QStringList() << "64" << "128" << "256");
  block->setCurrentText(QString::number(qm->grid_block_size));
  QComboBox *protonX=new QComboBox(&dialog); protonX->setObjectName("TheoryProtonX");
  protonX->addItems(QStringList() << "LDA_DIRAC" << "EXACT" << "NONE");
  int pxIndex=protonX->findText(QString(qm->scf->ProtonExchangeModel())); if (pxIndex>=0) protonX->setCurrentIndex(pxIndex);
  protonX->setToolTip(tr("LDA_DIRAC and EXACT are alternatives. EXACT keeps OPT blocked until the four-center derivative is implemented."));
  QComboBox *protonC=new QComboBox(&dialog); protonC->setObjectName("TheoryProtonC");
  protonC->addItem("NONE");
  protonC->setToolTip(tr("Only NONE is available: electronic VWN is not reused for proton-proton correlation."));

  form->addRow(tr("SCF / ADFT method"),method);
  form->addRow(tr("Referencia de espín"),reference);
  form->addRow(tr("Electron-proton / electron-positron correlation"),epc);
  form->addRow(tr("ADFT grid"),grid);
  form->addRow(tr("Radial grid"),radial);
  form->addRow(tr("Grid block points"),block);
  form->addRow(tr("Proton exchange (PROTON_X)"),protonX);
  form->addRow(tr("Proton correlation (PROTON_C)"),protonC);
  QDialogButtonBox *buttons=new QDialogButtonBox(QDialogButtonBox::Ok|QDialogButtonBox::Cancel,&dialog);
  form->addRow(buttons);
  connect(buttons,SIGNAL(accepted()),&dialog,SLOT(accept()));
  connect(buttons,SIGNAL(rejected()),&dialog,SLOT(reject()));
  if (dialog.exec()!=QDialog::Accepted) return;
  qm->scf->SetReferenceMode(reference->currentData().toString().toLatin1().constData());
  qm->setup=false;
  const QStringList dimensions=grid->currentText().split('x');
  qm->SetGridConfig(dimensions[0].toInt(),dimensions[1].toInt(),block->currentText().toInt());
  qm->grid_euler=(radial->currentIndex()==1);
  qm->SetEPCFunctional(epc->currentData().toString().toLatin1().constData());
  if (!qm->scf->SetProtonExchangeModel(protonX->currentText().toLatin1().constData()) ||
      !qm->scf->SetProtonCorrelationModel(protonC->currentText().toLatin1().constData()))
  {
    QMessageBox::warning(this,tr("Theory parameters"),tr("Unsupported proton functional selection."));
    return;
  }
  statusLabel->setText(tr("Theory parameters updated. Press Setup to rebuild the calculation."));
}


void WinSCF::ChangeMethod( const QString &newmethod )
{
  qm->scf->ChangeMethod( (newmethod.toLatin1()).data() );
  qm->setup=false;
  statusLabel->setText(tr("Theory parameters updated. Press Setup to rebuild the calculation."));
  Sync();
}

#endif
