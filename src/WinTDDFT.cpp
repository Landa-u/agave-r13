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
#include <cstdlib>
#include <strings.h>

#include <QtWidgets>

#include <Agave.h>
#include <Basis.h>
#include <Global.h>
#include <Equation.h>
#include <GuiInput.h>
#include <GuiSection.h>
#include <GuiTdResults.h>
#include <QM.h>
#include <SCF.h>
#include <Species.h>
#include <System.h>
#include <TDDFT.h>
#include <Viewer.h>
#include <WinGeo.h>
#include <WinPlot.h>
#include <WinQM.h>
#include <WinTDDFT.h>

using namespace std;

namespace {
QString Text(const char *key,const char *def)
{
  const string v=GuiInput::Remembered(key); return QString::fromStdString(v.empty()?def:v);
}
bool On(const QString& v) { return v=="ON"||v=="TRUE"||v=="YES"||v=="1"; }
double Number(const char *key,const char *def) { return Text(key,def).toDouble(); }
void Keep(const char *key,const QString& value,const char *def)
{
  GuiInput::Remember(key,value==def?string():value.toStdString());
}
QStringList Lines(const QString& path)
{
  QFile f(path); if (!f.open(QIODevice::ReadOnly)) return QStringList();
  return QString::fromUtf8(f.readAll()).split('\n',Qt::SkipEmptyParts);
}
const char *const FILES[3]={"_tddft_states.csv","_tddft_spectrum.csv","_tddft_method.txt"};
}

WinTDDFT::WinTDDFT( Agave *ix , QM *iqm)
      : QWidget( 0 ), cancel(false)
{
  agv = ix;
  qm = iqm;
  setWindowTitle( "TD-DFT" ); setObjectName("TdPage");
  QVBoxLayout *main=new QVBoxLayout(this);
  main->addWidget(Equation::Header(tr("TD-DFT · linear-response excitations"),
    tr("How much light energy the molecule needs to reach an excited state, and how intensely it absorbs it. Nuclei stay fixed.\n"
       "Limits: with LDA, charge-transfer and Rydberg states come out too low; no double excitations; "
       "states above −ε(HOMO) depend on the basis; vertical excitations without vibrations or solvent."),this));
  const auto text=[this](const char *name){ QLabel *l=new QLabel(this); l->setObjectName(name); l->setWordWrap(true); return l; };
  reference=text("TdReference_"); main->addWidget(reference);
  ready=text("TdReady"); main->addWidget(ready);

  const char *const titles[3]={QT_TR_NOOP("THEORY"),QT_TR_NOOP("CONVERGENCE"),QT_TR_NOOP("CERTIFICATION")};
  QGridLayout *grid[3];
  for (int i=0;i<3;i++)
  {
    sections[i]=new GuiSection(tr(titles[i]),true,this); main->addWidget(sections[i]);
    grid[i]=new QGridLayout; grid[i]->setColumnStretch(0,1); sections[i]->col->addLayout(grid[i]);
  }
  const auto row=[this,&grid](int section,const QString& name,const QString& help,const char *key,QWidget *w,const char *object){
    const int r=grid[section]->rowCount();
    QLabel *l=new QLabel(name,this); l->setObjectName("MetricCaption"); l->setWordWrap(true);
    grid[section]->addWidget(l,r,0); grid[section]->addWidget(Equation::Info(help+"\n"+key,this),r,1); grid[section]->addWidget(w,r,2);
    w->setObjectName(object); w->setToolTip(help+"\n"+key);
  };

  approx=new QComboBox(this); approx->addItems(QStringList()<<"Casida"<<"TDA");
  row(0,tr("Approximation"),tr("Casida: the full equation. TDA (Tamm-Dancoff): a simplified version of it."),"TD_APPROX",approx,"TdApprox");
  spin=new QComboBox(this); spin->addItems(QStringList()<<tr("Singlet")<<tr("Triplet"));
  row(0,tr("Excited multiplicity"),tr("Singlets are seen in UV-Vis. Triplets have f = 0 without spin–orbit coupling."),"TD_SPIN",spin,"TdSpin");
  nstates=new QSpinBox(this); nstates->setRange(1,999999); nstates->setKeyboardTracking(false);
  row(0,tr("Number of states"),tr("How many excitations, from the lowest one."),"TD_NSTATES",nstates,"TdNStates");
  include=new QCheckBox(this);
  row(0,tr("Include in the .inp"),tr("When checked, the batch run of the saved .inp also computes the excitations."),"TDDFT ON",include,"TdInclude");

  const auto real=[this](){ QLineEdit *e=new QLineEdit(this); e->setMaximumWidth(90); e->setProperty("decimal",true); return e; };
  tolerance=real();
  row(1,tr("Maximum residual τ"),tr("How far each root may be from satisfying its equation."),"TD_TOLERANCE",tolerance,"TdTolerance");
  maxIter=new QSpinBox(this); maxIter->setRange(1,999999); maxIter->setKeyboardTracking(false);
  row(1,tr("Maximum iterations"),tr("Limit of the Davidson solver; on reaching it, unconverged roots are marked."),"TD_MAX_ITER",maxIter,"TdMaxIter");
  ortho=real();
  row(2,tr("Orthonormality of the states"),tr("The states must neither repeat nor mix."),"TD_ORTHO_TOL",ortho,"TdOrtho");
  alpha=real();
  row(2,tr("α(0) against ADPT (relative)"),tr("Only when every root is requested (small systems)."),"TD_ALPHA_TOL",alpha,"TdAlpha");

  QHBoxLayout *buttons=new QHBoxLayout; main->addLayout(buttons);
  const auto button=[this](const QString& s,const char *name){ QPushButton *b=new QPushButton(s,this); b->setObjectName(name); return b; };
  startButton=button(tr("Compute excitations"),"TdStart"); stopButton=button(tr("Stop"),"TdStop");
  buttons->addWidget(startButton); buttons->addWidget(stopButton); buttons->addStretch(1);
  status=text("TdStatus"); main->addWidget(status);
  saveButton=button(tr("Save results"),"TdSave"); main->addWidget(saveButton,0,Qt::AlignLeft);
  main->addStretch(1);
  stopButton->setEnabled(false); saveButton->setEnabled(false);
  results=new TdResults(this); results->hide();   // Observatory la pone en Telemetry

  connect(startButton,&QPushButton::clicked,this,&WinTDDFT::Compute);
  connect(stopButton,&QPushButton::clicked,this,&WinTDDFT::Stop);
  connect(saveButton,&QPushButton::clicked,this,&WinTDDFT::Save);
  connect(approx,QOverload<int>::of(&QComboBox::activated),this,[this](int i){ Keep("TD_APPROX",i?"TDA":"CASIDA","CASIDA"); });
  connect(spin,QOverload<int>::of(&QComboBox::activated),this,[this](int i){ Keep("TD_SPIN",i?"TRIPLET":"SINGLET","SINGLET"); });
  connect(include,&QCheckBox::toggled,this,[](bool on){ GuiInput::Remember("TDDFT",on?"ON":""); });
  connect(nstates,QOverload<int>::of(&QSpinBox::valueChanged),this,[](int n){ Keep("TD_NSTATES",QString::number(n),"10"); });
  connect(maxIter,QOverload<int>::of(&QSpinBox::valueChanged),this,[](int n){ Keep("TD_MAX_ITER",QString::number(n),"100"); });
  const struct { QLineEdit *edit; const char *key,*def; } reals[3]={
    {tolerance,"TD_TOLERANCE","1e-05"},{ortho,"TD_ORTHO_TOL","1e-08"},{alpha,"TD_ALPHA_TOL","0.0001"}};
  for (const auto& r:reals)
    connect(r.edit,&QLineEdit::editingFinished,this,[this,r]{
      bool ok=false; const QString v=r.edit->text().trimmed();
      if (v.toDouble(&ok)>0.0 && ok) Keep(r.key,v,r.def);
      else status->setText(tr("%1 needs a positive number.").arg(r.key));
      r.edit->setModified(false); r.edit->setText(Text(r.key,r.def)); });

  QTimer *live=new QTimer(this); live->start(800);
  connect(live,&QTimer::timeout,this,&WinTDDFT::Sync);
  connect(qApp,&QCoreApplication::aboutToQuit,this,[this]{ cancel=true; Join(); });
  Sync();
}

WinTDDFT::~WinTDDFT()
{
  cancel=true;
  Join();
}

void WinTDDFT::Join()
{
  if (worker.joinable()) worker.join();
}

void WinTDDFT::Sync()
{
  if (running) return;   // el motor es del hilo
  { QSignalBlocker b(approx); approx->setCurrentIndex(Text("TD_APPROX","CASIDA").toUpper()=="TDA"); }
  { QSignalBlocker b(spin); spin->setCurrentIndex(Text("TD_SPIN","SINGLET").toUpper()=="TRIPLET"); }
  { QSignalBlocker b(include); include->setChecked(On(Text("TDDFT","OFF").toUpper())); }
  if (!nstates->hasFocus()) { QSignalBlocker b(nstates); nstates->setValue(int(Number("TD_NSTATES","10"))); }
  if (!maxIter->hasFocus()) { QSignalBlocker b(maxIter); maxIter->setValue(int(Number("TD_MAX_ITER","100"))); }
  if (!tolerance->hasFocus()) tolerance->setText(Text("TD_TOLERANCE","1e-05"));
  if (!ortho->hasFocus()) ortho->setText(Text("TD_ORTHO_TOL","1e-08"));
  if (!alpha->hasFocus()) alpha->setText(Text("TD_ALPHA_TOL","0.0001"));
  if (agv->winqm && agv->winqm->TaskRunning()) return;

  const string why=qm->tddft->Refusal();
  ready->setText(why.empty() ? tr("✓ Ready to compute")
                             : "✕ "+QCoreApplication::translate("TDDFT",why.c_str()));
  startButton->setEnabled(why.empty());
  reference->setText(qm->setup && qm->adft ? tr("Starts from the current SCF: ADFT · %1 (chosen in the SCF tab).").arg(qm->scf->method)
                                           : tr("Starts from the current SCF (chosen in the SCF tab)."));
  if (have)
  {
    const Species *sp=agv->sys->species.empty()?0:agv->sys->species[0];
    if (!sp || sp->excited.run!=run || sp->excited.revision!=agv->sys->field_revision)
    {
      have=false; saveButton->setEnabled(false);
      results->Say(tr("! The SCF reference changed: these results belong to the previous one."));
      status->setText(tr("The SCF reference changed: compute again."));
    }
  }
}

void WinTDDFT::Lock(bool on)
{
  for (GuiSection *s:sections) s->body->setEnabled(!on);
  startButton->setEnabled(!on); stopButton->setEnabled(on);
  if (on) saveButton->setEnabled(false);
  if (agv->wingeo) agv->wingeo->setEnabled(!on);
  if (agv->winplot) agv->winplot->setEnabled(!on);   // el hilo escribe las matrices
  agv->winqm->SetTaskMode(this,on);
}

QList<QPair<QString,QString> > WinTDDFT::Reference(bool tda,bool trip,int roots,long long pairs) const
{
  const Species *sp=agv->sys->species[0];
  QList<QPair<QString,QString> > used;
  used<<qMakePair(tr("SCF method"),tr("ADFT · %1 · closed shell").arg(qm->scf->method))
      <<qMakePair(tr("Basis"),QString::fromLatin1(sp->basisname))
      <<qMakePair(tr("Auxiliary basis"),tr("generated, %1 functions").arg(agv->sys->auxis_unique?agv->sys->auxis_unique->nco:0))
      <<qMakePair(tr("Grid"),QString("%1x%2 %3").arg(qm->grid_radial).arg(qm->grid_angular).arg(qm->GridRadialName()))
      <<qMakePair(tr("G⁻¹ solver"),QString(agv->sys->GMatrixSolverName()))
      <<qMakePair(tr("SCF algorithm"),QString("DIIS %1 · %2 %3").arg(qm->scf->DIISEnabled()?"ON":"OFF",tr("damping"),qm->scf->FockDampingEnabled()?"ON":"OFF"))
      <<qMakePair(tr("Kernel cut ρmin"),QString::number(agv->sys->adpt_kernel_rho_min,'g',6))
      <<qMakePair(tr("Problem solved"),tr("%1 · %2 · %3 of %4 pairs").arg(tda?"TDA":"Casida",trip?tr("triplets"):tr("singlets")).arg(roots).arg(pairs));
  return used;
}

void WinTDDFT::Compute()
{
  Sync();
  if (running || agv->winqm->TaskRunning() || !qm->tddft->Refusal().empty()) return;
  TDOptions o;
  o.tda=approx->currentIndex()==1; o.triplet=spin->currentIndex()==1;
  o.nstates=nstates->value(); o.max_iter=maxIter->value();
  o.tolerance=Number("TD_TOLERANCE","1e-05"); o.ortho_tol=Number("TD_ORTHO_TOL","1e-08"); o.alpha_tol=Number("TD_ALPHA_TOL","0.0001");

  Species *sp=agv->sys->species[0];
  const long long pairs=(long long)sp->npart[ALPHA]*(sp->nmo[ALPHA]-sp->npart[ALPHA]);
  const int roots=int(min<long long>(o.nstates,pairs));
  results->Start(Reference(o.tda,o.triplet,roots,pairs),o.tolerance,o.triplet);
  triplet=o.triplet;
  for (QWidget *w=results->parentWidget();w;w=w->parentWidget())
    if (QTabWidget *t=qobject_cast<QTabWidget*>(w)) { t->setCurrentWidget(results); break; }

  dir.reset(new QTemporaryDir);
  const string base=QFile::encodeName(dir->filePath("res")).toStdString();
  cancel=false; stopped=false; have=false; running=true;
  status->setText(o.nstates>pairs ? tr("Calculating… see Telemetry. Only %1 pairs exist: all of them are computed.").arg(pairs)
                                  : tr("Calculating… see Telemetry."));
  Lock(true);
  o.progress=[this,roots](int i,int subspace,int converged,double worst){
    QMetaObject::invokeMethod(this,[=]{ results->Iteration(i,subspace,converged,roots,worst); },Qt::QueuedConnection);
    return !cancel.load();
  };
  Join();
  TDDFT *engine=qm->tddft;
  worker=std::thread([this,engine,o,base]{
    bool certified=false; QString failure;
    try { certified=engine->Run(o,base.c_str()); }
    catch (const exception& e) { failure=QString::fromLocal8Bit(e.what()); }
    QMetaObject::invokeMethod(this,[=]{ Finish(certified,failure); },Qt::QueuedConnection);
  });
}

void WinTDDFT::Stop()
{
  if (!running) return;
  cancel=true; stopped=true;
  status->setText(tr("Stopping at the next iteration…"));
}

void WinTDDFT::Finish(bool certified,const QString& failure)
{
  Join();
  running=false;
  Lock(false);
  Show(certified,failure);
  agv->winplot->RebuildLayers(false);   // las densidades anteriores ya no valen
  agv->winplot->RefreshFields();
  agv->viewer->Redraw();
  Sync();
}

// el .agvchk trae los textos de la corrida: se muestran como recien hechos
void WinTDDFT::LoadedCheckpoint()
{
  have=stopped=false; saveButton->setEnabled(false); results->Clear();
  const Species *sp=agv->sys->species.empty()?0:agv->sys->species[0];
  const auto& set=qm->results.settings;
  if (!sp || !sp->excited.Count() || !set.count(string("tddft")+FILES[0]) || !set.count(string("tddft")+FILES[2])) return;
  dir.reset(new QTemporaryDir);
  for (const char *suffix:FILES)
  {
    const auto text=set.find(string("tddft")+suffix);
    QFile f(dir->filePath("res")+suffix);
    if (text!=set.end() && f.open(QIODevice::WriteOnly)) f.write(text->second.c_str());
  }
  const QString method=QString::fromStdString(set.at(string("tddft")+FILES[2]));
  const ExcitedStates &e=sp->excited;
  triplet=e.triplet;
  const double tau=method.section("CHECK residual: ",1).section("(tolerance ",1).section(')',0,0).toDouble();
  results->Start(Reference(method.contains("problem: TDA"),triplet,e.Count(),(long long)e.no*e.nv),tau>0?tau:1e-5,triplet);
  Show(!method.contains(QRegularExpression("CHECK [^\n]* FAIL")),QString());
}

void WinTDDFT::Show(bool certified,const QString& failure)
{
  const QString base=dir->filePath("res");
  const QStringList csv=Lines(base+FILES[0]),method=Lines(base+FILES[2]);
  Species *sp=agv->sys->species[0];
  have=failure.isEmpty() && csv.size()>1 && sp->excited.Count()>0;
  if (!have)
  {
    const QString why=tr("✕ The calculation failed. %1").arg(failure);
    results->Say(why); status->setText(why);
  }
  else
  {
    run=sp->excited.run;
    const double homo=sp->moe[ALPHA][sp->npart[ALPHA]-1];
    const QString verdict=stopped && !certified ? tr("■ Stopped: roots that did not reach τ are marked as not converged.")
                          : certified ? tr("✓ Certified · %1 states").arg(csv.size()-1)
                                      : tr("✕ Not certified: see the certification table.");
    results->Finish(method,csv,-homo*27.211386245988,verdict);
    status->setText(verdict);
  }
  saveButton->setEnabled(have);
}

void WinTDDFT::Save()
{
  if (!have || !dir) return;
  QString base=QFileDialog::getSaveFileName(this,tr("Save results"),QDir::currentPath()+"/excitations",tr("All Files (*.%1)").arg("*"));
  if (base.isEmpty()) return;
  QStringList failed;
  for (const char *suffix:FILES)
  {
    const QString from=dir->filePath("res")+suffix,to=base+suffix;
    if (!QFile::exists(from)) continue;   // el triplete no tiene espectro
    QFile::remove(to);
    if (!QFile::copy(from,to)) failed<<to;
  }
  status->setText(failed.isEmpty() ? tr("Results saved to %1").arg(base) : tr("Could not write %1").arg(failed.join(", ")));
}
#endif
