#if not defined(BATCH)
#include <QtWidgets>
#include <algorithm>
#include <sstream>
#include <QM.h>
#include <Agave.h>
#include <WinQM.h>
#include <OPT.h>
#include <SCF.h>
#include <RelaxedScan.h>
#include <System.h>
#include <Structure.h>
#include <Units.h>
#include <Viewer.h>
#include <WinPlot.h>
#include <WinGeo.h>
#include <WinOPT.h>
#include <GuiReflow.h>
#include <GuiInput.h>
#include <QEventLoop>
#include <QThread>
#include <memory>

using namespace std;

WinOPT::WinOPT(Agave* a,QM* q):QWidget(0),agv(a),qm(q)
{
  setWindowTitle("OPT / Relaxed scan");
  running=false; graphical=false;
  timer=new QTimer(this);
  connect(timer,&QTimer::timeout,this,&WinOPT::Step);
  QVBoxLayout* main=new QVBoxLayout(this);
  Reflow* buttons=new Reflow;   // gate 1366×768: wraps in a narrow Input Builder
  const auto button=[this](const QString& label,void (WinOPT::*slot)()){
    QToolButton* b=new QToolButton(this); b->setText(tr(label.toUtf8())); b->setObjectName("Opt"+QString(label).remove(' '));
    if (slot) connect(b,&QToolButton::clicked,this,slot);
    return b; };
  buttons->addWidget(button("Setup",&WinOPT::Setup)); buttons->addWidget(button("Step",&WinOPT::Step));
  buttons->addWidget(button("Start",&WinOPT::Start)); buttons->addWidget(button("Stop",&WinOPT::Stop));
  QToolButton* scan=button("Scan",0); buttons->addWidget(scan);
  connect(scan,&QToolButton::clicked,this,[this](){ ConfigureScan(); });
  QToolButton* gradients=new QToolButton(this);
  gradients->setText(tr("Gradients (planned)"));
  gradients->setToolTip(tr("The gradient interface belongs to OPT; its dedicated controls are deferred."));
  gradients->setEnabled(false);buttons->addWidget(gradients);
  main->addLayout(buttons);
  status=new QLabel(tr("Setup starts a new optimization; Stop pauses between cycles."),this);
  status->setObjectName("OptStatus"); status->setWordWrap(true); main->addWidget(status);
  gbox=new QCheckBox(tr("Update molecular view"),this); connect(gbox,&QCheckBox::clicked,this,&WinOPT::SetGraphical); main->addWidget(gbox);
  cells=new GuiCriteria::Cells(agv,this,nullptr);
  cells->Block(tr("METHOD"),"OPT",GuiCriteria::Method,main);
  cells->Block(tr("CONVERGENCE"),"OPT",GuiCriteria::Convergence,main);
  cells->Block(tr("CERTIFICATION"),"OPT",GuiCriteria::Certification,main);
  main->addWidget(cells->Advanced("OPT",this));
  QLabel* note=new QLabel(tr("The SCF of every step uses the criteria of the SCF tab. Progress and graphs are in Telemetry."),this);
  note->setObjectName("MetricCaption"); note->setWordWrap(true); main->addWidget(note);
  main->addWidget(button("Save results",&WinOPT::SaveResults),0,Qt::AlignLeft);
  main->addStretch(1);
  Refresh();
  QTimer* ready=new QTimer(this); ready->start(200); connect(ready,&QTimer::timeout,this,&WinOPT::Refresh);
}
// step/start con scf convergido y algo pendiente; stop solo en marcha
void WinOPT::Refresh()
{
  for(const char* name:{"OptSetup","OptScan","OptSaveresults"}) if(QToolButton* b=findChild<QToolButton*>(name)) b->setEnabled(!busy);
  if(busy) {   // el motor es del otro hilo: no leerlo
    findChild<QToolButton*>("OptStep")->setEnabled(false);
    findChild<QToolButton*>("OptStart")->setEnabled(false);
    findChild<QToolButton*>("OptStop")->setEnabled(running);
    return;
  }
  if(!isEnabled()) return;   // otra tarea: scf puede estar en otro hilo
  // solo las opciones que usa el algoritmo elegido: BFGS LBFGS RFO PRFO
  const QString method=QString::fromStdString(GuiInput::Remembered("OPT_METHOD")).toUpper();
  const int k=method=="LBFGS"?1:method=="RFO"?2:method=="PRFO"?3:0;
  const struct { const char *key,*used; } only[]={{"OPT_HESSIAN","0011"},{"OPT_UPDATE","0011"},{"OPT_LINESEARCH","1100"},
    {"OPT_STEP","1100"},{"OPT_FOLLOW","0001"},{"SCAN_TS","0000"},{"OPT_TRUST_RMS","1100"},{"OPT_ARMIJO","1100"},{"CONSTRAINT_TOLERANCE","1100"}};
  for(const auto& o:only) GuiCriteria::Cells::ShowEverywhere(o.key,o.used[k]=='1');
  for(QLabel* l:findChildren<QLabel*>("SectionHeader")) if(l->text()==tr("CERTIFICATION")) l->setVisible(k<2);
  if(k!=shown) { shown=k;   // la altura de la pestana cambia con las filas
    for(QWidget* w=this;w;w=w->parentWidget()) { if(w->layout()) w->layout()->invalidate(); w->updateGeometry(); } }
  const bool more=qm->scan->axes.empty() ? !(qm->opt->Converged() || qm->opt->Stopped()) : !qm->scan->Completed();
  const bool can=!running && more && qm->setup && qm->scf->Converged();
  findChild<QToolButton*>("OptStep")->setEnabled(can);
  findChild<QToolButton*>("OptStart")->setEnabled(can);
  findChild<QToolButton*>("OptStop")->setEnabled(running);
}
void WinOPT::Setup()
{
  if(busy) return;
  Stop(); qm->scan->Reset(); qm->opt->Setup(); GuiInput::ApplyOpt(agv);
  qm->results.Clear(); qm->results.optimizing=true;
  if(qm->setup) { qm->scf->WriteEnergyReport(true); qm->results.UpdateModel(qm); }
  emit reset();
  status->setText(tr("Ready. Scan settings are retained; an empty scan performs ordinary OPT."));
}
void WinOPT::Step()
{
  if(busy) return;
  if(!qm->setup || !qm->scf->Converged()) { Stop(); status->setText(tr("Converge SCF before optimizing.")); return; }
  if(!qm->scan->axes.empty()) {
    if(!qm->scan->Active() && !qm->scan->Completed() && qm->scan->Point()==0) {
      string error;
      if(!qm->scan->Start(error)) { Stop(); status->setText(QString::fromStdString(error)); return; }
    }
    if(!qm->scan->Active()) { Stop(); return; }
  } else if(qm->opt->Stopped() || qm->opt->Converged()) { Stop(); return; }
  // el paso corre en otro hilo y la gui sigue atendiendo eventos
  Lock(true); busy=true; Refresh();
  {
    const bool scan=!qm->scan->axes.empty();
    std::unique_ptr<QThread> worker(QThread::create([this,scan](){ if(scan) qm->scan->Step(); else qm->opt->Step(); }));
    QEventLoop loop; connect(worker.get(),&QThread::finished,&loop,&QEventLoop::quit);
    worker->start(); loop.exec(); worker->wait();
  }
  busy=false;
  OPT* opt=qm->opt;
  double e=qm->results.trajectory.empty()?qm->scf->OptimizationEnergy():qm->results.trajectory.back().energy;
  status->setText(tr("Criterion ratio ≤ 1 meets its threshold. %1").arg(
    QString::fromStdString(qm->scan->axes.empty()?opt->LastReason():qm->scan->Status())));
  const bool done=(qm->scan->axes.empty() && (opt->Converged() || opt->Stopped())) || (!qm->scan->axes.empty() && !qm->scan->Active());
  OptSnapshot s;
  s.point=qm->results.scan_point; s.cycle=opt->Cycle(); s.scf_cycle=qm->scf->Cycle(); s.scf_max=qm->scf->MaxCycles(); s.energy=e;
  s.max_force=opt->CurrentMaxForce(); s.rms_force=opt->CurrentRMSForce(); s.max_disp=opt->JudgedMaxDisplacement(); s.rms_disp=opt->JudgedRMSDisplacement();
  s.tol_max_force=opt->MaxForceTolerance(); s.tol_rms_force=opt->RMSForceTolerance();
  s.tol_max_disp=opt->MaxDisplacementTolerance(); s.tol_rms_disp=opt->RMSDisplacementTolerance();
  for(const Atom* atom:qm->sys->mol->atom) { s.xyz.push_back(atom->x); s.xyz.push_back(atom->y); s.xyz.push_back(atom->z); }
  for(const ScanAxis& axis:qm->scan->axes) {
    QStringList n; for(int k:axis.atoms) n<<QString::number(k+1);
    s.axes<<n.join(' ');
  }
  s.done=done; s.converged=opt->Converged(); s.reason=QString::fromStdString(opt->LastReason());
  if(!qm->results.trajectory.empty())   // nothing captured in this run: the file on disk belongs to an older job
    s.trajectory=QString::fromStdString(opt->OutputBase()+"_opt_trajectory.xyz");
  emit stepDone(s);
  if(agv->winplot) {   // one frame per step; the field box stays where it was
    if(graphical)agv->winplot->SetupPlot();
    agv->winplot->LiveFrame(tr("OPT step %1").arg(opt->Cycle()),graphical);
    const QString wall=agv->winplot->WallWarning();
    if(!wall.isEmpty()) { status->setText(status->text()+" "+wall); agv->Report("%s",wall.toLocal8Bit().constData()); }
  }
  agv->viewer->Redraw();
  if((qm->scan->axes.empty() && (opt->Converged() || opt->Stopped())) ||
     (!qm->scan->axes.empty() && !qm->scan->Active())) Stop();
  if(!running) Lock(false);
  Refresh();
}
void WinOPT::Start() { if(!running && !busy) { running=true; Lock(true); timer->start(40); Refresh(); } }
// con un paso en curso solo se anota: Step libera al terminar
void WinOPT::Stop() { running=false; timer->stop(); if(!busy) Lock(false); Refresh(); }
void WinOPT::Lock(bool on)
{
  if(on==locked) return;
  locked=on;
  emit runStateChanged(on);
  if(!agv) return;
  if(agv->winqm) agv->winqm->SetTaskMode(this,on);
  if(agv->wingeo) agv->wingeo->setEnabled(!on);
  if(agv->winplot) agv->winplot->setEnabled(!on);
}
void WinOPT::SetGraphical() { graphical=gbox->isChecked(); }
void WinOPT::SaveResults()
{
  if(busy) return;
  Stop();
  QString base=QFileDialog::getSaveFileName(this,tr("Result base name"),QString::fromStdString(qm->opt->OutputBase()));
  if(base.isEmpty())return;
  if(base.endsWith(".agvchk"))base.chop(7);
  qm->opt->SetOutputBase(base.toLocal8Bit().constData());
  if(!qm->scf->SaveResults(base.toLocal8Bit().constData()))QMessageBox::warning(this,tr("Save"),tr("Could not save all results."));
}
void WinOPT::ConfigureScan(const std::vector<size_t>& pick)
{
  if(busy) return;
  Stop();
  if(qm->scan->Active()) { status->setText(tr("Use Setup before changing an active scan.")); return; }
  QDialog dialog(this); dialog.setObjectName("RelaxedScanDialog"); dialog.setWindowTitle(tr("Relaxed scan: optimize all remaining coordinates"));
  QVBoxLayout layout(&dialog);
  QLabel note(tr("Atoms: 1-based indices. Distance in Å; angles/dihedrals in degrees.\nChoose one or two coordinates. 'None' disables that axis."),&dialog); layout.addWidget(&note);
  QTableWidget table(2,5,&dialog); table.setObjectName("ScanTable");
  // row of the picked atoms: the same coordinate if already there, else the first free one
  int picked=-1; ScanAxis now;
  if(pick.size()>=2 && pick.size()<=4) {
    now.kind=ScanAxis::Kind(pick.size()); for(size_t i:pick)now.atoms.push_back(int(i));
    vector<double> x; string error; double v;
    for(Atom* a:qm->sys->mol->atom) { x.push_back(a->x); x.push_back(a->y); x.push_back(a->z); }
    now.first=now.last=1;
    if(!now.Valid(qm->sys->mol->Natom(),error) || !now.Value(x,v)) { status->setText(tr("Those atoms do not define that coordinate.")); agv->wingeo->Say(status->text()); return; }
    now.first=now.last=v;
    picked=int(qm->scan->axes.size());
    for(size_t i=0;i<qm->scan->axes.size();++i) if(qm->scan->axes[i].kind==now.kind && qm->scan->axes[i].atoms==now.atoms) picked=int(i);
    if(picked>1) { agv->wingeo->Say(tr("At most two fixed or scanned coordinates.")); return; }
  }
  table.setHorizontalHeaderLabels({tr("Coordinate"),tr("Atoms"),tr("From"),tr("To"),tr("Points")});
  for(int row=0;row<2;++row) {
    QComboBox* type=new QComboBox(&table); type->addItems({tr("None"),tr("Distance"),tr("Angle"),tr("Dihedral")}); table.setCellWidget(row,0,type);
    QString atoms; double first=1,last=1.2; int points=3;
    if(size_t(row)<qm->scan->axes.size() || row==picked) {
      const ScanAxis& a=size_t(row)<qm->scan->axes.size()?qm->scan->axes[row]:now; type->setCurrentIndex(int(a.kind)-1);
      for(int atom:a.atoms)atoms+=QString::number(atom+1)+" ";
      first=a.kind==ScanAxis::Distance?BohrToAngstrom(a.first):RadianToDegree(a.first);
      last=a.kind==ScanAxis::Distance?BohrToAngstrom(a.last):RadianToDegree(a.last); points=a.points;
    }
    table.setItem(row,1,new QTableWidgetItem(atoms));
    table.setItem(row,2,new QTableWidgetItem(QString::number(first,'g',12)));
    table.setItem(row,3,new QTableWidgetItem(QString::number(last,'g',12)));
    table.setItem(row,4,new QTableWidgetItem(QString::number(points)));
  }
  for(int row=0;row<2;++row) table.cellWidget(row,0)->setMinimumWidth(120);
  table.verticalHeader()->setDefaultSectionSize(36);
  table.horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
  table.setProperty("fitted",true);   // TableFit would stretch and cut it
  table.resizeColumnsToContents();
  table.horizontalHeader()->setSectionResizeMode(0,QHeaderView::Fixed);
  table.setColumnWidth(0,140);
  table.setMinimumWidth(table.horizontalHeader()->length()+table.verticalHeader()->sizeHint().width()+8);
  layout.addWidget(&table);
  QDialogButtonBox buttons(QDialogButtonBox::Ok|QDialogButtonBox::Cancel,&dialog); layout.addWidget(&buttons);
  connect(&buttons,&QDialogButtonBox::rejected,&dialog,&QDialog::reject);
  connect(&buttons,&QDialogButtonBox::accepted,&dialog,[&](){
    vector<ScanAxis> selected;
    for(int row=0;row<2;++row) {
      int kind=static_cast<QComboBox*>(table.cellWidget(row,0))->currentIndex(); if(!kind)continue;
      ScanAxis a; a.kind=static_cast<ScanAxis::Kind>(kind+1);
      istringstream atoms(table.item(row,1)->text().toStdString()); int atom;
      while(atoms>>atom)a.atoms.push_back(atom-1);
      bool ok1,ok2,ok3; a.first=table.item(row,2)->text().replace(',','.').toDouble(&ok1); a.last=table.item(row,3)->text().replace(',','.').toDouble(&ok2); a.points=table.item(row,4)->text().toInt(&ok3);
      if(a.kind==ScanAxis::Distance) { a.first=AngstromToBohr(a.first); a.last=AngstromToBohr(a.last); }
      else { a.first=DegreeToRadian(a.first); a.last=DegreeToRadian(a.last); }
      string error;
      if(!ok1||!ok2||!ok3||!a.Valid(qm->sys->mol->Natom(),error)) { QMessageBox::warning(&dialog,tr("Scan"),QString::fromStdString(error.empty()?"Invalid numeric values":error)); return; }
      selected.push_back(a);
    }
    qm->scan->Reset(); qm->scan->axes=selected; dialog.accept();
  });
  dialog.exec();
}
#endif
