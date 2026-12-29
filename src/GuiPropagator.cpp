/*
This file is part of Agave software.
*/
#include <GuiPropagator.h>
#include <GuiCriteria.h>
#include <GuiFock.h>
#include <GuiInput.h>
#include <Agave.h>
#include <Propagator.h>
#include <PropagatorRun.h>
#include <QM.h>
#include <SCF.h>
#include <WinGeo.h>
#include <WinProp.h>
#include <WinQM.h>
#include <atomic>
#include <cstring>
#include <memory>
#include <sstream>
#include <QCheckBox>
#include <QComboBox>
#include <QDir>
#include <QFile>
#include <QFileDialog>
#include <QFormLayout>
#include <QFutureWatcher>
#include <QHBoxLayout>
#include <QLabel>
#include <QLineEdit>
#include <QPointer>
#include <QPushButton>
#include <QTemporaryDir>
#include <QToolButton>
#include <QVBoxLayout>
#include <QtConcurrent>
using namespace std;

namespace {
// Fold of every key; a key the table does not name lands in Output.
const char* FoldOf(const string& key)
{
  // the Fock selector writes these, so they have no editor of their own
  static const char* fock=" PROCESS INITIAL_MULTIPLETS INITIAL_MS_COMPONENTS PARTICLE_SPIN FINAL_MULTIPLETS ROUTE_MODE ACTIVE_PROTON_ORBITALS ";
  static const char* theory=" METHOD REFERENCE_METHOD CI_LEVEL SPECIES MOLECULE INITIAL_PARTICLES INITIAL_STATE_SOURCE SPIN_ADAPTATION"
    " ACTIVE_ELECTRON_ORBITALS ORBITAL_POLICY ORBITAL_SOURCE FOCK_MAX_DETERMINANTS ";
  static const char* convergence=" NROOTS_INITIAL NROOTS_FINAL EIGENSOLVER ROOT_ENERGY_WINDOW POLE_SOLVER"
    " OMEGA_MIN OMEGA_MAX OMEGA_POINTS ETA ETA_SCAN ACTIVE_SPACE_SCAN ";
  static const char* thresholds=" POLE_TOL SPIN_CONTAMINATION_MAX RESIDUE_CUTOFF METRIC_THRESHOLD HERMITICITY_TOL"
    " SUM_RULE_ABS_TOL SUM_RULE_REL_TOL ETA_SHIFT_TOL ACTIVE_SPACE_SHIFT_TOL ";
  const string k=" "+key+" ";
  return strstr(fock,k.c_str())?"Fock space":strstr(theory,k.c_str())?"Theory":strstr(convergence,k.c_str())?"Convergence":strstr(thresholds,k.c_str())?"Post-SCF":"Output";
}

struct Panel
{
  Agave* agv=0;
  QWidget* page=0;
  QWidget* fock=0;
  QLabel* status=0;
  QToolButton* enable=0;
  QPushButton *go=0,*stop=0,*save=0;
  vector<pair<string,QWidget*> > editors;
  QFutureWatcher<bool>* watcher=0;
  QTemporaryDir scratch;                 // lives as long as the page: the last run stays there until saved
  atomic<bool> cancel{false};
  string run_status;                     // written by the worker, read after it finished
  bool have=false;                       // the scratch folder holds a finished run
  vector<QPointer<QWidget> > locked;     // what a run disabled around the page, to give back exactly that
  GuiPropagator::Tell tell;
  QString Base() const { return scratch.path()+"/g1pp"; }
};

// Shows what the session holds: after an edit elsewhere (Preview, criteria rows, Open) and after a refused value.
void Sync(Panel* p)
{
  PropagatorSettings s; string error;
  if (!GuiInput::Propagator(s,error)) { p->status->setText(QString::fromStdString(error)); return; }
  { QSignalBlocker b(p->enable); p->enable->setChecked(s.Flag("ENABLE")); p->enable->setText(s.Flag("ENABLE")?"G1PP ON":"G1PP OFF"); }
  for (const auto& e:p->editors)
  {
    QSignalBlocker b(e.second);
    const QString v=QString::fromStdString(s.Text(e.first));
    if (QCheckBox* c=qobject_cast<QCheckBox*>(e.second)) c->setChecked(s.Flag(e.first));
    else if (QComboBox* c=qobject_cast<QComboBox*>(e.second)) c->setCurrentIndex(c->findText(v));
    else if (QLineEdit* c=qobject_cast<QLineEdit*>(e.second)) c->setText(v);
  }
  GuiFock::Sync(p->fock);
}

// No Q_OBJECT: it only re-reads the session when shown.
struct Page : QWidget
{
  Panel panel;
  explicit Page(QWidget* parent) : QWidget(parent) {}
  ~Page() { panel.cancel=true; if (panel.watcher) panel.watcher->waitForFinished(); }   // the worker holds a pointer to panel
  void showEvent(QShowEvent* e) override { QWidget::showEvent(e); Sync(&panel); }
};

void Set(Panel* p,const string& key,const QString& value)
{
  string error;
  if (!GuiInput::SetKey(p->agv,key,value.toStdString(),error)) p->status->setText(QString::fromStdString(error));
  else p->status->setText(QObject::tr("%1 written to the PROPAGATOR block.").arg(QString::fromStdString(key)));
  Sync(p);
}

void Running(Panel* p,bool on)
{
  p->go->setEnabled(!on); p->stop->setEnabled(on); p->save->setEnabled(!on && p->have);
  p->enable->setEnabled(!on); p->fock->setEnabled(!on);
  for (const auto& e:p->editors) e.second->setEnabled(!on);
  if (p->agv->wingeo) p->agv->wingeo->setEnabled(!on);
  if (p->agv->winqm) p->agv->winqm->SetTaskMode(p->agv->winqm->winprop,on);
  // SetTaskMode leaves the whole Properties page live: lock everything on it but this page (MP2, the legacy
  // properties and the tab bar), so no second task starts on the same QM.
  if (on)
    for (QWidget* w=p->page;w && w->parentWidget() && w!=p->agv->winqm->winprop;w=w->parentWidget())
      for (QObject* o:w->parentWidget()->children())
        if (QWidget* s=qobject_cast<QWidget*>(o)) if (s!=w && s->isEnabled()) { s->setEnabled(false); p->locked.push_back(s); }
  if (!on) { for (const QPointer<QWidget>& s:p->locked) if (s) s->setEnabled(true); p->locked.clear(); }
}

void Go(Panel* p)
{
  if (p->watcher->isRunning()) return;
  QM* qm=p->agv->qm;
  auto settings=make_shared<PropagatorSettings>(); auto plan=make_shared<PropagatorPlan>(); string error;
  // every task that runs on the QM (SCF, OPT, MP2) locks the geometry editor first
  if (p->agv->wingeo && !p->agv->wingeo->isEnabled()) { p->status->setText(QObject::tr("Another calculation is running.")); return; }
  if (!GuiInput::Propagator(*settings,error)) { p->status->setText(QString::fromStdString(error)); return; }
  if (!settings->Flag("ENABLE")) { p->status->setText(QObject::tr("Switch G1PP ON first.")); return; }
  if (!BuildPropagatorPlan(*settings,*plan,error)) { p->status->setText(QString::fromStdString(error)); return; }
  bool any=false;
  for (const RouteDefinition& r:plan->routes) any=any || r.status=="READY";
  if (!any) { p->status->setText(QObject::tr("Nothing is selected in Fock space: choose an initial state.")); return; }
  if (!qm || !qm->scf || !qm->scf->Converged()) { p->status->setText(QObject::tr("Converge a Hartree–Fock reference first.")); return; }
  if (!p->scratch.isValid()) { p->status->setText(QObject::tr("Cannot create a scratch folder for the run.")); return; }
  p->cancel=false; p->have=false; p->run_status.clear();
  Running(p,true);
  p->status->setText(QObject::tr("G1PP running"));
  if (p->tell)
    p->tell("start",QString("MODEL FCI_SECTOR SUM_RULES")+(settings->Flag("ETA_SCAN")?" ETA_SCAN":"")+(settings->Flag("ACTIVE_SPACE_SCAN")?" ACTIVE_SPACE":""),QString());
  const QByteArray base=QFile::encodeName(p->Base());
  p->watcher->setFuture(QtConcurrent::run([p,qm,settings,plan,base]()->bool
  {
    const PropagatorStage stage=[p](const string& s)->bool
    {
      const QString text=QObject::tr("G1PP running: %1").arg(QString::fromStdString(s));
      QMetaObject::invokeMethod(p->status,[p,text](){ p->status->setText(text); },Qt::QueuedConnection);
      if (p->tell && !p->cancel) p->tell("stage",QString::fromStdString(s),QString());   // after Stop or while the page is being destroyed nobody is told
      return !p->cancel;
    };
    const PropagatorPartial partial=[p](const string& table,const string& csv)
    { if (p->tell && !p->cancel) p->tell("partial",QString::fromStdString(table),QString::fromStdString(csv)); };
    return RunPropagator(qm,*settings,*plan,base.constData(),p->run_status,stage,partial);
  }));
}

void Finished(Panel* p)
{
  p->have=p->watcher->future().result();
  Running(p,false);
  p->status->setText(QString("G1PP: %1").arg(QString::fromStdString(p->run_status)));
  if (p->tell) p->tell("finished",p->Base(),QString::fromStdString(p->run_status));
}

// Only the propagator's own .txt and .csv; the .agvchk with every calculation is the global button's.
void Save(Panel* p)
{
  const QString to=QFileDialog::getSaveFileName(p->page,QObject::tr("Save G1PP results"),"g1pp_result",QObject::tr("Result base name (*)"));
  if (to.isEmpty()) return;
  const QDir dir(p->scratch.path());
  int copied=0,failed=0;
  for (const QString& f:dir.entryList(QStringList() << "g1pp_propagator_*.txt" << "g1pp_propagator_*.csv",QDir::Files))
  {
    const QString dest=to+f.mid(4);   // g1pp_propagator_x -> <to>_propagator_x
    const QString part=dest+".part";   // an earlier result at dest goes only once its replacement is on disk
    QFile::remove(part);
    if (QFile::copy(dir.filePath(f),part) && (!QFile::exists(dest) || QFile::remove(dest)) && QFile::rename(part,dest)) copied++;
    else { QFile::remove(part); failed++; }
  }
  p->status->setText(failed?QObject::tr("%1 of %2 G1PP files could not be written.").arg(failed).arg(copied+failed)
                           :QObject::tr("%1 G1PP files saved as %2_propagator_*").arg(copied).arg(to));
}
}

namespace GuiPropagator {

QWidget* Create(Agave* agv,QWidget* parent,Tell tell)
{
  Page* page=new Page(parent);
  page->setObjectName("G1ppPanel");
  Panel* p=&page->panel;
  p->agv=agv; p->page=page; p->tell=tell;
  QVBoxLayout* root=new QVBoxLayout(page);
  p->status=new QLabel(QObject::tr("Proton propagator (G1PP). Runs after a converged Hartree–Fock reference."),page);
  p->status->setObjectName("G1ppStatus"); p->status->setWordWrap(true);
  root->addWidget(p->status);
  p->enable=new QToolButton(page); p->enable->setObjectName("G1ppEnable"); p->enable->setCheckable(true);
  root->addWidget(p->enable);
  QObject::connect(p->enable,&QToolButton::toggled,page,[p](bool on){ Set(p,"ENABLE",on?"YES":"NO"); });

  map<string,QFormLayout*> folds;
  for (const char* name:{"Fock space","Theory","Convergence","Output"})
  {
    QToolButton* head=new QToolButton(page);
    head->setObjectName("SectionToggle"); head->setText(QObject::tr(name)); head->setCheckable(true);
    head->setToolButtonStyle(Qt::ToolButtonTextBesideIcon);
    head->setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Fixed);
    QWidget* body=new QWidget(page);
    folds[name]=new QFormLayout(body);
    const bool open=string(name)=="Fock space";
    head->setChecked(open); head->setArrowType(open?Qt::DownArrow:Qt::RightArrow); body->setVisible(open);
    QObject::connect(head,&QToolButton::toggled,body,[head,body](bool on){ body->setVisible(on); head->setArrowType(on?Qt::DownArrow:Qt::RightArrow); });
    root->addWidget(head); root->addWidget(body);
  }
  root->addWidget(GuiCriteria::Thresholds(agv,"PROPAGATOR"));
  p->fock=GuiFock::Create(agv,page,[p](const QString& what){ p->status->setText(what); Sync(p); });
  folds["Fock space"]->addRow(p->fock);
  for (const Keyword& k:PropagatorKeywords())
  {
    const string key=k.name;
    if (key=="ENABLE" || string(FoldOf(key))=="Fock space" || string(FoldOf(key))=="Post-SCF") continue;   // umbrales: GuiCriteria::Thresholds
    QWidget* editor=0;
    if (k.type==KeywordType::Bool)
    {
      QCheckBox* c=new QCheckBox(page); editor=c;
      QObject::connect(c,&QCheckBox::toggled,page,[p,key](bool on){ Set(p,key,on?"YES":"NO"); });
    }
    else if (k.type==KeywordType::Enum)
    {
      QComboBox* c=new QComboBox(page); editor=c;
      c->addItems(QString(k.allowed).split(' ',QString::SkipEmptyParts));
      QObject::connect(c,QOverload<int>::of(&QComboBox::activated),page,[p,key,c](int){ Set(p,key,c->currentText()); });
    }
    else
    {
      QLineEdit* c=new QLineEdit(page); editor=c;
      c->setProperty("decimal",k.type==KeywordType::Real || k.type==KeywordType::PositiveReal || k.type==KeywordType::NonNegativeReal);
      c->setPlaceholderText(QString("%1 %2").arg(k.default_value,k.unit).trimmed());
      QObject::connect(c,&QLineEdit::editingFinished,page,[p,key,c](){ if (c->isModified()) Set(p,key,c->text()); });   // empty: back to the default
    }
    editor->setObjectName(QString("G1pp_%1").arg(k.name));
    QString tip=k.help;
    if (*k.unit) tip+=QString(" [%1]").arg(k.unit);
    if (*k.dependency) tip+=QString("\n%1").arg(k.dependency);
    if (*k.allowed && k.type!=KeywordType::Enum) tip+=QString("\n%1").arg(k.allowed);
    editor->setToolTip(tip);
    QLabel* label=new QLabel(k.name,page); label->setToolTip(tip);
    folds[FoldOf(key)]->addRow(label,editor);
    p->editors.push_back(make_pair(key,editor));
  }

  QHBoxLayout* keys=new QHBoxLayout;
  p->go=new QPushButton(QObject::tr("Go"),page); p->go->setObjectName("G1ppGo");
  p->stop=new QPushButton(QObject::tr("Stop"),page); p->stop->setObjectName("G1ppStop");
  p->save=new QPushButton(QObject::tr("Save results"),page); p->save->setObjectName("G1ppSave");
  p->stop->setEnabled(false); p->save->setEnabled(false);
  p->stop->setToolTip(QObject::tr("Cancels between stages and between active-space sizes; nothing is kept from a cancelled run."));
  p->save->setToolTip(QObject::tr("Copies the .txt and .csv files of the last finished G1PP run. The .agvchk is saved with the global button."));
  keys->addWidget(p->go); keys->addWidget(p->stop); keys->addWidget(p->save); keys->addStretch(1);
  root->addLayout(keys);
  root->addStretch(1);

  p->watcher=new QFutureWatcher<bool>(page);
  QObject::connect(p->go,&QPushButton::clicked,page,[p](){ Go(p); });
  QObject::connect(p->stop,&QPushButton::clicked,page,[p](){
    p->cancel=true; p->stop->setEnabled(false); p->status->setText(QObject::tr("Stop requested: the run ends when the current stage does.")); });
  QObject::connect(p->save,&QPushButton::clicked,page,[p](){ Save(p); });
  QObject::connect(p->watcher,&QFutureWatcher<bool>::finished,page,[p](){ Finished(p); });
  Sync(p);
  return page;
}
}
