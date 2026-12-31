/*
This file is part of Agave software.
*/
#include <GuiCriteria.h>
#include <GuiInput.h>
#include <QM.h>
#include <SCF.h>
#include <WinQM.h>
#include <Agave.h>
#include <Propagator.h>
#include <QCheckBox>
#include <QGridLayout>
#include <QHBoxLayout>
#include <QComboBox>
#include <QLabel>
#include <QLineEdit>
#include <QSignalBlocker>
#include <QTimer>
#include <QToolButton>
#include <QVBoxLayout>
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <strings.h>
#include <string>
using namespace std;

namespace {
enum Kind { Num, Bool, Pick };
struct Row { const char* method; int tab; const char* key; const char* label; const char* help; const char* def; Kind kind; const char* options; };
// tab: GuiCriteria::Group.  Defaults are the ones the engine starts with.
const Row rows[]={
  {"SCF",0,"TOLERANCE","Energy |ΔE|","Energy change from the previous cycle (Eh); with Mermin, of A or Ω. Judged from cycle 3.","1e-06",Num,""},
  {"SCF",0,"RESIDUAL_TOLERANCE","Residual","RMS of the Fock–density commutator; the same limit applies to the RMS of each block.","1e-05",Num,""},
  {"SCF",0,"DENSITY_TOLERANCE","Density guard","RMS change of the density matrix, worst species and spin.","0.1",Num,""},
  {"SCF",0,"FIT_TOLERANCE","ADFT fit","RMS of the auxiliary fit (ADFT methods only).","1e-05",Num,""},
  {"SCF",0,"MINMAX_TOLERANCE","ADFT Min–Max","Min–Max gap (ADFT methods only).","1e-06",Num,""},
  {"SCF",0,"MAX_CYCLES","Max cycles","Cycles before the SCF gives up.","500",Num,""},
  {"SCF",0,"MU_TOLERANCE","Mermin: μ tolerance","Accuracy of the chemical potential solved at fixed N.","1e-10",Num,""},
  {"SCF",2,"DIIS","DIIS","Pulay extrapolation.","ON",Bool,""},
  {"SCF",2,"DIIS_START","DIIS start","First cycle that uses DIIS.","3",Num,""},
  {"SCF",2,"DIIS_SIZE","DIIS size","Stored vectors.","8",Num,""},
  {"SCF",2,"DAMPING","Fock damping","Mixes the new Fock matrix with the old one.","ON",Bool,""},
  {"SCF",2,"MIXING","Mixing","Fraction of the new Fock matrix, in [0,1]: lower damps more. No effect with Fock damping off.","0.3",Num,""},
  {"SCF",2,"LEVEL_SHIFT","Level shift (Eh)","Raises the empty electron orbitals to steady the SCF; 0 = off. Try 0.2 if it oscillates or warns of a lower state.","0",Num,""},
  {"SCF",2,"SCF_STAGNATION","Stagnation limit","Cycles without a 10 % lower residual before the automatic rescue starts; 0 = wait for Max cycles. No effect if Max cycles is below 100.","100",Num,""},
  {"SCF",2,"SCREENING","Integral screening","Skips negligible integrals.","ON",Bool,""},
  {"SCF",2,"SCREENING_TOLERANCE","Screening tolerance","Integrals below it are skipped.","1e-12",Num,""},
  {"SCF",2,"PARALLEL_INTEGRALS","Parallel integrals","Threaded integral evaluation.","ON",Bool,""},
  {"SCF",1,"SCF_STREAK","Certification streak","Consecutive passing cycles needed.","2",Num,""},
  {"SCF",1,"ORTHONORMALITY_TOLERANCE","Orthonormality","Largest |CᵀSC − 1| element.","1e-07",Num,""},
  {"SCF",1,"IDEMPOTENCY_TOLERANCE","Idempotency","Largest |PSP − P| element.","1e-05",Num,""},
  {"SCF",1,"SYMMETRY_TOLERANCE","Symmetry of P and F","Largest asymmetry of the density and Fock matrices.","1e-09",Num,""},
  {"SCF",1,"PARTICLE_TOLERANCE","|N−N₀| particles","Largest particle-number error of the density.","1e-06",Num,""},
  {"SCF",1,"SPIN_CONTAMINATION_TOLERANCE","Spin contamination","Largest ⟨S²⟩ deviation from S(S+1).","0.05",Num,""},
  {"SCF",1,"MATRIX_DIAGNOSTICS","Matrix errors","FINAL reports orthonormality, idempotency and symmetry at the end; CYCLE records them every cycle (cycles.csv and Telemetry).","FINAL",Pick,"FINAL CYCLE"},
  {"SCF",3,"G_THRESHOLD","G⁺ threshold","Eigenvalue cut of the pseudo-inverse.","1e-12",Num,""},
  {"SCF",3,"AUX_METRIC_THRESHOLD","Linear dependence","Auxiliary-metric linear-dependence cut.","1e-08",Num,""},
  {"SCF",3,"SOLVER","G-matrix solver","Inversion of the auxiliary metric.","AUTO",Pick,"AUTO CHOLESKY EVD SVD"},
  {"SCF",3,"CERTIFY_SOLVER","Certify solver","Cross-checks the solver with a second one.","OFF",Bool,""},
  {"SCF",3,"AUX_BASIS","Auxiliary basis","Generated from the orbital basis; no named AUXIS entry needed.","GENERATED",Pick,"GENERATED"},
  {"OPT",4,"OPT_METHOD","Method","Step algorithm; a run in progress takes it at the next Setup.","BFGS",Pick,"BFGS LBFGS RFO PRFO"},
  {"OPT",4,"OPT_HESSIAN","Initial Hessian","AUTO: the one of the method.","AUTO",Pick,"AUTO NUMERIC FISCHER LINDH BAKER UNITY"},
  {"OPT",4,"OPT_UPDATE","Hessian update","AUTO: the one of the method.","AUTO",Pick,"AUTO BFGS MSP SR1"},
  {"OPT",4,"OPT_LINESEARCH","Line search","Only ARMIJO is available.","ARMIJO",Pick,"ARMIJO"},
  {"OPT",4,"OPT_STEP","Initial step","First step length (bohr²/Eh).","0.05",Num,""},
  {"OPT",4,"OPT_FOLLOW","Mode to follow","PRFO: Hessian mode climbed, from 1.","1",Num,""},
  {"OPT",4,"SCAN_TS","Scan to TS","Batch runs only: the maximum of the scan starts a PRFO search.","OFF",Bool,""},
  {"OPT",0,"OPT_MAX_FORCE","Max force","Largest gradient component (Eh/bohr).","0.0003",Num,""},
  {"OPT",0,"OPT_RMS_FORCE","RMS force","RMS gradient (Eh/bohr).","0.0001",Num,""},
  {"OPT",0,"OPT_MAX_DISPLACEMENT","Max displacement","Largest step component (bohr).","0.0012",Num,""},
  {"OPT",0,"OPT_RMS_DISPLACEMENT","RMS displacement","RMS step (bohr).","0.0008",Num,""},
  {"OPT",0,"OPT_TRUST_MAX","Trust radius (max)","Largest allowed step component (bohr).","0.2",Num,""},
  {"OPT",0,"OPT_TRUST_RMS","Trust radius (RMS)","RMS of the allowed step (bohr).","0.1",Num,""},
  {"OPT",0,"OPT_MAX_CYCLES","Max cycles","Steps before the optimization gives up.","100",Num,""},
  {"OPT",1,"OPT_ARMIJO","Armijo constant","Sufficient-decrease test of the line search, in (0,1).","0.0001",Num,""},
  {"OPT",1,"CONSTRAINT_TOLERANCE","Scan constraint","Residual of a fixed coordinate, in (0,1e-2].","1e-07",Num,""},
  {"RT",4,"RT_TIMESTEP_AS","Time step / as","Step of the propagation (attoseconds).","4",Num,""},
  {"RT",4,"RT_STEPS","Total steps","Propagate stops at this total. In an .inp this key also turns RTADFT ON.","1000",Num,""},
  {"RT",0,"RT_INNER_MAX","Inner max","Iterations of the midpoint corrector.","50",Num,""},
  {"RT",0,"RT_FOCK_TOLERANCE","Fmid RMS tolerance","RMS change of the midpoint Fock matrix.","1e-08",Num,""},
  {"RT",0,"RT_ENERGY_TOLERANCE","Inner energy tolerance / Eh","Energy change between inner iterations.","1e-07",Num,""},
  {"MP2",1,"MP2_DENOMINATOR_ZERO","Denominator = 0","Orbital-energy denominators below it are errors (Eh).","1e-12",Num,""},
  {"MP2",1,"MP2_DENOMINATOR_WARNING","Denominator warning","Smaller denominators are reported (Eh).","0.001",Num,""},
  {"MP2",1,"MP2_AMPLITUDE_WARNING","Amplitude warning","Amplitudes above it are reported.","0.2",Num,""},
  {"MP2",1,"MP2_AMPLITUDE_NONPERTURBATIVE","Amplitude non-perturbative","Amplitudes above it mark MP2 as non-perturbative.","0.5",Num,""},
  {"MP2",1,"MP2_SECTOR_SUM_TOLERANCE","Sector-sum audit","Sum over sectors against the total (Eh).","1e-10",Num,""},
  {"MP2",1,"MP2_COUNTING_TOLERANCE","Counting audit","Pair/amplitude count check (Eh).","1e-12",Num,""},
  {"MP2",1,"MP2_SPIN_TOLERANCE","Spin audit","Spin-contamination bound of the reference.","1e-06",Num,""},
  {"MP2",1,"MP2_CONTACT_TOLERANCE","Contact audit","Contact density against its audit.","1e-05",Num,""},
  {"MP2",5,"MP2_MEMORY_MB","Memory","Largest tensor allowed (MB).","512",Num,""},
  {"MP2",5,"MP2_AMPLITUDE_EXPORT","Amplitude export threshold","Smaller amplitudes are not exported; 0 exports all.","0",Num,""},
  {"MP2",5,"MP2_MAXIMUM_EXPORT_ROWS","Maximum export rows","Rows of each exported table.","200000",Num,""},
  {"ANGULAR",4,"ANGULAR_LMAX","Ylm lmax","From 0 to 4.","4",Num,""},
  {"ANGULAR",1,"ANGULAR_GRID_TOL","Grid tolerance","Largest change allowed between the main and the check grid.","1e-05",Num,""},
  {"ANGULAR",1,"ANGULAR_DEGENERACY_TOL","Degeneracy tolerance / Eh","Orbitals closer in energy than this are one degenerate subspace; their l weights are averaged.","1e-05",Num,""},
  {"ANGULAR",5,"ANGULAR_CLUSTER_TOL","Distance tolerance / bohr","Largest change of a cluster distance between meshes.","0.005",Num,""},
  {"ANGULAR",5,"ANGULAR_CLUSTER_MESH","Mesh / bohr","From 0.04 to 1.","0.05",Num,""},
  {"PROPAGATOR",0,"POLE_TOL","Pole convergence","Pole positions (Eh).","1e-08",Num,""},
  {"PROPAGATOR",1,"HERMITICITY_TOL","Hermiticity","Asymmetry of H, S² and residue matrices.","1e-12",Num,""},
  {"PROPAGATOR",1,"SUM_RULE_ABS_TOL","Sum rules, absolute","Absolute tolerance of the spectral sum rules.","1e-10",Num,""},
  {"PROPAGATOR",1,"SUM_RULE_REL_TOL","Sum rules, relative","Relative tolerance of the spectral sum rules.","1e-08",Num,""},
  {"PROPAGATOR",1,"RESIDUE_CUTOFF","Residue cutoff","Smallest residue reported.","1e-06",Num,""},
  {"PROPAGATOR",1,"METRIC_THRESHOLD","Metric threshold","Smallest eigenvalue of the proton metric kept.","1e-08",Num,""},
  {"PROPAGATOR",1,"SPIN_CONTAMINATION_MAX","Spin contamination","Largest ⟨S²⟩ deviation of a pole.","1e-06",Num,""},
  {"PROPAGATOR",1,"ETA_SHIFT_TOL","η independence","Peak shift of an isolated pole in the η scan (eV).","0.0001",Num,""},
  {"PROPAGATOR",1,"ACTIVE_SPACE_SHIFT_TOL","Active-space shift","Pole shift when the active space grows (eV).","0.001",Num,""},
};
// Criteria without an input key: shown, never edited.
struct Fixed { const char* method; const char* name; const char* text; };
const Fixed fixedRows[]={
  {"SCF","aux_metric_solve","Relative correction of the density-fitting solve G x = b; above 1e-9 the SCF stops as not reliable."},
  {"OPT","opt_convergence","Synthetic: the worst ratio of the four limits above; passes at ≤ 1."},
  {"OPT","force_verified","The force is recomputed at the accepted geometry."},
  {"OPT","gradient_complete","An incomplete gradient never passes."},
  {"OPT","scf_certified","The SCF of every geometry must be certified."},
  {"MP2","mp2_stability","Orbital Hessian not implemented: reported PARTIAL, never FAIL."},
  {"PROPAGATOR","propagator_residue_positive","Every residue must be positive."},
  {"PROPAGATOR","propagator_metric_condition","Precision bound ε·cond²·|h,g| against POLE_TOL."},
};

string Show(const Row& r,const string& v)
{
  if (r.kind!=Num || v.empty()) return v;
  char* end=0; const double x=strtod(v.c_str(),&end);
  return *end ? v : QString::number(x,'g',6).toStdString();
}
bool Same(const Row& r,const string& a,const string& b)
{
  if (r.kind!=Num) return strcasecmp(a.c_str(),b.c_str())==0;
  return strtod(a.c_str(),0)==strtod(b.c_str(),0);
}

}

namespace GuiCriteria {
struct Cells::Item { size_t row; QWidget* name; QLineEdit* edit; QCheckBox* check; QComboBox* pick; QLabel* def; QLabel* mark; QToolButton* restore; QLabel* key; QLabel* error; vector<QWidget*> all; };

static void SetEditor(const Cells::Item& it,const Row& r,const string& cur);

static vector<Cells*>& Every() { static vector<Cells*> v; return v; }

Cells::Cells(Agave* a,QWidget* owner,std::function<void()> cb,bool w) : QObject(owner), agv(a), panel(owner), changed(cb), wide(w)
{
  Every().push_back(this);
  QTimer* timer=new QTimer(this); timer->setInterval(800);
  connect(timer,&QTimer::timeout,this,[this](){ if (panel->window()->isVisible()) Refresh(); });
  timer->start();
}
Cells::~Cells() { vector<Cells*>& v=Every(); v.erase(remove(v.begin(),v.end(),this),v.end()); }

void Cells::LockAll(bool on) { for (Cells* c:Every()) c->SetLocked(on); }

void Cells::ShowEverywhere(const char* key,bool on) { for (Cells* c:Every()) c->ShowRow(key,on); }

void Cells::ShowRow(const char* key,bool on)
{
  for (const Item& it:items) if (!strcmp(rows[it.row].key,key)) for (QWidget* w:it.all) w->setVisible(on);
}

void Cells::SetLocked(bool on)
{
  locked=on;
  for (const Item& it:items)
    for (QWidget* w:{(QWidget*)it.edit,(QWidget*)it.check,(QWidget*)it.pick,(QWidget*)it.restore}) if (w) w->setEnabled(!on && !readOnly);
  if (!on) Refresh();
}

void Cells::MarkUsed() { used=GuiInput::Values(agv); used[""]=""; }

void Cells::Refresh()
{
  if (locked) return;   // the engine belongs to the task
  const map<string,string> v=GuiInput::Values(agv);
  bool stale=false;
  const auto damp=v.find("DAMPING"); const bool undamped=damp!=v.end() && !strcasecmp(damp->second.c_str(),"OFF");
  for (Item& it:items)
  {
    const Row& r=rows[it.row];
    if (it.edit && it.edit->hasFocus()) continue;
    map<string,string>::const_iterator f=v.find(r.key);
    const string cur=f==v.end()?string(r.def):f->second;
    const bool mod=!Same(r,cur,r.def);
    SetEditor(it,r,cur);
    QString def=tr("default %1").arg(QString::fromStdString(Show(r,r.def)));
    map<string,string>::const_iterator u=used.find(r.key);
    const string was=u==used.end()?string(r.def):u->second;
    if (!used.empty() && !Same(r,cur,was)) { stale=true; def+=QString::fromUtf8(" · ")+tr("judged with %1").arg(QString::fromStdString(Show(r,was))); }
    it.def->setText(def);
    it.mark->setText(mod?QString::fromUtf8("\xe2\x97\x8f"):QString());
    it.restore->setEnabled(mod && !readOnly);
    for (QWidget* w:{(QWidget*)it.edit,(QWidget*)it.check,(QWidget*)it.pick}) if (w) {
      w->setEnabled(!readOnly && !(undamped && !strcmp(r.key,"MIXING")));
      w->setToolTip(QString("%1\n%2: %3").arg(tr(r.help),QString::fromLatin1(r.key),QString::fromStdString(Show(r,r.def))));
    }
    if (it.name) it.name->setToolTip(tr(r.help));
  }
  if (onStale) onStale(stale);
}

static void SetEditor(const Cells::Item& it,const Row& r,const string& cur)
{
  if (it.edit) { QSignalBlocker b(it.edit); it.edit->setText(QString::fromStdString(Show(r,cur))); }
  if (it.check) { QSignalBlocker b(it.check); it.check->setChecked(strcasecmp(cur.c_str(),"ON")==0||cur=="1"||strcasecmp(cur.c_str(),"TRUE")==0); }
  if (it.pick) { QSignalBlocker b(it.pick); const QString v=QString::fromStdString(cur); if (it.pick->findText(v,Qt::MatchFixedString)<0) it.pick->addItem(v); it.pick->setCurrentIndex(it.pick->findText(v,Qt::MatchFixedString)); }
}

void Cells::Apply(size_t idx,const string& value)
{
  const Row& r=rows[items[idx].row]; string error;
  const bool prop=!strcmp(r.method,"PROPAGATOR");
  const bool ok=GuiInput::SetKey(agv,r.key,(prop && Same(r,value,r.def))?string():value,error);
  items[idx].error->setText(ok?QString():QString("%1: %2").arg(r.key,QString::fromStdString(error).trimmed()));
  items[idx].error->setVisible(!ok);
  if (ok && changed) changed();
  Refresh();   // a refused value goes back to what the model holds
}

void Cells::AddRow(size_t i,QGridLayout* g,int line,QWidget* name,QLabel* error,QWidget* parent)
{
  const Row& r=rows[i];
  Item it={i,name,0,0,0,new QLabel(parent),new QLabel(parent),new QToolButton(parent),new QLabel(QString::fromLatin1(r.key),parent),error,{}};
  const size_t idx=items.size();
  QWidget* editor;
  if (r.kind==Num) { it.edit=new QLineEdit(parent); editor=it.edit; it.edit->setMaximumWidth(90); it.edit->setProperty("decimal",true);
    connect(it.edit,&QLineEdit::editingFinished,this,[=](){ Apply(idx,items[idx].edit->text().trimmed().toStdString()); }); }
  else if (r.kind==Bool) { it.check=new QCheckBox(parent); editor=it.check;
    connect(it.check,&QCheckBox::toggled,this,[=](bool on){ Apply(idx,on?"ON":"OFF"); }); }
  else { it.pick=new QComboBox(parent); editor=it.pick;
    for (const QString& o:QString(r.options).split(' ')) it.pick->addItem(o);
    connect(it.pick,QOverload<int>::of(&QComboBox::activated),this,[=](int){ Apply(idx,items[idx].pick->currentText().toStdString()); }); }
  editor->setObjectName(QString("Crit_")+r.key);
  it.def->setObjectName("CritDefault"); it.def->setText(tr("default %1").arg(QString::fromStdString(Show(r,r.def)))); it.def->setToolTip(tr("Default"));
  name->setProperty("criterion",true);
  it.key->setObjectName("CritKey");
  it.mark->setObjectName("CritMod"); it.mark->setFixedWidth(12); it.mark->setToolTip(tr("Differs from the default"));
  it.restore->setFixedSize(26,22); it.restore->setProperty("compact",true); it.restore->setText(QString::fromUtf8("\xe2\x86\xba")); it.restore->setObjectName(QString("Restore_")+r.key); it.restore->setToolTip(tr("Restore the default"));
  connect(it.restore,&QToolButton::clicked,this,[=](){ Apply(idx,rows[items[idx].row].def); });
  QWidget* reset=new QWidget(parent); QHBoxLayout* h=new QHBoxLayout(reset); h->setContentsMargins(0,0,0,0); h->setSpacing(2);
  h->addWidget(it.mark); h->addWidget(it.restore); if (wide) reset->setFixedWidth(40);
  QWidget* sub=new QWidget(parent); QHBoxLayout* low=new QHBoxLayout(sub); low->setContentsMargins(0,0,0,4); low->setSpacing(10);
  low->addWidget(it.def); low->addWidget(it.key); low->addStretch(1);
  g->addWidget(editor,2*line,2); g->addWidget(reset,2*line,3);
  if (wide) g->addWidget(sub,2*line,4); else g->addWidget(sub,2*line+1,0,1,5);
  if (readOnly)   // se edita en MÉTODO
  { editor->setObjectName(QString("View_")+r.key); editor->setEnabled(false);
    it.restore->setObjectName(QString("ViewRestore_")+r.key); it.restore->hide(); }
  it.all={name,editor,reset,sub};
  items.push_back(it);
}

void Cells::Attach(QGridLayout* g,int line,const char* key,QWidget* name,QLabel* error,QWidget* parent)
{
  for (size_t i=0;i<sizeof(rows)/sizeof(rows[0]);i++)
    if (!strcmp(rows[i].key,key)) { AddRow(i,g,line,name,error,parent); return; }
}

int Cells::AttachRest(const char* method,int tab,QGridLayout* g,int line,QLabel* error,QWidget* parent)
{
  for (size_t i=0;i<sizeof(rows)/sizeof(rows[0]);i++)
  {
    if (strcmp(rows[i].method,method) || rows[i].tab!=tab) continue;
    bool used=false; for (const Item& it:items) used=used||it.row==i;
    if (used) continue;
    QLabel* name=new QLabel(tr(rows[i].label),parent); name->setObjectName("MetricCaption");
    g->addWidget(name,2*line,0);
    AddRow(i,g,line,name,error,parent); line++;
  }
  return line;
}

void Cells::Block(const QString& title,const char* method,int tab,QVBoxLayout* col)
{
  QLabel* head=new QLabel(title,panel); head->setObjectName("SectionHeader"); col->addWidget(head);
  QGridLayout* g=new QGridLayout; g->setColumnStretch(0,1); col->addLayout(g);
  QLabel* error=new QLabel(panel); error->setObjectName("CriteriaStatus"); error->setWordWrap(true); error->hide();
  AttachRest(method,tab,g,0,error,panel); col->addWidget(error);
}

QWidget* Cells::Advanced(const char* m,QWidget* parent)
{
  QWidget* all=new QWidget(parent); QVBoxLayout* col=new QVBoxLayout(all); col->setContentsMargins(0,0,0,0);
  QWidget* box=new QWidget(all); QVBoxLayout* v=new QVBoxLayout(box); v->setContentsMargins(0,0,0,0);
  for (const Fixed& f:fixedRows) if (!strcmp(f.method,m)) {
    QLabel* l=new QLabel(QString("<b>%1</b> \xe2\x80\x94 %2").arg(f.name,tr(f.text)),box); l->setWordWrap(true); l->setStyleSheet("font-size:11px"); v->addWidget(l); }
  QToolButton* t=new QToolButton(all); t->setText(tr("Advanced (fixed today)")); t->setCheckable(true); t->setArrowType(Qt::RightArrow); t->setToolButtonStyle(Qt::ToolButtonTextBesideIcon);
  box->setVisible(false);
  connect(t,&QToolButton::toggled,box,[=](bool on){ box->setVisible(on); t->setArrowType(on?Qt::DownArrow:Qt::RightArrow); });
  col->addWidget(t); col->addWidget(box);
  return all;
}

// umbrales de un calculo, para ponerlos junto a el
QWidget* Thresholds(Agave* agv,const char* method)
{
  QWidget* page=new QWidget; page->setObjectName(QString("Thresholds_%1").arg(method));
  QVBoxLayout* col=new QVBoxLayout(page);
  Cells* cells=new Cells(agv,page,nullptr);
  const auto text=[page,col](const QString& s){
    QLabel* l=new QLabel(s,page); l->setObjectName("MetricCaption"); l->setWordWrap(true); col->addWidget(l); return l; };
  if (!strcmp(method,"MP2"))
  {
    QLabel* ref=text(QString()); ref->setToolTip("REFERENCE");
    const auto reference=[agv,ref](){
      if (!agv->winqm || !agv->winqm->TaskRunning()) ref->setText(QObject::tr("HF reference: %1. It is set in Theory (SCF tab), before the SCF.").arg(agv->qm->scf->ReferenceModeName())); };
    QTimer* live=new QTimer(page); live->start(800); QObject::connect(live,&QTimer::timeout,page,reference); reference();
    cells->Block(QObject::tr("CERTIFICATION"),"MP2",Certification,col);
    text(QObject::tr("Refused when zero is not below warning, or amplitude warning not below non-perturbative."));
    cells->Block(QObject::tr("LIMITS AND OUTPUT"),"MP2",Limits,col);
  }
  else if (!strcmp(method,"ANGULAR"))
  {
    cells->Block(QObject::tr("CALCULATION"),"ANGULAR",Method,col);
    cells->Block(QObject::tr("CERTIFICATION"),"ANGULAR",Certification,col);
    cells->Block(QObject::tr("PROTON CLUSTERS"),"ANGULAR",Limits,col);
    text(QObject::tr("Clusters: used only with ANGULAR_CLUSTERS ON in the .inp."));
  }
  else
  {
    cells->Block(QObject::tr("CONVERGENCE"),method,Convergence,col);
    cells->Block(QObject::tr("CERTIFICATION"),method,Certification,col);
  }
  col->addStretch(1);
  return page;
}

const vector<pair<string,string> >& Defaults()
{
  static vector<pair<string,string> > d;
  if (d.empty()) for (const Row& r:rows) if (strcmp(r.method,"PROPAGATOR")) d.push_back(make_pair(string(r.key),string(r.def)));
  return d;
}
}
