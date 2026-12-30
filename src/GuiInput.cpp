/*
This file is part of Agave software.
*/
#include <GuiInput.h>
#include <OPT.h>
#include <MPPT.h>
#include <GuiCriteria.h>
#include <SpinCSF.h>
#include <Theme.h>
#include <algorithm>
#include <cmath>
#include <Agave.h>
#include <JobManager.h>
#include <QM.h>
#include <SCF.h>
#include <System.h>
#include <Structure.h>
#include <Global.h>
#include <Species.h>
#include <RelaxedScan.h>
#include <WinGeo.h>
#include <WinQM.h>
#include <fstream>
#include <iostream>
#include <sstream>
#include <cstring>
#include <strings.h>
#include <unistd.h>
#include <QDialog>
#include <QDir>
#include <QFileDialog>
#include <QFileInfo>
#include <QHBoxLayout>
#include <QLabel>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QTextBlock>
#include <QTimer>
#include <QVBoxLayout>
using namespace std;

namespace {
InputModel& Session() { static InputModel m; return m; }

bool Parse(const string& text,InputModel& m,string& error)
{
  istringstream in(text); vector<Statement> st;
  if (!Lex(in,st,error)) return false;
  m=Fold(st); return true;
}

string Dir(const string& path) { const size_t s=path.rfind('/'); return s==string::npos?string("."):path.substr(0,s); }
}

namespace GuiInput {
void ResetCriteria(Agave*,const InputModel&);

InputModel Current(Agave* agv,const string& leaf,const string& job)
{
  InputModel live,m=Session(); string error;
  if (!agv || !agv->wingeo || !Parse(agv->wingeo->InputText(leaf,job),live,error)) return m;
  // Everything the GUI can read from the live session replaces the session's copy; the rest stays.
  m.has_geometry=live.has_geometry; m.geometry_format=live.geometry_format; m.geometry_path=live.geometry_path;
  auto merge=[](vector<pair<string,string> >& into,const vector<pair<string,string> >& from) {
    for (const auto& kv:from) { bool found=false; for (auto& e:into) if (e.first==kv.first) { e.second=kv.second; found=true; } if (!found) into.push_back(kv); }
  };
  merge(m.basis,live.basis); merge(m.gas,live.gas);   // species with no particles are not in the live text: the session's entry stays
  m.has_quantum_hydrogens=live.has_quantum_hydrogens; m.quantum_hydrogens=live.quantum_hydrogens;
  if (!live.grid.empty()) m.grid=live.grid;
  if (!live.grid_block.empty()) m.grid_block=live.grid_block;
  m.scans=live.scans;   // the axes of the live scan are the truth; deleting them in the GUI clears them here
  if (live.opt>=0) m.opt=live.opt;
  if (live.values.count("MERMIN") && live.values["MERMIN"]=="OFF")   // MERMIN_ENSEMBLE alone would switch it back on
    for (const Keyword& k:InputKeywords())   // |N-N0| vale sin mermin
      if (string(k.name)!="MERMIN" && string(k.name)!="PARTICLE_TOLERANCE" && string(k.section)=="MERMIN") m.values.erase(k.name);
  for (const auto& kv:live.values)    // el nombre de la corrida y lo angular los manda la sesion
    if ((kv.first!="OUTPUT" && kv.first.compare(0,8,"ANGULAR_")) || !m.values.count(kv.first)) m.values[kv.first]=kv.second;
  return m;
}

string CurrentText(Agave* agv,const string& leaf,const string& job) { return WriteInput(Current(agv,leaf,job)); }

QString Warnings(const InputModel& m,bool blocking)
{
  map<string,string> basis; map<string,double> count;
  for (const auto& kv:m.basis) basis[kv.first]=kv.second;
  for (const auto& kv:m.gas) count[kv.first.substr(0,kv.first.find(' '))]+=atof(kv.second.c_str());
  QStringList why;
  const bool quantumH=m.has_quantum_hydrogens && !m.quantum_hydrogens.empty() && m.quantum_hydrogens[0]!="NONE";
  const auto placement=m.values.find("PROTON_BASIS_PLACEMENT");
  const bool legacy=placement!=m.values.end() && placement->second=="FIXED_PROTON_H";
  if (quantumH && count["PROTON"]>0 && !legacy)
    why<<QObject::tr("Quantum H (HYDROGEN) and PROTON particles cannot run together: set PROTON to 0 0 or clear the quantum H.");
  for (const auto& kv:count)
    if (kv.second>0 && basis.count(kv.first) && strcasecmp(basis[kv.first].c_str(),"NONE")==0)
      why<<QObject::tr("%1 has particles but its basis is NONE.").arg(QString::fromStdString(kv.first));
  if (!blocking && (!basis.count("ELECTRON") || !count.count("ELECTRON")))
    why<<QObject::tr("No ELECTRON basis and occupations written: the engine would count neutral electrons and use TZVP. Press Count and choose a basis.");
  return why.join("\n");
}

bool SaveModel(Agave* agv,InputModel m,const string& path,string& error)
{
  if (!agv || !agv->qm || !agv->qm->sys || agv->qm->sys->mol->Natom()==0) { error="Build a geometry before exporting an input."; return false; }
  QFileInfo info(QString::fromLocal8Bit(path.c_str()));
  string leaf=(info.completeBaseName()+"_geometry.xyz").toLocal8Bit().constData();
  for (char& c:leaf) if (c==' ' || c=='\t') c='_';   // the lexer splits on blanks
  agv->qm->sys->mol->WriteXYZ((Dir(path)+"/"+leaf).c_str());
  m.has_geometry=true; m.geometry_format="XYZ"; m.geometry_path=leaf;   // relative: the geometry travels with the input
  const string file=path.size()>4 && strcasecmp(path.c_str()+path.size()-4,".inp")==0?path:path+".inp";
  ofstream out(file.c_str());
  out << WriteInput(m);
  out.close();
  if (!out.good()) { error="The input file could not be written."; return false; }
  const QString bad=Warnings(m);
  if (agv->wingeo && !bad.isEmpty()) agv->wingeo->Say(bad);
  return true;
}

bool SaveInput(Agave* agv,const string& path,const string& leaf,const string& job,string& error)
{
  return SaveModel(agv,Current(agv,leaf,job),path,error);
}

bool CheckSyntax(const string& text,int& line,string& message)
{
  InputModel m; string error; line=0; message.clear();
  if (Parse(text,m,error)) return true;
  message=error;
  if (error.compare(0,5,"line ")==0) line=atoi(error.c_str()+5);
  return false;
}

bool CheckSemantics(const string& text,const string& dir,int& line,string& message)
{
  if (!CheckSyntax(text,line,message)) return false;
  char name[]="/.agave_check_XXXXXX.inp";
  string tmpl=dir+name; vector<char> buf(tmpl.begin(),tmpl.end()); buf.push_back(0);
  const int fd=mkstemps(buf.data(),4);
  if (fd<0) { message="Cannot create a scratch input in "+dir; return false; }
  close(fd);
  { ofstream out(buf.data()); out << text; }
  ostringstream captured;
  struct Guard { streambuf* old; const char* file; ~Guard() { cerr.rdbuf(old); remove(file); } } guard={cerr.rdbuf(captured.rdbuf()),buf.data()};
  System* scratch=new System();   // shortcut: leaked with its QM, a few KB per check; upgrade if checks become frequent
  JobManager jm(scratch,buf.data(),0,false);
  if (jm.input_valid) return true;
  line=jm.error_line; message=captured.str();
  while (!message.empty() && (message.back()=='\n')) message.pop_back();
  if (message.empty()) message="invalid value";
  return false;
}

bool Check(const string& path,string& error)
{
  ifstream in(path.c_str());
  if (!in.good()) { error="Cannot open "+path; return false; }
  stringstream all; all << in.rdbuf();
  int line=0; string message;
  if (CheckSemantics(all.str(),Dir(path),line,message)) return true;
  error=(line>0?"line "+to_string(line)+": ":string())+message; return false;
}

// JobManager only overlays: everything the old session set and the .inp may not mention goes back to its default first.
static void ResetSession(Agave* agv)
{
  QM* qm=agv->qm;
  for (Species* sp:qm->species) if (sp) { qm->ChangeNumber(0,sp->type,ALPHA); qm->ChangeNumber(0,sp->type,BETA); }
  qm->scan->axes.clear(); qm->scan->Reset();
  qm->results.Clear(); qm->grid_euler=false; agv->sys->adpt_kernel_rho_min=0.0;
  agv->sys->SetQuantumHydrogens("NONE");
  if (qm->mppt) qm->mppt->configuration=MP2Configuration();   // MP2 y sus umbrales
  SCF* scf=qm->scf; scf->SetReferenceMode("AUTO");
  scf->level_shift=0.0; scf->smear_width=0.0; scf->rescue=true; scf->stability=0; scf->stability_every=0; scf->proton_roks=false;
  // mermin vuelve a su estado inicial: el .inp puede no nombrarlo
  scf->SetMermin(false); scf->SetMerminTemperature(0); scf->SetMerminSpinConstraint("FIXED"); scf->SetMerminChemicalPotential(0,0);
  scf->SetMerminMuTolerance(1e-10); scf->SetMerminParticleTolerance(1e-6);
}

bool Open(Agave* agv,const string& path,string& error)
{
  if (!Check(path,error)) return false;   // nothing of the session is touched unless the input is valid
  ifstream in(path.c_str()); stringstream all; all << in.rdbuf();
  InputModel model; Parse(all.str(),model,error);
  RebasePaths(model,Dir(path));
  agv->qm->setup=false;
  agv->sys->ClearSCFData();
  ResetSession(agv);
  ostringstream captured; streambuf* old=cerr.rdbuf(captured.rdbuf());
  JobManager jm(agv->sys,path.c_str(),agv->qm,false);   // the live QM; PrepareForSCF happens when the user runs
  cerr.rdbuf(old);
  if (!jm.input_valid) { error=captured.str(); return false; }
  Session()=model;
  ResetCriteria(agv,model);   // keys the new .inp does not name go back to their defaults; OPT keys reach the live OPT
  return true;
}

QDialog* Preview(Agave* agv)
{
  QDialog* d=new QDialog(agv); d->setAttribute(Qt::WA_DeleteOnClose); d->setWindowTitle(QObject::tr("Input preview (.inp)")); d->resize(760,560);
  QPlainTextEdit* edit=new QPlainTextEdit(d); edit->setFont(QFont("monospace")); edit->setLineWrapMode(QPlainTextEdit::NoWrap);
  const bool have=agv && agv->wingeo && agv->qm && agv->qm->sys && agv->qm->sys->mol->Natom()>0;
  edit->setPlainText(have?QString::fromStdString(CurrentText(agv,"geometry.xyz","job")):QString());
  QLabel* status=new QLabel(d);
  QPushButton* apply=new QPushButton(QObject::tr("Apply"),d); QPushButton* save=new QPushButton(QObject::tr("Save .inp"),d);
  status->setObjectName("PreviewStatus"); apply->setObjectName("PreviewApply");
  QHBoxLayout* row=new QHBoxLayout; row->addWidget(status,1); row->addWidget(apply); row->addWidget(save);
  QVBoxLayout* col=new QVBoxLayout(d); col->addWidget(edit,1); col->addLayout(row);
  QTimer* timer=new QTimer(d); timer->setSingleShot(true); timer->setInterval(300);
  auto mark=[=](int line){   // only the line that fails is highlighted
    QList<QTextEdit::ExtraSelection> sel;
    if (line>0) {
      QTextEdit::ExtraSelection s; QColor bad=Theme::Color("red",Theme::Light()); bad.setAlpha(70); s.format.setBackground(bad); s.format.setProperty(QTextFormat::FullWidthSelection,true);
      s.cursor=QTextCursor(edit->document()->findBlockByNumber(line-1)); sel.append(s);
    }
    edit->setExtraSelections(sel);
  };
  auto validate=[=]() {   // syntax only while typing; the last valid text stays loaded until Apply
    int line; string message; const bool ok=CheckSyntax(edit->toPlainText().toStdString(),line,message);
    mark(ok?0:line); apply->setEnabled(ok); save->setEnabled(ok);
    status->setText(ok?QObject::tr("Syntax OK"):QString::fromStdString(message));
  };
  QObject::connect(edit,&QPlainTextEdit::textChanged,timer,QOverload<>::of(&QTimer::start));
  QObject::connect(timer,&QTimer::timeout,d,validate);
  QObject::connect(apply,&QPushButton::clicked,d,[=](){
    if (agv->winqm && agv->winqm->TaskRunning()) { status->setText(QObject::tr("A calculation is running: apply when it ends.")); return; }
    string text=edit->toPlainText().toStdString(); const string dir=QDir::currentPath().toStdString();
    int line; string message;
    // geometry.xyz es el nombre que pone la vista previa: significa la molecula actual
    struct Drop { string f; ~Drop(){ if (!f.empty()) remove(f.c_str()); } } drop;
    const size_t at=text.find("XYZ geometry.xyz");
    if (at!=string::npos)
    {
      string t=dir+"/.agave_geo_XXXXXX.xyz"; vector<char> g(t.begin(),t.end()); g.push_back(0);
      const int h=mkstemps(g.data(),4); if (h<0) return; close(h);
      drop.f=g.data(); agv->qm->sys->mol->WriteXYZ(drop.f.c_str());
      text.replace(at+4,12,drop.f.substr(dir.size()+1));
    }
    if (!CheckSemantics(text,dir,line,message)) { mark(line); status->setText(QString::fromStdString(message)); return; }
    char name[]="/.agave_apply_XXXXXX.inp"; string tmpl=dir+name; vector<char> buf(tmpl.begin(),tmpl.end()); buf.push_back(0);
    const int fd=mkstemps(buf.data(),4); if (fd<0) return; close(fd);
    { ofstream out(buf.data()); out << text; }
    string error; const bool ok=agv->OpenInputFile(QString::fromLocal8Bit(buf.data()),error);
    remove(buf.data());
    status->setText(ok?QObject::tr("Applied"):QString::fromStdString(error));
  });
  QObject::connect(save,&QPushButton::clicked,d,[=](){
    const QString fn=QFileDialog::getSaveFileName(d,QObject::tr("Save .inp"),QDir::currentPath()+"/agave_r10_1.inp",QObject::tr("AGAVE input (*.inp)"));
    if (fn.isEmpty()) return;
    InputModel m; string error; Parse(edit->toPlainText().toStdString(),m,error);
    QString path=fn.endsWith(".inp",Qt::CaseInsensitive)?fn:fn+".inp";
    if (!SaveModel(agv,m,QFile::encodeName(path).constData(),error)) status->setText(QString::fromStdString(error));
    else status->setText(QObject::tr("Saved %1").arg(path)+" "+Warnings(m));
  });
  validate();
  d->show();
  return d;
}
}

namespace {
bool PropagatorKey(const string& k)
{
  for (const Keyword& kw:PropagatorKeywords()) if (strcasecmp(kw.name,k.c_str())==0) return true;
  return false;
}
string First(const string& line)
{
  istringstream in(line); string w; in >> w; return w;
}
// The block lines are free text ("  POLE_TOL 1e-9"); the last one is the closing brace.
void EditBlock(InputModel& m,const string& key,const string& value)
{
  bool have=false;
  for (const Statement& s:m.propagator) have=have || (s.key=="PROPAGATOR" && !s.block.empty());
  if (!have && !value.empty())
  { Statement s; s.key=s.alias="PROPAGATOR"; s.block.push_back("}"); m.propagator.insert(m.propagator.begin(),s); }
  for (Statement& s:m.propagator)
  {
    if (s.key!="PROPAGATOR" || s.block.empty()) continue;
    for (size_t i=0;i+1<s.block.size();i++) if (strcasecmp(First(s.block[i]).c_str(),key.c_str())==0) { s.block.erase(s.block.begin()+i); break; }
    if (!value.empty()) s.block.insert(s.block.end()-1,"  "+key+" "+value);
  }
}
bool IsByMethod(const string& k) { return k=="OPT_HESSIAN" || k=="OPT_UPDATE"; }   // sin clave: la del metodo
bool SetOpt(QM* qm,const string& key,string value,string& error)
{
  if (key=="OPT_METHOD" || key=="OPT_LINESEARCH" || IsByMethod(key)) {
    for (char& c:value) c=char(toupper((unsigned char)c));
    if (IsByMethod(key) && value=="AUTO") value.clear();
    if (qm->opt->Cycle()) return true;   // en marcha: lo toma el siguiente Setup
    if (key=="OPT_METHOD") qm->opt->SetMethod(value.c_str());
    if (key=="OPT_HESSIAN") qm->opt->hessian_model=value;
    if (key=="OPT_UPDATE") qm->opt->hessian_update=value;
    return true;
  }
  char* end=0; const double x=strtod(value.c_str(),&end);
  if (value.empty() || *end || !(x>0) || x!=x) { error=key+" must be a positive number."; return false; }
  OPT* o=qm->opt;
  if (key=="OPT_ARMIJO") { if (x>=1) { error="OPT_ARMIJO must be in (0,1)."; return false; } o->armijo=x; }
  else if (key=="OPT_TRUST_MAX") { if (x>5) { error="OPT_TRUST_MAX must be in (0,5] bohr."; return false; } o->trust_max=x; }
  else if (key=="OPT_TRUST_RMS") { if (x>5) { error="OPT_TRUST_RMS must be in (0,5] bohr."; return false; } o->trust_rms=x; }
  else if (key=="CONSTRAINT_TOLERANCE") { if (x>1e-2) { error="CONSTRAINT_TOLERANCE must be in (0,1e-2]."; return false; } o->constraints.tolerance=x; }
  else if (key=="OPT_STEP") o->SetStep(x);
  else if (key=="OPT_FOLLOW" || key=="OPT_MAX_CYCLES") {
    if (x!=floor(x) || x>1e9) { error=key+" must be a positive integer."; return false; }
    if (key=="OPT_FOLLOW") o->follow_mode=int(x); else o->SetMaxCycles(int(x)); }
  else if (key=="OPT_MAX_FORCE") o->SetForceTolerances(x,0);
  else if (key=="OPT_RMS_FORCE") o->SetForceTolerances(0,x);
  else if (key=="OPT_MAX_DISPLACEMENT") o->SetDisplacementTolerances(x,0);
  else o->SetDisplacementTolerances(0,x);
  return true;
}
}

namespace GuiInput {

bool HasPropagator() { for (const Statement& s:Session().propagator) if (s.key=="PROPAGATOR") return true; return false; }

bool Propagator(PropagatorSettings& p,string& error)
{
  string text;
  for (const Statement& s:Session().propagator)
  {
    text+=s.key+" {\n";
    for (const string& line:s.block) text+=line+"\n";
  }
  istringstream in(text);
  p=PropagatorSettings();
  return ParsePropagatorInput(in,p,error);
}

map<string,string> Values(Agave* agv)
{
  InputModel m=Current(agv,"geometry.xyz","job");
  map<string,string> v=m.values;
  if (m.screening>=0) v["SCREENING"]=m.screening?"ON":"OFF";
  for (const Statement& s:m.propagator)
    if (s.key=="PROPAGATOR")
      for (const string& line:s.block) {
        istringstream in(line); string k,x; in >> k >> x;
        for (char& ch:k) ch=char(toupper((unsigned char)ch));
        if (!x.empty() && PropagatorKey(k) && !v.count(k)) v[k]=x;
      }
  return v;
}
}

namespace {
bool IsOptKey(const string& k) { return k.compare(0,4,"OPT_")==0 || k=="CONSTRAINT_TOLERANCE"; }
bool IsWord(const string& k)
{
  static const char* w[]={"DIIS","DAMPING","SCREENING","PARALLEL_INTEGRALS","CERTIFY_SOLVER","SOLVER","MATRIX_DIAGNOSTICS","AUX_BASIS",
    "OPT_METHOD","OPT_HESSIAN","OPT_UPDATE","OPT_LINESEARCH","SCAN_TS"};
  for (const char* x:w) if (k==x) return true;
  return false;
}
bool IsCount(const string& k) { return k=="RT_STEPS" || k=="RT_INNER_MAX" || k=="ANGULAR_LMAX" || k=="MP2_MAXIMUM_EXPORT_ROWS"; }
bool IsZeroFine(const string& k) { return k=="LEVEL_SHIFT" || k=="ANGULAR_LMAX" || k=="ANGULAR_DEGENERACY_TOL" || k=="MP2_AMPLITUDE_EXPORT"; }
// Setters ignore bad numbers silently, so the number is checked here: finite and positive (MIXING in [0,1]).
bool Numeric(const string& key,const string& value,string& error)
{
  if (IsWord(key)) return true;
  char* end=0; const double x=strtod(value.c_str(),&end);
  const bool ok=!value.empty() && !*end && x==x && fabs(x)<1e300 && (key=="MIXING"?(x>=0 && x<=1):IsZeroFine(key)?x>=0:x>0);
  if (ok && IsCount(key) && (x!=floor(x) || x>1e9)) { error=key+" must be an integer."; return false; }
  if (!ok) error=key+(key=="MIXING"?" must be in [0,1].":" must be a positive number.");
  return ok;
}
// batch exige bajo<alto en cada pareja: se comprueba con el valor vigente de la otra
string WithPartner(const string& key,const string& value)
{
  static const char* pairs[2][2]={{"MP2_DENOMINATOR_ZERO","MP2_DENOMINATOR_WARNING"},{"MP2_AMPLITUDE_WARNING","MP2_AMPLITUDE_NONPERTURBATIVE"}};
  string text=key+" "+value+"\n";
  for (const auto& p:pairs) for (int i=0;i<2;i++)
    if (key==p[i] && !GuiInput::Remembered(p[1-i]).empty()) text+=string(p[1-i])+" "+GuiInput::Remembered(p[1-i])+"\n";
  return text;
}
// Batch's own parser on the live QM, one scratch input for all the pairs.
bool ApplyMany(Agave* agv,const vector<pair<string,string> >& kv,string& error)
{
  if (kv.empty()) return true;
  string text; for (const auto& p:kv) text+=p.first+" "+p.second+"\n";
  const string dir=QDir::tempPath().toStdString(); char name[]="/.agave_key_XXXXXX.inp";
  string tmpl=dir+name; vector<char> buf(tmpl.begin(),tmpl.end()); buf.push_back(0);
  const int fd=mkstemps(buf.data(),4); if (fd<0) { error="Cannot create a scratch input."; return false; } close(fd);
  { ofstream out(buf.data()); out << text; }
  ostringstream captured; streambuf* old=cerr.rdbuf(captured.rdbuf());
  JobManager jm(agv->sys,buf.data(),agv->qm,false);
  cerr.rdbuf(old); remove(buf.data());
  if (!jm.input_valid) { error=captured.str(); return false; }
  for (const auto& p:kv) if (p.first=="SOLVER" || p.first=="G_THRESHOLD" || p.first=="AUX_BASIS" || p.first=="AUX_METRIC_THRESHOLD") agv->qm->setup=false;   // the prepared SCF holds matrices built with the old value
  return true;
}
}

namespace GuiInput {

bool SetKey(Agave* agv,const string& key,const string& value,string& error)
{
  InputModel& s=Session();
  if (PropagatorKey(key)) {
    PropagatorSettings p; istringstream in(value); vector<string> tokens;
    for (string t;in >> t;) tokens.push_back(t);
    if (!Propagator(p,error) || (!tokens.empty() && !p.Set(key,tokens,error))) return false;   // batch's own check of the value
    string name=key; for (char& ch:name) ch=char(toupper((unsigned char)ch));
    string text; for (const string& t:tokens) text+=(text.empty()?"":" ")+t;   // as typed, not canonical
    EditBlock(s,name,text); return true;
  }
  if (value.empty() || value.find_first_of(" \t\n")!=string::npos) { error=key+" needs one value."; return false; }
  if (!Numeric(key,value,error)) return false;
  if (IsByMethod(key) && value=="AUTO") { s.values.erase(key); return SetOpt(agv->qm,key,value,error); }
  int line=0; string message;
  if (!CheckSemantics(WithPartner(key,value),QDir::tempPath().toStdString(),line,message)) { error=message; return false; }
  if (IsOptKey(key)) { if (!SetOpt(agv->qm,key,value,error)) return false; }
  else if (!ApplyMany(agv,vector<pair<string,string> >(1,make_pair(key,value)),error)) return false;
  if (key=="SCREENING") { s.screening=value=="ON"; s.values.erase(key); }
  else if (key=="RT_STEPS" && value=="1000") s.values.erase(key);   // escrita en el .inp enciende RT
  else s.values[key]=value;
  if (key=="SCREENING_TOLERANCE" && s.screening==0)   // la tolerancia sola reactiva el cribado
    return ApplyMany(agv,vector<pair<string,string> >(1,make_pair(string("SCREENING"),string("OFF"))),error);
  return true;
}

void Remember(const string& key,const string& value)
{
  if (value.empty()) Session().values.erase(key); else Session().values[key]=value;
}

string Remembered(const string& key)
{
  const map<string,string>::const_iterator it=Session().values.find(key);
  return it==Session().values.end()?string():it->second;
}

void SetRoutes(const vector<RouteDefinition>& routes)
{
  vector<Statement>& p=Session().propagator;
  p.erase(remove_if(p.begin(),p.end(),[](const Statement& s){ return s.key=="PROPAGATOR_ROUTE"; }),p.end());
  for (const RouteDefinition& r:routes)
  {
    string finals;
    for (int f:r.final_two_s) finals+=(finals.empty()?"":" ")+SpinCSF::MultipletName(f);
    Statement s; s.key=s.alias="PROPAGATOR_ROUTE";
    s.block={"  ID "+r.id,"  INITIAL_STATE "+r.initial_state,"  PROCESS "+r.process,"  PARTICLE_SPIN "+r.spin,
             "  FINAL_MULTIPLET "+(finals.empty()?string("AUTO"):finals),string("  ENABLE ")+(r.enabled?"YES":"NO"),"}"};
    p.push_back(s);
  }
}

void ApplyOpt(Agave* agv)
{
  string error;
  for (const auto& d:GuiCriteria::Defaults()) if (IsOptKey(d.first))
  { const string v=Remembered(d.first); SetOpt(agv->qm,d.first,v.empty()?d.second:v,error); }
}

void ResetCriteria(Agave* agv,const InputModel& model)
{
  vector<pair<string,string> > absent; string error;
  for (const auto& d:GuiCriteria::Defaults()) {
    map<string,string>::const_iterator it=model.values.find(d.first);
    if (d.first=="SCREENING" && model.screening>=0) continue;
    if (!IsOptKey(d.first) && it==model.values.end()) absent.push_back(d);   // keys the .inp names were applied by JobManager itself
  }
  ApplyMany(agv,absent,error);
  ApplyOpt(agv);
}
}
