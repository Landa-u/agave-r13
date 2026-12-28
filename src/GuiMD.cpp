/*
This file is part of Agave software.
*/
#include <GuiMD.h>
#include <GuiInput.h>
#include <GuiReflow.h>
#include <Observatory.h>
#include <Agave.h>
#include <QM.h>
#include <WinQM.h>
#include <System.h>
#include <Structure.h>
#include <QComboBox>
#include <QCoreApplication>
#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QFrame>
#include <QGridLayout>
#include <QLabel>
#include <QLineEdit>
#include <QMessageBox>
#include <QProcess>
#include <QPushButton>
#include <QStyle>
#include <QTimer>
#include <QVBoxLayout>
#include <algorithm>
#include <cmath>
using namespace std;

namespace {
// clave, etiqueta, defecto de fabrica, opciones (vacio: numero o texto), nota
struct Key { const char *key,*label,*def,*options,*note; };
const Key keys[]={
  {"MD",QT_TRANSLATE_NOOP("GuiMD","Molecular dynamics"),"OFF","OFF ON",QT_TRANSLATE_NOOP("GuiMD","For the saved .inp; Launch always runs it ON.")},
  {"MD_STEPS",QT_TRANSLATE_NOOP("GuiMD","Steps"),"100","",""},
  {"MD_TIMESTEP",QT_TRANSLATE_NOOP("GuiMD","Time step / fs"),"0.5","",""},
  {"MD_TEMPERATURE",QT_TRANSLATE_NOOP("GuiMD","Temperature / K"),"300","",""},
  {"MD_SEED",QT_TRANSLATE_NOOP("GuiMD","Seed"),"1","",QT_TRANSLATE_NOOP("GuiMD","Random initial velocities.")},
  {"MD_VELOCITIES",QT_TRANSLATE_NOOP("GuiMD","Velocity file"),"","",QT_TRANSLATE_NOOP("GuiMD","bohr / a.u. of time, 3 per atom.")},
  {"MD_RESTART",QT_TRANSLATE_NOOP("GuiMD","Continue from"),"","",QT_TRANSLATE_NOOP("GuiMD","A <job>_md_restart.txt; not with a velocity file.")},
  {"MD_WARM_START",QT_TRANSLATE_NOOP("GuiMD","Warm start"),"OFF","OFF ON",""},
  {"MD_EQUILIBRATION",QT_TRANSLATE_NOOP("GuiMD","First averaged step"),"1","",""},
  {"MD_RDF",QT_TRANSLATE_NOOP("GuiMD","RDF, pair A-B"),"","",QT_TRANSLATE_NOOP("GuiMD","Elements of the molecule.")},
  {"MD_RDF_MAX",QT_TRANSLATE_NOOP("GuiMD","RDF, maximum radius / Å"),"10","",""},
  {"MD_RDF_WIDTH",QT_TRANSLATE_NOOP("GuiMD","RDF, width / Å"),"0.01","",""},
  {"MD_THERMOSTAT",QT_TRANSLATE_NOOP("GuiMD","Thermostat"),"NONE","NONE NOSE_HOOVER BERENDSEN SCALING",""},
  {"MD_NHC_LENGTH",QT_TRANSLATE_NOOP("GuiMD","Chain length"),"3","",QT_TRANSLATE_NOOP("GuiMD","1 to 20.")},
  {"MD_NHC_FREQUENCY",QT_TRANSLATE_NOOP("GuiMD","Frequency / cm⁻¹"),"1500","",""},
  {"MD_TAU",QT_TRANSLATE_NOOP("GuiMD","τ / fs"),"500","",QT_TRANSLATE_NOOP("GuiMD","Not smaller than the time step.")},
  {"MD_SCALE_INTERVAL",QT_TRANSLATE_NOOP("GuiMD","Every how many steps"),"1","",""},
  {"DISPERSION",QT_TRANSLATE_NOOP("GuiMD","Dispersion"),"NONE","NONE D2 D3BJ",""},
  {"DISPERSION_S6","s6","1","",""},
  {"DISPERSION_S8","s8","","",QT_TRANSLATE_NOOP("GuiMD","D3BJ: required, no factory value.")},
  {"DISPERSION_A1","a1","","",QT_TRANSLATE_NOOP("GuiMD","D3BJ: required, no factory value.")},
  {"DISPERSION_A2","a2","","",QT_TRANSLATE_NOOP("GuiMD","D3BJ: required, no factory value.")},
};
const int firstThermostat=12;

QLabel* Label(const QString& text,const char* name,QWidget* parent)
{
  QLabel* l=new QLabel(text,parent); l->setObjectName(name); l->setWordWrap(true); return l;
}
QGridLayout* Card(QWidget* parent,const QString& title,QFrame*& card,int columns)
{
  card=new QFrame(parent); card->setObjectName("GlassCard");
  QGridLayout* g=new QGridLayout(card); g->setContentsMargins(12,10,12,10);
  g->addWidget(Label(title,"SectionHeader",card),0,0,1,columns);
  return g;
}
void State(QLabel* l,int state,const QString& text)   // state: CritState
{
  l->setText(text); l->setProperty("state",state); l->style()->unpolish(l); l->style()->polish(l);
}
}

GuiMD::GuiMD(Agave* a,QWidget* parent) : QWidget(parent), agv(a)
{
  setObjectName("GuiMD");
  QVBoxLayout* col=new QVBoxLayout(this); col->setContentsMargins(10,8,10,10); col->setSpacing(8);
  Reflow* row=new Reflow; row->setSpacing(10); col->addLayout(row);
  report=new QWidget(this); col->addWidget(report); col->addStretch(1);
  QVBoxLayout* out=new QVBoxLayout(report); out->setContentsMargins(10,8,10,10); out->setSpacing(8);
  QFrame* band=new QFrame(report); band->setObjectName("GlassCard");
  QGridLayout* bg=new QGridLayout(band); bg->setContentsMargins(12,6,12,6);
  bandState=Label(QString(),"MdBand",band); bandState->setWordWrap(false); bandWhy=Label(QString(),"MetricCaption",band);
  bg->addWidget(bandState,1,0); bg->addWidget(bandWhy,1,1); bg->setColumnStretch(1,1);
  out->addWidget(band);

  // LANZAR: dos tarjetas de claves
  QFrame *run,*bath;
  QGridLayout* rg=Card(this,tr("LAUNCH MD · run"),run,2);
  QGridLayout* tg=Card(this,tr("THERMOSTAT AND DISPERSION"),bath,2);
  for (int i=0;i<int(sizeof(keys)/sizeof(keys[0]));++i)
  {
    const Key& k=keys[i];
    QFrame* card=i<firstThermostat?run:bath; QGridLayout* g=i<firstThermostat?rg:tg;
    Field f={k.key,k.def,0,0,Label(tr(k.label),"MetricCaption",card)};
    const QString tip=QString(k.key)+(*k.note?"\n"+tr(k.note):QString());
    f.name->setToolTip(tip);
    const int line=i<firstThermostat?i+1:i-firstThermostat+1;
    g->addWidget(f.name,line,0);
    QWidget* w;
    if (*k.options)
    {
      f.pick=new QComboBox(card); w=f.pick;
      for (const QString& o:QString(k.options).split(' ')) f.pick->addItem(o);
      connect(f.pick,QOverload<int>::of(&QComboBox::activated),this,[this,i](int){ Set(fields[i].key,fields[i].pick->currentText()); });
    }
    else
    {
      f.edit=new QLineEdit(card); w=f.edit; f.edit->setMaximumWidth(150);
      f.edit->setProperty("decimal",!QString("MD_VELOCITIES MD_RESTART MD_RDF").split(' ').contains(k.key));
      f.edit->setPlaceholderText(*k.def?QString(k.def):QString::fromUtf8("—"));
      connect(f.edit,&QLineEdit::editingFinished,this,[this,i](){ Set(fields[i].key,fields[i].edit->text().trimmed()); });
    }
    w->setObjectName(QString("Md_")+k.key); w->setToolTip(tip);
    g->addWidget(w,line,1);
    fields.push_back(f);
  }
  error=Label(QString(),"CriteriaStatus",run); rg->addWidget(error,20,0,1,2); error->hide();
  blocked=Label(QString(),"CritMod",this); col->insertWidget(1,blocked);
  QWidget* bar=new QWidget(this); QHBoxLayout* h=new QHBoxLayout(bar); h->setContentsMargins(0,0,0,0);
  launch=new QPushButton(tr("▶ Launch MD"),bar); launch->setObjectName("MdLaunch");
  stop=new QPushButton(tr("■ Stop"),bar); stop->setObjectName("MdStop");
  view=new QPushButton(tr("View .inp"),bar); view->setObjectName("MdView");
  h->addWidget(launch); h->addWidget(stop); h->addWidget(view); h->addStretch(1);
  col->insertWidget(2,bar);
  where=Label(QString(),"MetricCaption",this); where->setObjectName("MetricCaption"); col->insertWidget(3,where);
  rg->setRowStretch(23,1); tg->setRowStretch(23,1);
  connect(launch,&QPushButton::clicked,this,&GuiMD::Launch);
  connect(stop,&QPushButton::clicked,this,[this](){ if (process) process->kill(); });   // el restart se escribe cada paso: se puede continuar
  connect(view,&QPushButton::clicked,this,[this](){ GuiInput::Preview(agv); });
  row->addWidget(run,4); row->addWidget(bath,4);

  // CERTIFICACION: los cuatro umbrales
  const struct { const char *key,*def,*label; } d[4]={{"MD_DRIFT_WARNING","1",QT_TR_NOOP("Amber drift / meV·atom⁻¹·ps⁻¹")},
    {"MD_DRIFT_FAIL","10",QT_TR_NOOP("Red drift / meV·atom⁻¹·ps⁻¹")},{"MD_DRIFT_MIN_STEPS","200",QT_TR_NOOP("Minimum steps to judge")},{"MD_DRIFT_MIN_PS","0.1",QT_TR_NOOP("Minimum time / ps")}};
  QFrame *limits,*cert;
  QGridLayout* lg=Card(this,tr("CERTIFICATION"),limits,2);
  QGridLayout* cg=Card(report,tr("MD CERTIFICATION"),cert,4);
  for (int i=0;i<4;++i)
  {
    drift[i]={d[i].key,d[i].def,new QLineEdit(limits),Label(QString::fromUtf8("—"),"MetricValue",cert),Label(QString(),"CritDefault",cert),Label(QString(),"BandState",cert)};
    drift[i].edit->setObjectName(QString("Crit_")+d[i].key); drift[i].edit->setMaximumWidth(80); drift[i].edit->setProperty("decimal",true);
    drift[i].edit->setToolTip(QString("%1\n%2: %3").arg(tr(d[i].label),d[i].key,d[i].def));
    drift[i].state->setWordWrap(false);
    lg->addWidget(Label(tr(d[i].label),"MetricCaption",limits),2*i+1,0); lg->addWidget(drift[i].edit,2*i+1,1);
    lg->addWidget(Label(tr("default %1").arg(d[i].def)+"   "+d[i].key,"CritDefault",limits),2*i+2,0,1,2);
    cg->addWidget(Label(tr(d[i].label),"MetricCaption",cert),i+1,0); cg->addWidget(drift[i].value,i+1,1); cg->addWidget(drift[i].limit,i+1,2); cg->addWidget(drift[i].state,i+1,3);
    connect(drift[i].edit,&QLineEdit::editingFinished,this,[this,i](){ Set(drift[i].key,drift[i].edit->text().trimmed()); });
  }
  lg->setRowStretch(10,1); cg->setRowStretch(10,1);
  row->addWidget(limits,3);
  row=new Reflow; row->Fill(); row->setSpacing(10); out->addLayout(row,1);

  // RESULTADO
  QFrame* c;
  QGridLayout* g=Card(report,tr("DRIFT"),c,1);
  driftValue=Label(QString::fromUtf8("—"),"MetricHero",c); g->addWidget(driftValue,1,0);
  g->addWidget(Label(tr("meV/atom/ps · linear fit of the conserved energy. It should be almost zero; if it grows, shorten the time step or tighten the SCF."),"MetricCaption",c),2,0);
  g->setRowStretch(3,1); row->addWidget(c,3);
  g=Card(report,tr("TEMPERATURE"),c,1);
  tempValue=Label(QString::fromUtf8("—"),"MetricHero",c); g->addWidget(tempValue,1,0);
  tempText=Label(tr("The temperature fluctuates, a lot in small systems: judge the mean."),"MetricCaption",c); g->addWidget(tempText,2,0);
  g->setRowStretch(3,1); row->addWidget(c,3);
  g=Card(report,tr("MOMENTA"),c,1);
  momValue=Label(QString::fromUtf8("—"),"MetricValue",c); g->addWidget(momValue,1,0);
  g->addWidget(Label(tr("Motion / rotation of the whole system; it should stay constant. No numeric threshold."),"MetricCaption",c),2,0);
  g->setRowStretch(3,1); row->addWidget(c,3);

  row->addWidget(cert,5);

  const auto plot=[&](const QString& title,const char* name){
    QFrame* card; QGridLayout* pg=Card(report,title,card,1);
    CycleChart* chart=new CycleChart(card); chart->setObjectName(name); chart->setMinimumHeight(130);
    pg->addWidget(chart,1,0); pg->setRowStretch(1,1); row->addWidget(card,3); return chart; };
  conserved=plot(tr("CONSERVED QUANTITY / meV·atom⁻¹"),"MdConserved");
  temperature=plot(tr("TEMPERATURE / K · mean"),"MdTemperature");
  momenta=plot(tr("MOMENTA / a.u."),"MdMomenta");
  momenta->SetDecades(true);

  State(bandState,3,tr("– No run"));
  bandWhy->setText(tr("The thresholds of the MD tab are used in the next run."));
  for (Drift& x:drift) State(x.state,3,tr("No data"));
  QTimer* timer=new QTimer(this); timer->setInterval(800);
  connect(timer,&QTimer::timeout,this,[this](){ if (Running()) Read(); else if (window()->isVisible() && !agv->winqm->TaskRunning()) Refresh(); });
  timer->start();
  Refresh();
}

GuiMD::~GuiMD() { if (process) { process->disconnect(this); process->kill(); process->waitForFinished(2000); } }

bool GuiMD::Running() const { return process && process->state()!=QProcess::NotRunning; }

string GuiMD::Value(const char* key) const
{
  const map<string,string> v=GuiInput::Values(agv);
  map<string,string>::const_iterator it=v.find(key);
  return it==v.end()?string():it->second;
}

// The value is checked by batch's own parser; "" removes the key (back to its default).
void GuiMD::Set(const char* key,const QString& value)
{
  const string v=value.toStdString(); string message; int line=0;
  const bool ok=v.empty() || (v.find(' ')==string::npos && GuiInput::CheckSemantics(string(key)+" "+v+"\n",QDir::tempPath().toStdString(),line,message));
  if (ok) GuiInput::Remember(key,v);
  error->setText(ok?QString():QString("%1: %2").arg(key,message.empty()?tr("one value without spaces"):QString::fromStdString(message)));
  error->setVisible(!ok);
  Refresh();
}

void GuiMD::Refresh()
{
  const map<string,string> v=GuiInput::Values(agv);
  const auto get=[&v](const char* k,const char* def){ map<string,string>::const_iterator it=v.find(k); return QString::fromStdString(it==v.end()?string(def):it->second); };
  const bool running=Running();
  for (Field& f:fields)
  {
    if (f.edit && f.edit->hasFocus()) continue;
    const QString cur=get(f.key,"");
    if (f.edit) f.edit->setText(cur);
    else { const int i=f.pick->findText(cur.isEmpty()?QString(f.def):cur,Qt::MatchFixedString); if (i>=0) f.pick->setCurrentIndex(i); }
  }
  const QString thermostat=get("MD_THERMOSTAT","NONE").toUpper(),dispersion=get("DISPERSION","NONE").toUpper();
  QStringList missing;
  for (Field& f:fields)
  {
    const QString k=f.key;
    bool on=true;
    if (k=="MD_RDF_MAX" || k=="MD_RDF_WIDTH") on=!get("MD_RDF","").isEmpty();
    else if (k.startsWith("MD_NHC_")) on=thermostat=="NOSE_HOOVER";
    else if (k=="MD_TAU") on=thermostat=="BERENDSEN";
    else if (k=="MD_SCALE_INTERVAL") on=thermostat=="SCALING";
    else if (k=="DISPERSION_S6") on=dispersion!="NONE";
    else if (k.startsWith("DISPERSION_")) { on=dispersion=="D3BJ"; if (on && get(f.key,"").isEmpty()) missing << k; }
    f.name->setEnabled(on);
    if (f.edit) f.edit->setEnabled(on && !running); else f.pick->setEnabled(on && !running);
  }
  for (int i=0;i<4;++i)
  {
    Drift& x=drift[i]; const QString now=get(x.key,x.def);
    if (!x.edit->hasFocus()) x.edit->setText(now);
    x.edit->setEnabled(!running);
    x.limit->setText(now+(judged && now.toDouble()!=used[i]?QString::fromUtf8(" · ")+tr("judged with %1").arg(used[i]):QString()));
  }
  QString why;
  if (!missing.isEmpty()) why=tr("✕ Cannot launch. Missing: %1").arg(missing.join(", "));
  else if (!agv->qm || !agv->qm->sys || agv->qm->sys->mol->Natom()==0) why=tr("✕ Cannot launch: there is no geometry.");
  else if (get("MD_DRIFT_WARNING","1").toDouble()>=get("MD_DRIFT_FAIL","10").toDouble()) why=tr("✕ Cannot launch: the amber drift must be below the red one.");
  blocked->setText(why); blocked->setVisible(!why.isEmpty());
  launch->setEnabled(why.isEmpty() && !running); stop->setEnabled(running);
}

void GuiMD::Launch()
{
  const map<string,string> v=GuiInput::Values(agv);
  map<string,string>::const_iterator it=v.find("OUTPUT");
  QString job=it==v.end()?QString():QFileInfo(QString::fromStdString(it->second)).fileName();
  if (job.isEmpty()) job="job";
  QString dir=QDir::current().filePath(job+"_md");   // nunca se pisa una corrida anterior
  for (int n=2;QDir(dir).exists();++n) dir=QDir::current().filePath(job+"_md"+QString::number(n));
  if (!QDir().mkpath(dir)) { where->setText(tr("Cannot create %1").arg(dir)); return; }
  base=(dir+"/"+job).toStdString();
  InputModel m=GuiInput::Current(agv,"geometry.xyz","job");
  QStringList dropped;
  if (m.opt>0) dropped<<"OPT";
  if (m.values.count("FREQUENCY")) dropped<<"FREQUENCY";
  if (m.rt>0 || m.values.count("RT_STEPS") || m.values.count("RTADFT")) dropped<<"RT-ADFT";
  if (!m.scans.empty()) dropped<<"SCAN";
  if (!m.propagator.empty()) dropped<<"PROPAGATOR";
  m.values.erase("RTADFT");
  m.values["MD"]="ON"; m.values["OUTPUT"]=base; m.values.erase("OUTPUT_DIRECTORY");
  m.values.erase("FREQUENCY"); m.values.erase("THERMO"); m.opt=0; m.rt=-1; m.values.erase("RT_STEPS"); m.scans.clear(); m.propagator.clear();   // MD no se combina con ellos
  for (const char* k:{"MD_VELOCITIES","MD_RESTART"})
    if (m.values.count(k)) m.values[k]=QFileInfo(QString::fromStdString(m.values[k])).absoluteFilePath().toStdString();
  const string inp=base+".inp"; string why;
  if (!GuiInput::SaveModel(agv,m,inp,why)) { where->setText(QString::fromStdString(why)); return; }
  for (int i=0;i<4;++i) used[i]=drift[i].edit->text().toDouble();
  target=Value("MD_TEMPERATURE").empty()?300.0:atof(Value("MD_TEMPERATURE").c_str());
  steps=Value("MD_STEPS").empty()?100:atoi(Value("MD_STEPS").c_str());
  atoms=agv->qm->sys->mol->Natom();
  judged=true; delete process; process=new QProcess(this);
  QProcessEnvironment env=QProcessEnvironment::systemEnvironment();
  env.insert("AGAVE_RUN_INP",QString::fromStdString(inp));
  process->setProcessEnvironment(env);
  process->setProcessChannelMode(QProcess::MergedChannels);
  process->setStandardOutputFile(QString::fromStdString(base+"_md.log"));
  connect(process,QOverload<int,QProcess::ExitStatus>::of(&QProcess::finished),this,[this](int,QProcess::ExitStatus){ Finished(); });
  conserved->Set({}); temperature->Set({}); momenta->Set({});
  where->setText(tr("Files in %1").arg(dir)+(dropped.isEmpty()?QString():"\n"+tr("Not combined with MD, left out of its input: %1.").arg(dropped.join(", "))));
  process->start(QCoreApplication::applicationFilePath(),QStringList());
  State(bandState,1,tr("… Running")); bandWhy->setText(tr("SCF of the reference"));
  for (Drift& x:drift) { x.value->setText(QString::fromUtf8("—")); State(x.state,3,tr("No data")); }
  driftValue->setText(QString::fromUtf8("—")); tempValue->setText(QString::fromUtf8("—")); momValue->setText(QString::fromUtf8("—"));
  Refresh();
}

void GuiMD::Finished()
{
  QFile log(QString::fromStdString(base+"_md.log"));
  QString status;
  if (log.open(QIODevice::ReadOnly))
    for (const QString& l:QString::fromUtf8(log.readAll()).split('\n'))
      if (l.startsWith("MD STATUS:") || l.startsWith("MD NOT STARTED") || l.startsWith("INPUT ERROR") || l.startsWith("SCF FAILED")) status=l.trimmed();
  Read();
  if (!status.startsWith("MD STATUS: COMPLETED"))
  {
    State(bandState,2,tr("■ Stopped"));
    bandWhy->setText((status.isEmpty()?tr("The run ended without a status"):status)+QString::fromUtf8(" · ")+bandWhy->text());
  }
  Refresh();
}

// <job>_md_steps.csv, rewritten line by line by the run.
void GuiMD::Read()
{
  QFile f(QString::fromStdString(base+"_md_steps.csv"));
  if (!f.open(QIODevice::ReadOnly)) return;
  const QStringList lines=QString::fromUtf8(f.readAll()).split('\n');
  const QStringList head=lines[0].split(',');
  const int col[6]={head.indexOf("step"),head.indexOf("time_fs"),head.indexOf("temperature_K"),head.indexOf("conserved_drift_Eh"),
                    head.indexOf("linear_momentum_au"),head.indexOf("angular_momentum_au")};
  vector<double> x[6];
  for (int l=1;l<lines.size();++l)
  {
    const QStringList cell=lines[l].split(',');
    if (cell.size()<head.size()) continue;   // linea cortada
    for (int i=0;i<6;++i) x[i].push_back(col[i]<0?0.0:cell[col[i]].toDouble());
  }
  const size_t n=x[0].size();
  if (!n || !atoms) return;
  vector<double> y; for (double d:x[3]) y.push_back(d*27211.386/atoms);
  // pendiente por minimos cuadrados, t en ps
  double mt=0,my=0; for (size_t i=0;i<n;++i) { mt+=x[1][i]/1000.0/n; my+=y[i]/n; }
  double num=0,den=0; for (size_t i=0;i<n;++i) { const double d=x[1][i]/1000.0-mt; num+=d*(y[i]-my); den+=d*d; }
  const double slope=den>0?num/den:0.0;
  const int done=int(n)-(x[0][0]==0?1:0);
  const double span=(x[1].back()-x[1][0])/1000.0;
  const bool judged=den>0 && done>=used[2] && span>=used[3];
  const int state=!judged?4:fabs(slope)>used[1]?2:fabs(slope)>used[0]?1:0;
  const QString word=!judged?tr("INFO, short run"):state==2?tr("✕ High drift"):state==1?tr("! Amber drift"):tr("✓ Low drift");
  State(bandState,Running()?1:state,Running()?tr("… Running"):word);
  bandWhy->setText(tr("%1 of %2 steps · the drift is judged only with ≥ %3 steps and ≥ %4 ps").arg(done).arg(steps).arg(used[2]).arg(used[3]));
  driftValue->setText(den>0?QString::number(slope,'f',2):QString::fromUtf8("—"));
  const double values[4]={slope,slope,double(done),span};
  for (int i=0;i<4;++i)
  {
    drift[i].value->setText(i<2?(den>0?QString::number(values[i],'f',2):QString::fromUtf8("—")):QString::number(values[i],'g',4));
    if (i>=2) State(drift[i].state,values[i]>=used[i]?0:1,values[i]>=used[i]?tr("CERTIFIED"):tr("PARTIAL"));
    else State(drift[i].state,judged?(fabs(slope)>used[i]?2:0):4,judged?(fabs(slope)>used[i]?tr("NOT CERTIFIED"):tr("CERTIFIED")):QString("INFO"));
  }
  double mean=0; int count=0; for (size_t i=0;i<n;++i) if (x[0][i]!=0) { mean+=x[2][i]; ++count; }
  mean=count?mean/count:x[2].back();
  tempValue->setText(QString("%1 K").arg(x[2].back(),0,'f',0));
  tempText->setText(tr("mean %1 K · target %2 K. It fluctuates, a lot in small systems: judge the mean.").arg(mean,0,'f',0).arg(target,0,'f',0));
  momValue->setText(QString::fromUtf8("|P| %1 · |L| %2 u.a.").arg(x[4].back(),0,'e',2).arg(x[5].back(),0,'e',2));
  conserved->Set({{"accent",tr("conserved − initial"),y}});
  temperature->SetReference(mean); temperature->Set({{"proton","T",x[2]}});
  vector<double> p,l; for (double d:x[4]) p.push_back(log10(max(1e-16,fabs(d)))); for (double d:x[5]) l.push_back(log10(max(1e-16,fabs(d))));
  momenta->Set({{"accent","|P|",p},{"amber","|L|",l}});
}
