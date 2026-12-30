/*
This file is part of Agave software.
*/
#if not defined(BATCH)

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <sstream>

#include <QtWidgets>
#include <QtConcurrent>

#include <Agave.h>
#include <QM.h>
#include <SCF.h>
#include <StaticAnalysis.h>
#include <Structure.h>
#include <System.h>
#include <WinAngular.h>
#include <Equation.h>
#include <GuiRadial.h>
#include <GuiInput.h>
#include <QTimer>
#include <WinGeo.h>
#include <WinPlot.h>
#include <WinQM.h>
#include <GuiReflow.h>
#include <GuiSection.h>
#include <Theme.h>

namespace
{
QString FriendlyName(const QString& raw)
{
  QString name=raw;
  name.replace("T_Weizsaecker",QObject::tr("Weizsäcker kinetic energy"));
  name.replace("T_Pauli",QObject::tr("Pauli/Fermi kinetic energy"));
  name.replace("radial_norm_residual",QObject::tr("One-centre grid norm residual"));
  name.replace("T_grid",QObject::tr("Kinetic energy on the grid"));
  name.replace("quadrupole_kl",QObject::tr("Quadrupole component"));
  name.replace("dipole_k",QObject::tr("Dipole component"));
  name.replace("rho2_total",QObject::tr("Integral of ρ²"));
  name.replace("Ylm_weight_beyond_lmax",QObject::tr("Y_lm weight beyond lmax"));
  name.replace("r_rho_max",QObject::tr("Radius of maximum density"));
  name.replace("r_radial_max",QObject::tr("Radius of maximum radial density"));
  name.replace("T_analytic",QObject::tr("Total kinetic energy"));
  name.replace("T_angular",QObject::tr("Angular kinetic energy"));
  name.replace("T_radial_independent_grid",QObject::tr("Independent radial kinetic estimate"));
  name.replace("T_radial",QObject::tr("Radial kinetic energy (total − angular)"));
  name.replace("sum_l_i_squared",QObject::tr("Sum of individual ⟨lᵢ²⟩"));
  name.replace("L_total_squared",QObject::tr("Global ⟨L²⟩"));
  name.replace("r_mean",QObject::tr("Mean radial distance"));
  name.replace("radial_sigma",QObject::tr("Radial standard deviation"));
  name.replace("r_99.9_percent",QObject::tr("99.9% density radius"));
  name.replace("quadrupolar_anisotropy",QObject::tr("Quadrupolar anisotropy"));
  name.replace("contact_alpha_beta",QObject::tr("Opposite-spin fermionic contact"));
  name.replace("partition_residual",QObject::tr("Independent radial/angular balance residual"));
  name.replace('_',' ');
  return name;
}

double AngularKey(const char *key,double def)
{
  const std::string v=GuiInput::Remembered(key); return v.empty()?def:atof(v.c_str());
}

QString F6(double v) { return QString::number(std::fabs(v)<1e-10?0.0:v,'g',6); }   // ruido numerico

// barra apilada: cada trozo con su color del tema y, si cabe, su nombre
struct Part { double value; const char *tone; QString name; };
class Bar : public QWidget
{
public:
  std::vector<Part> parts;
  Bar(const std::vector<Part>& p,QWidget *parent,int height=16) : QWidget(parent),parts(p) { setFixedHeight(height);setMinimumWidth(60); }
protected:
  void paintEvent(QPaintEvent*) override
  {
    const bool light=Theme::Light();
    QPainter g(this);g.fillRect(rect(),Theme::Color("card",light));
    double total=0,x=0;for (const Part& p:parts) total+=std::max(0.0,p.value);
    if (!(total>0)) return;
    for (const Part& p:parts)
    {
      const double w=width()*std::max(0.0,p.value)/total;
      const QRectF r(x,0,w,height());g.fillRect(r,Theme::Color(p.tone,light));
      if (!p.name.isEmpty() && g.fontMetrics().horizontalAdvance(p.name)+8<w)
      { g.setPen(Theme::Color("card",light));g.drawText(r,Qt::AlignCenter,p.name); }
      x+=w;
    }
    g.setPen(Theme::Color("ink",light));g.setOpacity(0.3);g.drawRect(rect().adjusted(0,0,-1,-1));
  }
};

const char *const LTone[6]={"accent","proton","green","amber","beta","ink"};

// alto justo, el dock ya desplaza; wide: la columna que cede y parte linea
void Fit(QTableWidget *t);
QTableWidget *Grid(const QStringList& heads,QWidget *parent,int wide=-1)
{
  QTableWidget *t=new QTableWidget(0,heads.size(),parent);
  t->setHorizontalHeaderLabels(heads);t->verticalHeader()->setVisible(false);
  t->setEditTriggers(QAbstractItemView::NoEditTriggers);t->setWordWrap(true);
  t->horizontalHeader()->setSectionResizeMode(wide<0?QHeaderView::Stretch:QHeaderView::ResizeToContents);
  if (wide>=0) t->horizontalHeader()->setSectionResizeMode(wide,QHeaderView::Stretch);
  QObject::connect(t->horizontalHeader(),&QHeaderView::sectionResized,t,[t]{ QTimer::singleShot(0,t,[t]{ Fit(t); }); });   // con todas las columnas ya en su ancho
  t->setVerticalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
  return t;
}
void Fit(QTableWidget *t)
{
  t->resizeRowsToContents();
  for (int r=0;r<t->rowCount();r++) t->setRowHeight(r,t->rowHeight(r)+4);   // los superindices piden mas alto
  int h=(t->horizontalHeader()->isHidden()?0:t->horizontalHeader()->sizeHint().height())+4;
  for (int r=0;r<t->rowCount();r++) h+=t->rowHeight(r);
  t->setFixedHeight(h);
}
void Cell(QTableWidget *t,int r,int c,const QString& text,const QString& problem=QString())
{
  QTableWidgetItem *item=new QTableWidgetItem(text);item->setToolTip(problem.isEmpty()?text:problem);
  if (!problem.isEmpty()) item->setForeground(Theme::Color("red",Theme::Light()));
  t->setItem(r,c,item);
}
QLabel *Say(const QString& text,QWidget *parent)
{
  QLabel *l=new QLabel(text,parent);l->setWordWrap(true);return l;
}
void Empty(QLayout *layout)
{
  QLayoutItem *it;
  while ((it=layout->takeAt(0))) { if (it->widget()) it->widget()->deleteLater(); delete it; }
}
}

WinAngular::WinAngular(Agave *a,QM *q):QWidget(0),agv(a),qm(q),pendingReport(0),cancelRequested(false),stage(0)
{
  QVBoxLayout *main=new QVBoxLayout(this);main->setContentsMargins(0,0,0,0);
  main->addWidget(Equation::Header(tr("¿Dónde está cada partícula y qué forma tiene?"),
    tr("Magnitudes de un SCF convergido, calculadas en una malla molecular y comprobadas en otra independiente."),this));
  requirement=Say(QString(),this);requirement->setObjectName("AngularRequirement");main->addWidget(requirement);

  Reflow *actions=new Reflow;   // gate 1366×768: wraps in a narrow Input Builder
  runButton=new QPushButton(tr("Calcular"),this);runButton->setObjectName("AngularRun");
  cancelButton=new QPushButton(tr("Cancelar"),this);cancelButton->setEnabled(false);
  saveButton=new QPushButton(tr("Guardar resultados"),this);
  connect(runButton,SIGNAL(clicked()),this,SLOT(Evaluate()));
  connect(cancelButton,SIGNAL(clicked()),this,SLOT(Cancel()));
  connect(saveButton,SIGNAL(clicked()),this,SLOT(Save()));
  actions->addWidget(runButton);actions->addWidget(cancelButton);actions->addWidget(saveButton);
  main->addLayout(actions);
  parameters=Say(QString(),this);main->addWidget(parameters);

  radial=GuiRadial::Create(this);
  pick=radial->findChild<QComboBox*>("RadialSpecies");
  { QHBoxLayout *row=new QHBoxLayout;row->addWidget(new QLabel(tr("Partícula"),this));row->addWidget(pick,1);main->addLayout(row); }
  connect(pick,QOverload<int>::of(&QComboBox::currentIndexChanged),this,[this](int){ Render(); });

  QHBoxLayout *gauge=new QHBoxLayout;
  convergence=new QLabel(this);
  progress=new QProgressBar(this);progress->setRange(0,2);progress->setValue(0);progress->setVisible(false);
  gauge->addWidget(convergence,1);gauge->addWidget(progress);
  main->addLayout(gauge);
  ticker=new QTimer(this);ticker->setInterval(200);
  connect(ticker,&QTimer::timeout,this,[this](){
    const int s=stage.load();progress->setValue(s>0?s-1:0);
    progress->setFormat(s==2?tr("Malla de control"):tr("Malla principal"));
    AngularSnapshot a; a.tolerance=tolerance; a.stage=s; emit progressChanged(a);
  });
  status=Say(QString(),this);main->addWidget(status);

  groups=new QWidget(this);QVBoxLayout *gv=new QVBoxLayout(groups);gv->setContentsMargins(0,0,0,0);main->addWidget(groups);
  const auto section=[&](const QString& title,bool open){ GuiSection *s=new GuiSection(title,open,groups);gv->addWidget(s);return s; };
  const auto equation=[](GuiSection *s,const char *key){ s->col->addWidget(Equation::Block(key,s->body)); };
  const auto content=[](GuiSection *s){ QVBoxLayout *v=new QVBoxLayout;s->col->addLayout(v);return v; };
  GuiSection *s1=section(tr("1 · ¿A qué distancia?"),true);
  s1->col->addWidget(Say(tr("A qué distancia del núcleo está la partícula y cuánto se extiende."),s1->body));
  equation(s1,"ang_r");equation(s1,"ang_sigma");s1->col->addWidget(radial);distance=content(s1);
  GuiSection *s2=section(tr("2 · ¿Qué forma tienen los orbitales?"),true);
  s2->col->addWidget(Say(tr("De qué tipo es cada orbital visto desde el núcleo: los pesos son fracciones de una partícula y suman 1."),s2->body));
  equation(s2,"ang_ylm");shape=content(s2);equation(s2,"ang_rho2");density=content(s2);
  GuiSection *s3=section(tr("3 · ¿Cómo se mueve?"),true);
  s3->col->addWidget(Say(tr("Cuánta energía de movimiento tiene, qué parte es de giro alrededor del núcleo y qué parte impone la antisimetría."),s3->body));
  equation(s3,"ang_Tang");equation(s3,"ang_Tw");kinetic=content(s3);equation(s3,"ang_L2");momentum=content(s3);
  GuiSection *s4=section(tr("4 · ¿Está deformada?"),true);
  s4->col->addWidget(Say(tr("Hacia dónde se desplaza la nube y cuánto se aparta de una esfera. Sin carga; se mide desde el núcleo."),s4->body));
  equation(s4,"ang_dipolo");equation(s4,"ang_cuadru");equation(s4,"ang_aniso");deformation=content(s4);
  shapeClusters=new QVBoxLayout;gv->addLayout(shapeClusters);
  GuiSection *s5=section(tr("5 · ¿Me puedo fiar?"),false);verdict=s5->head;trust=content(s5);

  watcher=new QFutureWatcher<bool>(this);
  connect(watcher,SIGNAL(finished()),this,SLOT(EvaluationFinished()));
  // deshabilitada la pagina, otro hilo puede estar escribiendo scf
  runButton->setEnabled(false);
  QTimer *ready=new QTimer(this);ready->start(200);
  connect(ready,&QTimer::timeout,this,[this](){ if (isEnabled() && !watcher->isRunning()) CheckRequirement(); });
  CheckRequirement();Render();
}

// lo mismo que exige StaticAnalysis::Run, dicho antes de pulsar
void WinAngular::CheckRequirement()
{
  if (agv && agv->winqm && agv->winqm->TaskRunning()) { runButton->setEnabled(false); return; }   // otro hilo escribe
  const bool scf=qm && qm->setup && qm->scf && qm->scf->Converged();
  int classical=-1;
  if (qm && qm->sys && qm->sys->mol) classical=qm->sys->mol->Natom()-int(qm->sys->QuantumHydrogenOwners().size());
  const bool state=scf && !qm->scf->MerminEnabled() && !qm->pbc;
  const auto line=[](bool ok,const QString& text){ return (ok?QStringLiteral("✓ "):QStringLiteral("✕ "))+text; };
  QString text=line(classical==1,classical<0?tr("Un solo núcleo clásico (es el origen)"):tr("Núcleos clásicos: %1; se admite exactamente 1").arg(classical));
  text+='\n'+line(state,tr("SCF convergido, no periódico, T = 0"));
  if (requirement->text()!=text) requirement->setText(text);
  runButton->setEnabled(state && classical==1);
  runButton->setToolTip(runButton->isEnabled()?QString():text);
  parameters->setText(tr("lmax %1 · tolerancia de malla %2 (se fijan en MÉTODO)")
    .arg(int(AngularKey("ANGULAR_LMAX",4))).arg(AngularKey("ANGULAR_GRID_TOL",1e-5),0,'g',2));
}

void WinAngular::Render()
{
  if (!groups) return;
  for (QVBoxLayout *l:{distance,shape,density,kinetic,momentum,deformation,trust,shapeClusters}) Empty(l);
  groups->setVisible(!values.empty());
  if (values.empty()) return;
  const std::string species=pick->currentData().toString().toStdString(),prefix=species+".";
  const auto find=[&](const std::string& key){ const auto it=values.find(prefix+key); return it==values.end()?nullptr:&it->second; };
  const auto problem=[&](const StaticObservable *v){
    return !v || v->status=="GRID_CHECK_PASSED"?QString():tr("No pasa la malla de control: cambio %1, tolerancia %2.").arg(v->error,0,'g',3).arg(v->tol,0,'g',3); };
  const StaticObservable *norm=find("radial_norm_residual");
  const bool resolved=!norm || norm->status=="GRID_CHECK_PASSED";   // Y_lm necesita la malla de un centro
  const QString unresolved=tr("La malla de un centro no resuelve esta densidad (partícula lejos del núcleo).");

  // propiedad y valor; una clave ausente se muestra como —
  struct Row { QString name; std::string key; QString unit; };
  const auto props=[&](QVBoxLayout *into,const std::vector<Row>& rows){
    QTableWidget *t=Grid({tr("Propiedad"),tr("Valor")},groups,0);t->horizontalHeader()->setVisible(false);t->setRowCount(int(rows.size()));
    for (size_t i=0;i<rows.size();i++)
    {
      const StaticObservable *v=find(rows[i].key);
      Cell(t,int(i),0,rows[i].name);
      Cell(t,int(i),1,v?F6(v->value)+(rows[i].unit.isEmpty()?QString():' '+rows[i].unit):QStringLiteral("—"),problem(v));
    }
    Fit(t);into->addWidget(t);
  };
  const auto at=[&](const std::string& key){ const StaticObservable *v=find(key); return v?v->value:0.0; };

  props(distance,{{tr("Distancia radial media ⟨r⟩"),"r_mean","bohr"},{tr("Desviación estándar radial σ_r"),"radial_sigma","bohr"},
    {tr("Radio de máxima densidad"),"r_rho_max","bohr"},{tr("Radio de máxima densidad radial"),"r_radial_max","bohr"},
    {tr("Radio del 99.9 % de la densidad"),"r_99.9_percent","bohr"}});

  // orbitales: barra s–g y lectura en texto
  const char *const letter[5]={"s","p","d","f","g"};
  if (orbitals.empty()) shape->addWidget(Say(tr("Los pesos por orbital no están en el checkpoint: vuelve a calcular."),groups));
  else
  {
    QString legend;for (int l=0;l<5;l++) legend+=QString("<span style='color:%1'>■</span> %2 &nbsp; ").arg(Theme::Color(LTone[l],Theme::Light()).name(),letter[l]);
    legend+=QString("<span style='color:%1'>■</span> %2").arg(Theme::Color(LTone[5],Theme::Light()).name(),tr("resto"));
    shape->addWidget(Say(legend,groups));
    QTableWidget *t=Grid({tr("Orbital"),tr("Peso por l"),tr("Lectura")},groups,0);
    t->horizontalHeader()->setSectionResizeMode(1,QHeaderView::Fixed);t->setColumnWidth(1,80);
    for (const StaticOrbitalRow& r:orbitals)
    {
      if (r.species!=prefix) continue;
      const int i=t->rowCount();t->insertRow(i);
      const int a=r.first+1,b=r.first+int(r.members.size());
      const QString number=(a==b?QString::number(a):QString("%1–%2").arg(a).arg(b))+(r.spin.empty()?QString():' '+QString::fromStdString(r.spin));
      const QString unit=species.compare(0,8,"ELECTRON")==0?QStringLiteral("e⁻"):species.compare(0,6,"PROTON")==0?QStringLiteral("p⁺"):QString();
      QString role=QString::fromStdString(r.role);role.replace("occupied",tr("ocupado"));
      const QString bad=r.bad?tr("La malla de control cambia estos pesos en %1.").arg(r.error,0,'g',3):QString();
      Cell(t,i,0,number+'\n'+role+(r.members.size()>1?tr(", degenerado"):QString())+QString("\n%1 Eh\n%2 %3").arg(F6(r.energy),F6(r.occupation),unit),bad);
      if (!resolved) { Cell(t,i,1,QStringLiteral("—"),unresolved);Cell(t,i,2,number+": —",unresolved);continue; }
      std::vector<Part> parts;std::vector<std::pair<double,QString> > order;
      for (size_t l=0;l<r.weight.size() && l<5;l++) { parts.push_back({r.weight[l],LTone[l],QString()});order.push_back({r.weight[l],letter[l]}); }
      parts.push_back({r.beyond,LTone[5],QString()});
      std::sort(order.begin(),order.end(),[](const std::pair<double,QString>& x,const std::pair<double,QString>& y){ return x.first>y.first; });
      QString text=number+": ";
      for (size_t k=0;k<order.size() && k<(order[0].first<0.75?2u:1u);k++) text+=(k?", ":"")+QString("%1 % %2").arg(std::lround(100*order[k].first)).arg(order[k].second);
      // marco sin alto fijo: el de la barra recortaria la fila
      QWidget *hold=new QWidget(t);QVBoxLayout *in=new QVBoxLayout(hold);in->setContentsMargins(2,0,2,0);
      in->addWidget(new Bar(parts,hold));t->setCellWidget(i,1,hold);
      QStringList exact;for (const auto& o:order) exact<<o.second+' '+QString::number(o.first,'f',4);
      Cell(t,i,2,text,bad);t->item(i,2)->setToolTip((bad.isEmpty()?QString():bad+'\n')+exact.join(" · "));
    }
    Fit(t);shape->addWidget(t);
  }

  // composicion l de la densidad
  density->addWidget(Say(tr("Reparte ∫ρ² entre los armónicos esféricos. No cuenta partículas: ρ² pesa las zonas densas."),groups));
  {
    const StaticObservable *total=find("rho2_total");
    QTableWidget *t=Grid({tr("l"),tr("Valor / bohr⁻³"),tr("Parte")},groups);
    std::vector<Part> parts;
    const auto row=[&](const QString& name,const StaticObservable *v,int tone){
      const int i=t->rowCount();t->insertRow(i);const bool show=v && resolved;
      Cell(t,i,0,name);
      Cell(t,i,1,show?F6(v->value):QStringLiteral("—"),show?problem(v):unresolved);
      Cell(t,i,2,show && total && total->value>0?F6(std::round(1e4*v->value/total->value)/100)+" %":QStringLiteral("—"));
      if (show && tone>=0) parts.push_back({v->value,LTone[tone],QString()});
    };
    for (int l=0;l<5;l++) if (find("Ylm_weight_l"+std::to_string(l))) row(QString("l = %1 (%2)").arg(l).arg(letter[l]),find("Ylm_weight_l"+std::to_string(l)),l);
    row(tr("resto (l > lmax)"),find("Ylm_weight_beyond_lmax"),5);
    row(QStringLiteral("∫ρ²"),total,-1);
    if (resolved) density->addWidget(new Bar(parts,groups,18));
    Fit(t);density->addWidget(t);
    if (!resolved) density->addWidget(Say(unresolved,groups));
  }

  // movimiento
  const bool pauli=find("T_Pauli")!=nullptr;
  kinetic->addWidget(Say(tr("Por dirección del movimiento"),groups));
  kinetic->addWidget(new Bar({{at("T_angular"),"accent",tr("angular")},{at("T_radial"),"green",tr("radial")}},groups,22));
  props(kinetic,{{tr("Energía cinética angular (componente física)"),"T_angular","Eh"},{tr("Energía cinética radial (total − angular)"),"T_radial","Eh"}});
  kinetic->addWidget(Say(tr("Por origen de la energía"),groups));
  kinetic->addWidget(new Bar({{at("T_Weizsaecker"),"amber",tr("Weizsäcker")},{at("T_Pauli"),"proton",tr("Pauli")}},groups,22));
  props(kinetic,{{tr("Energía cinética de Weizsäcker"),"T_Weizsaecker","Eh"},{tr("Energía cinética de Pauli/Fermi"),"T_Pauli","Eh"},{tr("Energía cinética total T"),"T_analytic","Eh"}});
  props(momentum,{{tr("⟨L²⟩ global"),"L_total_squared","ħ²"},{tr("Suma de ⟨lᵢ²⟩ individuales"),"sum_l_i_squared","ħ²"}});
  if (!pauli) momentum->addWidget(Say(tr("Cada H cuántico es un bloque de una sola partícula en un producto de Hartree: la energía de Pauli y ⟨L²⟩ no se definen."),groups));

  // deformacion: dipolo en una fila y cuadrupolo 3×3
  {
    const char *const axis[3]={"x","y","z"};
    const auto tensor=[&](const QString& title,const std::string& key,int rows){
      deformation->addWidget(Say(title,groups));
      QTableWidget *t=Grid({"x","y","z"},groups);t->setRowCount(rows);
      if (rows>1) { t->verticalHeader()->setVisible(true);t->setVerticalHeaderLabels({axis[0],axis[1],axis[2]}); }
      for (int i=0;i<rows;i++) for (int j=0;j<3;j++)
      {
        const StaticObservable *v=find(key+(rows>1?std::to_string(i):std::string())+std::to_string(j));
        Cell(t,i,j,v?F6(v->value):QStringLiteral("—"),problem(v));
      }
      Fit(t);deformation->addWidget(t);
    };
    tensor(tr("Dipolo / bohr"),"dipole_",1);
    tensor(tr("Cuadrupolo Q / bohr²"),"quadrupole_",3);
    props(deformation,{{tr("Anisotropía cuadrupolar"),"quadrupolar_anisotropy",QString()}});
  }

  // fiabilidad de la particula elegida; contactos entre especies aparte
  int failing=0;
  QTableWidget *bad=Grid({tr("Término que falla"),tr("Cambio"),tr("Tolerancia")},groups,0);
  QTableWidget *contacts=Grid({tr("Contacto"),tr("Valor")},groups,0);
  for (const auto& entry:values)
  {
    const StaticObservable& v=entry.second;
    const QString name=QString::fromStdString(entry.first);
    if (name.contains("contact")) { const int i=contacts->rowCount();contacts->insertRow(i);Cell(contacts,i,0,FriendlyName(name));Cell(contacts,i,1,F6(v.value),problem(&v)); }
    if (entry.first.compare(0,prefix.size(),prefix)!=0 || v.status=="GRID_CHECK_PASSED") continue;
    const int i=bad->rowCount();bad->insertRow(i);++failing;
    Cell(bad,i,0,FriendlyName(name.mid(int(prefix.size()))),problem(&v));Cell(bad,i,1,F6(v.error));Cell(bad,i,2,F6(v.tol));
  }
  verdict->setText(tr("5 · ¿Me puedo fiar?")+" — "+(failing?tr("%1 términos no pasan").arg(failing):tr("todos los términos pasan")));
  trust->addWidget(Say(tr("Cambio = |malla principal − malla de control|. No son resultados físicos."),groups));
  trust->addWidget(Equation::Block("ang_norma",groups));
  props(trust,{{tr("N en la malla molecular"),"N","partículas"},{tr("Residuo de norma, un centro"),"radial_norm_residual","partículas"},
    {tr("T en la malla"),"T_grid","Eh"},{tr("Residuo radial + angular − T"),"partition_residual","Eh"}});
  Fit(bad);bad->setVisible(failing);trust->addWidget(bad);
  Fit(contacts);contacts->setVisible(contacts->rowCount());trust->addWidget(contacts);
  QTableWidget *clumps=Grid({tr("Cúmulos de protones"),tr("Valor")},groups,0);
  for (const auto& entry:values) if (entry.first.compare(0,16,"PROTON_CLUSTERS.")==0)
  {
    const int i=clumps->rowCount();clumps->insertRow(i);
    Cell(clumps,i,0,QString::fromStdString(entry.first.substr(16)));Cell(clumps,i,1,F6(entry.second.value),problem(&entry.second));
  }
  Fit(clumps);clumps->setVisible(clumps->rowCount());shapeClusters->addWidget(clumps);
}

void WinAngular::Take(const std::vector<StaticObservable>& list)
{
  values.clear();
  for (const StaticObservable& v:list) values[v.name]=v;
  size_t passed=0;for (const StaticObservable& v:list) passed+=v.status=="GRID_CHECK_PASSED";
  convergence->setText(list.empty()?QString():tr("Malla de control: %1 de %2 términos pasan").arg(passed).arg(list.size()));
}

void WinAngular::LoadedCheckpoint()
{
  std::string profile,analysis;   // the last profile and the analysis archived right after it: the same run (the archive keeps every run)
  for (const ResultBlock& b:qm->results.blocks)
  {
    if (b.name=="angular_radial") { profile=b.text; analysis.clear(); }
    else if (b.name=="static_analysis" && analysis.empty()) analysis=b.text;
  }
  if (profile.empty()) analysis.clear();
  GuiRadial::Show(radial,profile,analysis);
  // observables del archivo; los orbitales no estan en esa tabla
  std::vector<StaticObservable> values_read;
  std::istringstream rows(analysis);std::string row;std::getline(rows,row);
  while (std::getline(rows,row))
  {
    std::istringstream in(row);std::string c[6];
    for (std::string& x:c) std::getline(in,x,',');
    if (c[5].empty()) continue;
    StaticObservable v;v.name=c[0];v.value=atof(c[1].c_str());v.tol=atof(c[2].c_str());v.status=c[3];v.unit=c[4];v.error=atof(c[5].c_str());
    values_read.push_back(v);
  }
  orbitals.clear();Take(values_read);Render();
  status->setText(values_read.empty()?QString():tr("Magnitudes leídas del checkpoint."));
}

WinAngular::~WinAngular()
{
  if (watcher && watcher->isRunning())
  {
    cancelRequested.store(true);
    watcher->waitForFinished();
  }
  delete pendingReport;
}


void WinAngular::Evaluate()
{
  if (watcher->isRunning() || (agv && agv->winqm && agv->winqm->TaskRunning())) return;
  delete pendingReport;pendingReport=new StaticReport;
  cancelRequested.store(false);
  runButton->setEnabled(false);saveButton->setEnabled(false);cancelButton->setEnabled(true);
  { AngularSnapshot a; a.tolerance=tolerance; emit progressChanged(a); }
  stage.store(0);progress->setValue(0);progress->setVisible(true);ticker->start();
  if (agv && agv->wingeo) agv->wingeo->setEnabled(false);
  if (agv && agv->winplot) agv->winplot->setEnabled(false);
  if (agv && agv->winqm) agv->winqm->SetTaskMode(this,true);
  status->setText(tr("Calculando. La molécula se puede seguir rotando; el avance está en Telemetry."));
  QM *calculation=qm;const int lmax=int(AngularKey("ANGULAR_LMAX",4));const double degeneracy=AngularKey("ANGULAR_DEGENERACY_TOL",1e-5),tol=tolerance=AngularKey("ANGULAR_GRID_TOL",1e-5);StaticReport *report=pendingReport;
  const std::atomic<bool> *cancel=&cancelRequested;std::atomic<int> *progressStage=&stage;
  ClusterOptions clusters;
  { const std::string on=GuiInput::Remembered("ANGULAR_CLUSTERS");clusters.enabled=!strcasecmp(on.c_str(),"ON");
    clusters.mesh=AngularKey("ANGULAR_CLUSTER_MESH",clusters.mesh);clusters.tolerance=AngularKey("ANGULAR_CLUSTER_TOL",clusters.tolerance);
    std::string all=GuiInput::Remembered("ANGULAR_CLUSTER_FRACTIONS");std::replace(all.begin(),all.end(),',',' ');
    std::istringstream list(all);std::vector<double> f;
    for (std::string x;std::getline(list,x,' ');) if (!x.empty()) f.push_back(atof(x.c_str()));
    std::sort(f.begin(),f.end(),std::greater<double>());f.erase(std::unique(f.begin(),f.end()),f.end());
    if (!f.empty()) clusters.fractions=f; }
  watcher->setFuture(QtConcurrent::run([calculation,lmax,degeneracy,tol,report,cancel,progressStage,clusters](){
    return StaticAnalysis::Run(calculation,0,*report,tol,cancel,lmax,degeneracy,progressStage,&clusters);   // el origen es el nucleo clasico
  }));
}

void WinAngular::Cancel()
{
  if (!watcher->isRunning()) return;
  cancelRequested.store(true);cancelButton->setEnabled(false);
  status->setText(tr("Cancelación pedida: termina el punto de malla en curso."));
}

void WinAngular::EvaluationFinished()
{
  const bool ok=watcher->future().result();
  CheckRequirement();saveButton->setEnabled(true);cancelButton->setEnabled(false);
  ticker->stop();progress->setVisible(false);
  { AngularSnapshot a; a.tolerance=tolerance; a.done=true; a.ok=ok; a.failure=ok?QString():QString::fromStdString(pendingReport?pendingReport->error:"Angular analysis failed.");
    if (ok) for (const StaticObservable& v:pendingReport->values) { ++a.terms; if (v.status!="GRID_CHECK_PASSED"||std::isnan(v.error)) ++a.failing; { const double er=std::fabs(v.error)*(v.tol>0?a.tolerance/v.tol:1.0); if (!(er<=a.max_error)) a.max_error=er; } }
    emit progressChanged(a); }
  if (agv && agv->wingeo) agv->wingeo->setEnabled(true);
  if (agv && agv->winplot) agv->winplot->setEnabled(true);
  if (agv && agv->winqm) agv->winqm->SetTaskMode(this,false);
  values.clear();orbitals.clear();convergence->clear();
  GuiRadial::Show(radial,std::string(),std::string());
  if (!ok)
  {
    Render();
    status->setText(QString::fromStdString(pendingReport?pendingReport->error:"Angular analysis failed."));
    if (!cancelRequested.load()) QMessageBox::warning(this,tr("Angular analysis"),status->text());
    return;
  }
  orbitals=pendingReport->orbitals;Take(pendingReport->values);
  { // the profile of this run and the observables that mark it
    std::string analysis="term,value,status\n";
    for (const StaticObservable& v:pendingReport->values) analysis+=v.name+","+QString::number(v.value,'g',17).toStdString()+","+v.status+"\n";
    GuiRadial::Show(radial,pendingReport->radial_report,analysis);
  }
  Render();
  status->setText(QString());
}

void WinAngular::Save()
{
  if (!qm || !qm->scf || !qm->scf->Converged())
  { QMessageBox::warning(this,tr("Save"),tr("A converged SCF result is required.")); return; }
  QString filename=QFileDialog::getSaveFileName(this,tr("Save calculation"),"Agave",tr("Checkpoint (*.agvchk)"));
  if (filename.isEmpty()) return;
  if (filename.endsWith(".agvchk",Qt::CaseInsensitive)) filename.chop(7);
  if (!qm->scf->SaveResults(filename.toLocal8Bit().constData()))
    QMessageBox::warning(this,tr("Save"),tr("Could not save all result files."));
}

void WinAngular::changeEvent(QEvent *e)
{
  if (e->type()==QEvent::StyleChange && groups) Render();   // the theme switch restyles the application
  QWidget::changeEvent(e);
}

#endif
