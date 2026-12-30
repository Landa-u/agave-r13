#if not defined(BATCH)
#include <GuiFitTabs.h>
#include <cmath>
#include <memory>
#include <QtWidgets>
#include <ADPT.h>
#include <Agave.h>
#include <Atom.h>
#include <Checkpoint.h>
#include <DeltaSCF.h>
#include <Element.h>
#include <Global.h>
#include <GuiReflow.h>
#include <QM.h>
#include <SCF.h>
#include <Species.h>
#include <Structure.h>
#include <System.h>
#include <Units.h>
#include <QGridLayout>
#include <QHBoxLayout>
#include <WinADPT.h>
#include <WinGeo.h>
#include <WinQM.h>
#include <WinPlot.h>
#include <Equation.h>

using namespace std;

WinADPT::WinADPT( Agave *ix , QM *iqm ) : QWidget( 0 )
{
  agv=ix;qm=iqm;
  setWindowTitle("ADPT");
  QVBoxLayout *lay=new QVBoxLayout(this);
  lay->addWidget(Equation::Header(tr("ADPT · Teoría de perturbación de densidad auxiliar"),
    tr("Respuesta de los coeficientes de ajuste de la densidad auxiliar ante una perturbación, sobre una referencia ADFT convergida con ocupaciones enteras a T = 0. Se obtienen los descriptores de DFT conceptual, la energía de remoción de un orbital y la polarizabilidad."),this));
  Reflow *row=new Reflow;
  speciesBox=new QComboBox(this);speciesBox->setObjectName("AdptSpecies");speciesBox->addItems({tr("Electrón"),tr("Positrón"),tr("Protón")});
  spinBox=new QComboBox(this);spinBox->setObjectName("AdptSpin");spinBox->addItems({tr("Alfa"),tr("Beta")});
  typea=ELECTRON;
  connect(speciesBox,QOverload<int>::of(&QComboBox::activated),this,[this](int i){typea=i==0?ELECTRON:(i==1?POSITRON:PROTON);});
  connect(spinBox,QOverload<int>::of(&QComboBox::activated),this,[this](int i){spina=i;});
  deltaBox=new QCheckBox(tr("Incluir ΔSCF (dos SCF adicionales: N−1 y N+1)"),this);deltaBox->setObjectName("ConceptualDelta");
  QPushButton *go=new QPushButton(tr("Calcular descriptores"),this);go->setObjectName("ConceptualCompute");
  connect(go,&QPushButton::clicked,this,&WinADPT::ComputeConceptual);
  row->addWidget(speciesBox);row->addWidget(spinBox);row->addWidget(deltaBox);row->addWidget(go);
  lay->addLayout(row);
  stopButton=new QPushButton(tr("Detener"),this);stopButton->setObjectName("AdptStop");stopButton->setVisible(false);
  stopButton->setToolTip(tr("Detiene al terminar la etapa en curso y descarta el resultado."));
  connect(stopButton,&QPushButton::clicked,this,&WinADPT::Stop);lay->addWidget(stopButton,0,Qt::AlignLeft);
  clock=new QTimer(this);connect(clock,&QTimer::timeout,this,&WinADPT::ShowStage);
  connect(qApp,&QCoreApplication::aboutToQuit,this,[this]{ cancel=true; Join(); });
  status=new QLabel(tr("Elige la especie y el espín cuyo HOMO y LUMO se perturban."),this);
  status->setObjectName("ConceptualStatus");status->setWordWrap(true);lay->addWidget(status);

  QTabWidget *tabs=new FitTabs;
  connect(tabs,&QTabWidget::currentChanged,this,[tabs](){ tabs->updateGeometry(); });
  QWidget *cd=new QWidget(this);QVBoxLayout *cl=new QVBoxLayout(cd);cl->setContentsMargins(2,4,2,0);   // el dock mide 30 % de 1366: cada píxel cuenta para las columnas
  tree=new QTreeWidget(cd);tree->setObjectName("ConceptualTree");tree->setColumnCount(5);
  tree->setHeaderLabels({tr("Descriptor"),tr("Definición"),tr("ADPT"),tr("ΔSCF"),tr("Koopmans")});
  tree->setAlternatingRowColors(true);cl->addWidget(tree);
  tree->setIndentation(10);tree->setTextElideMode(Qt::ElideRight);tree->setColumnHidden(1,true);   // la definición va en el tooltip de la fila y en las ecuaciones de arriba
  tree->header()->setStretchLastSection(false);tree->header()->setSectionResizeMode(QHeaderView::ResizeToContents);tree->header()->setSectionResizeMode(0,QHeaderView::Stretch);
  atoms=new QTableWidget(0,7,cd);atoms->setObjectName("ConceptualAtoms");
  atoms->setHorizontalHeaderLabels({tr("At."),tr("f−"),tr("f0"),tr("f+"),tr("s−"),tr("s0"),tr("s+")});   // s en u.a.
  atoms->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);atoms->horizontalHeader()->setSectionResizeMode(0,QHeaderView::Fixed);atoms->horizontalHeader()->resizeSection(0,52);atoms->horizontalHeader()->setMinimumSectionSize(20);
  atoms->verticalHeader()->hide();atoms->setVerticalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
  cl->addWidget(atoms);
  species=new QTableWidget(0,3,cd);species->setObjectName("ConceptualSpecies");
  species->setHorizontalHeaderLabels({tr("Especie"),tr("Σ f−"),tr("Σ f+")});   // población
  species->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);species->horizontalHeader()->setMinimumSectionSize(20);
  species->verticalHeader()->hide();species->setVerticalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
  for(QTableWidget *t:{atoms,species}) t->setStyleSheet("QTableView::item{padding:4px 2px;} QHeaderView::section{padding:5px 3px;}");   // el tema pone 8 px por lado: no caben 7 columnas en el dock
  QLabel *cons=new QLabel(tr("Conservación: Σf es lo que gana o pierde cada especie; 1 en la perturbada y 0 en las demás."),cd);
  cons->setObjectName("MetricCaption");cons->setWordWrap(true);cl->addWidget(cons);
  cl->addWidget(species);
  cl->insertWidget(0,Equation::Header(tr("DFT conceptual"),tr("Descriptores globales y locales del conjunto canónico y gran canónico (Geerlings 2003). Los valores ADPT salen de la respuesta de la densidad auxiliar; ΔSCF, de diferencias de energía entre cálculos SCF con N−1 y N+1 partículas; Koopmans, de los orbitales congelados."),cd));
  { QVBoxLayout *g=new QVBoxLayout;g->setSpacing(2);   // una columna: cada ecuación se reduce al ancho del dock
    // orden del esquema 4 de geerlings 2003, p. 1799: μ, η, f(r); ω; luego adpt
    for(const char*k:{"cdft_potencial","cdft_koopmans","cdft_adpt_ia","cdft_dureza","cdft_locales","cdft_electro","cdft_gran","adpt_respuesta","adpt_fukui"}) g->addWidget(Equation::Block(k,cd));
    cl->insertLayout(1,g); }
  tabs->addTab(cd,tr("DFT conceptual"));

  QWidget *ob=new QWidget(this);QFormLayout *ol=new QFormLayout(ob);
  ol->addRow(Equation::Header(tr("Energía de enlace de un orbital"),tr("Energía de remoción o adición de un solo orbital, con la relajación de la matriz de Kohn–Sham calculada por ADPT."),ob));
  ol->addRow(Equation::Block("adpt_orbital",ob));
  orbitalBox=new QSpinBox(ob);orbitalBox->setRange(1,1000);orbitalBox->setObjectName("AdptOrbital");
  QPushButton *og=new QPushButton(tr("Evaluar orbital"),ob);og->setObjectName("AdptOrbitalGo");
  connect(og,&QPushButton::clicked,this,&WinADPT::ComputeOrbital);
  orbitalResult=new QLabel(ob);orbitalResult->setObjectName("AdptOrbitalResult");orbitalResult->setWordWrap(true);
  ol->addRow(tr("Orbital"),orbitalBox);ol->addRow(og);ol->addRow(orbitalResult);
  tabs->addTab(ob,tr("Energía de enlace de orbital"));

  QWidget *pl=new QWidget(this);QVBoxLayout *pll=new QVBoxLayout(pl);
  pll->addWidget(Equation::Header(tr("Polarizabilidad dipolar estática"),tr("Respuesta del momento dipolar a un campo eléctrico uniforme, calculada con ADPT con la respuesta de todas las partículas cuánticas."),pl));
  pll->addWidget(Equation::Block("adpt_polar",pl));
  QPushButton *pg=new QPushButton(tr("Calcular polarizabilidad"),pl);pg->setObjectName("AdptPolarGo");
  connect(pg,&QPushButton::clicked,this,&WinADPT::ComputePolarizability);pll->addWidget(pg);
  alphaTable=new QTableWidget(3,3,pl);alphaTable->setObjectName("AdptAlpha");
  alphaTable->setHorizontalHeaderLabels({"x","y","z"});alphaTable->setVerticalHeaderLabels({"x","y","z"});
  pll->addWidget(alphaTable);
  alphaResult=new QLabel(pl);alphaResult->setWordWrap(true);alphaResult->setObjectName("AdptAlphaResult");pll->addWidget(alphaResult);
  tabs->addTab(pl,tr("Polarizabilidad"));
  lay->addWidget(tabs,1);
  controls={speciesBox,spinBox,deltaBox,go,orbitalBox,og,pg};
}

WinADPT::~WinADPT()
{
  cancel=true;
  Join();
}

void WinADPT::Join()
{
  if(worker.joinable()) worker.join();
}

void WinADPT::Lock(bool on)
{
  for(QWidget* w:controls) w->setEnabled(!on);
  stopButton->setVisible(on);stopButton->setEnabled(on);
  if(agv->wingeo) agv->wingeo->setEnabled(!on);
  if(agv->winplot) agv->winplot->setEnabled(!on);   // el hilo escribe las matrices
  if(agv->winqm) agv->winqm->SetTaskMode(this,on);
}

void WinADPT::ShowStage()
{
  if(running && !cancel) out->setText(tr("Calculando: %1 · %2 s").arg(stageText).arg(since.elapsed()/1000));
}

void WinADPT::Stage(const QString& text)
{
  QMetaObject::invokeMethod(this,[=]{ stageText=text;ShowStage(); },Qt::QueuedConnection);
}

void WinADPT::Stop()
{
  if(!running) return;
  cancel=true;stopButton->setEnabled(false);
  out->setText(tr("Deteniendo al terminar la etapa en curso…"));
}

void WinADPT::Launch(QLabel* label,const QString& stage,std::function<void()> work,std::function<void()> done)
{
  Join();
  out=label;stageText=stage;after=done;failure.clear();cancel=false;running=true;
  since.start();ShowStage();clock->start(500);
  Lock(true);
  worker=std::thread([this,work]{
    try { work(); }
    catch(const std::exception& e) { failure=e.what(); }
    QMetaObject::invokeMethod(this,[this]{ Finish(); },Qt::QueuedConnection);
  });
}

void WinADPT::Finish()
{
  Join();
  running=false;clock->stop();
  Lock(false);
  if(cancel) out->setText(tr("■ Detenido: no se muestran valores."));
  else if(!failure.empty()) out->setText(tr("Falló: %1").arg(QString::fromStdString(failure)));
  else after();
}

bool WinADPT::Ready(QString& why)
{
  const int sa=qm->sys->FindSpeciesIndex(typea);
  if(!qm->setup || !qm->scf->Converged() || sa<0){why=tr("Se requiere una referencia convergida y una especie disponible.");return false;}
  return true;
}

// motivo por el que no hay respuesta, tal como lo da el motor
QString WinADPT::Refusal() const
{
  if(!qm->adpt_refusal.empty()) return tr("ADPT rechazado: %1").arg(QString::fromStdString(qm->adpt_refusal));
  if(qm->adpt && !qm->adpt->converged) return tr("ADPT no convergió: no se da ningún valor.");
  return tr("ADPT no está disponible (se requiere ADFT con ocupaciones enteras a T=0) o la especie/espín no tiene HOMO/LUMO.");
}

// deja la procedencia y reescribe el .agvchk del estado cargado
QString WinADPT::Persist(const QString& what,bool fukui)
{
  if(!qm->adpt_refusal.empty()) return QString();   // rechazado: nada que guardar
  const std::string origin=QString("%1 %2 %3").arg(typea==ELECTRON?"ELECTRON":typea==POSITRON?"POSITRON":typea==PROTON?"PROTON":"HYDROGEN").arg(spina?"BETA":"ALPHA").arg(what).toStdString();
  qm->results.settings["response_density"]=origin;
  if(fukui) qm->results.settings["response_fields"]=origin;
  if(agv && agv->winplot) agv->winplot->RefreshFields();
  const QString file=agv ? agv->opened_file : QString();
  // solo sobre el mismo calculo que se abrio
  if(!file.endsWith(".agvchk",Qt::CaseInsensitive) || !qm->setup || !qm->scf->Converged() ||
     qm->results.scf_run!=agv->opened_run) return tr("Los campos viven solo en esta sesión.");
  std::string error;
  if(!Checkpoint::Save(qm,QFile::encodeName(file).constData(),&error)) return tr("No se guardó: %1").arg(QString::fromStdString(error));
  return tr("Guardado en %1").arg(QFileInfo(file).fileName());
}

void WinADPT::ComputeOrbital()
{
  if(running || (agv->winqm && agv->winqm->TaskRunning())) return;
  QString why;
  if(!Ready(why)){QMessageBox::warning(this,tr("ADPT"),why);return;}
  const int sa=qm->sys->FindSpeciesIndex(typea);Species *sp=qm->sys->species[sa];
  const int orb=orbitalBox->value()-1;
  if(spina<0||spina>=(int)sp->nspin||orb>=sp->nmo[spina]){orbitalResult->setText(tr("Orbital o espín fuera de rango."));return;}
  struct R { double v=0.0; bool ok=false; };
  auto r=std::make_shared<R>();
  const int type=typea,spin=spina;
  Launch(orbitalResult,tr("respuesta ADPT del orbital %1").arg(orb+1),
    [this,r,type,spin,orb]{
      if(!qm->adpt) qm->PrepareForADPT();
      r->ok=qm->adpt!=0;
      if(r->ok){ qm->adpt->keep_fukui=false; r->ok=qm->ParticleBindingEnergy(type,spin,orb,&r->v);qm->adpt->keep_fukui=true; }
    },
    [this,r,sp,spin,orb]{
      const QString saved=Persist(QString::number(orb+1),false);
      if(!r->ok){orbitalResult->setText(Refusal()+"\n"+saved);return;}
      orbitalResult->setText(tr("Orbital %1: ε = %2 eV, Koopmans −ε = %3 eV, ADPT = %4 eV")
        .arg(orb+1).arg(HartreeToeV(sp->moe[spin][orb]),0,'f',4).arg(-HartreeToeV(sp->moe[spin][orb]),0,'f',4).arg(HartreeToeV(r->v),0,'f',4)+"\n"+saved);
    });
}

void WinADPT::ComputePolarizability()
{
  if(running || (agv->winqm && agv->winqm->TaskRunning())) return;
  QString why;
  if(!Ready(why)){QMessageBox::warning(this,tr("ADPT"),why);return;}
  struct R { double al[3][3]; bool ok=false; };
  auto r=std::make_shared<R>();
  alphaTable->clearContents();
  Launch(alphaResult,tr("respuesta ADPT al campo eléctrico"),
    [this,r]{
      if(!qm->adpt) qm->PrepareForADPT();
      r->ok=qm->adpt && qm->adpt->Polarizability(r->al);
    },
    [this,r]{
      QString saved;
      if(qm->adpt){
        for(size_t js=0;js<qm->sys->species.size();js++) qm->sys->species[js]->response_status[2]=r->ok?1:2;
        saved=Persist("HOMO,LUMO polarizability",false);
      }
      if(!r->ok){alphaResult->setText(Refusal()+"\n"+saved);return;}
      for(int i=0;i<3;i++) for(int j=0;j<3;j++) alphaTable->setItem(i,j,new QTableWidgetItem(QString::number(r->al[i][j],'f',5)));
      if (agv->winplot) agv->winplot->SetPolarizability(r->al);
      alphaResult->setText(tr("α media = Tr(α)/3 = %1 u.a.").arg((r->al[0][0]+r->al[1][1]+r->al[2][2])/3.0,0,'f',5)+"\n"+saved);
    });
}

void WinADPT::ComputeConceptual()
{
  if(running || (agv->winqm && agv->winqm->TaskRunning())) return;
  const int sa=qm->sys->FindSpeciesIndex(typea);
  if(!qm->setup || !qm->scf->Converged() || sa<0){
    QMessageBox::warning(this,tr("DFT conceptual"),tr("Se requiere una referencia convergida y una especie disponible."));return;
  }
  struct R { double e0=0.0,em=NAN,ep=NAN; std::string why; bool deltaOk=false,ok=false; ConceptualSet cs; };
  auto r=std::make_shared<R>();
  const bool wantDelta=deltaBox && deltaBox->isChecked() && qm->sys->species[sa]->type==ELECTRON;
  const int type=typea,spin=spina;
  Launch(status,wantDelta?tr("ΔSCF (N−1 y N+1)"):tr("respuesta ADPT"),
    [this,r,type,spin,wantDelta]{
      if(wantDelta){   // dscf rehace el scf: el adpt anterior ya no vale
        r->deltaOk=DeltaSCF::ElectronEnergies(qm,spin,r->e0,r->em,r->ep,r->why);
        if(qm->adpt){ delete qm->adpt; qm->adpt=0; }
        if(cancel) return;
        Stage(tr("respuesta ADPT"));
      }
      if(!qm->adpt) qm->PrepareForADPT();
      r->ok=qm->adpt && qm->adpt->Conceptual(type,spin,r->cs);
    },
    [this,r,sa,wantDelta]{
  const double em=r->em,ep=r->ep;
  const bool deltaOk=r->deltaOk,ok=r->ok;
  const QString deltaNote=QString::fromStdString(r->why);
  const ConceptualSet& cs=r->cs;
  const QString saved=qm->adpt ? Persist("HOMO,LUMO",true) : QString();   // Fukui and softness are plottable now
  if(!ok){
    status->setText(Refusal()+"\n"+saved);
    return;
  }
  const bool dI=deltaOk && !std::isnan(em),dA=deltaOk && !std::isnan(ep);
  const double eV=HartreeToeV(1.0);
  auto fe=[&](double x){return QString::number(x*eV,'f',4);};   // la unidad va en el nombre de la fila
  auto fa=[&](double x){return QString::number(x,'f',6);};
  const double mu=cs.Mu(),eta=cs.Eta(),muk=cs.Mu(true),etak=cs.Eta(true);
  const double Id=dI?em-cs.energy:0.0,Ad=dA?cs.energy-ep:0.0;
  const bool dBoth=dI&&dA;
  const double mud=-0.5*(Id+Ad),etad=0.5*(Id-Ad);
  double nel=0.0;
  for(int s=0;s<qm->sys->species[sa]->nspin;s++) nel+=qm->sys->species[sa]->npart[s];
  auto inv=[&](double e){return e>1.0e-12?1.0/(2.0*e):0.0;};
  auto om=[&](double m,double e){return e>1.0e-12?m*m/(4.0*e):0.0;};
  const QString nd=QStringLiteral("—");
  tree->clear();
  auto row=[&](QTreeWidgetItem*parent,const QString&a,const QString&b,const QString&c,const QString&d,const QString&k){
    QTreeWidgetItem*it=parent?new QTreeWidgetItem(parent,QStringList{a,b,c,d,k}):new QTreeWidgetItem(QStringList{a,b,c,d,k});
    const QString tip=b.isEmpty()?a:a+QStringLiteral(" — ")+b;   // la definición (columna oculta) en cada celda
    for(int i=0;i<5;i++) it->setToolTip(i,i>=2&&!it->text(i).isEmpty()?it->text(i)+QStringLiteral("  ·  ")+tip:tip);
    if(!parent) tree->addTopLevelItem(it);
    if(c.isEmpty()&&d.isEmpty()&&k.isEmpty()) it->setFirstColumnSpanned(true);   // títulos de grupo y campos de Rendering ocupan toda la fila
    return it;};
  const auto where=[](const char*t){return QObject::tr("→ %1").arg(QString::fromUtf8(t));};   // el campo se grafica en Rendering
  QTreeWidgetItem *can=row(nullptr,tr("Conjunto canónico E[N, v(r)] · N = %1").arg(nel),"","","","");
  row(can,tr("Orden 0 · Eh"),"","","","");
  row(can,"E","E[N,v]",QString::number(cs.energy,'f',5),QString::number(cs.energy,'f',5),"");
  if(deltaOk){
    row(can,"E(N−1)","SCF, N−1 electrones","",dI?QString::number(em,'f',5):nd,"");
    row(can,"E(N+1)","SCF, N+1 electrones","",dA?QString::number(ep,'f',5):nd,"");
  }
  row(can,tr("Orden 1 · eV"),"","","","");
  row(can,"μ","(∂E/∂N)_v = −(I+A)/2",fe(mu),dBoth?fe(mud):nd,fe(muk));
  row(can,"I","E(N−1) − E(N)",fe(cs.I),dI?fe(Id):nd,fe(-cs.eps_homo));
  row(can,"A","E(N) − E(N+1)",fe(cs.A),dA?fe(Ad):nd,fe(-cs.eps_lumo));
  row(can,"ρ(r)  "+where("Densities"),"(δE/δv(r))_N","","","");
  row(can,tr("Orden 2 · eV"),"","","","");
  row(can,"S⁻¹","2η = (∂²E/∂N²)_v",fe(2.0*eta),dBoth?fe(2.0*etad):nd,fe(2.0*etak));
  row(can,"η","½ ∂²E/∂N² = (I−A)/2",fe(eta),dBoth?fe(etad):nd,fe(etak));
  row(can,"f(r)  "+where("Response · FUKUI"),"(∂ρ/∂N)_v = ∂μ/∂v(r)","","","");
  row(can,"χ(r,r')  "+tr("no calculado"),"δ²E/δv δv'","","","");
  QTreeWidgetItem *gc=row(nullptr,tr("Conjunto gran canónico Ω[μ, v(r)]"),"","","","");
  row(gc,tr("Orden 0 · Eh"),"","","","");
  row(gc,"Ω","E − Nμ",QString::number(cs.energy-nel*mu,'f',5),dBoth?QString::number(cs.energy-nel*mud,'f',5):nd,QString::number(cs.energy-nel*muk,'f',5));
  row(gc,tr("Orden 1"),"","","","");
  row(gc,"N","−(∂Ω/∂μ)_v",QString::number(nel,'f',2),"","");
  row(gc,tr("Orden 2 · u.a."),"","","","");
  row(gc,"S","1/(2η) = (∂N/∂μ)_v",QString::number(inv(eta),'f',6),dBoth?QString::number(inv(etad),'f',6):nd,QString::number(inv(etak),'f',6));
  row(gc,"s(r)  "+where("Response · SOFTNESS"),"S f(r)","","","");
  row(gc,"s(r,r')  "+tr("no calculado"),"−δ²Ω/δv δv'","","","");
  QTreeWidgetItem *dv=row(nullptr,tr("Derivados · ω en eV"),"","","","");
  row(dv,"ω","μ²/(4η)",fe(om(mu,eta)),dBoth?fe(om(mud,etad)):nd,fe(om(muk,etak)));
  row(dv,"ΔN_max","−μ/(2η)",QString::number(eta>1.0e-12?-mu/(2.0*eta):0.0,'f',4),dBoth&&etad>1.0e-12?QString::number(-mud/(2.0*etad),'f',4):nd,QString::number(etak>1.0e-12?-muk/(2.0*etak):0.0,'f',4));
  tree->expandAll();
  tree->setVerticalScrollBarPolicy(Qt::ScrollBarAlwaysOff);   // el dock ya desplaza; su barra le quitaría ancho a las columnas
  { int rows=0;QTreeWidgetItemIterator it(tree);while(*it){rows++;++it;}
    tree->setFixedHeight(tree->header()->sizeHint().height()+rows*tree->sizeHintForRow(0)+6); }

  const double S=inv(eta);
  atoms->setRowCount(cs.n_atoms);
  for(int ia=0;ia<cs.n_atoms;ia++){
    const double fm=cs.fm[ia],fp=cs.fp[ia],f0=0.5*(fm+fp);
    const double v[6]={fm,f0,fp,S*fm,S*f0,S*fp};
    atoms->setItem(ia,0,new QTableWidgetItem(QString("%1 %2").arg(ia+1).arg(ELEMENT_SYMBOL[qm->sys->mol->atom[ia]->atomic_number])));
    for(int c=0;c<6;c++){ QTableWidgetItem *w=new QTableWidgetItem(QString::number(v[c],'f',3));w->setToolTip(fa(v[c]));atoms->setItem(ia,c+1,w); }   // 3 decimales caben en el dock; el tooltip trae 6
  }
  species->setRowCount(qm->sys->species.size());
  for(size_t js=0;js<qm->sys->species.size();js++){
    species->setItem(js,0,new QTableWidgetItem(QString("%1").arg(qm->sys->species[js]->type==ELECTRON?"Electrón":(qm->sys->species[js]->type==PROTON?"Protón":(qm->sys->species[js]->type==POSITRON?"Positrón":qm->sys->species[js]->hydrogen_hartree_block?QString("Hidrógeno (átomo %1)").arg(qm->sys->species[js]->hydrogen_atom_index+1):QString("Hidrógeno"))))));
    species->setItem(js,1,new QTableWidgetItem(fa(cs.trace_m[js])));
    species->setItem(js,2,new QTableWidgetItem(fa(cs.trace_p[js])));
  }
  for(QTableWidget *t:{atoms,species}) t->setFixedHeight(t->horizontalHeader()->sizeHint().height()+(t->rowCount()?t->rowCount()*t->rowHeight(0):0)+2*t->frameWidth());
  QString msg=tr("Especie perturbada: %1, espín %2. Energías en eV.")
      .arg(qm->sys->species[sa]->type==ELECTRON?"electrón":(qm->sys->species[sa]->type==PROTON?"protón":qm->sys->species[sa]->type==POSITRON?"positrón":QString("hidrógeno (átomo %1)").arg(qm->sys->species[sa]->hydrogen_atom_index+1))).arg(spina==0?"α":"β");
  if(wantDelta && !deltaOk) msg+=tr(" ΔSCF falló: %1.").arg(deltaNote);
  status->setText(msg+"\n"+saved);
    });
}

#endif
