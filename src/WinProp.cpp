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

#include <QtWidgets>
#include <QtConcurrent>
#include <QStandardItemModel>

/*
#include <ADFT.h>
#include <Curve.h>
#include <Math.h>
#include <Structure.h>
#include <Agave.h>
#include <WinPlot.h>
*/
#include <GAPP.h>
#include <Agave.h>
#include <SCF.h>
#include <Structure.h>
#include <Global.h>
#include <QM.h>
#include <MPPT.h>
#include <Species.h>
#include <System.h>
#include <Units.h>
#include <WinProp.h>
#include <GuiSection.h>
#include <WinAngular.h>
#include <Equation.h>   
#include <GuiPropagator.h>
#include <GuiCriteria.h>
#include <WinGeo.h>
#include <WinPlot.h>
#include <GuiReflow.h>
#include <WinQM.h>
#include <Atom.h>
#include <Element.h>
#include <Set.h>

using namespace std;

namespace
{
}

// la altura sigue a la pestaña visible
// (la oculta contaria por su alto segun el ancho: se guarda en un marco vacio)
static void FitTabs(QTabWidget *tabs)
{
  QVector<QWidget*> pages;
  const int now=tabs->currentIndex();
  for (int i=0;i<tabs->count();i++)
  {
    QWidget *page=tabs->widget(i),*holder=new QWidget; const QString name=tabs->tabText(i);
    QVBoxLayout *in=new QVBoxLayout(holder);in->setContentsMargins(0,0,0,0);
    tabs->removeTab(i);in->addWidget(page);tabs->insertTab(i,holder,name);pages<<page;
  }
  tabs->setCurrentIndex(now);
  const auto fit=[tabs,pages](int k){ for (int i=0;i<pages.size();i++) pages[i]->setVisible(i==k); tabs->adjustSize(); };
  QObject::connect(tabs,&QTabWidget::currentChanged,tabs,fit); fit(now);
}

WinProp::WinProp( Agave *ix , QM *iqm)
      : QWidget( 0 )
{
  agv = ix;
  qm = iqm;

  setWindowTitle( "Properties" );
  tabWidget = new QTabWidget;

  strcpy(property,"Particle binding energies");

  theoryBox = new QComboBox; theoryBox->setObjectName("PropTheory");
  const struct { const char *text,*data,*help; } methods[]={
    {"Koopmans (SCF)","SCF",QT_TR_NOOP("Sin correlación: la energía del orbital SCF cambiada de signo.")},
    {"G1PP-2","G1PP-2",QT_TR_NOOP("Segundo orden: primera corrección por correlación y relajación.")},
    {"G1PP-P3","G1PP-P3",QT_TR_NOOP("Tercer orden parcial; con solo electrones omite los términos 2ph.")},
    {"G1PP-3","G1PP-3",QT_TR_NOOP("Tercer orden completo; cuesta más que P3.")},
    {"G1PP-P4","G1PP-P4",QT_TR_NOOP("G1PP-3 más cuatro términos de cuarto orden; no es el cuarto orden completo.")}};
  for (const auto& m:methods)
  { theoryBox->addItem(m.text,QString(m.data)); theoryBox->setItemData(theoryBox->count()-1,tr(m.help),Qt::ToolTipRole); }
  strcpy(theory,"SCF");
  connect(theoryBox,QOverload<int>::of(&QComboBox::activated),this,[this](int i){ ChangeTheory(theoryBox->itemData(i).toString()); });

  QToolButton *evalButton =  new QToolButton( this );
  evalButton->setText( tr("Calcular") ); evalButton->setObjectName("PropEvaluate");
  connect(evalButton,SIGNAL(clicked()), this,SLOT(Evaluate())); 

  typea = 0;
  specBox = new QComboBox; specBox->setObjectName("PropSpecies");
  specBox->addItem(tr("Electrón"),QString("Electron"));
  specBox->addItem(tr("Positrón"),QString("Positron"));
  specBox->addItem(tr("Protón"),QString("Proton"));
  ChangeSpecies( "Electron" );
  connect(specBox,QOverload<int>::of(&QComboBox::activated),this,[this](int i){ ChangeSpecies(specBox->itemData(i).toString()); });
  spina = 0;
  spinBox = new QComboBox; spinBox->setObjectName("PropSpin");
  spinBox->addItem(tr("Alfa"),QString("Alpha"));
  spinBox->addItem(tr("Beta"),QString("Beta"));
  ChangeSpin( "Alpha" );
  connect(spinBox,QOverload<int>::of(&QComboBox::activated),this,[this](int i){ ChangeSpin(spinBox->itemData(i).toString()); });
  ida = 0;
  QSpinBox *onS = new QSpinBox( this ); onS->setObjectName("PropOrbital"); orbBox=onS;
  onS->setRange( 1 , 1000 );
  onS->setSingleStep( 1 );
  onS->setValue( ida + 1 );
  connect( onS , SIGNAL(valueChanged( int )) ,
           this , SLOT( ChangeOrbitalNumber( int ) ) );
  QGridLayout *mainLayout = new QGridLayout;

  frame = new QWidget( 0 );
  tabWidget->addTab(frame,tr("Orbital energy (Green)"));
  QWidget *mp2Page=new QWidget(this);QFormLayout *mp2Layout=new QFormLayout(mp2Page);
  mp2Layout->addRow(Equation::Header(tr("MP2 post-SCF"),tr("Corrección de correlación de segundo orden de Møller–Plesset sobre una referencia Hartree–Fock convergida. Se ejecuta después del SCF y nunca forma parte de sus ciclos."),mp2Page));
  mp2Status=new QLabel(tr("MP2 desactivado."),this);
  mp2Status->setWordWrap(true);mp2Layout->addRow(mp2Status);
  mp2Layout->addRow(Equation::Block("mp2",mp2Page));
  mp2Button=new QToolButton(this);mp2Button->setCheckable(true);mp2Button->setText(tr("MP2 NO"));
  connect(mp2Button,SIGNAL(toggled(bool)),this,SLOT(MP2Toggled(bool)));
  mp2CoreBox=new QComboBox(this);mp2CoreBox->addItems({tr("TODOS LOS ELECTRONES"),tr("NÚCLEO CONGELADO")});
  connect(mp2CoreBox,SIGNAL(activated(const QString&)),this,SLOT(ChangeMP2Core(const QString&)));
  mp2RunButton=new QPushButton(tr("Calcular"),this); mp2RunButton->setObjectName("MP2Run");
  mp2RunButton->setToolTip(tr("Pide un nombre, guarda la referencia Hartree–Fock y calcula MP2. Requiere MP2 SÍ y un SCF convergido."));
  connect(mp2RunButton,SIGNAL(clicked()),this,SLOT(RunMP2()));
  mp2CancelButton=new QPushButton(tr("Cancelar"),this);mp2CancelButton->setEnabled(false);
  connect(mp2CancelButton,SIGNAL(clicked()),this,SLOT(CancelMP2()));
  mp2Watcher=new QFutureWatcher<bool>(this);
  connect(mp2Watcher,SIGNAL(finished()),this,SLOT(MP2Finished()));
  mp2Layout->addRow(tr("Extensión"),mp2Button);
  mp2Layout->addRow(tr("Núcleo"),mp2CoreBox);
  mp2Layout->addRow(mp2RunButton);mp2Layout->addRow(mp2CancelButton);
    tabWidget->addTab(GuiPropagator::Create(agv,this,[this](const char* event,const QString& a,const QString& b){ emit propagatorEvent(event,a,b); }),tr("Proton propagator"));


  // tres bloques plegables: enlace, correlacion y estructura espacial
  QVBoxLayout *blocks=new QVBoxLayout(this);
  energies=new GuiSection(tr("Energías de enlace"),true,this);
  correlation=new GuiSection(tr("Correlación (MP2)"),false,this);
  spatial=new GuiSection(tr("Estructura espacial (Angular)"),false,this);
  blocks->addWidget(energies);blocks->addWidget(correlation);blocks->addWidget(spatial);blocks->addStretch(1);
  QTabWidget *mp2Tabs=new QTabWidget(this); mp2Tabs->setObjectName("MP2Tabs");
  mp2Tabs->addTab(mp2Page,"MP2");
  mp2Tabs->addTab(GuiCriteria::Thresholds(agv,"MP2"),tr("Criteria"));
  correlation->col->addWidget(mp2Tabs); FitTabs(mp2Tabs);
  QWidget *selectors=new QWidget(this);selectors->setLayout(mainLayout);
  QWidget *narrow=new QWidget(this); (new QVBoxLayout(narrow))->addWidget(tabWidget);
  narrow->layout()->setContentsMargins(0,0,0,0); GuiReflow::Rewrap(narrow);   // no ensancha el input builder
  energies->col->addWidget(narrow);

  orbMark=new QLabel(this); orbMark->setObjectName("PropOrbitalMark");
  const auto caption=[this,mainLayout](const QString& text,const QString& help,int row,int col){
    QLabel *l=new QLabel(text,this); l->setObjectName("MetricCaption"); l->setToolTip(help); mainLayout->addWidget(l,row,col); };
  caption(tr("Método"),tr("Cuánta correlación entra en la corrección del orbital. Koopmans: ninguna."),7,0);
  mainLayout->addWidget(theoryBox,8,0,1,3);
  caption(tr("Partícula"),tr("De quién es el orbital; la autoenergía suma todas las especies del sistema."),9,0);
  caption(tr("Espín"),tr("Orbitales alfa o beta; en una especie restringida son los mismos."),9,1);
  caption(tr("Orbital n.º"),tr("Contado desde el de menor energía, empieza en 1. Virtual: se informa la afinidad. Sigue al HOMO hasta que elija otro."),9,2);
  mainLayout->addWidget(specBox,10,0);
  mainLayout->addWidget(spinBox,10,1);
  QHBoxLayout *orbRow=new QHBoxLayout; orbRow->addWidget(onS); orbRow->addWidget(orbMark);
  mainLayout->addLayout(orbRow,10,2);
  mainLayout->addWidget(evalButton,11,0,Qt::AlignLeft);

  GuiReflow::Rewrap(selectors);   // gate 1366×768: the rows wrap in a narrow Input Builder

  SCFListBox = new QListWidget; SCFListBox->setObjectName("PropResult");
  layout = new QVBoxLayout;
  layout->addWidget(Equation::Header(tr("Energías de enlace · Koopmans y G1PP"),tr("Koopmans: la energía de enlace es el negativo de la energía del orbital SCF, con orbitales congelados. G1PP: polo del propagador diagonal con autoenergía de segundo orden o superior."),frame));
  equationLabel=new QLabel(frame);equationLabel->setObjectName("PropEquation");equationLabel->setVisible(false);
  eqHost=new QWidget(frame);new QVBoxLayout(eqHost);eqHost->layout()->setContentsMargins(0,0,0,0);layout->addWidget(eqHost);
  UpdateEquation();
  SCFListBox->setWordWrap(true); SCFListBox->setTextElideMode(Qt::ElideNone); SCFListBox->setResizeMode(QListView::Adjust); SCFListBox->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff); SCFListBox->setMaximumHeight(9*SCFListBox->fontMetrics().height()+12);
  layout->addWidget( selectors );
  greenSelectors=selectors;
  greenStop=new QPushButton(tr("Detener"),frame);greenStop->setObjectName("PropStop");greenStop->setVisible(false);
  connect(greenStop,&QPushButton::clicked,this,&WinProp::StopEvaluate);
  layout->addWidget( greenStop,0,Qt::AlignLeft );
  layout->addWidget( SCFListBox );
  greenClock=new QTimer(this);
  connect(greenClock,&QTimer::timeout,this,[this]{
    if(greenCancel) return;
    SCFListBox->clear();
    SCFListBox->addItem(tr("Calculando %1: ciclo %2 · %3 s").arg(theory).arg(greenCycle.load()).arg(greenSince.elapsed()/1000)); });
  greenWatcher=new QFutureWatcher<bool>(this);
  connect(greenWatcher,&QFutureWatcher<bool>::finished,this,[this]{
    greenClock->stop();LockEvaluate(false);SCFListBox->clear();
    if(greenCancel) SCFListBox->addItem(tr("■ Detenido: no se reporta energía de enlace."));
    else if(!greenWatcher->future().result())
    {
      SCFListBox->addItem(tr("✕ El propagador diagonal no convergió."));
      QMessageBox::warning(this,tr("Funciones de Green"),
        tr("El propagador diagonal no convergió o tiene un polo singular; no se reporta energía de enlace."));
    }
    else { ShowBinding(greenValue); KeepBinding(); }
  });
  connect(this,&WinProp::checkpointLoaded,this,[this]{
    SCFListBox->clear();
    const auto kept=qm->results.settings.find("green_result");
    if(kept!=qm->results.settings.end()) SCFListBox->addItems(QString::fromStdString(kept->second).split('\n'));
  });
  connect(qApp,&QCoreApplication::aboutToQuit,this,[this]{ greenCancel=true; greenWatcher->waitForFinished(); });
  layout->addStretch(1);
  FitTabs(tabWidget);
  frame->setLayout( layout );
  MP2Toggled(qm && qm->mppt && qm->mppt->Enabled());
}

void WinProp::AddAngular(WinAngular *angular)
{
  QTabWidget *tabs=new QTabWidget(this); tabs->setObjectName("AngularTabs");
  tabs->addTab(angular,"Angular");
  tabs->addTab(GuiCriteria::Thresholds(agv,"ANGULAR"),tr("Criteria"));
  spatial->col->addWidget(tabs); FitTabs(tabs);
  // mientras Angular escribe, los otros bloques no se tocan
  connect(angular,&WinAngular::progressChanged,this,[this](const AngularSnapshot& a){
    energies->setEnabled(a.done);correlation->setEnabled(a.done); });
}

void WinProp::showEvent(QShowEvent *event)
{
  QWidget::showEvent(event);
  SyncMP2FromModel();
  DefaultOrbitals();
  SyncSelectors();
}

// homo de cada seleccion mientras el usuario no haya elegido orbital
void WinProp::DefaultOrbitals()
{
  if (!orbBox || picked || !qm || !qm->sys) return;
  const int sp=qm->sys->FindSpeciesIndex(typea);
  const int n=sp<0?0:int(qm->sys->species[sp]->npart[spina]);
  if (n<1) return;
  QSignalBlocker block(orbBox);
  orbBox->setValue(n);
  ida=n-1;
}

void WinProp::SyncMP2FromModel()
{
  if(!qm || !qm->mppt || !qm->scf) return;
  const bool enabled=qm->mppt->Enabled();
  QSignalBlocker buttonBlock(mp2Button);
  mp2Button->setChecked(enabled);
  mp2Button->setText(enabled?tr("MP2 SÍ"):tr("MP2 NO"));
  mp2CoreBox->setEnabled(enabled);mp2RunButton->setEnabled(enabled && !mp2Watcher->isRunning());
  mp2CoreBox->setCurrentIndex(qm->mppt->configuration.frozen_core?1:0);
}

void WinProp::MP2Toggled(bool enabled)
{
  if (!qm || !qm->mppt || !qm->scf) return;
  qm->mppt->SetEnabled(enabled);mp2Button->setChecked(enabled);
  mp2Button->setText(enabled?tr("MP2 SÍ"):tr("MP2 NO"));
  mp2CoreBox->setEnabled(enabled);mp2RunButton->setEnabled(enabled && !mp2Watcher->isRunning());
  mp2Status->setText(enabled?tr("MP2 activado: falta calcular."):tr("MP2 desactivado."));
  // la referencia se elige en Theory: solo AUTO pasa a U, y vuelve al apagar
  const char* ref=qm->scf->ReferenceModeName();
  if (enabled)
  {
    if (!strcasecmp(ref,"AUTO")) mp2SetU=qm->scf->SetReferenceMode("U");
    ChangeMP2Core(mp2CoreBox->currentText());
  }
  else if (mp2SetU && !qm->scf->Converged())
  {
    if (!strcasecmp(ref,"U")) qm->scf->SetReferenceMode("AUTO");
    mp2SetU=false;
  }
}
void WinProp::ChangeMP2Core(const QString&)
{
  if (qm && qm->mppt) qm->mppt->SetFrozenCore(mp2CoreBox->currentIndex()==1);   // por indice, no por texto
}
void WinProp::RunMP2()
{
  if (mp2Watcher->isRunning()) return;
  if (!qm || !qm->mppt || !qm->scf || !mp2Button->isChecked() || !qm->scf->Converged())
  { QMessageBox::warning(this,tr("MP2"),tr("Activa MP2 y converge antes una referencia Hartree–Fock."));return; }
  QString base=QFileDialog::getSaveFileName(this,tr("Save MP2 results"),"mp2_result",tr("Result base name (*)"));
  if (base.isEmpty()) return;
  if (!qm->scf->SaveResults(base.toLocal8Bit().constData()))
  { QMessageBox::warning(this,tr("MP2"),tr("No se pudo guardar la referencia HF; MP2 no inició."));return; }
  mp2OutputBase=base;
  mp2RunButton->setEnabled(false);mp2CancelButton->setEnabled(true);
  mp2Button->setEnabled(false);
  if (agv && agv->wingeo) agv->wingeo->setEnabled(false);
  if (agv && agv->winqm) agv->winqm->SetTaskMode(this,true);
  mp2Status->setText(tr("MP2 en ejecución."));
  emit mp2Progress(MP2Snapshot());
  MPPT *engine=qm->mppt;const QByteArray path=base.toLocal8Bit();
  mp2Watcher->setFuture(QtConcurrent::run([engine,path](){return engine->Run(path.constData());}));
}

void WinProp::CancelMP2()
{
  if (!mp2Watcher->isRunning() || !qm || !qm->mppt) return;
  qm->mppt->RequestCancel();
  mp2CancelButton->setEnabled(false);
  mp2Status->setText(tr("Cancelando: termina el bloque actual y se guardan los resultados parciales."));
}

void WinProp::MP2Finished()
{
  const bool calculated=mp2Watcher->future().result();
  const bool cancelled=qm && qm->mppt && qm->mppt->CancellationRequested();
  const bool saved=qm && qm->scf && qm->scf->SaveResults(mp2OutputBase.toLocal8Bit().constData());
  mp2RunButton->setEnabled(mp2Button->isChecked());mp2CancelButton->setEnabled(false);mp2Button->setEnabled(true);
  if (agv && agv->wingeo) agv->wingeo->setEnabled(true);
  if (agv && agv->winqm) agv->winqm->SetTaskMode(this,false);
  if (cancelled)
    mp2Status->setText(saved?tr("MP2 cancelado; se guardaron la referencia HF y los resultados parciales."):
                             tr("MP2 cancelado, pero falló el guardado parcial."));
  else
    mp2Status->setText(calculated&&saved?tr("MP2 terminado con referencia %1; resultados guardados.").arg(QString::fromStdString(qm->mppt->LastDiagnostics().reference_used)):
      tr("MP2 no terminó o falló una salida; la referencia HF sigue guardada."));
  if (qm && qm->mppt)
  {
    const MP2Diagnostics d=qm->mppt->LastDiagnostics();const MP2Configuration& c=qm->mppt->configuration;
    MP2Snapshot s;
    s.done=true;s.completed=d.completed&&calculated;s.certified=d.certified;s.cancelled=cancelled;s.audit_pass=d.audit_pass;
    s.energy=d.energy;s.correlation=d.correlation;
    s.min_denominator=d.min_denominator;s.tol_denominator=c.denominator_warning;
    s.max_amplitude=d.max_amplitude;s.tol_amplitude=c.amplitude_warning;s.tol_nonperturbative=c.amplitude_nonperturbative;
    s.below_warning=d.below_warning;s.zero=d.zero;
    s.spin_contamination=d.spin_contamination;s.tol_spin=c.spin_tolerance;
    s.sector_sum_error=d.sector_sum_error;s.tol_sector_sum=c.sector_sum_tolerance;
    s.status=QString::fromStdString(d.status);s.stability=QString::fromStdString(d.stability);
    emit mp2Progress(s);
  }
  if ((!calculated || !saved) && !cancelled) QMessageBox::warning(this,tr("MP2"),mp2Status->text());
}
void WinProp::Evaluate()
{
  if(greenWatcher->isRunning() || (agv->winqm && agv->winqm->TaskRunning())) return;
  DefaultOrbitals();
  const int speciesA=qm->sys->FindSpeciesIndex(typea);
  QString why;
  if(!qm->setup || !qm->scf->Converged()) why=tr("Se requiere una referencia SCF convergida.");
  else if(speciesA<0) why=tr("El sistema no tiene la partícula elegida.");
  else if(spina<0 || spina>1 || ida<0 || ida>=qm->sys->species[speciesA]->nmo[spina])
    why=tr("El orbital %1 no existe: hay %2.").arg(ida+1).arg(qm->sys->species[speciesA]->nmo[spina<0||spina>1?0:spina]);
  if(!why.isEmpty()) { QMessageBox::warning(this,tr("Funciones de Green"),why);return; }
  SCFListBox->clear();
  qm->results.settings.erase("green_result");
  char str[MAXSTR];
  double value = 0.0;

  if ( strncmp(property,"Particle binding",16) == 0 )
  {
    if ( strncmp(theory,"SCF",3) == 0 )
    {
      value = -qm->sys->species[speciesA]->moe[spina][ida];
    }
    else if ((strncmp(theory,"G1PP",4) == 0 )|| 
             (strncmp(theory,"G2PP",4) == 0 )) // Propagator
    {
      if(qm->adft || strcasecmp(qm->scf->method,"Hartree-Fock")!=0)
      {
        QMessageBox::warning(this,tr("Funciones de Green"),tr("G1PP requiere una referencia Hartree–Fock."));
        return;
      }
      if(qm->scf->Fractional())
      {
        QMessageBox::warning(this,tr("Funciones de Green"),
          tr("El propagador diagonal necesita ocupaciones enteras; SMEAR dejó fraccionarias."));
        return;
      }
      const std::string method=theory;
      const int sa=speciesA,sp=spina,orb=ida;
      System *sys=qm->sys;
      greenKoopmans=-sys->species[sa]->moe[sp][orb];
      SyncSelectors();
      greenTag=QString("%1 %2 · %3").arg(orbMark->text(),sp?"β":"α",method.c_str());
      greenCancel=false;greenCycle=0;greenSince.start();greenClock->start(500);
      LockEvaluate(true);
      SCFListBox->addItem(tr("Calculando %1…").arg(theory));
      greenWatcher->setFuture(QtConcurrent::run([this,sys,method,sa,sp,orb]()->bool
      {
        GAPP gapp(sys);
        gapp.progress=[this](int it){ greenCycle=it; return !greenCancel.load(); };
        double corre=0.0;
        const bool ok=gapp.Diagonal(method.c_str(),sa,sa,sp,sp,orb,orb,&corre);
        greenValue=-corre;   // signo de energia de enlace
        greenCycles=gapp.last_cycles;greenDw=gapp.last_dw;greenResidual=gapp.last_residual;greenZ=gapp.last_z;
        return ok;
      }));
      return;
    }
    ShowBinding(value); KeepBinding();
    return;
  }
}

void WinProp::ShowBinding(double hartree)
{
  SyncSelectors();
  const bool gp=strncmp(theory,"G1PP",4)==0;
  const int sp=qm->sys->FindSpeciesIndex(typea);
  const bool empty=sp>=0 && ida>=int(qm->sys->species[sp]->npart[spina]);   // virtual: afinidad
  const QString tag=specBox->itemText(typea==ELECTRON?0:typea==POSITRON?1:2)+" · "+(gp ? greenTag : QString("%1 %2 · Koopmans").arg(orbMark->text(),spina?"β":"α"));
  SCFListBox->addItem(QString("%1: %2 = %3 eV").arg(tag,empty?tr("afinidad"):tr("energía de enlace"))
                      .arg(HartreeToeV(empty?-hartree:hartree),0,'f',3));
  if(!gp) return;
  const double k=empty?-greenKoopmans:greenKoopmans,v=empty?-hartree:hartree;
  SCFListBox->addItem(tr("Koopmans %1 eV · corrección %2 eV").arg(HartreeToeV(k),0,'f',3).arg(HartreeToeV(v-k),0,'f',3));
  SCFListBox->addItem(tr("Convergió en %1 de 30 ciclos, %2 s").arg(greenCycles).arg(greenSince.elapsed()/1000.0,0,'f',1));
  const bool res=HartreeToeV(greenResidual)<=0.001;
  SCFListBox->addItem(tr("|Δω| = %1 eV (< 0.001) · residuo %2 eV (≤ 0.001) %3 · Z = %4")
    .arg(HartreeToeV(greenDw),0,'e',1).arg(HartreeToeV(greenResidual),0,'e',1).arg(res?"✓":"✕").arg(greenZ,0,'f',3));
  SCFListBox->insertItem(1,tr("Estado: resultado G1PP diagonal; sin polos IP/EA completos ni certificación espectral."));
}

// el ultimo resultado viaja en el .agvchk
void WinProp::KeepBinding()
{
  QStringList lines;
  for(int i=0;i<SCFListBox->count();i++) lines<<SCFListBox->item(i)->text();
  qm->results.settings["green_result"]=lines.join('\n').toStdString();
}

void WinProp::StopEvaluate()
{
  if(!greenWatcher->isRunning()) return;
  greenCancel=true;greenStop->setEnabled(false);
  SCFListBox->clear();SCFListBox->addItem(tr("Deteniendo al terminar el ciclo en curso…"));
}

void WinProp::LockEvaluate(bool on)
{
  greenSelectors->setEnabled(!on);
  greenStop->setVisible(on);greenStop->setEnabled(on);
  correlation->setEnabled(!on);spatial->setEnabled(!on);
  tabWidget->tabBar()->setEnabled(!on);
  if(agv->wingeo) agv->wingeo->setEnabled(!on);
  if(agv->winplot) agv->winplot->setEnabled(!on);
  if(agv->winqm) agv->winqm->SetTaskMode(this,on);
}

void WinProp::ChangeProperty( const QString &newp )
{
  strcpy(property,(newp.toLatin1()).data());
}

void WinProp::ChangeTheory( const QString &newt )
{
  strcpy(theory,(newt.toLatin1()).data());
  UpdateEquation();
  if(SCFListBox) SCFListBox->clear();
}

void WinProp::UpdateEquation()
{
  if(!eqHost) return;
  QString key="koopmans";
  if(!strcmp(theory,"G1PP-2")) key="g1pp2";
  else if(!strcmp(theory,"G1PP-P3")) key=qm && qm->setup && !qm->sys->OnlyElectrons() ? "g1pp3p_multi" : "g1pp3p";
  else if(!strcmp(theory,"G1PP-3")) key="g1pp3";
  else if(!strcmp(theory,"G1PP-P4")) key="g1pp4";
  if(eqHost->property("key").toString()==key) return;
  eqHost->setProperty("key",key);
  QLayoutItem *old;while((old=eqHost->layout()->takeAt(0))){ if(old->widget()) old->widget()->deleteLater(); delete old; }
  QWidget *block=Equation::Block(key,eqHost);
  block->setToolTip(tr("p: el orbital elegido. v: integrales de primer orden; u: su corrección de segundo orden; "
                       "V: interacción entre configuraciones de dos huecos y una partícula (2hp) y dos partículas y un hueco (2ph); "
                       "D(ω): inverso de los denominadores de energía. Se resuelve por Newton–Raphson."));
  eqHost->layout()->addWidget(block);
}

// especies que el sistema tiene y que es el orbital elegido
void WinProp::SyncSelectors()
{
  if(!orbMark || !qm || !qm->sys) return;
  QStandardItemModel *model=qobject_cast<QStandardItemModel*>(specBox->model());
  const int types[3]={ELECTRON,POSITRON,PROTON};
  for(int i=0;model && i<3;i++) model->item(i)->setEnabled(qm->sys->species.empty() || qm->sys->FindSpeciesIndex(types[i])>=0);
  const int sp=qm->sys->FindSpeciesIndex(typea);
  const int n=sp<0?0:int(qm->sys->species[sp]->npart[spina]);
  const int rel=ida+1-n;
  orbMark->setText(n<1 ? QString() : rel==0 ? QString("HOMO") : rel<0 ? QString("HOMO−%1").arg(-rel)
                        : rel==1 ? QString("LUMO") : QString("LUMO+%1").arg(rel-1));
  UpdateEquation();
}

void WinProp::ChangeSpecies( const QString &str )
{ SetSpecies(str,&typea); DefaultOrbitals(); SyncSelectors(); if(SCFListBox) SCFListBox->clear(); }
void WinProp::SetSpecies( const QString &str, int* specid )
{
  char name[MAXSTR];

  strcpy(name, (str.toLatin1()).data() );
  if ( strncasecmp(name,"Electron",8) == 0 ) *specid = ELECTRON;
  else if ( strncasecmp(name,"Positron",8) == 0 ) *specid = POSITRON;
  else if ( strncasecmp(name,"Proton",8) == 0 ) *specid = PROTON;
  else if ( strncasecmp(name,"Hydrogen",6) == 0 ) *specid = HYDROGEN;
}

void WinProp::ChangeSpin( const QString &str )
{ SetSpin(str,&spina); DefaultOrbitals(); SyncSelectors(); if(SCFListBox) SCFListBox->clear(); }
void WinProp::SetSpin( const QString &str, int* spinid )
{
  char name[MAXSTR];

  strcpy(name, (str.toLatin1()).data() );
  if ( strncasecmp(name,"Alpha",5) == 0 ) *spinid = ALPHA;
  else if ( strncasecmp(name,"Beta",4) == 0 ) *spinid = BETA;
}

void WinProp::ChangeOrbitalNumber( int n )
{ picked=true; SetOrbitalNumber(n-1,&ida); SyncSelectors(); if(SCFListBox) SCFListBox->clear(); }
void WinProp::SetOrbitalNumber( int n, int* orbid )
{
  *orbid = n;
}
#endif
