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
#include <WinGeo.h>
#include <GuiReflow.h>
#include <WinQM.h>
#include <Atom.h>
#include <Element.h>
#include <Set.h>

using namespace std;

namespace
{
}

WinProp::WinProp( Agave *ix , QM *iqm)
      : QWidget( 0 )
{
  agv = ix;
  qm = iqm;

  setWindowTitle( "Properties" );
  tabWidget = new QTabWidget;

  propBox = new QComboBox;
  propBox->addItem(QString("Particle binding energies"));
  strcpy(property,(propBox->currentText().toLatin1()).data());
  connect(propBox, SIGNAL(activated(const QString &)),
          this, SLOT(ChangeProperty(const QString &)));

  theoryBox = new QComboBox;
  theoryBox->addItem(QString("G1PP-1"));
  theoryBox->addItem(QString("G1PP-2"));
  theoryBox->addItem(QString("G1PP-P3"));
  theoryBox->addItem(QString("G1PP-3"));
  theoryBox->addItem(QString("G1PP-P4"));
  theoryBox->addItem(QString("SCF"));
  strcpy(theory,(theoryBox->currentText().toLatin1()).data());
  connect(theoryBox, SIGNAL(activated(const QString &)),
          this, SLOT(ChangeTheory(const QString &)));

  QToolButton *evalButton =  new QToolButton( this );
  evalButton->setText( "Evaluate" ); evalButton->setObjectName("PropEvaluate");
  connect(evalButton,SIGNAL(clicked()), this,SLOT(Evaluate())); 

  typea = 0;
  QComboBox *specBox = new QComboBox;
  specBox->addItem(QString("Electron"));
  specBox->addItem(QString("Positron"));
  specBox->addItem(QString("Proton"));
  ChangeSpecies( specBox->currentText() );
  connect(specBox, SIGNAL(activated(const QString &)),
          this, SLOT(ChangeSpecies(const QString &)));
  typeb = 0;
  QComboBox *specBoxb = new QComboBox;
  specBoxb->addItem(QString("Electron"));
  specBoxb->addItem(QString("Positron"));
  specBoxb->addItem(QString("Proton"));
  ChangeSpeciesB( specBox->currentText() );
  connect(specBoxb, SIGNAL(activated(const QString &)),
          this, SLOT(ChangeSpeciesB(const QString &)));

  spina = 0;
  QComboBox *spinBox = new QComboBox;
  spinBox->addItem(QString("Alpha"));
  spinBox->addItem(QString("Beta"));
  ChangeSpin( spinBox->currentText() );
  connect(spinBox, SIGNAL(activated(const QString &)),
          this, SLOT(ChangeSpin(const QString &)));
  spinb = 0;
  QComboBox *spinBoxb = new QComboBox;
  spinBoxb->addItem(QString("Alpha"));
  spinBoxb->addItem(QString("Beta"));
  ChangeSpinB( spinBoxb->currentText() );
  connect(spinBoxb, SIGNAL(activated(const QString &)),
          this, SLOT(ChangeSpinB(const QString &)));

  ida = 0;
  QSpinBox *onS = new QSpinBox( this ); onS->setObjectName("PropOrbital"); orbBox[0]=onS;
  onS->setRange( 1 , 1000 );
  onS->setSingleStep( 1 );
  onS->setValue( ida + 1 );
  connect( onS , SIGNAL(valueChanged( int )) ,
           this , SLOT( ChangeOrbitalNumber( int ) ) );
  idb = 0;
  QSpinBox *onSb = new QSpinBox( this ); orbBox[1]=onSb;
  onSb->setRange( 1 , 1000 );
  onSb->setSingleStep( 1 );
  onSb->setValue( idb + 1 );
  connect( onSb , SIGNAL(valueChanged( int )) ,
           this , SLOT( ChangeOrbitalNumberB( int ) ) );

  QGridLayout *mainLayout = new QGridLayout;

  frame = new QWidget( 0 );
  tabWidget->addTab(frame,tr("Funciones de Green"));
  QWidget *mp2Page=new QWidget(this);QFormLayout *mp2Layout=new QFormLayout(mp2Page);
  mp2Layout->addRow(Equation::Header(tr("MP2 post-SCF"),tr("Corrección de correlación de segundo orden de Møller–Plesset sobre una referencia Hartree–Fock convergida. Se ejecuta después del SCF y nunca forma parte de sus ciclos."),mp2Page));
  mp2Status=new QLabel(tr("MP2 desactivado."),this);
  mp2Status->setWordWrap(true);mp2Layout->addRow(mp2Status);
  mp2Layout->addRow(Equation::Block("mp2",mp2Page));
  mp2Button=new QToolButton(this);mp2Button->setCheckable(true);mp2Button->setText(tr("MP2 NO"));
  connect(mp2Button,SIGNAL(toggled(bool)),this,SLOT(MP2Toggled(bool)));
  mp2CoreBox=new QComboBox(this);mp2CoreBox->addItems({tr("TODOS LOS ELECTRONES"),tr("NÚCLEO CONGELADO")});
  connect(mp2CoreBox,SIGNAL(activated(const QString&)),this,SLOT(ChangeMP2Core(const QString&)));
  mp2RunButton=new QPushButton(tr("Ejecutar MP2 y guardar resultados"),this);
  connect(mp2RunButton,SIGNAL(clicked()),this,SLOT(RunMP2()));
  mp2CancelButton=new QPushButton(tr("Cancelar"),this);mp2CancelButton->setEnabled(false);
  connect(mp2CancelButton,SIGNAL(clicked()),this,SLOT(CancelMP2()));
  mp2Watcher=new QFutureWatcher<bool>(this);
  connect(mp2Watcher,SIGNAL(finished()),this,SLOT(MP2Finished()));
  mp2Layout->addRow(tr("Extensión"),mp2Button);
  mp2Layout->addRow(tr("Núcleo"),mp2CoreBox);
  mp2Layout->addRow(mp2RunButton);mp2Layout->addRow(mp2CancelButton);
    tabWidget->addTab(GuiPropagator::Create(agv,this,[this](const char* event,const QString& a,const QString& b){ emit propagatorEvent(event,a,b); }),tr("G1PP"));


  // tres bloques plegables: enlace, correlacion y estructura espacial
  QVBoxLayout *blocks=new QVBoxLayout(this);
  energies=new GuiSection(tr("Energías de enlace"),true,this);
  correlation=new GuiSection(tr("Correlación (MP2)"),false,this);
  spatial=new GuiSection(tr("Estructura espacial (Angular)"),false,this);
  blocks->addWidget(energies);blocks->addWidget(correlation);blocks->addWidget(spatial);blocks->addStretch(1);
  correlation->col->addWidget(mp2Page);
  QWidget *selectors=new QWidget(this);selectors->setLayout(mainLayout);
  energies->col->addWidget(selectors);

  mainLayout->addWidget( tabWidget       , 1 , 0 , 6, 4 );
  mainLayout->addWidget( propBox         , 7 , 0 , 1, 1 );
  mainLayout->addWidget( theoryBox       , 7 , 1 , 1, 1 );
  mainLayout->addWidget( evalButton      , 7 , 2 , 1, 1 );
  mainLayout->addWidget( specBox         , 8 , 0 , 1, 1 );
  mainLayout->addWidget( spinBox         , 8 , 1 , 1, 1 );
  mainLayout->addWidget( onS             , 8 , 2 , 1, 1 );
  mainLayout->addWidget( specBoxb        , 9 , 0 , 1, 1 );
  mainLayout->addWidget( spinBoxb        , 9 , 1 , 1, 1 );
  mainLayout->addWidget( onSb            , 9 , 2 , 1, 1 );

  GuiReflow::Rewrap(selectors);   // gate 1366×768: the rows wrap in a narrow Input Builder

  SCFListBox = new QListWidget; SCFListBox->setObjectName("PropResult");
  layout = new QVBoxLayout;
  layout->addWidget(Equation::Header(tr("Energías de enlace · Koopmans y G1PP"),tr("Koopmans: la energía de enlace es el negativo de la energía del orbital SCF, con orbitales congelados. G1PP: polo del propagador diagonal con autoenergía de segundo orden o superior."),frame));
  equationLabel=new QLabel(frame);equationLabel->setObjectName("PropEquation");equationLabel->setVisible(false);
  eqHost=new QWidget(frame);new QVBoxLayout(eqHost);eqHost->layout()->setContentsMargins(0,0,0,0);layout->addWidget(eqHost);
  UpdateEquation();
  layout->addWidget( SCFListBox );
  frame->setLayout( layout );
  MP2Toggled(qm && qm->mppt && qm->mppt->Enabled());
}

void WinProp::AddAngular(WinAngular *angular)
{
  spatial->col->addWidget(angular);
  // mientras Angular escribe, los otros bloques no se tocan
  connect(angular,&WinAngular::progressChanged,this,[this](const AngularSnapshot& a){
    energies->setEnabled(a.done);correlation->setEnabled(a.done); });
}

void WinProp::showEvent(QShowEvent *event)
{
  QWidget::showEvent(event);
  SyncMP2FromModel();
  DefaultOrbitals();
}

// homo de cada seleccion mientras el usuario no haya elegido orbital
void WinProp::DefaultOrbitals()
{
  for (int i=0;i<2;i++)
  {
    if (!orbBox[i] || picked[i] || !qm || !qm->sys) continue;
    const int s=qm->sys->FindSpeciesIndex(i?typeb:typea);
    const int n=s<0?0:int(qm->sys->species[s]->npart[i?spinb:spina]);
    if (n<1) continue;
    QSignalBlocker block(orbBox[i]);
    orbBox[i]->setValue(n);
    (i?idb:ida)=n-1;
  }
}

void WinProp::SyncMP2FromModel()
{
  if(!qm || !qm->mppt || !qm->scf) return;
  const bool enabled=qm->mppt->Enabled();
  QSignalBlocker buttonBlock(mp2Button);
  mp2Button->setChecked(enabled);
  mp2Button->setText(enabled?tr("MP2 SÍ"):tr("MP2 NO"));
  mp2CoreBox->setEnabled(enabled);
  mp2CoreBox->setCurrentIndex(qm->mppt->configuration.frozen_core?1:0);
}

void WinProp::MP2Toggled(bool enabled)
{
  if (!qm || !qm->mppt || !qm->scf) return;
  qm->mppt->SetEnabled(enabled);mp2Button->setChecked(enabled);
  mp2Button->setText(enabled?tr("MP2 SÍ"):tr("MP2 NO"));
  mp2CoreBox->setEnabled(enabled);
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
  mp2RunButton->setEnabled(true);mp2CancelButton->setEnabled(false);mp2Button->setEnabled(true);
  if (agv && agv->wingeo) agv->wingeo->setEnabled(true);
  if (agv && agv->winqm) agv->winqm->SetTaskMode(this,false);
  if (cancelled)
    mp2Status->setText(saved?tr("MP2 cancelado; se guardaron la referencia HF y los resultados parciales."):
                             tr("MP2 cancelado, pero falló el guardado parcial."));
  else
    mp2Status->setText(calculated&&saved?tr("MP2 terminado; resultados guardados."):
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
  DefaultOrbitals();
  const int speciesA=qm->sys->FindSpeciesIndex(typea);
  const int speciesB=qm->sys->FindSpeciesIndex(typeb);
  if(!qm->setup || !qm->scf->Converged() || speciesA<0 || speciesB<0 ||
     spina<0 || spina>1 || spinb<0 || spinb>1 || ida<0 || idb<0 ||
     ida>=qm->sys->species[speciesA]->nmo[spina] || idb>=qm->sys->species[speciesB]->nmo[spinb]) {
    QMessageBox::warning(this,tr("Funciones de Green"),tr("Se requiere una referencia convergida y especies/orbitales disponibles."));return;
  }
  SCFListBox->clear();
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
      if(qm->scf->Fractional())
      {
        QMessageBox::warning(this,tr("Funciones de Green"),
          tr("El propagador diagonal necesita ocupaciones enteras; SMEAR dejó fraccionarias."));
        return;
      }
      GAPP gapp(qm->sys);
      double corre=0.0;
      if(!gapp.Diagonal(theory,speciesA,speciesB,spina,spinb,ida,idb,&corre))
      {
        QMessageBox::warning(this,tr("Funciones de Green"),
          tr("El propagador diagonal no convergió o tiene un polo singular; no se reporta energía de enlace."));
        return;
      }
      value = -corre; // Sign corrected
    }
    value = HartreeToeV(value);
    snprintf(str,sizeof(str),"%.80s(%.80s) = %.3f eV\n",property,theory,value);
  }
  SCFListBox->insertItem( 0, QString(str) );
  if(strncmp(theory,"G1PP",4)==0)
    SCFListBox->insertItem(1,tr("Estado: resultado G1PP diagonal; sin polos IP/EA completos ni certificación espectral."));

}

void WinProp::ChangeProperty( const QString &newp )
{
  strcpy(property,(newp.toLatin1()).data());
}

void WinProp::ChangeTheory( const QString &newt )
{
  strcpy(theory,(newt.toLatin1()).data());
  UpdateEquation();
}

void WinProp::UpdateEquation()
{
  if(!eqHost) return;
  QLayoutItem *old;while((old=eqHost->layout()->takeAt(0))){ if(old->widget()) old->widget()->deleteLater(); delete old; }
  if(strncmp(theory,"SCF",3)==0) eqHost->layout()->addWidget(Equation::Block("koopmans",eqHost));
  else if(strncmp(theory,"G1PP",4)==0) eqHost->layout()->addWidget(Equation::Block("propagador",eqHost));
}

void WinProp::ChangeSpecies( const QString &str )
{ SetSpecies(str,&typea); DefaultOrbitals(); }
void WinProp::ChangeSpeciesB( const QString &str )
{ SetSpecies(str,&typeb); DefaultOrbitals(); }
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
{ SetSpin(str,&spina); DefaultOrbitals(); }
void WinProp::ChangeSpinB( const QString &str )
{ SetSpin(str,&spinb); DefaultOrbitals(); }
void WinProp::SetSpin( const QString &str, int* spinid )
{
  char name[MAXSTR];

  strcpy(name, (str.toLatin1()).data() );
  if ( strncasecmp(name,"Alpha",5) == 0 ) *spinid = ALPHA;
  else if ( strncasecmp(name,"Beta",4) == 0 ) *spinid = BETA;
}

void WinProp::ChangeOrbitalNumber( int n )
{ picked[0]=true; SetOrbitalNumber(n-1,&ida); }
void WinProp::ChangeOrbitalNumberB( int n )
{ picked[1]=true; SetOrbitalNumber(n-1,&idb); }
void WinProp::SetOrbitalNumber( int n, int* orbid )
{
  *orbid = n;
}
#endif
