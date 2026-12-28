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
#include <fstream>
#include <iomanip>
#include <vector>
#include <string>

/*
#include <Species.h>   
#include <SCF.h>   
#include <Spin.h>   
*/
#include <Global.h>   
#include <Atom.h>
#include <QMessageBox>
#include <QCompleter>
#include <QLineEdit>
#include <QSet>
#include <QFileInfo>
#include <QM.h>   
#include <Basis.h>
#include <Species.h>
#include <Structure.h>   
#include <System.h>   
#include <GuiReflow.h>
#include <WinSpecies.h>   

using namespace std;

namespace
{
// ocupacion fraccionaria del .inp: se muestra sin ceros de relleno
class ParticleSpin : public QDoubleSpinBox
{
  public:
    using QDoubleSpinBox::QDoubleSpinBox;
    QString textFromValue(double v) const override { return QString::number(v,'g',12); }
};

QString PrimaryBasisLibraryPath()
{
  const char *candidates[]={getenv("AGAVE_BASIS"),getenv("AGAVE_BASIS_FILE"),
                            "./BASIS","../BASIS","/usr/local/BASIS"};
  for(size_t i=0;i<sizeof(candidates)/sizeof(candidates[0]);++i)
    if(candidates[i] && QFileInfo(QString::fromLocal8Bit(candidates[i])).isReadable())
      return QString::fromLocal8Bit(candidates[i]);
  return QString();
}

QStringList ReadBasisNames(const QString &path)
{
  QSet<QString> names;
  if(path.isEmpty()) return QStringList();
  ifstream input(path.toLocal8Bit().constData());
  string raw;
  while(getline(input,raw))
  {
    // D2K records begin with a one-character family marker followed by
    // "-ELEMENT".  Basis aliases are the parenthesised tokens on that line.
    if(raw.size()<4 || raw[1]!='-') continue;
    const QString line=QString::fromStdString(raw);
    QRegExp token("\\(([^()]*)\\)");
    int position=0;
    while((position=token.indexIn(line,position))>=0)
    {
      const QString value=token.cap(1).trimmed();
      bool hasLetter=false;
      for(int i=0;i<value.size();++i) if(value.at(i).isLetter()) {hasLetter=true;break;}
      if(hasLetter && !value.contains(' ') && value.size()<80) names.insert(value);
      position+=qMax(1,token.matchedLength());
    }
  }
  QStringList result=names.values();
  result.sort(Qt::CaseInsensitive);
  return result;
}

// las del proyecto primero; el positron se etiqueta X-POSITRON NOMBRE
QStringList ReadPositronNames()
{
  QStringList names;
  for (const QString& path:{QString::fromStdString(AgavePositronBasisPath()),PrimaryBasisLibraryPath()})
  {
    ifstream input(path.toLocal8Bit().constData());
    string raw;
    while (getline(input,raw))
      if (raw.find("-POSITRON ")==1)
      {
        const QString name=QString::fromStdString(raw).section(' ',1,1,QString::SectionSkipEmpty);
        if (!name.isEmpty() && !names.contains(name)) names << name;
      }
  }
  return names;
}

// 2S+1 values reachable with n particles; Ms=S keeps Nα>=Nβ.
QString MultipletName(int m)
{
  static const char *names[]={"",QT_TRANSLATE_NOOP("QObject","singlet"),QT_TRANSLATE_NOOP("QObject","doublet"),QT_TRANSLATE_NOOP("QObject","triplet"),
    QT_TRANSLATE_NOOP("QObject","quartet"),QT_TRANSLATE_NOOP("QObject","quintet"),QT_TRANSLATE_NOOP("QObject","sextet"),QT_TRANSLATE_NOOP("QObject","septet"),QT_TRANSLATE_NOOP("QObject","octet")};
  return m<int(sizeof(names)/sizeof(*names))?QString("%1 %2").arg(m).arg(QObject::tr(names[m])):QString("%1").arg(m);
}
}

WinSpecies::WinSpecies(QM* iqm, int itype)
        : QWidget( 0 )
{
  qm = iqm;
  type = itype;
  hydrogenTable=0;
  hydrogenWavefunctionBox=0;
  hydrogenParticleLabel=0;
  selectAllHydrogensButton=0;
  clearHydrogensButton=0;

  guessBox = new QComboBox;
  guessBox->addItem(QString("Core"));
  if (type==HYDROGEN) guessBox->addItem(QString("Hydrogen"));
  ChangeGuess( guessBox->currentText() );
  connect(guessBox, SIGNAL(activated(const QString &)),
          this, SLOT(ChangeGuess(const QString &)));

  basisBox = new QComboBox;
  basisBox->addItem(QString("NONE"));
  if (type==ELECTRON)
  {
    basisBox->addItem(QString("DZVP"));
    basisBox->addItem(QString("DZV"));
    basisBox->addItem(QString("STO-3G"));
    basisBox->addItem(QString("4-31G"));
    basisBox->addItem(QString("6-311G"));
    basisBox->addItem(QString("CC-PVDZ"));
    basisBox->addItem(QString("CC-PVTZ"));
    basisBox->addItem(QString("CC-PVQZ"));
    basisBox->addItem(QString("CC-PV5Z"));
    basisBox->addItem(QString("AUG-CC-PVTZ"));
  }
  else if (type==HYDROGEN)
  {
    basisBox->clear();
    basisBox->addItem(QString("PB4-D"));
    basisBox->addItem(QString("PB4-F1"));
    basisBox->addItem(QString("PB4-F2"));
    basisBox->addItem(QString("PB5-D"));
    basisBox->addItem(QString("PB5-F"));
    basisBox->addItem(QString("PB5-G"));
  }
  else if (type==PROTON)
  {
    basisBox->addItem(QString("PROTON-DZVP"));
    basisBox->addItem(QString("H+DZSPDN"));
    basisBox->addItem(QString("CC-PVDZ"));
    basisBox->addItem(QString("CC-PVTZ"));
    basisBox->addItem(QString("CC-PVQZ"));
    basisBox->addItem(QString("CC-PV5Z"));
  }
  else if (type==POSITRON)
  {
    for (const QString& name:ReadPositronNames()) basisBox->addItem(name);
  }

  // The primary library is not a closed menu: expose every name found in the
  // active BASIS file and retain free text for locally added records.  The
  // certified PB4/PB5 HYDROGEN library remains deliberately closed.
  if(type!=HYDROGEN)
  {
    availableBasisNames=type==POSITRON ? ReadPositronNames() : ReadBasisNames(PrimaryBasisLibraryPath());
    for(int i=0;i<availableBasisNames.size();++i)
      if(basisBox->findText(availableBasisNames.at(i),Qt::MatchFixedString)<0)
        basisBox->addItem(availableBasisNames.at(i));
    basisBox->setEditable(true);
    basisBox->setInsertPolicy(QComboBox::NoInsert);
    basisBox->lineEdit()->setPlaceholderText(tr("Type to search the BASIS library"));
    QCompleter *completer=new QCompleter(availableBasisNames,basisBox);
    completer->setCaseSensitivity(Qt::CaseInsensitive);
    completer->setFilterMode(Qt::MatchContains);
    completer->setCompletionMode(QCompleter::PopupCompletion);
    basisBox->setCompleter(completer);
    connect(basisBox->lineEdit(),SIGNAL(editingFinished()),this,SLOT(CommitBasisText()));
  }

  QLabel* basislab = new QLabel(type==HYDROGEN ? tr("Nuclear basis:") : tr("Basis:"));
  basislab->setBuddy(basisBox);
  ChangeBasis( basisBox->currentText() );
  connect(basisBox, SIGNAL(activated(const QString &)),
          this, SLOT(ChangeBasis(const QString &)));

  alphaSpin = new ParticleSpin( this );
  alphaSpin->setRange( 0.0 , 100000.0 );
  alphaSpin->setSingleStep( 1.0 );
  alphaSpin->setDecimals( 9 );
  alphaSpin->setValue( 0.0 );
  QLabel* alphalab = new QLabel(tr("No. alpha:"));
  alphalab->setBuddy(alphaSpin);
  ChangeAlpha( alphaSpin->value() );
  connect( alphaSpin , SIGNAL(valueChanged( double )) ,
           this, SLOT( ChangeAlpha( double ) ) );

  betaSpin = new ParticleSpin( this );
  betaSpin->setRange( 0.0 , 100000.0 );
  betaSpin->setSingleStep( 1.0 );
  betaSpin->setDecimals( 9 );
  betaSpin->setValue( 0.0 );
  QLabel* betalab = new QLabel(tr("No. beta:"));
  betalab->setBuddy(betaSpin);
  ChangeBeta( betaSpin->value() );
  connect( betaSpin , SIGNAL(valueChanged( double )) ,
           this, SLOT( ChangeBeta( double ) ) );

  const char *species=type==ELECTRON?"ELECTRON":(type==POSITRON?"POSITRON":(type==HYDROGEN?"HYDROGEN":"PROTON"));
  alphaSpin->setObjectName(QString("Alpha_")+species);
  betaSpin->setObjectName(QString("Beta_")+species);
  multipletBox=new QComboBox(this);
  multipletBox->setObjectName(QString("Multiplet_")+species);
  multipletBox->setSizeAdjustPolicy(QComboBox::AdjustToContents);
  multipletBox->setToolTip(tr("2S+1 at fixed N = Nα+Nβ (Ms = S)"));
  QLabel* multlab = new QLabel(tr("Multiplet"));
  multlab->setBuddy(multipletBox);
  connect(alphaSpin,QOverload<double>::of(&QDoubleSpinBox::valueChanged),this,&WinSpecies::SyncMultiplet);
  connect(betaSpin,QOverload<double>::of(&QDoubleSpinBox::valueChanged),this,&WinSpecies::SyncMultiplet);
  connect(multipletBox,QOverload<int>::of(&QComboBox::activated),this,[this](int){
    const int n=int(alphaSpin->value()+betaSpin->value()+0.5);
    const int two_s=multipletBox->currentData().toInt()-1;
    if ((n+two_s)/2>alphaSpin->maximum()) { SyncMultiplet(); return; }   // N would change
    alphaSpin->setValue((n+two_s)/2);
    betaSpin->setValue((n-two_s)/2);
  });
  SyncMultiplet();

  QGridLayout *mainLayout = new QGridLayout;

  if (type==HYDROGEN)
  {
    hydrogenWavefunctionBox=new QComboBox(this);
    hydrogenWavefunctionBox->addItem(tr("Hartree product"),QString("HARTREE_PRODUCT"));
    hydrogenWavefunctionBox->addItem(tr("Slater determinant (local centers)"),QString("SLATER_LOCAL"));
    hydrogenTable=new QTableWidget(this);
    hydrogenTable->setColumnCount(6);
    hydrogenTable->setHorizontalHeaderLabels(QStringList()<<tr("Index")<<tr("Label")
      <<tr("X")<<tr("Y")<<tr("Z")<<tr("Classical / Quantum"));
    selectAllHydrogensButton=new QPushButton(tr("Select all H as quantum"),this);
    clearHydrogensButton=new QPushButton(tr("Clear selection"),this);
    hydrogenParticleLabel=new QLabel(tr("1 particle per selected quantum H"),this);
    hydrogenParticleLabel->setToolTip(tr("Selected H centres become quantum positive particles: "
                                        "their nuclear charge is represented by HYDROGEN and "
                                        "the nuclear PB basis is centred at the loaded geometry."));
    connect(hydrogenWavefunctionBox,SIGNAL(currentIndexChanged(int)),
            this,SLOT(ChangeHydrogenWavefunction(int)));
    connect(selectAllHydrogensButton,SIGNAL(clicked()),this,SLOT(SelectAllHydrogens()));
    connect(clearHydrogensButton,SIGNAL(clicked()),this,SLOT(ClearHydrogenSelection()));
    connect(hydrogenTable,SIGNAL(itemChanged(QTableWidgetItem*)),
            this,SLOT(ApplyHydrogenSelection()));
    qm->sys->SetHydrogenWavefunction("HARTREE_PRODUCT");
    alphaSpin->setEnabled(false);
    betaSpin->setEnabled(false);
    multipletBox->setEnabled(false);
  }

  if (type==ELECTRON)
  {
    contButton =  new QToolButton( this );  
    contButton->setText( tr("Count") );
    connect( contButton,SIGNAL(clicked()),this,SLOT(Default()));
  }

  // numbers and multiplet first; Count and Core of ELECTRON next, above its basis
  mainLayout->addWidget( alphalab    ,      1 , 0 , 1 , 1);
  mainLayout->addWidget( alphaSpin   ,      1 , 1 , 1 , 1);
  mainLayout->addWidget( betalab     ,      1 , 2 , 1 , 1);
  mainLayout->addWidget( betaSpin    ,      1 , 3 , 1 , 1);
  mainLayout->addWidget( multlab     ,      1 , 4 , 1 , 1);
  mainLayout->addWidget( multipletBox,      1 , 5 , 1 , 1);
  if (type==ELECTRON)
  {
    mainLayout->addWidget( contButton ,     2 , 0 , 1 , 1);
    mainLayout->addWidget( guessBox   ,     2 , 5 , 1 , 1);
  }
  mainLayout->addWidget( basislab    ,      3 , 0 , 1 , 1);
  mainLayout->addWidget( basisBox    ,      3 , 1 , 1 , 5);
  if (type!=ELECTRON)
    mainLayout->addWidget( guessBox   ,     4 , 5 , 1 , 1);
  if (type==HYDROGEN)
  {
    mainLayout->addWidget(new QLabel(tr("Wavefunction:")),5,0);
    mainLayout->addWidget(hydrogenWavefunctionBox,5,1,1,5);
    mainLayout->addWidget(hydrogenParticleLabel,6,0,1,6);
    mainLayout->addWidget(hydrogenTable,7,0,1,6);
    mainLayout->addWidget(selectAllHydrogensButton,8,0,1,3);
    mainLayout->addWidget(clearHydrogensButton,8,3,1,3);
    RefreshHydrogenCenters();
  }
  if (type==PROTON)
  {
    QLabel *hint=new QLabel(tr("Global protons. To treat H atoms of the geometry as quantum, use the HYDROGEN tab."),this);
    hint->setObjectName("ProtonHint"); hint->setWordWrap(true);
    mainLayout->addWidget(hint,5,0,1,6);
  }

  setLayout( mainLayout );
  GuiReflow::Rewrap(this);   // gate 1366×768: the rows wrap in a narrow Input Builder
}

void WinSpecies::Default()
{
  // Count the particles associated with the current molecular geometry.
  // At present automatic counting is defined only for neutral electrons.
  if (!qm || !qm->sys || !qm->sys->mol || qm->sys->mol->Natom()<1)
  {
    QMessageBox::warning(this,tr("Count particles"),
                         tr("Load a valid geometry before counting electrons."));
    return;
  }

  int npart=0;
  if (type==ELECTRON)
  {
    // Geometry-centred HYDROGEN replaces each selected classical +1 charge
    // by one quantum +1 particle, so the total positive charge is still the
    // sum of original atomic numbers.  Do not add HYDROGEN a second time.
    for (int ia=0;ia<qm->sys->mol->Natom();ia++)
      npart+=qm->sys->mol->atom[ia]->atomic_number;

    // Neutrality includes separately configured positive quantum particles.
    // Thus a C-only geometry with four GAS PROTON particles counts 6+4=10
    // electrons, while classical H atoms in the XYZ remain classical charges.
    for (size_t is=0;is<qm->species.size();is++)
      if (qm->species[is] &&
          (qm->species[is]->type==PROTON ||
           qm->species[is]->type==POSITRON))
        npart += int(qm->species[is]->TotalNumberOfParticles()+0.5);

    // NONE is useful for inactive species, but an active electronic species
    // cannot be prepared without a basis. Select the first real basis.
    if (basisBox->currentText().compare("NONE",Qt::CaseInsensitive)==0 &&
        basisBox->count()>1)
      basisBox->setCurrentIndex(1);
    ChangeBasis(basisBox->currentText());
  }

  const int nbeta=npart/2;
  const int nalpha=npart-nbeta;

  // setValue emits valueChanged and therefore updates qm->species.
  alphaSpin->setValue(double(nalpha));
  betaSpin->setValue(double(nbeta));

  // Set explicitly as well, so the operation remains correct if signal
  // emission is blocked by a future GUI change.
  qm->ChangeNumber(double(nalpha),type,ALPHA);
  qm->ChangeNumber(double(nbeta),type,BETA);
}

void WinSpecies::ChangeBasis( const QString &newbas )
{
  const QString clean=newbas.trimmed();
  if(clean.isEmpty()) return;
  qm->ChangeBasis( (clean.toLatin1()).data(), type );
}

void WinSpecies::ShowBasis()
{
  QString name;
  for (size_t i=0;i<qm->species.size();i++) if (qm->species[i] && qm->species[i]->type==(unsigned)type) name=QString::fromLatin1(qm->species[i]->basisname).trimmed();
  for (size_t i=0;i<qm->species.size();i++) if (qm->species[i] && qm->species[i]->type==(unsigned)type)
  { const double na=qm->species[i]->ParticleTarget(ALPHA),nb=qm->species[i]->ParticleTarget(BETA); alphaSpin->setValue(na); betaSpin->setValue(nb); }
  if (name.isEmpty()) return;
  int i=basisBox->findText(name,Qt::MatchFixedString);
  if (i<0 && basisBox->isEditable()) { basisBox->addItem(name); i=basisBox->count()-1; }   // free text is allowed here
  if (i>=0) { QSignalBlocker quiet(basisBox); basisBox->setCurrentIndex(i); }
}

void WinSpecies::CommitBasisText()
{
  if(!basisBox) return;
  const QString clean=basisBox->currentText().trimmed();
  if(clean.isEmpty()) return;
  basisBox->setEditText(clean);
  ChangeBasis(clean);
}

void WinSpecies::SyncFromSystem()
{
  double na=0,nb=0;
  for (size_t i=0;i<qm->species.size();i++) if (qm->species[i] && qm->species[i]->type==(unsigned)type)
  { na=qm->species[i]->ParticleTarget(ALPHA); nb=qm->species[i]->ParticleTarget(BETA); }
  { QSignalBlocker a(alphaSpin),b(betaSpin); alphaSpin->setValue(na); betaSpin->setValue(nb); }
  if (hydrogenWavefunctionBox)
  {
    const int i=hydrogenWavefunctionBox->findData(QString::fromLatin1(qm->sys->HydrogenWavefunction()));
    if (i>=0) { QSignalBlocker quiet(hydrogenWavefunctionBox); hydrogenWavefunctionBox->setCurrentIndex(i); }
    const bool hartree=hydrogenWavefunctionBox->currentData().toString()=="HARTREE_PRODUCT";
    alphaSpin->setEnabled(!hartree); betaSpin->setEnabled(!hartree); multipletBox->setEnabled(!hartree);
    hydrogenParticleLabel->setText(hartree ? tr("1 particle per selected quantum H")
                                           : tr("Alpha + beta must equal selected quantum H"));
  }
  SyncMultiplet();
}

void WinSpecies::SyncMultiplet()
{
  const int na=int(alphaSpin->value()+0.5),nb=int(betaSpin->value()+0.5),n=na+nb;
  QSignalBlocker quiet(multipletBox);
  multipletBox->clear();
  // shortcut: at most 64 multiplets plus the current one
  const int current=std::abs(na-nb)+1;
  for (int m=n%2+1,k=0;m<=n+1 && k<64;m+=2,++k) multipletBox->addItem(MultipletName(m),m);
  if (multipletBox->findData(current)<0) multipletBox->addItem(MultipletName(current),current);
  multipletBox->setCurrentIndex(multipletBox->findData(current));
}
/*
void WinSpecies::ChangePPs( const QString &newpp )
{
  qm->ChangePPs( (newpp.toLatin1()).data(), type );
}
*/

void WinSpecies::ChangeGuess( const QString &newguess )
{
  qm->ChangeGuess( (newguess.toLatin1()).data(), type );
}

void WinSpecies::ChangeAlpha( double n )
{
  qm->ChangeNumber( n , type , ALPHA);
}

void WinSpecies::ChangeBeta( double n )
{
  qm->ChangeNumber( n , type, BETA );
}

void WinSpecies::showEvent(QShowEvent *event)
{
  QWidget::showEvent(event);
  if (type==HYDROGEN) RefreshHydrogenCenters();
}

void WinSpecies::RefreshHydrogenCenters()
{
  if (type!=HYDROGEN || !hydrogenTable || !qm || !qm->sys || !qm->sys->mol) return;
  hydrogenTable->blockSignals(true);
  hydrogenTable->setRowCount(0);
  const QString mode=QString::fromLatin1(qm->sys->QuantumHydrogensMode());
  for (int ia=0;ia<qm->sys->mol->Natom();ia++)
  {
    Atom *atom=qm->sys->mol->atom[ia];
    if (!atom || atom->atomic_number!=1) continue;
    const int row=hydrogenTable->rowCount();
    hydrogenTable->insertRow(row);
    hydrogenTable->setItem(row,0,new QTableWidgetItem(QString::number(ia+1)));
    hydrogenTable->setItem(row,1,new QTableWidgetItem(QString::fromLatin1(atom->label)));
    hydrogenTable->setItem(row,2,new QTableWidgetItem(QString::number(atom->x,'g',12)));
    hydrogenTable->setItem(row,3,new QTableWidgetItem(QString::number(atom->y,'g',12)));
    hydrogenTable->setItem(row,4,new QTableWidgetItem(QString::number(atom->z,'g',12)));
    QTableWidgetItem *state=new QTableWidgetItem(tr("Quantum"));
    state->setFlags(state->flags()|Qt::ItemIsUserCheckable);
    const bool selected=mode.compare("ALL",Qt::CaseInsensitive)==0 ||
      mode.split(QRegExp("\\s+"),Qt::SkipEmptyParts).contains(QString::fromLatin1(atom->label),Qt::CaseInsensitive);
    state->setCheckState(selected?Qt::Checked:Qt::Unchecked);
    hydrogenTable->setItem(row,5,state);
  }
  hydrogenTable->resizeColumnsToContents();
  hydrogenTable->blockSignals(false);
}

void WinSpecies::ApplyHydrogenSelection()
{
  if (type!=HYDROGEN || !hydrogenTable) return;
  vector<string> selected;
  for (int row=0;row<hydrogenTable->rowCount();row++)
    if (hydrogenTable->item(row,5) && hydrogenTable->item(row,5)->checkState()==Qt::Checked)
      selected.push_back(hydrogenTable->item(row,1)->text().toStdString());
  if (selected.empty()) qm->sys->SetQuantumHydrogens("NONE");
  else qm->sys->SetQuantumHydrogens(selected);
  qm->setup=false;
}

void WinSpecies::SelectAllHydrogens()
{
  if (!hydrogenTable) return;
  hydrogenTable->blockSignals(true);
  for (int row=0;row<hydrogenTable->rowCount();row++)
    if (hydrogenTable->item(row,5)) hydrogenTable->item(row,5)->setCheckState(Qt::Checked);
  hydrogenTable->blockSignals(false);
  qm->sys->SetQuantumHydrogens("ALL");
  qm->setup=false;
}

void WinSpecies::ClearHydrogenSelection()
{
  if (!hydrogenTable) return;
  hydrogenTable->blockSignals(true);
  for (int row=0;row<hydrogenTable->rowCount();row++)
    if (hydrogenTable->item(row,5)) hydrogenTable->item(row,5)->setCheckState(Qt::Unchecked);
  hydrogenTable->blockSignals(false);
  qm->sys->SetQuantumHydrogens("NONE");
  qm->setup=false;
}

void WinSpecies::ChangeHydrogenWavefunction(int index)
{
  if (!hydrogenWavefunctionBox) return;
  const QByteArray model=hydrogenWavefunctionBox->itemData(index).toString().toLatin1();
  qm->sys->SetHydrogenWavefunction(model.constData());
  const bool hartree=(model=="HARTREE_PRODUCT");
  alphaSpin->setEnabled(!hartree);
  betaSpin->setEnabled(!hartree);
  multipletBox->setEnabled(!hartree);
  hydrogenParticleLabel->setText(hartree ? tr("1 particle per selected quantum H")
                                        : tr("Alpha + beta must equal selected quantum H"));
  if (hartree)
  {
    alphaSpin->setValue(0.0); betaSpin->setValue(0.0);
    qm->ChangeNumber(0.0,HYDROGEN,ALPHA); qm->ChangeNumber(0.0,HYDROGEN,BETA);
  }
  qm->setup=false;
}

#endif
