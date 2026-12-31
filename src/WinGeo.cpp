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
#include <stdlib.h>
#include <math.h>

#include <iostream>
#include <fstream>
#include <string>
#include <iomanip>

#include <QtOpenGL/QGLWidget>
#include <QtWidgets>
#include <QStringList>

/*
#include <Vector.h>
*/
#include <Atom.h>
#include <AgaveVersion.h>
#include <Element.h>
#include <Global.h>
#include <Agave.h>
#include <Structure.h>
#include <System.h>
#include <Units.h>
#include <Viewer.h>   
#include <WinElement.h>
#include <WinGeo.h>
#include <GuiInput.h>
#include <PeriodicLayout.h>
#include <QM.h>
#include <MPPT.h>
#include <RelaxedScan.h>
#include <SCF.h>
#include <Species.h>
#include <WinQM.h>
#include <WinSCF.h>
#include <WinOPT.h>
#include <WinPlot.h>
#include <WinQM.h>
#include <WinSpecies.h>
#include <Plotter.h>
#include <set>   
#include <functional>
#include <GuiReflow.h>
#include <Theme.h>

using namespace std;

namespace
{
QString TitleCase(const char *upper)
{
  QString name=QString::fromLatin1(upper).toLower();
  if (!name.isEmpty()) name[0]=name[0].toUpper();
  return name;
}

// One periodic-table cell: Z, symbol, name when it fits, family colour.
// Hover (thin white ring), selection (gold ring), keyboard focus (dashed)
// and marker (blue ring + badge) are drawn distinctly.
class ElementCell : public QToolButton
{
  public:
    ElementCell(int iz,QWidget *parent) : QToolButton(parent), z(iz), supported(iz<=MAXATNUM)
    {
      setCheckable(true);
      setFocusPolicy(Qt::StrongFocus);
      setAttribute(Qt::WA_Hover);
      setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Fixed);
      setMinimumSize(PERIODIC_CELL_MIN_W,PERIODIC_CELL_H);
    }
    QSize sizeHint() const override { return QSize(24,PERIODIC_CELL_H); }
    QSize minimumSizeHint() const override { return QSize(PERIODIC_CELL_MIN_W,PERIODIC_CELL_H); }
    const int z;
    const bool supported;   // Z>MAXATNUM: card/focus only, never inserted
    bool dim=false,marked=false;
    QString badge;
    std::function<void(int,int,int)> move;
  protected:
    void paintEvent(QPaintEvent*) override
    {
      QPainter p(this);
      p.setRenderHint(QPainter::Antialiasing,true);
      const QRectF r=QRectF(rect()).adjusted(0.5,0.5,-0.5,-0.5);
      QColor bg=supported?QColor(QRgb(PERIODIC_FAMILY_RGB[PeriodicFamily(z)])):QColor(0x9A,0xA3,0xAF);   // fixed: drawn on the element colour (grey = element beyond MAXATNUM)
      QColor fg{QRgb(PERIODIC_TEXT_RGB)};
      if (dim) { bg.setAlpha(60); fg.setAlpha(110); }
      p.setPen(Qt::NoPen); p.setBrush(bg);
      p.drawRoundedRect(r,3,3);
      QFont f=font();
      f.setBold(false); f.setPointSizeF(5.5); p.setFont(f); p.setPen(fg);
      p.drawText(r.adjusted(2,0,-1,0),Qt::AlignLeft|Qt::AlignTop,QString::number(z));
      const QString name=TitleCase(PeriodicName(z,ELEMENT_NAME));
      if (QFontMetrics(f).horizontalAdvance(name)<=width()-3)
        p.drawText(r.adjusted(1,0,-1,-1),Qt::AlignHCenter|Qt::AlignBottom,name);
      f.setBold(true); f.setPointSizeF(8.5); p.setFont(f);
      p.drawText(r,Qt::AlignCenter,text());
      p.setBrush(Qt::NoBrush);
      if (marked)
      {
        p.setPen(QPen(QColor(0x0B,0x3D,0x91),2.0));   // fixed: drawn on the element colour
        p.drawRoundedRect(r.adjusted(1.5,1.5,-1.5,-1.5),2.5,2.5);
        if (!badge.isEmpty())
        {
          f.setPointSizeF(5.5); p.setFont(f); p.setPen(QColor(0x0B,0x3D,0x91));   // fixed: drawn on the element colour
          p.drawText(r.adjusted(0,0,-2,0),Qt::AlignRight|Qt::AlignTop,badge);
        }
      }
      if (isChecked()) { p.setPen(QPen(QColor(0xFF,0xB8,0x00),3.0)); p.drawRoundedRect(r.adjusted(1,1,-1,-1),3,3); }   // fixed: drawn on the element colour
      if (underMouse() && isEnabled()) { p.setPen(QPen(Qt::white,1.2)); p.drawRoundedRect(r,3,3); }   // fixed: drawn on the element colour
      if (hasFocus()) { p.setPen(QPen(fg,1.0,Qt::DashLine)); p.drawRoundedRect(r.adjusted(3,3,-3,-3),2,2); }
    }
    void keyPressEvent(QKeyEvent *e) override
    {
      switch (e->key())
      {
        case Qt::Key_Left:  if (move) move(z,-1,0); return;
        case Qt::Key_Right: if (move) move(z,1,0);  return;
        case Qt::Key_Up:    if (move) move(z,0,-1); return;
        case Qt::Key_Down:  if (move) move(z,0,1);  return;
        case Qt::Key_Return: case Qt::Key_Enter: click(); return;
      }
      QToolButton::keyPressEvent(e);
    }
};
}
using std::ifstream;

// line icons of the GEOMETRY row (24x24 grid of the approved sheet)
static QIcon LineIcon(const char* what)
{
  QPixmap pixmap(24,24);pixmap.fill(Qt::transparent);
  QPainter p(&pixmap);p.setRenderHint(QPainter::Antialiasing);
  p.setPen(QPen(Theme::Color("ink",Theme::Light()),1.6,Qt::SolidLine,Qt::RoundCap,Qt::RoundJoin));
  const auto line=[&](std::initializer_list<QPointF> pts){ p.drawPolyline(QPolygonF(QVector<QPointF>(pts))); };
  const QString k(what);
  if(k=="del") { line({{4,7},{20,7}}); line({{9,7},{9,4},{15,4},{15,7}}); line({{6,7},{7,20},{17,20},{18,7}}); line({{10,10},{10,17}}); line({{14,10},{14,17}}); }
  else if(k=="undo"||k=="redo") { if(k=="redo"){p.translate(24,0);p.scale(-1,1);}
    line({{8,5},{3,10},{8,15}}); QPainterPath a(QPointF(3,10));a.lineTo(14,10);a.arcTo(8,10,12,12,90,-180);a.lineTo(11,22);p.drawPath(a); }
  else if(k=="sym") { line({{9,6},{3,18},{9,18},{9,6}}); line({{15,6},{21,18},{15,18},{15,6}}); p.setPen(QPen(p.pen().color(),1.4,Qt::DashLine)); line({{12,2},{12,22}}); }
  else if(k=="mea") { line({{3,16},{16,3},{21,8},{8,21},{3,16}}); line({{7,12},{10,15}}); line({{10,9},{12,11}}); line({{13,6},{16,9}}); }
  else { QPainterPath e(QPointF(2,12));e.cubicTo(6,3,18,3,22,12);e.cubicTo(18,21,6,21,2,12);p.drawPath(e);p.drawEllipse(QPointF(12,12),3,3); }
  return QIcon(pixmap);
}

static QIcon AtomDrawIcon(const QColor& atomColor)
{
  QPixmap pixmap(28,28);pixmap.fill(Qt::transparent);
  QPainter painter(&pixmap);painter.setRenderHint(QPainter::Antialiasing);
  painter.setPen(QPen(Theme::Color("text",Theme::Light()),1.5));
  painter.drawEllipse(QRectF(3,9,22,10));painter.drawEllipse(QRectF(9,3,10,22));
  painter.setBrush(atomColor);painter.drawEllipse(QRectF(9,9,10,10));
  painter.setPen(QPen(Qt::white,2));painter.drawLine(11.5,14,16.5,14);painter.drawLine(14,11.5,14,16.5);   // fixed: drawn on the element colour
  return QIcon(pixmap);
}


WinGeo::WinGeo( Agave *iagv )
              : QWidget( 0 )
{
  agv = iagv;
  mol = agv->sys->mol;
  editing_active = true;
  setWindowTitle("Builder");
  
  //QList<QString> elebas;
  //QList<QString> nucbas;

  QStringList Headers;
  Headers << "Atom" 
          << "Bond" << " " 
          << "Angle" << " " 
          << "Dihedral" << " " 
          << "e-Basis" << "Nuc-Basis";
  QGridLayout *mainLayout = new QGridLayout;
  mainLayout->setContentsMargins(6,6,6,6);
  mainLayout->setHorizontalSpacing(5);
  mainLayout->setVerticalSpacing(4);

  tw = new QTableWidget(0,10); tw->setObjectName("GeometryTable");
  tw->setFixedHeight(112);
  tw->setSizeAdjustPolicy(QAbstractScrollArea::AdjustToContents);
  tw->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
  tw->setHorizontalHeaderLabels({tr("Atom"),tr(""),tr("x (Å)"),tr(""),tr("y (Å)"),tr(""),tr("z (Å)"),tr("e-Basis"),tr("Nuc-Basis"),QString::fromUtf8("✓")});
  tw->setSelectionBehavior(QAbstractItemView::SelectRows);
  tw->setSelectionMode(QAbstractItemView::NoSelection);   // the highlight is the viewer selection
  tw->setAlternatingRowColors(true);
  tw->verticalHeader()->setDefaultSectionSize(24);
  tw->horizontalHeader()->setHighlightSections(false);
  tw->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);   // empty: no bar
  tw->setProperty("fitted",true);   // not stretched by TableFit: scrolls instead
  connect(tw,&QTableWidget::cellClicked,this,[=](int row,int){
    if(ctrlClick)agv->viewer->ToggleSelection(row);
    else agv->viewer->SelectOnly(row);
    ShowSelection();
  });
  Headers<<"Visible";
  tw->viewport()->installEventFilter(this);
  connect( tw , SIGNAL( itemChanged(QTableWidgetItem*) ), 
           this , SLOT( Edited( QTableWidgetItem*) ));

  drawMode = new QToolButton(this); drawMode->setObjectName("DrawAtom");
  drawMode->setIcon(AtomDrawIcon(QColor::fromRgbF(ELEMENT_COLOR[6][0],ELEMENT_COLOR[6][1],ELEMENT_COLOR[6][2])));
  drawMode->setCheckable(true);

  /*
  QToolButton *fdButton =  new QToolButton( this );
  fdButton->setText( "Fit Distance" );
  connect(fdButton,SIGNAL(clicked()),this,SLOT(FitDistance()));
  */

  /*
  QCheckBox* cb = new QCheckBox( this );
  cb->setText( "Def. Atom" );
  connect( cb , SIGNAL( clicked() ) , this , SLOT( UseDefault() ) );


  QCheckBox* cz = new QCheckBox( this );
  cz->setText( "Cartesians" ); 
  connect( cz , SIGNAL( clicked() ) , this , SLOT( ChangeCoordinates() ) );
  */

  QCheckBox* cu = new QCheckBox( this );
  cu->setText( tr("Bohrs") ); cu->setObjectName("GeoBohr");
  connect( cu , SIGNAL( clicked() ) , this , SLOT( ChangeUnits() ) );

  /*
  QComboBox *agComboBox = new QComboBox;
  agComboBox->addItem( QString("Add Group"));
  agComboBox->addItem( QString("--OH"));
  agComboBox->addItem( QString("--NH2"));
  agComboBox->addItem( QString("--CH3"));
  agComboBox->addItem( QString("File XYZ"));
  agComboBox->addItem( QString("File ZMT"));
  connect(agComboBox, SIGNAL(activated(const QString &)),
          this, SLOT( AddGroupStart(const QString &)));

	  */

  QComboBox *tagComboBox = new QComboBox;
  tagComboBox->setObjectName("GeoLabels");
  tagComboBox->addItem( tr("None"),"None");
  tagComboBox->addItem( tr("Symbols"),"Symbols");
  tagComboBox->addItem( tr("Numbers"),"Numbers");
  tagComboBox->addItem( tr("Sym+Num"),"Sym+Num");
  tagComboBox->addItem( tr("Mulliken Charge"),"Mulliken Charge");
  tagComboBox->addItem( tr("Mulliken Electrons"),"Mulliken Electrons");
  tagComboBox->addItem( tr("Mulliken Protons"),"Mulliken Protons");
  tagComboBox->addItem( tr("Mulliken Charge Response"),"Mulliken Charge Response");
  tagComboBox->addItem( tr("Hirshfeld Charge"),"Hirshfeld Charge");
  tagComboBox->addItem( tr("Hirshfeld Charge Response"),"Hirshfeld Charge Response");
  connect(tagComboBox,QOverload<int>::of(&QComboBox::activated),this,[this,tagComboBox](int i){
    agv->viewer->ChangeTags(tagComboBox->itemData(i).toString());
  });
  QLabel* lablab = new QLabel(tr("Labels:"));
  lablab->setBuddy(tagComboBox);

  QMenu *symmetry=new QMenu(this);
  for(const char *g:{"Td","Oh","Ih","Cs","Ci","C1","C2h","C3h","C4h","C5h","C2v","C3v","C4v","C5v","C6v","C7v","C8v","C9v","C*v",
                     "S2","S4","S6","S8","D2h","D3h","D4h","D5h","D6h","D7h","D8h","D9h","D*h","D3d","D5d","D7d","D9d","s1c1"})
    connect(symmetry->addAction(g),&QAction::triggered,this,[this,g](){ BuildGroup(QString::fromLatin1(g)); });
  /*
  QSpinBox *risS = new QSpinBox( this );
  risS->setRange( 1 , 10000 );
  risS->setSingleStep( 1 );
  risS->setValue( 4 );
  QLabel* rislab = new QLabel(tr("RIS (alkane):"));
  rislab->setBuddy(risS);
  connect( risS , SIGNAL(valueChanged( int )) , this , SLOT( GoRIS( int ) ) );

  QSpinBox *tubeS = new QSpinBox( this );
  tubeS->setRange( 1 , 1000 );
  tubeS->setSingleStep( 1 );
  tubeS->setValue( 1 );
  QLabel* tubelab = new QLabel(tr("Nanotube:"));
  tubelab->setBuddy(tubeS);
  connect( tubeS , SIGNAL(valueChanged( int )) , this , SLOT( BuildTube(int)));
  */

  // one row, in the order of the approved sheet
  QWidget *toolbar=new QWidget(this);
  QHBoxLayout *bar=new QHBoxLayout(toolbar);bar->setContentsMargins(0,0,0,0);bar->setSpacing(3);
  const auto key=[&](QToolButton *b,const char *name,const QString& tip){
    b->setObjectName(name);b->setToolTip(tip);b->setAccessibleName(tip);b->setMinimumSize(34,30);b->setIconSize(QSize(20,20));
    b->setCursor(Qt::PointingHandCursor);bar->addWidget(b);return b; };
  const auto tool=[&](const char *name,const char *icon,const QString& tip){
    QToolButton *b=key(new QToolButton(toolbar),name,tip);if(icon){b->setIcon(LineIcon(icon));b->setProperty("lineIcon",icon);}return b; };
  key(drawMode,"DrawAtom",tr("Insert atom: periodic table; click again to finish"));
  connect(tool("GeoDelete","del",tr("Delete the selected atoms, or the last one")),&QToolButton::clicked,this,&WinGeo::DeleteAtom);
  connect(tool("GeoUndo","undo",tr("Undo geometry")),&QToolButton::clicked,this,&WinGeo::UndoGeometry);
  connect(tool("GeoRedo","redo",tr("Redo geometry")),&QToolButton::clicked,this,&WinGeo::RedoGeometry);
  QToolButton *sym=tool("GeoSymmetry","sym",tr("Symmetry"));
  sym->setMenu(symmetry);sym->setPopupMode(QToolButton::InstantPopup);
  QToolButton *mea=tool("GeoMeasure","mea",tr("Measurement"));
  QMenu *measure=new QMenu(mea);mea->setMenu(measure);mea->setPopupMode(QToolButton::InstantPopup);
  for(const char *what:{QT_TR_NOOP("Distance"),QT_TR_NOOP("Angle"),QT_TR_NOOP("Dihedral"),QT_TR_NOOP("Clean")}) {
    QAction *a=measure->addAction(tr(what));a->setObjectName(QString("Geo")+what);
    connect(a,&QAction::triggered,this,[this,what](){ SetupMeasurement(QString::fromLatin1(what)); });
  }
  measure->addSeparator();
  QAction *fix=measure->addAction(tr("Fix selection"));fix->setObjectName("GeoFix");
  connect(fix,&QAction::triggered,this,&WinGeo::FixSelection);
  QAction *scan=measure->addAction(tr("Scan…"));scan->setObjectName("GeoScan");
  connect(scan,&QAction::triggered,this,&WinGeo::ScanSelection);
  QToolButton *eye=tool("GeoShowAtoms","eye",tr("Show / hide atoms and bonds"));
  eye->setCheckable(true);eye->setChecked(true);
  connect(eye,&QToolButton::toggled,agv->viewer,&Viewer::SetMoleculeVisible);
  zmatButton=tool("GeoCoords",nullptr,tr("Coordinates: Cartesian / Z-matrix"));
  zmatButton->setText("cart");zmatButton->setMinimumWidth(64);
  connect(zmatButton,&QToolButton::clicked,this,&WinGeo::ChangeCoordinates);
  bar->addStretch(1);
  mainLayout->addWidget( toolbar     , 0 , 0 , 1, 6 );
  geoStatus=new QLabel(this);geoStatus->setObjectName("GeoStatus");geoStatus->setWordWrap(true);
  mainLayout->addWidget( geoStatus   , 2 , 0 , 1, 6 );
  mainLayout->addWidget( cu          , 3 , 0 , 1, 1 );
  mainLayout->addWidget( lablab      , 3 , 1 , 1, 1 );
  mainLayout->addWidget( tagComboBox , 3 , 2 , 1, 1 );
  mainLayout->addWidget( tw          , 4 , 0 , 1, 6 );
  axesBox=new QWidget(this);axesBox->setObjectName("GeoAxes");(new QVBoxLayout(axesBox))->setContentsMargins(0,0,0,0);axesBox->hide();
  mainLayout->addWidget( axesBox     , 5 , 0 , 1, 6 );
  undoAction=new QAction(style()->standardIcon(QStyle::SP_ArrowBack),tr("Undo geometry"),this);
  undoAction->setObjectName("GeoUndoAction");
  undoAction->setShortcut(QKeySequence::Undo);
  undoAction->setShortcutContext(Qt::WindowShortcut);
  undoAction->setEnabled(false);
  connect(undoAction,&QAction::triggered,this,&WinGeo::UndoGeometry);
  agv->addAction(undoAction);
  connect(drawMode,&QToolButton::toggled,this,[=](bool on){
    use_default=on||use_default;agv->viewer->drawing=on;agv->viewer->ClearSelection();
    ShowPalette(on);agv->SetCursor(on?"Selection":"Normal");
    agv->Report(on?"Drawing mode: choose an element, then click an atom or empty space":"Drawing mode finished");
  });
  QGroupBox *paletteBox=new QGroupBox(tr("Periodic table  ·  select an element, then click the molecular view"),this);
  paletteBox->setObjectName("PeriodicBox");
  palette=new QWidget(paletteBox);paletteLayout=new QGridLayout(palette);
  paletteLayout->setContentsMargins(3,3,3,3);paletteLayout->setSpacing(PERIODIC_SPACING);
  QVBoxLayout *paletteBoxLayout=new QVBoxLayout(paletteBox);paletteBoxLayout->setContentsMargins(5,7,5,5);
  // Search + marker mode above the table; legend + element card below it.
  QHBoxLayout *tools=new QHBoxLayout;
  elementSearch=new QLineEdit(paletteBox);
  elementSearch->setPlaceholderText(tr("Search Z, symbol or name"));
  elementSearch->setClearButtonEnabled(true);
  markerMode=new QComboBox(paletteBox);
  markerMode->addItems(QStringList() << tr("Markers: none") << tr("Classical (geometry)")
                       << tr("Electronic basis") << tr("PROTON") << tr("HYDROGEN"));
  markerMode->setSizeAdjustPolicy(QComboBox::AdjustToContents);
  tools->addWidget(elementSearch,1);
  tools->addWidget(markerMode);
  paletteBoxLayout->addLayout(tools);
  paletteBoxLayout->addWidget(palette);
  markerStatus=new QLabel(paletteBox);markerStatus->setStyleSheet("font-size:8pt;");
  paletteBoxLayout->addWidget(markerStatus);
  QVBoxLayout *below=new QVBoxLayout;   // legend, then card: nothing widens the dock
  QGridLayout *legend=new QGridLayout;legend->setHorizontalSpacing(6);legend->setVerticalSpacing(1);
  for(int f=0;f<PF_COUNT;f++){
    QLabel *item=new QLabel(QString("<span style='color:#%1'>&#9632;</span> %2")
      .arg(PERIODIC_FAMILY_RGB[f],6,16,QChar('0')).arg(tr(PERIODIC_FAMILY_NAME[f])),paletteBox);
    item->setStyleSheet("font-size:7pt;");legend->addWidget(item,f/4,f%4);
  }
  below->addLayout(legend);
  elementCard=new QLabel(paletteBox);elementCard->setObjectName("ElementCard");
  elementCard->setStyleSheet("font-size:8pt;");
  elementCard->setTextFormat(Qt::RichText);elementCard->setWordWrap(true);
  below->addWidget(elementCard);
  paletteBoxLayout->addLayout(below);
  connect(markerMode,QOverload<int>::of(&QComboBox::activated),this,[this](int){RefreshMarkers();});
  connect(elementSearch,&QLineEdit::textChanged,this,[this](const QString& text){
    const QString q=text.trimmed();
    for(QToolButton *b:elementButtons){
      ElementCell *c=static_cast<ElementCell*>(b);
      c->dim=!(q.isEmpty() || QString::number(c->z)==q || c->text().compare(q,Qt::CaseInsensitive)==0 ||
               TitleCase(PeriodicName(c->z,ELEMENT_NAME)).startsWith(q,Qt::CaseInsensitive));
      c->update();
    }
  });
  connect(elementSearch,&QLineEdit::returnPressed,this,[this](){
    for(QToolButton *b:elementButtons)
      if(!static_cast<ElementCell*>(b)->dim && b->isEnabled()){b->setFocus();b->click();return;}
  });
  mainLayout->addWidget(paletteBox,1,0,1,6);
  paletteBoxW=paletteBox;paletteBox->hide();   // shown while inserting
  mainLayout->setRowStretch(6,1);
  setLayout( mainLayout );
  GuiReflow::Rewrap(this);   // gate 1366×768: the rows wrap in a narrow Input Builder

  CCSET = Cartesians;
  default_element = 6;
  use_default = false;
  bohr = false;
  strcpy(group,"Atom");
  RefreshPalette();
}

// Text of the settings this window can read from the live session (geometry, species, SCF, MP2, scan/OPT axes).
// It is only an intermediate: GuiInput folds it into the session model and WriteInput produces the file.
std::string WinGeo::InputText(const std::string& geometryLeaf,const std::string& job)
{
  QM *q=agv->qm;SCF *scf=q->scf;
  ostringstream out;
  out << setprecision(16)
      << "# AGAVE_VERSION " << AGAVE_VERSION_NAME << "\n"
      << "# Generated by Builder; geometry and calculation settings are portable together.\n"
      << "GEOMETRY XYZ " << geometryLeaf << "\n"
      << "QUANTUM_HYDROGENS " << q->sys->QuantumHydrogensMode() << "\n"
      << "HYDROGEN_WAVEFUNCTION " << q->sys->HydrogenWavefunction() << "\n";
  for (size_t i=0;i<q->species.size();++i)
  {
    Species *sp=q->species[i];
    if (!sp) continue;
    const bool quantumH=sp->type==HYDROGEN && string(q->sys->QuantumHydrogensMode())!="NONE" && GuiInput::Remembered("PROTON_BASIS_PLACEMENT")!="FIXED_PROTON_H";   // particles come from the selection
    const bool has=sp->ParticleTarget(ALPHA)+sp->ParticleTarget(BETA)>0;
    if (!has && !quantumH) continue;
    const char *label=scf->SpeciesLabel(sp->type);
    out << "BASIS " << label << " " << sp->basisname << "\n";
    if (has && !(quantumH && string(q->sys->HydrogenWavefunction())=="HARTREE_PRODUCT"))
      out << "GAS " << label << " ALPHA " << sp->ParticleText(ALPHA) << "\n"
          << "GAS " << label << " BETA " << sp->ParticleText(BETA) << "\n";
  }
  out << "AUX_BASIS " << q->sys->AuxiliaryBasisName() << "\n"
      << "GRID " << q->grid_radial << "x" << q->grid_angular << "\n"
      << "GRID_BLOCK_SIZE " << q->grid_block_size << "\n"
      << "GRID_RADIAL " << q->GridRadialName() << "\n"
      << "SCF " << scf->method << "\n";
  string reference=scf->ReferenceModeName();
  if (q->mppt->Enabled() && reference=="AUTO")
  {
    reference="R";
    for (size_t i=0;i<q->species.size();++i)
      if (q->species[i] && q->species[i]->npart[ALPHA]!=q->species[i]->npart[BETA]) reference="U";
  }
  out << "REFERENCE " << reference << "\n"
      << "DIIS " << (scf->DIISEnabled()?"ON":"OFF") << "\n"
      << "DIIS_START " << scf->DIISStart() << "\n"
      << "DIIS_SIZE " << scf->DIISSize() << "\n"
      << "DAMPING " << (scf->FockDampingEnabled()?"ON":"OFF") << "\n"
      << "MIXING " << scf->Mixing() << "\n"
      << (scf->level_shift>0.0 ? "LEVEL_SHIFT "+QString::number(scf->level_shift,'g',15).toStdString()+"\n" : std::string())
      << (scf->smear_width>0.0 ? "SMEAR "+QString::number(scf->smear_width,'g',15).toStdString()+"\n" : std::string())
      << (scf->rescue ? "" : "SCF_RESCUE OFF\n")
      << (scf->stability ? std::string("SCF_STABILITY ")+(scf->stability==1?"CHECK":"FOLLOW")+"\nSCF_STABILITY_EVERY "+std::to_string(scf->stability_every)+"\n" : std::string())
      << (scf->proton_roks ? "PROTON_REFERENCE ROKS\n" : "")
      << "TOLERANCE " << scf->Tolerance() << "\n"
      << "RESIDUAL_TOLERANCE " << scf->ResidualTolerance() << "\n"
      << "DENSITY_TOLERANCE " << scf->DensityTolerance() << "\n"
      << "FIT_TOLERANCE " << scf->FitTolerance() << "\n"
      << "MINMAX_TOLERANCE " << scf->MinMaxTolerance() << "\n"
      << "MAX_CYCLES " << scf->MaxCycles() << "\n"
      << "ORTHONORMALITY_TOLERANCE " << scf->orthonormality_tolerance << "\n"
      << "IDEMPOTENCY_TOLERANCE " << scf->idempotency_tolerance << "\n"
      << "SYMMETRY_TOLERANCE " << scf->symmetry_tolerance << "\n"
      << "SPIN_CONTAMINATION_TOLERANCE " << scf->spin_contamination_tolerance << "\n"
      << "SCF_STREAK " << scf->Streak() << "\n"
      << "SCF_STAGNATION " << scf->Stagnation() << "\n"
      << "SOLVER " << q->sys->GMatrixSolverName() << "\n"
      << "CERTIFY_SOLVER " << (q->sys->CertifyGSolver()?"ON":"OFF") << "\n"
      << "G_THRESHOLD " << q->sys->GThreshold() << "\n"
      << "AUX_METRIC_THRESHOLD " << q->sys->auxiliary_metric_threshold << "\n"
      << "MATRIX_DIAGNOSTICS " << (scf->matrix_per_cycle?"CYCLE":"FINAL") << "\n"
      << "SCREENING " << (scf->ScreeningEnabled()?"ON":"OFF") << "\n"
      << "SCREENING_TOLERANCE " << scf->ScreeningTolerance() << "\n"
      << "PARALLEL_INTEGRALS " << (scf->ParallelIntegrals()?"ON":"OFF") << "\n"
      << "PROTON_X " << scf->ProtonExchangeModel() << "\n"
      << "PROTON_C " << scf->ProtonCorrelationModel() << "\n"
      << "EPC " << q->epc_functional << "\n"
      << "MP2 " << (q->mppt->Enabled()?"ON":"OFF") << "\n"
      << "MERMIN " << (scf->MerminEnabled()?"ON":"OFF") << "\n";
  if (scf->MerminEnabled())
  {
    out << "TEMPERATURE " << scf->MerminTemperature() << "\n"
        << "MERMIN_ENSEMBLE " << scf->MerminEnsembleName() << "\n"
        << "SPIN_CONSTRAINT " << scf->MerminSpinConstraintName() << "\n"
        << "MU_TOLERANCE " << scf->MerminMuTolerance() << "\n"
        << "PARTICLE_TOLERANCE " << scf->MerminParticleTolerance() << "\n";
    if (string(scf->MerminEnsembleName())=="MACROCANON")   // in CANON_FD mu is a result, not a setting
      out << "CHEMICAL_POTENTIAL " << scf->MerminChemicalPotential(ALPHA) << " " << scf->MerminChemicalPotential(BETA) << "\n";
  }
  if (q->mppt->Enabled())
  {
    const MP2Configuration& c=q->mppt->configuration;
    out << "MP2_CORE " << (c.frozen_core?"FROZEN_CORE":"ALL_ELECTRONS") << "\n"
        << "MP2_DENOMINATOR_ZERO " << c.denominator_zero << "\n"
        << "MP2_DENOMINATOR_WARNING " << c.denominator_warning << "\n"
        << "MP2_AMPLITUDE_WARNING " << c.amplitude_warning << "\n"
        << "MP2_AMPLITUDE_NONPERTURBATIVE " << c.amplitude_nonperturbative << "\n"
        << "MP2_SECTOR_SUM_TOLERANCE " << c.sector_sum_tolerance << "\n"
        << "MP2_COUNTING_TOLERANCE " << c.counting_tolerance << "\n"
        << "MP2_SPIN_TOLERANCE " << c.spin_tolerance << "\n"
        << "MP2_MEMORY_MB " << c.memory_limit_mb << "\n";
  }
  if (q->sys->adpt_kernel_rho_min>0.0) out << "ADPT_KERNEL_RHO_MIN " << q->sys->adpt_kernel_rho_min << "\n";
  if (q->results.settings.count("static_origin_atom"))
    out << "STATIC_ANALYSIS ON\nSTATIC_ORIGIN " << q->results.settings["static_origin_atom"] << "\n"
        << "ANGULAR_LMAX " << (q->results.settings.count("static_angular_lmax") ? q->results.settings["static_angular_lmax"] : string("4")) << "\n" // archives from before A1/A2 lack these keys
        << "ANGULAR_DEGENERACY_TOL " << (q->results.settings.count("static_degeneracy_tol") ? q->results.settings["static_degeneracy_tol"] : string("1e-5")) << "\n";
  if (q->results.optimizing || !q->scan->axes.empty())
  {
    out << "OPT ON\nGRADIENT ANALYTICAL\n";
    for (size_t ia=0;ia<q->scan->axes.size();++ia)
    {
      const ScanAxis& a=q->scan->axes[ia];
      out << (a.kind==ScanAxis::Distance?"SCAN_DISTANCE ":(a.kind==ScanAxis::Angle?"SCAN_ANGLE ":"SCAN_DIHEDRAL "));
      for (size_t j=0;j<a.atoms.size();++j) out << a.atoms[j]+1 << " ";
      const double first=a.kind==ScanAxis::Distance?BohrToAngstrom(a.first):RadianToDegree(a.first);
      const double last=a.kind==ScanAxis::Distance?BohrToAngstrom(a.last):RadianToDegree(a.last);
      out << first << " " << last << " " << a.points << "\n";
    }
  }
  out << "OUTPUT " << job << "\nEND\n";
  return out.str();
}

void WinGeo::ExportBatchInput()
{
  if (!agv || !agv->qm || !agv->qm->scf || mol->Natom()==0)
  { QMessageBox::warning(this,tr("Export input"),tr("Build a geometry before exporting an input."));return; }
  QString filename=QFileDialog::getSaveFileName(this,tr("Export Bash input (R10.1)"),
    QDir::currentPath()+"/agave_r10_1.inp",tr("AGAVE input (*.inp)"));
  if (filename.isEmpty()) return;
  if (!filename.endsWith(".inp",Qt::CaseInsensitive)) filename+=".inp";
  QFileInfo info(filename);
  const QString geometryLeaf=info.completeBaseName()+"_geometry.xyz";
  const QString geometryPath=info.dir().absoluteFilePath(geometryLeaf);
  const QByteArray xyzName=QFile::encodeName(geometryPath);
  mol->WriteXYZ(xyzName.constData());
  std::string error;
  if (!GuiInput::SaveInput(agv,QFile::encodeName(filename).constData(),geometryLeaf.toLocal8Bit().constData(),
                           info.completeBaseName().toLocal8Bit().constData(),error))
  { QMessageBox::warning(this,tr("Export input"),QString::fromStdString(error));return; }
  const QString bad=GuiInput::Warnings(GuiInput::Current(agv,"geometry.xyz","job"));
  QMessageBox::information(this,tr("Export input"),tr("Saved %1 and %2. Keep both files together for agave_batch.")
    .arg(info.fileName(),geometryLeaf)+(bad.isEmpty()?QString():"\n\n"+bad));
}

void WinGeo::SelectAtom(int i) {ShowSelection();if(i>=0&&i<tw->rowCount())tw->scrollToItem(tw->item(i,0));}
void WinGeo::ShowSelection() {
  QItemSelectionModel *m=tw->selectionModel();m->clearSelection();
  for(size_t i:agv->viewer->SelectedAtoms())
    if(int(i)<tw->rowCount())m->select(tw->model()->index(int(i),0),QItemSelectionModel::Select|QItemSelectionModel::Rows);
}
void WinGeo::RefreshAxes() {
  if(!axesBox)return;
  const auto& axes=agv->qm->scan->axes;
  QStringList rows;
  for(const ScanAxis& a:axes){
    QStringList n;for(int i:a.atoms)n<<QString::number(i+1);
    const bool d=a.kind==ScanAxis::Distance;
    const auto value=[&](double v){ return d?QString::number(BohrToAngstrom(v),'f',4)+QString::fromUtf8(" Å"):QString::number(RadianToDegree(v),'f',2)+QString::fromUtf8("°"); };
    QString t=QString("%1 %2: %3").arg(d?"d":(a.kind==ScanAxis::Angle?QString::fromUtf8("∠"):QString::fromUtf8("φ"))).arg(n.join("-"),value(a.first));
    if(a.points>1)t+=QString::fromUtf8(" → ")+value(a.last)+QString(" (%1)").arg(a.points);
    rows<<t;
  }
  if(axesBox->property("rows").toStringList()==rows)return;
  axesBox->setProperty("rows",rows);
  qDeleteAll(axesBox->findChildren<QWidget*>(QString(),Qt::FindDirectChildrenOnly));
  QVBoxLayout *col=static_cast<QVBoxLayout*>(axesBox->layout());
  if(!rows.isEmpty()){
    QLabel *head=new QLabel(tr("Fixed / scan coordinates (the .inp runs OPT ON):"),axesBox);
    head->setObjectName("GeoAxesHead");head->setWordWrap(true);col->addWidget(head);
  }
  for(int i=0;i<rows.size();i++){
    QWidget *line=new QWidget(axesBox);QHBoxLayout *h=new QHBoxLayout(line);h->setContentsMargins(0,0,0,0);
    QLabel *t=new QLabel(rows[i],line);t->setObjectName(QString("GeoAxis%1").arg(i));h->addWidget(t,1);
    QToolButton *x=new QToolButton(line);x->setObjectName(QString("GeoUnfix%1").arg(i));x->setText(tr("Remove"));h->addWidget(x);
    connect(x,&QToolButton::clicked,this,[this,i](){ RemoveAxis(i); });
    col->addWidget(line);
  }
  axesBox->setVisible(!rows.isEmpty());
}
void WinGeo::RemoveAxis(int i) {
  auto& axes=agv->qm->scan->axes;
  if(i<0||i>=int(axes.size())||Busy())return;
  if(agv->qm->scan->Active()){Say(tr("A scan is running: stop it before changing its coordinates."));return;}
  axes.erase(axes.begin()+i);agv->qm->scan->Reset();Say(QString());
  QTimer::singleShot(0,this,[this](){ RefreshAxes(); });   // not while its own button emits
}
void WinGeo::showEvent(QShowEvent *event) {
  editing_active=true;
  RefreshMarkers();
  if(undoAction)undoAction->setEnabled(!undoGeometry.empty());
  QWidget::showEvent(event);
}
void WinGeo::hideEvent(QHideEvent *event) {
  editing_active=false;
  if(undoAction)undoAction->setEnabled(false);
  if(drawMode && drawMode->isChecked())drawMode->setChecked(false);
  if(agv && agv->viewer){agv->viewer->drawing=false;agv->viewer->ClearSelection();}
  if(agv){agv->status=0;agv->SetCursor("Normal");}
  QWidget::hideEvent(event);
}
void WinGeo::CancelSelection() {
  if(drawMode&&drawMode->isChecked())drawMode->setChecked(false);
  agv->status=0;agv->viewer->ClearSelection();agv->SetCursor("Normal");Enabled(true);
}
// session keys that point at atoms (numbers, or files with one row per atom)
static const char *ATOM_KEYS[]={"FREQ_FIX","STATIC_ORIGIN","STATIC_ANALYSIS","DHS_PRODUCT","MD_VELOCITIES","MD_RESTART"};
WinGeo::Snapshot WinGeo::Take() {
  Snapshot s;
  for(Atom *a:mol->atom)s.atoms.push_back(*a);
  s.axes=agv->qm->scan->axes;s.quantum=agv->sys->QuantumHydrogensMode();
  for(const char *k:ATOM_KEYS)s.keys[k]=GuiInput::Remembered(k);
  if(agv->qm->results.settings.count("static_origin_atom"))s.origin=agv->qm->results.settings["static_origin_atom"];
  if(QLineEdit *f=agv->findChild<QLineEdit*>("FreqFix"))s.freqFix=f->text();
  return s;
}
static void SelectHydrogens(System *sys,const QStringList& list) {
  std::vector<std::string> v;for(const QString& t:list)v.push_back(t.toStdString());
  if(v.empty())v.push_back("NONE");
  sys->SetQuantumHydrogens(v);
}
void WinGeo::Restore(const Snapshot& s) {
  mol->Clear();for(const Atom& a:s.atoms)mol->atom.push_back(new Atom(a));
  GeometryChanged();
  agv->qm->scan->axes=s.axes;agv->qm->scan->Reset();
  SelectHydrogens(agv->sys,QString::fromStdString(s.quantum).split(' ',Qt::SkipEmptyParts));
  for(const auto& kv:s.keys)GuiInput::Remember(kv.first,kv.second);
  if(s.origin.empty())agv->qm->results.settings.erase("static_origin_atom");
  else agv->qm->results.settings["static_origin_atom"]=s.origin;
  if(QLineEdit *f=agv->findChild<QLineEdit*>("FreqFix"))f->setText(s.freqFix);
  if(agv->winqm)agv->winqm->winhydrogen->RefreshHydrogenCenters();
  Say(QString());Update();agv->viewer->Redraw();
}
bool WinGeo::Busy() {
  if(isEnabled() && !(agv->winqm && agv->winqm->TaskRunning()))return false;
  agv->Report("A calculation is running: the geometry cannot change");return true;
}
void WinGeo::RememberGeometry() {
  redoGeometry.clear();   // any new edit or load ends the redo branch, also when the Builder is closed
  if(!editing_active)return;
  undoGeometry.push_back(Take());if(undoGeometry.size()>50)undoGeometry.erase(undoGeometry.begin());
  if(undoAction)undoAction->setEnabled(true);
}
void WinGeo::UndoGeometry() {
  if(undoGeometry.empty()||Busy())return;
  redoGeometry.push_back(Take());
  const Snapshot s=undoGeometry.back();
  undoGeometry.pop_back();if(undoAction)undoAction->setEnabled(!undoGeometry.empty());
  Restore(s);
}
void WinGeo::ChangeCoordinates() { CCSET=(CCSET==Cartesians?ZMatrix:Cartesians); zmatButton->setText(CCSET==ZMatrix?"zmat":"cart"); Update(); }   // the older copy below sits in a comment block
void WinGeo::RedoGeometry() {
  if(redoGeometry.empty()||Busy())return;
  undoGeometry.push_back(Take());if(undoAction)undoAction->setEnabled(true);
  const Snapshot s=redoGeometry.back();redoGeometry.pop_back();
  Restore(s);
}
QStringList WinGeo::RenumberAtomKeys(const std::vector<int>& index) {
  QStringList lost;
  const int natom=int(index.size());
  const auto moved=[&](int n){ return n>=1&&n<=natom?index[n-1]+1:0; };   // one-based; 0 gone
  auto& axes=agv->qm->scan->axes;
  for(size_t k=axes.size();k-->0;){
    bool gone=false;for(int& a:axes[k].atoms){ if(!moved(a+1))gone=true; else a=moved(a+1)-1; }
    if(gone){axes.erase(axes.begin()+k);lost<<tr("fixed/scan coordinate");}
  }
  const QString mode=QString::fromLatin1(agv->sys->QuantumHydrogensMode());
  if(mode!="NONE"&&mode!="ALL"){
    QStringList kept;
    for(const QString& t:mode.split(' ',Qt::SkipEmptyParts)){
      bool number=false;const int n=t.toInt(&number);bool found=false;
      if(number){ if(moved(n)){kept<<QString::number(moved(n));found=true;} }
      else for(int i=0;i<natom;i++)if(index[i]>=0&&t.compare(mol->atom[i]->label,Qt::CaseInsensitive)==0){kept<<t;found=true;break;}
      if(!found)lost<<"QUANTUM_HYDROGENS "+t;
    }
    SelectHydrogens(agv->sys,kept);
  }
  const auto list=[&](const QString& text,QStringList* warn){
    QStringList kept;
    for(const QString& t:text.split(',',Qt::SkipEmptyParts)){
      bool number=false;const int n=t.trimmed().toInt(&number);
      if(!number)kept<<t; else if(moved(n))kept<<QString::number(moved(n)); else if(warn)*warn<<"FREQ_FIX "+t.trimmed();
    }
    return kept.join(",");
  };
  const QString fix=QString::fromStdString(GuiInput::Remembered("FREQ_FIX"));
  if(!fix.isEmpty()){ const QString now=list(fix,&lost); GuiInput::Remember("FREQ_FIX",now.isEmpty()?"NONE":now.toStdString()); }
  if(QLineEdit *f=agv->findChild<QLineEdit*>("FreqFix"))f->setText(list(f->text(),nullptr));
  auto& settings=agv->qm->results.settings;
  if(settings.count("static_origin_atom")){
    const int n=moved(atoi(settings["static_origin_atom"].c_str()));
    if(n)settings["static_origin_atom"]=std::to_string(n);
    else { settings.erase("static_origin_atom");GuiInput::Remember("STATIC_ANALYSIS","ON");lost<<"STATIC_ORIGIN"; }
  }
  const std::string origin=GuiInput::Remembered("STATIC_ORIGIN");
  if(!origin.empty()){
    const int n=moved(atoi(origin.c_str()));
    GuiInput::Remember("STATIC_ORIGIN",n?std::to_string(n):std::string());
    if(!n)lost<<"STATIC_ORIGIN";
  }
  for(const char *k:{"DHS_PRODUCT","MD_VELOCITIES","MD_RESTART"})   // files with one row per atom
    if(!GuiInput::Remembered(k).empty()){GuiInput::Remember(k,"");lost<<k;}
  lost.removeDuplicates();
  return lost;
}
void WinGeo::GeometryChanged() {
  if(agv->winqm){agv->winqm->winscf->ResetForNewGeometry();agv->winqm->winopt->Stop();}
  agv->qm->setup=false;agv->sys->TouchFieldData();
  agv->viewer->plotter->Clear();agv->viewer->plotter->ClearFieldCache();
  if(agv->winplot)agv->winplot->ResetEndpoints();
  agv->viewer->hidden_atoms.clear();agv->viewer->ClearSelection();
  agv->viewer->monitored_bonds.clear();agv->viewer->monitored_angles.clear();agv->viewer->monitored_dihedrals.clear();   // indices of atoms that may be gone
  auto& axes=agv->qm->scan->axes;   // a fixed or scanned coordinate must not name an atom that no longer exists
  for(size_t i=axes.size();i-->0;){std::string why;if(!axes[i].Valid(mol->Natom(),why))axes.erase(axes.begin()+i);}
}
void WinGeo::RefreshPalette() {
  if(!paletteLayout)return;
  if(elementButtons.empty()){
    for(int z=1;z<=PERIODIC_Z_MAX;z++) {
      ElementCell *button=new ElementCell(z,palette);
      button->setText(PeriodicSymbol(z,ELEMENT_SYMBOL));
      const QString name=TitleCase(PeriodicName(z,ELEMENT_NAME));
      button->setAccessibleName(QString("%1 %2").arg(name).arg(z));
      QString tip=QString("%1 — Z=%2 · %3").arg(name).arg(z).arg(tr(PERIODIC_FAMILY_NAME[PeriodicFamily(z)]));
      if(z>MAXATNUM)tip+=tr("\nNot supported by AGAVE (Z>%1)").arg(MAXATNUM);
      button->setToolTip(tip);
      button->move=[this](int from,int dc,int dr){MovePaletteFocus(from,dc,dr);};
      connect(button,&QToolButton::clicked,this,[=](){
        ShowElementCard(z);
        if(z>MAXATNUM){agv->Report("Not supported by AGAVE (Z>103)");RefreshPalette();return;}
        if(!editing_active){agv->Report("Atoms can only be inserted in Builder");RefreshPalette();return;}
        const QColor color=QColor::fromRgbF(ELEMENT_COLOR[z][0],ELEMENT_COLOR[z][1],ELEMENT_COLOR[z][2]);
        default_element=z;use_default=true;
        drawMode->setIcon(AtomDrawIcon(color));drawMode->setChecked(true);RefreshPalette();
      });
      int col=0,row=0;PeriodicCell(z,col,row);
      paletteLayout->addWidget(button,row,col);
      elementButtons.push_back(button);
    }
    // Columns share the dock width: the table fits it, with no horizontal gap.
    for(int c=0;c<PERIODIC_COLUMNS;c++)paletteLayout->setColumnStretch(c,1);
    ShowElementCard(default_element);
  }
  for(int z=1;z<=int(elementButtons.size());z++)
    elementButtons[z-1]->setChecked(z==default_element);
  RefreshMarkers();
}
void WinGeo::MovePaletteFocus(int z,int dc,int dr) {
  int col=0,row=0;PeriodicCell(z,col,row);
  for(col+=dc,row+=dr;col>=0&&col<PERIODIC_COLUMNS&&row>=0&&row<PERIODIC_ROWS;col+=dc,row+=dr)
    for(QToolButton *b:elementButtons){
      int c=0,r=0;PeriodicCell(static_cast<ElementCell*>(b)->z,c,r);
      if(c==col&&r==row&&b->isEnabled()){b->setFocus();return;}
    }
}
void WinGeo::ShowElementCard(int z) {
  if(!elementCard||z<1||z>PERIODIC_Z_MAX)return;
  QString card=QString("<b style='font-size:11pt'>%1</b> &nbsp;Z=%2<br>%3<br><i>%4</i>")
    .arg(PeriodicSymbol(z,ELEMENT_SYMBOL)).arg(z).arg(TitleCase(PeriodicName(z,ELEMENT_NAME)))
    .arg(tr(PERIODIC_FAMILY_NAME[PeriodicFamily(z)]));
  if(z<=MAXATNUM)card+=QString("<br>%1 u · r<sub>cov</sub> %2 Å").arg(ELEMENT_MASS[z],0,'f',3).arg(BohrToAngstrom(ELEMENT_COV_R[z]),0,'f',2);
  else card+=tr("<br>Not supported by AGAVE");
  elementCard->setText(card);
}
void WinGeo::RefreshMarkers() {
  if(elementButtons.empty()||!markerMode)return;
  const int mode=markerMode->currentIndex();
  std::vector<int> count(PERIODIC_Z_MAX+1,0);
  if(mode==1)for(Atom *a:mol->atom)if(a&&a->atomic_number>=1&&a->atomic_number<=PERIODIC_Z_MAX)count[a->atomic_number]++;
  QString status;
  std::vector<bool> on(PERIODIC_Z_MAX+1,false);
  Species *found=0;
  const int wanted=mode==2?ELECTRON:(mode==3?PROTON:HYDROGEN);
  if(mode>=2&&agv->qm)for(Species *sp:agv->qm->species)if(sp&&int(sp->type)==wanted){found=sp;break;}
  if(mode==1){int n=0;for(int z=1;z<=PERIODIC_Z_MAX;z++)if(count[z]){on[z]=true;n++;}
    status=tr("Classical nuclei in the geometry: %1 element(s), %2 atom(s)").arg(n).arg(mol->Natom());}
  else if(mode==2){
    const QString basis=found?QString::fromLatin1(found->basisname).trimmed():QString();
    if(basis!=coverageBasis||basisCoverage.empty()){
      // Same rule as Set::ReadFile (D2K): "<c>-ELEMENT ..." line containing the basis name.
      coverageBasis=basis;basisCoverage.assign(PERIODIC_Z_MAX+1,false);
      ifstream lib(AgaveBasisLibraryPath());string line;const string name=basis.toStdString();
      while(!name.empty()&&getline(lib,line))
        if(line.size()>3&&line[1]=='-'&&line.find(name)!=string::npos)
          for(int z=1;z<=MAXATNUM;z++)if(line.find(string("-")+ELEMENT_NAME[z])==1){basisCoverage[z]=true;break;}
    }
    int n=0;for(int z=1;z<=PERIODIC_Z_MAX;z++)if(basisCoverage[z]){on[z]=true;n++;}
    status=basis.isEmpty()?tr("No ELECTRON basis selected"):
      (n?tr("ELECTRON basis %1 covers %2 element(s) in %3").arg(basis).arg(n).arg(AgaveBasisLibraryPath())
        :tr("ELECTRON basis %1: no element found in %2").arg(basis).arg(AgaveBasisLibraryPath()));
  }
  else if(mode==3){   // global PROTON model: explicit occupations
    const int n=found?found->TotalNumberOfParticles():0;
    on[1]=n>0;
    status=n>0?tr("PROTON: %1 quantum proton(s)").arg(n):tr("PROTON: no quantum protons");
  }
  else if(mode==4){   // geometry-centred HYDROGEN: selected H (Hartree product supplies the particles)
    int nh=0;for(Atom *a:mol->atom)if(a&&a->atomic_number==1)nh++;
    const int n=SelectedQuantumHydrogens(agv->sys->QuantumHydrogensMode(),nh);
    on[1]=n>0;
    status=n>0?tr("HYDROGEN: %1 selected quantum H (%2, %3)").arg(n)
                 .arg(agv->sys->QuantumHydrogensMode()).arg(agv->sys->HydrogenWavefunction())
              :tr("HYDROGEN: no quantum H selected");
  }
  for(QToolButton *b:elementButtons){
    ElementCell *c=static_cast<ElementCell*>(b);
    c->marked=on[c->z];c->badge=mode==1&&count[c->z]?QString::number(count[c->z]):QString();c->update();
  }
  markerStatus->setText(status);markerStatus->setVisible(mode!=0);
}
void WinGeo::PlaceAtom(double x,double y,double z,int anchor) {
  if(!editing_active){agv->Report("Atoms can only be inserted in Builder");return;}
  if(Busy())return;
  if(anchor>=0&&anchor<mol->Natom()) {
    Atom *a=mol->atom[anchor];double dx=x-a->x,dy=y-a->y,dz=z-a->z,d=sqrt(dx*dx+dy*dy+dz*dz);
    if(d<1e-8)return;
    double bond=ELEMENT_COV_R[default_element]+a->GetCovalentRadius();
    x=a->x+bond*dx/d;y=a->y+bond*dy/d;z=a->z+bond*dz/d;
  }
  for(Atom *a:mol->atom)if(std::hypot(std::hypot(a->x-x,a->y-y),a->z-z)<0.2) {
    agv->Report("Atom would overlap an existing atom");return;
  }
  RememberGeometry();GeometryChanged();mol->atom.push_back(new Atom(default_element,x,y,z));
  // Cartesian placement is authoritative; internal coordinates are derived.
  int n=mol->Natom()-1;
  Atom *added=mol->atom.back();added->ref_bond=n>0?(anchor>=0?anchor:0):0;
  added->ref_angle=n>1?(added->ref_bond==0?1:0):0;
  added->ref_dihedral=n>2?((added->ref_bond!=2&&added->ref_angle!=2)?2:1):0;
  if(n>0)mol->C2Z(n);
  Update();agv->viewer->SelectOnly(n);agv->viewer->Redraw();
}
void WinGeo::AddAtomStart( )
{
  if(!editing_active){agv->Report("Atoms can only be inserted in Builder");return;}
  if ( !use_default )
  {
    WinElement es(this,default_element);
    if(es.exec()!=QDialog::Accepted)return;
    default_element = es.GetSelectedElement();
  };
  Enabled( false );
  if ( mol->Natom() < 2 )
  {
    AddAtom( mol->Natom(),0, 0 );
  }
  else 
  {
    if ( mol->Natom() < 3 )
    {
      agv->Report( "Select one atom" ); 
    }
    else if ( mol->Natom() < 4 )
    {
      agv->Report( "Select two atoms" );
    }
    else
    {
      agv->Report( "Select three atoms" );  
    };
    Enabled( false );
    agv->status |= SFB;
    agv->SetCursor( "Selection" );
  };
}

void WinGeo::Update()
{
  int iatom;
  Atom *a;

  RefreshAxes();
  RefreshMarkers();   // classical counts follow the geometry

  disconnect( tw , SIGNAL( itemChanged(QTableWidgetItem*) ), 
             this , SLOT( Edited( QTableWidgetItem*) ));

  tw->setRowCount(mol->Natom());
  const bool cartesian=CCSET==Cartesians;
  // with atoms the columns keep their width and scroll: no coordinate is cut
  tw->horizontalHeader()->setSectionResizeMode(mol->Natom()?QHeaderView::ResizeToContents:QHeaderView::Stretch);
  tw->setHorizontalScrollBarPolicy(mol->Natom()?Qt::ScrollBarAsNeeded:Qt::ScrollBarAlwaysOff);   // Stretch rounds to a 1 px bar
  for(int column:{1,3,5})tw->setColumnHidden(column,cartesian);
  for(int column:{7,8})tw->setColumnHidden(column,true);   // never filled
  // alto segun los atomos (tope 20 filas) y centrada cuando sobra ancho
  const int shown=std::max(1,std::min(mol->Natom(),20));
  tw->setFixedHeight(tw->horizontalHeader()->sizeHint().height()+shown*std::max(24,tw->rowCount()?tw->rowHeight(0):0)+2*tw->frameWidth()+tw->horizontalScrollBar()->sizeHint().height());
  layout()->setAlignment(tw,mol->Natom()?Qt::AlignHCenter:Qt::Alignment());
  if(cartesian)tw->setHorizontalHeaderLabels({tr("Atom"),tr(""),bohr?tr("x (bohr)"):tr("x (Å)"),tr(""),bohr?tr("y (bohr)"):tr("y (Å)"),tr(""),bohr?tr("z (bohr)"):tr("z (Å)"),tr("e-Basis"),tr("Nuc-Basis"),QString::fromUtf8("✓")});
  else tw->setHorizontalHeaderLabels({tr("Atom"),tr("Ref"),bohr?"d (bohr)":QString::fromUtf8("d (Å)"),tr("Ref"),QString::fromUtf8("∠ (°)"),tr("Ref"),QString::fromUtf8("φ (°)"),tr("e-Basis"),tr("Nuc-Basis"),QString::fromUtf8("✓")});
  tw->horizontalHeaderItem(9)->setToolTip(tr("Visible"));   // a short title: coordinates fit 1366 px
  for ( iatom = 0 ; iatom < mol->Natom() ; iatom++ )
  {
    a = mol->GetAtom(iatom);
    QTableWidgetItem *visible=new QTableWidgetItem;
    visible->setFlags(Qt::ItemIsEnabled|Qt::ItemIsUserCheckable|Qt::ItemIsSelectable);
    visible->setCheckState(agv->viewer->AtomVisible(iatom)?Qt::Checked:Qt::Unchecked);
    tw->setItem(iatom,9,visible);
    if ( ! tw->item(iatom,0) )
    {
      tw->setItem(iatom,0, new QTableWidgetItem( " " ));
      tw->setItem(iatom,1, new QTableWidgetItem( " " ));
      tw->setItem(iatom,2, new QTableWidgetItem( " " ));
      tw->setItem(iatom,3, new QTableWidgetItem( " " ));
      tw->setItem(iatom,4, new QTableWidgetItem( " " ));
      tw->setItem(iatom,5, new QTableWidgetItem( " " ));
      tw->setItem(iatom,6, new QTableWidgetItem( " " ));
    }
    (tw->item(iatom,0))->setText(QString( a->label ));
    if (CCSET==ZMatrix) 
    {
      if ( iatom > 0 ) 
      {
        // Remember: users sees angstroms unless he asks otherwise, 
        // inside we have bohrs always
        (tw->item(iatom,1))->setText( QString::number( a->ref_bond+1 ) );
        if (bohr) (tw->item(iatom,2))->setText( QString::number( a->bond,'f',4 ) );
        else (tw->item(iatom,2))->setText( QString::number( BohrToAngstrom(a->bond),'f',4 ) );
        if ( iatom > 1 )
        {
          (tw->item(iatom,3))->setText( QString::number( a->ref_angle+1 ) );
          (tw->item(iatom,4))->setText( QString::number( a->angle,'f',4 ) );
          if ( iatom > 2 )
          {
            (tw->item(iatom,5))->setText(QString::number( a->ref_dihedral+1 ) );
            (tw->item(iatom,6))->setText(QString::number( a-> dihedral,'f',4 ) );
          }
          else
          {
            (tw->item( iatom , 5 ))->setText( " " ); 
            (tw->item( iatom , 6 ))->setText( " " );
          }
        }
        else
        {
          (tw->item( iatom , 3 ))->setText( " " ); 
          (tw->item( iatom , 4 ))->setText( " " );
          (tw->item( iatom , 5 ))->setText( " " );
          (tw->item( iatom , 6 ))->setText( " " );
        }
      }
      else
      {
        (tw->item( iatom , 1 ))->setText( " " ); 
        (tw->item( iatom , 2 ))->setText( " " );
        (tw->item( iatom , 3 ))->setText( " " );
        (tw->item( iatom , 4 ))->setText( " " );
        (tw->item( iatom , 5 ))->setText( " " );
        (tw->item( iatom , 6 ))->setText( " " );
      }
    }
    else
    { 
      (tw->item( iatom , 1 ))->setText( QString( "x" ) );
      (tw->item( iatom , 3 ))->setText( QString( "y" ) );
      (tw->item( iatom , 5 ))->setText( QString( "z" ) );
      // Remember: users sees angstroms unless he asks otherwise, 
      // inside we have bohrs always
      if (bohr) 
      {
        (tw->item( iatom , 2 ))->setText( QString::number( a->x,'f',4 ) );
        (tw->item( iatom , 4 ))->setText( QString::number( a->y,'f',4 ) );
        (tw->item( iatom , 6 ))->setText( QString::number( a->z,'f',4 ) );
      }
      else
      {
        (tw->item(iatom,2))->setText( QString::number( BohrToAngstrom(a->x),'f',4 ) );
        (tw->item(iatom,4))->setText( QString::number( BohrToAngstrom(a->y),'f',4 ) );
        (tw->item(iatom,6))->setText( QString::number( BohrToAngstrom(a->z),'f',4 ) );
      }
    }
  }

  connect( tw , SIGNAL( itemChanged(QTableWidgetItem*) ), 
           this , SLOT( Edited( QTableWidgetItem*) ));

  Enabled(true);
  ShowSelection();
  RefreshPalette();
}

void WinGeo::DeleteAtom()
{
  if(!editing_active){agv->Report("Atoms can only be deleted in Builder");return;}
  int natom = mol->Natom();
  if ( natom < 1 || Busy() ) return;
  std::set<int> gone;
  for(size_t i:agv->viewer->SelectedAtoms())if(int(i)<natom)gone.insert(int(i));
  const bool last=gone.empty();
  if(last)gone.insert(natom-1);
  RememberGeometry();
  std::vector<int> index(natom,-1);   // old -> new
  for(int i=0,n=0;i<natom;i++)if(!gone.count(i))index[i]=n++;
  const QStringList lost=RenumberAtomKeys(index);   // before the labels go
  if(last) mol->DeleteLastAtom();
  else {
    const auto moved=[&](int r){ return r>=0&&r<natom?index[r]:-1; };
    for(int i=0;i<natom;i++){
      Atom *a=mol->atom[i];const int n=index[i];if(n<0)continue;
      int b=moved(a->ref_bond),c=moved(a->ref_angle),d=moved(a->ref_dihedral);
      // a lost or repeated reference takes the first free earlier atom
      const auto fill=[n](int r,int x,int y){ if(r>=0&&r<n&&r!=x&&r!=y)return r; for(int j=0;j<n;j++)if(j!=x&&j!=y)return j; return 0; };
      b=fill(b,-1,-1);c=fill(c,b,-1);d=fill(d,b,c);
      a->ref_bond=b;a->ref_angle=c;a->ref_dihedral=d;
    }
    for(auto it=gone.rbegin();it!=gone.rend();++it)mol->DeleteAtom(*it);
    for(int i=1;i<mol->Natom();i++)mol->C2Z(i);
  }
  GeometryChanged();
  tw->setRowCount(0);
  if(agv->winqm)agv->winqm->winhydrogen->RefreshHydrogenCenters();
  Say(lost.isEmpty()?QString():tr("Removed with the deleted atom: %1. Undo restores it.").arg(lost.join(", ")));
  Update();agv->viewer->Redraw();Enabled( true );
}

void WinGeo::Enabled( bool enabled )
{
  setEnabled( enabled );
}

void WinGeo::Edited( QTableWidgetItem* item ) 
{
  if(!editing_active){Update();agv->Report("Geometry can only be edited in Builder");return;}
  int iatom=item->row(),col=item->column();
  if(iatom<0 || iatom>=mol->Natom())return;
  if(col==9) {
    if(item->checkState()==Qt::Checked)agv->viewer->hidden_atoms.erase(iatom);
    else agv->viewer->hidden_atoms.insert(iatom);
    agv->viewer->Redraw();return;
  }
  if(col==1||col==3||col==5||col>=7)return;
  RememberGeometry();
  QSignalBlocker blocked(tw);
  GeometryChanged();
  if(col==2||col==4||col==6)item->setText(item->text().replace(',','.'));   // coma decimal

  if ( col == 0 )
  {
    mol->atom[iatom]->SetSymbol( (item->text().toLatin1()).data() );
    item->setText( QString( ELEMENT_SYMBOL[mol->atom[iatom]->atomic_number] ) );
  }
  else if ( col == 1 )
  {
    item->setText( QString::number( mol->atom[iatom]->ref_bond+1 ) );
  }
  else if ( col == 2 )
  {
    if (CCSET==ZMatrix) 
    {
      if (bohr) mol->atom[iatom]->bond = item->text().toDouble();
      else mol->atom[iatom]->bond = AngstromToBohr( item->text().toDouble() );
      mol->Z2C(iatom);
    }
    else 
    {
      if (bohr) mol->atom[iatom]->x = item->text().toDouble();
      else mol->atom[iatom]->x = AngstromToBohr( item->text().toDouble() );
      mol->C2Z(iatom);
    }
  }
  else if ( col == 3 )
  {
    item->setText( QString::number( mol->atom[iatom]->ref_angle+1 ) );
  }
  else if ( col == 4 )
  {
    if (CCSET==ZMatrix) 
    {
      mol->atom[iatom]->angle = item->text().toDouble();
      mol->Z2C(iatom);
    }
    else 
    {
      if (bohr) mol->atom[iatom]->y = item->text().toDouble();
      else mol->atom[iatom]->y = AngstromToBohr( item->text().toDouble() );
      mol->C2Z(iatom);
    }
  }
  else if ( col == 5 )
  {
    item->setText( QString::number( mol->atom[iatom]->ref_dihedral+1 ) );
  }
  else if ( col == 6 )
  {
    if (CCSET==ZMatrix) 
    {
      mol->atom[iatom]->dihedral = item->text().toDouble();
      mol->Z2C(iatom);
    }
    else 
    {
      if (bohr) mol->atom[iatom]->z = item->text().toDouble();
      else mol->atom[iatom]->z = AngstromToBohr( item->text().toDouble() );
      mol->C2Z(iatom);
    }
  } 
  agv->viewer->Redraw();
}

void WinGeo::BuildGroup( const QString &s )
{
  if(!editing_active){agv->Report("Geometry can only be edited in Builder");return;}
  sprintf( gname , "%s", (s.toLatin1()).data() );
  if(mol->Natom()<3){agv->Report("Symmetry needs three distinct non-collinear reference atoms");return;}
  CancelSelection();agv->status|=SFPG;agv->SetCursor("Selection");
  agv->Report("Generate %s: select origin, axis atom, then plane atom; Esc cancels",gname);
}
/*

void WinGeo::AddGroupStart(const QString &s)
{
  bool hold;

  strcpy(group, (s.toLatin1()).data() );

  hold = use_default;
  use_default = true;

  AddAtomStart();

  use_default = hold;
}


void WinGeo::ChangeCoordinates()
{
  if (CCSET==Cartesians)
  {
    CCSET = ZMatrix;
  }
  else
  {
    CCSET = Cartesians;
  }
  Update();
}

void WinGeo::UseDefault()
{
  use_default =  (use_default ? false : true );
}

void WinGeo::FitDistance( void )
{
  agv->SetCursor( "Selection" );
  agv->status |= SFFV;
  agv->Report("Select two atoms");
}


void WinGeo::GoRIS(int n)
{
  //if (n!=100) return;

  double gr,r;

  // Initialize random number generator
  Random *random = new Random();

  gr = 0.0;
  int top = 0;
  while (top<1)
  {
    r = mol->GrowRIS( n , random);
    if (r>=0.0) 
    {
      cout << "Gyration radius = " << r <<endl;
      gr += r;
      top++;
    }
  }
  gr /= double(top);
  cout << "AVERAGE Gyration radius = " << gr <<endl;
  //return;
  Update();
  agv->viewer->Redraw();
}

void WinGeo::BuildTube(int n)
{
  int i,k,nc;
  double angle;
  double bond_length,h,l,r;

  nc = 9;
  bond_length = AngstromToBohr(1.3);

  h = bond_length*sin(M_PI/6.0);
  l = sqrt(4.0*(bond_length*bond_length-h*h));
  r = l/(2.0*sin(M_PI/nc));
  angle = 360.0/nc;
  
  Vector z(0.0,0.0,1.0);
  Vector pos(r,0.0,0.0);
  NATOM = 0;
  for (k=0;k<n;k++)
  {
    for (i=0;i<nc;i++)
    {
      ATOMNO[NATOM] = default_element;
      COORD[1][NATOM][0] = pos[0];
      COORD[1][NATOM][1] = pos[1];
      COORD[1][NATOM][2] = pos[2];
      pos.Rotate(z,angle);
      NATOM++;
    }
    angle /= 2.0;
    pos.Rotate(z,angle);
    angle *= 2.0;
    pos += Vector(0.0,0.0,h);
    for (i=0;i<nc;i++)
    {
      ATOMNO[NATOM] = default_element;
      COORD[1][NATOM][0] = pos[0];
      COORD[1][NATOM][1] = pos[1];
      COORD[1][NATOM][2] = pos[2];
      pos.Rotate(z,angle);
      NATOM++;
    }
    pos += Vector(0.0,0.0,bond_length);
  }
  center();
}
*/

int WinGeo::SGDrv(int* ref)
{
  Atom *a=mol->atom[ref[0]],*b=mol->atom[ref[1]],*c=mol->atom[ref[2]];
  double u[3]={b->x-a->x,b->y-a->y,b->z-a->z},v[3]={c->x-a->x,c->y-a->y,c->z-a->z};
  double cross[3]={u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
  double area=0,uu=0,vv=0;for(int k=0;k<3;k++){area+=cross[k]*cross[k];uu+=u[k]*u[k];vv+=v[k]*v[k];}
  if(uu*vv<1e-16||area<1e-10*uu*vv){CancelSelection();QMessageBox::warning(this,tr("Symmetry"),tr("References are collinear. Select three non-collinear atoms."));return 1;}
  RememberGeometry();
  int result=gname[0]=='s'?mol->SGBDrv(gname,ref):mol->PGBDrv(gname,ref);
  agv->viewer->Redraw();
  if(result || QMessageBox::question(this,tr("Symmetry preview"),
    tr("Generated %1 atoms for %2. Keep this geometry?").arg(mol->Natom()).arg(gname),
    QMessageBox::Yes|QMessageBox::No,QMessageBox::No)!=QMessageBox::Yes) {
    UndoGeometry();CancelSelection();return result;
  }
  GeometryChanged();CancelSelection();Update();return 0;
  /*
  if ( gname[0] == 's' )
  {
    return mol->SGBDrv(gname,ref);
  }
  else 
  {
    return mol->PGBDrv(gname,ref);
  };
  */
};

void WinGeo::ChangeUnits()
{
  if (bohr)
  {
    bohr = false;
  }
  else
  {
    bohr = true;
  }
  Update();
}

/*
// Reading from files is mediated by windows
// (File substitutes user, not window)
void WinGeo::Read(char* filename, char* fmt)
{
  if ( strcasecmp( fmt , "XYZ" ) == 0 ) mol->ReadXYZ(filename);
  else if ( strcasecmp( fmt , "ZMT" ) == 0 ) mol->ReadZMatrix(filename);
  Update(); 
  agv->viewer->Redraw();
}
*/


void WinGeo::SetupMeasurement( const QString &s )
{
  if ( s == "Distance" && mol->Natom() > 1 ) 
  {
    agv->SetCursor( "Selection" );
    agv->status |= SFRV;
    agv->Report("Select two atoms");
  }
  else if ( s == "Angle" && mol->Natom() > 2)
  {
    agv->SetCursor( "Selection" );
    agv->status |= SFAV;
    agv->Report("Select three atoms");
  }
  else if ( s == "Dihedral" && mol->Natom() > 3 )
  {
    agv->SetCursor( "Selection" );
    agv->status |= SFDV;
    agv->Report("Select four atoms");
  }
  else if ( s == "Clean" && agv->viewer ) 
  {
    agv->viewer->monitored_bonds.clear();
    agv->viewer->monitored_angles.clear();
    agv->viewer->monitored_dihedrals.clear();
    agv->viewer->Redraw();
  };
}

bool WinGeo::eventFilter(QObject* o,QEvent* e)
{
  if(e->type()==QEvent::MouseButtonRelease)ctrlClick=static_cast<QMouseEvent*>(e)->modifiers()&Qt::ControlModifier;
  return QWidget::eventFilter(o,e);
}
void WinGeo::Say(const QString& text) { if(geoStatus)geoStatus->setText(text); }

void WinGeo::FixSelection()
{
  const vector<size_t>& sel=agv->viewer->SelectedAtoms();
  if (sel.size()<2 || sel.size()>4) { Say(tr("Select 2, 3 or 4 atoms first (Ctrl+click).")); return; }
  if (agv->qm->scan->Active()) { Say(tr("A scan is running: stop it before changing its coordinates.")); return; }
  ScanAxis a; a.kind=ScanAxis::Kind(sel.size()); for (size_t i:sel) a.atoms.push_back(int(i));
  vector<double> x; string error;
  a.first=a.last=1; a.points=1;   // placeholder so Valid() can check the atom indices before anything reads them
  if (!a.Valid(mol->Natom(),error)) { Say(QString::fromStdString(error)); return; }
  for (Atom* at:mol->atom) { x.push_back(at->x); x.push_back(at->y); x.push_back(at->z); }
  double v;
  if (!a.Value(x,v)) { Say(tr("Those atoms do not define that coordinate.")); return; }
  a.first=a.last=v;
  if (!a.Valid(mol->Natom(),error)) { Say(QString::fromStdString(error)); return; }
  auto& axes=agv->qm->scan->axes;
  for (size_t i=0;i<axes.size();i++) if (axes[i].kind==a.kind && axes[i].atoms==a.atoms) { axes.erase(axes.begin()+i); break; }   // same coordinate: replace
  if (axes.size()>=2) { Say(tr("At most two fixed or scanned coordinates.")); return; }
  axes.push_back(a); agv->qm->scan->Reset(); RefreshAxes();
  Say(tr("%1 fixed at %2").arg(a.kind==ScanAxis::Distance?"d":(a.kind==ScanAxis::Angle?QString::fromUtf8("∠"):QString::fromUtf8("φ")))
      .arg(a.kind==ScanAxis::Distance?QString::number(BohrToAngstrom(v),'f',4)+QString::fromUtf8(" Å"):QString::number(RadianToDegree(v),'f',2)+QString::fromUtf8("°")));
}

void WinGeo::ScanSelection()
{
  const vector<size_t> sel=agv->viewer->SelectedAtoms();
  if (sel.size()<2 || sel.size()>4) { Say(tr("Select 2, 3 or 4 atoms first (Ctrl+click).")); return; }
  agv->winqm->winopt->ConfigureScan(sel);
  RefreshAxes();
}

void WinGeo::AddAtom( int na, int nb, int nc )
{
  if(!editing_active){agv->Report("Atoms can only be inserted in Builder");return;}
  double bond;

  if ( strncmp( group , "Atom", 4) == 0 )
  {
    if (na>0) bond = ELEMENT_COV_R[default_element] + 
                   ELEMENT_COV_R[mol->atom[na-1]->atomic_number];
    else bond = 0.0;
    RememberGeometry();
    GeometryChanged();
    mol->AddAtom( default_element, na - 1, nb - 1, nc - 1,
                         bond,109.467, 180.0);
  }
  else
  {
    //AddGroup(na-1,nb-1,nc-1);
    //strcpy( group , "Atom");
  }
  Update();
  agv->viewer->Redraw();
}

/*
void WinGeo::AddGroup( int n1, int n2, int n3 )
{
  int an,na,nb,nc;
  double bond;

  if ( strncmp(group,"--OH",4) == 0 ||
       strncmp(group,"--NH",4) == 0 ||
       strncmp(group,"--CH",4) == 0 ) 
  {   
    if ( strncmp(group,"--OH",4) == 0 ) an = 8;
    else if ( strncmp(group,"--NH",4) == 0 ) an = 7;
    else if ( strncmp(group,"--CH",4) == 0 ) an = 6;

    na = n1;
    nb = n2;
    nc = n3;
    mol->atom[na]->SetAtomicNumber( an );
    bond = ELEMENT_COV_R[an] + ELEMENT_COV_R[1];
    mol->AddAtom(1,na,nb,nc,bond,109.467,180.0);
    if ( strncmp(group,"--OH",4) != 0 ) 
    {
      mol->AddAtom(1,na,nb,nc,bond,109.467,300.0);
      if ( strncmp(group,"--CH",4) == 0 ) 
        mol->AddAtom(1,na,nb,nc,bond,109.467,60.0);
    }
  }
  else if ( strncmp(group,"File XYZ",8) == 0 || 
            strncmp(group,"File ZMT",8) == 0 )
  {
    cout << "LOADING OF FILE UNDER CONSTRUCTION"<<endl;
    char filename[MAXSTR];
    int iatom,patom;
    double angle,dihedral;

    patom = mol->Natom() - 1;

    Structure mol2 = Structure();

    if (!agv->GetFileName(filename))
      cout << "Unable to open file "<<endl;

    if ( strncmp(group,"File XYZ",8) == 0 ) mol2.ReadXYZ(filename);
    else if ( strncmp(group,"File ZMT",8) == 0 ) mol2.ReadZMatrix(filename);

    for (iatom=0;iatom<mol2.Natom();iatom++)
    {
      an = mol2.atom[iatom]->atomic_number;
      if (iatom==0)  
      {
        mol->atom[n1]->SetAtomicNumber( an );
      }
      else
      {
        na = patom + mol2.atom[iatom]->ref_bond;
        if (na==patom) na = n1;
        bond = mol2.atom[iatom]->bond;

        if (iatom<2)
        {
          nb = n2;
          angle = 109.467;
        }
        else
        {
          nb = patom + mol2.atom[iatom]->ref_angle;
          angle = mol2.atom[iatom]->angle;
        }
        if (nb==patom) nb = n1;

        if (iatom<3)
        {
          nc = n3;
          dihedral = 60.0 + 120.0*iatom;
        }
        else
        {
          nc = patom + mol2.atom[iatom]->ref_dihedral;
          dihedral = mol2.atom[iatom]->dihedral;
        }
        if (nc==patom) nc = n1;

        mol->AddAtom(an,na,nb,nc,bond,angle,dihedral);
      }
    }
  }
}
*/

void WinGeo::changeEvent(QEvent *e)
{
  if (e->type()==QEvent::StyleChange && drawMode)   // the theme switch: redraw the drawn icons
  {
    drawMode->setIcon(AtomDrawIcon(QColor::fromRgbF(ELEMENT_COLOR[default_element][0],ELEMENT_COLOR[default_element][1],ELEMENT_COLOR[default_element][2])));
    for (QToolButton *b:findChildren<QToolButton*>())
      if (b->property("lineIcon").isValid()) b->setIcon(LineIcon(b->property("lineIcon").toByteArray().constData()));
  }
  QWidget::changeEvent(e);
}

#endif
