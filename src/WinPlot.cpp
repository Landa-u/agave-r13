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
#include <QTabBar>
#include <math.h>
#include <Theme.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <limits>

#include <QtWidgets>

#include <Global.h>
#include <Grid.h>
#include <Parameter.h>
#include <Plotter.h>
#include <Agave.h>
#include <Atom.h>
#include <Surface.h>
#include <Basis.h>
#include <Species.h>
#include <Structure.h>
#include <System.h>
#include <Vector.h>
#include <Viewer.h>
#include <WinPlot.h>
#include <AutoView.h>
#include <Checkpoint.h>
#include <QM.h>
#include <SCF.h>
#include <WinGeo.h>
#include <sstream>
#include <GuiReflow.h>
#include <GuiCut.h>
#include <GuiInput.h>
#include <GuiFitTabs.h>
#include <GuiSection.h>
#include <QTimer>

using namespace std;

static bool MoleculeBox(System*,double,const double[3],const double[3][3],double[3],double[3]);
static void FrameLattice(const double[3],const double[3][3],const double[3],const double[3],double[12]);
static const double lab_origin[3]={0.0,0.0,0.0},lab_axes[3][3]={{1.0,0.0,0.0},{0.0,1.0,0.0},{0.0,0.0,1.0}};
static const char * const planenames[3]={"XY","XZ","YZ"};   // the PlaneAxis combo
static int PlaneNormal(int plane) { return 2-plane; }       // box axis 3, 2 or 1, from zero

static int IsoColumn(const QString &field,const QString &particle);
static bool PlanarType(const QString& type);

static QString FieldUnit(const QString &field)
{
  const char *unit="bohr⁻³";
  if (field.contains("POTENTIAL")) unit="Eh";
  else if (field.contains("KINETIC")) unit="Eh·bohr⁻³";
  else if (field.contains("WAVEFUNCTION")) unit="bohr⁻³ᐟ²";
  else if (field.contains("CHARGE")) unit="e·bohr⁻³";
  else if (field=="OPPOSITE SPIN CONTACT" || field=="PAIR DENSITY") unit="bohr⁻⁶";
  else if (field.startsWith("SOFTNESS")) unit="bohr⁻³·Eh⁻¹";
  else if (field.contains("RESPONSE")) return QObject::tr("per unit perturbation");
  return QString::fromUtf8(unit);
}

// valores de la capa de malla layer, normal al eje a de la caja; u corre primero
static vector<double> Slice(const Grid *g,const vector<double> &f,int a,int layer,int u,int v)
{
  vector<double> out;
  int c[3]; c[a]=layer;
  for (c[v]=0;c[v]<g->npoint[v+1];c[v]++)
    for (c[u]=0;c[u]<g->npoint[u+1];c[u]++) out.push_back(f[g->Index(c[0],c[1],c[2])]);
  return out;
}
static int CutU(int a) { return a==0 ? 1 : 0; }   // XY: x,y; XZ: x,z; YZ: y,z
static int CutV(int a) { return a==2 ? 1 : 2; }

// percentiles 2 y 98; con dos signos, simetrico para que cero quede al centro
static bool Percentiles(vector<double> v,double &lo,double &hi)
{
  v.erase(std::remove_if(v.begin(),v.end(),[](double x){ return !std::isfinite(x); }),v.end());
  if (v.empty()) return false;
  std::sort(v.begin(),v.end());
  lo=v[size_t(std::lround(0.02*(v.size()-1)))]; hi=v[size_t(std::lround(0.98*(v.size()-1)))];
  if (hi-lo<1e-6) { lo=v.front(); hi=v.back(); }   // las casillas tienen 10 decimales
  if (lo<0.0 && hi>0.0) { const double m=std::max(-lo,hi); lo=-m; hi=m; }
  return hi-lo>1e-6;
}

static int SpeciesForField(const QString &field,int fallback)
{
  if (field.startsWith("ELECTRON ",Qt::CaseInsensitive)) return ELECTRON;
  if (field.startsWith("PROTON ",Qt::CaseInsensitive)) return PROTON;
  if (field.startsWith("POSITRON ",Qt::CaseInsensitive)) return POSITRON;
  return fallback;
}

static bool Excited(const QString& field)
{ return field.compare("TRANSITION DENSITY",Qt::CaseInsensitive)==0 || field.compare("DIFFERENCE DENSITY",Qt::CaseInsensitive)==0; }
// campos con numero: orbital, funcion base o estado excitado
static bool Indexed(const QString& field)
{ return field.contains("ORBITAL",Qt::CaseInsensitive) || field.startsWith("GTO",Qt::CaseInsensitive) || Excited(field); }

static int ColourSpeciesForField(const QString &field,int fallback)
{
  if (field.compare("XC POTENTIAL",Qt::CaseInsensitive)==0 ||
      field.compare("EPC POTENTIAL ELECTRON",Qt::CaseInsensitive)==0)
    return ELECTRON;
  if (field.compare("EPC POTENTIAL PROTON",Qt::CaseInsensitive)==0)
    return PROTON;
  return SpeciesForField(field,fallback);
}

WinPlot::WinPlot( Agave *iagv , Viewer* view)
       : QWidget( 0 )
{
  agv = iagv;
  cut=0; cutClosed=false;

  viewer = view;
  plotter = viewer->plotter;

  // the combo stays as the model of the four "show as" buttons
  QComboBox* typeC = new QComboBox( this );
  typeSelector = typeC; typeC->setObjectName("PlotType"); typeC->hide();
  for ( int i = 0 ; i < NPLOT_TYPES ; i++ ) if ( i != CURVE ) typeC->addItem( typenames[i] );
  connect( typeC , SIGNAL( activated( const QString & ) ) , 
           plotter , SLOT( ChangeType( const QString & ) ) );

  QComboBox* styleC = new QComboBox( this );
  styleSelector = styleC; styleC->setObjectName("PlotStyle");
  for ( int i = 0 ; i < NPLOT_STYLES ; i++ )
  {
    styleC->addItem( tr(stylenames[i]) , QString(stylenames[i]) );
  }; 
  connect(styleC,QOverload<int>::of(&QComboBox::activated),this,[this,styleC](int i){ plotter->ChangeStyle(styleC->itemData(i).toString()); });

  endpointBox=new QComboBox(this); endpointBox->setObjectName("PlotEndpoint");
  endpointBox->addItems({tr("Final"),tr("Initial"),tr("Final − initial")});
  endpointBox->setToolTip(tr("Final − initial is drawn with Add layer: red positive, blue negative."));
  connect(endpointBox,SIGNAL(activated(int)),this,SLOT(SelectEndpoint(int)));

  QWidget *valBox = new QWidget(this);
  QVBoxLayout *valLayout = new QVBoxLayout(valBox); valLayout->setContentsMargins(0,0,0,0);
  const auto row=[valBox,valLayout](const QString &label){
    QWidget *w=new QWidget(valBox); Reflow *r=new Reflow(w); r->setContentsMargins(0,0,0,0); r->setSpacing(4);
    r->addWidget(new QLabel(label,w)); valLayout->addWidget(w); return r; };
  Reflow *range=row(tr("Range:")),*colours=row(tr("Palette:")),*steps=row(tr("Step:"));
  stepRow=steps->parentWidget();

  double valrange = 10000.0;

  cminS = new QDoubleSpinBox( valBox ); cminS->setObjectName("PlotMin");
  cminS->setRange( -valrange , valrange );
  cminS->setSingleStep( 0.01 );
  cminS->setDecimals( 10 );
  cminS->setValue( -1.0 );
  cminS->setToolTip(tr("Lower scalar value used by contours and the colour map."));
  connect( cminS , SIGNAL(valueChanged( double )), plotter , SLOT(ChangeContourMin( double )) );

  cmaxS = new QDoubleSpinBox( valBox ); cmaxS->setObjectName("PlotMax");
  cmaxS->setRange( -valrange , valrange );
  cmaxS->setSingleStep( 0.01 );
  cmaxS->setDecimals( 10 );
  cmaxS->setValue( 1.0 );
  cmaxS->setToolTip(tr("Upper scalar value used by contours and the colour map."));
  connect( cmaxS , SIGNAL(valueChanged( double )), plotter , SLOT(ChangeContourMax( double )) );

  cstepS = new QDoubleSpinBox( valBox ); cstepS->setObjectName("PlotStep");
  cstepS->setRange( 1.0e-12 , valrange );
  cstepS->setSingleStep( 0.001 );
  cstepS->setDecimals( 10 );
  cstepS->setValue( 0.1 );
  cstepS->setToolTip(tr("Spacing between contour levels; it must be positive."));
  steps->addWidget(cstepS);
  connect( cstepS , SIGNAL(valueChanged( double )), plotter , SLOT(ChangeContourStep( double )) );
  for (QDoubleSpinBox *box:{cminS,cmaxS,cstepS})
    connect(box,QOverload<double>::of(&QDoubleSpinBox::valueChanged),this,[this](double){ if (!scaleGuard) scaleOwner=FieldKey(); });

  scaleC=new QComboBox(valBox); scaleC->setObjectName("PlotScale");
  for(const char *name:normnames)scaleC->addItem(tr(name));
  scaleC->setToolTip(tr("Colour normalization only; it never changes the calculated field values."));
  connect(scaleC,QOverload<int>::of(&QComboBox::activated),this,[this](int){ChangeColourMap();});

  // Palette (contract 5.4), apart from the normalization: both belong to the layer.
  paletteC=new QComboBox(valBox); paletteC->setObjectName("PlotPalette");
  for(const char *name:palettenames)paletteC->addItem(tr(name));
  paletteC->setIconSize(QSize(48,12));
  paletteC->setToolTip(tr("Colores del mapa. Se aplica a la próxima capa y a la capa elegida, sin recalcular el campo. Solo importa cuando la capa se colorea por una escala (campos de mapa y de respuesta), no en isosuperficies de un solo color."));
  bandsC=new QComboBox(valBox); bandsC->setObjectName("PlotBands");
  bandsC->addItem(tr("Continuous"),0);
  for(int b:{5,10,20}) bandsC->addItem(tr("%1 bands").arg(b),b);
  bandsC->setToolTip(tr("Flat colour bands: each step of value is told apart by eye."));
  connect(bandsC,QOverload<int>::of(&QComboBox::activated),this,[this](int){ChangeColourMap();});
  colours->addWidget(paletteC); colours->addWidget(scaleC); colours->addWidget(bandsC);
  connect(paletteC,QOverload<int>::of(&QComboBox::activated),this,[this](int){ChangeColourMap();});
  for(int end=0;end<2;end++){
    customB[end]=new QToolButton(valBox);customB[end]->setObjectName(end?"PlotCustomHigh":"PlotCustomLow");
    customB[end]->setToolTip(end?tr("Colour of the upper end of the custom palette"):tr("Colour of the lower end of the custom palette"));
    customB[end]->setAccessibleName(end?tr("Custom palette, upper colour"):tr("Custom palette, lower colour"));
    colours->addWidget(customB[end]);
    connect(customB[end],&QToolButton::clicked,this,[this,end](){
      const double *now=plotter->cmap.custom[end];
      CustomColour(end,QColorDialog::getColor(QColor::fromRgbF(now[0],now[1],now[2]),this));
    });
  }

  LoadColourMap(plotter->cmap);
  QPushButton *pctB=new QPushButton(QString::fromUtf8("2–98 %"),valBox); pctB->setObjectName("PlotPercentiles");
  pctB->setToolTip(tr("MIN and MAX from the 2nd and 98th percentiles of the field."));
  connect(pctB,&QPushButton::clicked,this,[this](){ ApplyRange(true); });
  range->addWidget(pctB); range->addWidget(cminS); range->addWidget(cmaxS);

  // Light (contract 5.4): a view setting, never in the .agvchk; one gloss for every layer, the light follows the camera.
  QWidget *lightBox = new QWidget(this);
  QGridLayout *lightLayout = new QGridLayout(lightBox);
  struct Knob { const char *name,*label,*unit; int lo,hi,start; };
  static const Knob knob[3]={{"LightGloss","Gloss","%",0,100,0},{"LightAzimuth","Azimuth","°",-90,90,45},{"LightElevation","Elevation","°",-90,90,35}};
  QSlider *knobs[3];
  for(int k=0;k<3;k++){
    QSlider *s=new QSlider(Qt::Horizontal,lightBox);s->setObjectName(knob[k].name);s->setRange(knob[k].lo,knob[k].hi);s->setValue(knob[k].start);
    s->setAccessibleName(tr(knob[k].label));
    QLabel *v=new QLabel(QString::number(knob[k].start)+QString::fromUtf8(knob[k].unit),lightBox);v->setMinimumWidth(36);
    lightLayout->addWidget(new QLabel(tr(knob[k].label),lightBox),k,0);lightLayout->addWidget(s,k,1);lightLayout->addWidget(v,k,2);
    connect(s,&QSlider::valueChanged,this,[this,k,v](int x){
      v->setText(QString::number(x)+QString::fromUtf8(knob[k].unit));
      if(k==0)plotter->gloss=x/100.0;else(k==1?viewer->light_azimuth:viewer->light_elevation)=x;
      viewer->Redraw();
    });
    knobs[k]=s;
  }
  knobs[0]->setToolTip(tr("Specular gloss of every surface: 0 is matte, 100 shines like the atoms."));
  knobs[1]->setToolTip(tr("Light to the left (−90°) or right (+90°) of the line of sight; it turns with the camera."));
  knobs[2]->setToolTip(tr("Light below (−90°) or above (+90°) the line of sight; it turns with the camera."));
  QPushButton *lightReset=new QPushButton(tr("Reset"),lightBox);lightReset->setObjectName("LightReset");
  connect(lightReset,&QPushButton::clicked,this,[knobs](){for(int k=0;k<3;k++)knobs[k]->setValue(knob[k].start);});
  lightLayout->addWidget(lightReset,3,2);

  // Image (contract 5.6): PNG on white for LaTeX; a view setting, never in the .agvchk.
  QWidget *imageBox = new QWidget(this);
  QHBoxLayout *imageLayout = new QHBoxLayout(imageBox);
  imageScale=new QComboBox(imageBox);imageScale->setObjectName("ImageScale");imageScale->setAccessibleName(tr("Image scale"));
  imageScale->addItems({QString::fromUtf8("×1"),QString::fromUtf8("×2"),QString::fromUtf8("×4")});imageScale->setCurrentIndex(1);
  imageScale->setToolTip(tr("Resolución de la imagen: ×1 = los píxeles del visor, ×2 = el doble en cada lado (4 veces los píxeles), ×4 = cuádruple. Líneas y letras crecen con ella."));
  imageLegend=new QCheckBox(tr("Leyenda"),imageBox);imageLegend->setObjectName("ImageLegend");imageLegend->setChecked(true);
  imageLegend->setToolTip(tr("Fases e isovalor de la superficie y escala de color, con sus nombres."));
  QCheckBox *whiteBg=new QCheckBox(tr("Fondo blanco"),imageBox);whiteBg->setObjectName("WhiteBackground");
  whiteBg->setToolTip(tr("Muestra el espacio detrás de la molécula en blanco, para imágenes. Es solo de vista: no se guarda en el .agvchk."));
  connect(whiteBg,&QCheckBox::toggled,this,[this](bool on){viewer->SetWhiteBackground(on);viewer->Redraw();});
  QPushButton *imageSave=new QPushButton(tr("Guardar imagen…"),imageBox);imageSave->setObjectName("ImageSave");
  connect(imageSave,&QPushButton::clicked,this,&WinPlot::AskImage);
  imageLayout->addWidget(imageScale);imageLayout->addWidget(imageLegend);imageLayout->addWidget(whiteBg);imageLayout->addStretch(1);imageLayout->addWidget(imageSave);

  QWidget *orbBox = new QWidget(this);
  QGridLayout *orbLayout = new QGridLayout;

  // Selector row (contract 5.3): particle, channel and reference atom are filled and
  // shown by UpdateFieldControls with what the chosen field allows, nothing else.
  typea = 0;
  QComboBox *specBox = new QComboBox;
  speciesSelector=specBox; specBox->setObjectName("PlotParticle");
  speciesLabel=new QLabel(tr("Particle:"),orbBox);
  orbLayout->addWidget(speciesLabel,0,0);
  orbLayout->addWidget(specBox,0,1);
  connect(specBox,QOverload<int>::of(&QComboBox::activated),this,[this](int){
    ChangeSpecies(speciesSelector->currentText()); UpdateFieldControls(); });

  spina = -1;
  QComboBox *spinBox = new QComboBox;
  spinSelector=spinBox; spinBox->setObjectName("PlotChannel");
  spinBox->setToolTip(tr("For densities: Total, Alpha, Beta or Spin difference = rho_alpha-rho_beta. For orbitals: Alpha or Beta."));
  spinLabel=new QLabel(tr("Channel:"),orbBox);
  orbLayout->addWidget(spinLabel,0,2);
  orbLayout->addWidget(spinBox,0,3);
  connect(spinBox,QOverload<int>::of(&QComboBox::activated),this,[this](int){
    ChangeSpin(spinSelector->currentText()); UpdateFieldControls(); });

  // The two spin boxes hold the numbers the recipe saves; the lists beside them are what the user sees.
  orba = 0; wasOrbital = false;
  pairReference=new QSpinBox(orbBox);pairReference->setObjectName("PlotPairReference");pairReference->setMinimum(1);
  pairReference->setMaximum(100000);pairReference->hide();
  pairReferenceLabel=new QLabel(tr("Reference:"),orbBox);
  referenceList=new QComboBox(orbBox);referenceList->setObjectName("PlotReference");
  referenceList->setToolTip(tr("Fixes r1 at the selected atom for a conditional pair density or Fermi hole."));
  connect(pairReference,QOverload<int>::of(&QSpinBox::valueChanged),this,[this](int n){
    plotter->pair_reference_atom=n-1; if(n<=referenceList->count())referenceList->setCurrentIndex(n-1); });
  connect(referenceList,QOverload<int>::of(&QComboBox::activated),this,[this](int i){pairReference->setValue(i+1);});
  orbLayout->addWidget(pairReferenceLabel,0,4);
  orbLayout->addWidget(referenceList,0,5);
  QSpinBox *onS = new QSpinBox( orbBox ); orbitalSelector=onS; onS->setObjectName("PlotOrbital");
  onS->setRange( 1 , 1000 );
  onS->setSingleStep( 1 );
  onS->setValue( orba + 1 );
  orbitalLabel=new QLabel(tr("Orbital / function:"),orbBox);
  orbitalList=new QComboBox(orbBox);orbitalList->setObjectName("PlotOrbitalList");
  orbitalList->setToolTip(tr("Number, HOMO/LUMO, energy in hartree and occupation of each orbital of the chosen particle and channel."));
  orbLayout->addWidget(orbitalLabel,1,0);
  orbLayout->addWidget(orbitalList,1,1,1,5);
  orbLayout->addWidget(onS,1,1);
  connect(onS,QOverload<int>::of(&QSpinBox::valueChanged),this,[this](int n){
    ChangeOrbitalNumber(n); if(n<=orbitalList->count())orbitalList->setCurrentIndex(n-1); });
  connect(orbitalList,QOverload<int>::of(&QComboBox::activated),this,[this](int i){orbitalSelector->setValue(i+1);});

  meshS = new QDoubleSpinBox( orbBox ); meshS->setObjectName("PlotMesh");
  meshS->setRange( 0.01 , 10.0 );
  meshS->setSingleStep( 0.1 );
  meshS->setDecimals( 2 );
  // Preview mesh. Smaller values improve quality but grow as O(h^-3).
  meshS->setValue( 0.40 );
  meshS->setToolTip(tr("Spacing of the field grid, in bohr."));
  connect( meshS , SIGNAL(valueChanged( double )) ,
           this , SLOT( ChangeMesh( double ) ) );

  line_width = 2;
  point_size = 3;
  QSpinBox *lineS = new QSpinBox( orbBox ); lineS->setObjectName("PlotLine");
  lineS->setRange( 1 , 10 );
  lineS->setSingleStep( 1 );
  lineS->setValue( line_width );
  lineS->setToolTip(tr("Line width of meshes, contours and curves."));
  connect( lineS , SIGNAL(valueChanged( int )) ,
           this , SLOT( ChangeLineWidth( int ) ) );

  QSpinBox *psS = new QSpinBox( orbBox ); psS->setObjectName("PlotPoint");
  psS->setRange( 1 , 10 );
  psS->setSingleStep( 1 );
  psS->setValue( point_size );
  psS->setToolTip(tr("Point size of the Points style."));
  connect( psS , SIGNAL(valueChanged( int )) ,
           this , SLOT( ChangePointSize( int ) ) );

  fieldHelp=new QLabel(tr("Select a field to see its definition and valid controls."),orbBox);
  fieldHelp->setWordWrap(true);
  fieldHelp->setObjectName("FieldHelp"); fieldHelp->setStyleSheet("QLabel{padding:4px;}");
  orbLayout->addWidget(fieldHelp,3,0,1,6);
  endpointLabel=new QLabel(tr("State:"),orbBox);
  orbLayout->addWidget(endpointLabel,2,0); orbLayout->addWidget(endpointBox,2,1,1,3);
  noInitial=new QLabel(tr("This checkpoint has no initial state."),orbBox); noInitial->setObjectName("NoInitial"); noInitial->setStyleSheet(QString("color:%1;").arg(Theme::Color("amber",Theme::Light()).name()));
  noInitial->setWordWrap(true); noInitial->hide(); orbLayout->addWidget(noInitial,2,0,1,6);
  orbBox->setLayout( orbLayout );

  // Layer list (gate U3c-1a), above the selectors.
  layerBox = new QWidget(this); layerBox->setObjectName("LayerList");
  layerBox->setSizePolicy(QSizePolicy::Preferred,QSizePolicy::Fixed);   // rows at full height; the field list gives way
  QVBoxLayout *layerLayout = new QVBoxLayout(layerBox); layerLayout->setContentsMargins(0,0,0,0); layerLayout->setSpacing(4);
  QHBoxLayout *layerHead = new QHBoxLayout;
  QLabel *layerTitle = new QLabel(tr("LAYERS"),layerBox); layerTitle->setObjectName("SectionHeader");
  layerCount = new QLabel(layerBox); layerCount->setObjectName("LayerCount");
  layerClear = new QPushButton(tr("Clear all"),layerBox); layerClear->setObjectName("LayerClear"); layerClear->setProperty("compact",true);
  layerClear->setToolTip(tr("Remove every layer; the sampled fields stay cached."));
  connect(layerClear,&QPushButton::clicked,this,[this](){ plotter->Clear(); viewer->FitToScene(); });   // sin capas la cámara vuelve a la molécula, no a la caja de la capa anterior
  connect(plotter,&Plotter::Cleared,this,[this](){ layers.clear(); selectedLayer.clear(); frames.clear(); RefreshLayers(); RefreshFrames(); });
  layerHead->addWidget(layerTitle); layerHead->addWidget(layerCount); layerHead->addStretch(1); layerHead->addWidget(layerClear);
  layerLayout->addLayout(layerHead);
  framePane = new QWidget(layerBox); framePane->setObjectName("FramePane");
  QVBoxLayout *paneLayout = new QVBoxLayout(framePane); paneLayout->setContentsMargins(0,0,0,0);
  frameNone = new QLabel(framePane); frameNone->setObjectName("FrameNone"); frameNone->setWordWrap(true);
  paneLayout->addWidget(frameNone);
  frameRow = new QWidget(framePane); frameRow->setObjectName("LayerFrames");
  QHBoxLayout *frameLayout = new QHBoxLayout(frameRow); frameLayout->setContentsMargins(0,0,0,0); frameLayout->setSpacing(6);
  frameSlider = new QSlider(Qt::Horizontal,frameRow); frameSlider->setObjectName("LayerFrame"); frameSlider->setPageStep(1);
  frameSlider->setToolTip(tr("Frames kept at each update of this run; the last one is the current state."));
  frameSlider->setAccessibleName(tr("Frame"));
  frameLabel = new QLabel(frameRow); frameLabel->setObjectName("LayerFrameLabel");
  frameLayout->addWidget(frameSlider,1); frameLayout->addWidget(frameLabel);
  connect(frameSlider,&QSlider::valueChanged,this,&WinPlot::ShowFrame);
  paneLayout->addWidget(frameRow);
  layerLayout->addWidget(framePane);
  RefreshFrames();
  RefreshLayers();

  QVBoxLayout *mainLayout = new QVBoxLayout;
  mainLayout->addWidget( layerBox );
  const auto section=[this,mainLayout](const QString &title,bool open){
    GuiSection *q=new GuiSection(title,open,this); q->col->setContentsMargins(0,4,0,4); mainLayout->addWidget(q); return q; };
  // The names are the keys Surface::FieldKind reads.
  GuiSection *fields=section(tr("Fields"),true);
  fieldTabs=new FitTabs(fields->body); fieldTabs->setObjectName("FieldTabs"); fieldTabs->setUsesScrollButtons(true);
  fieldTabs->tabBar()->setStyleSheet("QTabBar::tab { padding:4px 5px; margin:0; min-width:0; }");
  fields->col->addWidget(fieldTabs);
  NewList({"GTO WAVEFUNCTION","GTO DENSITY","ORBITAL WAVEFUNCTION","ORBITAL DENSITY"},tr("Orbitals"));
  NewList({"PARTICLE DENSITY","SPIN DENSITY","OPPOSITE SPIN CONTACT","PAIR DENSITY","FERMI HOLE"},tr("Densities"));
  NewList({"WEIZSAECKER KINETIC DENSITY","PAULI KINETIC DENSITY","KINETIC ENERGY DENSITY"},tr("Kinetic"));
  NewList({"RESPONSE DENSITY","SPIN RESPONSE DENSITY","RESPONSE CHARGE DENSITY","INDUCED DENSITY","TRANSITION DENSITY","DIFFERENCE DENSITY",
           "FUKUI REMOVAL","FUKUI ADDITION","FUKUI AVERAGE","FUKUI DUAL",
           "SOFTNESS REMOVAL","SOFTNESS ADDITION","SOFTNESS AVERAGE"},tr("Response"));
  NewList({"XC POTENTIAL","EPC POTENTIAL ELECTRON","EPC POTENTIAL PROTON",
           "EXTERNAL POTENTIAL","COULOMB POTENTIAL","LOCAL KS POTENTIAL"},tr("Potentials"));
  connect(fieldTabs,&QTabWidget::currentChanged,this,&WinPlot::OpenTab);
  connect(fieldTabs,&QTabWidget::tabBarClicked,this,[this](int){ lostField.clear(); });
  QWidget *responseTab=fieldTabs->widget(RESPONSE_TAB);
  fukuiNote=new QLabel(tr("Compute Fukui (ADPT) first."),responseTab); fukuiNote->setObjectName("CritMod");
  fukuiNote->setWordWrap(true); static_cast<QVBoxLayout*>(responseTab->layout())->insertWidget(0,fukuiNote);
  fieldReasons=new QLabel(this); fieldReasons->setObjectName("FieldReasons"); fieldReasons->setWordWrap(true); fieldReasons->setEnabled(false);
  reasonsSlot=new QWidget(this); (new QVBoxLayout(reasonsSlot))->setContentsMargins(0,0,0,0);
  reasonsSlot->layout()->addWidget(fieldReasons); fields->col->addWidget( reasonsSlot );
  responseSummary=new QLabel(this); responseSummary->setObjectName("ResponseSummary"); responseSummary->setWordWrap(true);
  { QVBoxLayout *r=static_cast<QVBoxLayout*>(fieldTabs->widget(RESPONSE_TAB)->layout()); r->insertWidget(r->count()-1,responseSummary); }
  copyKeys=new QPushButton(tr("Copy ADPT keys"),this); copyKeys->setObjectName("ResponseCopyKeys");
  connect(copyKeys,&QPushButton::clicked,this,[]{ QApplication::clipboard()->setText("ADPT ON\nADPT_SPECIES ELECTRON\nADPT_SPIN ALPHA\nADPT_ORBITALS HOMO,LUMO\n"); });
  { QVBoxLayout *r=static_cast<QVBoxLayout*>(fieldTabs->widget(RESPONSE_TAB)->layout()); r->insertWidget(r->count()-1,copyKeys); }
  responseSummary->hide(); copyKeys->hide();
  section(tr("Parameters"),true)->col->addWidget( orbBox );

  GuiSection *shape=section(tr("Shape"),true);
  QWidget *viewBox=new QWidget(this);
  Reflow *viewRow=new Reflow(viewBox); viewRow->setContentsMargins(0,0,0,0); viewRow->setSpacing(4);
  QButtonGroup *views=new QButtonGroup(this);
  const struct { int type; const char *name,*text; } shown[4]={{ISO,"ViewSurface",QT_TR_NOOP("Surface")},
    {COLOURED_ISO,"ViewColoured",QT_TR_NOOP("Colour on density")},{COLOURED_PLANE,"ViewPlane",QT_TR_NOOP("Coloured plane")},
    {CONTOUR,"ViewContours",QT_TR_NOOP("Contours")}};
  for (const auto &s:shown)
  {
    QPushButton *b=new QPushButton(tr(s.text),viewBox); b->setObjectName(s.name); b->setCheckable(true);
    b->setToolTip(s.type==ISO?tr("A surface: the shape of the field."):
                  s.type==COLOURED_ISO?tr("The selected field supplies colour; PARTICLE DENSITY supplies geometry."):
                  tr("A colour or line map on a plane."));
    b->setSizePolicy(QSizePolicy::Minimum,QSizePolicy::Fixed);   // never narrower than its text
    views->addButton(b,typeSelector->findText(typenames[s.type])); viewRow->addWidget(b);
    connect(b,&QPushButton::clicked,this,[this,s](){
      typeSelector->setCurrentIndex(typeSelector->findText(typenames[s.type])); plotter->ChangeType(typenames[s.type]); });
  }
  shape->col->addWidget(viewBox);
  // resolucion y trazo, junto a la forma
  QWidget *drawBox=new QWidget(shape->body);
  Reflow *draw=new Reflow(drawBox); draw->setContentsMargins(0,0,0,0);
  const auto pair=[drawBox,draw](const QString &label,QWidget *w){
    QWidget *cell=new QWidget(drawBox); QHBoxLayout *h=new QHBoxLayout(cell); h->setContentsMargins(0,0,0,0);
    h->addWidget(new QLabel(label,cell)); h->addWidget(w,1); draw->addWidget(cell); };
  pair(tr("Grid:"),meshS); pair(tr("Style:"),styleSelector); pair(tr("Line:"),lineS); pair(tr("Point:"),psS);
  shape->col->addWidget(drawBox);
  QWidget *addBox=new QWidget(this);
  Reflow *addRow=new Reflow(addBox); addRow->setContentsMargins(0,0,0,0);
  const QIcon apply=style()->standardIcon(QStyle::SP_DialogApplyButton);
  QPushButton *plotB = new QPushButton(apply,tr("Add layer"),addBox);
  plotB->setObjectName("PlotBuild");
  plotB->setToolTip(tr("Draws the chosen field. It takes the place of the surface (or plane) of that particle."));
  connect( plotB, &QPushButton::clicked, this, &WinPlot::AddLayer);
  keepLayers=new QCheckBox(tr("keep the others"),addBox); keepLayers->setObjectName("PlotKeep");
  keepLayers->setToolTip(tr("Add without replacing the layer of that particle."));
  addRow->addWidget(plotB,0); addRow->addWidget(keepLayers);
  SetupIso(shape->col);
  QWidget *planeSlot=new QWidget(shape->body);   // the plane selectors, only for plane views
  QVBoxLayout *planeCol=new QVBoxLayout(planeSlot); planeCol->setContentsMargins(0,0,0,0);
  shape->col->addWidget(planeSlot); shape->col->addWidget(addBox);

  GuiSection *colour=section(tr("Colour"),true);
  colour->col->addWidget( valBox );
  QPushButton *colourB=new QPushButton(apply,tr("Apply"),colour->body); colourB->setObjectName("PlotApplyColour");
  colourB->setToolTip(tr("Draws the chosen field with these values."));
  connect(colourB,&QPushButton::clicked,this,&WinPlot::AddLayer);
  colour->col->addWidget(colourB,0,Qt::AlignLeft);

  GuiSection *response=section(tr("Dipole and polarizability"),false);
  muCheck=new QCheckBox(tr("Dipole moment (arrow from − to +)"),response->body); muCheck->setObjectName("ShowDipole");
  alphaCheck=new QCheckBox(tr("Polarizability (ellipsoid)"),response->body); alphaCheck->setObjectName("ShowPolar"); alphaCheck->setEnabled(false);
  alphaCheck->setToolTip(tr("Compute it first in ADPT, tab Polarizability."));
  momentsText=new QLabel(response->body); momentsText->setObjectName("MomentsText"); momentsText->setWordWrap(true);
  response->col->addWidget(muCheck); response->col->addWidget(alphaCheck); response->col->addWidget(momentsText);
  tdCheck=new QCheckBox(tr("Transition dipole of the excited state n (arrow)"),response->body); tdCheck->setObjectName("ShowTransitionDipole");
  tdCheck->setToolTip(tr("Polarization of the light that excites state n. Compute it in TD-DFT."));
  response->col->insertWidget(2,tdCheck);
  connect(tdCheck,&QCheckBox::toggled,this,[this](bool){ ShowMoments(); });
  connect(orbitalSelector,QOverload<int>::of(&QSpinBox::valueChanged),this,[this](int n){ if (Excited(CurrentField())) tdState=n; if (tdCheck->isChecked()) ShowMoments(); });
  for (QCheckBox *c:{muCheck,alphaCheck}) connect(c,&QCheckBox::toggled,this,[this](bool){ ShowMoments(); });

  GuiSection *light=section(tr("Light"),false);
  light->col->addWidget(lightBox);
  GuiSection *image=new GuiSection(tr("Image"),false,this);
  image->col->addWidget(imageBox);
  mainLayout->addWidget(image);

  // una isosuperficie de un solo color no usa MIN/MAX
  const auto dim=[this,valBox,views,colourB](int){
    const QString type=typeSelector->currentText();
    valBox->setEnabled(type!=typenames[ISO]); colourB->setEnabled(type!=typenames[ISO]);
    cstepS->setEnabled(type==typenames[CONTOUR]);
    stepRow->setVisible(type==typenames[CONTOUR]);
    if (QAbstractButton *b=views->button(typeSelector->currentIndex())) b->setChecked(true);
    RefreshIso(); };
  connect(typeSelector,QOverload<int>::of(&QComboBox::currentIndexChanged),this,dim);
  stepRow->setVisible(typeSelector->currentText()==typenames[CONTOUR]);

  for (QWidget *box:{imageBox,orbBox,valBox}) GuiReflow::Rewrap(box);   // gate 1366×768: two columns only when they fit
  SetupBox( mainLayout , planeCol );
  setLayout( mainLayout );
  setWindowTitle(tr( "Plot Controls" ));

  dim(0);
  fieldTabs->setCurrentIndex(0);
  OpenTab(0);
  RefreshFields();
}

void WinPlot::SetPolarizability(const double alpha[3][3])
{
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) viewer->moments.alpha[i][j]=0.5*(alpha[i][j]+alpha[j][i]);
  alphaSystem=agv->sys; alphaRevision=agv->sys->field_revision;
  alphaCheck->setEnabled(true); alphaCheck->setChecked(true); ShowMoments();
}

// mu = nucleos + particulas cuanticas, respecto al centro de las cargas nucleares
void WinPlot::ShowMoments()
{
  System *sys=agv->sys;
  QStringList text;
  viewer->moments.show_mu=viewer->moments.show_alpha=viewer->moments.show_td=false;
  if (alphaSystem && (alphaSystem!=sys || alphaRevision!=sys->field_revision))   // otro sistema o geometria: ya no vale
  { alphaSystem=0; const QSignalBlocker quiet(alphaCheck); alphaCheck->setChecked(false); alphaCheck->setEnabled(false); }
  if (tdCheck->isChecked() && agv->qm->setup && sys->mol && !sys->species.empty())
  {
    const ExcitedStates &e=sys->species[0]->excited;
    const int n=tdState-1;
    if (n>=0 && n<e.Count() && e.revision==sys->field_revision)
    {
      double longest=0.0,z=0.0,*o=viewer->moments.origin;
      for (const vector<double>& d:e.dipole) longest=std::max(longest,std::sqrt(d[0]*d[0]+d[1]*d[1]+d[2]*d[2]));
      o[0]=o[1]=o[2]=0.0;
      for (const Atom *a:sys->mol->atom) { z+=a->zeff; o[0]+=a->zeff*a->x; o[1]+=a->zeff*a->y; o[2]+=a->zeff*a->z; }
      for (int i=0;i<3;i++) { if (z>0.0) o[i]/=z; viewer->moments.td[i]=longest>0.0?e.dipole[n][i]/longest:0.0; }
      viewer->moments.show_td=longest>0.0;
      const std::vector<double> &d=e.dipole[n];
      text<<tr("Transition dipole of state %1 (a.u.): %2, %3, %4").arg(n+1).arg(d[0],0,'g',4).arg(d[1],0,'g',4).arg(d[2],0,'g',4);
    }
    else text<<tr("Compute the TD-DFT excitations first.");
  }
  if (agv->qm->setup && sys->mol && (muCheck->isChecked() || alphaCheck->isChecked()))
  {
    double origin[3]={0,0,0},mu[3]={0,0,0},z=0.0,charge=sys->TotalSystemCharge();
    for (const Atom *a:sys->mol->atom)
    { z+=a->zeff; origin[0]+=a->zeff*a->x; origin[1]+=a->zeff*a->y; origin[2]+=a->zeff*a->z;
      mu[0]+=a->zeff*a->x; mu[1]+=a->zeff*a->y; mu[2]+=a->zeff*a->z; }
    if (z>0.0) for (double& o:origin) o/=z;
    for (Species *sp:sys->species)
    {
      double d[3]; sp->EvaluateDipoleMatrices(); sp->Dipole(d);
      for (int k=0;k<3;k++) mu[k]+=d[k];
    }
    for (int k=0;k<3;k++) { mu[k]-=charge*origin[k]; viewer->moments.origin[k]=origin[k]; viewer->moments.mu[k]=mu[k]; }
    viewer->moments.show_mu=muCheck->isChecked();
    viewer->moments.show_alpha=alphaCheck->isChecked();
    if (muCheck->isChecked())
    {
      const double au=2.541746473;
      text<<tr("|μ| = %1 D  (x %2, y %3, z %4)").arg(au*std::sqrt(mu[0]*mu[0]+mu[1]*mu[1]+mu[2]*mu[2]),0,'f',4)
            .arg(au*mu[0],0,'f',4).arg(au*mu[1],0,'f',4).arg(au*mu[2],0,'f',4)
          <<tr("μ measures how far the centres of positive and negative charge are apart; the arrow points to the positive side.");
      if (std::fabs(charge)>1e-8) text<<tr("Charged system: μ depends on the origin, here the centre of the nuclear charges.");
    }
    if (alphaCheck->isChecked())
    {
      const auto& a=viewer->moments.alpha;
      text<<tr("α mean = %1 a.u.  (xx %2, yy %3, zz %4)").arg((a[0][0]+a[1][1]+a[2][2])/3.0,0,'f',3).arg(a[0][0],0,'f',3).arg(a[1][1],0,'f',3).arg(a[2][2],0,'f',3)
          <<tr("α says how easily an electric field deforms the charge: μ(E) = μ + αE. The ellipsoid is longer along the easier direction.");
    }
  }
  momentsText->setText(text.join("\n\n"));
  viewer->Redraw();
}

void WinPlot::SetupIso(QVBoxLayout *mainLayout)
{
  QWidget *host=new QWidget(this);
  Reflow *row=new Reflow(host); row->setContentsMargins(0,0,0,0); row->setSpacing(6);
  for (int k:{1,2,3,0})   // the electronic one at the right
  {
    static const char * const who[4]={"Electron","Proton","Hydrogen","Positron"};
    QWidget *c=new QWidget(host); c->setObjectName(QString("IsoColumn%1").arg(who[k])); c->setMinimumWidth(130);
    QVBoxLayout *v=new QVBoxLayout(c); v->setContentsMargins(0,0,0,0); v->setSpacing(2);
    QLabel *head=new QLabel(tr(who[k]),c); head->setObjectName("SectionHeader");
    isoName[k]=new QLabel(c); isoName[k]->setWordWrap(true); isoName[k]->setObjectName("MetricCaption");
    isoSlider[k]=new QSlider(Qt::Horizontal,c); isoSlider[k]->setObjectName(QString("IsoSlider%1").arg(who[k]));
    isoSlider[k]->setRange(0,800); isoSlider[k]->setAccessibleName(tr("Isovalue of %1").arg(tr(who[k])));
    isoSlider[k]->setToolTip(tr("Logarithmic scale, 1e-6 to 100. Moving it redraws the surface; signed fields use ±."));
    QDoubleSpinBox *box=new QDoubleSpinBox(c); isoBox[k]=box;
    box->setObjectName(k?QString("PlotIso%1").arg(who[k]):QString("PlotIsoPositive"));
    box->setRange(0.0,10000.0); box->setDecimals(6); box->setSingleStep(0.001); box->setValue(0.02);
    box->setKeyboardTracking(false);
    isoUnit[k]=new QLabel(c); isoUnit[k]->setObjectName("MetricCaption");
    v->addWidget(head); v->addWidget(isoName[k]); v->addWidget(isoSlider[k]); v->addWidget(box); v->addWidget(isoUnit[k]); v->addStretch(1);
    row->addWidget(c);
    connect(isoSlider[k],&QSlider::valueChanged,box,[box](int p){ box->setValue(std::pow(10.0,p/100.0-6.0)); });
    connect(box,QOverload<double>::of(&QDoubleSpinBox::valueChanged),this,[this,k](double x){
      if (isoGuard) return;
      if (k==IsoColumn(CurrentField(),speciesSelector->currentText())) isoOwner=FieldKey();
      if (!isoLayer[k].isEmpty()) SetLayerIso(isoLayer[k],x); });
  }
  mainLayout->addWidget(host);
}

void WinPlot::NewList( const QStringList &entries , const QString &name )
{
  QWidget *tab=new QWidget(fieldTabs);
  QListWidget *slListBox = new QListWidget(tab); slListBox->setObjectName(QString("PlotList%1").arg(listados.size()));
  for (const QString &key:entries)
  {
    QListWidgetItem *item=new QListWidgetItem(tr(key.toUtf8().constData()),slListBox);
    item->setData(Qt::UserRole,key); item->setToolTip(key);
  }
  QVBoxLayout *layout=new QVBoxLayout(tab);
  layout->addWidget( slListBox ); layout->addStretch(1);
  fieldTabs->addTab(tab,name);
  answers.push_back( false );
  listados.push_back( slListBox );
  connect(slListBox,&QListWidget::currentTextChanged,this,[this](const QString&){UpdateFieldControls();});
  connect(slListBox,&QListWidget::itemClicked,this,[this](QListWidgetItem*){lostField.clear();});
}

void WinPlot::OpenTab(int at)
{
  if (at<0 || at>=(int)listados.size()) return;
  page=at;
  FitList(at);
  if (listados.size()<5) return;   // still being built
  UpdateFieldControls();
  ShowReasons();
}

// the list is as tall as its rows
void WinPlot::FitList(int at)
{
  QListWidget *list=listados[at];
  int rows=0;
  for (int i=0;i<list->count();i++) rows+=!list->item(i)->isHidden();
  list->setFixedHeight(rows*std::max(1,list->sizeHintForRow(0))+2*list->frameWidth()+2);
}

static QString ItemKey(const QListWidgetItem *item) { return item->data(Qt::UserRole).toString(); }
static bool Usable(const QListWidgetItem *item) { return !item->isHidden() && (item->flags() & Qt::ItemIsEnabled); }

// ---- Fields and selectors (gate U3c-2) ----

static const int species_types[4]={ELECTRON,PROTON,HYDROGEN,POSITRON};
static const char * const species_names[4]={"Electron","Proton","Hydrogen","Positron"};

static int TypeOfParticle(const QString &name,int fallback)
{
  for(int i=0;i<4;i++)if(name.compare(species_names[i],Qt::CaseInsensitive)==0)return species_types[i];
  return fallback;
}

static int SpinOfChannel(const QString &name)
{
  if(name.startsWith("Alpha",Qt::CaseInsensitive))return ALPHA;
  if(name.startsWith("Beta",Qt::CaseInsensitive))return BETA;
  return name.startsWith("Spin",Qt::CaseInsensitive)?2:-1;
}

static bool PairField(const QString &field)
{ return field=="PAIR DENSITY" || field=="FERMI HOLE"; }

// The particle selector does not apply: the field is of the whole system or of a fixed species.
static bool GlobalField(const QString &field)
{ return field.contains("CHARGE DENSITY") || ColourSpeciesForField(field,-1)!=-1; }

// The channels a field has for one species type, in the order the selector lists them
// (the first is the default), cut to the ones Surface::Available accepts.
QStringList WinPlot::Channels(const QString &field,int type,QString *why) const
{
  QStringList out;
  System *sys=agv ? agv->sys : 0;
  if(field.isEmpty() || !sys){if(why)*why=tr("no system is loaded");return out;}
  type=ColourSpeciesForField(field,type);
  const int is=sys->FindSpeciesIndex(type);
  const bool open=is>=0 && sys->species[is] && sys->species[is]->ActiveSpinBlocks()==2;
  QStringList ask;
  if(field=="SPIN DENSITY" || field=="SPIN RESPONSE DENSITY")ask<<"Spin difference";
  else if(field.contains("ORBITAL"))ask=open?QStringList({"Alpha","Beta"}):QStringList("Alpha");
  else if((field=="XC POTENTIAL" || field=="LOCAL KS POTENTIAL") && open && type==ELECTRON)ask<<"Alpha"<<"Beta";
  else if((field=="PARTICLE DENSITY" || field=="RESPONSE DENSITY") && open)ask<<"Total"<<"Alpha"<<"Beta"<<"Spin difference";
  else ask<<"Total";   // one channel, or a field that does not read it
  for(const QString &channel:ask){
    Surface probe(sys,plotter->grid);
    snprintf(probe.name,sizeof(probe.name),"%s",field.toLatin1().constData());
    probe.species=is;probe.spin=SpinOfChannel(channel);
    std::string reason;
    if(probe.Available(&reason))out<<channel;
    else if(why)*why=tr(reason.c_str());
  }
  return out;
}

QStringList WinPlot::Particles(const QString &field,QString *why) const
{
  QStringList out;
  System *sys=agv ? agv->sys : 0;
  if(why)*why=sys && sys->mol && !sys->mol->atom.empty()   // molecula abierta sin scf
    ? tr("particle-density matrices are not available; prepare or run the SCF first") : tr("no system is loaded");
  for(int i=0;sys && i<4;i++)
    if(sys->FindSpeciesIndex(species_types[i])>=0 && !Channels(field,species_types[i],out.isEmpty()?why:0).isEmpty())
      out<<species_names[i];
  return out;
}

QString WinPlot::CurrentField() const
{
  if(page<0 || page>=(int)listados.size())return QString();
  const QListWidgetItem *item=listados[page]->currentItem();
  return item && Usable(item) ? ItemKey(item) : QString();
}

bool WinPlot::SelectField(const QString &name)
{
  for(size_t t=0;t<listados.size();t++)
    for(int i=0;i<listados[t]->count();i++){
      QListWidgetItem *item=listados[t]->item(i);
      if(ItemKey(item)!=name || !Usable(item))continue;
      fieldTabs->setCurrentIndex((int)t);listados[t]->setCurrentItem(item);
      UpdateFieldControls();
      return true;
    }
  return false;
}

// Called wherever the system may have changed: a checkpoint, the end of a run, a live
// update, a new geometry, and the pointer entering the dock. Cheap when nothing changed.
void WinPlot::RefreshFields()
{
  System *sys=agv ? agv->sys : 0;
  if (sys && muCheck && (muCheck->isChecked() || alphaCheck->isChecked() || tdCheck->isChecked())) ShowMoments();
  const bool initial=(agv && agv->qm && !agv->qm->results.initial_state.empty()) || endpointBox->currentIndex()!=0;
  endpointBox->setVisible(initial);endpointLabel->setVisible(initial);
  noInitial->setVisible(!initial && agv && agv->opened_file.endsWith(".agvchk",Qt::CaseInsensitive));
  vector<vector<bool> > can(listados.size());
  vector<QString> why(listados.size());
  QString state=QString("%1/%2").arg(quintptr(sys)).arg(sys ? sys->field_revision : 0);
  vector<QString> lines(listados.size());
  for(size_t t=0;t<listados.size();t++){
    QStringList order;QHash<QString,QStringList> missing;   // motivo -> campos
    for(int i=0;i<listados[t]->count();i++){
      QString reason;
      const QString key=ItemKey(listados[t]->item(i));
      can[t].push_back(!Particles(key,&reason).isEmpty());
      if(!can[t].back()){
        if(why[t].isEmpty())why[t]=reason;
        if(!missing.contains(reason))order<<reason;
        missing[reason]<<listados[t]->item(i)->text();   // as shown
      }
      state+=can[t].back()?'1':'0';
    }
    QStringList said;
    for(const QString &r:order)said<<QString("%1: %2.").arg(missing[r].join(", "),tr(r.toUtf8().constData()));
    lines[t]=said.join('\n');
    state+=lines[t];
  }
  const QString summary=DescribeResponse();
  state+=summary;
  if(state==fieldState)return;
  fieldState=state;
  responseSummary->setText(summary); responseSummary->setVisible(!summary.isEmpty());
  { bool none=!summary.isEmpty();
    for(size_t i=0;none && i<sys->species.size();i++)
      for(int k=0;k<3;k++) none=none && !sys->species[i]->response_status[k];
    copyKeys->setVisible(none && agv->qm->adft); }
  reasons=lines;

  const QString chosen=CurrentField();
  for(size_t t=0;t<listados.size();t++){
    QListWidgetItem *first=0;
    for(int i=0;i<listados[t]->count();i++){
      QListWidgetItem *item=listados[t]->item(i);
      // Fukui and softness stay in sight, dimmed; the rest hide if unavailable.
      const QString key=ItemKey(item);
      if(key.startsWith("FUKUI") || key.startsWith("SOFTNESS"))item->setFlags(can[t][i]?Qt::ItemIsEnabled|Qt::ItemIsSelectable:Qt::NoItemFlags);
      else item->setHidden(!can[t][i]);
      if(can[t][i] && !first)first=item;
    }
    // A chosen field that went away gives its place to the first of its question.
    if(listados[t]->currentItem() && !Usable(listados[t]->currentItem()))listados[t]->setCurrentItem(first);
    answers[t]=first!=0;
    fieldTabs->setTabToolTip((int)t,first?QString():tr("Nothing here can be computed yet: %1.").arg(why[t]));
    FitList((int)t);
  }
  bool fukui=false;
  for(size_t i=0;i<can[RESPONSE_TAB].size();i++)
    fukui=fukui || (can[RESPONSE_TAB][i] && ItemKey(listados[RESPONSE_TAB]->item((int)i)).startsWith("FUKUI"));
  fukuiNote->setVisible(!fukui);
  if(!chosen.isEmpty() && CurrentField()!=chosen)lostField=chosen;
  if(!lostField.isEmpty() && SelectField(lostField))lostField.clear();   // it is back, e.g. after the first cycles of a new SCF
  UpdateFieldControls();
  ShowReasons();
  RefreshLayers();   // which waiting layers can be built follows the same rule
}

// tabla "en este archivo": estado por campo y especie (hoja respuesta-campos)
QString WinPlot::DescribeResponse() const
{
  System *sys=agv ? agv->sys : 0;
  if(!sys || !agv->qm || !agv->qm->setup)return QString();
  const auto &set=agv->qm->results.settings;
  const bool old=!set.count("response_schema") && set.count("checkpoint_schema");
  const QString no=tr("– not computed"),unknown=tr("? no record");
  const auto say=[&](int status,bool field){
    if(status==1)return QString("<span style='color:%1'>").arg(Theme::Color("green",Theme::Light()).name())+tr("✓ certified")+"</span>";
    if(status==2)return QString("<span style='color:%1'>").arg(Theme::Color("red",Theme::Light()).name())+tr("✕ NOT CERTIFIED")+"</span>";
    return (field || old) ? unknown : no;
  };
  QString head="<tr><th></th>";
  QStringList rows({QString::fromUtf8("Fukui f⁻"),QString::fromUtf8("Fukui f⁺"),tr("Softness S"),tr("Response density")});
  for(size_t i=0;i<sys->species.size();i++){
    Species *sp=sys->species[i];
    const int *st=sp->response_status;
    head+="<th>&nbsp;"+tr(sp->type==ELECTRON?"Electron":sp->type==PROTON?"Proton":sp->type==POSITRON?"Positron":"Hydrogen")+"</th>";
    const QString cell[4]={say(st[0],sp->FUKUIL),say(st[1],sp->FUKUIR),
      sp->global_softness>0.0 && st[0]==1 && st[1]==1 ? say(1,true) : no,say(st[2],false)};
    for(int k=0;k<4;k++)rows[k]+="<td>&nbsp;"+cell[k]+"</td>";
  }
  QString text="<b>"+tr("Response fields")+"</b><table>"+head+"</tr>";
  for(const QString &r:rows)text+="<tr><td>"+r+"</td></tr>";
  text+="</table>";
  const auto from=set.find("response_fields");
  if(from!=set.end())text+=tr("Perturbation: ")+QString::fromStdString(from->second).toHtmlEscaped();
  return text;
}

// los de la pestaña abierta y los de las pestañas que no se pueden abrir
void WinPlot::ShowReasons()
{
  QStringList said;
  for(size_t t=0;t<reasons.size() && agv && agv->sys;t++)
    if(int(t)==page && !reasons[t].isEmpty())said<<reasons[t];
  fieldReasons->setText(said.isEmpty()?QString():tr("Not available:")+"\n"+said.join('\n'));
  fieldReasons->setVisible(!said.isEmpty());
}

static QIcon EyeIcon(bool open);

bool WinPlot::event(QEvent *e)
{
  // Not every calculation tells this window when it ends (response, Fukui): look when the user comes.
  if(e->type()==QEvent::Enter && isEnabled())RefreshFields();   // disabled: a worker thread owns the matrices
  if(e->type()==QEvent::StyleChange)   // the theme switch: the eyes are drawn in the theme grey
    for(QToolButton *eye:findChildren<QToolButton*>("LayerEye"))eye->setIcon(EyeIcon(eye->property("open").toBool()));
  return QWidget::event(e);
}

QString WinPlot::WhyNot(const PlotLayer &l) const
{
  bool listed=false;
  for(const QListWidget *list:listados)for(int i=0;i<list->count();i++)listed=listed || ItemKey(list->item(i))==l.field;
  if(!listed)return tr("unknown field");
  if(l.initial!=(endpointBox->currentIndex()==1))return tr("choose its State first");
  QString why;
  const int type=ColourSpeciesForField(l.field,TypeOfParticle(l.particle,typea));
  const QStringList channels=Channels(l.field,type,&why);
  if(channels.isEmpty())return why;
  if(!channels.contains(l.channel))return tr("the channel %1 does not exist for this field here").arg(l.channel);
  const int is=agv->sys->FindSpeciesIndex(type),spin=SpinOfChannel(l.channel);
  if(l.field.contains("ORBITAL",Qt::CaseInsensitive) && l.orbital>agv->sys->species[is]->nmo[spin])
    return tr("orbital %1 does not exist here").arg(l.orbital);
  if(l.field.startsWith("GTO",Qt::CaseInsensitive) && l.orbital>agv->sys->species[is]->basis->nco)
    return tr("basis function %1 does not exist here").arg(l.orbital);
  if(Excited(l.field) && l.orbital>agv->sys->species[is]->excited.Count())
    return tr("excited state %1 was not computed").arg(l.orbital);
  if(PairField(l.field.toUpper()) && (!agv->sys->mol || l.reference>agv->sys->mol->Natom()))
    return tr("reference atom %1 does not exist here").arg(l.reference);
  return QString();
}

QString WinPlot::DescribeFields() const
{
  QStringList pages;
  for(size_t t=0;t<listados.size();t++){
    QStringList shown;
    for(int i=0;i<listados[t]->count();i++)if(Usable(listados[t]->item(i)))shown<<ItemKey(listados[t]->item(i));
    pages<<QString("%1=%2:%3").arg(fieldTabs->tabText((int)t)).arg(int(answers[t])).arg(shown.join(','));
  }
  const auto combo=[](const QComboBox *c){
    QStringList items;for(int i=0;i<c->count();i++)items<<c->itemText(i);
    return QString("%1:%2@%3").arg(!c->isHidden()).arg(items.join(',')).arg(c->currentText());
  };
  return QString("tabs %1 | field %2 | particle %3 | channel %4 | reference %5 | orbital %6:%7@%8 | number %9:%10")
    .arg(pages.join(';')).arg(CurrentField().isEmpty()?"-":CurrentField()).arg(combo(speciesSelector)).arg(combo(spinSelector))
    .arg(combo(referenceList)).arg(!orbitalList->isHidden()).arg(orbitalList->count()).arg(orbitalList->currentText())
    .arg(!orbitalSelector->isHidden()).arg(orbitalSelector->value());
}

// Field -> particles it can be computed for -> channels of that particle -> orbitals of that channel.
void WinPlot::UpdateFieldControls()
{
  const QString field=CurrentField();
  System *sys=agv ? agv->sys : 0;
  const bool pair=PairField(field);
  const bool orbital=field.contains("ORBITAL"),gto=field.startsWith("GTO"),excited=Excited(field);
  const int wanted=tdState;
  const auto fill=[](QComboBox *box,const QStringList &items,bool keep){
    const QString was=box->currentText();
    QSignalBlocker quiet(box);
    box->clear();box->addItems(items);
    box->setCurrentIndex(keep ? std::max(0,(int)items.indexOf(was)) : 0);
  };

  int present=0;
  for(int i=0;sys && i<4;i++)present+=(sys->FindSpeciesIndex(species_types[i])>=0);
  fill(speciesSelector,Particles(field),true);
  ChangeSpecies(speciesSelector->currentText());
  const bool particle=!field.isEmpty() && !GlobalField(field) && present>1;
  speciesLabel->setVisible(particle);speciesSelector->setVisible(particle);

  fill(spinSelector,Channels(field,typea),!orbital || wasOrbital);   // entering an orbital field: Alpha
  ChangeSpin(spinSelector->currentText());
  spinLabel->setVisible(spinSelector->count()>1);spinSelector->setVisible(spinSelector->count()>1);

  QStringList atoms;
  for(int i=0;pair && sys && sys->mol && i<sys->mol->Natom();i++)
    atoms<<QString("%1%2").arg(QString(sys->mol->atom[i]->label).remove(QRegularExpression("\\d+$"))).arg(i+1);
  fill(referenceList,atoms,false);
  if(pair){
    pairReference->setMaximum(std::max(1,(int)atoms.size()));
    referenceList->setCurrentIndex(pairReference->value()-1);
  }
  pairReferenceLabel->setVisible(pair);referenceList->setVisible(pair);

  const int is=sys ? sys->FindSpeciesIndex(ColourSpeciesForField(field,typea)) : -1;
  Species *sp=is>=0 ? sys->species[is] : 0;
  QStringList orbitals;
  if(orbital && sp && (spina==ALPHA || spina==BETA) && spina<sp->nspin){
    const int n=sp->nmo[spina];
    int lumo=n;
    for(int i=0;i<n;i++)if(sp->oo[spina][i]<1e-8){lumo=i;break;}   // the rule of StaticAnalysis
    for(int i=0;i<n;i++){
      const char *role=i==lumo-1?"HOMO · ":i==lumo?"LUMO · ":i==lumo-2?"HOMO−1 · ":i==lumo+1?"LUMO+1 · ":"";
      orbitals<<QString::fromUtf8("%1 · %2%3 Eh · %4").arg(i+1).arg(QString::fromUtf8(role))
                .arg(sp->moe[spina][i],0,'f',6).arg(sp->oo[spina][i]*sp->SpinWeight(spina),0,'f',2);
    }
    // The number is kept across channels and particles while it exists; otherwise, and on entering, the HOMO.
    const int keep=(wasOrbital && orbitalSelector->value()<=n) ? orbitalSelector->value() : std::max(1,lumo);
    orbitalSelector->setMaximum(std::max(1,n));
    fill(orbitalList,orbitals,false);
    orbitalSelector->setValue(keep);orbitalList->setCurrentIndex(keep-1);
  }
  else{
    fill(orbitalList,orbitals,false);
    orbitalSelector->setMaximum(gto && sp && sp->basis ? std::max(1,sp->basis->nco)
                                : excited && sp ? std::max(1,sp->excited.Count()) : 1000);
    if(excited)orbitalSelector->setValue(wanted);
  }
  wasOrbital=orbital;
  orbitalLabel->setText(excited ? tr("Excited state n:") : tr("Orbital / function:"));
  orbitalLabel->setVisible(orbital || gto || excited);orbitalList->setVisible(orbital);orbitalSelector->setVisible(gto || excited);

  const bool indexed=orbital || gto;
  QString help;
  if(field=="OPPOSITE SPIN CONTACT")
    help=tr("Local alpha-beta contact: rho_alpha(r) rho_beta(r). It requires both spin channels of one fermionic species.");
  else if(field=="WEIZSAECKER KINETIC DENSITY")
    help=tr("Weizsaecker kinetic density: the contribution determined by the density gradient.");
  else if(field=="PAULI KINETIC DENSITY")
    help=tr("Pauli kinetic density: total kinetic density minus the Weizsaecker contribution; it requires a fermionic determinant.");
  else if(field=="KINETIC ENERGY DENSITY")
    help=tr("Spatial kinetic-energy density tau(r). The integrated kinetic energy is reported in Properties.");
  else if(field=="PAIR DENSITY")
    help=tr("Conditional two-particle probability: r1 is fixed at the selected atom and r2 is shown across the grid.");
  else if(field=="FERMI HOLE")
    help=tr("Conditional same-spin exchange depletion around the selected reference; it requires a fermionic species.");
  else if(field.contains("SPIN DENSITY"))
    help=tr("Spin density is rho_alpha(r) minus rho_beta(r).");
  else if(indexed)
    help=orbital?tr("Choose the orbital: the list gives its number, energy in hartree and occupation.")
                :tr("Choose the number of the basis function to plot.");
  else if(field=="PARTICLE DENSITY")
    help=tr("Choose Total, Alpha, Beta or the spin difference for the selected particle species.");
  else help=field.isEmpty()?tr("Select a field to see its definition and valid controls."):
                            tr("The selected particle and channel are used when this field supports them.");
  fieldHelp->setText(help);
  RefreshIso();
}

void WinPlot::ChangeMesh( double newval ) 
{ ChangeBox( newval ); }

static int IsoColumn(const QString &field,const QString &particle)
{
  if(GlobalField(field))return 0;
  for(int k=0;k<4;k++)if(particle.compare(species_names[k],Qt::CaseInsensitive)==0)return k;
  return 0;
}

double WinPlot::Iso() const
{ return std::fabs(isoBox[IsoColumn(CurrentField(),speciesSelector->currentText())]->value()); }

void WinPlot::ChangeLineWidth( int lw ) 
{ line_width = lw; }

void WinPlot::ChangePointSize( int ps ) 
{ point_size = ps; }

void WinPlot::SetupBox( QVBoxLayout *mainLayout , QVBoxLayout *planeCol )
{
  GuiSection *boxFold=new GuiSection(tr("Box"),false,this);
  QWidget *cube = new QWidget( boxFold->body );
  QVBoxLayout *cubeLayout = new QVBoxLayout;
  QHBoxLayout *marginRow = new QHBoxLayout;
  boxMargin = new QDoubleSpinBox( cube ); boxMargin->setObjectName("BoxMargin");
  boxMargin->setRange( 0.0 , 50.0 ); boxMargin->setValue( 4.0 ); boxMargin->setSuffix(tr(" bohr"));
  boxMargin->setToolTip(tr("Molecule + margin: the box holds the atoms and this margin on every side."));
  QSlider *marginSlider = new QSlider( Qt::Horizontal , cube ); marginSlider->setObjectName("BoxMarginSlider");
  marginSlider->setRange( 0 , 120 ); marginSlider->setValue( 40 ); marginSlider->setTracking(false); marginSlider->setAccessibleName(tr("Margin"));
  marginRow->addWidget( new QLabel(tr("Margin"),cube) ); marginRow->addWidget( marginSlider , 1 ); marginRow->addWidget( boxMargin );
  cubeLayout->addLayout( marginRow );
  boxInfo = new QLabel( cube ); boxInfo->setObjectName("BoxInfo"); boxInfo->setWordWrap(true);
  cubeLayout->addWidget( boxInfo );
  connect(marginSlider,&QSlider::valueChanged,this,[this](int v){ boxMargin->setValue(0.1*v); });
  connect(boxMargin,QOverload<double>::of(&QDoubleSpinBox::valueChanged),this,[this,marginSlider](double v){
    const QSignalBlocker quiet(marginSlider); marginSlider->setValue(int(std::lround(10.0*v))); AdjustBox(); });
  cube->setLayout( cubeLayout );
  boxFold->col->addWidget( cube );

  const double start[12] = {-5.0,-5.0,-5.0,5.0,-5.0,-5.0,
                            -5.0, 5.0,-5.0,-5.0,-5.0, 5.0};
  std::copy(start,start+12,lattice);

  // Plane (gate U3c-4b): XY, XZ or YZ of the frame of the box at one of its grid layers; the frame is the laboratory or three atoms.
  QWidget *plane = new QWidget( planeCol->parentWidget() );
  QGridLayout *planeLayout = new QGridLayout( plane );
  planeC = new QComboBox( plane ); planeC->setObjectName("PlaneAxis");
  for (const char *name:planenames) planeC->addItem( name );
  planeC->setToolTip(tr("The plane of Coloured Plane and Contours, normal to axis 3, 2 or 1 of the box. It moves the chosen layer and sets the next Plot."));
  planeSlider = new QSlider( Qt::Horizontal , plane ); planeSlider->setObjectName("PlaneSlider");
  planeSlider->setToolTip(tr("One grid layer per step; the outline of the plane shows in the viewer while the slider is held."));
  planePosS = new QDoubleSpinBox( plane ); planePosS->setObjectName("PlanePosition");
  planePosS->setRange( -100000.0 , 100000.0 ); planePosS->setDecimals( 3 ); planePosS->setSuffix(tr(" bohr")); planePosS->setKeyboardTracking(false);
  planePosS->setToolTip(tr("From the origin of the frame along the normal; it goes to the nearest grid layer inside the box."));
  frameC = new QComboBox( plane ); frameC->setObjectName("BoxFrame");
  frameC->addItems({tr("Laboratory axes"),tr("Three atoms")});
  frameC->setToolTip(tr("Three atoms: the box turns so that its axes 1 and 2 lie in their plane, with the origin at their centroid; every layer is computed again."));
  QHBoxLayout *atomsRow = new QHBoxLayout;
  for (int c=0;c<3;c++)
  {
    frameAtom[c] = new QComboBox( plane ); frameAtom[c]->setObjectName(QString("BoxFrameAtom%1").arg(c+1));
    connect(frameAtom[c],QOverload<int>::of(&QComboBox::activated),this,[this](int){ FrameChanged(); });
    atomsRow->addWidget( frameAtom[c] );
  }
  atomsRow->addStretch(1);
  planeLayout->addWidget( new QLabel(tr("Plane")) , 0 , 0 ); planeLayout->addWidget( planeC , 0 , 1 );
  planeLayout->addWidget( planePosS , 0 , 2 , 1 , 2 ); planeLayout->addWidget( planeSlider , 1 , 0 , 1 , 4 );
  planeLayout->addWidget( new QLabel(tr("Frame")) , 2 , 0 ); planeLayout->addWidget( frameC , 2 , 1 );
  planeLayout->addLayout( atomsRow , 2 , 2 , 1 , 2 );
  planeLayout->setColumnStretch( 2 , 1 ); planeLayout->setRowStretch( 3 , 1 );
  GuiReflow::Rewrap( plane );
  connect(planeC,QOverload<int>::of(&QComboBox::activated),this,[this](int p){ MovePlane(PlaneDefault(PlaneNormal(p))); });
  connect(planeSlider,&QSlider::valueChanged,this,[this](int k){
    double step; const double start=PlaneStart(PlaneNormal(planeC->currentIndex()),&step); MovePlane(start+k*step); });
  connect(planeSlider,&QSlider::sliderPressed,this,[this](){ plotter->plane_preview=true; viewer->Redraw(); });
  connect(planeSlider,&QSlider::sliderReleased,this,[this](){ plotter->plane_preview=false; viewer->Redraw(); });
  connect(planePosS,QOverload<double>::of(&QDoubleSpinBox::valueChanged),this,&WinPlot::MovePlane);
  connect(frameC,QOverload<int>::of(&QComboBox::activated),this,[this](int){ FrameChanged(); });
  planeCol->addWidget( plane );
  mainLayout->addWidget( boxFold );
  const auto planar=[this,planeCol](int){
    const QString type=typeSelector->currentText();
    planeCol->parentWidget()->setVisible(type==typenames[CONTOUR] || type==typenames[COLOURED_PLANE]); };
  connect(typeSelector,QOverload<int>::of(&QComboBox::currentIndexChanged),this,planar); planar(0);

  plotter->grid->SetLattice(lattice,meshS->value());
  ShowBoxInfo();
  FillFrameAtoms();
  planePos=PlaneDefault(2);
  ShowPlane();
}

void WinPlot::ChangeBox( double val )
{
  (void)val;
  plotter->grid->SetLattice(lattice,meshS->value());
  plotter->ClearFieldCache();
  StaleLayers();   // their sampled fields belong to the old box; a rebuilt GL list would read past them
  frames.clear(); RefreshFrames();   // and so do the frames
  ShowBoxInfo();
  ShowPlane();   // the plane keeps its position in bohr
}

void WinPlot::SetupPlot()
{
  RefreshFields();
  const QString st = CurrentField();
  if ( st.isEmpty() ) return;
  plotter->RequestPlot(st,ColourSpeciesForField(st,typea),spina,orba,Iso(),true);
  const int type=plotter->CurrentPlotType();
  Surface probe(agv->sys,plotter->grid);
  double lo,hi;
  if ((type==CONTOUR || type==COLOURED_ISO || type==COLOURED_PLANE) && scaleOwner!=FieldKey() &&
      SampleField(st,ColourSpeciesForField(st,typea),st.contains("SPIN DENSITY")?2:spina,probe) && FieldScale(probe,type,lo,hi))
    SetScale(lo,hi);
}

bool WinPlot::FieldScale(const Surface &probe,int type,double &lo,double &hi) const
{
  if (!probe.field || !probe.field->valid) return false;
  const vector<double> &f=probe.field->scalar;
  if (type==CONTOUR || type==COLOURED_PLANE)
  {
    const int a=plotter->plane_axis;
    if (Percentiles(Slice(plotter->grid,f,a,plotter->plane_point,CutU(a),CutV(a)),lo,hi)) return true;
  }
  if (Percentiles(f,lo,hi)) return true;
  lo=probe.Minimum(); hi=probe.Maximum();
  return hi>lo;
}

void WinPlot::SetIso(double positive,double negative)
{
  const bool was=isoGuard;
  isoGuard=true;   // set by the program: no redraw
  isoBox[IsoColumn(CurrentField(),speciesSelector->currentText())]->setValue(positive>0.0?positive:negative);
  isoGuard=was;
  if (!was) isoOwner=FieldKey();
}

// The channel of the selectors, or Total when the density lacks it here, as the Alpha of a restricted orbital.
int WinPlot::DensityChannel() const
{
  for(const QString& channel:Channels("PARTICLE DENSITY",typea))if(SpinOfChannel(channel)==spina)return spina;
  return -1;
}

void WinPlot::BuildPlot()
{
  const QString selectedField=CurrentField();
  if (selectedField.isEmpty())
  {
    if (agv) agv->Report("Select a scalar field before building a surface");
    return;
  }

  const int plotType=plotter->CurrentPlotType();
  ShowPlane();   // the grid layer of the plane of the selectors, in this box
  const bool mapped=(plotType==CONTOUR || plotType==COLOURED_ISO || plotType==COLOURED_PLANE);
  const bool empty=cmaxS->value()<=cminS->value();   // MIN >= MAX: there is no map to draw
  if ((mapped && (empty || scaleOwner!=FieldKey())) || (plotType==ISO && isoOwner!=FieldKey()))
  {   // MIN/MAX and ISO take the range of the field unless the user wrote them for it
    Surface probe(agv->sys,plotter->grid);
    const int spin=selectedField.contains("SPIN DENSITY") || selectedField.contains("SPIN RESPONSE") ? 2 : spina;
    if (SampleField(selectedField,ColourSpeciesForField(selectedField,typea),spin,probe) && probe.Maximum()>probe.Minimum())
    {
      double low,high;
      if (mapped && (empty || scaleOwner!=FieldKey()) && FieldScale(probe,plotType,low,high))
      {
        SetScale(low,high);
        if (empty && agv) agv->Report(tr("MIN >= MAX: the range of the field is used").toLocal8Bit().constData());
      }
      const double lo=probe.Minimum(),hi=probe.Maximum(),p=Iso();
      const bool draws=p>0.0 && ((p>=lo && p<=hi) || (-p>=lo && -p<=hi));
      AutoViewRange range;
      if (plotType==ISO && isoOwner!=FieldKey() && !draws && (range=SuggestView(probe.field->scalar,selectedField.contains("WAVEFUNCTION"))).valid)
      {   // the default 0.02 lies outside a potential's range: no surface at all
        isoGuard=true;SetIso(range.positive,range.negative);isoGuard=false;
        if (agv) agv->Report(tr("ISO set from the range of the field: +%1 / -%2").arg(range.positive).arg(range.negative).toLocal8Bit().constData());
      }
    }
  }
  const double positive_iso=Iso();   // one value for both phases
  const double negative_iso=positive_iso;
  if (mapped &&
      (cmaxS->value()<=cminS->value() || cstepS->value()<=0.0))
  {
    if (agv) agv->Report("Scalar map requires MAX > MIN and STEP > 0");
    return;
  }

  // Build adds a layer, or replaces the one of the same field, particle,
  // channel, orbital and type (contract 5.1). The sampled scalar fields remain
  // in Plotter::field_cache, so a new ISO remeshes without recomputing them.
  const int before=plotter->NSurf();

  if (plotType==COLOURED_ISO)
  {
    const int colorType=ColourSpeciesForField(selectedField,typea);
    const int shape=DensityChannel();   // any field colours the density of the particle (contract 5.4)
    double geometry_iso=positive_iso;   // iso+ puede ser de otro campo: si no cae en la densidad, de su rango
    { Surface dens(agv->sys,plotter->grid); AutoViewRange r;
      if (SampleField("PARTICLE DENSITY",typea,shape,dens) && !(geometry_iso>0.0 && geometry_iso>=dens.Minimum() && geometry_iso<=dens.Maximum()) &&
          (r=SuggestView(dens.field->scalar,false)).valid)
      { geometry_iso=r.positive; if (agv) agv->Report(tr("ISO of the density set from its range: +%1").arg(r.positive).toLocal8Bit().constData()); } }
    isoGuard=true;SetIso(geometry_iso,0);isoGuard=false;   // the layer keeps the value it draws
    plotter->RequestPlotWithColor("PARTICLE DENSITY",typea,shape,orba,geometry_iso,false,
                                  selectedField,colorType,spina,orba);
    if (shape==2 && negative_iso>0.0)
      plotter->RequestPlotWithColor("PARTICLE DENSITY",typea,shape,orba,-negative_iso,false,
                                    selectedField,colorType,spina,orba);
  }
  else if (plotType==COLOURED_PLANE)
  {
    const int colorType=ColourSpeciesForField(selectedField,typea);
    plotter->RequestPlotWithColor(selectedField,colorType,spina,orba,positive_iso,false,
                                  selectedField,colorType,spina,orba);
  }
  else
  {
    const int selectedType=ColourSpeciesForField(selectedField,typea);
    const bool nonnegative=(selectedField.contains("CONTACT") || selectedField=="PAIR DENSITY" || selectedField.contains("WEIZSAECKER") || selectedField=="KINETIC ENERGY DENSITY" || selectedField.compare("GTO DENSITY",Qt::CaseInsensitive)==0 ||
                            selectedField.compare("ORBITAL DENSITY",Qt::CaseInsensitive)==0 ||
                            (selectedField.compare("PARTICLE DENSITY",Qt::CaseInsensitive)==0 && spina!=2));
    const int selectedSpin=(selectedField.compare("SPIN DENSITY",Qt::CaseInsensitive)==0 ||
                            selectedField.compare("SPIN RESPONSE DENSITY",Qt::CaseInsensitive)==0) ? 2 : spina;
    if(positive_iso>0.0 || plotType==CONTOUR)plotter->RequestPlot(selectedField,selectedType,selectedSpin,orba,positive_iso,false);   // las curvas de nivel no usan ISO
    if (plotType==ISO && !nonnegative && negative_iso>0.0)
      plotter->RequestPlot(selectedField,selectedType,selectedSpin,orba,-negative_iso,false);
  }
  AdoptLayer(before,Recipe());
}

void WinPlot::AddLayer()
{
  const bool first=plotter->NSurf()==0;
  builtKey.clear();
  if (endpointBox->currentIndex()==2) PlotDifference(); else BuildPlot();
  const int at=LayerAt(builtKey);
  if (at<0) return;
  if (!keepLayers->isChecked())
  {   // surface replaces surface and plane replaces plane, per particle
    const PlotLayer made=layers[at];
    vector<QString> old;
    for (const PlotLayer &l:layers)
      if (l.key!=made.key && PlanarType(l.type)==PlanarType(made.type) &&
          IsoColumn(l.field,l.particle)==IsoColumn(made.field,made.particle)) old.push_back(l.key);
    for (const QString &key:old) RemoveLayer(key);
    selectedLayer=made.key; RefreshLayers();
  }
  SeeThrough(builtKey);
  if (first) viewer->FitToScene();   // the first layer brings its box in; later ones leave the camera
}

// con proton o hidrogeno dentro, la capa electronica opaca pasa a vidrio
void WinPlot::SeeThrough(const QString &added)
{
  const int at=LayerAt(added);
  if (at<0) return;
  const int mine=IsoColumn(layers[at].field,layers[at].particle);
  bool changed=false;
  for (PlotLayer &outer:layers)
  {
    if (outer.type!=typenames[ISO] || IsoColumn(outer.field,outer.particle)!=0 || outer.opacity<100) continue;
    bool inside=false;
    for (const PlotLayer &l:layers)
    {
      const int k=IsoColumn(l.field,l.particle);
      if (l.type==typenames[ISO] && (k==1 || k==2) && (mine==0 ? outer.key==added : mine==k)) inside=true;
    }
    if (inside) { outer.opacity=45; PaintLayer(outer); changed=true; }
  }
  if (changed) RefreshLayers();
}

bool WinPlot::NuclearLayer(const std::string &key) const
{
  const int at=LayerAt(QString::fromStdString(key));
  if (at<0 || layers[at].type!=typenames[ISO]) return false;
  const int k=IsoColumn(layers[at].field,layers[at].particle);
  return k==1 || k==2;
}

const PlotLayer* WinPlot::IsoLayer(int k) const
{
  const PlotLayer *found=0;
  for (const PlotLayer &l:layers)
  {
    if ((l.type!=typenames[ISO] && l.type!=typenames[COLOURED_ISO]) || !l.visible || l.pending || !l.replay ||
        IsoColumn(l.field,l.particle)!=k) continue;
    if (l.key==selectedLayer) return &l;
    found=&l;
  }
  return found;
}

void WinPlot::RefreshIso()
{
  if (!isoColumn[0])   // the columns are looked up once built
  {
    for (int k=0;k<4;k++) isoColumn[k]=findChild<QWidget*>(QString("IsoColumn%1").arg(species_names[k]));
    if (!isoColumn[0]) return;
  }
  System *sys=agv?agv->sys:0;
  const QString field=CurrentField();
  const int mine=IsoColumn(field,speciesSelector->currentText());
  const Grid *g=plotter->grid;
  const bool live=double(g->npoint[1])*g->npoint[2]*g->npoint[3]<=2.0e6;   // large grids: redraw on release
  for (int k=0;k<4;k++)
  {
    isoColumn[k]->setVisible(k==0 || (sys && sys->FindSpeciesIndex(species_types[k])>=0));
    const PlotLayer *l=IsoLayer(k);
    isoLayer[k]=l?l->key:QString();
    isoSlider[k]->setEnabled(l!=0); isoSlider[k]->setTracking(live);
    isoBox[k]->setEnabled(l || k==0 || k==mine);
    const QString of=l ? (l->type==typenames[COLOURED_ISO]?QString("PARTICLE DENSITY"):l->field)
                       : (k==mine?(typeSelector->currentText()==typenames[COLOURED_ISO]?QString("PARTICLE DENSITY"):field):QString());
    isoName[k]->setText(!of.isEmpty()?tr(of.toUtf8().constData()):
                        k?tr("No layer: choose Particle %1 and Add layer.").arg(tr(species_names[k])):QString());
    isoUnit[k]->setText(of.isEmpty()?QString():"("+FieldUnit(of)+")");
    if (l)
    {
      const double x=l->iso>0.0?l->iso:l->negative_iso;
      const bool was=isoGuard; isoGuard=true; isoBox[k]->setValue(x); isoGuard=was;
    }
    if (!isoSlider[k]->isSliderDown())
    {
      const QSignalBlocker quiet(isoSlider[k]);
      const double x=isoBox[k]->value();
      isoSlider[k]->setValue(x>0.0?int(std::lround((std::log10(x)+6.0)*100.0)):0);
    }
  }
}

// the layer goes to the selectors, is built with the new value, and they come back
void WinPlot::SetLayerIso(const QString &key,double x)
{
  const int at=LayerAt(key);
  if (at<0 || redrawing || x<=0.0) return;
  const bool old_frame=frameSlider->value()<(int)frames.size()-1;
  if (old_frame || layers[at].initial!=(endpointBox->currentIndex()==1))
  {   // old frame or unloaded state: remesh the field the surfaces hold
    layers[at].iso=layers[at].negative_iso=x;
    plotter->SetIsoValue(layers[at].key.toStdString(),x);
    RefreshLayers(); viewer->Redraw(); return;
  }
  const bool had=HasSelectedField();
  const PlotLayer now=had?Recipe():PlotLayer(),layer=layers[at];
  const QString chosen=selectedLayer,scale=scaleOwner,iso=isoOwner;
  redrawing=true;
  if (LoadSelectors(layer))
  {
    isoGuard=true; SetIso(x,0); isoGuard=false;
    isoOwner=FieldKey();
    BuildPlot();
  }
  if (had) LoadSelectors(now);
  scaleOwner=scale; isoOwner=iso;   // a temporary load owns nothing
  selectedLayer=chosen; redrawing=false;
  RefreshLayers();
}

// ---- Rendering layers (gate U3c-1a) ----



static bool MappedType(const QString& type)   // coloured by the scale, not by the layer colour
{ return type!=typenames[ISO] && type!=typenames[CURVE]; }

static bool PlanarType(const QString& type)
{ return type==typenames[CONTOUR] || type==typenames[COLOURED_PLANE]; }

static QString PlaneText(const PlotLayer& l)
{ return QString("%1 %2 bohr").arg(planenames[l.plane]).arg(l.plane_pos,0,'f',2); }

static QString LayerKey(const PlotLayer& l)
{
  QStringList key({l.field.toUpper(),GlobalField(l.field.toUpper())?QString():l.particle,l.channel,
                   Indexed(l.field)?QString::number(l.orbital):QString(),l.type});
  if(l.initial)key<<"initial";
  if(PlanarType(l.type))key<<QString("%1@%2").arg(planenames[l.plane]).arg(l.plane_pos,0,'f',3);   // Contours at two heights are two layers
  return key.join('|');
}

static QString LayerLabel(const PlotLayer& l)
{
  const QString shown=QObject::tr(l.field.toUpper().toUtf8().constData());
  QString field=shown;
  if(shown==shown.toUpper()){field=shown.toLower();if(!field.isEmpty())field[0]=field[0].toUpper();}
  for(const char* acronym:{"GTO","XC","EPC","KS"})
    field.replace(QRegularExpression(QString("\\b%1\\b").arg(acronym),QRegularExpression::CaseInsensitiveOption),acronym);
  QStringList parts(field);
  if(!GlobalField(l.field.toUpper()))parts<<QObject::tr(l.particle.toUtf8().constData());
  parts<<QObject::tr(l.channel.toUtf8().constData());
  if(Indexed(l.field))parts<<QString::number(l.orbital);
  if(l.type!=typenames[ISO])parts<<QObject::tr(l.type.toUtf8().constData());
  if(PlanarType(l.type))parts<<PlaneText(l);
  if(l.initial)parts<<QObject::tr("initial");
  return (l.replay?QString():QObject::tr("Final − initial: "))+parts.join(QString::fromUtf8(" · "));
}

// Recipe line of the .agvchk: 29 tab-separated cells; the 19 of before gate U3c-3a and the 27 of before U3c-4b still load.
static QString EncodeLayer(const PlotLayer& l)
{
  QStringList f={l.field,l.particle,l.channel,l.type,l.style,QString::number(l.orbital),QString::number(l.reference),
                 QString::number(l.iso,'g',12),QString::number(l.negative_iso,'g',12),QString::number(l.opacity)};
  for(int p=0;p<2;p++)for(int k=0;k<3;k++)f<<QString::number(l.color[p][k],'g',6);
  for(int k=0;k<3;k++)f<<QString::number(l.scale[k],'g',12);
  f<<QString::number(l.cmap.palette)<<QString::number(l.cmap.norm);
  for(int e=0;e<2;e++)for(int k=0;k<3;k++)f<<QString::number(l.cmap.custom[e][k],'g',6);
  f<<QString::number(l.plane)<<QString::number(l.plane_pos,'g',12);
  if(l.cmap.bands>1)f<<QString::number(l.cmap.bands);
  return f.join('\t');
}

// The .agvchk may come from anywhere: every cell is checked; the selectors check the names.
static bool DecodeLayer(const QString& line,PlotLayer& l)
{
  const QStringList f=line.split('\t');
  if(f.size()!=19 && f.size()!=27 && f.size()!=29 && f.size()!=30)return false;
  bool ok[14];
  l.field=f[0].toUpper();l.particle=f[1];l.channel=f[2];l.type=f[3];l.style=f[4];
  l.orbital=f[5].toInt(&ok[0]);l.reference=f[6].toInt(&ok[1]);
  l.iso=f[7].toDouble(&ok[2]);l.negative_iso=f[8].toDouble(&ok[3]);l.opacity=f[9].toInt(&ok[4]);
  for(int p=0;p<2;p++){
    for(int k=0;k<3;k++)l.color[p][k]=f[10+3*p+k].toDouble(&ok[5+3*p+k]);
    const bool absent=l.color[p][0]==-1.0 && l.color[p][1]==-1.0 && l.color[p][2]==-1.0;
    for(int k=0;k<3;k++)if(!absent && !(l.color[p][k]>=0.0 && l.color[p][k]<=1.0))ok[5+3*p+k]=false;   // also refuses nan
  }
  for(int k=0;k<3;k++)l.scale[k]=f[16+k].toDouble(&ok[11+k]);
  for(bool good:ok)if(!good)return false;
  l.cmap=ColourMap();   // 19 cells: Thermal and linear, the one map there was
  if(f.size()>=27){
    bool fine,all=true;
    l.cmap.palette=f[19].toInt(&fine);all&=fine;l.cmap.norm=f[20].toInt(&fine);all&=fine;
    for(int e=0;e<2;e++)for(int k=0;k<3;k++){
      double& v=l.cmap.custom[e][k];v=f[21+3*e+k].toDouble(&fine);all&=fine && v>=0.0 && v<=1.0;   // also refuses nan
    }
    if(!all || l.cmap.palette<0 || l.cmap.palette>=NPALETTES || l.cmap.norm<0 || l.cmap.norm>2)return false;
  }
  if(f.size()==30){ l.cmap.bands=f[29].toInt(); if(l.cmap.bands<2 || l.cmap.bands>100)return false; }
  l.autoscale=false;
  l.plane=0;l.plane_pos=std::nan("");   // older: XY through the centre of the box
  if(f.size()==29){
    bool fine,also;
    l.plane=f[27].toInt(&fine);l.plane_pos=f[28].toDouble(&also);
    if(!fine || !also || l.plane<0 || l.plane>2 || !(std::fabs(l.plane_pos)<=1e5))return false;   // also refuses nan
  }
  if(l.field.isEmpty() || l.orbital<1 || l.reference<1 || !(l.iso>=0.0 && l.iso<1e4) ||
     !(l.negative_iso>=0.0 && l.negative_iso<1e4) || l.opacity<5 || l.opacity>100 ||
     !(std::fabs(l.scale[0])<1e4 && std::fabs(l.scale[1])<1e4 && l.scale[1]>l.scale[0] && l.scale[2]>0.0 && l.scale[2]<1e4))return false;
  l.visible=false;l.pending=true;l.replay=true;l.key=LayerKey(l);
  return true;
}

// a layer name never cut: painted in as many lines as its width needs
class LayerNameButton : public QPushButton
{
  public:
    using QPushButton::QPushButton;
  private:
    QString Wrapped() const
    {
      QString done,line;
      for (const QString &word:text().split(' '))
      {
        const QString longer=line.isEmpty()?word:line+' '+word;
        if (!line.isEmpty() && fontMetrics().horizontalAdvance(longer)>width()-24) { done+=line+'\n'; line=word; }
        else line=longer;
      }
      return done+line;
    }
    void resizeEvent(QResizeEvent *e) override
    {
      QPushButton::resizeEvent(e);
      setMinimumHeight((Wrapped().count('\n')+1)*fontMetrics().lineSpacing()+12);
    }
    void paintEvent(QPaintEvent*) override
    {
      QStylePainter p(this); QStyleOptionButton o; initStyleOption(&o); o.text=Wrapped();
      p.drawControl(QStyle::CE_PushButton,o);
    }
};

static QIcon EyeIcon(bool open)
{
  QPixmap pm(32,32);pm.fill(Qt::transparent);
  QPainter p(&pm);p.setRenderHint(QPainter::Antialiasing);
  QColor ink=Theme::Color("text",Theme::Light()); ink.setAlpha(open?255:190);   // closed still 3:1 on the card in both themes
  p.setPen(QPen(ink,2.4));
  QPainterPath lid;lid.moveTo(3,16);lid.quadTo(16,3,29,16);lid.quadTo(16,29,3,16);p.drawPath(lid);
  if(open){p.setBrush(ink);p.drawEllipse(QPointF(16,16),4.5,4.5);}
  else p.drawLine(6,27,26,5);
  return QIcon(pm);
}

// Eight equal steps hold every anchor of every palette, so this is PaletteRGB exactly.
static QLinearGradient PaletteGradient(const ColourMap& map,double from,double to)
{
  QLinearGradient g(from,0,to,0);
  for(int i=0;i<=8;i++){double c[3];PaletteRGB(map,i/8.0,c);g.setColorAt(i/8.0,QColor::fromRgbF(c[0],c[1],c[2]));}
  return g;
}

static QIcon PaletteIcon(const ColourMap& map)
{
  QPixmap pm(48,12);QPainter p(&pm);p.fillRect(pm.rect(),PaletteGradient(map,0,48));
  return QIcon(pm);
}

static QIcon SwatchIcon(const double* rgb,const ColourMap& map=ColourMap())   // null: the palette of the map
{
  QPixmap pm(32,32);pm.fill(Qt::transparent);
  QPainter p(&pm);p.setRenderHint(QPainter::Antialiasing);p.setPen(Qt::NoPen);
  if(rgb)p.setBrush(QColor::fromRgbF(rgb[0],rgb[1],rgb[2]));
  else p.setBrush(PaletteGradient(map,4,28));
  p.drawRoundedRect(4,4,24,24,5,5);p.end();
  QIcon icon(pm);icon.addPixmap(pm,QIcon::Disabled);   // the swatch of a mapped layer is not a button: Qt would grey its palette
  return icon;
}

int WinPlot::LayerAt(const QString& key) const
{
  for(size_t i=0;i<layers.size();i++)if(layers[i].key==key)return (int)i;
  return -1;
}

PlotLayer WinPlot::Recipe() const
{
  PlotLayer l;
  l.field=CurrentField();
  l.particle=speciesSelector->currentText();l.channel=spinSelector->currentText();
  l.type=typeSelector->currentText();l.style=styleSelector->currentData().toString();
  l.orbital=orbitalSelector->value();l.reference=pairReference->value();
  l.iso=l.negative_iso=Iso();
  l.scale[0]=cminS->value();l.scale[1]=cmaxS->value();l.scale[2]=cstepS->value();
  l.cmap=plotter->cmap;
  for(int p=0;p<2;p++)for(int k=0;k<3;k++)l.color[p][k]=-1.0;
  l.opacity=100;l.visible=true;l.pending=false;l.replay=true;
  l.plane=planeC->currentIndex();l.plane_pos=planePos;
  l.initial=endpointBox->currentIndex()==1;
  l.autoscale=scaleOwner!=FieldKey();
  l.key=LayerKey(l);
  return l;
}

// The surfaces Plotter appended from `before` on become the layer `made`.
void WinPlot::AdoptLayer(int before,PlotLayer made)
{
  const int added=plotter->NSurf()-before;
  if(added<=0){   // the layer of this key, if any, stays as it was
    QString why=tr("check the SCF, the isovalue and the box");
    const double lo=plotter->adjust_min,hi=plotter->adjust_max;   // the range of the last field computed
    if(hi>lo && (made.iso<lo || made.iso>hi) && (made.negative_iso<=0.0 || -made.negative_iso<lo || -made.negative_iso>hi))
      why=tr("ISO %1 is outside the range [%2, %3] of the field").arg(made.iso).arg(lo).arg(hi);
    if(agv)agv->Report(tr("Nothing to draw: %1").arg(why).toLocal8Bit().constData());
    viewer->Redraw();return;
  }
  const std::string key=made.key.toStdString();
  plotter->DropLayer(key,before);
  made.opacity=(made.style==stylenames[TRANSLUCENT_STYLE] || made.type==typenames[COLOURED_PLANE] ? 42 : 100);
  for(int i=plotter->NSurf()-added;i<plotter->NSurf();i++){
    Surface *s=plotter->surface[i];s->layer=key;
    double *c=made.color[s->iso<0.0?1:0];
    if(c[0]<0.0)for(int k=0;k<3;k++)c[k]=s->color[k];
  }
  const int at=LayerAt(made.key);
  if(at>=0){
    // Built again: the layer keeps its place, its colours and, unless the style changed, its opacity.
    const PlotLayer& old=layers[at];
    if(old.style==made.style)made.opacity=old.opacity;
    if(old.autoscale && old.scale[0]==made.scale[0] && old.scale[1]==made.scale[1])made.autoscale=true;   // rehecha por el ojo o el scf
    for(int p=0;p<2;p++)if(old.color[p][0]>=0.0 && made.color[p][0]>=0.0)
      for(int k=0;k<3;k++)made.color[p][k]=old.color[p][k];
    layers[at]=made;
  }
  else layers.push_back(made);
  selectedLayer=builtKey=made.key;
  if(PlanarType(made.type))cutClosed=false;
  PaintLayer(made);
  RefreshLayers();
}

void WinPlot::PaintLayer(const PlotLayer& l)
{
  const std::string key=l.key.toStdString();
  for(int i=0;i<plotter->NSurf();i++){
    Surface *s=plotter->surface[i];
    if(s->layer!=key)continue;
    const double *c=l.color[s->iso<0.0?1:0];
    if(c[0]>=0.0)for(int k=0;k<3;k++)s->color[k]=c[k];
    plotter->SetOpacity(i,l.opacity/100.0);
    if(memcmp(&s->cmap,&l.cmap,sizeof(ColourMap)))plotter->SetColourMap(i,l.cmap);
    s->visible=l.visible;
  }
  viewer->Redraw();
}

// Into the selectors, as the map of the next Plot; no layer is touched.
void WinPlot::LoadColourMap(const ColourMap& map)
{
  plotter->cmap=map;
  QSignalBlocker quiet(paletteC),also(scaleC),too(bandsC);
  bandsC->setCurrentIndex(std::max(0,bandsC->findData(map.bands)));
  paletteC->setCurrentIndex(map.palette);scaleC->setCurrentIndex(map.norm);
  for(int i=0;i<NPALETTES;i++){ColourMap one=map;one.palette=i;paletteC->setItemIcon(i,PaletteIcon(one));}
  for(int end=0;end<2;end++){
    customB[end]->setVisible(map.palette==PALETTE_CUSTOM);
    customB[end]->setIcon(SwatchIcon(map.custom[end]));
  }
}

void WinPlot::ChangeColourMap()
{
  ColourMap map=plotter->cmap;
  map.palette=paletteC->currentIndex();map.norm=scaleC->currentIndex();map.bands=bandsC->currentData().toInt();
  LoadColourMap(map);
  // Only the chosen layer is retouched, and only its drawing: the sampled field stays.
  const int at=LayerAt(selectedLayer);
  if(at<0 || !MappedType(layers[at].type))return;
  layers[at].cmap=map;
  PaintLayer(layers[at]);
  RefreshLayers();
}

void WinPlot::CustomColour(int end,const QColor& colour)
{
  if(end<0 || end>1 || !colour.isValid())return;
  double *c=plotter->cmap.custom[end];
  c[0]=colour.redF();c[1]=colour.greenF();c[2]=colour.blueF();
  ChangeColourMap();
}

bool WinPlot::LoadSelectors(const PlotLayer& l)
{
  RefreshFields();
  const int type=typeSelector->findText(l.type),style=styleSelector->findData(l.style);
  if(type<0 || style<0 || l.iso>isoBox[0]->maximum() || l.negative_iso>isoBox[0]->maximum() || !SelectField(l.field))return false;
  // Each selector lists only what the one before it allows, so they are set in that order.
  const int particle=speciesSelector->findText(l.particle);
  if(particle>=0){speciesSelector->setCurrentIndex(particle);ChangeSpecies(l.particle);UpdateFieldControls();}
  else if(!GlobalField(l.field.toUpper()))return false;
  const int channel=spinSelector->findText(l.channel);
  if(channel<0)return false;
  spinSelector->setCurrentIndex(channel);ChangeSpin(l.channel);UpdateFieldControls();
  typeSelector->setCurrentIndex(type);plotter->ChangeType(l.type);
  styleSelector->setCurrentIndex(style);plotter->ChangeStyle(l.style);
  if(Indexed(l.field)){
    if(l.orbital>orbitalSelector->maximum())return false;
    orbitalSelector->setValue(l.orbital);
  }
  if(PairField(l.field.toUpper())){
    if(l.reference>pairReference->maximum())return false;
    pairReference->setValue(l.reference);
  }
  lostField.clear();
  SetIso(l.iso,l.negative_iso);
  cminS->setValue(l.scale[0]);cmaxS->setValue(l.scale[1]);cstepS->setValue(l.scale[2]);
  LoadColourMap(l.cmap);
  if(PlanarType(l.type)){
    const QSignalBlocker quiet(planeC);
    planeC->setCurrentIndex(l.plane);planePos=l.plane_pos;ShowPlane();   // as saved, drawn at the nearest grid layer of this box
  }
  return Recipe().key==l.key;   // a forced channel or a clamped value would build another layer
}

void WinPlot::ShowLayer(const QString& key,bool on)
{
  int at=LayerAt(key);
  if(at<0)return;
  if(on && layers[at].pending){
    if(layers[at].initial!=(endpointBox->currentIndex()==1)){RefreshLayers();return;}   // its State is not loaded
    // One way to build: the recipe goes to the selectors and Build runs.
    if(LoadSelectors(layers[at]))BuildPlot();
    else if(agv)agv->Report("This layer cannot be built with these selectors");
    at=LayerAt(key);
    if(at>=0 && layers[at].pending){layers[at].visible=false;RefreshLayers();}   // still not computed: the eye goes back off
    return;
  }
  layers[at].visible=on;
  PaintLayer(layers[at]);
  RefreshLayers();
}

void WinPlot::ColourLayer(const QString& key,int part,const QColor& colour)
{
  const int at=LayerAt(key);
  if(at<0 || part<0 || part>1 || !colour.isValid())return;
  layers[at].color[part][0]=colour.redF();layers[at].color[part][1]=colour.greenF();layers[at].color[part][2]=colour.blueF();
  PaintLayer(layers[at]);
  RefreshLayers();
}

void WinPlot::RemoveLayer(const QString& key)
{
  const int at=LayerAt(key);
  if(at<0)return;
  plotter->DropLayer(key.toStdString(),plotter->NSurf());
  layers.erase(layers.begin()+at);
  if(selectedLayer==key)selectedLayer.clear();
  RefreshLayers();
  if(plotter->NSurf()==0)viewer->FitToScene();   // la última capa se fue: la cámara vuelve a la molécula
  else viewer->Redraw();
}

void WinPlot::StaleLayers()
{
  if(layers.empty())return;
  for(size_t i=layers.size();i-->0;){
    plotter->DropLayer(layers[i].key.toStdString(),plotter->NSurf());
    if(!layers[i].replay){layers.erase(layers.begin()+i);continue;}   // Final − initial cannot be built again
    layers[i].pending=true;layers[i].visible=false;
  }
  RefreshLayers();
  viewer->Redraw();
}

void WinPlot::RebuildLayers(bool add_current,bool build)
{
  if(build)RefreshFields();
  if(layers.empty()){
    if(add_current && HasSelectedField())BuildPlot();   // as these windows always did
    return;
  }
  const bool had=HasSelectedField();
  const PlotLayer now=had?Recipe():PlotLayer();
  const QString chosen=selectedLayer,scale=scaleOwner,iso=isoOwner;
  vector<QString> shown;
  for(const PlotLayer& l:layers)if(l.visible && l.replay)shown.push_back(l.key);
  StaleLayers();
  for(const QString& key:shown){
    if(build)ShowLayer(key,true);   // one at a time, through the selectors and Build
    const int at=LayerAt(key);
    if(at>=0 && layers[at].pending)layers[at].visible=true;   // not built: still wanted at the next update
  }
  selectedLayer=chosen;
  if(had)LoadSelectors(now);
  scaleOwner=scale;isoOwner=iso;   // a temporary load owns nothing
  RefreshLayers();
}

// ---- Live update and frames (gate U3c-1b) ----

void WinPlot::NewRun()
{
  frames.clear();
  RebuildLayers(false,false);
  RefreshFrames();
}

int WinPlot::LiveEvery() const
{
  const std::string every=GuiInput::Remembered("LAYER_EVERY");
  for(const PlotLayer& l:layers)if(l.visible && l.replay)return every.empty()?10:atoi(every.c_str());
  return 0;   // nothing shown: the SCF runs without waiting
}

double WinPlot::LiveFrame(const QString& label,bool add_current)
{
  QElapsedTimer clock;clock.start();
  agv->sys->TouchFieldData();   // the cycle that converges builds a new density without advancing the revision (SCF::Step)
  RebuildLayers(add_current);
  PlotFrame frame;frame.label=label;frame.bytes=0;
  for(int i=0;i<plotter->NSurf();i++){
    if(plotter->surface[i]->layer.empty())continue;
    shared_ptr<Surface> copy(new Surface(*plotter->surface[i]));
    copy->list=0;   // the GL list stays with the drawn surface
    frame.surfaces.push_back(copy);
    for(const shared_ptr<SurfaceFieldData>& f:{copy->field,copy->color_field})
      if(f)frame.bytes+=sizeof(double)*(f->scalar.size()+f->gx.size()+f->gy.size()+f->gz.size());
  }
  if(!frame.surfaces.empty()){
    frames.push_back(frame);
    // shortcut: frames hold their sampled fields; the oldest go beyond 200 frames or 1 GiB, thin them out if long runs need more.
    size_t total=0;for(const PlotFrame& f:frames)total+=f.bytes;
    while(frames.size()>1 && (frames.size()>200 || total>(size_t(1)<<30))){total-=frames.front().bytes;frames.erase(frames.begin());}
  }
  RefreshFrames();
  viewer->Redraw();
  return clock.nsecsElapsed()*1.0e-9;
}

static QString FrameText(int k,const vector<PlotFrame>& frames)
{ return QString::fromUtf8("%1 / %2 · %3").arg(k+1).arg(frames.size()).arg(frames[k].label); }

// The slider follows the newest frame, which is what the viewer shows.
void WinPlot::RefreshFrames()
{
  const int n=(int)frames.size();
  QSignalBlocker quiet(frameSlider);
  frameSlider->setRange(0,std::max(0,n-1));frameSlider->setValue(n-1);
  frameLabel->setText(n?FrameText(n-1,frames):QString());
  frameRow->setVisible(n>1);
  frameNone->setText(n?tr("1 frame: %1").arg(frames[0].label):tr("No frames: add a visible layer before running the SCF."));
  frameNone->setVisible(n<2 && framePane->parentWidget()!=layerBox);
  layerBox->updateGeometry();
}

void WinPlot::ShowFrame(int k)
{
  if(k<0 || k>=(int)frames.size())return;
  // Layers that are not in the frame stay as they are; a layer removed since stays out.
  for(const shared_ptr<Surface>& s:frames[k].surfaces)plotter->DropLayer(s->layer,plotter->NSurf());
  for(const shared_ptr<Surface>& s:frames[k].surfaces){
    const int at=LayerAt(QString::fromStdString(s->layer));
    if(at<0)continue;
    Surface *copy=new Surface(*s);
    const PlotLayer &l=layers[at];   // the frame keeps fields; ISO is the layer's
    const double x=copy->iso<0.0?l.negative_iso:l.iso;
    if((l.type==typenames[ISO] || l.type==typenames[COLOURED_ISO]) && x>0.0)copy->iso=copy->iso<0.0?-x:x;
    plotter->surface.push_back(copy);
  }
  for(const PlotLayer& l:layers)PaintLayer(l);   // eye, colour and opacity as they are now
  frameLabel->setText(FrameText(k,frames));
  UpdateCut();
  viewer->Redraw();
}

// Empty unless a nucleus is closer than 1 bohr to a wall of the field box, or outside it.
QString WinPlot::WallWarning() const
{
  if(layers.empty() || !agv->sys || !agv->sys->mol)return QString();
  double lat[12];plotter->grid->GetLattice(lat);
  double e[3][3];
  for(int i=0;i<3;i++)for(int k=0;k<3;k++)e[i][k]=lat[3*(i+1)+k]-lat[k];
  double nearest=1.0e30;
  for(int i=0;i<3;i++){
    const double *a=e[(i+1)%3],*b=e[(i+2)%3];
    const double n[3]={a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
    const double len=std::sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
    if(len<1.0e-12)continue;
    const double width=(e[i][0]*n[0]+e[i][1]*n[1]+e[i][2]*n[2])/len;   // signed distance between the two walls
    for(int j=0;j<agv->sys->mol->Natom();j++){
      const Atom *atom=agv->sys->mol->atom[j];
      double d=((atom->x-lat[0])*n[0]+(atom->y-lat[1])*n[1]+(atom->z-lat[2])*n[2])/len;
      if(width<0.0)d=-d;
      nearest=std::min(nearest,std::min(d,std::fabs(width)-d));
    }
  }
  if(nearest>=1.0)return QString();
  return tr("Field box: a nucleus is %1 bohr from the wall, the layers may be cut. Adjust the box and plot again.").arg(nearest,0,'f',2);
}

QString WinPlot::DescribeFrames() const
{
  unsigned long revision=0;   // which state of the system the drawn layers were sampled from
  for(int i=0;i<plotter->NSurf();i++)if(!plotter->surface[i]->layer.empty() && plotter->surface[i]->field)revision=plotter->surface[i]->field->system_revision;
  return QString("frames %1 at %2 slider %3 every %4 revision %5 label %6").arg(frames.size()).arg(frameSlider->value())
    .arg(!frameRow->isHidden())
    .arg(GuiInput::Remembered("LAYER_EVERY").empty()?QString("10"):QString::fromStdString(GuiInput::Remembered("LAYER_EVERY"))).arg(revision).arg(frameLabel->text());
}

void WinPlot::ChooseLayer(const QString& key)
{
  const int at=LayerAt(key);
  if(at<0 || !layers[at].replay)return;
  selectedLayer=(key==selectedLayer)?QString():key;   // a second click lets it go: the selectors then set only the next Plot
  if(PlanarType(layers[at].type))cutClosed=false;
  LoadSelectors(layers[at]);
  RefreshLayers();
}

void WinPlot::RefreshLayers()
{
  if(QWidget *old=layerBox->findChild<QWidget*>("LayerRows",Qt::FindDirectChildrenOnly)){
    // deleteLater: a row button may be the sender of this very call
    layerBox->layout()->removeWidget(old);old->setObjectName(QString());old->hide();old->deleteLater();
  }
  QWidget *rows=new QWidget(layerBox);rows->setObjectName("LayerRows");
  QVBoxLayout *column=new QVBoxLayout(rows);column->setContentsMargins(0,0,0,0);column->setSpacing(2);
  layerBox->layout()->addWidget(rows);
  layerCount->setText(QString::number(layers.size()));
  layerClear->setEnabled(!layers.empty());
  if(layers.empty()){
    QLabel *none=new QLabel(tr("No layers yet. Add layer creates one."),rows);none->setObjectName("LayerEmpty");
    column->addWidget(none);
  }
  for(size_t i=0;i<layers.size();i++){
    PlotLayer l=layers[i];const QString key=l.key;
    if(PlanarType(l.type))PlaneLayer(PlaneNormal(l.plane),l.plane_pos,&l.plane_pos);   // the name gives the plane drawn in this box
    const bool mapped=MappedType(l.type);
    QWidget *row=new QWidget(rows);row->setObjectName("LayerRow");
    QVBoxLayout *two=new QVBoxLayout(row);two->setContentsMargins(0,0,0,0);two->setSpacing(0);
    QHBoxLayout *h=new QHBoxLayout,*under=new QHBoxLayout;h->setSpacing(4);under->setSpacing(4);
    two->addLayout(h);two->addLayout(under);under->addSpacing(26);

    QToolButton *eye=new QToolButton(row);eye->setObjectName("LayerEye");eye->setProperty("open",l.visible);eye->setIcon(EyeIcon(l.visible));
    eye->setToolTip(l.pending?tr("Compute and show this layer"):(l.visible?tr("Hide this layer"):tr("Show this layer")));
    eye->setAccessibleName(l.visible && !l.pending?tr("Hide layer"):tr("Show layer"));
    const bool show=!l.visible || l.pending;   // a wanted layer that is not computed: the eye computes it
    connect(eye,&QToolButton::clicked,this,[this,key,show](){ShowLayer(key,show);});
    const QString why=l.pending && l.replay?WhyNot(l):QString();   // gate U3c-2: a layer the loaded calculation cannot give stays listed, off
    if(!why.isEmpty()){eye->setEnabled(false);eye->setToolTip(tr("Cannot be computed now: %1.").arg(why));}
    h->addWidget(eye);

    for(int part=0;part<2;part++){
      if(mapped ? part==1 : l.color[part][0]<0.0){h->addSpacing(28);continue;}   // names stay aligned
      QToolButton *swatch=new QToolButton(row);swatch->setObjectName("LayerSwatch");swatch->setFixedWidth(24);
      swatch->setIcon(SwatchIcon(mapped?0:l.color[part],l.cmap));swatch->setEnabled(!mapped);
      swatch->setToolTip(mapped?tr("Coloured by the scale (MIN, MAX, COLOUR SCALE, PALETTE): %1, %2").arg(tr(palettenames[l.cmap.palette]),tr(normnames[l.cmap.norm])):
                         (part==1?tr("Colour of the negative part"):tr("Colour of the layer")));
      swatch->setAccessibleName(part==1?tr("Negative colour"):tr("Layer colour"));
      // The dialog runs its own event loop; opened from the click, a refresh in it would delete this button under its own slot.
      connect(swatch,&QToolButton::clicked,this,[this,key,part](){QTimer::singleShot(0,this,[this,key,part](){
        const int at=LayerAt(key);if(at<0)return;
        const double *c=layers[at].color[part];
        ColourLayer(key,part,QColorDialog::getColor(QColor::fromRgbF(c[0],c[1],c[2]),this));
      });});
      h->addWidget(swatch);
    }

    QPushButton *name=new LayerNameButton(LayerLabel(l)+(l.pending?tr(" — not computed"):QString()),row);
    name->setObjectName("LayerName");name->setFlat(true);name->setCheckable(true);name->setChecked(key==selectedLayer);
    name->setProperty("state",l.pending?"pending":(l.visible?"on":"off"));
    name->setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Fixed);name->setMinimumWidth(60);
    name->setToolTip(tr("%1\nISO+ %2   ISO- %3   %4\nClick to load these settings into the selectors; click again to let the layer go.")
                     .arg(LayerLabel(l)).arg(l.iso).arg(l.negative_iso).arg(l.style));
    connect(name,&QPushButton::clicked,this,[this,key](){ChooseLayer(key);});
    name->setEnabled(l.replay);
    h->addWidget(name,1);

    QSlider *opacity=new QSlider(Qt::Horizontal,row);opacity->setObjectName("LayerOpacity");
    opacity->setRange(5,100);opacity->setValue(l.opacity);
    opacity->setTracking(!mapped);   // mapped surfaces bake alpha per vertex: remesh on release only
    opacity->setToolTip(tr("Opacity of the layer"));opacity->setAccessibleName(tr("Opacity"));
    QLabel *percent=new QLabel(QString("%1 %").arg(l.opacity),row);percent->setObjectName("LayerPercent");
    percent->setFixedWidth(40);percent->setAlignment(Qt::AlignRight|Qt::AlignVCenter);
    connect(opacity,&QSlider::sliderMoved,percent,[percent](int v){percent->setText(QString("%1 %").arg(v));});
    connect(opacity,&QSlider::valueChanged,this,[this,key,percent](int v){
      percent->setText(QString("%1 %").arg(v));
      const int at=LayerAt(key);
      if(at>=0){layers[at].opacity=v;PaintLayer(layers[at]);}
    });
    under->addWidget(opacity,1);under->addWidget(percent);

    QToolButton *remove=new QToolButton(row);remove->setObjectName("LayerRemove");remove->setText(QString::fromUtf8("×"));
    remove->setToolTip(tr("Remove this layer"));remove->setAccessibleName(tr("Remove layer"));
    connect(remove,&QToolButton::clicked,this,[this,key](){RemoveLayer(key);});
    h->addWidget(remove);
    column->addWidget(row);
  }
  imageLegend->setEnabled(plotter->LegendSurface()!=0 || HasPhaseLegend());
  RefreshIso();
  // A new row count changes the height WinPlot must give the list.
  layerBox->updateGeometry();
  UpdateCut();
}

void WinPlot::StoreLayers(bool write)
{
  QStringList lines;
  if(write)for(const PlotLayer& l:layers)if(l.replay && !l.initial)lines<<EncodeLayer(l);   // a recipe has no state
  std::map<std::string,std::string>& settings=agv->qm->results.settings;
  if(lines.isEmpty())settings.erase("rendering_layers");
  else settings["rendering_layers"]=lines.join('\n').toStdString();
  // The box of the scene (gate U3c-4a): mode, margin, mesh, the 12 numbers and (U3c-4b) the three atoms of its frame, 0 0 0: laboratory.
  QStringList box{"1",   // modo: solo molecula + margen; la celda se conserva por formato
                  QString::number(boxMargin->value(),'g',17),QString::number(meshS->value(),'g',17)};
  for(double x:lattice)box<<QString::number(x,'g',17);
  for(QComboBox *atom:frameAtom)box<<QString::number(frameC->currentIndex()==1 ? atom->currentIndex()+1 : 0);
  if(write)settings["rendering_box"]=box.join('\t').toStdString();
  else settings.erase("rendering_box");
}

void WinPlot::LoadedCheckpoint()
{
  const QString text=QString::fromStdString(agv->qm->results.settings["rendering_layers"]);
  const QStringList box=QString::fromStdString(agv->qm->results.settings["rendering_box"]).split('\t');
  StoreLayers(false);   // only the global save writes the recipe, from the list as it is then
  vector<size_t> older;   // layers whose recipe has no plane
  plotter->Clear();
  FillFrameAtoms();
  // A foreign .agvchk is not trusted: every cell finite and inside its control; the 15 of before gate U3c-4b are a laboratory frame.
  double cell[18]={0}; const int ncell=box.size(); bool stored=ncell==15 || ncell==18;
  for(int c=0;stored && c<ncell;c++){ cell[c]=box[c].toDouble(&stored); stored=stored && std::isfinite(cell[c]); }
  // modos viejos (from field, manual): se abren como molecula + margen
  stored=stored && (cell[0]==0.0 || cell[0]==1.0 || cell[0]==2.0) &&
         cell[1]>=boxMargin->minimum() && cell[1]<=boxMargin->maximum() && cell[2]>=meshS->minimum() && cell[2]<=meshS->maximum();
  const bool atoms=stored && cell[15]!=0.0;
  for(int c=15;stored && c<18;c++)stored=cell[c]==std::floor(cell[c]) && (atoms ? cell[c]>=1.0 && cell[c]<=frameAtom[0]->count() : cell[c]==0.0);
  {
    const QSignalBlocker b(boxMargin),c(meshS),d(frameC);
    boxMargin->setValue(stored?cell[1]:4.0);
    if(stored)meshS->setValue(cell[2]);
    frameC->setCurrentIndex(atoms?1:0);
    for(int c=0;atoms && c<3;c++){const QSignalBlocker e(frameAtom[c]);frameAtom[c]->setCurrentIndex(int(cell[15+c])-1);}
    double o[3],e[3][3];
    if(atoms && !BoxFrame(o,e)){   // the same atom twice, or three on a line
      stored=false;frameC->setCurrentIndex(0);
      if(agv)agv->Report("Three atoms: the saved atoms are the same or on one line; laboratory axes");
    }
  }
  FitBox();
  ChangeBox(0.0);   // la malla pudo cambiar con la misma caja
  for(const QString& line:text.split('\n')){
    PlotLayer l;
    if(!DecodeLayer(line,l))continue;
    // A recipe saved before gate U3c-2 may carry a channel its field never read (GTO, kinetic, pair...) or the
    // Beta copy of a restricted orbital: it becomes the one channel the field has now. A density is left as saved.
    const QStringList channels=Channels(l.field,TypeOfParticle(l.particle,typea));
    if(channels.size()==1 && !channels.contains(l.channel) && l.field!="PARTICLE DENSITY" && l.field!="RESPONSE DENSITY"){
      l.channel=channels[0];l.key=LayerKey(l);
    }
    if(LayerAt(l.key)>=0)continue;
    if(std::isnan(l.plane_pos))older.push_back(layers.size());
    layers.push_back(l);
  }
  const auto centre=[&](){   // a recipe without a plane: XY through the centre of the box
    for(size_t i:older){layers[i].plane_pos=PlaneDefault(PlaneNormal(layers[i].plane));layers[i].key=LayerKey(layers[i]);}
  };
  centre();
  planePos=PlaneDefault(PlaneNormal(planeC->currentIndex()));ShowPlane();
  fieldState.clear();RefreshFields();   // also draws the layer rows
}

QString WinPlot::DescribeLayers() const
{
  const QWidget *rows=layerBox->findChild<QWidget*>("LayerRows",Qt::FindDirectChildrenOnly);
  QString text=QString("count %1 rows %2 clear %3").arg(layerCount->text())
    .arg(rows?rows->findChildren<QWidget*>("LayerRow").size():-1).arg(layerClear->isEnabled());
  for(const PlotLayer& l:layers){
    int surfaces=0,shown=0,swatches=0;double alpha=-1.0;QString rgb,drawn="-";
    for(int i=0;i<plotter->NSurf();i++){
      const Surface *s=plotter->surface[i];
      if(s->layer!=l.key.toStdString())continue;
      surfaces++;shown+=s->visible;alpha=s->color[3];
      drawn=QString("%1/%2").arg(palettenames[s->cmap.palette]).arg(s->cmap.norm);
      rgb+=QString("%1%2,%3,%4").arg(rgb.isEmpty()?"":"/").arg(s->color[0]).arg(s->color[1]).arg(s->color[2]);
    }
    for(int p=0;p<2;p++)swatches+=(l.color[p][0]>=0.0);
    text+=QString(" | %1 / eye %2 pending %3 chosen %4 opacity %5 swatches %6 surfaces %7 shown %8 alpha %9 rgb %10 min %11")
      .arg(LayerLabel(l)).arg(l.visible).arg(l.pending).arg(l.key==selectedLayer).arg(l.opacity).arg(swatches)
      .arg(surfaces).arg(shown).arg(alpha).arg(rgb.isEmpty()?"-":rgb).arg(l.scale[0]);
    const double (*e)[3]=l.cmap.custom;
    text+=QString(" palette %1 norm %2 drawn %3 ends %4,%5,%6>%7,%8,%9").arg(palettenames[l.cmap.palette]).arg(l.cmap.norm).arg(drawn)
      .arg(e[0][0]).arg(e[0][1]).arg(e[0][2]).arg(e[1][0]).arg(e[1][1]).arg(e[1][2]);
  }
  return text;
}

bool WinPlot::HasSelectedField() const
{
  return !CurrentField().isEmpty();
}

void WinPlot::ChangeSpecies( const QString &str )
{
  typea = TypeOfParticle( str , typea );
}

void WinPlot::ChangeSpin( const QString &str )
{
  if ( !str.isEmpty() ) spina = SpinOfChannel( str );
}

void WinPlot::ChangeOrbitalNumber( int n )
{
  orba = n - 1;
}

void WinPlot::ResetEndpoints()
{
  finalState.clear(); endpointBox->setCurrentIndex(0);
  RefreshFields();   // every caller has just changed the system
  // callers change the geometry right after: the box follows
  QTimer::singleShot(0,this,[this](){ if(isEnabled())RefreshFields(); FillFrameAtoms(); FitBox(); });
}
void WinPlot::PlotDifference()
{
  if(!HasSelectedField() || !agv->qm->setup){agv->Report("Load a checkpoint and select a field");return;}
  if(endpointBox->currentIndex()==1)SelectEndpoint(0);
  if(agv->qm->results.initial_state.empty()){
    QMessageBox::information(this,tr("Field difference"),tr("This checkpoint has no initial field state."));return;
  }
  QString name=CurrentField();
  if(plotter->grid->npoint[0]<=0){agv->Report("Define the current field box first");return;}
  auto make=[&](Surface& surface){
    QByteArray encoded=name.toLatin1();snprintf(surface.name,sizeof(surface.name),"%s",encoded.constData());
    surface.species=agv->sys->FindSpeciesIndex(ColourSpeciesForField(name,typea));
    surface.spin=name.contains("SPIN DENSITY")?2:spina;
    surface.orbital_number=orba;surface.reference_atom=plotter->pair_reference_atom;
    return surface.Compute();
  };
  Surface finalField(agv->sys,plotter->grid);
  if(!make(finalField)){QMessageBox::warning(this,tr("Field difference"),QString::fromStdString(finalField.field->error));return;}
  std::ostringstream saved;std::string error;
  if(!Checkpoint::WriteState(agv->qm,saved,true,&error)){
    QMessageBox::warning(this,tr("Field difference"),QString::fromStdString(error));return;
  }
  if(!Checkpoint::RestoreInitial(agv->qm,&error)){
    std::istringstream restore(saved.str());std::string restoreError;
    Checkpoint::ReadState(agv->qm,restore,&restoreError);
    QMessageBox::warning(this,tr("Field difference"),QString::fromStdString(error));return;
  }
  Surface initialField(agv->sys,plotter->grid);bool initialOk=make(initialField);
  std::istringstream restore(saved.str());bool finalOk=Checkpoint::ReadState(agv->qm,restore,&error);
  plotter->ClearFieldCache();
  if(!finalOk || !initialOk || initialField.field->scalar.size()!=finalField.field->scalar.size()){
    QMessageBox::warning(this,tr("Field difference"),initialOk?QString::fromStdString(error):QString::fromStdString(initialField.field->error));return;
  }
  std::vector<double> values=finalField.field->scalar;
  for(size_t i=0;i<values.size();++i)values[i]-=initialField.field->scalar[i];
  AutoViewRange range=SuggestView(values,name.contains("WAVEFUNCTION"));
  if(!range.valid){agv->Report("Initial and final fields are indistinguishable in this box");return;}
  Surface difference(finalField);
  if(!difference.SetSampledScalar(values))return;
  difference.type=ISO;difference.style=plotter->CurrentPlotStyle();
  const int before=plotter->NSurf();
  SetIso(range.positive,range.negative);
  cminS->setValue(range.low);cmaxS->setValue(range.high);
  cstepS->setValue((range.high-range.low)/20);
  if(range.positive>0){Surface *positive=new Surface(difference);positive->iso=range.positive;
    positive->color[0]=1;positive->color[1]=0;positive->color[2]=0;plotter->surface.push_back(positive);}
  if(range.negative>0){Surface *negative=new Surface(difference);negative->iso=-range.negative;
    negative->color[0]=0;negative->color[1]=0;negative->color[2]=1;plotter->surface.push_back(negative);}
  PlotLayer made=Recipe();made.replay=false;made.key="DIFFERENCE|"+made.key;
  AdoptLayer(before,made);agv->Report("Showing final minus initial: red positive, blue negative");
}
void WinPlot::SelectEndpoint(int index)
{
  if(!agv->qm->setup)return;
  std::string error;
  bool ok=false;
  if(index==1) {
    if(agv->qm->results.initial_state.empty()) {
      QMessageBox::information(this,tr("Initial fields"),tr("This checkpoint has no initial field state."));
      endpointBox->setCurrentIndex(0);return;
    }
    std::ostringstream saved;
    if(!Checkpoint::WriteState(agv->qm,saved,true,&error))return;
    finalState=saved.str();
    ok=Checkpoint::RestoreInitial(agv->qm,&error);
    if(!ok){std::istringstream restore(saved.str());std::string restoreError;
      Checkpoint::ReadState(agv->qm,restore,&restoreError);finalState.clear();endpointBox->setCurrentIndex(0);}
  } else if(!finalState.empty()) {
    std::istringstream saved(finalState);ok=Checkpoint::ReadState(agv->qm,saved,&error);
    if(ok)finalState.clear();
  } else return;
  if(!ok) {QMessageBox::warning(this,tr("Endpoint fields"),QString::fromStdString(error));return;}
  plotter->ClearFieldCache();agv->wingeo->Update();RefreshLayers();viewer->Redraw();   // layers stay as drawn
}
QString WinPlot::FieldKey() const
{
  return QString("%1|%2|%3|%4|%5").arg(CurrentField(),speciesSelector->currentText(),spinSelector->currentText()).arg(orbitalSelector->value()).arg(pairReference->value());
}

void WinPlot::SetScale(double low,double high)
{
  scaleGuard=true;
  cminS->setValue(low);cmaxS->setValue(high);cstepS->setValue((high-low)/20);
  scaleGuard=false;
}

bool WinPlot::SampleField(const QString& selected,int selectedType,int spin,Surface& probe)
{
  const QByteArray text=selected.toLatin1();
  snprintf(probe.name,sizeof(probe.name),"%s",text.constData());
  probe.species=agv->sys->FindSpeciesIndex(selectedType);probe.spin=spin;probe.orbital_number=orba;
  probe.reference_atom=plotter->pair_reference_atom;
  auto cached=plotter->field_cache.find(probe.CacheKey());
  if(cached!=plotter->field_cache.end() && cached->second->grid_revision==plotter->grid->revision &&
     cached->second->system_revision==agv->sys->field_revision)probe.SetFieldData(cached->second);
  if(!probe.IsValid() && !probe.Compute())return false;
  plotter->StoreField(probe.CacheKey(),probe.FieldData());return true;
}

// The atoms plus a margin, in the frame of the box (origin o, axes e), rounded out to whole bohr. False: no geometry.
static bool MoleculeBox(System *sys,double margin,const double o[3],const double e[3][3],double lo[3],double hi[3])
{
  if (!sys || !sys->mol || sys->mol->Natom()<1) return false;
  for (int i=0;i<sys->mol->Natom();i++)
  {
    const Atom *a=sys->mol->atom[i]; const double r[3]={a->x-o[0],a->y-o[1],a->z-o[2]};
    for (int c=0;c<3;c++)
    {
      const double q=r[0]*e[c][0]+r[1]*e[c][1]+r[2]*e[c][2];
      lo[c]=i?std::min(lo[c],q):q; hi[c]=i?std::max(hi[c],q):q;
    }
  }
  for (int c=0;c<3;c++) { lo[c]=floor(lo[c]-margin); hi[c]=ceil(hi[c]+margin); }
  return true;
}

// The 12 numbers of the box [lo,hi] of the frame.
static void FrameLattice(const double o[3],const double e[3][3],const double lo[3],const double hi[3],double lat[12])
{
  for (int c=0;c<3;c++) lat[c]=o[c]+lo[0]*e[0][c]+lo[1]*e[1][c]+lo[2]*e[2][c];
  for (int a=0;a<3;a++) for (int c=0;c<3;c++) lat[3+3*a+c]=lat[c]+(hi[a]-lo[a])*e[a][c];
}

// The frame of the box (gate U3c-4b): the laboratory, or axes 1 and 2 in the plane of the three atoms (1 towards the second
// from the first) and the origin at their centroid. False: the laboratory, also for the same atom twice or three on a line.
bool WinPlot::BoxFrame(double o[3],double e[3][3]) const
{
  std::copy(lab_origin,lab_origin+3,o);
  for (int a=0;a<3;a++) std::copy(lab_axes[a],lab_axes[a]+3,e[a]);
  System *sys=agv?agv->sys:0;
  if (frameC->currentIndex()!=1 || !sys || !sys->mol) return false;
  double r[3][3];
  for (int c=0;c<3;c++)
  {
    const int i=frameAtom[c]->currentIndex();
    if (i<0 || i>=sys->mol->Natom()) return false;
    r[c][0]=sys->mol->atom[i]->x; r[c][1]=sys->mol->atom[i]->y; r[c][2]=sys->mol->atom[i]->z;
  }
  const double u[3]={r[1][0]-r[0][0],r[1][1]-r[0][1],r[1][2]-r[0][2]},w[3]={r[2][0]-r[0][0],r[2][1]-r[0][1],r[2][2]-r[0][2]};
  const double n[3]={u[1]*w[2]-u[2]*w[1],u[2]*w[0]-u[0]*w[2],u[0]*w[1]-u[1]*w[0]};
  const double lu=std::sqrt(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]),lw=std::sqrt(w[0]*w[0]+w[1]*w[1]+w[2]*w[2]);
  const double ln=std::sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
  if (lu<1e-6 || lw<1e-6 || ln<1e-3*lu*lw)
  {
    std::copy(lab_origin,lab_origin+3,o);
    return false;
  }
  for (int c=0;c<3;c++) { e[0][c]=u[c]/lu; e[2][c]=n[c]/ln; o[c]=(r[0][c]+r[1][c]+r[2][c])/3.0; }
  e[1][0]=e[2][1]*e[0][2]-e[2][2]*e[0][1]; e[1][1]=e[2][2]*e[0][0]-e[2][0]*e[0][2]; e[1][2]=e[2][0]*e[0][1]-e[2][1]*e[0][0];
  return true;
}

// A box of the frame becomes the box of the scene; with three atoms a grid layer passes through them.
void WinPlot::SetFrameBox(double lo[3],const double hi[3])
{
  double o[3],e[3][3],lat[12];
  if (BoxFrame(o,e)) { const double m=meshS->value(); lo[2]=m*std::floor(lo[2]/m); }
  FrameLattice(o,e,lo,hi,lat);
  SetBox(lat);
}

void WinPlot::FitBox()
{
  double lo[3],hi[3],o[3],e[3][3];
  BoxFrame(o,e);
  if (!MoleculeBox(agv?agv->sys:0,boxMargin->value(),o,e,lo,hi))
  {
    cout << "Auto-Box requires an active molecular geometry" << endl;
    return;
  }
  SetFrameBox(lo,hi);
}

void WinPlot::AdjustBox()
{
  FitBox();
  viewer->FitToScene();
}

void WinPlot::SetBox(const double *lat)
{
  double points=1.0;   // Grid keeps the count in an int
  for (int i=1;i<4;i++)
    points*=std::sqrt(std::pow(lat[3*i]-lat[0],2)+std::pow(lat[3*i+1]-lat[1],2)+std::pow(lat[3*i+2]-lat[2],2))/meshS->value()+1.0;
  if (!(points<=double(std::numeric_limits<int>::max())))
  {
    if (agv) agv->Report("Box: too many grid points; reduce the margin or coarsen the grid");
    return;
  }
  if (std::equal(lat,lat+12,lattice)) return;   // the layers keep their fields
  std::copy(lat,lat+12,lattice);
  ChangeBox(0.0);
}

void WinPlot::ShowBoxInfo()
{
  const Grid *g=plotter->grid;
  QStringList side;
  for (int i=1;i<4;i++)
  {
    const double dx=g->vertex[i].x-g->vertex[0].x,dy=g->vertex[i].y-g->vertex[0].y,dz=g->vertex[i].z-g->vertex[0].z;
    side << QLocale().toString(std::sqrt(dx*dx+dy*dy+dz*dz),'f',1);   // one locale for the whole line, as the spin boxes
  }
  const double n=double(g->npoint[1])*g->npoint[2]*g->npoint[3];
  boxInfo->setText(QString::fromUtf8("%1 bohr · %2 × %3 × %4 = %5 points").arg(side.join(QString::fromUtf8(" × ")))
                   .arg(g->npoint[1]).arg(g->npoint[2]).arg(g->npoint[3]).arg(QLocale().toString(qlonglong(n))));
  const bool costly=n>2.0e6;
  boxInfo->setProperty("costly",costly);
  boxInfo->setToolTip(costly ? tr("Over 2 million points: each sampled field takes about %1 MB and is slow to compute.").arg(qRound(8.0*n/1.0e6)) : QString());
  boxInfo->style()->unpolish(boxInfo); boxInfo->style()->polish(boxInfo);
}

// ---- Plane (gate U3c-4b) ----

// Position of grid layer 0 along box axis a+1, in bohr from the frame origin, and the spacing of the layers.
double WinPlot::PlaneStart(int a,double *step) const
{
  double o[3],e[3][3];
  BoxFrame(o,e);
  const Grid *g=plotter->grid;
  const Vector &d=g->dstep[a+1],&v=g->vertex[0];
  *step=std::sqrt(d.x*d.x+d.y*d.y+d.z*d.z);
  return *step>0.0 ? ((v.x-o[0])*d.x+(v.y-o[1])*d.y+(v.z-o[2])*d.z)/(*step) : 0.0;
}

// The grid layer normal to box axis a+1 nearest to pos, inside the box; drawn: its position.
int WinPlot::PlaneLayer(int a,double pos,double *drawn) const
{
  double step;
  const double start=PlaneStart(a,&step);
  const int n=plotter->grid->npoint[a+1];
  double t=step>0.0 && std::isfinite(pos) ? (pos-start)/step : 0.5*(n-1);
  t=std::min(std::max(t,0.0),double(std::max(n-1,0)));
  const int layer=int(std::lround(t));
  if (drawn) *drawn=start+layer*step;
  return layer;
}

// The default plane: the grid layer through the three atoms, or nearest to the centre of the box.
double WinPlot::PlaneDefault(int a) const
{
  double o[3],e[3][3],step,drawn;
  const Grid *g=plotter->grid;
  const double centre=BoxFrame(o,e) ? 0.0 :
    PlaneStart(a,&step)+0.5*std::sqrt(std::pow(g->vertex[a+1].x-g->vertex[0].x,2)+std::pow(g->vertex[a+1].y-g->vertex[0].y,2)+
                                      std::pow(g->vertex[a+1].z-g->vertex[0].z,2));
  PlaneLayer(a,centre,&drawn);
  return drawn;
}

// The controls show the plane of the selectors in this box, and the next Plot gets its grid layer.
void WinPlot::ShowPlane()
{
  const int a=PlaneNormal(planeC->currentIndex());
  double drawn;
  const int layer=PlaneLayer(a,planePos,&drawn);
  {
    const QSignalBlocker one(planeSlider),two(planePosS);
    planeSlider->setRange(0,std::max(0,plotter->grid->npoint[a+1]-1)); planeSlider->setValue(layer);
    planePosS->setSingleStep(meshS->value()); planePosS->setValue(drawn);
  }
  for (QComboBox *atom:frameAtom) atom->setVisible(frameC->currentIndex()==1);
  plotter->plane_axis=a; plotter->plane_point=layer;
}

// The slider, the position or the plane combo moved: the selectors and the chosen planar layer, whose field stays, go there.
void WinPlot::MovePlane(double pos)
{
  planePos=pos; ShowPlane();
  PlaneLayer(plotter->plane_axis,pos,&planePos);   // a grid layer inside the box
  int at=LayerAt(selectedLayer);
  if (at>=0 && PlanarType(layers[at].type))
  {
    PlotLayer moved=layers[at];
    moved.plane=planeC->currentIndex(); moved.plane_pos=planePos;
    const QString was=moved.key,key=LayerKey(moved);
    if (key!=was)
    {
      if (LayerAt(key)>=0) RemoveLayer(key);   // it takes the place of the layer already on that plane, as Build would
      at=LayerAt(was);
      for (Surface *s:plotter->surface) if (s->layer==was.toStdString()) s->layer=key.toStdString();
      moved.key=key; layers[at]=moved; selectedLayer=key;
    }
    double lo=0.0,hi=0.0; bool rescale=false;
    for (int i=0;i<plotter->NSurf();i++)
    {
      Surface *s=plotter->surface[i];
      if (s->layer!=key.toStdString()) continue;
      plotter->SetPlane(i,plotter->plane_axis,plotter->plane_point);
      const Surface *source=s;
      const shared_ptr<SurfaceFieldData> f=source->color_field ? source->color_field : source->field;
      const int a=plotter->plane_axis;
      if (layers[at].autoscale && f && f->valid)
        rescale=Percentiles(Slice(plotter->grid,f->scalar,a,plotter->plane_point,CutU(a),CutV(a)),lo,hi);
    }
    if (rescale) { ScaleLayer(at,lo,hi,true); SetScale(lo,hi); }
    RefreshLayers();
  }
  viewer->Redraw();
}

// The frame changed: an automatic box is set again in it, and the plane of the selectors goes to its default.
void WinPlot::FrameChanged()
{
  double o[3],e[3][3];
  if (frameC->currentIndex()==1 && !BoxFrame(o,e))
  {
    if (agv) agv->Report("Three atoms: choose three different atoms that are not on one line");
    const QSignalBlocker quiet(frameC); frameC->setCurrentIndex(0);
  }
  AdjustBox();
  planePos=PlaneDefault(PlaneNormal(planeC->currentIndex())); ShowPlane();
  viewer->Redraw();
}

// The atoms of the frame, as the reference list names them; a frame whose atoms are gone goes back to the laboratory.
void WinPlot::FillFrameAtoms()
{
  System *sys=agv?agv->sys:0;
  const int n=(sys && sys->mol) ? sys->mol->Natom() : 0;
  QStringList atoms;
  for (int i=0;i<n;i++) atoms<<QString("%1%2").arg(QString(sys->mol->atom[i]->label).remove(QRegularExpression("\\d+$"))).arg(i+1);
  bool lost=false;
  for (int c=0;c<3;c++)
  {
    const int was=frameAtom[c]->currentIndex();
    const QSignalBlocker quiet(frameAtom[c]);
    frameAtom[c]->clear(); frameAtom[c]->addItems(atoms);
    if (was>=n) lost=true;
    frameAtom[c]->setCurrentIndex(was>=0 && was<n ? was : std::min(c,n-1));
  }
  double o[3],e[3][3];
  if (frameC->currentIndex()==1 && (lost || !BoxFrame(o,e)))
  {
    if (agv) agv->Report("Three atoms: the frame atoms changed; the box is on the laboratory axes");
    const QSignalBlocker quiet(frameC); frameC->setCurrentIndex(0);
    ShowPlane();
  }
}

QString WinPlot::DescribePlane() const
{
  double o[3],e[3][3],step;
  const bool atoms=BoxFrame(o,e);
  const int a=PlaneNormal(planeC->currentIndex());
  QString text=QString("frame %1 plane %2 pos %3 layer %4/%5 start %6 step %7 preview %8 outlines")
    .arg(atoms?"atoms":"lab").arg(planeC->currentText()).arg(planePosS->value(),0,'f',3).arg(planeSlider->value())
    .arg(planeSlider->maximum()).arg(PlaneStart(a,&step),0,'f',3).arg(step,0,'f',3).arg(plotter->plane_preview);
  for (const pair<int,int>& p:plotter->FramedPlanes()) text+=QString(" %1:%2").arg(p.first).arg(p.second);
  if (atoms) text+=QString(" origin %1,%2,%3 normal %4,%5,%6").arg(o[0],0,'f',3).arg(o[1],0,'f',3).arg(o[2],0,'f',3)
                     .arg(e[2][0],0,'f',3).arg(e[2][1],0,'f',3).arg(e[2][2],0,'f',3);
  return text;
}

void WinPlot::ScaleLayer(int at,double lo,double hi,bool automatic)
{
  PlotLayer &l=layers[at];
  l.scale[0]=lo; l.scale[1]=hi; l.scale[2]=(hi-lo)/20; l.autoscale=automatic;
  for (int i=0;i<plotter->NSurf();i++)
  {
    Surface *s=plotter->surface[i];
    if (s->layer!=l.key.toStdString()) continue;
    for (int k=0;k<3;k++) s->scale[k]=l.scale[k];
    plotter->SetColourMap(i,l.cmap);   // rehace solo el dibujo
  }
  viewer->Redraw();
}

// MIN/MAX del campo elegido; la capa mapeada elegida cambia con ellos
void WinPlot::ApplyRange(bool percentiles)
{
  const QString field=CurrentField();
  if (field.isEmpty()) return;
  Surface probe(agv->sys,plotter->grid);
  if (!SampleField(field,ColourSpeciesForField(field,typea),field.contains("SPIN DENSITY")||field.contains("SPIN RESPONSE")?2:spina,probe)) return;
  ShowPlane();
  double lo=probe.Minimum(),hi=probe.Maximum();
  if (percentiles && !FieldScale(probe,plotter->CurrentPlotType(),lo,hi)) return;
  if (hi<=lo) return;
  cminS->setValue(lo); cmaxS->setValue(hi); cstepS->setValue((hi-lo)/20);
  const int at=LayerAt(selectedLayer);
  if (at>=0 && MappedType(layers[at].type) && layers[at].field==field) { ScaleLayer(at,cminS->value(),cmaxS->value(),percentiles); RefreshLayers(); }
}

// la capa plana elegida; si no, la ultima visible
const PlotLayer* WinPlot::CutLayer() const
{
  const PlotLayer *found=0;
  for (const PlotLayer &l:layers)
  {
    if (!PlanarType(l.type) || !l.visible || l.pending) continue;
    if (l.key==selectedLayer) return &l;
    found=&l;
  }
  return found;
}

void WinPlot::ChooseCut()
{
  if (selectedLayer!=cutKey) ChooseLayer(cutKey);
}

void WinPlot::UpdateCut()
{
  const PlotLayer *l=CutLayer();
  const Surface *s=0;
  for (int i=0;l && i<plotter->NSurf();i++) if (plotter->surface[i]->layer==l->key.toStdString()) s=plotter->surface[i];
  const shared_ptr<SurfaceFieldData> f=!s ? shared_ptr<SurfaceFieldData>() : (s->color_field ? s->color_field : s->field);
  const Grid *g=plotter->grid;
  if (!f || !f->valid || f->grid_revision!=g->revision || cutClosed) { if (cut) cut->hide(); return; }
  if (!cut)
  {   // panel propio junto al visor, sin reubicar el widget gl
    QWidget *host=viewer->parentWidget();
    QSplitter *split=qobject_cast<QSplitter*>(host);
    QBoxLayout *box=host ? qobject_cast<QBoxLayout*>(host->layout()) : 0;
    if (!split && !box) return;
    cut=new CutPanel(host);
    viewer->setMinimumWidth(240);   // caben visor y corte sin estrechar los docks a 1366
    if (split) split->insertWidget(1,cut); else { box->addWidget(cut,1); box->setStretchFactor(viewer,1); }
    for (int p=0;p<3;p++) connect(cut->plane[p],&QPushButton::clicked,this,[this,p](){
      ChooseCut(); planeC->setCurrentIndex(p); MovePlane(PlaneDefault(PlaneNormal(p))); UpdateCut(); });
    connect(cut->slider,&QSlider::valueChanged,this,[this](int k){ ChooseCut(); planeSlider->setValue(k); });
    connect(cut->close,&QToolButton::clicked,this,[this](){ cutClosed=true; cut->hide(); });
    connect(cut->percentiles,&QPushButton::clicked,this,[this](){
      const int at=LayerAt(cutKey);
      if (at<0 || cut->canvas->data.value.empty()) return;
      double lo,hi;
      if (Percentiles(cut->canvas->data.value,lo,hi)) { ScaleLayer(at,lo,hi,true); RefreshLayers(); }
    });
  }
  // con sitio a lo ancho va al lado del visor; si no, debajo
  if (QBoxLayout *box=qobject_cast<QBoxLayout*>(cut->parentWidget()->layout()))
    box->setDirection(cut->parentWidget()->width()>=cut->parentWidget()->height() ? QBoxLayout::LeftToRight : QBoxLayout::TopToBottom);
  cutKey=l->key;

  const int a=s->plane_axis,u=CutU(a),v=CutV(a),layer=std::max(0,std::min(s->plane_layer,g->npoint[a+1]-1));
  double o[3],e[3][3],step;
  BoxFrame(o,e);
  const Vector &zero=g->vertex[0];
  const auto along=[&](double x,double y,double z,int c){ return (x-o[0])*e[c][0]+(y-o[1])*e[c][1]+(z-o[2])*e[c][2]; };
  const double pos=PlaneStart(a,&step)+layer*step;
  CutData d;
  d.value=Slice(g,f->scalar,a,layer,u,v);
  d.nu=g->npoint[u+1]; d.nv=g->npoint[v+1];
  d.u0=along(zero.x,zero.y,zero.z,u); d.v0=along(zero.x,zero.y,zero.z,v);
  PlaneStart(u,&d.du); PlaneStart(v,&d.dv);
  d.lo=s->scale[0]; d.hi=s->scale[1]; d.step=s->scale[2];
  static const char * const names[3]={"x","y","z"};
  d.uname=names[u]; d.vname=names[v];
  d.unit=FieldUnit(l->field);
  PlotLayer named=*l; named.plane_pos=pos;
  d.title=LayerLabel(named).remove(QString::fromUtf8(" · ")+l->type);
  const Surface copy(*s);   // escala y paleta aunque la capa se borre
  d.colour=[this,copy](double x,double *rgb){ plotter->ColourOf(&copy,x,rgb); };
  for (int i=0;agv->sys->mol && i<agv->sys->mol->Natom();i++)
  {
    const Atom *atom=agv->sys->mol->atom[i];
    d.atoms.push_back({QString(atom->label).remove(QRegularExpression("\\d+$")),along(atom->x,atom->y,atom->z,u),
                       along(atom->x,atom->y,atom->z,v),std::fabs(along(atom->x,atom->y,atom->z,a)-pos)});
  }
  cut->Show(d,2-a,layer,g->npoint[a+1],pos);
  cut->show();
}

// superficie del cuadro del visor: la elegida o la primera visible
static const PlotLayer* PhaseLayer(const vector<PlotLayer> &layers,const QString &chosen)
{
  const PlotLayer *found=0;
  for (const PlotLayer &l:layers)
  {
    if (l.type!=typenames[ISO] || !l.visible || l.pending || !l.replay) continue;
    if (l.key==chosen) return &l;
    if (!found) found=&l;
  }
  return found;
}

bool WinPlot::HasPhaseLegend() const { return PhaseLayer(layers,selectedLayer)!=0; }

int WinPlot::PaintPhaseLegend(QPainter &p,const QColor &ink,int width) const
{
  const PlotLayer *l=PhaseLayer(layers,selectedLayer);
  if (!l) return 0;
  const bool wave=l->field.contains("WAVEFUNCTION"),two=l->color[1][0]>=0.0;
  QStringList parts;
  if (!GlobalField(l->field)) parts << tr(l->particle.toUtf8().constData());
  parts << tr(l->channel.toUtf8().constData());
  if (Indexed(l->field)) parts << QString::number(l->orbital);
  parts << FieldUnit(l->field);
  struct Line { QString text; int part; };
  vector<Line> lines={{tr(l->field.toUtf8().constData()),-1},{parts.join(QString::fromUtf8(" · ")),-1}};
  if (l->color[0][0]>=0.0) lines.push_back({(two?(wave?tr("phase +"):tr("positive"))+"  ":QString())+QString("ISO %1").arg(l->iso),0});
  if (two) lines.push_back({(wave?tr("phase −"):tr("negative"))+QString::fromUtf8("  ISO −%1").arg(l->negative_iso),1});
  const auto from=agv->qm->results.settings.find(l->field.contains("RESPONSE") ? "response_density" : "response_fields");
  if (from!=agv->qm->results.settings.end() && (l->field.startsWith("FUKUI") || l->field.startsWith("SOFTNESS") || l->field.contains("RESPONSE")))
    lines.push_back({tr("Perturbation: ")+QString::fromStdString(from->second),-1});
  lines.push_back({tr("opacity %1 %").arg(l->opacity)+(wave?QString::fromUtf8(" · ")+tr("colour is not charge"):QString()),-1});
  const int high=p.fontMetrics().height()+2;
  p.setPen(ink);
  for (size_t i=0;i<lines.size();i++)
  {
    const int y=8+int(i)*high;
    int x=10;
    if (lines[i].part>=0)
    {
      const double *c=l->color[lines[i].part];
      p.fillRect(x,y+3,high-7,high-7,QColor::fromRgbF(c[0],c[1],c[2])); x+=high;
    }
    p.drawText(x,y+p.fontMetrics().ascent(),p.fontMetrics().elidedText(lines[i].text,Qt::ElideRight,width-x-8));
  }
  return 8+int(lines.size())*high;
}

// The layer whose scale the legend draws, as its row names it.
QString WinPlot::LegendTitle() const
{
  const Surface *s=plotter->LegendSurface();
  const int at=s?LayerAt(QString::fromStdString(s->layer)):-1;
  return at>=0?LayerLabel(layers[at]):QString();
}

bool WinPlot::WriteImage(const QString& path)
{
  const int s=1<<imageScale->currentIndex();
  QString err;
  if(!viewer->SaveImage(path,s,imageLegend->isEnabled() && imageLegend->isChecked(),&err)){
    if(agv)agv->Report("Image not written: %s",err.toUtf8().constData());
    return false;
  }
  if(agv)agv->Report("Image written: %s (%d × %d pixels)",QFile::encodeName(path).constData(),viewer->width()*s,viewer->height()*s);
  return true;
}

// Next to the input or .agvchk read last, named after it and the first shown layer.
void WinPlot::AskImage()
{
  const QFileInfo opened(agv?agv->opened_file:QString());
  QString name=opened.fileName().isEmpty()?QString("agave"):opened.completeBaseName();
  for(const PlotLayer& l:layers)if(l.visible && !l.pending){name+="_"+LayerLabel(l);break;}
  name=name.replace(QRegularExpression("[^A-Za-z0-9.+-]+"),"_");
  const QDir dir=opened.fileName().isEmpty()?QDir::current():opened.absoluteDir();
  QString fn=QFileDialog::getSaveFileName(this,tr("Save image"),dir.filePath(name+".png"),tr("PNG image (*.png)"));
  if(fn.isEmpty())return;
  if(!fn.endsWith(".png",Qt::CaseInsensitive))fn+=".png";
  WriteImage(fn);
}

#endif
