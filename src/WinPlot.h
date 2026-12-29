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

#ifndef AGV_WINPLOT_H
#define AGV_WINPLOT_H

#include <QTabWidget>
#include <memory>
#include <vector>
#include <string>

#include <QString>
#include <QStringList>
#include <QWidget>

#include <Vector.h>
#include <PlotTypes.h>

using namespace std;

class QListWidget;
class GuiSection;
class QVBoxLayout;
class QDoubleSpinBox;
class QCheckBox;
class QRadioButton;
class QComboBox;
class QSpinBox;
class QLabel;
class QColor;
class QPushButton;
class QSlider;
class QToolButton;

class Plotter;
class CutPanel;
class QPainter;
class Agave;
class Viewer;
class Vector;
class Surface;

// One Rendering layer (contract 5.1): what Build was given, enough to build it again.
struct PlotLayer
{
  QString key;                                     // field + particle + channel + orbital + type
  QString field, particle, channel, type, style;   // as the selectors show them
  int orbital, reference;                          // one-based, as the selectors show them
  double iso, negative_iso;
  double scale[3];                                 // MIN, MAX, STEP of the colour map and contours
  ColourMap cmap;                                  // palette and normalization of the colour map
  double color[2][3];                              // positive (or only) part, negative part; red < 0: no such part
  int opacity;                                     // percent
  bool visible;
  bool pending;                                    // read from an .agvchk, not computed yet
  bool replay;                                     // false: Final − initial, which Build cannot repeat
  int plane;                                       // Coloured Plane and Contours (gate U3c-4b): XY, XZ or YZ of the box frame,
  double plane_pos;                                // at this many bohr from the frame origin; nan: through the centre of the box
  bool initial=false;                              // sampled from the initial state
  bool autoscale;                                  // MIN/MAX por percentiles: siguen al plano; no va en la receta
};

// One live update (gate U3c-1b): the surfaces of the shown layers as they were then.
struct PlotFrame
{
  QString label;
  vector<shared_ptr<Surface> > surfaces;
  size_t bytes;   // of its sampled fields, counted once per surface
};

class WinPlot : public QWidget
{
  Q_OBJECT

  public:
    WinPlot( Agave* , Viewer* );

    Agave *agv;
    Viewer *viewer;
    Plotter *plotter;

    vector<double> temp;

    vector<PlotLayer> layers;
    void LoadedCheckpoint(void);   // layers of the .agvchk: eye off, computed when shown
    void StoreLayers(bool);        // recipe into (true) or out of (false) qm->results.settings
    void RefreshLayers(void);
    void RebuildLayers(bool,bool build=true);   // the system changed: shown layers are built again (or only wait, still wanted), hidden ones wait
    void StaleLayers(void);        // the box changed: every layer waits for its eye
    void ShowLayer(const QString&,bool);
    void ColourLayer(const QString&,int,const QColor&);
    void ChangeColourMap(void);    // gate U3c-3a: the selectors give the map of the next Plot and retouch the chosen layer
    void CustomColour(int,const QColor&);
    void RemoveLayer(const QString&);
    void ChooseLayer(const QString&);
    QString DescribeLayers(void) const;   // selftest

    vector<PlotFrame> frames;      // in memory only, never in the .agvchk
    void NewRun(void);             // an SCF is set up: old surfaces and frames go, shown layers stay wanted
    QWidget *Frames(void) const { return framePane; }   // Telemetry shows it
    void RefreshFrames(void);
    int LiveEvery(void) const;     // cycles between updates during an SCF; 0: none
    double LiveFrame(const QString&,bool add_current=false);   // rebuilds the shown layers, keeps a frame; seconds
    QString WallWarning(void) const;
    QString DescribeFrames(void) const;   // selftest

    // The one spin channel control: only the channels the field, the particle and the reference allow.
    QComboBox *SpinSelector(void) const { return spinSelector; }

    // Fields and selectors (gate U3c-2): a field is listed only while it can be computed.
    void SetPolarizability(const double alpha[3][3]);
    void RefreshFields(void);
    bool SelectField(const QString&);
    QString CurrentField(void) const;
    QString DescribeFields(void) const;   // selftest
    QString DescribePlane(void) const;    // selftest

    // leyenda de la superficie en el visor; false: no hay nada que decir
    bool HasPhaseLegend(void) const;
    int PaintPhaseLegend(QPainter&,const QColor&,int) const;   // bottom; 0: none

    // Image (gate U3c-5): a PNG of the scene on white, with the scale and legend of the Image box.
    QString LegendTitle(void) const;   // name of the layer the legend shows
    bool WriteImage(const QString&);   // reports in the status bar

  public slots:

    void AskImage(void);   // the save dialog, then WriteImage
    void PlotDifference(void);
    void SelectEndpoint(int);
    void ResetEndpoints(void);
    void AdjustBox(void);       // Molecule + margin
    void ChangeLineWidth( int );
    void ChangePointSize( int );
    void ChangeBox( double );
    void FitBox(void);          // caja sin mover la camara
    void ChangeMesh( double );
    void ChangeSpecies(const QString &);
    void ChangeSpin( const QString &);
    void ChangeOrbitalNumber( int );
    void UpdateFieldControls(void);
    void SetupPlot(void);
    void ShowFrame(int);
    void BuildPlot(void);
    void SeeThrough(const QString&);
    bool NuclearLayer(const std::string&) const;   // nube de proton o hidrogeno
    void AddLayer(void);        // Build, and unless kept it takes the place of the layer of its particle
    bool HasSelectedField(void) const;

  protected:

    void NewList( const QStringList& , const QString& );
    void SetupBox( QVBoxLayout* , QVBoxLayout* );
    bool event( QEvent* ) override;

    QStringList Channels(const QString&,int,QString *why=0) const;   // of a field for a species type, as the selector names them
    QStringList Particles(const QString&,QString *why=0) const;
    QString WhyNot(const PlotLayer&) const;                          // empty: the layer can be built now
    QString fieldState, lostField;
    bool wasOrbital;
    QComboBox *orbitalList, *referenceList;
    QLabel *speciesLabel,*endpointLabel,*fukuiNote,*noInitial;

    PlotLayer Recipe(void) const;
    void AdoptLayer(int,PlotLayer);
    void PaintLayer(const PlotLayer&);
    bool LoadSelectors(const PlotLayer&);
    void LoadColourMap(const ColourMap&);
    int DensityChannel(void) const;   // of the density that gives Coloured Iso-Density its shape
    int LayerAt(const QString&) const;
    QString FieldKey(void) const;     // field, particle, channel, orbital and reference of the selectors
    QString scaleOwner;               // the field whose MIN/MAX the user set; any other field takes its own range
    bool scaleGuard=false;
    QString isoOwner;                 // the field whose ISO the user set; any other field takes ISO from its range
    bool isoGuard=false,redrawing=false;
    void SetScale(double,double);     // MIN, MAX and STEP from a field, not from the user
    bool FieldScale(const Surface&,int,double&,double&) const;   // percentiles 2-98 de lo que se va a pintar
    void SetIso(double,double);
    double Iso(void) const;                          // of the column of the selected particle
    void SetLayerIso(const QString&,double);         // redraws that layer alone
    const PlotLayer* IsoLayer(int) const;
    void RefreshIso(void);
    void SetupIso(QVBoxLayout*);
    QCheckBox *muCheck=0,*alphaCheck=0,*tdCheck=0; int tdState=1; QLabel *momentsText=0; const void *alphaSystem=0; unsigned long long alphaRevision=0;
    void ShowMoments(void);
    QWidget *isoColumn[4]={};                        // one per particle, the order of species_names
    QLabel *isoName[4],*isoUnit[4];
    QSlider *isoSlider[4];
    QDoubleSpinBox *isoBox[4];
    QString isoLayer[4],builtKey;
    QCheckBox *keepLayers;
    void ScaleLayer(int,double,double,bool);
    void ApplyRange(bool);            // boton 2-98 %
    void ShowReasons(void);
    void UpdateCut(void);
    const PlotLayer* CutLayer(void) const;
    void ChooseCut(void);
    CutPanel *cut;
    QString cutKey;
    bool cutClosed;
    QLabel *fieldReasons;
    QWidget *stepRow;
    QWidget *reasonsSlot;                            // their place when no question is open
    vector<QString> reasons;          // por pregunta
    QLabel *responseSummary=nullptr;   // que campos de respuesta trae el estado y si certifican
    QPushButton *copyKeys=nullptr;
    QString DescribeResponse() const;
    bool SampleField(const QString&,int,int,Surface&);   // from the cache or computed

    QString selectedLayer;
    QWidget *layerBox;
    QLabel *layerCount;
    QPushButton *layerClear;
    QWidget *framePane,*frameRow;
    QSlider *frameSlider;
    QLabel *frameLabel,*frameNone;
    QComboBox *typeSelector, *styleSelector, *paletteC, *scaleC, *bandsC;
    QToolButton *customB[2];

    int line_width;
    int typea;
    int spina;
    int orba;
    int point_size;

    std::string finalState;
    QComboBox *endpointBox, *spinSelector, *speciesSelector;
    QSpinBox *pairReference, *orbitalSelector;
    QLabel *spinLabel, *pairReferenceLabel, *orbitalLabel, *fieldHelp;
    QDoubleSpinBox *cminS;
    QDoubleSpinBox *cmaxS;
    QDoubleSpinBox *cstepS;
    QDoubleSpinBox *meshS;
    // caja: molecula + margen, una para todas las capas
    double lattice[12];
    QDoubleSpinBox *boxMargin;
    QLabel *boxInfo;
    void SetBox(const double*);   // the 12 numbers, at once
    void ShowBoxInfo(void);
    // Plane (gate U3c-4b): the frame of the box is the laboratory or three atoms; each planar layer keeps its own plane.
    QComboBox *planeC, *frameC, *frameAtom[3];
    QComboBox *imageScale;
    QCheckBox *imageLegend;
    QSlider *planeSlider;
    QDoubleSpinBox *planePosS;
    double planePos;   // of the selectors, in bohr as given; drawn at the nearest grid layer inside the box
    bool BoxFrame(double[3],double[3][3]) const;
    void SetFrameBox(double*,const double*);
    double PlaneStart(int,double*) const;
    int PlaneLayer(int,double,double *drawn=0) const;
    double PlaneDefault(int) const;
    void ShowPlane(void);
    void MovePlane(double);
    void FrameChanged(void);
    void FillFrameAtoms(void);
    QTabWidget *fieldTabs=nullptr;
    static const int RESPONSE_TAB=3;
    vector<bool> answers;            // has some field that can be computed
    int page=0;
    void OpenTab(int);
    void FitList(int);
    vector<QListWidget*> listados;
    vector<double> grdval;
    vector<double> grdvaldegen;
    vector<Vector> grdvec;
    vector<Vector> grdvecdegen;
};

#endif  // AGV_WINPLOT_H

#endif
