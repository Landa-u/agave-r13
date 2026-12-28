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
#ifndef AGV_PLOTTER_H
#define AGV_PLOTTER_H

#include <QtGui>

#include <map>
#include <memory>
#include <string>
#include <vector>

#include <Vector.h>
//Qt5 port
#include <QtWidgets/QToolButton>

#include <PlotTypes.h>

extern const char* stylenames[NPLOT_STYLES];
extern const char* typenames[NPLOT_TYPES];
extern const char* palettenames[NPALETTES];
extern const char* normnames[3];

// Colour of the palette at t in [0,1]: the one function behind the surfaces, the legend,
// the palette selector and the layer swatches.
void PaletteRGB(const ColourMap&,double,double*);

using namespace std;

class Grid;
class Agave;
class Surface;
struct SurfaceFieldData;

class Plotter : public QWidget
{
  Q_OBJECT

  public:
    Plotter(Agave*);
    ~Plotter();

    Agave *agv;
    Grid *grid;
    vector<Surface*> surface;
    map<string, shared_ptr<SurfaceFieldData> > field_cache;
    double fmin;
    double fmax;
    double fstep;
    double adjust_max;
    double adjust_min;
    bool use_lists;
    int pair_reference_atom;
    ColourMap cmap;   // of the next Plot; a built surface keeps its own
    double gloss;     // 0..1, every surface: Light box of the Rendering dock (gate U3c-3b)
    int plane_axis;   // of the next Plot: Coloured Plane and Contours draw grid layer plane_point normal to box axis plane_axis+1
    int plane_point;
    bool plane_preview;   // the plane of the next Plot is outlined too, while its slider is held (gate U3c-4b)
    bool plane_frames;    // outlines in the viewer; off for an image file
    float pen=1.0f;       // line and point sizes times this: the scale of an image file (gate U3c-5)
    void SetPlane(int,int,int);
    void DrawPlaneFrames(void);
    vector<pair<int,int> > FramedPlanes(void);   // axis and layer of each outline drawn
    int CurrentPlotStyle(void) const;

    //void Adjust(double*);
    void Clear(void);
    void KeepSurfacesFrom(int);
    void DiscardSurfacesFrom(int);
    void DropLayer(const string&,int);
    void SetOpacity(int,double);
    void SetIsoValue(const string&,double);   // every surface of a layer, keeping its sign
    void SetColourMap(int,const ColourMap&);
    void ClearFieldCache(void);
    void StoreField(const string&,const shared_ptr<SurfaceFieldData>&);
    size_t FieldCacheBytes(void) const;
    bool ColourLegend(double*,double*,int*) const;
    const Surface* LegendSurface(void) const;
    void ColourAt(double,double*) const;
    void ColourOf(const Surface*,double,double*) const;   // con la escala y paleta de esa superficie
    void GetColor( int , double* );
    void DoSurface( int );
    void SetColor( int , double* );
    int NSurf( void ); 
    int CurrentPlotType(void) const;

  signals:

    void Cleared(void);

  public slots:

    void ChangeStyle( const QString & );
    void ChangeType( const QString & );
    void ChangeContourMin( double );
    void ChangeContourMax( double );
    void ChangeContourStep( double );
    void RequestPlot(const QString&,int,int,int,double,bool);  
    void RequestPlotWithColor(const QString&,int,int,int,double,bool,
                              const QString&,int,int,int);

  protected:


    void Build(int);
    //void WriteCubeFile(int);
    void PlotISO(int);
    void PlotCURVE(int);
    void PlotCOLOURED_ISO(int);
    void PlotCOLOURED_PLANE(int);
    void PlotCONTOUR(int);
    void TBox(double iso,double t[3][5][3],int* nt);
    void LBox(double iso,double l[2][2][3],int* nl);
    void GetNormals(int,double t[3][5][3], double tn[3][5][3],int);
    void RealToRGB(double,double*);
    double ScaleColourValue(double) const;
    void InvalidateSurfaceLists(void);

    int line_width;
    int point_size;
    int style;
    int type;

    double grdval[8];
    Vector grdvec[8];
};

#endif  // AGV_PLOTTER_H
