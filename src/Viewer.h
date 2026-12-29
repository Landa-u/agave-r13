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

#ifndef AGV_VIEWER_H
#define AGV_VIEWER_H


#include <vector>
#include <set>
#include <QWheelEvent>
#include <QtOpenGL/QtOpenGL>

#include <Vector.h>
//Qt5 porting
#include <QtPrintSupport/QPrinter>
#include <QtPrintSupport/QPrintDialog>

using namespace std;

class wheelEvent;

class Plotter;
class Agave;
class System;

class Viewer : public QGLWidget
{
  Q_OBJECT

  public:
    // momento dipolar (flecha) y polarizabilidad (elipsoide), en bohr desde origin
    struct Moments { bool show_mu=false,show_alpha=false,show_delta=false,show_td=false; double td[3]={0,0,0}; double delta[3]={0,0,0},delta_origin[3]={0,0,0}; double origin[3]={0,0,0},mu[3]={0,0,0},alpha[3][3]={{0}}; } moments;
    void DrawMoments(void);
    Viewer( Agave*, System* );

    Agave *agv;
    System *sys;
    Plotter* plotter;
    double trans[3];
    double scale;
    double light_azimuth=45.0,light_elevation=35.0;   // degrees from the line of sight; the light follows the camera (gate U3c-3b)
    GLdouble rot[16];
    vector<vector<size_t> > monitored_bonds;
    vector<vector<size_t> > monitored_angles;
    vector<vector<size_t> > monitored_dihedrals;
    int SelectedAtom(size_t);
    std::set<int> hidden_atoms;
    bool drawing=false;
    int draw_anchor=-1,last_picked=-1;
    int press_x=0,press_y=0;
    void ClearSelection();
    const vector<size_t>& SelectedAtoms() const { return selected_atoms; }
    void SetSelection(const vector<size_t>& s) { selected_atoms=s; }
    void ToggleSelection(int);   // ctrl+click: add or drop, keeps click order
    void SelectOnly(int);
    void DrawPoint(int,int);
    bool AtomVisible(int i) const {return hidden_atoms.count(i)==0;}

    // Gate U3c-5: the scene on white at scale times the viewer's pixels, legend if asked, as PNG; false with why in err.
    QImage Grab();   // cuadro del visor dibujado en un fbo
    bool SaveImage(const QString&,int,bool,QString*);
    void DrawStrings( void );
    void DrawSurfaces( void );
    void FitToScene(void);
    bool MoleculeBounds(double*) const;   // x0,y0,x1,y1 de los átomos en píxeles del visor; false sin átomos
    void PickAtom( void );
    void PickSurface( void );
    void Project( void );
    void Rotate( double , double , double , double );
    void ResetRotation(void);
    void Write(char*,Vector,size_t);
    void ZoomIn( void );
    void ZoomOut( void );

  public slots:
 
    void ChangeTags(const QString&);
    void Redraw(void);
    void SetMoleculeVisible(bool);
    // Observatory theme: night-blue to charcoal gradient behind the scene,
    // light legend/tag ink.  false restores the classic white canvas.
    void SetObservatoryTheme(bool);
    // fondo blanco para capturas; sobrevive a los cambios de tema
    void SetWhiteBackground(bool);
    void SaveSelection(int);
    void wheelEvent(QWheelEvent *event);

  protected:

    double tag_color[4];
    QString tag_type;
    /*
    QString arrow_type;
    QPrinter *printer;
    */
    int mouse[2];
    vector<size_t> selected_atoms;
    bool ctrl_pick=false;
    float view_width;
    float view_height;
    float view_far;
    float view_near;
    double scene_center[3];

    void initializeGL( void );
    void resizeGL( int , int );
    void paintGL( void );

    double bg[4];
    bool molecule_visible;
    bool gradient_background=false;
    bool white_canvas=false;
    bool theme_requested=false;
    float gradient_top[3]={0.071f,0.098f,0.188f};     // #121930 night blue
    float gradient_bottom[3]={0.051f,0.055f,0.071f};  // #0D0E12 charcoal
    QColor legend_ink=QColor(35,43,51);
    void DrawBackgroundGradient(void);
    void PaintScene(void);
    void DrawLegend(QPainter&,int,int,int,int);   // painter, size, scale, top used
    struct Label { double x,y; QString text; QFont font; };
    vector<Label> *labels=0;   // while an image is written, Write collects the atom labels here
    QSize image_size;          // and the scene is drawn on its pixels

  protected slots:

    void keyPressEvent( QKeyEvent* );
    void mousePressEvent( QMouseEvent* );
    void mouseMoveEvent( QMouseEvent* );
    void mouseReleaseEvent( QMouseEvent* );
};

#endif  // AGV_VIEWER_H

#endif // BATCH
