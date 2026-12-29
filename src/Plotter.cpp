#include <cmath>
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

#include <algorithm>
#include <math.h>
#include <cstring>
#include <strings.h>
#include <iostream>
#include <fstream>
#include <iomanip>

#include <QtWidgets>
#include <QOpenGLShaderProgram>

#include <Parameter.h>
#include <Global.h>
#include <Plotter.h>
#include <Viewer.h>
#include <WinPlot.h>
#include <Agave.h>
#include <Vector.h>
#include <Grid.h>
#include <Species.h>
#include <Surface.h>
#include <System.h>
#include <Time.h>
#include <Math.h>
#include <Units.h>

static const double MAXCONTOURS=200.0;   // niveles máximos de Contours
const char* stylenames[NPLOT_STYLES] = {"Solid","Points", "Translucent", "Mesh"};
const char* typenames[NPLOT_TYPES] = {"Isosurface","Contours",
"Coloured Iso-Density","Coloured Plane","Curve"};
const char* palettenames[NPALETTES] = {"Thermal","Blue","Red","Green","Viridis","Magma",
"Blue-white-red","Green-white-purple","Custom"};
const char* normnames[3] = {"Linear","Symmetric signed","Signed log"};

// Anchors at equal steps of t, joined by straight lines. Thermal is the map AGAVE always had.
static const double thermal_anchors[3][3]={{0,0,1},{0,1,0},{1,0,0}};
static const double blue_anchors[2][3]={{0.93,0.95,1.0},{0.0,0.15,0.6}};
static const double red_anchors[2][3]={{1.0,0.93,0.9},{0.6,0.0,0.05}};
static const double green_anchors[2][3]={{0.92,0.98,0.92},{0.0,0.4,0.1}};
static const double viridis_anchors[9][3]={{0.267,0.005,0.329},{0.278,0.176,0.482},{0.231,0.322,0.545},
  {0.173,0.447,0.557},{0.129,0.569,0.549},{0.157,0.682,0.502},{0.369,0.788,0.384},{0.678,0.863,0.188},{0.992,0.906,0.145}};
static const double magma_anchors[9][3]={{0.0,0.0,0.016},{0.114,0.067,0.278},{0.318,0.071,0.486},
  {0.514,0.149,0.506},{0.718,0.216,0.475},{0.906,0.322,0.388},{0.988,0.537,0.38},{0.996,0.769,0.533},{0.988,0.992,0.749}};
static const double bwr_anchors[3][3]={{0.13,0.4,0.67},{1,1,1},{0.7,0.09,0.17}};
static const double gwp_anchors[3][3]={{0.106,0.471,0.216},{1,1,1},{0.463,0.165,0.514}};

void PaletteRGB(const ColourMap& map,double t,double *rgb)
{
  static const struct { const double (*a)[3]; int n; } table[NPALETTES-1]={
    {thermal_anchors,3},{blue_anchors,2},{red_anchors,2},{green_anchors,2},
    {viridis_anchors,9},{magma_anchors,9},{bwr_anchors,3},{gwp_anchors,3}};
  const bool custom=(map.palette<0 || map.palette>=NPALETTES-1);
  const double (*a)[3]=custom ? map.custom : table[map.palette].a;
  const int n=custom ? 2 : table[map.palette].n;
  t=(t>0.0 ? (t<1.0 ? t : 1.0) : 0.0);   // also sends nan to the low end
  if (map.bands>1) t=(MIN(map.bands-1,(int)(t*map.bands))+0.5)/map.bands;
  t*=(n-1);
  const int i=MIN(n-2,(int)t);
  const double u=t-i;
  for (int k=0;k<3;k++) rgb[k]=a[i][k]+u*(a[i+1][k]-a[i][k]);
}

using namespace std;

Plotter::Plotter(Agave *iagv)
{
  agv = iagv;

  surface.clear();
  grid = new Grid();
  type = ISO;
  style = SOLID_STYLE;
  use_lists = true;
  pair_reference_atom=0;
  point_size = 3;
  line_width = 2;
  gloss = 0.0;
  fmin = -1.0;
  fmax = 1.0;
  fstep = 0.1;
  adjust_min = 0.0;
  adjust_max = 0.0;
  plane_axis = 2;
  plane_point = 0;
  plane_preview = false;
  plane_frames = true;
}


Plotter::~Plotter()
{
  blockSignals(true);   // Clear() must not reach WinPlot from a destructor
  Clear();
  delete grid;
  grid = 0;
}

int Plotter::NSurf()
{
  return (int) surface.size();
}

int Plotter::CurrentPlotType() const { return type; }
int Plotter::CurrentPlotStyle() const { return style; }

// vidrio: alfa baja de frente y llena en el borde, con la luz del visor
static QOpenGLShaderProgram* Glass()
{
  QOpenGLContext *ctx=QOpenGLContext::currentContext();
  if (!ctx) return 0;
  QOpenGLShaderProgram *p=ctx->findChild<QOpenGLShaderProgram*>("agaveGlass",Qt::FindDirectChildrenOnly);
  if (!p)   // uno por contexto; muere con el
  {
    p=new QOpenGLShaderProgram(ctx); p->setObjectName("agaveGlass");
    p->addShaderFromSourceCode(QOpenGLShader::Vertex,
      "varying vec3 n,e; varying vec4 c;"
      "void main(){ gl_Position=ftransform(); n=gl_NormalMatrix*gl_Normal;"
      " e=vec3(gl_ModelViewMatrix*gl_Vertex); c=gl_Color; }");
    p->addShaderFromSourceCode(QOpenGLShader::Fragment,
      "varying vec3 n,e; varying vec4 c;"
      "void main(){ vec3 N=normalize(n);"
      " vec3 V=gl_ProjectionMatrix[3][3]==1.0 ? vec3(0.0,0.0,1.0) : normalize(-e);"
      " if(dot(N,V)<0.0) N=-N;"
      " vec3 L=normalize(gl_LightSource[0].position.xyz);"
      " float d=max(dot(N,L),0.0), r=1.0-dot(N,V);"
      " vec3 h=gl_FrontMaterial.specular.rgb*pow(max(dot(N,normalize(L+V)),0.0),"
      " max(gl_FrontMaterial.shininess,1.0));"
      " float a=c.a*(0.12+0.88*r*r)+0.35*max(h.r,max(h.g,h.b));"
      " gl_FragColor=vec4(c.rgb*(0.4+0.6*d)+h,clamp(a,0.0,1.0)); }");
    if (!p->link()) std::cerr << "GLASS SHADER: " << p->log().toStdString() << std::endl;
  }
  return p->isLinked() ? p : 0;
}

void Plotter::PlotISO( int n )
{
  // The opacity of the layer, not the style, decides the blended two-pass shell.
  const bool shell=(surface[n]->style == SOLID_STYLE || surface[n]->style == TRANSLUCENT_STYLE);
  if ( shell && surface[n]->color[3] >= 1.0 )
  {
    glBegin( GL_TRIANGLES );
      Build(n);
    glEnd();
  }
  else if ( shell )
  {
    // como R9_MP2: primero las caras de atras y luego las de frente, con luz de dos caras; asi se ve lo que hay dentro (p. ej. protones dentro de la nube electronica)
    // la opacidad pedida es la del borde; el vidrio (DoSurface) aclara el centro
    const GLfloat bright[4]={0.55f,0.55f,0.55f,1.0f},dim[4]={0.2f,0.2f,0.2f,1.0f};
    glLightModelfv(GL_LIGHT_MODEL_AMBIENT,bright);   // las caras de atras no se ven negras
    glEnable(GL_CULL_FACE);
    glLightModeli(GL_LIGHT_MODEL_TWO_SIDE,GL_TRUE);
    glEnable(GL_BLEND);
    glDepthMask(GL_FALSE);
    glBlendFunc(GL_SRC_ALPHA,GL_ONE_MINUS_SRC_ALPHA);
    glCullFace(GL_FRONT);
    glBegin(GL_TRIANGLES);Build(n);glEnd();
    glCullFace(GL_BACK);
    glBegin(GL_TRIANGLES);Build(n);glEnd();
    glLightModeli(GL_LIGHT_MODEL_TWO_SIDE,GL_FALSE);
    glLightModelfv(GL_LIGHT_MODEL_AMBIENT,dim);
    glDepthMask(GL_TRUE);
    glDisable(GL_BLEND);
    glDisable( GL_CULL_FACE );
  }
  else if ( surface[n]->style == MESH_STYLE )
  {
    glLineWidth( pen*surface[n]->line_width );
    glBegin( GL_LINES );
      Build(n);
    glEnd();
  }
  else if ( surface[n]->style == POINTS_STYLE )
  {
    glPointSize( pen*surface[n]->point_size );
    glBegin( GL_POINTS );
      Build(n);
    glEnd();
  };
}

void Plotter::PlotCURVE( int n )
{
  glLineWidth( pen*surface[n]->line_width );
  glDisable( GL_LIGHTING );
  glBegin( GL_LINES );
    Build(n);
  glEnd();
  glEnable( GL_LIGHTING );
}

void Plotter::PlotCONTOUR( int n )
{
  double ccolor[3];
  const double original_iso=surface[n]->iso;
  if (fstep<=0.0 || fmax<=fmin)
  {
    cerr << "CONTOUR ERROR: require max > min and step > 0" << endl;
    return;
  }

  glDisable( GL_LIGHTING );
  glLineWidth( pen*surface[n]->line_width );
  const double step=std::max(fstep,(fmax-fmin)/MAXCONTOURS);   // un STEP diminuto no debe colgar la GUI con millones de niveles
  for (double contour=fmin;contour<=fmax+0.5*step;contour+=step)
  {
    surface[n]->iso=contour;
    RealToRGB(contour,ccolor);
    glColor4d(ccolor[0],ccolor[1],ccolor[2],surface[n]->color[3]);
    glBegin(GL_LINES);
    Build(n);
    glEnd();
  }
  surface[n]->iso=original_iso;
  glEnable(GL_LIGHTING);
}

void Plotter::PlotCOLOURED_ISO( int n )
{
  PlotISO(n);
}

void Plotter::PlotCOLOURED_PLANE( int n )
{
  surface[n]->style = TRANSLUCENT_STYLE;
  glEnable(GL_BLEND);
  glDepthMask(GL_FALSE);
  glBlendFunc(GL_SRC_ALPHA,GL_ONE_MINUS_SRC_ALPHA);
  glDisable( GL_LIGHTING );
  glBegin( GL_TRIANGLES );
  Build(n);
  glEnd();
  glEnable( GL_LIGHTING );
  glDepthMask(GL_TRUE);
  glDisable(GL_BLEND);
}

void Plotter::GetColor( int n , double *color )
{
  if ( n < NSurf() )
  {
    for ( int i = 0 ; i < 4 ; i++ )
    {
      color[i] = surface[n]->color[i];
    };
  };
}

void Plotter::SetColor( int n , double *color )
{
  if ( n < NSurf() )
  {
    for ( int i = 0 ; i < 4 ; i++ )
    {
      surface[n]->color[i] = color[i];
    };
  };
}

void Plotter::RequestPlot(const QString& st,int typea,int spinid,int oid,
                          double isovalue,bool setup)
{
  const int speca=agv->sys->FindSpeciesIndex(typea);
  const QByteArray surfaceName=st.toLatin1();
  const bool globalField=(strncasecmp(surfaceName.constData(),"CHARGE DENSITY",14)==0 ||
                          strncasecmp(surfaceName.constData(),"QUANTUM CHARGE DENSITY",22)==0 ||
                          strncasecmp(surfaceName.constData(),"RESPONSE CHARGE DENSITY",23)==0 ||
                          strncasecmp(surfaceName.constData(),"FUKUI",5)==0 ||
                          strncasecmp(surfaceName.constData(),"SOFTNESS",8)==0);
  if (!globalField && speca<0)
  {
    std::cerr << "WARNING: requested plot species is not active in the SCF" << std::endl;
    return;
  }

  Surface candidate(agv->sys,grid);
  std::strncpy(candidate.name,surfaceName.constData(),MAXSTR-1);
  candidate.name[MAXSTR-1]='\0';
  candidate.species=speca;
  candidate.spin=spinid;
  candidate.orbital_number=oid;
  candidate.reference_atom=pair_reference_atom;
  candidate.type=type;
  if (strncmp(candidate.name,"ASC",3)==0) candidate.type=COLOURED_ISO;
  candidate.style=style;
  candidate.line_width=line_width;
  candidate.point_size=point_size;
  candidate.iso=isovalue;
  candidate.list=0;
  candidate.scale[0]=fmin; candidate.scale[1]=fmax; candidate.scale[2]=fstep;
  candidate.cmap=cmap;
  candidate.plane_axis=plane_axis; candidate.plane_layer=plane_point;
  // Densities represent different particles, rather than positive/negative
  // lobes.  Keep the species convention independent of the isovalue: blue
  // electrons, red protons, and green positrons.  Signed fields retain the
  // conventional red(+)/blue(-) mapping.
  if(candidate.FieldKind()==FIELD_CONTACT){candidate.color[0]=1.0;candidate.color[1]=0.85;candidate.color[2]=0.0;}
  else if (candidate.IsNonNegativeField())
  {
    candidate.color[0]=((typea==PROTON||typea==HYDROGEN) ? 1.0 : (typea==POSITRON ? 0.0 : 0.0));
    candidate.color[1]=(typea==POSITRON ? 0.75 : 0.0);
    candidate.color[2]=(typea==ELECTRON ? 1.0 : 0.0);
  }
  else
  {
    const bool quantumCharge=(candidate.FieldKind()==FIELD_QUANTUM_CHARGE_DENSITY);
    const bool positivePositronCharge=quantumCharge && isovalue>=0.0 &&
                                      agv->sys->FindSpeciesIndex(PROTON)<0 &&
                                      agv->sys->FindSpeciesIndex(POSITRON)>=0;
    // The positive part takes the colour of the particle and the negative one its complement
    // (proton red/cyan, positron green/magenta); the electron keeps the red/blue of orbitals.
    const bool heavy=!globalField && (typea==PROTON || typea==HYDROGEN);
    const bool green=positivePositronCharge || (!globalField && typea==POSITRON);
    const bool negative=isovalue<0.0;
    candidate.color[0]=(negative ? (green ? 1.0 : 0.0) : (green ? 0.0 : 1.0));
    candidate.color[1]=(negative ? (heavy ? 1.0 : 0.0) : (green ? 0.75 : 0.0));
    candidate.color[2]=(negative ? 1.0 : 0.0);
  }
  candidate.color[3]=(candidate.style==TRANSLUCENT_STYLE || candidate.type==COLOURED_PLANE ? 0.42 : 1.0);

  const string key=candidate.CacheKey();
  map<string,shared_ptr<SurfaceFieldData> >::iterator cached=field_cache.find(key);
  if (cached!=field_cache.end() && cached->second && cached->second->valid &&
      cached->second->grid_revision==grid->revision &&
      cached->second->system_revision==agv->sys->field_revision)
  {
    candidate.SetFieldData(cached->second);
    cout << "FIELD CACHE HIT [" << candidate.name << "]" << endl;
  }

  if (!candidate.IsValid() && !candidate.Compute()) return;
  StoreField(key,candidate.FieldData());
  adjust_min=candidate.Minimum();
  adjust_max=candidate.Maximum();

  if (setup)
  {
    cout << "FIELD CACHE READY [" << candidate.name << "]: range=["
         << candidate.Minimum() << ", " << candidate.Maximum() << "] integral="
         << candidate.Integral() << " integral(field^2)="
         << candidate.SquaredIntegral() << " evaluation="
         << candidate.EvaluationSeconds() << " s" << endl;
    return;
  }

  const bool requires_iso=(candidate.type==ISO || candidate.type==COLOURED_ISO);
  if (requires_iso && (isovalue<candidate.Minimum() || isovalue>candidate.Maximum()))
  {
    cout << "NO ISOSURFACE [" << candidate.name << "]: iso=" << isovalue
         << " is outside [" << candidate.Minimum() << ", "
         << candidate.Maximum() << "]" << endl;
    return;
  }
  surface.push_back(new Surface(candidate));
}

void Plotter::RequestPlotWithColor(const QString& geometryField,int geometryType,
                                   int geometrySpin,int geometryOrbital,
                                   double isovalue,bool setup,
                                   const QString& colorField,int colorType,
                                   int colorSpin,int colorOrbital)
{
  const int before=NSurf();
  RequestPlot(geometryField,geometryType,geometrySpin,geometryOrbital,isovalue,setup);
  if (setup || NSurf()==before) return;

  const int colorSpecies=agv->sys->FindSpeciesIndex(colorType);
  const QByteArray colorName=colorField.toLatin1();
  Surface probe(agv->sys,grid);
  std::strncpy(probe.name,colorName.constData(),MAXSTR-1);
  probe.name[MAXSTR-1]='\0';
  probe.species=colorSpecies;
  probe.spin=colorSpin;
  probe.orbital_number=colorOrbital;
  probe.reference_atom=pair_reference_atom;
  const SurfaceFieldKind colorKind=probe.FieldKind();
  const bool globalColor=(colorKind==FIELD_QUANTUM_CHARGE_DENSITY ||
                          colorKind==FIELD_RESPONSE_CHARGE_DENSITY ||
                          (colorKind>=FIELD_FUKUI_REMOVAL && colorKind<=FIELD_FUKUI_DUAL));
  if (colorKind==FIELD_UNKNOWN || (!globalColor && colorSpecies<0))
  {
    std::cerr << "WARNING: requested colour field is unavailable" << std::endl;
    DiscardSurfacesFrom(before);
    return;
  }
  const string key=probe.CacheKey();
  map<string,shared_ptr<SurfaceFieldData> >::iterator cached=field_cache.find(key);
  if (cached!=field_cache.end() && cached->second && cached->second->valid &&
      cached->second->grid_revision==grid->revision &&
      cached->second->system_revision==agv->sys->field_revision)
  {
    probe.SetFieldData(cached->second);
    cout << "FIELD CACHE HIT [COLOR " << probe.name << "]" << endl;
  }
  if (!probe.IsValid() && !probe.Compute())
  {
    std::cerr << "WARNING: colour field [" << probe.name << "] could not be built" << std::endl;
    DiscardSurfacesFrom(before);
    return;
  }
  StoreField(key,probe.FieldData());
  surface.back()->SetColorFieldData(probe.FieldData(),probe.name);
  // Colour bounds must describe the mapped scalar, never the geometry field.
  adjust_min=probe.Minimum();
  adjust_max=probe.Maximum();
}

void Plotter::DoSurface( int n )
{
  if (n < NSurf() && surface[n]->visible)
  {
    const GLfloat g = 0.2+1.8*gloss;   // 0: the matte surface there was, 1: the specular of the atoms (Viewer::initializeGL)
    GLfloat glossDir[4] = {g, g, g, 1.0};
    GLfloat whiteDir[4] = {2.0, 2.0, 2.0, 1.0};
    glPushAttrib(GL_ENABLE_BIT|GL_COLOR_BUFFER_BIT|GL_DEPTH_BUFFER_BIT|
                 GL_LIGHTING_BIT|GL_CURRENT_BIT|GL_LINE_BIT|GL_POINT_BIT);
    glColor4dv( surface[n]->color );
    if ( surface[n]->color[3] < 1.0 )   // meshes, points and contour lines blend too
    {
      glEnable(GL_BLEND);
      glBlendFunc(GL_SRC_ALPHA,GL_ONE_MINUS_SRC_ALPHA);
    }
    glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, glossDir);   // translucent shells light both faces
    const Surface *s=surface[n];   // enlazado fuera de la lista
    QOpenGLShaderProgram *glass=0;
    if ( agv && agv->winplot && agv->winplot->NuclearLayer(s->layer) )
    { glDisable(GL_DEPTH_TEST); glEnable(GL_CULL_FACE); }   // dentro de los atomos
    if ( s->color[3] < 1.0 && (s->type==ISO || s->type==COLOURED_ISO) &&
         (s->style==SOLID_STYLE || s->style==TRANSLUCENT_STYLE) && (glass=Glass()) ) glass->bind();
    if ( (! surface[n]->list ) || ( ! use_lists ) )
    {
      // A rebuilt list keeps the scale its layer was built with, not the one now in the selectors.
      const double now[3]={fmin,fmax,fstep};
      const ColourMap map=cmap;
      fmin=surface[n]->scale[0]; fmax=surface[n]->scale[1]; fstep=surface[n]->scale[2];
      cmap=surface[n]->cmap;
      if (use_lists)
      {
        surface[n]->list = glGenLists( 1 );
        glNewList( surface[n]->list , GL_COMPILE );
      }
      if ( surface[n]->type == ISO ) PlotISO( n );
      else if ( surface[n]->type == CURVE ) PlotCURVE( n );
      else if ( surface[n]->type == CONTOUR ) PlotCONTOUR( n );
      else if ( surface[n]->type == COLOURED_ISO ) PlotCOLOURED_ISO( n );
      else if ( surface[n]->type == COLOURED_PLANE ) PlotCOLOURED_PLANE( n );
      if (use_lists) glEndList();
      fmin=now[0]; fmax=now[1]; fstep=now[2];
      cmap=map;
    };
    if ( use_lists ) glCallList( surface[n]->list );
    if ( glass ) glass->release();
    glMaterialfv(GL_FRONT, GL_SPECULAR, whiteDir);
    glPopAttrib();
  }
}

void Plotter::Build( int n )
{
  Time mesh_time;
  int i,ip,it;
  int j,jgp,k,nt;
  Vector normal,pos;
  double rgb[3];
  double t[3][5][3],tn[3][5][3];
  int total_triangles=0;

  // Active box
  int mini,minj,mink,maxi,maxj,maxk;
  mini = minj = mink = 0;
  maxi = grid->npoint[1];
  maxj = grid->npoint[2];
  maxk = grid->npoint[3];

  // Plotting
  if (surface[n]->type==CURVE) // AQUI
  {

     for ( i = mini+1 ; i < maxi ; i++ )
     {
     }
  }
  else
  {
    if (surface[n]->type==COLOURED_ISO || surface[n]->type==COLOURED_PLANE)
    {
      adjust_max=-1.0/TOLNUM;
      adjust_min=-adjust_max;
    }
    else
    {
      adjust_min=surface[n]->Minimum();
      adjust_max=surface[n]->Maximum();
    }
    // Planes and contours: the cubes whose low face lies on the grid layer, or whose high face on the last one;
    // each face as its four corners in turn (gate U3c-4b).
    static const int faces[3][2][4]={{{0,3,7,4},{1,2,6,5}},{{3,2,6,7},{0,1,5,4}},{{0,1,2,3},{4,5,6,7}}};
    const int pa=(surface[n]->plane_axis>=0 && surface[n]->plane_axis<3) ? surface[n]->plane_axis : 2;
    const int pl=surface[n]->plane_layer;
    const bool high=(pl>=grid->npoint[pa+1]-1);
    const int pc=high ? pl : pl+1;
    const int *face=faces[pa][high];
    for ( k = mink+1 ; k < maxk ; k++ )
    {
      for ( j = minj+1 ; j < maxj ; j++ )
      {
        for ( i = mini+1 ; i < maxi ; i++ )
        {
          const bool planar=(surface[n]->type==COLOURED_PLANE ||
                             surface[n]->type==CONTOUR);
          const int cube[3]={i,j,k};
          if (planar && cube[pa]!=pc) continue;

          surface[n]->GetCubeValues(i,j,k,grdval);
          if (!planar)
          {
            double cube_min=grdval[0],cube_max=grdval[0];
            for (int q=1;q<8;q++)
            { cube_min=MIN(cube_min,grdval[q]); cube_max=MAX(cube_max,grdval[q]); }
            // Most cubes do not intersect the requested isovalue.  Reject
            // them before coordinate construction and polygonisation.
            if (surface[n]->iso<cube_min || surface[n]->iso>cube_max) continue;
          }
          // Coordinates are required only for the active slice or an
          // isovalue-crossing cube.
          grid->GetCubePoints(i,j,k,grdvec);
          double colorval[8];
          if (surface[n]->type==COLOURED_PLANE) surface[n]->GetColorCubeValues(i,j,k,colorval);
          // Search for triangles
          if (planar)
          {
            double fv[4],fc[4];
            Vector fr[4];
            for (int q=0;q<4;q++) { fv[q]=grdval[face[q]]; fc[q]=(surface[n]->type==COLOURED_PLANE) ? colorval[face[q]] : 0.0; fr[q]=grdvec[face[q]]; }
            for (int q=0;q<4;q++) { grdval[q]=fv[q]; grdvec[q]=fr[q]; }   // LBox reads the first four corners
            if (surface[n]->type==COLOURED_PLANE)
            {
              static const int order[6]={0,1,3,3,1,2};
              for (int q:order)
              {
                RealToRGB(fc[q],rgb);
                glColor4d(rgb[0],rgb[1],rgb[2],surface[n]->color[3]);
                glVertex3d(fr[q].x,fr[q].y,fr[q].z);
              }
            }
            else
            {
              int nl;
              double lines[2][2][3];
              LBox(surface[n]->iso,lines,&nl);
              for (int il = 0; il < nl ; il++)
              {
                glVertex3dv(&lines[il][0][0]);
                glVertex3dv(&lines[il][1][0]);
              }
            }
            continue;
          }
          else TBox(surface[n]->iso,t,&nt);
          if (nt>0)
          {
            total_triangles += nt;
            int nv = 0;
            double x[15],y[15],z[15],v[15];

            if (surface[n]->type==COLOURED_ISO||
                surface[n]->type==COLOURED_PLANE)
            {
              nv = 3*nt;
              int iv=0;
              for ( it = 0 ; it < nt ; it++ )
              {
                for ( ip = 0 ; ip < 3 ; ip++ )
                {
                  x[iv] = t[ip][it][0];
                  y[iv] = t[ip][it][1];
                  z[iv] = t[ip][it][2];
                  iv++;
                }
              }
              surface[n]->GetColorValues(x,y,z,v,nv);
            }

            // Got some triangles!
            GetNormals(n,t,tn,nt);
            jgp = 0;
            for ( it = 0 ; it < nt ; it++ )
            {
              for ( ip = 0 ; ip < 3 ; ip++ )
              {
                if (surface[n]->type==COLOURED_ISO)
                {
                  RealToRGB(v[jgp+ip],rgb);
                  adjust_max = MAX(v[jgp+ip],adjust_max);
                  adjust_min = MIN(v[jgp+ip],adjust_min);
                  glColor4d(rgb[0],rgb[1],rgb[2],surface[n]->color[3]);
                }
                glNormal3dv(&tn[ip][it][0]);
                glVertex3dv(&t[ip][it][0]);
              }
              jgp = jgp + 3;
            }
          }
        }
      }
    }
  }
  surface[n]->SetTriangleCount(total_triangles);
  if (surface[n]->type==ISO || surface[n]->type==COLOURED_ISO)
    cout << "ISOSURFACE [" << surface[n]->name << "]: iso=" << surface[n]->iso
         << " triangles=" << total_triangles << " TIME=" << mesh_time.Human() << endl;

}

// Purpose: Get isosurface triangles from a cubic box.
//
// (c) This an adaption of Paul Bourke's code.
void Plotter::TBox(double iso, double t[3][5][3], int* nt)
{
//
//    Order of the cube vertices:
//
//         4----------5
//        /|         /|
//       / |        / |
//      7----------6  |
//      |  |       |  |
//      |  |       |  |
//      |  0-------|--1
//      | /        | /
//      |/         |/
//      3----------2
//

  int i,j,k,indx;
  double a,b;
  double vlist[12][3];

  int edgetable[256]={
  0x0  , 0x109, 0x203, 0x30a, 0x406, 0x50f, 0x605, 0x70c,
  0x80c, 0x905, 0xa0f, 0xb06, 0xc0a, 0xd03, 0xe09, 0xf00,
  0x190, 0x99 , 0x393, 0x29a, 0x596, 0x49f, 0x795, 0x69c,
  0x99c, 0x895, 0xb9f, 0xa96, 0xd9a, 0xc93, 0xf99, 0xe90,
  0x230, 0x339, 0x33 , 0x13a, 0x636, 0x73f, 0x435, 0x53c,
  0xa3c, 0xb35, 0x83f, 0x936, 0xe3a, 0xf33, 0xc39, 0xd30,
  0x3a0, 0x2a9, 0x1a3, 0xaa , 0x7a6, 0x6af, 0x5a5, 0x4ac,
  0xbac, 0xaa5, 0x9af, 0x8a6, 0xfaa, 0xea3, 0xda9, 0xca0,
  0x460, 0x569, 0x663, 0x76a, 0x66 , 0x16f, 0x265, 0x36c,
  0xc6c, 0xd65, 0xe6f, 0xf66, 0x86a, 0x963, 0xa69, 0xb60,
  0x5f0, 0x4f9, 0x7f3, 0x6fa, 0x1f6, 0xff , 0x3f5, 0x2fc,
  0xdfc, 0xcf5, 0xfff, 0xef6, 0x9fa, 0x8f3, 0xbf9, 0xaf0,
  0x650, 0x759, 0x453, 0x55a, 0x256, 0x35f, 0x55 , 0x15c,
  0xe5c, 0xf55, 0xc5f, 0xd56, 0xa5a, 0xb53, 0x859, 0x950,
  0x7c0, 0x6c9, 0x5c3, 0x4ca, 0x3c6, 0x2cf, 0x1c5, 0xcc ,
  0xfcc, 0xec5, 0xdcf, 0xcc6, 0xbca, 0xac3, 0x9c9, 0x8c0,
  0x8c0, 0x9c9, 0xac3, 0xbca, 0xcc6, 0xdcf, 0xec5, 0xfcc,
  0xcc , 0x1c5, 0x2cf, 0x3c6, 0x4ca, 0x5c3, 0x6c9, 0x7c0,
  0x950, 0x859, 0xb53, 0xa5a, 0xd56, 0xc5f, 0xf55, 0xe5c,
  0x15c, 0x55 , 0x35f, 0x256, 0x55a, 0x453, 0x759, 0x650,
  0xaf0, 0xbf9, 0x8f3, 0x9fa, 0xef6, 0xfff, 0xcf5, 0xdfc,
  0x2fc, 0x3f5, 0xff , 0x1f6, 0x6fa, 0x7f3, 0x4f9, 0x5f0,
  0xb60, 0xa69, 0x963, 0x86a, 0xf66, 0xe6f, 0xd65, 0xc6c,
  0x36c, 0x265, 0x16f, 0x66 , 0x76a, 0x663, 0x569, 0x460,
  0xca0, 0xda9, 0xea3, 0xfaa, 0x8a6, 0x9af, 0xaa5, 0xbac,
  0x4ac, 0x5a5, 0x6af, 0x7a6, 0xaa , 0x1a3, 0x2a9, 0x3a0,
  0xd30, 0xc39, 0xf33, 0xe3a, 0x936, 0x83f, 0xb35, 0xa3c,
  0x53c, 0x435, 0x73f, 0x636, 0x13a, 0x33 , 0x339, 0x230,
  0xe90, 0xf99, 0xc93, 0xd9a, 0xa96, 0xb9f, 0x895, 0x99c,
  0x69c, 0x795, 0x49f, 0x596, 0x29a, 0x393, 0x99 , 0x190,
  0xf00, 0xe09, 0xd03, 0xc0a, 0xb06, 0xa0f, 0x905, 0x80c,
  0x70c, 0x605, 0x50f, 0x406, 0x30a, 0x203, 0x109, 0x0   };

  int tritable[256][16] =
  {{-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 8, 3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 1, 9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {1, 8, 3, 9, 8, 1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {1, 2, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 8, 3, 1, 2, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {9, 2, 10, 0, 2, 9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {2, 8, 3, 2, 10, 8, 10, 9, 8, -1, -1, -1, -1, -1, -1, -1},
  {3, 11, 2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 11, 2, 8, 11, 0, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {1, 9, 0, 2, 3, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {1, 11, 2, 1, 9, 11, 9, 8, 11, -1, -1, -1, -1, -1, -1, -1},
  {3, 10, 1, 11, 10, 3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 10, 1, 0, 8, 10, 8, 11, 10, -1, -1, -1, -1, -1, -1, -1},
  {3, 9, 0, 3, 11, 9, 11, 10, 9, -1, -1, -1, -1, -1, -1, -1},
  {9, 8, 10, 10, 8, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {4, 7, 8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {4, 3, 0, 7, 3, 4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 1, 9, 8, 4, 7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {4, 1, 9, 4, 7, 1, 7, 3, 1, -1, -1, -1, -1, -1, -1, -1},
  {1, 2, 10, 8, 4, 7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {3, 4, 7, 3, 0, 4, 1, 2, 10, -1, -1, -1, -1, -1, -1, -1},
  {9, 2, 10, 9, 0, 2, 8, 4, 7, -1, -1, -1, -1, -1, -1, -1},
  {2, 10, 9, 2, 9, 7, 2, 7, 3, 7, 9, 4, -1, -1, -1, -1},
  {8, 4, 7, 3, 11, 2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {11, 4, 7, 11, 2, 4, 2, 0, 4, -1, -1, -1, -1, -1, -1, -1},
  {9, 0, 1, 8, 4, 7, 2, 3, 11, -1, -1, -1, -1, -1, -1, -1},
  {4, 7, 11, 9, 4, 11, 9, 11, 2, 9, 2, 1, -1, -1, -1, -1},
  {3, 10, 1, 3, 11, 10, 7, 8, 4, -1, -1, -1, -1, -1, -1, -1},
  {1, 11, 10, 1, 4, 11, 1, 0, 4, 7, 11, 4, -1, -1, -1, -1},
  {4, 7, 8, 9, 0, 11, 9, 11, 10, 11, 0, 3, -1, -1, -1, -1},
  {4, 7, 11, 4, 11, 9, 9, 11, 10, -1, -1, -1, -1, -1, -1, -1},
  {9, 5, 4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {9, 5, 4, 0, 8, 3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 5, 4, 1, 5, 0, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {8, 5, 4, 8, 3, 5, 3, 1, 5, -1, -1, -1, -1, -1, -1, -1},
  {1, 2, 10, 9, 5, 4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {3, 0, 8, 1, 2, 10, 4, 9, 5, -1, -1, -1, -1, -1, -1, -1},
  {5, 2, 10, 5, 4, 2, 4, 0, 2, -1, -1, -1, -1, -1, -1, -1},
  {2, 10, 5, 3, 2, 5, 3, 5, 4, 3, 4, 8, -1, -1, -1, -1},
  {9, 5, 4, 2, 3, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 11, 2, 0, 8, 11, 4, 9, 5, -1, -1, -1, -1, -1, -1, -1},
  {0, 5, 4, 0, 1, 5, 2, 3, 11, -1, -1, -1, -1, -1, -1, -1},
  {2, 1, 5, 2, 5, 8, 2, 8, 11, 4, 8, 5, -1, -1, -1, -1},
  {10, 3, 11, 10, 1, 3, 9, 5, 4, -1, -1, -1, -1, -1, -1, -1},
  {4, 9, 5, 0, 8, 1, 8, 10, 1, 8, 11, 10, -1, -1, -1, -1},
  {5, 4, 0, 5, 0, 11, 5, 11, 10, 11, 0, 3, -1, -1, -1, -1},
  {5, 4, 8, 5, 8, 10, 10, 8, 11, -1, -1, -1, -1, -1, -1, -1},
  {9, 7, 8, 5, 7, 9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {9, 3, 0, 9, 5, 3, 5, 7, 3, -1, -1, -1, -1, -1, -1, -1},
  {0, 7, 8, 0, 1, 7, 1, 5, 7, -1, -1, -1, -1, -1, -1, -1},
  {1, 5, 3, 3, 5, 7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {9, 7, 8, 9, 5, 7, 10, 1, 2, -1, -1, -1, -1, -1, -1, -1},
  {10, 1, 2, 9, 5, 0, 5, 3, 0, 5, 7, 3, -1, -1, -1, -1},
  {8, 0, 2, 8, 2, 5, 8, 5, 7, 10, 5, 2, -1, -1, -1, -1},
  {2, 10, 5, 2, 5, 3, 3, 5, 7, -1, -1, -1, -1, -1, -1, -1},
  {7, 9, 5, 7, 8, 9, 3, 11, 2, -1, -1, -1, -1, -1, -1, -1},
  {9, 5, 7, 9, 7, 2, 9, 2, 0, 2, 7, 11, -1, -1, -1, -1},
  {2, 3, 11, 0, 1, 8, 1, 7, 8, 1, 5, 7, -1, -1, -1, -1},
  {11, 2, 1, 11, 1, 7, 7, 1, 5, -1, -1, -1, -1, -1, -1, -1},
  {9, 5, 8, 8, 5, 7, 10, 1, 3, 10, 3, 11, -1, -1, -1, -1},
  {5, 7, 0, 5, 0, 9, 7, 11, 0, 1, 0, 10, 11, 10, 0, -1},
  {11, 10, 0, 11, 0, 3, 10, 5, 0, 8, 0, 7, 5, 7, 0, -1},
  {11, 10, 5, 7, 11, 5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {10, 6, 5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 8, 3, 5, 10, 6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {9, 0, 1, 5, 10, 6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {1, 8, 3, 1, 9, 8, 5, 10, 6, -1, -1, -1, -1, -1, -1, -1},
  {1, 6, 5, 2, 6, 1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {1, 6, 5, 1, 2, 6, 3, 0, 8, -1, -1, -1, -1, -1, -1, -1},
  {9, 6, 5, 9, 0, 6, 0, 2, 6, -1, -1, -1, -1, -1, -1, -1},
  {5, 9, 8, 5, 8, 2, 5, 2, 6, 3, 2, 8, -1, -1, -1, -1},
  {2, 3, 11, 10, 6, 5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {11, 0, 8, 11, 2, 0, 10, 6, 5, -1, -1, -1, -1, -1, -1, -1},
  {0, 1, 9, 2, 3, 11, 5, 10, 6, -1, -1, -1, -1, -1, -1, -1},
  {5, 10, 6, 1, 9, 2, 9, 11, 2, 9, 8, 11, -1, -1, -1, -1},
  {6, 3, 11, 6, 5, 3, 5, 1, 3, -1, -1, -1, -1, -1, -1, -1},
  {0, 8, 11, 0, 11, 5, 0, 5, 1, 5, 11, 6, -1, -1, -1, -1},
  {3, 11, 6, 0, 3, 6, 0, 6, 5, 0, 5, 9, -1, -1, -1, -1},
  {6, 5, 9, 6, 9, 11, 11, 9, 8, -1, -1, -1, -1, -1, -1, -1},
  {5, 10, 6, 4, 7, 8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {4, 3, 0, 4, 7, 3, 6, 5, 10, -1, -1, -1, -1, -1, -1, -1},
  {1, 9, 0, 5, 10, 6, 8, 4, 7, -1, -1, -1, -1, -1, -1, -1},
  {10, 6, 5, 1, 9, 7, 1, 7, 3, 7, 9, 4, -1, -1, -1, -1},
  {6, 1, 2, 6, 5, 1, 4, 7, 8, -1, -1, -1, -1, -1, -1, -1},
  {1, 2, 5, 5, 2, 6, 3, 0, 4, 3, 4, 7, -1, -1, -1, -1},
  {8, 4, 7, 9, 0, 5, 0, 6, 5, 0, 2, 6, -1, -1, -1, -1},
  {7, 3, 9, 7, 9, 4, 3, 2, 9, 5, 9, 6, 2, 6, 9, -1},
  {3, 11, 2, 7, 8, 4, 10, 6, 5, -1, -1, -1, -1, -1, -1, -1},
  {5, 10, 6, 4, 7, 2, 4, 2, 0, 2, 7, 11, -1, -1, -1, -1},
  {0, 1, 9, 4, 7, 8, 2, 3, 11, 5, 10, 6, -1, -1, -1, -1},
  {9, 2, 1, 9, 11, 2, 9, 4, 11, 7, 11, 4, 5, 10, 6, -1},
  {8, 4, 7, 3, 11, 5, 3, 5, 1, 5, 11, 6, -1, -1, -1, -1},
  {5, 1, 11, 5, 11, 6, 1, 0, 11, 7, 11, 4, 0, 4, 11, -1},
  {0, 5, 9, 0, 6, 5, 0, 3, 6, 11, 6, 3, 8, 4, 7, -1},
  {6, 5, 9, 6, 9, 11, 4, 7, 9, 7, 11, 9, -1, -1, -1, -1},
  {10, 4, 9, 6, 4, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {4, 10, 6, 4, 9, 10, 0, 8, 3, -1, -1, -1, -1, -1, -1, -1},
  {10, 0, 1, 10, 6, 0, 6, 4, 0, -1, -1, -1, -1, -1, -1, -1},
  {8, 3, 1, 8, 1, 6, 8, 6, 4, 6, 1, 10, -1, -1, -1, -1},
  {1, 4, 9, 1, 2, 4, 2, 6, 4, -1, -1, -1, -1, -1, -1, -1},
  {3, 0, 8, 1, 2, 9, 2, 4, 9, 2, 6, 4, -1, -1, -1, -1},
  {0, 2, 4, 4, 2, 6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {8, 3, 2, 8, 2, 4, 4, 2, 6, -1, -1, -1, -1, -1, -1, -1},
  {10, 4, 9, 10, 6, 4, 11, 2, 3, -1, -1, -1, -1, -1, -1, -1},
  {0, 8, 2, 2, 8, 11, 4, 9, 10, 4, 10, 6, -1, -1, -1, -1},
  {3, 11, 2, 0, 1, 6, 0, 6, 4, 6, 1, 10, -1, -1, -1, -1},
  {6, 4, 1, 6, 1, 10, 4, 8, 1, 2, 1, 11, 8, 11, 1, -1},
  {9, 6, 4, 9, 3, 6, 9, 1, 3, 11, 6, 3, -1, -1, -1, -1},
  {8, 11, 1, 8, 1, 0, 11, 6, 1, 9, 1, 4, 6, 4, 1, -1},
  {3, 11, 6, 3, 6, 0, 0, 6, 4, -1, -1, -1, -1, -1, -1, -1},
  {6, 4, 8, 11, 6, 8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {7, 10, 6, 7, 8, 10, 8, 9, 10, -1, -1, -1, -1, -1, -1, -1},
  {0, 7, 3, 0, 10, 7, 0, 9, 10, 6, 7, 10, -1, -1, -1, -1},
  {10, 6, 7, 1, 10, 7, 1, 7, 8, 1, 8, 0, -1, -1, -1, -1},
  {10, 6, 7, 10, 7, 1, 1, 7, 3, -1, -1, -1, -1, -1, -1, -1},
  {1, 2, 6, 1, 6, 8, 1, 8, 9, 8, 6, 7, -1, -1, -1, -1},
  {2, 6, 9, 2, 9, 1, 6, 7, 9, 0, 9, 3, 7, 3, 9, -1},
  {7, 8, 0, 7, 0, 6, 6, 0, 2, -1, -1, -1, -1, -1, -1, -1},
  {7, 3, 2, 6, 7, 2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {2, 3, 11, 10, 6, 8, 10, 8, 9, 8, 6, 7, -1, -1, -1, -1},
  {2, 0, 7, 2, 7, 11, 0, 9, 7, 6, 7, 10, 9, 10, 7, -1},
  {1, 8, 0, 1, 7, 8, 1, 10, 7, 6, 7, 10, 2, 3, 11, -1},
  {11, 2, 1, 11, 1, 7, 10, 6, 1, 6, 7, 1, -1, -1, -1, -1},
  {8, 9, 6, 8, 6, 7, 9, 1, 6, 11, 6, 3, 1, 3, 6, -1},
  {0, 9, 1, 11, 6, 7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {7, 8, 0, 7, 0, 6, 3, 11, 0, 11, 6, 0, -1, -1, -1, -1},
  {7, 11, 6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {7, 6, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {3, 0, 8, 11, 7, 6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 1, 9, 11, 7, 6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {8, 1, 9, 8, 3, 1, 11, 7, 6, -1, -1, -1, -1, -1, -1, -1},
  {10, 1, 2, 6, 11, 7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {1, 2, 10, 3, 0, 8, 6, 11, 7, -1, -1, -1, -1, -1, -1, -1},
  {2, 9, 0, 2, 10, 9, 6, 11, 7, -1, -1, -1, -1, -1, -1, -1},
  {6, 11, 7, 2, 10, 3, 10, 8, 3, 10, 9, 8, -1, -1, -1, -1},
  {7, 2, 3, 6, 2, 7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {7, 0, 8, 7, 6, 0, 6, 2, 0, -1, -1, -1, -1, -1, -1, -1},
  {2, 7, 6, 2, 3, 7, 0, 1, 9, -1, -1, -1, -1, -1, -1, -1},
  {1, 6, 2, 1, 8, 6, 1, 9, 8, 8, 7, 6, -1, -1, -1, -1},
  {10, 7, 6, 10, 1, 7, 1, 3, 7, -1, -1, -1, -1, -1, -1, -1},
  {10, 7, 6, 1, 7, 10, 1, 8, 7, 1, 0, 8, -1, -1, -1, -1},
  {0, 3, 7, 0, 7, 10, 0, 10, 9, 6, 10, 7, -1, -1, -1, -1},
  {7, 6, 10, 7, 10, 8, 8, 10, 9, -1, -1, -1, -1, -1, -1, -1},
  {6, 8, 4, 11, 8, 6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {3, 6, 11, 3, 0, 6, 0, 4, 6, -1, -1, -1, -1, -1, -1, -1},
  {8, 6, 11, 8, 4, 6, 9, 0, 1, -1, -1, -1, -1, -1, -1, -1},
  {9, 4, 6, 9, 6, 3, 9, 3, 1, 11, 3, 6, -1, -1, -1, -1},
  {6, 8, 4, 6, 11, 8, 2, 10, 1, -1, -1, -1, -1, -1, -1, -1},
  {1, 2, 10, 3, 0, 11, 0, 6, 11, 0, 4, 6, -1, -1, -1, -1},
  {4, 11, 8, 4, 6, 11, 0, 2, 9, 2, 10, 9, -1, -1, -1, -1},
  {10, 9, 3, 10, 3, 2, 9, 4, 3, 11, 3, 6, 4, 6, 3, -1},
  {8, 2, 3, 8, 4, 2, 4, 6, 2, -1, -1, -1, -1, -1, -1, -1},
  {0, 4, 2, 4, 6, 2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {1, 9, 0, 2, 3, 4, 2, 4, 6, 4, 3, 8, -1, -1, -1, -1},
  {1, 9, 4, 1, 4, 2, 2, 4, 6, -1, -1, -1, -1, -1, -1, -1},
  {8, 1, 3, 8, 6, 1, 8, 4, 6, 6, 10, 1, -1, -1, -1, -1},
  {10, 1, 0, 10, 0, 6, 6, 0, 4, -1, -1, -1, -1, -1, -1, -1},
  {4, 6, 3, 4, 3, 8, 6, 10, 3, 0, 3, 9, 10, 9, 3, -1},
  {10, 9, 4, 6, 10, 4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {4, 9, 5, 7, 6, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 8, 3, 4, 9, 5, 11, 7, 6, -1, -1, -1, -1, -1, -1, -1},
  {5, 0, 1, 5, 4, 0, 7, 6, 11, -1, -1, -1, -1, -1, -1, -1},
  {11, 7, 6, 8, 3, 4, 3, 5, 4, 3, 1, 5, -1, -1, -1, -1},
  {9, 5, 4, 10, 1, 2, 7, 6, 11, -1, -1, -1, -1, -1, -1, -1},
  {6, 11, 7, 1, 2, 10, 0, 8, 3, 4, 9, 5, -1, -1, -1, -1},
  {7, 6, 11, 5, 4, 10, 4, 2, 10, 4, 0, 2, -1, -1, -1, -1},
  {3, 4, 8, 3, 5, 4, 3, 2, 5, 10, 5, 2, 11, 7, 6, -1},
  {7, 2, 3, 7, 6, 2, 5, 4, 9, -1, -1, -1, -1, -1, -1, -1},
  {9, 5, 4, 0, 8, 6, 0, 6, 2, 6, 8, 7, -1, -1, -1, -1},
  {3, 6, 2, 3, 7, 6, 1, 5, 0, 5, 4, 0, -1, -1, -1, -1},
  {6, 2, 8, 6, 8, 7, 2, 1, 8, 4, 8, 5, 1, 5, 8, -1},
  {9, 5, 4, 10, 1, 6, 1, 7, 6, 1, 3, 7, -1, -1, -1, -1},
  {1, 6, 10, 1, 7, 6, 1, 0, 7, 8, 7, 0, 9, 5, 4, -1},
  {4, 0, 10, 4, 10, 5, 0, 3, 10, 6, 10, 7, 3, 7, 10, -1},
  {7, 6, 10, 7, 10, 8, 5, 4, 10, 4, 8, 10, -1, -1, -1, -1},
  {6, 9, 5, 6, 11, 9, 11, 8, 9, -1, -1, -1, -1, -1, -1, -1},
  {3, 6, 11, 0, 6, 3, 0, 5, 6, 0, 9, 5, -1, -1, -1, -1},
  {0, 11, 8, 0, 5, 11, 0, 1, 5, 5, 6, 11, -1, -1, -1, -1},
  {6, 11, 3, 6, 3, 5, 5, 3, 1, -1, -1, -1, -1, -1, -1, -1},
  {1, 2, 10, 9, 5, 11, 9, 11, 8, 11, 5, 6, -1, -1, -1, -1},
  {0, 11, 3, 0, 6, 11, 0, 9, 6, 5, 6, 9, 1, 2, 10, -1},
  {11, 8, 5, 11, 5, 6, 8, 0, 5, 10, 5, 2, 0, 2, 5, -1},
  {6, 11, 3, 6, 3, 5, 2, 10, 3, 10, 5, 3, -1, -1, -1, -1},
  {5, 8, 9, 5, 2, 8, 5, 6, 2, 3, 8, 2, -1, -1, -1, -1},
  {9, 5, 6, 9, 6, 0, 0, 6, 2, -1, -1, -1, -1, -1, -1, -1},
  {1, 5, 8, 1, 8, 0, 5, 6, 8, 3, 8, 2, 6, 2, 8, -1},
  {1, 5, 6, 2, 1, 6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {1, 3, 6, 1, 6, 10, 3, 8, 6, 5, 6, 9, 8, 9, 6, -1},
  {10, 1, 0, 10, 0, 6, 9, 5, 0, 5, 6, 0, -1, -1, -1, -1},
  {0, 3, 8, 5, 6, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {10, 5, 6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {11, 5, 10, 7, 5, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {11, 5, 10, 11, 7, 5, 8, 3, 0, -1, -1, -1, -1, -1, -1, -1},
  {5, 11, 7, 5, 10, 11, 1, 9, 0, -1, -1, -1, -1, -1, -1, -1},
  {10, 7, 5, 10, 11, 7, 9, 8, 1, 8, 3, 1, -1, -1, -1, -1},
  {11, 1, 2, 11, 7, 1, 7, 5, 1, -1, -1, -1, -1, -1, -1, -1},
  {0, 8, 3, 1, 2, 7, 1, 7, 5, 7, 2, 11, -1, -1, -1, -1},
  {9, 7, 5, 9, 2, 7, 9, 0, 2, 2, 11, 7, -1, -1, -1, -1},
  {7, 5, 2, 7, 2, 11, 5, 9, 2, 3, 2, 8, 9, 8, 2, -1},
  {2, 5, 10, 2, 3, 5, 3, 7, 5, -1, -1, -1, -1, -1, -1, -1},
  {8, 2, 0, 8, 5, 2, 8, 7, 5, 10, 2, 5, -1, -1, -1, -1},
  {9, 0, 1, 5, 10, 3, 5, 3, 7, 3, 10, 2, -1, -1, -1, -1},
  {9, 8, 2, 9, 2, 1, 8, 7, 2, 10, 2, 5, 7, 5, 2, -1},
  {1, 3, 5, 3, 7, 5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 8, 7, 0, 7, 1, 1, 7, 5, -1, -1, -1, -1, -1, -1, -1},
  {9, 0, 3, 9, 3, 5, 5, 3, 7, -1, -1, -1, -1, -1, -1, -1},
  {9, 8, 7, 5, 9, 7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {5, 8, 4, 5, 10, 8, 10, 11, 8, -1, -1, -1, -1, -1, -1, -1},
  {5, 0, 4, 5, 11, 0, 5, 10, 11, 11, 3, 0, -1, -1, -1, -1},
  {0, 1, 9, 8, 4, 10, 8, 10, 11, 10, 4, 5, -1, -1, -1, -1},
  {10, 11, 4, 10, 4, 5, 11, 3, 4, 9, 4, 1, 3, 1, 4, -1},
  {2, 5, 1, 2, 8, 5, 2, 11, 8, 4, 5, 8, -1, -1, -1, -1},
  {0, 4, 11, 0, 11, 3, 4, 5, 11, 2, 11, 1, 5, 1, 11, -1},
  {0, 2, 5, 0, 5, 9, 2, 11, 5, 4, 5, 8, 11, 8, 5, -1},
  {9, 4, 5, 2, 11, 3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {2, 5, 10, 3, 5, 2, 3, 4, 5, 3, 8, 4, -1, -1, -1, -1},
  {5, 10, 2, 5, 2, 4, 4, 2, 0, -1, -1, -1, -1, -1, -1, -1},
  {3, 10, 2, 3, 5, 10, 3, 8, 5, 4, 5, 8, 0, 1, 9, -1},
  {5, 10, 2, 5, 2, 4, 1, 9, 2, 9, 4, 2, -1, -1, -1, -1},
  {8, 4, 5, 8, 5, 3, 3, 5, 1, -1, -1, -1, -1, -1, -1, -1},
  {0, 4, 5, 1, 0, 5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {8, 4, 5, 8, 5, 3, 9, 0, 5, 0, 3, 5, -1, -1, -1, -1},
  {9, 4, 5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {4, 11, 7, 4, 9, 11, 9, 10, 11, -1, -1, -1, -1, -1, -1, -1},
  {0, 8, 3, 4, 9, 7, 9, 11, 7, 9, 10, 11, -1, -1, -1, -1},
  {1, 10, 11, 1, 11, 4, 1, 4, 0, 7, 4, 11, -1, -1, -1, -1},
  {3, 1, 4, 3, 4, 8, 1, 10, 4, 7, 4, 11, 10, 11, 4, -1},
  {4, 11, 7, 9, 11, 4, 9, 2, 11, 9, 1, 2, -1, -1, -1, -1},
  {9, 7, 4, 9, 11, 7, 9, 1, 11, 2, 11, 1, 0, 8, 3, -1},
  {11, 7, 4, 11, 4, 2, 2, 4, 0, -1, -1, -1, -1, -1, -1, -1},
  {11, 7, 4, 11, 4, 2, 8, 3, 4, 3, 2, 4, -1, -1, -1, -1},
  {2, 9, 10, 2, 7, 9, 2, 3, 7, 7, 4, 9, -1, -1, -1, -1},
  {9, 10, 7, 9, 7, 4, 10, 2, 7, 8, 7, 0, 2, 0, 7, -1},
  {3, 7, 10, 3, 10, 2, 7, 4, 10, 1, 10, 0, 4, 0, 10, -1},
  {1, 10, 2, 8, 7, 4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {4, 9, 1, 4, 1, 7, 7, 1, 3, -1, -1, -1, -1, -1, -1, -1},
  {4, 9, 1, 4, 1, 7, 0, 8, 1, 8, 7, 1, -1, -1, -1, -1},
  {4, 0, 3, 7, 4, 3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {4, 8, 7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {9, 10, 8, 10, 11, 8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {3, 0, 9, 3, 9, 11, 11, 9, 10, -1, -1, -1, -1, -1, -1, -1},
  {0, 1, 10, 0, 10, 8, 8, 10, 11, -1, -1, -1, -1, -1, -1, -1},
  {3, 1, 10, 11, 3, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {1, 2, 11, 1, 11, 9, 9, 11, 8, -1, -1, -1, -1, -1, -1, -1},
  {3, 0, 9, 3, 9, 11, 1, 2, 9, 2, 11, 9, -1, -1, -1, -1},
  {0, 2, 11, 8, 0, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {3, 2, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {2, 3, 8, 2, 8, 10, 10, 8, 9, -1, -1, -1, -1, -1, -1, -1},
  {9, 10, 2, 0, 9, 2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {2, 3, 8, 2, 8, 10, 0, 1, 8, 1, 10, 8, -1, -1, -1, -1},
  {1, 10, 2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {1, 3, 8, 9, 1, 8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 9, 1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {0, 3, 8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
  {-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1}};

  int ptr[2][12] = {{0,1,2,3,4,5,6,7,0,1,2,3},
                    {1,2,3,0,5,6,7,4,4,5,6,7}};

  *nt = 0;

  indx = 0;
  j = 1;
  for ( i = 0 ; i < 8 ; i++ )
  {
    if (grdval[i]<iso) indx = indx + j;
    j = j + j;
  }

  if (indx==0||indx==255) return;

  j = 1;
  for ( i = 0 ; i < 12 ; i++ )
  {
    if (edgetable[indx] & j)
    {
      a = grdval[ptr[0][i]];
      b = grdval[ptr[1][i]];
      // Get our approximate intersection ISO values
      if (ABS(iso-a)<TOLNUM)
      {
        vlist[i][0] = grdvec[ptr[0][i]][0];
        vlist[i][1] = grdvec[ptr[0][i]][1];
        vlist[i][2] = grdvec[ptr[0][i]][2];
      }
      else if(ABS(iso-b)<TOLNUM)
      {
        vlist[i][0] = grdvec[ptr[1][i]][0];
        vlist[i][1] = grdvec[ptr[1][i]][1];
        vlist[i][2] = grdvec[ptr[1][i]][2];
      }
      else if (ABS(b-a)<TOLNUM)
      {
        vlist[i][0] = grdvec[ptr[0][i]][0];
        vlist[i][1] = grdvec[ptr[0][i]][1];
        vlist[i][2] = grdvec[ptr[0][i]][2];
      }
      else
      {
        vlist[i][0] = grdvec[ptr[0][i]][0] + (iso-a)/(b-a)*
                     (grdvec[ptr[1][i]][0]-grdvec[ptr[0][i]][0]);
        vlist[i][1] = grdvec[ptr[0][i]][1] + (iso-a)/(b-a)*
                     (grdvec[ptr[1][i]][1]-grdvec[ptr[0][i]][1]);
        vlist[i][2] = grdvec[ptr[0][i]][2] + (iso-a)/(b-a)*
                     (grdvec[ptr[1][i]][2]-grdvec[ptr[0][i]][2]);
      }
    }
    j = j + j;
  }

  i = 0;
  while ( tritable[indx][i] != -1)
  {
    for ( j = 0 ; j < 3 ; j++ )
    {
      for ( k = 0 ; k < 3 ; k++ )
      {
        t[j][*nt][k] = vlist[tritable[indx][i+j]][k];
      }
    }
    (*nt)++;
    i += 3;
  }
}

void Plotter::GetNormals(int n,double rt[3][5][3],double rtn[3][5][3],int rnt)
{
  int i,rit,riv;
  double x[15];
  double y[15];
  double z[15];
  double dx[15];
  double dy[15];
  double dz[15];
  int nr;

  nr = 0;
  for (rit=0;rit<rnt;rit++)
  {
    for (riv=0;riv<3;riv++)
    {
      x[nr] = rt[riv][rit][0];
      y[nr] = rt[riv][rit][1];
      z[nr] = rt[riv][rit][2];
      nr++;
    }
  }
  surface[n]->GetDerivatives(x,y,z,dx,dy,dz,nr);
  i = 0;
  for (rit=0;rit<rnt;rit++)
  {
    for (riv=0;riv<3;riv++)
    {
      double nx=dx[i],ny=dy[i],nz=dz[i];
      double norm=sqrt(nx*nx+ny*ny+nz*nz);
      if (norm>1.0e-14)
      {
        nx/=norm; ny/=norm; nz/=norm;
        if (surface[n]->iso>0.0) { nx=-nx; ny=-ny; nz=-nz; }
      }
      else nx=ny=nz=0.0;
      rtn[riv][rit][0]=nx;
      rtn[riv][rit][1]=ny;
      rtn[riv][rit][2]=nz;
      i++;
    }
  }
}

// Get contour lines in a square box.
void Plotter::LBox(double iso,double l[2][2][3],int* nl)
{
//
//
//
//            0 ----------- 1
//           /             /
//          /             /
//         /             /
//        3 ----------- 2
//
  int i,il,ip,j,indx;
  int couple[2][2][2];
  double EPS=0.00001;

  indx = 0;
  j = 1;
  for (i=0;i<4;i++)
  {
    if (grdval[i]<iso) indx += j;
    j *= 2;
  }
  if (indx>7) indx = 15 - indx;

  *nl = 1;
  if (indx==1)
  {
    couple[0][0][0] = 0;
    couple[0][0][1] = 1;
    couple[0][1][0] = 0;
    couple[0][1][1] = 3;
  }
  else if (indx==2)
  {
    couple[0][0][0] = 0;
    couple[0][0][1] = 1;
    couple[0][1][0] = 1;
    couple[0][1][1] = 2;
  }
  else if (indx==3)
  {
    couple[0][0][0] = 0;
    couple[0][0][1] = 3;
    couple[0][1][0] = 1;
    couple[0][1][1] = 2;
  }
  else if (indx==4)
  {
    couple[0][0][0] = 1;
    couple[0][0][1] = 2;
    couple[0][1][0] = 2;
    couple[0][1][1] = 3;
  }
  else if (indx==5)
  {
    *nl = 2;
    couple[0][0][0] = 0;
    couple[0][0][1] = 1;
    couple[0][1][0] = 1;
    couple[0][1][1] = 2;
    couple[1][0][0] = 2;
    couple[1][0][1] = 3;
    couple[1][1][0] = 3;
    couple[1][1][1] = 0;
  }
  else if (indx==6)
  {
    couple[0][0][0] = 0;
    couple[0][0][1] = 1;
    couple[0][1][0] = 2;
    couple[0][1][1] = 3;
  }
  else if (indx==7)
  {
    couple[0][0][0] = 2;
    couple[0][0][1] = 3;
    couple[0][1][0] = 3;
    couple[0][1][1] = 0;
  }
  else if (indx==8)
  {
    *nl = 2;
    couple[0][0][0] = 0;
    couple[0][0][1] = 1;
    couple[0][1][0] = 0;
    couple[0][1][1] = 3;
    couple[1][0][0] = 1;
    couple[1][0][1] = 2;
    couple[1][1][0] = 2;
    couple[1][1][1] = 3;
  }
  else *nl = 0;

  double factor;
  for ( il = 0 ; il < *nl ; il++ )
  {
    for ( ip = 0 ; ip < 2 ; ip++ )
    {
      i = couple[il][ip][0];
      j = couple[il][ip][1];
      if (ABS(iso-grdval[i])<EPS)
      {
        l[il][ip][0] = grdvec[i][0];
        l[il][ip][1] = grdvec[i][1];
        l[il][ip][2] = grdvec[i][2];
      }
      else if (ABS(iso-grdval[j])<EPS)
      {
        l[il][ip][0] = grdvec[j][0];
        l[il][ip][1] = grdvec[j][1];
        l[il][ip][2] = grdvec[j][2];
      }
      else if (ABS(grdval[i]-grdval[j])<EPS)
      {
        l[il][ip][0] = grdvec[i][0];
        l[il][ip][1] = grdvec[i][1];
        l[il][ip][2] = grdvec[i][2];
      }
      else
      {
        factor = (iso-grdval[i])/(grdval[j]-grdval[i]);
        l[il][ip][0] = grdvec[i][0] + factor*(grdvec[j][0]-grdvec[i][0]);
        l[il][ip][1] = grdvec[i][1] + factor*(grdvec[j][1]-grdvec[i][1]);
        l[il][ip][2] = grdvec[i][2] + factor*(grdvec[j][2]-grdvec[i][2]);
      }
    }
  }
}

// Translate real value (0,1) to RGB color.
void Plotter::RealToRGB(double r,double *rgb)
{
  double low=fmin,high=fmax;
  if ((cmap.norm==1 || cmap.norm==2) && fmin<0.0 && fmax>0.0)
  {
    const double limit=MAX(std::fabs(fmin),std::fabs(fmax));
    low=-limit; high=limit;
  }
  r=ScaleColourValue(r);
  if (cmap.norm==2)
  {
    low=ScaleColourValue(low);
    high=ScaleColourValue(high);
  }
  // Continuous shading: STEP controls contour spacing, never colour bands.
  r=MAX(low,MIN(high,r));
  // When zero lies inside the range it sits at the middle of the palette even for
  // an asymmetric range; each side is normalized on its own.
  double t;
  if (low<0.0 && high>0.0)
    t=(r<=0.0) ? 0.5*(r-low)/(0.0-low+1.0e-14) : 0.5+0.5*r/(high+1.0e-14);
  else t=(r-low)/(high-low+1.0e-14);
  PaletteRGB(cmap,t,rgb);
}

double Plotter::ScaleColourValue(double value) const
{
  if (cmap.norm==1)
  {
    const double limit=MAX(std::fabs(fmin),std::fabs(fmax));
    if (limit<=1.0e-30) return 0.0;
    // The symmetric option changes only the colour normalization.  The
    // numerical field and the user-selected limits remain untouched.
    return MAX(-limit,MIN(limit,value));
  }
  if (cmap.norm==2)
  {
    // Signed logarithmic compression retains zero and the sign.  A scale
    // derived from the displayed interval avoids inventing a physical unit.
    const double limit=MAX(std::fabs(fmin),std::fabs(fmax));
    if (limit<=1.0e-30) return value;
    const double floor=MAX(limit*1.0e-6,1.0e-30);
    const double mapped=(value<0.0?-1.0:1.0)*
      std::log1p(std::fabs(value)/floor)/std::log1p(limit/floor)*limit;
    return value==0.0 ? 0.0 : mapped;
  }
  return value;
}

// The legend is the scale of the first shown mapped layer.
const Surface* Plotter::LegendSurface() const
{
  for (size_t i=0;i<surface.size();i++)
    if (surface[i] && surface[i]->visible && (surface[i]->type==COLOURED_ISO ||
                       surface[i]->type==COLOURED_PLANE ||
                       surface[i]->type==CONTOUR)) return surface[i];
  return 0;
}

void Plotter::ColourAt(double value,double *rgb) const
{
  ColourOf(LegendSurface(),value,rgb);
}

void Plotter::ColourOf(const Surface *s,double value,double *rgb) const
{
  // RealToRGB is historically non-const because it predates the legend.
  Plotter *self=const_cast<Plotter*>(this);
  const double now[2]={fmin,fmax};
  const ColourMap map=cmap;
  if (s) { self->fmin=s->scale[0]; self->fmax=s->scale[1]; self->cmap=s->cmap; }
  self->RealToRGB(value,rgb);
  self->fmin=now[0]; self->fmax=now[1]; self->cmap=map;
}

bool Plotter::ColourLegend(double *minimum,double *maximum,int *scale) const
{
  const Surface *s=LegendSurface();
  if (!s) return false;
  if (minimum) *minimum=s->scale[0];
  if (maximum) *maximum=s->scale[1];
  if (scale) *scale=s->cmap.norm;
  return s->scale[1]>s->scale[0];
}



void Plotter::Clear()
{
  // Display lists live in the OpenGL context and otherwise accumulate every
  // time a surface or a new geometry is built.
  if (agv && agv->viewer) agv->viewer->makeCurrent();
  for (size_t i=0;i<surface.size();i++)
  {
    if (surface[i] && surface[i]->list)
    {
      glDeleteLists(surface[i]->list,1);
      surface[i]->list=0;
    }
    delete surface[i];
  }
  surface.clear();
  emit Cleared();
}

// Removes the surfaces of one layer among the first `end` ones.
void Plotter::DropLayer(const string& layer,int end)
{
  if (end>NSurf()) end=NSurf();
  if (agv && agv->viewer) agv->viewer->makeCurrent();
  for (int i=end-1;i>=0;i--)
  {
    if (surface[i]->layer!=layer) continue;
    if (surface[i]->list) glDeleteLists(surface[i]->list,1);
    delete surface[i];
    surface.erase(surface.begin()+i);
  }
}

void Plotter::SetOpacity(int n,double alpha)
{
  if (n<0 || n>=NSurf()) return;
  Surface *s=surface[n];
  // Plain surfaces take alpha from the current colour; mapped ones bake it per
  // vertex, and crossing 1 switches between the solid and the blended shell.
  const bool rebuild=(s->type!=ISO && s->type!=CURVE) || ((s->color[3]<1.0)!=(alpha<1.0));
  s->color[3]=alpha;
  if (rebuild && s->list)
  {
    if (agv && agv->viewer) agv->viewer->makeCurrent();
    glDeleteLists(s->list,1);
    s->list=0;
  }
}

void Plotter::SetIsoValue(const string& layer,double x)
{
  if (agv && agv->viewer) agv->viewer->makeCurrent();
  for (Surface *s:surface)
  {
    if (s->layer!=layer) continue;
    s->iso=s->iso<0.0?-x:x;
    if (s->list) glDeleteLists(s->list,1);
    s->list=0;
  }
}

void Plotter::KeepSurfacesFrom(int first)
{
  if (first<=0) return;
  if (first>NSurf()) first=NSurf();
  if (agv && agv->viewer) agv->viewer->makeCurrent();
  for (int i=0;i<first;i++)
  {
    if (surface[i] && surface[i]->list) glDeleteLists(surface[i]->list,1);
    delete surface[i];
  }
  surface.erase(surface.begin(),surface.begin()+first);
}

void Plotter::DiscardSurfacesFrom(int first)
{
  if (first<0) first=0;
  if (first>=NSurf()) return;
  if (agv && agv->viewer) agv->viewer->makeCurrent();
  for (int i=first;i<NSurf();i++)
  {
    if (surface[i] && surface[i]->list) glDeleteLists(surface[i]->list,1);
    delete surface[i];
  }
  surface.erase(surface.begin()+first,surface.end());
}

void Plotter::ClearFieldCache()
{
  field_cache.clear();
}

size_t Plotter::FieldCacheBytes() const
{
  size_t bytes=0;
  for (map<string,shared_ptr<SurfaceFieldData> >::const_iterator it=field_cache.begin();
       it!=field_cache.end();++it)
  {
    const shared_ptr<SurfaceFieldData>& data=it->second;
    if (!data) continue;
    bytes+=sizeof(double)*(data->scalar.capacity()+data->gx.capacity()+
                           data->gy.capacity()+data->gz.capacity());
  }
  return bytes;
}

void Plotter::StoreField(const string& key,const shared_ptr<SurfaceFieldData>& data)
{
  field_cache[key]=data;
  // Active surfaces retain their shared data.  Limiting only the lookup cache
  // prevents a long exploratory Plotter session from resembling a leak.
  const size_t byte_limit=size_t(256)*1024*1024;
  const size_t entry_limit=12;
  while ((field_cache.size()>entry_limit || FieldCacheBytes()>byte_limit) &&
         field_cache.size()>1)
  {
    map<string,shared_ptr<SurfaceFieldData> >::iterator victim=field_cache.begin();
    if (victim->first==key && ++victim==field_cache.end()) victim=field_cache.begin();
    if (victim->first==key) break;
    field_cache.erase(victim);
  }
  cout << "FIELD CACHE: entries=" << field_cache.size()
       << " memory_MiB=" << double(FieldCacheBytes())/(1024.0*1024.0) << endl;
}

void Plotter::InvalidateSurfaceLists()
{
  if (agv && agv->viewer) agv->viewer->makeCurrent();
  for (size_t i=0;i<surface.size();i++)
    if (surface[i] && surface[i]->list)
    {
      glDeleteLists(surface[i]->list,1);
      surface[i]->list=0;
    }
}

// A new palette or normalization redraws the surface; its sampled field is not touched.
void Plotter::SetColourMap(int n,const ColourMap& map)
{
  if (n<0 || n>=NSurf()) return;
  Surface *s=surface[n];
  s->cmap=map;
  if (s->type==ISO || s->type==CURVE || !s->list) return;
  if (agv && agv->viewer) agv->viewer->makeCurrent();
  glDeleteLists(s->list,1);
  s->list=0;
}

void Plotter::ChangeStyle( const QString &newstyle )
{
  for ( int i = 0 ; i < NPLOT_STYLES ; i++ )
  {
    if ( newstyle == stylenames[i] )
    {
      style = i;
      break;
    };
  };
}

void Plotter::ChangeType( const QString &newtype )
{
  for ( int i = 0 ; i < NPLOT_TYPES ; i++ )
  {
    if ( newtype == typenames[i] )
    {
      type = i;
      break;
    };
  };
}

// A built Coloured Plane or Contours moves to another grid layer: only its drawing list is made again.
void Plotter::SetPlane(int n,int axis,int layer)
{
  if (n<0 || n>=NSurf()) return;
  Surface *s=surface[n];
  if (s->plane_axis==axis && s->plane_layer==layer) return;
  s->plane_axis=axis; s->plane_layer=layer;
  if (!s->list) return;
  if (agv && agv->viewer) agv->viewer->makeCurrent();
  glDeleteLists(s->list,1);
  s->list=0;
}

vector<pair<int,int> > Plotter::FramedPlanes()
{
  vector<pair<int,int> > planes;
  for (Surface *s:surface)
    if (s->visible && (s->type==COLOURED_PLANE || s->type==CONTOUR)) planes.push_back(make_pair(s->plane_axis,s->plane_layer));
  if (plane_preview) planes.push_back(make_pair(plane_axis,plane_point));
  return planes;
}

// A thin grey outline of each plane, in the coordinates of the scene.
void Plotter::DrawPlaneFrames()
{
  if (!plane_frames) return;
  glPushAttrib(GL_ENABLE_BIT|GL_LINE_BIT|GL_CURRENT_BIT);
  glDisable(GL_LIGHTING);
  glLineWidth(1.0);
  glColor4d(0.55,0.55,0.55,1.0);
  for (const pair<int,int>& p:FramedPlanes())
  {
    const int a=p.first+1,u=(p.first+1)%3+1,v=(p.first+2)%3+1;
    const Vector &o=grid->vertex[0],&da=grid->dstep[a],&du=grid->dstep[u],&dv=grid->dstep[v];
    const int nu=grid->npoint[u]-1,nv=grid->npoint[v]-1;
    glBegin(GL_LINE_LOOP);
    for (int corner=0;corner<4;corner++)
    {
      const int iu=(corner==1||corner==2)?nu:0,iv=(corner>=2)?nv:0;
      glVertex3d(o.x+da.x*p.second+du.x*iu+dv.x*iv,o.y+da.y*p.second+du.y*iu+dv.y*iv,o.z+da.z*p.second+du.z*iu+dv.z*iv);
    }
    glEnd();
  }
  glPopAttrib();
}

void Plotter::ChangeContourMin( double cmin )
{ fmin = cmin; }

void Plotter::ChangeContourMax( double cmax )
{ fmax = cmax; }

void Plotter::ChangeContourStep( double cstep )
{ fstep = cstep; }

/*
void Plotter::Adjust(double *iso)
{
  int n = surface.size() - 1;
  double smin,smax;
  //rfm surface[n]->GetExtrema(&smin,&smax);
  fmin = smin;
  fmax = smax;
  fstep = (fmax - fmin)/30.0;
  *iso = (fmax + fmin)/2.0;
}


*/
