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

#include <algorithm>
#include <cmath>
#include <math.h>
#include <stdio.h>

#include<iostream>

#include <QtOpenGL/QtOpenGL>
#include <QWheelEvent>
#include <QPainter>
#include <QLinearGradient>
#include <GL/glu.h>

#include <Agave.h>
#include <Atom.h>
#include <Global.h>
#include <Element.h>
#include <Grid.h>
#include <Model.h>
#include <Plotter.h>
#include <Structure.h>
#include <Surface.h>
#include <System.h>
#include <Units.h>
#include <Viewer.h>
#include <Theme.h>
#include <WinGeo.h>
#include <WinPlot.h>

bool perspective = false;

Viewer::Viewer( Agave *ig , System* isys )
      : QGLWidget( ig )
{
  agv = ig;
  sys = isys;

  plotter = new Plotter(agv);

  ResetRotation();

  trans[0] = 0.0; 
  trans[1] = 0.0; 
  trans[2] = -5.0; 
  scale = 1.0;
  scene_center[0]=scene_center[1]=scene_center[2]=0.0;

  bg[0] = 1.0;
  bg[1] = 1.0;
  bg[2] = 1.0;
  bg[3] = 1.0;
  tag_color[0]=tag_color[1]=tag_color[2]=0.0; tag_color[3]=1.0;

  view_width = 12.0;
  view_height = view_width*((float)std::max(1,height()))/(float)std::max(1,width());
  view_near = -100.0;
  view_far = 100.0;
  perspective = false;
  molecule_visible = true;
  if (perspective) 
  {
    view_near = -10.0;
    view_far = 30.0;
  }

  setAutoFillBackground(false);   // el QPainter de la leyenda no debe pintar el fondo de la paleta sobre la escena
  setFocusPolicy(Qt::StrongFocus);
  setMinimumSize(480,360);

  selected_atoms.clear();
  monitored_bonds.clear();
  monitored_angles.clear();
  monitored_dihedrals.clear();
}

void Viewer::Project()
{
  makeCurrent();
  glMatrixMode( GL_PROJECTION );
  glLoadIdentity();
  if (perspective) 
    glFrustum( -view_width/2 , view_width/2, 
           -view_height/2, view_height/2,
            view_near, view_far );
  else
    glOrtho( -view_width/2 , view_width/2, 
           -view_height/2, view_height/2,
            view_near, view_far );
}
 
void Viewer::initializeGL( void )
{
  GLfloat whiteDir[4] = {2.0, 2.0, 2.0, 1.0};

  glMaterialf(GL_FRONT, GL_SHININESS, 80.0);
  glEnable( GL_DEPTH_TEST );
  glEnable( GL_LIGHTING );
  glEnable( GL_LIGHT0 );
  glEnable( GL_COLOR );
  glEnable( GL_COLOR_MATERIAL );
  glShadeModel( GL_SMOOTH );
  glMaterialfv( GL_FRONT, GL_SPECULAR, whiteDir);
  glEnable(GL_NORMALIZE);
  glClearColor( bg[0] , bg[1] , bg[2] , bg[3] );

  resizeGL( width() , height() );
}

void Viewer::resizeGL( int w , int h )
{
  w=std::max(1,w);
  h=std::max(1,h);
  glViewport( 0, 0, w, h );
  view_height = view_width*((float)h/(float)w);
  Project();
}

void Viewer::Redraw()
{
  updateGL();
}

void Viewer::SetWhiteBackground(bool white)
{
  white_canvas=white;
  SetObservatoryTheme(theme_requested);
}

void Viewer::SetObservatoryTheme(bool requested)
{
  theme_requested=requested;
  const bool on=requested && !white_canvas;
  gradient_background=on;
  if (on)   // the visor follows the active theme: navy night gradient, or the peach one
  {
    const bool l=Theme::Light();
    const QColor t=Theme::Color(l?"card":"surf8",l),b=Theme::Color(l?"bg":"surf6",l);
    gradient_top[0]=t.redF(); gradient_top[1]=t.greenF(); gradient_top[2]=t.blueF();
    gradient_bottom[0]=b.redF(); gradient_bottom[1]=b.greenF(); gradient_bottom[2]=b.blueF();
  }
  const float *base=on?gradient_bottom:0;
  bg[0]=on?base[0]:1.0; bg[1]=on?base[1]:1.0; bg[2]=on?base[2]:1.0; bg[3]=1.0;
  legend_ink=on?Theme::Color("ink",Theme::Light()):QColor(35,43,51);
  const double ink=on?(Theme::Light()?0.2:0.86):0.0;
  tag_color[0]=tag_color[1]=tag_color[2]=ink;
  if (isValid())
  {
    makeCurrent();
    glClearColor(bg[0],bg[1],bg[2],bg[3]);
  }
  updateGL();
}

// Screen-space quad drawn before the scene; leaves no depth footprint.
void Viewer::DrawBackgroundGradient()
{
  glPushAttrib(GL_ENABLE_BIT|GL_DEPTH_BUFFER_BIT|GL_CURRENT_BIT);
  glDisable(GL_DEPTH_TEST);
  glDepthMask(GL_FALSE);
  glDisable(GL_LIGHTING);
  glMatrixMode(GL_PROJECTION); glPushMatrix(); glLoadIdentity();
  glMatrixMode(GL_MODELVIEW);  glPushMatrix(); glLoadIdentity();
  glBegin(GL_QUADS);
  glColor3fv(gradient_bottom); glVertex2f(-1.f,-1.f); glVertex2f( 1.f,-1.f);
  glColor3fv(gradient_top);    glVertex2f( 1.f, 1.f); glVertex2f(-1.f, 1.f);
  glEnd();
  glPopMatrix();
  glMatrixMode(GL_PROJECTION); glPopMatrix();
  glMatrixMode(GL_MODELVIEW);
  glPopAttrib();
}

void Viewer::SetMoleculeVisible(bool visible)
{
  molecule_visible=visible;
  updateGL();
}

void Viewer::FitToScene()
{
  bool have=false;
  double lo[3]={0.0,0.0,0.0},hi[3]={0.0,0.0,0.0};
  const auto includePoint=[&](double x,double y,double z)
  {
    const double p[3]={x,y,z};
    if (!have)
    {
      for (int d=0;d<3;d++) lo[d]=hi[d]=p[d];
      have=true;
    }
    else for (int d=0;d<3;d++)
    {
      lo[d]=std::min(lo[d],p[d]);
      hi[d]=std::max(hi[d],p[d]);
    }
  };

  if (sys && sys->mol)
    for (int i=0;i<sys->mol->Natom();i++)
    {
      Atom *a=sys->mol->atom[i];
      if (!a) continue;
      const double srs=agv && agv->model ? agv->model->srs : 0.0;   // la esfera dibujada, no solo el centro
      const double r=srs>0.0 ? srs*a->GetVDWRadius() : (srs==-0.0001 ? a->GetVDWRadius() : -srs);
      includePoint(a->x-r,a->y-r,a->z-r); includePoint(a->x+r,a->y+r,a->z+r);
    }

  // what is drawn of each shown surface: inside the isovalue, or the whole plane
  for (int n=0;plotter && plotter->grid && n<plotter->NSurf();n++)
  {
    const Surface *s=plotter->surface[n];
    const Grid *g=plotter->grid;
    if (!s->visible || !s->field || !s->field->valid || s->field->grid_revision!=g->revision) continue;
    const vector<double> &f=s->field->scalar;
    const bool plane=s->type==COLOURED_PLANE || s->type==CONTOUR;
    int lo_at[3],hi_at[3]; bool any=false;
    for (int k=0;k<g->npoint[3];k++) for (int j=0;j<g->npoint[2];j++) for (int i=0;i<g->npoint[1];i++)
    {
      const int at[3]={i,j,k};
      if (plane ? at[s->plane_axis]!=s->plane_layer : (s->iso<0.0 ? f[g->Index(i,j,k)]>s->iso : f[g->Index(i,j,k)]<s->iso)) continue;
      for (int d=0;d<3;d++)
      {
        lo_at[d]=any?std::min(lo_at[d],at[d]):at[d];
        hi_at[d]=any?std::max(hi_at[d],at[d]):at[d];
      }
      any=true;
    }
    for (int c=0;any && c<8;c++)
    {
      double p[3]={g->vertex[0].x,g->vertex[0].y,g->vertex[0].z};
      for (int d=0;d<3;d++)
      {
        const double n=(c>>d)&1 ? hi_at[d] : lo_at[d];
        p[0]+=n*g->dstep[d+1].x; p[1]+=n*g->dstep[d+1].y; p[2]+=n*g->dstep[d+1].z;
      }
      includePoint(p[0],p[1],p[2]);
    }
  }
  if (!have) return;

  double radius=1.0;
  for (int d=0;d<3;d++) scene_center[d]=0.5*(lo[d]+hi[d]);
  const double dx=0.5*(hi[0]-lo[0]);
  const double dy=0.5*(hi[1]-lo[1]);
  const double dz=0.5*(hi[2]-lo[2]);
  radius=std::max(1.0,std::sqrt(dx*dx+dy*dy+dz*dz));
  if (sys && sys->mol && sys->mol->Natom()>0)
  {   // caja grande (potencial): la molécula no baja de 1/4 del visor
    double ml[3],mh[3]; bool first=true;
    for (int i=0;i<sys->mol->Natom();i++)
      if (Atom *a=sys->mol->atom[i])
      {
        const double p[3]={a->x,a->y,a->z};
        for (int d=0;d<3;d++) { ml[d]=first?p[d]:std::min(ml[d],p[d]); mh[d]=first?p[d]:std::max(mh[d],p[d]); }
        first=false;
      }
    const double mr=0.5*std::sqrt((mh[0]-ml[0])*(mh[0]-ml[0])+(mh[1]-ml[1])*(mh[1]-ml[1])+(mh[2]-ml[2])*(mh[2]-ml[2]));
    const double cap=std::max(6.0,3.0*mr);
    if (!first && radius>cap) { radius=cap; for (int d=0;d<3;d++) scene_center[d]=0.5*(ml[d]+mh[d]); }
  }
  const double aspect=double(std::max(1,width()))/double(std::max(1,height()));
  view_width=float(2.30*radius*std::max(1.0,aspect));
  view_height=view_width/float(aspect);
  scale=1.0;
  Project();
  updateGL();
}

bool Viewer::MoleculeBounds(double *b) const
{
  if (!sys || !sys->mol || sys->mol->Natom()<1) return false;
  for (int i=0;i<sys->mol->Natom();i++)
  {
    const Atom *a=sys->mol->atom[i]; if (!a) continue;
    const double v[3]={(a->x-scene_center[0])*scale,(a->y-scene_center[1])*scale,(a->z-scene_center[2])*scale};
    double e[2];
    for (int k=0;k<2;k++) e[k]=trans[k]+rot[k]*v[0]+rot[4+k]*v[1]+rot[8+k]*v[2];
    const double x=(e[0]/view_width+0.5)*width(),y=(0.5-e[1]/view_height)*height();
    if (i==0) { b[0]=b[2]=x; b[1]=b[3]=y; }
    else { b[0]=std::min(b[0],x); b[2]=std::max(b[2],x); b[1]=std::min(b[1],y); b[3]=std::max(b[3],y); }
  }
  return true;
}

void Viewer::paintGL()
{
  PaintScene();
  const bool phase=agv && agv->winplot && agv->winplot->HasPhaseLegend();
  if (!plotter || (!phase && !plotter->ColourLegend(0,0,0))) return;   // a painter on the GL widget only when there is something to paint
  glPushAttrib(GL_ALL_ATTRIB_BITS);   // el qpainter cambia el estado gl: sin esto el cuadro siguiente sale oscuro
  glPushClientAttrib(GL_CLIENT_ALL_ATTRIB_BITS);
  glMatrixMode(GL_PROJECTION); glPushMatrix(); glMatrixMode(GL_MODELVIEW); glPushMatrix(); glMatrixMode(GL_TEXTURE); glPushMatrix();
  { QPainter painter(this);
    const int below=phase ? agv->winplot->PaintPhaseLegend(painter,legend_ink,width()) : 0;
    DrawLegend(painter,width(),height(),1,below); }
  glMatrixMode(GL_TEXTURE); glPopMatrix(); glMatrixMode(GL_MODELVIEW); glPopMatrix(); glMatrixMode(GL_PROJECTION); glPopMatrix();
  glPopClientAttrib(); glPopAttrib();
}

void Viewer::PaintScene()
{
  Project();
  if (!image_size.isEmpty()) glViewport(0,0,image_size.width(),image_size.height());   // makeCurrent in Project gives the widget's back
  glClear( GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT );
  if (gradient_background) DrawBackgroundGradient();
  glMatrixMode( GL_MODELVIEW );
  glLoadIdentity();
  {   // directional, set in eye space: the shading does not change with the zoom
    const double az=light_azimuth*M_PI/180.0,el=light_elevation*M_PI/180.0;
    const GLfloat dir[4]={GLfloat(cos(el)*sin(az)),GLfloat(sin(el)),GLfloat(cos(el)*cos(az)),0.0f};
    glLightfv( GL_LIGHT0 , GL_POSITION , dir );
  }

  glTranslatef( trans[0] , trans[1] , trans[2] );
  glPushMatrix();
  glMultMatrixd( rot );
  glScalef( scale , scale , scale );
  glTranslated(-scene_center[0],-scene_center[1],-scene_center[2]);
 
  if (molecule_visible) agv->model->DrawMolecule( -1 , true );

  DrawSurfaces();
  plotter->DrawPlaneFrames();

  if (molecule_visible) DrawStrings();
  DrawMoments();

  glPopMatrix();
}

// flecha - a +, 1.5 bohr/u.a.; elipsoide: esfera por alpha, media 2 bohr
static void Arrow(const double *o,const double *mu,double r,double g,double b)
{
  const double m=std::sqrt(mu[0]*mu[0]+mu[1]*mu[1]+mu[2]*mu[2]);
  if (m>1e-4)
  {
    double n[3],tip[3],u[3],w[3];
    for (int k=0;k<3;k++) { n[k]=mu[k]/m; tip[k]=o[k]+1.5*mu[k]; }
    const double other[3]={std::fabs(n[0])<0.9?1.0:0.0,std::fabs(n[0])<0.9?0.0:1.0,0.0};
    u[0]=n[1]*other[2]-n[2]*other[1]; u[1]=n[2]*other[0]-n[0]*other[2]; u[2]=n[0]*other[1]-n[1]*other[0];
    const double l=std::sqrt(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]);
    for (int k=0;k<3;k++) u[k]/=l;
    w[0]=n[1]*u[2]-n[2]*u[1]; w[1]=n[2]*u[0]-n[0]*u[2]; w[2]=n[0]*u[1]-n[1]*u[0];
    glDisable(GL_DEPTH_TEST);   // la flecha no se esconde dentro de los atomos
    glColor3d(r,g,b); glLineWidth(4.0f);
    glBegin(GL_LINES); glVertex3dv(o); glVertex3dv(tip); glEnd();
    glBegin(GL_TRIANGLE_FAN);
    glVertex3d(tip[0]+0.35*n[0],tip[1]+0.35*n[1],tip[2]+0.35*n[2]);
    for (int i=0;i<=16;i++)
    {
      const double t=2.0*M_PI*i/16.0;
      glVertex3d(tip[0]+0.15*(std::cos(t)*u[0]+std::sin(t)*w[0]),tip[1]+0.15*(std::cos(t)*u[1]+std::sin(t)*w[1]),tip[2]+0.15*(std::cos(t)*u[2]+std::sin(t)*w[2]));
    }
    glEnd();
    glEnable(GL_DEPTH_TEST);
  }
}

void Viewer::DrawMoments()
{
  if (!moments.show_mu && !moments.show_alpha && !moments.show_delta && !moments.show_td) return;
  const double *o=moments.origin;
  glPushAttrib(GL_ALL_ATTRIB_BITS);
  glDisable(GL_LIGHTING);
  if (moments.show_mu) Arrow(o,moments.mu,1.0,0.75,0.1);
  if (moments.show_delta) Arrow(moments.delta_origin,moments.delta,0.2,0.85,1.0);
  if (moments.show_td) Arrow(o,moments.td,1.0,0.35,0.8);
  const double mean=(moments.alpha[0][0]+moments.alpha[1][1]+moments.alpha[2][2])/3.0;
  if (moments.show_alpha && std::fabs(mean)>1e-6)
  {
    const double k=2.0/mean;
    const auto point=[&](double theta,double phi){
      const double n[3]={std::sin(theta)*std::cos(phi),std::sin(theta)*std::sin(phi),std::cos(theta)};
      double p[3];
      for (int i=0;i<3;i++) p[i]=o[i]+k*(moments.alpha[i][0]*n[0]+moments.alpha[i][1]*n[1]+moments.alpha[i][2]*n[2]);
      glVertex3dv(p); };
    glColor3d(0.2,0.85,0.7); glLineWidth(1.2f);
    for (int i=1;i<10;i++) { glBegin(GL_LINE_LOOP); for (int j=0;j<36;j++) point(M_PI*i/10.0,2.0*M_PI*j/36.0); glEnd(); }
    for (int j=0;j<12;j++) { glBegin(GL_LINE_STRIP); for (int i=0;i<=24;i++) point(M_PI*i/24.0,2.0*M_PI*j/12.0); glEnd(); }
  }
  glPopAttrib();
}

// Keep the scalar legend in screen space so it remains readable while the
// molecule is rotated or zoomed.  It is shown only for plots that actually
// map a scalar to colour (coloured surfaces, planes and contours).
void Viewer::DrawLegend(QPainter& painter,int w,int h,int s,int below)
{
  double legend_min=0.0,legend_max=0.0;
  int legend_scale=0;
  if (!plotter || !plotter->ColourLegend(&legend_min,&legend_max,&legend_scale)) return;
  {
    painter.setRenderHint(QPainter::Antialiasing,true);
    painter.scale(s,s);   // an image file draws the legend of the viewer, s times bigger
    w/=s; h/=s;
    const int top=std::max(50,below+48);   // title and mode sit above the bar
    const int bar_height=std::max(below?60:120,std::min(280,h-top-50));
    const int bar_width=18;
    const int left=std::max(12,w-112);
    for (int y=0;y<bar_height;y++)
    {
      const double t=1.0-double(y)/double(std::max(1,bar_height-1));
      const double value=legend_min+t*(legend_max-legend_min);
      double rgb[3]={0.0,0.0,0.0};
      plotter->ColourAt(value,rgb);
      painter.setPen(QColor::fromRgbF(rgb[0],rgb[1],rgb[2]));
      painter.drawLine(left,top+y,left+bar_width,top+y);
    }
    painter.setPen(legend_ink);
    painter.drawRect(left,top,bar_width,bar_height);
    const QFontMetrics fm(painter.font());
    const auto label=[&](double value,int y)
    {
      const QString text=QString::number(value,'g',5);
      painter.drawLine(left+bar_width, y, left+bar_width+4, y);
      painter.drawText(left+bar_width+7,y+fm.ascent()/2,text);
    };
    label(legend_max,top);
    if (legend_min<0.0 && legend_max>0.0)
    {
      const int zero_y=top+int(bar_height*legend_max/(legend_max-legend_min));
      label(0.0,zero_y);
    }
    else label(0.5*(legend_min+legend_max),top+bar_height/2);
    label(legend_min,top+bar_height);
    const QString mode=legend_scale==2 ? tr("signed log") :
                       (legend_scale==1 ? tr("symmetric") : tr("linear"));
    painter.drawText(left-4,top-12,mode);
    // gate U3c-5: the layer the scale belongs to, so that an image file says what it shows
    const QString title=agv && agv->winplot ? agv->winplot->LegendTitle() : QString();
    painter.drawText(QRect(8,top-48,w-16,fm.height()),Qt::AlignRight|Qt::AlignVCenter,fm.elidedText(title,Qt::ElideMiddle,w-16));
  }
}


// en fbo: offscreen redimensiona tarde el drawable y deja filas sin pintar
QImage Viewer::Grab()
{
  makeCurrent();
  QGLFramebufferObject fbo(width(),height(),QGLFramebufferObject::CombinedDepthStencil);
  if (!fbo.isValid() || !fbo.bind()) return grabFrameBuffer();
  vector<Label> drawn; labels=&drawn; image_size=size();
  PaintScene();
  glColorMask(GL_FALSE,GL_FALSE,GL_FALSE,GL_TRUE); glClear(GL_COLOR_BUFFER_BIT); glColorMask(GL_TRUE,GL_TRUE,GL_TRUE,GL_TRUE);
  fbo.release();
  QImage image=fbo.toImage().convertToFormat(QImage::Format_RGB32);
  labels=0; image_size=QSize();
  QPainter painter(&image);
  painter.setPen(QColor::fromRgbF(tag_color[0],tag_color[1],tag_color[2]));
  for (const Label& l:drawn) { painter.setFont(l.font); painter.drawText(QPointF(l.x,height()-l.y),l.text); }
  painter.setFont(font());
  const int below=agv && agv->winplot ? agv->winplot->PaintPhaseLegend(painter,legend_ink,width()) : 0;
  if (plotter && plotter->ColourLegend(0,0,0)) DrawLegend(painter,width(),height(),1,below);
  return image;
}

bool Viewer::SaveImage(const QString& path,int s,bool legend,QString* err)
{
  makeCurrent();
  GLint most=0,dims[2]={0,0},was[4];
  glGetIntegerv(GL_MAX_RENDERBUFFER_SIZE,&most); glGetIntegerv(GL_MAX_VIEWPORT_DIMS,dims); glGetIntegerv(GL_VIEWPORT,was);
  const int wide=std::min(most,dims[0]),high=std::min(most,dims[1]);
  const int w=width()*s,h=height()*s;
  if (w>wide || h>high)
  {
    int fit=0;
    for (int k:{4,2,1}) if (!fit && width()*k<=wide && height()*k<=high) fit=k;
    *err=fit ? tr("×%1 needs %2 × %3 pixels and the graphics card allows %4 × %5; ×%6 is the largest for this view").arg(s).arg(w).arg(h).arg(wide).arg(high).arg(fit)
             : tr("the graphics card allows %1 × %2 pixels and the view is larger").arg(wide).arg(high);
    return false;
  }
  QGLFramebufferObject fbo(w,h,QGLFramebufferObject::CombinedDepthStencil);
  if (!fbo.isValid() || !fbo.bind()) { *err=tr("the graphics card gave no %1 × %2 frame buffer").arg(w).arg(h); return false; }
  // Contract 5.6: always on white, with the inks of the light theme, without the guides of the viewer.
  const bool gradient=gradient_background; const double tag[3]={tag_color[0],tag_color[1],tag_color[2]};
  const QColor ink=legend_ink; const vector<size_t> chosen=selected_atoms;
  gradient_background=false; tag_color[0]=tag_color[1]=tag_color[2]=0.2; legend_ink=Theme::Color("ink",true); selected_atoms.clear();
  const bool frames=plotter->plane_frames,lists=plotter->use_lists; const float pen=plotter->pen;
  plotter->plane_frames=false; plotter->use_lists=false; plotter->pen=pen*s;   // a display list keeps the line width it was built with
  vector<Label> drawn; labels=&drawn;
  image_size=QSize(w,h); glClearColor(1.0,1.0,1.0,1.0);
  PaintScene();
  glColorMask(GL_FALSE,GL_FALSE,GL_FALSE,GL_TRUE); glClear(GL_COLOR_BUFFER_BIT); glColorMask(GL_TRUE,GL_TRUE,GL_TRUE,GL_TRUE);   // translucent layers leave alpha below 1
  fbo.release();
  QImage image=fbo.toImage().convertToFormat(QImage::Format_RGB32);
  labels=0; image_size=QSize(); glViewport(was[0],was[1],was[2],was[3]); glClearColor(bg[0],bg[1],bg[2],bg[3]);
  plotter->plane_frames=frames; plotter->use_lists=lists; plotter->pen=pen;
  {
    QPainter painter(&image);
    painter.setRenderHint(QPainter::TextAntialiasing,true);
    painter.save(); painter.scale(s,s); painter.setPen(QColor::fromRgbF(0.2,0.2,0.2));
    for (const Label& l:drawn) { painter.setFont(l.font); painter.drawText(QPointF(l.x/s,(h-l.y)/s),l.text); }
    painter.restore();
    QFont f=font(); f.setPixelSize(QFontInfo(f).pixelSize()); painter.setFont(f);
    if (legend)
    {
      painter.save(); painter.scale(s,s);
      const int below=agv && agv->winplot ? agv->winplot->PaintPhaseLegend(painter,legend_ink,w/s) : 0;
      painter.restore();
      DrawLegend(painter,w,h,s,below);
    }
  }
  gradient_background=gradient; tag_color[0]=tag[0]; tag_color[1]=tag[1]; tag_color[2]=tag[2]; legend_ink=ink; selected_atoms=chosen;
  updateGL();
  image.setDotsPerMeterX(qRound(96.0*s/0.0254)); image.setDotsPerMeterY(qRound(96.0*s/0.0254));   // LaTeX prints every scale at the size of x1
  if (!image.save(path,"PNG")) { *err=tr("%1 could not be written").arg(path); return false; }
  return true;
}

void Viewer::mousePressEvent( QMouseEvent *e )
{
  press_x=e->x();press_y=e->y();
  if(drawing)return;
  mouse[0] = e->x();
  mouse[1] = e->y();
  if ( ( agv->status & SFB  ) ||
       ( agv->status & SFA  ) ||
       ( agv->status & SFD  ) ||
       ( agv->status & SFFV ) ||
       ( agv->status & SFRV ) ||
       ( agv->status & SFAV ) ||
       ( agv->status & SFDV ) ||
       ( agv->status & SFPB ) ||       
       ( agv->status & SFPG ) )
  {
    PickAtom();
  };
  /*
  if ( agv->status & SFSURF )
  {
    PickSurface();
  }
  */
}

void Viewer::mouseMoveEvent( QMouseEvent *e )
{
  if(drawing && (e->buttons()&Qt::LeftButton))return;
  bool rotate = false;
  int sx = e->x() - mouse[0];
  int sy = e->y() - mouse[1];

  if ( abs(sx) > (signed)width()/100 && abs(sx) > abs(sy) ) 
  {
    mouse[0] = e->x();
    Rotate( (double)((180*sx)/(signed)width() % 360), 0.0, 1.0, 0.0); 
    rotate = true;
  };

  if ( abs(sy) > (signed)height()/100 && abs(sx) < abs(sy) ) 
  {
    mouse[1] = e->y();
    Rotate( (double)((180*sy)/(signed)height() % 360), 1.0, 0.0, 0.0); 
    rotate = true;
  };

  if ( rotate )
  {
    Redraw();
  }
}

void Viewer::mouseReleaseEvent( QMouseEvent *e )
{
  mouse[0] = e->x();
  mouse[1] = e->y();
  ctrl_pick=e->modifiers()&Qt::ControlModifier;
  if(e->button()==Qt::LeftButton && std::abs(e->x()-press_x)+std::abs(e->y()-press_y)<5) {
    if(drawing && agv->wingeo->EditingEnabled()) {PickAtom();if(last_picked<0)DrawPoint(e->x(),e->y());}
    else if(agv->status==0)PickAtom();
  }
}
void Viewer::ClearSelection() {selected_atoms.clear();draw_anchor=-1;Redraw();if(agv->wingeo)agv->wingeo->ShowSelection();}
void Viewer::SelectOnly(int atom) {
  selected_atoms.clear();
  if(atom>=0 && atom<sys->mol->Natom())selected_atoms.push_back(atom);
  draw_anchor=atom;Redraw();
}
void Viewer::ToggleSelection(int atom) {
  if(atom<0 || atom>=sys->mol->Natom())return;
  const int at=SelectedAtom(atom);   // position or -1
  if(at<0)selected_atoms.push_back(atom);else selected_atoms.erase(selected_atoms.begin()+at);
  draw_anchor=-1;Redraw();
  if(agv->wingeo)agv->wingeo->ShowSelection();
}
void Viewer::DrawPoint(int x,int y)
{
  makeCurrent();
  GLdouble model[16],projection[16];GLint viewport[4];
  glGetIntegerv(GL_VIEWPORT,viewport);glMatrixMode(GL_MODELVIEW);
  glPushMatrix();glLoadIdentity();
  glTranslatef(trans[0],trans[1],trans[2]);glMultMatrixd(rot);glScalef(scale,scale,scale);
  glTranslated(-scene_center[0],-scene_center[1],-scene_center[2]);
  glGetDoublev(GL_MODELVIEW_MATRIX,model);glGetDoublev(GL_PROJECTION_MATRIX,projection);glPopMatrix();
  double ox=scene_center[0],oy=scene_center[1],oz=scene_center[2],wx,wy,wz,px,py,pz;
  if(draw_anchor>=0 && draw_anchor<sys->mol->Natom()) {
    Atom* a=sys->mol->atom[draw_anchor];ox=a->x;oy=a->y;oz=a->z;
  }
  if(!gluProject(ox,oy,oz,model,projection,viewport,&wx,&wy,&wz) ||
     !gluUnProject(x,viewport[3]-y,wz,model,projection,viewport,&px,&py,&pz))return;
  agv->wingeo->PlaceAtom(px,py,pz,draw_anchor);
}
void Viewer::keyPressEvent(QKeyEvent *keyEvent)
{
  if(keyEvent->matches(QKeySequence::Undo) && agv->wingeo->EditingEnabled()){
    agv->wingeo->UndoGeometry();keyEvent->accept();return;
  }
  if(keyEvent->key()==Qt::Key_Escape){agv->wingeo->CancelSelection();keyEvent->accept();return;}
  if (keyEvent->key()==Qt::Key_Up)
  {
    Rotate( -10.0, 1.0, 0.0, 0.0); 
    Redraw();
    keyEvent->accept();
  }
  else if (keyEvent->key()==Qt::Key_Down)
  {
    Rotate( 10.0, 1.0, 0.0, 0.0); 
    Redraw();
    keyEvent->accept();
  }
  else if (keyEvent->key()==Qt::Key_Left)
  {
    Rotate( -10.0, 0.0, 1.0, 0.0); 
    Redraw();
    keyEvent->accept();
  }
  else if (keyEvent->key()==Qt::Key_Right)
  {
    Rotate( 10.0, 0.0, 1.0, 0.0); 
    Redraw();
    keyEvent->accept();
  }
  else
  {
    keyEvent->ignore();
  }
}

void Viewer::Rotate( double angle , double x , double y , double z )
{
  int i,j,k;
  double cosp,sinp,cost,norma;
  double m[3][3];
  double mm[3][3];
  double rm[3][3];
  double u[3];

  u[0] = x;
  u[1] = y;
  u[2] = z;
  norma = sqrt(u[0]*u[0] + u[1]*u[1] + u[2]*u[2]);
  if ( norma == 0.0 )
  {
    return;
  }
  u[0] = u[0]/norma;
  u[1] = u[1]/norma;
  u[2] = u[2]/norma;
  angle = angle*M_PI/180.0;
  cosp = cos(angle);
  sinp = sin(angle);
  cost = 1.0 - cosp;
  m[0][0] = u[0]*u[0]*cost + cosp;
  m[0][1] = u[0]*u[1]*cost - u[2]*sinp;
  m[0][2] = u[0]*u[2]*cost + u[1]*sinp;
  m[1][0] = u[0]*u[1]*cost + u[2]*sinp;
  m[1][1] = u[1]*u[1]*cost + cosp;
  m[1][2] = u[1]*u[2]*cost - u[0]*sinp;
  m[2][0] = u[0]*u[2]*cost - u[1]*sinp;
  m[2][1] = u[1]*u[2]*cost + u[0]*sinp;
  m[2][2] = u[2]*u[2]*cost + cosp;

  k = 0;
  for ( i = 0 ; i < 3 ; i++ )
  {
    for ( j = 0 ; j < 3 ; j++ )
    {
      rm[j][i] = rot[k];
      k++;
    };
    k++;
  };

  for ( i = 0 ; i < 3 ; i++ )
  {
    for ( j = 0 ; j < 3 ; j++ )
    {
      mm[i][j] = 0.0;
      for ( k = 0 ; k < 3 ; k++ )
      {
        mm[i][j] += m[i][k]*rm[k][j];
      };
    };
  };

  k = 0;
  for ( i = 0 ; i < 3 ; i++ )
  {
    for ( j = 0 ; j < 3 ; j++ )
    {
      rot[k] = mm[j][i];
      k++;
    };
    k++;
  };

}
void Viewer::ResetRotation(void)
{
  for ( int i = 0 ; i < 16 ; i++ )
    rot[i] = 0.0;
  rot[0]  = 1.0;
  rot[5]  = 1.0;
  rot[10] = 1.0;
  rot[15] = 1.0;
}

void Viewer::ZoomIn()
{
  scale *= 1.1;
  Redraw();
}

void Viewer::ZoomOut()
{
  scale /= 1.1;
  Redraw();
}

void Viewer::wheelEvent(QWheelEvent *event)
{
  if (event->delta()>0)
  {
    ZoomIn();
  } 
  else 
  {
    if (event->delta()<0)
    {
      ZoomOut();
    }
  }
}

void Viewer::DrawSurfaces()
{
  // Opaque layers first; blended ones last, so they do not hide what is behind.
  for ( int pass = 0 ; pass < 2 ; pass++ )
    for ( int i = 0 ; i < plotter->NSurf(); i++ )
      if ( (plotter->surface[i]->color[3] < 1.0) == (pass == 1) )
        plotter->DoSurface( i );
};

void Viewer::PickSurface( void )
{
  GLfloat picksize=3.0;
  GLuint buffer[512];
  GLint viewport[4];
  GLint hits;

  glGetIntegerv( GL_VIEWPORT , viewport );
  glSelectBuffer( 512 , buffer );
  glInitNames();
  glMatrixMode( GL_PROJECTION );
  glLoadIdentity();
  gluPickMatrix( (GLfloat)mouse[0] ,
                 (GLfloat)(viewport[3]-mouse[1]) ,
                  picksize , picksize , viewport );
  if (perspective) 
    glFrustum( -view_width/2 , view_width/2, 
           -view_height/2, view_height/2,
            view_near, view_far );
  else
    glOrtho( -view_width/2 , view_width/2, 
           -view_height/2, view_height/2,
            view_near, view_far );
  glRenderMode( GL_SELECT );
  glMatrixMode( GL_MODELVIEW );
  glTranslatef( trans[0] , trans[1] , trans[2] );
  glPushMatrix();
  glMultMatrixd( rot );
  glScalef( scale , scale , scale );
  glTranslated(-scene_center[0],-scene_center[1],-scene_center[2]);

  for ( int i = 0 ; i < plotter->NSurf() ; i++ )
  {
    glPushMatrix();
    glPushName( i );
    plotter->DoSurface( i );
    glPopName();
    glPopMatrix();
  };

  glPopMatrix();
  hits = glRenderMode( GL_RENDER );
  Project();
  if ( hits > 0 )
  {
    SaveSelection( (int) buffer[3] );
  }; 
}

void Viewer::PickAtom( void )
{
  last_picked=-1;
  makeCurrent();
  GLfloat picksize=3.0;
  GLuint buffer[512];
  GLint viewport[4];
  GLint hits;
  int iatom;

  glGetIntegerv( GL_VIEWPORT , viewport );
  glSelectBuffer( 512 , buffer );
  glInitNames();
  glMatrixMode( GL_PROJECTION );
  glLoadIdentity();
  gluPickMatrix( (GLfloat)mouse[0] ,
                 (GLfloat)(viewport[3]-mouse[1]) ,
                 picksize , picksize , viewport );
  if (perspective) 
    glFrustum( -view_width/2 , view_width/2, 
           -view_height/2, view_height/2,
            view_near, view_far );
  else
    glOrtho( -view_width/2 , view_width/2, 
           -view_height/2, view_height/2,
            view_near, view_far );
  glRenderMode( GL_SELECT );
  glMatrixMode( GL_MODELVIEW );
  glTranslatef( trans[0] , trans[1] , trans[2] );
  glPushMatrix();
  glMultMatrixd( rot );
  glScalef( scale , scale , scale );
  glTranslated(-scene_center[0],-scene_center[1],-scene_center[2]);
  for ( iatom = 0 ; iatom < agv->wingeo->mol->Natom() ; iatom++ )
  {
    glPushMatrix();
    glPushName( iatom );
    agv->model->DrawMolecule( iatom , false );
    glPopName();
    glPopMatrix();
  }

  glPopMatrix();
  hits = glRenderMode( GL_RENDER );
  Project();
  if ( hits > 0 )
  {
    unsigned int closest=0xffffffffu;int chosen=-1;unsigned int *p=buffer;
    for(int hit=0;hit<hits;++hit){unsigned int names=*p++,depth=*p++;++p;
      if(names && depth<closest){closest=depth;chosen=p[names-1];}p+=names;}
    if(chosen>=0)SaveSelection(chosen);
  };
}

void Viewer::SaveSelection( int n )
{
  last_picked=n;
  if(!drawing && agv->status==0 && ctrl_pick) {
    ToggleSelection(n);agv->Report("%d atoms selected",int(selected_atoms.size()));return;
  }
  if(drawing || agv->status==0) {
    SelectOnly(n);agv->wingeo->SelectAtom(n);
    agv->Report("Atom %d selected",n+1);return;
  }
  bool changed;

  changed = false;

  if ( agv->status & SFSURF )
  {
    agv->app->beep();
    agv->status &= ~SFSURF;
    QColor color; 
    color = QColorDialog::getColor( color , this );
    double col[4];
    plotter->GetColor( n , col );
    col[0] = color.red()/255.0;
    col[1] = color.green()/255.0;
    col[2] = color.blue()/255.0;
    plotter->SetColor( n , col );
    // shortcut: the layer swatch keeps its old colour after this pick; route it through WinPlot::ColourLayer if the pick tool stays.
    agv->SetCursor( "Normal" );
    Redraw();
  }
  else if ( agv->status & SFRV )
  {
    if ( SelectedAtom( n ) < 0 )
    {
      agv->app->beep();
      selected_atoms.push_back( n );
      if ( selected_atoms.size() == 2 )
      {
        monitored_bonds.push_back( selected_atoms );
        selected_atoms.clear();
        agv->status &= ~SFRV;
        agv->Report("Atom %d selected, selection done",n + 1);  
        agv->SetCursor( "Normal" );
      }
      else
      {
        agv->Report("Atom %d selected, select another",n + 1);  
      };
      Redraw();
    };
  }
  else if ( agv->status & SFPG )
  {
    if ( SelectedAtom( n ) < 0 )
    {
      agv->app->beep();
      selected_atoms.push_back( n );
      if ( selected_atoms.size() == 3 )
      {
        int ref[3];
        ref[0] = selected_atoms[0];
        ref[1] = selected_atoms[1];
        ref[2] = selected_atoms[2];
        agv->status &= ~SFPG;
        if (agv->wingeo->SGDrv(ref))
        {
          agv->Report("Group building failed");
        }
        else
        {
          agv->wingeo->Update();
          changed = true;
        }
      }
      else
      {
        agv->Report("Symmetry: %d/3 reference atoms selected",int(selected_atoms.size()));
        Redraw();
      };
    };
  }
  else if ( agv->status & SFPB )
  {
    if ( SelectedAtom( n ) < 0 )
    {
      agv->app->beep();
      selected_atoms.push_back( n );
      if ( selected_atoms.size() == 2 )
      {
        agv->status &= ~SFPB;
        changed = true;
      }
      else
      {
        agv->Report("Atom %d selected, select another",n + 1);
      };
      Redraw();
    };
  }
  else if ( agv->status & SFAV )
  {
    if ( SelectedAtom( n ) < 0 )
    {
      agv->app->beep();
      selected_atoms.push_back( n );
      if ( selected_atoms.size() == 3 )
      {
        monitored_angles.push_back( selected_atoms );
        selected_atoms.clear();
        agv->status &= ~SFAV;
        agv->Report("Atom %d selected, selection done",n + 1);  
        agv->SetCursor( "Normal" );
      }
      else
      {
        agv->Report("Atom %d selected",n + 1);  
      };
      Redraw();
    };
  }
  else if ( agv->status & SFDV )
  {
    if ( SelectedAtom( n ) < 0 )
    {
      agv->app->beep();
      selected_atoms.push_back( n );
      if ( selected_atoms.size() == 4 )
      {
        monitored_dihedrals.push_back( selected_atoms );
        selected_atoms.clear();
        agv->status &= ~SFDV;
        agv->Report("Atom %d selected, selection done",n + 1);  
        agv->SetCursor( "Normal" );
      }
      else
      {
        agv->Report("Atom %d selected",n + 1);  
      };
      Redraw();
    };
  } 
  else if ( agv->status & SFB )
  {
    agv->app->beep();
    agv->app->beep();
    agv->app->beep();
    agv->Report( "Atom %d selected",n+1);
    agv->status &= ~SFB;
    if ( agv->wingeo->mol->Natom() == 2 )
    {
      agv->wingeo->AddAtom( n + 1, 2 - n, 1);
      changed = true;
    }
    else
    {
      agv->status |= SFA;
      selected_atoms.push_back( n );
      Redraw();
      agv->Report("Atom %d selected",n + 1);
    };
  }
  else if ( agv->status & SFA )
  {
    if ( SelectedAtom( n ) < 0 )
    {
      selected_atoms.push_back( n );
      agv->app->beep();
      agv->Report( "Atom %d selected",n+1);
      agv->status &= ~SFA;
      if ( agv->wingeo->mol->Natom() == 3 )
      {
        agv->wingeo->AddAtom( selected_atoms[0] + 1, n + 1,
                                   4 - selected_atoms[0] - n);
        changed = true;
      }
      else
      {
        agv->status |= SFD;
        Redraw();
        agv->Report( "Atom %d selected",n + 1);
      };
    };
  }
  else if ( agv->status & SFD )
  {
    if ( SelectedAtom( n ) < 0 )
    {
      selected_atoms.push_back( n );
      agv->app->beep();
      agv->Report("Atom %d selected",n+1);
      agv->status &= ~SFD;
      agv->wingeo->AddAtom(selected_atoms[0] + 1,
                                selected_atoms[1] + 1, n + 1);
      changed = true;
    };
  };

  if ( changed )
  {
    selected_atoms.clear();
    agv->SetCursor( "Normal" );
  };
}

int Viewer::SelectedAtom( size_t n )
{
  for ( size_t i = 0 ; i < selected_atoms.size() ; i++ )
  {
    if ( n == selected_atoms[i] )
    {
      return i; 
    };
  };
  return -1; 
}

void Viewer::ChangeTags( const QString &new_tag_type )
{
  tag_type = new_tag_type;
  if (tag_type=="Mulliken Charge") 
    sys->EvaluateCharges("Mulliken",-1,false);
  else if (tag_type=="Mulliken Electrons") 
    sys->EvaluateCharges("Mulliken",ELECTRON,false);
  else if (tag_type=="Mulliken Protons") 
    sys->EvaluateCharges("Mulliken",PROTON,false);
  /*
  else if (tag_type=="Hirshfeld Charge") 
    green->sys->PrepareCharges((char*)"Hirshfeld",false);
  else if (tag_type=="Mulliken Charge Response") 
    green->sys->PrepareCharges((char*)"Mulliken",true);
  else if (tag_type=="Hirshfeld Charge Response") 
    green->sys->PrepareCharges((char*)"Hirshfeld",true);
  */
  Redraw();
}

void Viewer::Write(char* text, Vector p, size_t fontsize)
{
  QFont font( "Helvetica" , fontsize );
  if (labels)   // an image file: renderText cannot reach its frame buffer, the label is painted on the picture after
  {
    GLdouble mv[16],pr[16],x,y,z; GLint vp[4];
    glGetDoublev(GL_MODELVIEW_MATRIX,mv); glGetDoublev(GL_PROJECTION_MATRIX,pr); glGetIntegerv(GL_VIEWPORT,vp);
    gluProject(p[0],p[1],p[2],mv,pr,vp,&x,&y,&z);
    font.setPixelSize(QFontInfo(font).pixelSize());   // the size it has in the viewer, whatever the dots per inch of the picture
    labels->push_back({x,y,QString(text),font});
    return;
  }
  glColor3f( tag_color[0] , tag_color[1] , tag_color[2] );
  glDisable( GL_LIGHTING );
  glEnable( GL_LINE_STIPPLE );
  glLineStipple( 1 , 0xf0f0 );
  renderText( p[0] , p[1] , p[2] , QString(text), font );
  glDisable( GL_LINE_STIPPLE );
  glEnable( GL_LIGHTING );
}

void Viewer::DrawStrings()
{
  int i,iatom,j,jatom,katom,latom;
  size_t fontsize=32;
  double val,ss;
  double ra[3],rb[3],rc[3],rd[3];
  char word[MAXSTR];
  static int angle_step = 3;
  Vector rva,rvb,rvc,rvd;
  Vector auxa,auxb,auxc;
  Vector va,vb,vc,vd,vshift;

  //rfm glColor3f( tag_color[0] , tag_color[1] , tag_color[2] );
  //vshift = Vector( rot[2], rot[6] , rot[10] );
  Atom *atom;

  glDisable( GL_LIGHTING );
  glEnable( GL_LINE_STIPPLE );
  glLineStipple( 1 , 0xf0f0 );

  for ( i = 0 ; i <(signed)monitored_bonds.size() ; i++ )
  {
    iatom = monitored_bonds[i][0];
    jatom = monitored_bonds[i][1];
    if (!AtomVisible(iatom) || !AtomVisible(jatom)) continue;
    atom = agv->wingeo->mol->atom[iatom];
    ra[0] = atom->x;
    ra[1] = atom->y;
    ra[2] = atom->z;
    va = Vector(ra);
    atom = agv->wingeo->mol->atom[jatom];
    rb[0] = atom->x;
    rb[1] = atom->y;
    rb[2] = atom->z;
    vb = Vector(rb);
    glBegin( GL_LINES );
      glVertex3d( ra[0] , ra[1] , ra[2] );
      glVertex3d( rb[0] , rb[1] , rb[2] );
    glEnd();
    vc = va - vb;
    val = BohrToAngstrom(vc.Norm()); 
    va += vb;
    va *= 0.5;
    vb = vshift;
    vb *= ss;
    va += vb;
    sprintf(word,"%3.3f Å",val);
    Write(word, va, fontsize );
  };

  for ( i = 0 ; i <(signed)monitored_angles.size() ; i++ )
  {
    iatom = monitored_angles[i][0];
    jatom = monitored_angles[i][1];
    katom = monitored_angles[i][2];
    if (!AtomVisible(iatom) || !AtomVisible(jatom) || !AtomVisible(katom)) continue;
    atom = agv->wingeo->mol->atom[iatom];
    ra[0] = atom->x;
    ra[1] = atom->y;
    ra[2] = atom->z;
    va = Vector(ra);
    atom = agv->wingeo->mol->atom[jatom];
    rb[0] = atom->x;
    rb[1] = atom->y;
    rb[2] = atom->z;
    vb = Vector(rb);
    atom = agv->wingeo->mol->atom[katom];
    rc[0] = atom->x;
    rc[1] = atom->y;
    rc[2] = atom->z;
    vc = Vector(rc);

    rva = va - vb;
    rvc = vc - vb;
    rva ^= 1.0;
    rvc ^= 1.0;
    rvb = rva > rvc;
    val = 180.0/M_PI*acos( rva.Dot( rvc ) );
    sprintf(word,"%3.1f°",val);
    rva ^= 1.0;
    rva.Rotate( rvb , val/2.0 );
    rva *= 1.7;   // label past the arc, off the bond labels
    rvc = vb + rva;
    rva ^= 1.0;
    rva.Rotate( rvb , -val/2.0 );
    Write(word, rvc, fontsize );

    glBegin( GL_LINES );
    glVertex3d( va[0] , va[1], va[2] );
    glVertex3d( vb[0] , vb[1], vb[2] );
    glVertex3d( vb[0] , vb[1], vb[2] );
    glVertex3d( vc[0] , vc[1], vc[2] );
    glEnd();
    glBegin( GL_POINTS );
    for ( j = 0 ; j < (int) val ; j += angle_step )
    {
      rva.Rotate( rvb , (double)angle_step );
      rvc = vb + rva;
      glVertex3d( rvc[0] , rvc[1] , rvc[2] );
    };
    glEnd();
  };

  for ( i = 0 ; i <(signed)monitored_dihedrals.size() ; i++ )
  {
    iatom = monitored_dihedrals[i][0];
    jatom = monitored_dihedrals[i][1];
    katom = monitored_dihedrals[i][2];
    latom = monitored_dihedrals[i][3];
    if (!AtomVisible(iatom) || !AtomVisible(jatom) || !AtomVisible(katom) || !AtomVisible(latom)) continue;
    atom = agv->wingeo->mol->atom[iatom];
    ra[0] = atom->x;
    ra[1] = atom->y;
    ra[2] = atom->z;
    va = Vector(ra);
    atom = agv->wingeo->mol->atom[jatom];
    rb[0] = atom->x;
    rb[1] = atom->y;
    rb[2] = atom->z;
    vb = Vector(rb);
    atom = agv->wingeo->mol->atom[katom];
    rc[0] = atom->x;
    rc[1] = atom->y;
    rc[2] = atom->z;
    vc = Vector(rc);
    atom = agv->wingeo->mol->atom[latom];
    rd[0] = atom->x;
    rd[1] = atom->y;
    rd[2] = atom->z;
    vd = Vector(rd);

    rva = va - vb;
    rvc = vc - vb;
    rvd = vd - vc;
    rva ^= 1.0;
    rvc ^= 1.0;
    rvd ^= 1.0;
    auxa = rvc;
    auxa *= -rva.Dot( rvc );
    auxa += rva;
    auxa ^= 1.0;
    auxb = rvc;
    auxb *= -rvd.Dot( rvc );
    auxb += rvd;
    auxb ^= 1.0;
    auxc = auxa;
    auxc.Rotate( rvc , -90.0 );
    val = auxa.Dot( auxb );
    if ( val < 0.0 )  
    {
      if ( auxb.Dot( auxc ) < 0.0 )
      {
        val = 360.0 - 180.0/M_PI*acos( val );
      }
      else
      {
        val =  180.0/M_PI*acos( val );
      }
    }
    else
    {
      if ( auxb.Dot( auxc ) < 0.0 )
      {
        val = 360.0 - 180.0/M_PI*acos( val );
      }
      else
      {
        val = 180.0/M_PI*acos( val );
      }
    };
    sprintf(word,"%3.1f°",val);
    auxa = rvc;
    auxa *= -rva.Dot( rvc );
    auxa += rva;
    auxa.Rotate( rvc , -val/2.0 );
    auxb = vb + vc; 
    auxb *= 0.5; 
    auxb += auxa;
    auxa.Rotate( rvc , val/2.0 );
    Write(word, auxb,  fontsize);

    auxb = vb + vc; 
    auxb *= 0.5; 
    auxb += auxa;
    glBegin( GL_LINES );
    glVertex3d( auxb[0] , auxb[1], auxb[2] );
    glVertex3d( va[0] , va[1], va[2] );
    glVertex3d( auxb[0] , auxb[1], auxb[2] );
    glVertex3d( vb[0] , vb[1], vb[2] );
    glVertex3d( auxb[0] , auxb[1], auxb[2] );
    glVertex3d( vc[0] , vc[1], vc[2] );
    auxa.Rotate( rvc , -val );
    auxb = vb + vc; 
    auxb *= 0.5; 
    auxb += auxa;
    auxa.Rotate( rvc , val );
    glVertex3d( auxb[0] , auxb[1], auxb[2] );
    glVertex3d( vb[0] , vb[1], vb[2] );
    glVertex3d( auxb[0] , auxb[1], auxb[2] );
    glVertex3d( vc[0] , vc[1], vc[2] );
    glVertex3d( auxb[0] , auxb[1], auxb[2] );
    glVertex3d( vd[0] , vd[1], vd[2] );
    glEnd();

    glBegin( GL_POINTS );
    for ( j = 0 ; j < (int)val ; j += angle_step )
    {
      auxa.Rotate( rvc , -(double)angle_step );
      auxb = vb + vc; 
      auxb *= 0.5; 
      auxb += auxa;
      glVertex3d( auxb[0], auxb[1], auxb[2] );
    };
    glEnd();
  };

  /*
  for ( i = 0 ; i < user_label.size() ; i++ )
  {
    renderText( user_label[i].x, 
                user_label[i].y, 
                QString( user_label[i].text ), QFont( "Helvetica" , 32 )); 
  }
  */

  // Atom labels 
  if ( ! (tag_type == "None" ) )
  {
    ss = 10.0*scale*agv->model->srs;
    vb = vshift;
    vb *= ss;
    glColor3f( tag_color[0] , tag_color[1] , tag_color[2] );
    for ( iatom = 0 ; iatom < agv->wingeo->mol->Natom() ; iatom++ )
    {
      atom = agv->wingeo->mol->atom[iatom];
      ra[0] = atom->x;
      ra[1] = atom->y;
      ra[2] = atom->z;
      va = Vector(ra);
      va += vb;
      if ( tag_type == "Symbols" )
      {
        sprintf(word,"%s",ELEMENT_SYMBOL[atom->atomic_number]);
      }
      else if ( tag_type == "Numbers" )
      {
        sprintf(word,"(%d)",iatom+1);
      }
      else if ( tag_type == "Sym+Num" )
      {
        sprintf(word,"%s(%d)",ELEMENT_SYMBOL[atom->atomic_number],iatom+1);
      }
      else if ( tag_type == "Mulliken Charge" || 
                tag_type == "Mulliken Electrons" ||
                tag_type == "Mulliken Protons" ||
                tag_type == "Hirshfeld Charge" ||
                tag_type == "Mulliken Charge Response" || 
                tag_type == "Hirshfel Charge Response" )
      {  
        sprintf(word,"%.2f",sys->GetAtomCharge(iatom));
      }
      else
      {
        break;
      }
      Write( word, va, fontsize );
    }
  };

  glEnable( GL_LIGHTING );
  glDisable( GL_LINE_STIPPLE );
}

#endif
