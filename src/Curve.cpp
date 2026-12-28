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
#include <iostream>
#include <algorithm>
#include <cmath>

#include <Curve.h>
#include <Theme.h>
#include <QFileDialog>
#include <QPixmap>

static int offset = 2;

Curve::Curve( QWidget* wdg )
     : QWidget( wdg )
{
  shape = Polygon;
  antialiased = false;

  sel = -1;
  xmin=0.0; xmax=1.0; ymin=0.0; ymax=1.0;
  plot_title="SCF total energy";
  x_label="SCF cycle";
  y_label="Energy / hartree";

  x.clear();
  y.clear();
}

QSize Curve::minimumSizeHint() const
{
  return QSize(100, 100);
}

QSize Curve::sizeHint() const
{
  return QSize(400, 200);
}

void Curve::setShape(Shape shape)
{
  this->shape = shape;
  update();
}

void Curve::setPen(const QPen &pen)
{
    this->pen = pen;
    update();
}

void Curve::setBrush(const QBrush &brush)
{
    this->brush = brush;
    update();
}

void Curve::setAntialiased(bool antialiased)
{
    this->antialiased = antialiased;
    update();
}

void Curve::setTransformed(bool transformed)
{
    this->transformed = transformed;
    update();
}

void Curve::Redraw()
{
  update();
}

void Curve::paintEvent(QPaintEvent *)
{
  QPainter painter(this);
  painter.setRenderHint(QPainter::Antialiasing,true);
  const bool light=Theme::Light();   // read at paint: the theme switch repaints it
  const QColor ink=Theme::Color("ink",light),accent=Theme::Color("accent",light);
  QColor grid=ink; grid.setAlpha(46);
  painter.fillRect(rect(),Theme::Color("card",light));

  const int left=72,right=18,top=24,bottom=42;
  const QRect plot(left,top,std::max(10,width()-left-right),std::max(10,height()-top-bottom));
  painter.setPen(QPen(ink,1));
  painter.drawRect(plot);
  painter.drawText(QRect(0,2,width(),18),Qt::AlignCenter,plot_title);
  painter.drawText(QRect(left,height()-30,plot.width(),20),Qt::AlignCenter,x_label);
  painter.save();
  painter.translate(18,top+plot.height()/2);
  painter.rotate(-90);
  painter.drawText(QRect(-plot.height()/2,-10,plot.height(),20),Qt::AlignCenter,y_label);
  painter.restore();

  if (x.empty() || y.empty()) return;
  double dx=xmax-xmin,dy=ymax-ymin;
  if (std::fabs(dx)<1.0e-14) dx=1.0;
  if (std::fabs(dy)<1.0e-14) dy=std::max(1.0e-8,std::fabs(ymax)*1.0e-8);
  const double pad=0.08*dy;
  const double yminp=ymin-pad,ymaxp=ymax+pad,dyp=ymaxp-yminp;

  auto xp=[&](double v){ return plot.left()+int((v-xmin)/dx*plot.width()); };
  auto yp=[&](double v){ return plot.bottom()-int((v-yminp)/dyp*plot.height()); };

  painter.setPen(QPen(grid,1));
  for (int k=1;k<5;k++)
  {
    int yy=plot.top()+k*plot.height()/5;
    painter.drawLine(plot.left(),yy,plot.right(),yy);
  }
  painter.setPen(QPen(accent,2));
  for (size_t i=1;i<x.size();i++) painter.drawLine(xp(x[i-1]),yp(y[i-1]),xp(x[i]),yp(y[i]));
  painter.setBrush(QBrush(accent));
  for (size_t i=0;i<x.size();i++) painter.drawEllipse(QPoint(xp(x[i]),yp(y[i])),3,3);

  painter.setPen(ink);
  painter.drawText(2,plot.top()+8,QString::number(ymax,'g',10));
  painter.drawText(2,plot.bottom(),QString::number(ymin,'g',10));
  painter.drawText(plot.left(),plot.bottom()+18,QString::number(xmin,'g',5));
  painter.drawText(plot.right()-35,plot.bottom()+18,QString::number(xmax,'g',5));
}

void Curve::SetData( double* xx, double *yy, int n)
{
  x.clear();
  y.clear();
  for ( int i = 0 ; i < n ; i++ )
  {
    x.push_back( xx[i] );
    y.push_back( yy[i] );
  }
  if ( x.size() == 0 || y.size() == 0) { update(); return; }

  xmin = x[0];
  ymin = y[0];
  xmax = x[0];
  ymax = y[0];
  for ( int i = 1 ; i < n ; i++ )
  {
    if ( x[i] < xmin ) xmin = x[i];
    if ( x[i] > xmax ) xmax = x[i];
    if ( y[i] < ymin ) ymin = y[i];
    if ( y[i] > ymax ) ymax = y[i];
  }
  update();
}

void Curve::SetBounds( double xxmin, double xxmax ,
                              double yymin, double yymax )
{
  xmin = xxmin;
  xmax = xxmax;
  ymin = yymin;
  ymax = yymax;
}

void Curve::SetLabels(const QString& title,const QString& xlabel,const QString& ylabel)
{
  plot_title=title;
  x_label=xlabel;
  y_label=ylabel;
  update();
}

void Curve::SaveImage()
{
  QString filename = QFileDialog::getSaveFileName(this, tr("Save SCF plot"),
                                                   "scf_energy.png",
                                                   tr("PNG image (*.png);;JPEG image (*.jpg *.jpeg)"));
  if (!filename.isEmpty()) SaveImage(filename);
}

bool Curve::SaveImage(const QString &filename)
{
  if (filename.isEmpty()) return false;
  QPixmap image = this->grab();
  return image.save(filename);
}

void Curve::HighlightPoint(int n)
{
  if ( n < 0 || n >= x.size()) return;
  sel = n;
  update();
}
