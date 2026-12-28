/*
This file is part of Agave software.
*/
// energia contra una coordenada (curva) o dos (mapa) en OPT o scan
#ifndef AGV_GUICOORDPLOT_H
#define AGV_GUICOORDPLOT_H
#include <QCoreApplication>
#include <QLineEdit>
#include <QPainter>
#include <QVBoxLayout>
#include <algorithm>
#include <cmath>
#include <GeometryConstraints.h>
#include <Theme.h>
#include <TelemetrySnapshots.h>

class CoordCanvas : public QWidget
{
public:
  struct Point { double x,y,e; };
  std::vector<Point> points;
  bool two=false,grid=false;
  QString xName,yName;
  explicit CoordCanvas(QWidget *parent) : QWidget(parent) { setMinimumHeight(220); }
  QSize sizeHint() const override { return QSize(260,240); }
protected:
  void paintEvent(QPaintEvent*) override
  {
    QPainter p(this); p.setRenderHint(QPainter::Antialiasing);
    const QColor ink=palette().color(QPalette::WindowText),line=Theme::Color("accent",false);
    p.setPen(ink);
    if (points.empty()) { p.drawText(rect(),Qt::AlignCenter|Qt::TextWordWrap,tr("Choose the atoms and run OPT or Scan.")); return; }
    double x0=points[0].x,x1=x0,y0=points[0].y,y1=y0,e0=points[0].e,e1=e0;
    for (const Point& q:points)
    { x0=std::min(x0,q.x); x1=std::max(x1,q.x); y0=std::min(y0,q.y); y1=std::max(y1,q.y); e0=std::min(e0,q.e); e1=std::max(e1,q.e); }
    const auto pad=[](double& a,double& b){ if (b-a<1e-6) { a-=0.01; b+=0.01; } };
    const double emin=e0,span=(e1-e0)*627.5095;
    pad(x0,x1);
    const QRectF box(64,44,width()-78,height()-78);
    const double low=two?y0:0.0;
    double high=two?y1:span;
    double a=low; pad(a,high);
    const auto at=[&](double x,double y){ return QPointF(box.left()+box.width()*(x-x0)/(x1-x0),box.bottom()-box.height()*(y-a)/(high-a)); };
    p.drawLine(box.bottomLeft(),box.bottomRight()); p.drawLine(box.bottomLeft(),box.topLeft());
    p.drawText(QRectF(box.left(),box.bottom()+2,box.width(),14),Qt::AlignLeft,QString::number(x0,'f',3));
    p.drawText(QRectF(box.left(),box.bottom()+2,box.width(),14),Qt::AlignRight,QString::number(x1,'f',3));
    p.drawText(QRectF(box.left(),box.bottom()+16,box.width(),14),Qt::AlignHCenter,xName);
    p.drawText(QRectF(0,box.top()-4,60,14),Qt::AlignRight,QString::number(high,'f',two?3:2));
    p.drawText(QRectF(0,box.bottom()-10,60,14),Qt::AlignRight,QString::number(a,'f',two?3:2));
    p.drawText(QRectF(2,0,width()-4,38),Qt::AlignLeft,two?yName+"\n"+tr("E − Emin: 0 (blue) to %1 kcal/mol (red)").arg(span,0,'f',2)
                                                     :tr("E − Emin / kcal mol⁻¹"));
    const auto value=[&](const Point& q){ return at(q.x,two?q.y:(q.e-emin)*627.5095); };
    if (!grid || !two)
    {
      std::vector<Point> path=points;
      if (grid) std::sort(path.begin(),path.end(),[](const Point& l,const Point& r){ return l.x<r.x; });
      p.setPen(QPen(line,1.5));
      for (size_t i=1;i<path.size();++i) p.drawLine(value(path[i-1]),value(path[i]));
    }
    for (size_t i=0;i<points.size();++i)
    {
      const double t=e1>e0?(points[i].e-e0)/(e1-e0):0.0;
      p.setPen(Qt::NoPen); p.setBrush(two?QColor::fromHsvF(0.66*(1.0-t),0.85,0.95):line);
      const double r=two && grid?7.0:4.0;
      if (two && grid) p.drawRect(QRectF(value(points[i])-QPointF(r,r),QSizeF(2*r,2*r)));
      else p.drawEllipse(value(points[i]),r,r);
    }
    p.setBrush(Qt::NoBrush); p.setPen(QPen(ink,1.5)); p.drawEllipse(value(points.back()),7.0,7.0);   // el ultimo paso
  }
public:
  static QString tr(const char *s) { return QCoreApplication::translate("CoordPlot",s); }
};

class CoordPlot : public QWidget
{
public:
  QLineEdit *edit[2];
  CoordCanvas *canvas;
  explicit CoordPlot(QWidget *parent) : QWidget(parent)
  {
    QVBoxLayout *col=new QVBoxLayout(this); col->setContentsMargins(0,0,0,0);
    for (int i=0;i<2;++i)
    {
      edit[i]=new QLineEdit(this); edit[i]->setObjectName(i?"OptCoordY":"OptCoordX");
      edit[i]->setPlaceholderText(i?CoordCanvas::tr("Second coordinate (map), optional"):CoordCanvas::tr("Atoms: 1 2 distance · 1 2 3 angle · 4 dihedral"));
      edit[i]->setToolTip(CoordCanvas::tr("Atom numbers as in the geometry table: two give a distance (Å), three an angle, four a dihedral (degrees)."));
      col->addWidget(edit[i]);
      QObject::connect(edit[i],&QLineEdit::textChanged,this,[this]{ Draw(); });
    }
    canvas=new CoordCanvas(this); canvas->setObjectName("OptCoordPlot"); col->addWidget(canvas,1);
  }
  void Add(const OptSnapshot& s)
  {
    scanning=s.point>0;
    if (!steps.empty() && (s.point<steps.back().point || s.axes!=steps.back().axes)) steps.clear();   // otro barrido
    if (scanning && s.axes!=filled) { filled=s.axes; for (int i=0;i<2;++i) edit[i]->setText(s.axes.value(i)); }   // los ejes del scan
    if (scanning && !steps.empty() && steps.back().point==s.point) steps.back()=s; else steps.push_back(s);
    Draw();
  }
  void Clear() { steps.clear(); Draw(); }
private:
  std::vector<OptSnapshot> steps;
  bool scanning=false;
  QStringList filled;
  static bool Axis(const QString& text,ScanAxis& a,int natoms)
  {
    const QStringList parts=text.simplified().split(' ',Qt::SkipEmptyParts);
    if (parts.size()<2 || parts.size()>4) return false;
    a.kind=ScanAxis::Kind(parts.size()); a.atoms.clear();
    for (const QString& t:parts)
    {
      bool ok=false; const int k=t.toInt(&ok)-1;
      if (!ok || k<0 || k>=natoms || std::count(a.atoms.begin(),a.atoms.end(),k)) return false;
      a.atoms.push_back(k);
    }
    return true;
  }
  static QString Name(const ScanAxis& a)
  {
    QStringList n; for (int k:a.atoms) n<<QString::number(k+1);
    return n.join("–")+(a.kind==ScanAxis::Distance?QString::fromUtf8(" / Å"):QString::fromUtf8(" / °"));
  }
  void Draw()
  {
    canvas->points.clear(); canvas->grid=scanning;
    ScanAxis axis[2];
    const int natoms=steps.empty()?0:int(steps[0].xyz.size()/3);
    const bool one=Axis(edit[0]->text(),axis[0],natoms);
    canvas->two=one && Axis(edit[1]->text(),axis[1],natoms);
    if (one)
    {
      canvas->xName=Name(axis[0]); canvas->yName=canvas->two?Name(axis[1]):QString();
      for (const OptSnapshot& s:steps)
      {
        double v[2]={0.0,0.0}; bool ok=true;
        for (int i=0;i<(canvas->two?2:1);++i)
        {
          ok=ok && axis[i].Value(s.xyz,v[i]);
          v[i]*=axis[i].kind==ScanAxis::Distance?0.529177210903:180.0/3.14159265358979323846;
        }
        if (ok) canvas->points.push_back({v[0],v[1],s.energy});
      }
    }
    canvas->update();
  }
};
#endif
