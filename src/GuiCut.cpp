#if not defined(BATCH)
#include <algorithm>
#include <cmath>

#include <QtWidgets>

#include <GuiCut.h>
#include <Theme.h>

double CutData::At(double i,double j) const
{
  const int a=std::max(0,std::min(int(i),nu-2)),b=std::max(0,std::min(int(j),nv-2));
  const double s=i-a,t=j-b;
  const double *p=&value[size_t(b)*nu+a];
  return (1-t)*((1-s)*p[0]+s*p[1])+t*((1-s)*p[nu]+s*p[nu+1]);
}

CutCanvas::CutCanvas(QWidget *parent) : QWidget(parent)
{
  setObjectName("CutCanvas"); setMouseTracking(true); setMinimumSize(150,150);
  setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Expanding);
}

// el plano a escala, con sitio para la barra a la derecha
QRectF CutCanvas::Area() const
{
  if (data.nu<2 || data.nv<2) return QRectF();
  const double w=(data.nu-1)*data.du,h=(data.nv-1)*data.dv;
  const double room=width()-84.0,high=height()-22.0;
  const double s=std::max(0.0,std::min(room/w,high/h));
  return QRectF((room-w*s)/2,4+(high-h*s)/2,w*s,h*s);
}

void CutCanvas::paintEvent(QPaintEvent*)
{
  const QRectF r=Area();
  if (r.width()<2 || r.height()<2 || !data.colour) return;
  QPainter p(this);
  const double ratio=devicePixelRatioF();
  QImage image(std::max(1,int(r.width()*ratio)),std::max(1,int(r.height()*ratio)),QImage::Format_RGB32);
  double rgb[3];
  for (int y=0;y<image.height();y++)
  {
    QRgb *line=reinterpret_cast<QRgb*>(image.scanLine(y));
    const double j=(1.0-(y+0.5)/image.height())*(data.nv-1);
    for (int x=0;x<image.width();x++)
    {
      data.colour(data.At((x+0.5)/image.width()*(data.nu-1),j),rgb);
      line[x]=QColor::fromRgbF(rgb[0],rgb[1],rgb[2]).rgb();
    }
  }
  p.drawImage(r,image);
  // tintas fijas sobre el color del dato
  const QColor dark=Theme::Color("ink",true),light=Theme::Color("card",true);
  QColor line=dark; line.setAlpha(140);
  p.setRenderHint(QPainter::Antialiasing);
  const double sx=r.width()/(data.nu-1),sy=r.height()/(data.nv-1);
  if (contours && data.step>0 && data.hi>data.lo)
  {
    QVector<QLineF> lines;
    const double step=std::max(data.step,(data.hi-data.lo)/200.0);
    for (double level=data.lo+step;level<data.hi-0.5*step;level+=step)
      for (int j=0;j+1<data.nv;j++) for (int i=0;i+1<data.nu;i++)
      {
        const int ci[4]={i,i+1,i+1,i},cj[4]={j,j,j+1,j+1};
        QPointF cut[4]; int n=0;
        for (int k=0;k<4;k++)
        {
          const double a=data.value[size_t(cj[k])*data.nu+ci[k]],b=data.value[size_t(cj[(k+1)%4])*data.nu+ci[(k+1)%4]];
          if ((a<level)==(b<level)) continue;
          const double t=(level-a)/(b-a);
          cut[n++]=QPointF(r.left()+sx*(ci[k]+t*(ci[(k+1)%4]-ci[k])),r.bottom()-sy*(cj[k]+t*(cj[(k+1)%4]-cj[k])));
        }
        for (int k=0;k+1<n;k+=2) lines << QLineF(cut[k],cut[k+1]);
      }
    p.setPen(QPen(line,0.9)); p.drawLines(lines);
  }
  for (const CutAtom &a:data.atoms)
  {
    const QPointF c(r.left()+(a.u-data.u0)/data.du*sx,r.bottom()-(a.v-data.v0)/data.dv*sy);
    if (!r.contains(c)) continue;
    p.setOpacity(a.off<0.5 ? 1.0 : 0.45);   // fuera del plano: atenuado
    p.setBrush(Qt::NoBrush);
    p.setPen(QPen(dark,2.6)); p.drawEllipse(c,7,7);
    p.setPen(QPen(light,1.2)); p.drawEllipse(c,7,7);
    QPainterPath text; QFont f=font(); f.setBold(true); f.setPixelSize(10);
    text.addText(c+QPointF(-QFontMetrics(f).horizontalAdvance(a.name)/2.0,3.5),f,a.name);
    p.strokePath(text,QPen(light,2.5)); p.fillPath(text,dark);
  }
  p.setOpacity(1.0);
  // barra de color y ejes
  const QRectF bar(width()-78.0,r.top(),11,r.height());
  for (int y=0;y<int(bar.height());y++)
  {
    data.colour(data.hi-(data.hi-data.lo)*y/std::max(1.0,bar.height()-1),rgb);
    p.fillRect(QRectF(bar.left(),bar.top()+y,bar.width(),1.5),QColor::fromRgbF(rgb[0],rgb[1],rgb[2]));
  }
  p.setPen(palette().color(QPalette::WindowText));
  QFont f=font(); f.setPixelSize(10); p.setFont(f);
  const double value[3]={data.hi,0.5*(data.hi+data.lo),data.lo};
  for (int k=0;k<3;k++) p.drawText(QPointF(bar.right()+4,bar.top()+9+k*(bar.height()-11)/2),QString::number(value[k],'g',3));
  p.drawText(QRectF(width()-84.0,r.bottom()+3,84,14),Qt::AlignRight,data.unit);
  p.drawText(QRectF(r.left(),r.bottom()+3,r.width(),14),Qt::AlignLeft,QString("%1 %2").arg(data.uname).arg(data.u0,0,'f',1));
  p.drawText(QRectF(r.left(),r.bottom()+3,r.width(),14),Qt::AlignRight,QString("%1 bohr").arg(data.u0+(data.nu-1)*data.du,0,'f',1));
}

void CutCanvas::mouseMoveEvent(QMouseEvent *e)
{
  const QRectF r=Area();
  if (!cursor || !r.contains(e->localPos())) { if (cursor) cursor->setText(QString()); return; }
  const double i=(e->localPos().x()-r.left())/r.width()*(data.nu-1),j=(r.bottom()-e->localPos().y())/r.height()*(data.nv-1);
  cursor->setText(QString::fromUtf8("%1 %2 · %3 %4 bohr · %5 %6").arg(data.uname).arg(data.u0+i*data.du,0,'f',2)
                  .arg(data.vname).arg(data.v0+j*data.dv,0,'f',2).arg(data.At(i,j),0,'g',5).arg(data.unit));
}

void CutCanvas::leaveEvent(QEvent*) { if (cursor) cursor->setText(QString()); }

CutPanel::CutPanel(QWidget *parent) : QWidget(parent)
{
  setObjectName("CutPanel"); setMinimumWidth(220);
  QVBoxLayout *column=new QVBoxLayout(this); column->setContentsMargins(4,2,4,2); column->setSpacing(3);
  QHBoxLayout *head=new QHBoxLayout;
  title=new QLabel(this); title->setObjectName("CutTitle"); title->setWordWrap(true);
  close=new QToolButton(this); close->setObjectName("CutClose"); close->setText(QString::fromUtf8("×"));
  close->setToolTip(tr("Close the cut; choosing or adding a plane layer opens it again."));
  head->addWidget(title,1); head->addWidget(close,0,Qt::AlignTop); column->addLayout(head);
  canvas=new CutCanvas(this); column->addWidget(canvas,1);
  QHBoxLayout *row=new QHBoxLayout;
  static const char * const names[3]={"XY","XZ","YZ"};
  for (int k=0;k<3;k++)
  {
    plane[k]=new QPushButton(names[k],this); plane[k]->setObjectName(QString("CutPlane%1").arg(k));
    plane[k]->setCheckable(true); plane[k]->setProperty("compact",true); plane[k]->setMinimumWidth(34); row->addWidget(plane[k]);
  }
  slider=new QSlider(Qt::Horizontal,this); slider->setObjectName("CutSlider"); slider->setMinimumWidth(30); row->addWidget(slider,1);
  position=new QLabel(this); position->setObjectName("CutPosition"); row->addWidget(position);
  column->addLayout(row);
  QHBoxLayout *options=new QHBoxLayout;
  contours=new QCheckBox(tr("Contour lines"),this); contours->setObjectName("CutContours"); contours->setChecked(true);
  connect(contours,&QCheckBox::toggled,this,[this](bool on){ canvas->contours=on; canvas->update(); });
  percentiles=new QPushButton(QString::fromUtf8("2–98 %"),this); percentiles->setObjectName("CutRange");
  percentiles->setToolTip(tr("Colour range from the 2nd and 98th percentiles of the values of this cut."));
  options->addWidget(contours); options->addWidget(percentiles); options->addStretch(1); column->addLayout(options);
  cursor=new QLabel(this); cursor->setObjectName("CutCursor"); cursor->setWordWrap(true);
  cursor->setMinimumHeight(2*cursor->fontMetrics().height()); column->addWidget(cursor);
  canvas->cursor=cursor;
}

void CutPanel::Show(const CutData &d,int axis,int layer,int layers,double pos)
{
  canvas->data=d; canvas->update();
  title->setText(d.title); cursor->setText(QString());
  for (int k=0;k<3;k++) plane[k]->setChecked(k==axis);
  { const QSignalBlocker quiet(slider); slider->setRange(0,std::max(0,layers-1)); slider->setValue(layer); }
  position->setText(QString("%1 bohr").arg(pos,0,'f',2));
}

#endif
