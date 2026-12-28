#if not defined(BATCH)
#include <Equation.h>
#include <Theme.h>
#include <QHBoxLayout>
#include <QImage>
#include <QLabel>
#include <QPainter>
#include <QVBoxLayout>
#include <QMap>

namespace {
struct Row { const char *key; int number; const char *name; };
const Row table[]={
#include "EquationTable.inc"
};
const Row* Find(const QString& key){ for (const Row& r:table) if (key==r.key) return &r; return 0; }

class EquationImage : public QWidget
{
  public:
    EquationImage(const QString& key,QWidget* parent):QWidget(parent),mask(QImage(":/eq/"+key+".png"))
    {
      setObjectName("EquationImage");
      const double s=0.5;   // 220 dpi: la ecuación mide la mitad de sus píxeles en pantalla
      natural=QSize(int(mask.width()*s),int(mask.height()*s));   // se encoge si el panel es más angosto
      QSizePolicy sp(QSizePolicy::Preferred,QSizePolicy::Preferred);sp.setHeightForWidth(true);setSizePolicy(sp);
      if (const Row* r=Find(key)) setToolTip(QString::fromUtf8(r->name));
    }
    QSize sizeHint() const override { return natural; }
    QSize minimumSizeHint() const override { return QSize(0,0); }
    bool hasHeightForWidth() const override { return true; }
    int heightForWidth(int w) const override { return w>=natural.width() ? natural.height() : int(natural.height()*double(w)/natural.width()+0.5); }
  protected:
    void paintEvent(QPaintEvent*) override
    {
      const bool light=Theme::Light();
      if (tinted.isNull() || tintedLight!=light)
      {
        tinted=QImage(mask.size(),QImage::Format_ARGB32_Premultiplied);
        tinted.fill(Qt::transparent);
        QPainter p(&tinted);
        p.drawImage(0,0,mask);
        p.setCompositionMode(QPainter::CompositionMode_SourceIn);
        p.fillRect(tinted.rect(),Theme::Color("ink",light));
        tintedLight=light;
      }
      QPainter p(this);
      p.setRenderHint(QPainter::SmoothPixmapTransform,true);
      p.drawImage(QRect(QPoint(0,0),QSize(qMin(width(),natural.width()),heightForWidth(width()))),tinted);
    }
  private:
    QImage mask,tinted;
    QSize natural;
    bool tintedLight=false;
};
}

namespace Equation {
QWidget* Image(const QString& key,QWidget* parent){ return new EquationImage(key,parent); }

QString Caption(const QString& key)
{
  const Row* r=Find(key);
  return r ? QObject::tr("Ecuación (%1) · %2").arg(r->number).arg(QString::fromUtf8(r->name)) : QString();
}

QWidget* Block(const QString& key,QWidget* parent)
{
  QWidget* box=new QWidget(parent);
  QVBoxLayout* lay=new QVBoxLayout(box);lay->setContentsMargins(0,2,0,6);lay->setSpacing(2);
  QLabel* cap=new QLabel(Caption(key),box);cap->setObjectName("EquationCaption");cap->setWordWrap(true);lay->addWidget(cap);
  QHBoxLayout* row=new QHBoxLayout;row->setContentsMargins(12,0,0,0);row->addWidget(Image(key,box));row->addStretch(1);lay->addLayout(row);
  return box;
}

QWidget* Header(const QString& title,const QString& tip,QWidget* parent)
{
  QWidget* box=new QWidget(parent);
  QHBoxLayout* row=new QHBoxLayout(box);row->setContentsMargins(0,0,0,0);row->setSpacing(8);
  QLabel* t=new QLabel(title,box);t->setObjectName("MethodTitle");t->setWordWrap(true);row->addWidget(t);
  row->addWidget(Info(tip,box));row->addStretch(1);
  return box;
}

QWidget* Info(const QString& tip,QWidget* parent)
{
  QLabel* l=new QLabel(QStringLiteral("?"),parent);
  l->setObjectName("InfoIcon");l->setAlignment(Qt::AlignCenter);l->setFixedSize(18,18);
  l->setToolTip(tip);l->setCursor(Qt::WhatsThisCursor);
  return l;
}
}
#endif
