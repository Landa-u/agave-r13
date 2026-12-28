// corte 2d opaco de un campo, en panel propio
#if not defined(BATCH)
#ifndef AGV_GUICUT_H
#define AGV_GUICUT_H

#include <functional>
#include <vector>

#include <QString>
#include <QWidget>

class QCheckBox;
class QLabel;
class QPushButton;
class QSlider;
class QToolButton;

struct CutAtom { QString name; double u,v,off; };   // off: distancia al plano, bohr

struct CutData
{
  std::vector<double> value;   // nu*nv, u corre primero
  int nu=0,nv=0;
  double u0=0,v0=0,du=0,dv=0;   // bohr
  double lo=0,hi=1,step=0.1;
  QString title,unit,uname,vname;
  std::function<void(double,double*)> colour;
  std::vector<CutAtom> atoms;
  double At(double,double) const;   // bilineal, en indices de malla
};

class CutCanvas : public QWidget
{
  public:
    explicit CutCanvas(QWidget*);
    CutData data;
    bool contours=true;
    QLabel *cursor=0;
  protected:
    void paintEvent(QPaintEvent*) override;
    void mouseMoveEvent(QMouseEvent*) override;
    void leaveEvent(QEvent*) override;
    QRectF Area(void) const;
};

class CutPanel : public QWidget
{
  public:
    explicit CutPanel(QWidget*);
    void Show(const CutData&,int axis,int layer,int layers,double position);

    CutCanvas *canvas;
    QLabel *title,*position,*cursor;
    QPushButton *plane[3],*percentiles;
    QSlider *slider;
    QCheckBox *contours;
    QToolButton *close;
};

#endif
#endif
