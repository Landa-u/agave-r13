/*
This file is part of Agave software.
*/
// lectura de rt-adft en Telemetry: certificacion, curvas, espectro y pasos
#ifndef AGV_GUIRTRESULTS_H
#define AGV_GUIRTRESULTS_H
#include <QCheckBox>
#include <QCoreApplication>
#include <QHeaderView>
#include <QLabel>
#include <QListWidget>
#include <QPainter>
#include <QTableWidget>
#include <QVBoxLayout>
#include <algorithm>
#include <cmath>
#include <Theme.h>

class RtChart : public QWidget
{
public:
  struct Series { QString name; QColor color; std::vector<double> x,y; };
  std::vector<Series> series;
  QString xName;
  explicit RtChart(QWidget *parent) : QWidget(parent) { setMinimumHeight(150); }
  QSize sizeHint() const override { return QSize(260,170); }
protected:
  void paintEvent(QPaintEvent*) override
  {
    QPainter p(this); p.setRenderHint(QPainter::Antialiasing);
    const QColor ink=palette().color(QPalette::WindowText);
    p.fillRect(rect(),Theme::Color("card",Theme::Light()));
    double x0=0,x1=0,y0=0,y1=0; bool any=false;
    for (const Series& s:series) for (size_t i=0;i<s.x.size();++i)
    {
      if (!any) { x0=x1=s.x[i]; y0=y1=s.y[i]; any=true; }
      x0=std::min(x0,s.x[i]); x1=std::max(x1,s.x[i]); y0=std::min(y0,s.y[i]); y1=std::max(y1,s.y[i]);
    }
    p.setPen(ink);
    if (!any) { p.drawText(rect(),Qt::AlignCenter,QStringLiteral("—")); return; }
    if (x1-x0<1e-12) x1=x0+1.0;
    if (y1-y0<1e-14) { y0-=1e-14; y1+=1e-14; }
    const QRectF box(78,18,width()-90,height()-56);
    const auto at=[&](double x,double y){ return QPointF(box.left()+box.width()*(x-x0)/(x1-x0),box.bottom()-box.height()*(y-y0)/(y1-y0)); };
    p.drawLine(box.bottomLeft(),box.bottomRight()); p.drawLine(box.bottomLeft(),box.topLeft());
    p.drawText(QRectF(0,box.top()-7,74,14),Qt::AlignRight,QString::number(y1,'g',3));
    p.drawText(QRectF(0,box.bottom()-7,74,14),Qt::AlignRight,QString::number(y0,'g',3));
    p.drawText(QRectF(box.left(),box.bottom()+2,box.width(),14),Qt::AlignLeft,QString::number(x0,'g',4));
    p.drawText(QRectF(box.left(),box.bottom()+2,box.width(),14),Qt::AlignRight,QString::number(x1,'g',4));
    p.drawText(QRectF(box.left(),box.bottom()+16,box.width(),14),Qt::AlignHCenter,xName);
    double lx=box.left()+6;
    for (const Series& s:series)
    {
      p.setPen(QPen(s.color,1.5));
      for (size_t i=1;i<s.x.size();++i) p.drawLine(at(s.x[i-1],s.y[i-1]),at(s.x[i],s.y[i]));
      if (series.size()>1) { p.drawText(QPointF(lx,12),s.name); lx+=34; }
    }
  }
};

class RtResults : public QWidget
{
public:
  struct Step { double t,dmu[3],field[3],energy,particles,fockRms,innerDE,herm,idem,imag; int inner; };
  explicit RtResults(QWidget *parent) : QWidget(parent)
  {
    setObjectName("RtResults");
    QVBoxLayout *col=new QVBoxLayout(this);
    status=label("RtRunStatus",col); status->setText(tr("Not prepared"));
    title(tr("CERTIFICATION · read only"),col);
    table=new QTableWidget(8,4,this); table->setObjectName("RtCertification");
    table->setHorizontalHeaderLabels({tr("Criterion"),tr("Worst value"),tr("Threshold"),tr("State")});
    table->verticalHeader()->hide(); table->setEditTriggers(QAbstractItemView::NoEditTriggers); table->setSelectionMode(QAbstractItemView::NoSelection);
    table->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch); table->horizontalHeader()->setSectionResizeMode(0,QHeaderView::ResizeToContents); table->setMinimumHeight(270);
    col->addWidget(table);
    title(tr("INDUCED DIPOLE Δμ(t) / a.u."),col);
    QHBoxLayout *axes=new QHBoxLayout; col->addLayout(axes);
    for (int k=0;k<3;k++)
    {
      show[k]=new QCheckBox(QString("xyz"[k]),this); show[k]->setObjectName(QString("RtShow%1").arg("XYZ"[k])); show[k]->setChecked(true);
      axes->addWidget(show[k]); QObject::connect(show[k],&QCheckBox::toggled,this,[this]{ Draw(); });
    }
    axes->addStretch(1);
    dipole=chart("RTPlot",col,"t / as");
    title(tr("ENERGY E(t) − E(0) / Eh"),col); energy=chart("RtEnergy",col,"t / as");
    title(tr("APPLIED FIELD E(t) / a.u."),col); applied=chart("RtFieldChart",col,"t / as");
    title(tr("ABSORPTION SPECTRUM S(ω) / Eh⁻¹"),col);
    spectrum=chart("RtSpectrum",col,tr("energy / eV"));
    peaks=label("RtPeaks",col);
    linear=label("RtLinearNote",col); linear->hide();
    title(tr("STEPS"),col);
    list=new QListWidget(this); list->setObjectName("RTSteps"); list->setMinimumHeight(160); col->addWidget(list);
    Reset(0,0,1,0,QString());
  }
  // kick: amplitudes E0 (cero si no hay impulso)
  void Reset(double e0,double n0,double dtAs,const double *kickField,const QString& info)
  {
    steps.clear(); start=e0; electrons=n0; dt=dtAs; context=info;
    for (int k=0;k<3;k++) kick[k]=kickField?kickField[k]:0.0;
    list->clear();
    status->setText(info.isEmpty()?tr("Not prepared"):tr("Prepared · %1").arg(info));
    Fill(); Draw();
  }
  // el kick cambia de signo la densidad ajustada en n puntos
  void SetSignChanges(long long n)
  {
    linear->setVisible(n>0);
    if (n>0) linear->setText(tr("⚠ The kick changes the sign of the fitted density at %1 or more grid points: the response may not be linear. Repeat with κ/2 and compare the peaks.").arg(n));
  }
  void SetField(bool gaussianField) { gaussian=gaussianField; }
  void SetTolerances(double f,double e,int it) { tolF=f; tolE=e; maxIt=it; }
  void SetDamping(double g) { if (g!=gamma) { gamma=g; Draw(); } }
  void Add(const Step& s,int total)
  {
    steps.push_back(s);
    const double prev=steps.size()>1?steps[steps.size()-2].energy:start;
    list->insertItem(0,QString("%1: t(as)=%2 N=%3 inner=%4 rms=%5 dE=%6 OK").arg(steps.size()).arg(s.t,10,'f',3).arg(s.particles,14,'f',8)
                     .arg(s.inner).arg(s.fockRms,0,'e',1).arg(s.energy-prev,0,'e',1));
    const bool done=int(steps.size())>=total;
    status->setText((done?tr("✓ Finished · %1 of %2 steps · %3"):tr("… Propagating %1/%2 · %3")).arg(steps.size()).arg(total).arg(context));
    Fill(); Draw();
  }
  void Fail(int iterations,double rms)
  {
    status->setText(tr("✕ Step %1 did not converge (RMS %2, %3 iterations): step %4 is kept")
                    .arg(steps.size()+1).arg(rms,0,'e',1).arg(iterations).arg(steps.size()));
  }

private:
  static QString tr(const char *s) { return QCoreApplication::translate("RtResults",s); }
  QLabel *label(const char *name,QVBoxLayout *col) { QLabel *l=new QLabel(this); l->setObjectName(name); l->setWordWrap(true); col->addWidget(l); return l; }
  void title(const QString& s,QVBoxLayout *col) { QLabel *l=new QLabel(s,this); l->setObjectName("SectionHeader"); col->addWidget(l); }
  RtChart* chart(const char *name,QVBoxLayout *col,const QString& x) { RtChart *c=new RtChart(this); c->setObjectName(name); c->xName=x; col->addWidget(c); return c; }
  void Row(int r,const QString& name,const QString& value,const QString& threshold,int state)   // -1: no aplica
  {
    const QString mark=steps.empty()||state<0?QStringLiteral("—"):state?tr("✓ met"):tr("✕ not met");
    const QString cell[4]={name,steps.empty()||state<0?QStringLiteral("—"):value,threshold,mark};
    for (int c=0;c<4;c++) table->setItem(r,c,new QTableWidgetItem(cell[c]));
  }
  void Fill()
  {
    double fock=0,de=0,n=0,idem=0,herm=0,imag=0,drift=0; int it=0; bool quiet=false;
    for (size_t i=0;i<steps.size();++i)
    {
      const Step& s=steps[i];
      fock=std::max(fock,s.fockRms); de=std::max(de,s.innerDE); it=std::max(it,s.inner);
      n=std::max(n,std::fabs(s.particles-electrons)); idem=std::max(idem,s.idem); herm=std::max(herm,s.herm); imag=std::max(imag,s.imag);
      const bool kicked=i==0 && (kick[0]!=0||kick[1]!=0||kick[2]!=0);
      if (!gaussian && !kicked) { drift=std::max(drift,std::fabs(s.energy-(i?steps[i-1].energy:start))); quiet=true; }
    }
    const auto e=[](double v){ return QString::number(v,'e',1); };
    Row(0,tr("Inner loop: Fmid"),e(fock),e(tolF),fock<tolF);
    Row(1,tr("Inner loop: energy"),e(de),e(tolE),de<tolE);
    Row(2,tr("Iterations per step"),QString::number(it),QString::number(maxIt),it<maxIt);
    Row(3,tr("Electrons |N − N₀|"),e(n),e(1e-10),n<1e-10);
    Row(4,tr("Idempotency"),e(idem),e(1e-10),idem<1e-10);
    Row(5,tr("Hermiticity"),e(herm),e(1e-10),herm<1e-10);
    Row(6,tr("Imaginary trace"),e(imag),e(1e-10),imag<1e-10);
    Row(7,tr("Energy drift without field"),e(drift)+" Eh",e(1e-8),quiet?drift<1e-8:-1);
  }
  void Draw()
  {
    const QColor color[3]={Theme::Color("accent",Theme::Light()),Theme::Color("green",Theme::Light()),Theme::Color("amber",Theme::Light())};
    dipole->series.clear(); energy->series.clear(); applied->series.clear(); spectrum->series.clear();
    std::vector<double> t(1,0.0),e(1,0.0);
    for (const Step& s:steps) { t.push_back(s.t); e.push_back(s.energy-start); }
    for (int k=0;k<3;k++)
    {
      std::vector<double> mu(1,0.0),f(1,kick[k]);
      for (const Step& s:steps) { mu.push_back(s.dmu[k]); f.push_back(s.field[k]); }
      const QString name(QString("xyz"[k]));
      if (show[k]->isChecked()) dipole->series.push_back({name,color[k],t,mu});
      applied->series.push_back({name,color[k],t,f});
    }
    if (!steps.empty()) energy->series.push_back({"E",color[1],t,e});
    if (steps.empty()) { dipole->series.clear(); applied->series.clear(); }
    Spectrum(color);
    for (RtChart *c:{dipole,energy,applied,spectrum}) c->update();
  }
  // S_aa(w) = 2w/(pi kappa) int dmu_a(t) sin(wt) e^-gt dt; t desde medio impulso
  void Spectrum(const QColor *color)
  {
    int axis=-1,n=0;
    for (int k=0;k<3;k++) if (kick[k]!=0.0) { axis=k; n++; }
    if (n!=1) { peaks->setText(tr("The spectrum needs an impulse (KICK) along a single axis; average x, y and z for an unoriented molecule.")); return; }
    if (steps.size()<8) { peaks->setText(tr("Needs at least 8 steps.")); return; }
    const double as=1.0/24.188843265857,hartree=27.211386245988,h=dt*as,kappa=kick[axis]*h;
    const double top=std::min(50.0,M_PI/h*hartree);
    std::vector<double> w,s;
    for (double ev=0.1;ev<=top;ev+=0.1)
    {
      const double om=ev/hartree; double sum=0.0;
      for (size_t i=0;i<steps.size();++i)
      {
        const double tt=steps[i].t*as-0.5*h,weight=i+1==steps.size()?0.5:1.0;
        sum+=weight*steps[i].dmu[axis]*std::sin(om*tt)*std::exp(-gamma*tt);
      }
      w.push_back(ev); s.push_back(2.0*om/(M_PI*kappa)*sum*h);
    }
    spectrum->series.push_back({"S",color[0],w,s});
    const double highest=s.empty()?0.0:*std::max_element(s.begin(),s.end());
    std::vector<std::pair<double,double> > found;
    for (size_t i=1;i+1<s.size();++i) if (s[i]>s[i-1] && s[i]>=s[i+1] && s[i]>0.05*highest) found.push_back({s[i],w[i]});
    std::sort(found.rbegin(),found.rend()); if (found.size()>5) found.resize(5);
    QStringList lines;
    for (const auto& q:found) lines<<tr("%1 eV (%2 Eh), intensity %3").arg(q.second,0,'f',1).arg(q.second/hartree,0,'f',3).arg(q.first,0,'g',3);
    peaks->setText(tr("Peaks, axis %1, resolution ≈ %2 eV:").arg("xyz"[axis]).arg(2.0*M_PI/(steps.back().t*as)*hartree,0,'f',1)+"\n"+lines.join("\n"));
  }
  std::vector<Step> steps;
  double start=0,electrons=0,dt=1,kick[3]={0,0,0},gamma=0.036,tolF=1e-8,tolE=1e-7;
  int maxIt=50;
  bool gaussian=false;
  QString context;
  QLabel *status,*peaks,*linear;
  QTableWidget *table;
  QCheckBox *show[3];
  RtChart *dipole,*energy,*applied,*spectrum;
  QListWidget *list;
};
#endif
