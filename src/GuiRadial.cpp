/*
This file is part of Agave software.
*/
#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

#include <QtWidgets>

#include <GuiRadial.h>
#include <GuiReflow.h>
#include <Theme.h>
#include <Units.h>

using namespace std;

namespace {

struct Series { vector<double> y; const char* tone; double width; Qt::PenStyle style; QString name; };
struct Mark { double x; QString label; };

// A plot with axes: curves over a common x, vertical marks, linear or log y, and a readout under the cursor.
class Plot : public QWidget
{
  public:
    explicit Plot(QWidget* parent) : QWidget(parent) { setMouseTracking(true); setMinimumSize(260,180); }
    QSize sizeHint() const override { return QSize(330,230); }
    vector<double> x;
    vector<Series> series;   // series[0] is the total: the readout and the y range follow it; tones are Theme tokens, resolved at paint so a theme switch repaints them
    vector<Mark> marks;
    QString xtitle,ytitle,xunit,yunit,message;
    double xmax=1.0;
    bool log=false;
    QString Readout(double at) const   // value of the total at the mesh point nearest to at
    {
      if (x.empty() || series.empty()) return QString();
      size_t k=0;
      for (size_t i=1;i<x.size();i++) if (fabs(x[i]-at)<fabs(x[k]-at)) k=i;
      QString s=QString("r = %1 %2 · %3 = %4 %5").arg(x[k],0,'g',5).arg(xunit,ytitle).arg(series[0].y[k],0,'g',5).arg(yunit);
      for (const Mark& m:marks) if (fabs(m.x-at)<=0.01*xmax) s+=QString(" · %1 = %2 %3").arg(m.label).arg(m.x,0,'g',5).arg(xunit);
      return s;
    }
  protected:
    void leaveEvent(QEvent*) override { cursor=-1; update(); }
    void mouseMoveEvent(QMouseEvent* e) override { cursor=e->pos().x(); update(); }
    void paintEvent(QPaintEvent*) override
    {
      const bool light=Theme::Light();
      const QColor ink=Theme::Color("ink",light);
      QColor faint=ink; faint.setAlpha(45);
      QColor soft=ink; soft.setAlpha(150);
      QPainter p(this);
      p.setRenderHint(QPainter::Antialiasing,true);
      p.fillRect(rect(),Theme::Color("card",light));   // its own ground: the page behind is grey in the classic layout and navy or peach in the docked one
      QFont f=font(); f.setPointSizeF(8); p.setFont(f);
      const QRectF a=QRectF(rect()).adjusted(58,48,-12,-34);   // plot area
      p.setPen(soft);
      p.drawText(QRectF(a.left(),a.bottom()+18,a.width(),14),Qt::AlignCenter,QString("%1 / %2").arg(xtitle,xunit));
      p.drawText(QRectF(2,2,a.left()+a.width(),14),Qt::AlignLeft,QString("%1 / %2").arg(ytitle,yunit));
      if (x.size()<2 || series.empty())
      {
        p.drawText(a,Qt::AlignCenter,message);
        return;
      }
      double hi=0.0;
      for (size_t i=0;i<x.size();i++) if (x[i]<=xmax) hi=max(hi,series[0].y[i]);
      if (!(hi>0.0)) hi=1.0;
      const double lo=log?hi*1e-8:0.0;   // eight decades below the maximum
      const auto X=[&](double v){ return a.left()+a.width()*v/xmax; };
      const auto Y=[&](double v){
        const double t=log?(log10(max(v,lo))-log10(lo))/(log10(hi)-log10(lo)):v/hi;
        return a.bottom()-a.height()*min(1.0,max(0.0,t)); };
      // axes and five ticks each
      for (int i=0;i<=4;i++)
      {
        const double xv=xmax*i/4.0,t=i/4.0;
        const double yv=log?pow(10.0,log10(lo)+t*(log10(hi)-log10(lo))):hi*t;
        p.setPen(faint);
        p.drawLine(QPointF(X(xv),a.top()),QPointF(X(xv),a.bottom()));
        p.drawLine(QPointF(a.left(),Y(yv)),QPointF(a.right(),Y(yv)));
        p.setPen(soft);
        p.drawText(QRectF(X(xv)-30,a.bottom()+3,60,13),Qt::AlignCenter,QString::number(xv,'g',3));
        p.drawText(QRectF(0,Y(yv)-7,a.left()-5,14),Qt::AlignRight|Qt::AlignVCenter,QString::number(yv,'g',3));
      }
      p.setPen(soft);
      p.drawLine(a.bottomLeft(),a.bottomRight()); p.drawLine(a.bottomLeft(),a.topLeft());
      // marks
      for (size_t m=0;m<marks.size();m++)
      {
        if (marks[m].x<0.0 || marks[m].x>xmax) continue;
        p.setPen(QPen(soft,1.0,Qt::DashLine));
        p.drawLine(QPointF(X(marks[m].x),a.top()+12*(m%3)-24),QPointF(X(marks[m].x),a.bottom()));
        p.drawText(QRectF(X(marks[m].x)-40,a.top()-37+12*(m%3),80,12),Qt::AlignCenter,marks[m].label);   // three rows: neighbours do not overlap
      }
      // curves, the total last so it stays on top
      p.setClipRect(a.adjusted(-1,-1,1,1));
      for (size_t s=series.size();s-->0;)
      {
        QPainterPath path; bool open=false;
        for (size_t i=0;i<x.size() && x[i]<=xmax;i++)
        {
          const QPointF q(X(x[i]),Y(series[s].y[i]));
          if (open) path.lineTo(q); else { path.moveTo(q); open=true; }
        }
        p.setPen(QPen(Theme::Color(series[s].tone,light),series[s].width,series[s].style,Qt::RoundCap,Qt::RoundJoin));
        p.drawPath(path);
      }
      p.setClipping(false);
      // legend, only when there is more than the total
      for (size_t s=0;series.size()>1 && s<series.size();s++)
      {
        const double y=a.top()+10+13*s;
        p.setPen(QPen(Theme::Color(series[s].tone,light),series[s].width,series[s].style));
        p.drawLine(QPointF(a.right()-70,y),QPointF(a.right()-50,y));
        p.setPen(soft);
        p.drawText(QRectF(a.right()-46,y-7,46,14),Qt::AlignLeft|Qt::AlignVCenter,series[s].name);
      }
      if (cursor>=a.left() && cursor<=a.right())
      {
        const double at=xmax*(cursor-a.left())/a.width();
        p.setPen(faint);
        p.drawLine(QPointF(cursor,a.top()),QPointF(cursor,a.bottom()));
        p.setPen(ink);
        p.drawText(QRectF(a.left(),a.bottom()+18,a.width(),14),Qt::AlignRight,Readout(at));
      }
    }
  private:
    int cursor=-1;
};

struct Species
{
  vector<double> r,rho,alpha,beta;   // atomic units; alpha and beta empty for a species without spin blocks
  map<string,double> value;          // r_mean, r_99.9_percent, r_rho_max, r_radial_max, radial_norm_residual
  bool passed=false;                 // the one-center norm check of batch
};

struct Tab : QWidget
{
  using QWidget::QWidget;
  vector<pair<string,Species> > species;   // in table order
  QComboBox *pick=0,*unit=0;
  QCheckBox *log=0;
  QLabel *check=0;
  QPushButton *badge=0;
  Plot *density=0,*distribution=0;
  void Draw()
  {
    const int k=pick->currentIndex();
    density->x.clear(); density->series.clear(); density->marks.clear();
    distribution->x.clear(); distribution->series.clear(); distribution->marks.clear();
    const bool angstrom=unit->currentIndex()==1;
    const double a=angstrom?BohrToAngstrom(1.0):1.0;   // r scales by a, rho by a^-3, 4 pi r^2 rho by a^-1
    const QString u=angstrom?QString::fromUtf8("Å"):QString("bohr");
    for (Plot* p:{density,distribution}) { p->xtitle="r"; p->xunit=u; p->message=QObject::tr("Run Angular or open an .agvchk"); }
    density->ytitle=QString::fromUtf8("ρ̄(r)"); density->yunit=u+QString::fromUtf8("⁻³"); density->log=log->isChecked();
    distribution->ytitle=QString::fromUtf8("4πr²ρ̄(r)"); distribution->yunit=u+QString::fromUtf8("⁻¹");
    check->clear(); badge->setVisible(false);
    if (k>=0 && k<int(species.size()))
    {
      const Species& s=species[k].second;
      const char* total=species[k].first.compare(0,6,"PROTON")==0?"proton":"accent";
      const auto curves=[&](Plot* p,bool dist){
        const auto conv=[&](const vector<double>& v){
          vector<double> y(v.size());
          for (size_t i=0;i<v.size();i++) y[i]=dist?4*M_PI*s.r[i]*s.r[i]*v[i]/a:v[i]/(a*a*a);
          return y; };
        for (double r:s.r) p->x.push_back(r*a);
        p->series.push_back({conv(s.rho),total,2.2,Qt::SolidLine,QObject::tr("total")});
        if (!s.alpha.empty())
        {
          p->series.push_back({conv(s.alpha),"alpha",1.1,Qt::SolidLine,QString::fromUtf8("α")});
          p->series.push_back({conv(s.beta),"beta",1.1,Qt::DashLine,QString::fromUtf8("β")});
        }
      };
      curves(density,false); curves(distribution,true);
      const auto get=[&](const char* key){ const auto it=s.value.find(key); return it==s.value.end()?-1.0:it->second*a; };
      const double r99=get("r_99.9_percent");
      const double xmax=r99>0.0?1.25*r99:(s.r.empty()?1.0:s.r.back()*a);
      for (Plot* p:{density,distribution})
      {
        p->xmax=xmax;
        if (get("r_mean")>=0.0) p->marks.push_back({get("r_mean"),QString::fromUtf8("⟨r⟩")});
        if (r99>0.0) p->marks.push_back({r99,"r 99.9 %"});
      }
      if (get("r_rho_max")>=0.0) density->marks.push_back({get("r_rho_max"),"max"});
      if (get("r_radial_max")>=0.0) distribution->marks.push_back({get("r_radial_max"),"max"});
      const auto res=s.value.find("radial_norm_residual");
      if (res!=s.value.end())
      {
        check->setText(QString::fromUtf8("∫4πr²ρ̄ dr − N = %1%2").arg(res->second,0,'g',3)
          .arg(s.passed?QString():QObject::tr(" · the one-center grid does not integrate to N")));
        badge->setText(s.passed?QObject::tr("GRID CHECK PASSED"):QObject::tr("GRID NOT CONVERGED"));
        badge->setProperty("state",s.passed?0:2);
        badge->style()->unpolish(badge); badge->style()->polish(badge);
        badge->setVisible(true);
      }
    }
    density->update(); distribution->update();
  }
};

string At(const map<string,string>& row,const char* key) { const auto it=row.find(key); return it==row.end()?string():it->second; }   // a table without the column: empty

// Plain comma CSV with a header (no quoted fields): rows as cells, by column name.
vector<map<string,string> > Rows(const string& text)
{
  vector<map<string,string> > rows;
  const QStringList lines=QString::fromStdString(text).split('\n');
  const QStringList head=lines[0].split(',');
  for (int l=1;l<lines.size();l++)
  {
    const QStringList cell=lines[l].split(',');
    if (cell.size()<head.size()) continue;
    map<string,string> row;
    for (int i=0;i<head.size();i++) row[head[i].toStdString()]=cell[i].toStdString();
    rows.push_back(row);
  }
  return rows;
}
}

namespace GuiRadial {

QWidget* Create(QWidget* parent)
{
  Tab* t=new Tab(parent);
  t->setObjectName("RadialTab");
  QVBoxLayout* col=new QVBoxLayout(t);
  Reflow* bar=new Reflow;
  t->pick=new QComboBox(t); t->pick->setObjectName("RadialSpecies"); t->pick->setSizeAdjustPolicy(QComboBox::AdjustToContents);
  t->log=new QCheckBox(QString::fromUtf8("log ρ̄"),t); t->log->setObjectName("RadialLog"); t->log->setChecked(true);
  t->unit=new QComboBox(t); t->unit->setObjectName("RadialUnit"); t->unit->addItems({"bohr",QString::fromUtf8("Å")});
  t->unit->setToolTip(QObject::tr("Unit of what is drawn. The table batch writes stays in atomic units."));
  t->check=new QLabel(t); t->check->setObjectName("RadialCheck");
  t->badge=new QPushButton(t); t->badge->setObjectName("StateBadge"); t->badge->setFlat(true); t->badge->setVisible(false);
  bar->addWidget(t->pick); bar->addWidget(t->log); bar->addWidget(t->unit); bar->addWidget(t->check); bar->addWidget(t->badge);
  t->check->setWordWrap(true);
  col->addLayout(bar);
  Reflow* plots=new Reflow;   // una debajo de otra si no caben
  t->density=new Plot(t); t->distribution=new Plot(t);
  plots->addWidget(t->density,1); plots->addWidget(t->distribution,1);
  plots->Fill();
  col->addLayout(plots,1);
  QObject::connect(t->pick,QOverload<int>::of(&QComboBox::currentIndexChanged),t,[t](int){ t->Draw(); });
  QObject::connect(t->unit,QOverload<int>::of(&QComboBox::currentIndexChanged),t,[t](int){ t->Draw(); });
  QObject::connect(t->log,&QCheckBox::toggled,t,[t](bool){ t->Draw(); });
  t->Draw();
  return t;
}

void Show(QWidget* tab,const string& radial,const string& analysis)
{
  Tab* t=static_cast<Tab*>(tab);
  t->species.clear();
  for (const map<string,string>& row:Rows(radial))
  {
    const string name=At(row,"species");
    if (name.empty()) continue;
    if (t->species.empty() || t->species.back().first!=name) t->species.push_back(make_pair(name,Species()));
    Species& s=t->species.back().second;
    const auto num=[&](const char* k){ return QString::fromStdString(At(row,k)).toDouble(); };
    s.r.push_back(num("r_bohr")); s.rho.push_back(num("rho_bohr-3"));
    if (!At(row,"rho_alpha_bohr-3").empty()) { s.alpha.push_back(num("rho_alpha_bohr-3")); s.beta.push_back(num("rho_beta_bohr-3")); }
  }
  for (const map<string,string>& row:Rows(analysis))   // term is <species>.<observable>
    for (auto& sp:t->species)
    {
      const string term=At(row,"term");
      if (term.compare(0,sp.first.size()+1,sp.first+".")!=0) continue;
      const string key=term.substr(sp.first.size()+1);
      sp.second.value[key]=QString::fromStdString(At(row,"value")).toDouble();
      if (key=="radial_norm_residual") sp.second.passed=At(row,"status")=="GRID_CHECK_PASSED";
    }
  for (auto& sp:t->species) if (sp.second.alpha.size()!=sp.second.r.size()) { sp.second.alpha.clear(); sp.second.beta.clear(); }
  const QString was=t->pick->currentData().toString();
  { const QSignalBlocker quiet(t->pick);
    t->pick->clear();
    for (const auto& sp:t->species)
    {
      const QString key=QString::fromStdString(sp.first);
      t->pick->addItem(key.startsWith("ELECTRON")?QObject::tr("Electrones"):key.startsWith("PROTON")?QObject::tr("Protones")
        :key.startsWith("POSITRON")?QObject::tr("Positrones"):key.startsWith("HYDROGEN")?QObject::tr("H cuántico %1").arg(key.section('_',-1)):key,key);
    }
    int k=t->pick->findData(was);
    if (k<0) for (int i=0;i<t->pick->count() && k<0;i++) if (t->pick->itemData(i).toString().startsWith("ELECTRON")) k=i;   // electrons by default
    t->pick->setCurrentIndex(t->species.empty()?-1:max(0,k)); }
  t->Draw();
}

string Describe(QWidget* tab)
{
  Tab* t=static_cast<Tab*>(tab);
  QStringList names;
  for (const auto& sp:t->species) names << QString::fromStdString(sp.first);
  const auto plot=[](const Plot* p){
    QStringList marks;
    for (const Mark& m:p->marks) marks << QString("%1:%2").arg(m.label).arg(m.x,0,'g',6);
    return QString("points %1 curves %2 xmax %3 log %4 unit %5 %6 marks %7 peak %8").arg(p->x.size()).arg(p->series.size()).arg(p->xmax,0,'g',6)
      .arg(p->log).arg(p->xunit,p->yunit,marks.join(";"))
      .arg(p->series.empty()?0.0:*max_element(p->series[0].y.begin(),p->series[0].y.end()),0,'g',6); };
  return QString("species %1 | shown %2 | density %3 | distribution %4 | check %5 | badge %6 | readout %7")
    .arg(names.join(","),t->pick->currentData().toString(),plot(t->density),plot(t->distribution),t->check->text(),
         t->badge->isHidden()?QString("-"):t->badge->text(),t->distribution->Readout(0.5*t->distribution->xmax)).toStdString();
}
}
