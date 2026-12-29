/*
This file is part of Agave software.
*/
// lectura de td-dft en Telemetry: referencia, davidson, certificacion y espectro
#ifndef AGV_GUITDRESULTS_H
#define AGV_GUITDRESULTS_H
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QFile>
#include <QFileDialog>
#include <QHBoxLayout>
#include <QPushButton>

#include <Equation.h>
#include <GuiRtResults.h>
#include <GuiSection.h>

class TdResults : public QWidget
{
public:
  struct State { double ev=0,f=0,d[3]={0,0,0}; QString status,jumps; };
  explicit TdResults(QWidget *parent) : QWidget(parent)
  {
    setObjectName("TdResults");
    QVBoxLayout *col=new QVBoxLayout(this);
    status=label("TdRunStatus",col);

    QVBoxLayout *s=section(tr("REFERENCE USED"),true,col);
    reference=table("TdReference",{tr("Item"),tr("Value")},s);

    s=section(tr("CONVERGENCE (Davidson)"),true,col);
    chart=new RtChart(this); chart->setObjectName("TdDavidson"); chart->xName=tr("iteration · log₁₀ of the worst residual"); s->addWidget(chart);
    progress=label("TdProgress",s);

    s=section(tr("CERTIFICATION"),true,col);
    checks=table("TdCertification",{tr("Criterion"),tr("Measures"),tr("Threshold"),tr("Value"),tr("State")},s);

    s=section(tr("ABSORPTION SPECTRUM"),true,col);
    spectrum=new RtChart(this); spectrum->setObjectName("TdSpectrum"); spectrum->setMinimumHeight(190); s->addWidget(spectrum);
    note=label("TdSpectrumNote",s);
    QHBoxLayout *row=new QHBoxLayout; s->addLayout(row);
    gamma=new QDoubleSpinBox(this); gamma->setObjectName("TdGamma"); gamma->setRange(0.01,5.0); gamma->setSingleStep(0.05); gamma->setValue(0.20);
    gamma->setPrefix(tr("half width γ: ")); gamma->setSuffix(" eV"); gamma->setToolTip(tr("Only for the drawing: it does not change energies or intensities."));
    axis=new QComboBox(this); axis->setObjectName("TdAxis"); axis->addItems({tr("axis: eV"),tr("axis: nm")});
    QPushButton *png=new QPushButton(tr("Save PNG"),this); png->setObjectName("TdPng");
    row->addWidget(gamma); row->addWidget(axis); row->addWidget(png); row->addStretch(1);
    connect(gamma,QOverload<double>::of(&QDoubleSpinBox::valueChanged),this,[this]{ Draw(); });
    connect(axis,QOverload<int>::of(&QComboBox::currentIndexChanged),this,[this]{ Draw(); });
    connect(png,&QPushButton::clicked,this,[this]{
      const QString f=QFileDialog::getSaveFileName(this,tr("Save PNG"),"tddft_spectrum.png",tr("PNG image (*.png)"));
      if (!f.isEmpty() && !spectrum->grab().save(f)) note->setText(tr("Could not write %1").arg(f)); });

    s=section(tr("STATES"),true,col);
    states=table("TdStates",{"n","E (eV)","λ (nm)","f",tr("Jumps (weight)"),tr("Note")},s);
    states->setSelectionMode(QAbstractItemView::SingleSelection); states->setSelectionBehavior(QAbstractItemView::SelectRows);
    connect(states,&QTableWidget::itemSelectionChanged,this,[this]{ Draw(); });

    s=section(tr("EQUATIONS"),false,col);
    for (const char *k:{"tddft_gap","tddft_casida","tddft_kernel","tddft_tda","tddft_davidson","tddft_f","tddft_spectrum","tddft_alpha"})
      s->addWidget(Equation::Block(k,this));
    col->addStretch(1);
    Clear();
  }

  void Clear()
  {
    status->setText(tr("– No run"));
    for (QTableWidget *t:{reference,checks,states}) { t->setRowCount(0); Fit(t); }
    list.clear(); it.clear(); res.clear(); triplet=false; progress->clear(); note->clear(); Draw();
  }
  void Start(const QList<QPair<QString,QString> >& used,double tolerance,bool isTriplet)
  {
    Clear(); tau=tolerance; triplet=isTriplet;
    status->setText(tr("… Calculating"));
    for (const auto& u:used) Row(reference,{u.first,u.second});
    Fit(reference);
  }
  void Iteration(int i,int subspace,int converged,int roots,double worst)
  {
    it.push_back(i); res.push_back(std::log10(std::max(worst,1e-16)));
    progress->setText(tr("Iteration %1 · %2 of %3 roots · subspace %4 · dashed limit τ = %5")
                      .arg(i).arg(converged).arg(roots).arg(subspace).arg(tau,0,'g',3));
    Draw();
  }
  // method: lineas del _tddft_method.txt; csv: _tddft_states.csv
  void Finish(const QStringList& method,const QStringList& csv,double ionizationEv,const QString& verdict)
  {
    ionization=ionizationEv; list.clear();
    for (int i=1;i<csv.size();i++)
    {
      const QStringList c=csv[i].split(',');
      if (c.size()<11) continue;
      State x; x.ev=c[2].toDouble(); x.f=c[4].toDouble(); for (int k=0;k<3;k++) x.d[k]=c[5+k].toDouble();
      x.status=c[9]; x.jumps=QString(c[10]).replace('>',QChar(0x2192)).replace(" ; "," · ");
      list.push_back(x);
    }
    checks->setRowCount(0);
    Row(checks,{tr("SCF reference"),tr("certified SCF"),tr("yes"),tr("yes"),Mark("OK")});
    for (const QString& line:method)
    {
      if (!line.startsWith("CHECK ")) continue;
      const int colon=line.indexOf(':'),last=line.lastIndexOf(' ');
      const QString name=line.mid(6,colon-6),state=line.mid(last+1);
      QString value=line.mid(colon+2,last-colon-2),threshold;
      const int paren=value.indexOf(" (tolerance ");
      if (paren>0) { threshold=value.mid(paren+12).chopped(1); value=value.left(paren); }
      const auto brief=[](const QString& v){ bool ok=false; const double x=v.section(' ',0,0).toDouble(&ok); return ok?QString::number(x,'g',3):v; };
      if (name=="residual") Row(checks,{tr("Residual"),tr("worst root"),threshold,brief(value),Mark(state)});
      else if (name=="orthonormality") Row(checks,{tr("Orthonormality"),"‖ZᵀZ − 1‖",threshold,brief(value),Mark(state)});
      else if (name=="stability") Row(checks,{tr("Stability"),triplet||value.contains("w^2")?tr("lowest ω² (Eh²)"):tr("lowest ω (Eh)"),"> 0",brief(value.section(' ',-1)),Mark(state)});
      else if (name=="below ionization") Row(checks,{tr("Below ionization"),"ωₙ < −ε(HOMO)",tr("warning"),tr("%1 of %2").arg(value.section(' ',0,0),value.section(' ',2,2)),Mark(state)});
      else if (state=="NOT_EVALUATED") Row(checks,{tr("α(0) vs ADPT"),tr("sum over states"),"—",tr("missing roots"),Mark(state)});
      else Row(checks,{tr("α(0) vs ADPT"),tr("sum over states"),threshold,brief(value),Mark(state)});
    }
    Fit(checks);
    states->setRowCount(0);
    for (size_t i=0;i<list.size();i++)
    {
      const State &x=list[i];
      const QString why=x.status=="NOT_CONVERGED"?tr("✕ not converged"):x.status=="UNSTABLE"?tr("✕ unstable"):
                        x.ev>ionization?tr("! above ionization"):x.f<0.001?tr("dark"):QString();
      Row(states,{QString::number(i+1),QString::number(x.ev,'f',4),x.ev>0?QString::number(1239.841984/x.ev,'f',1):"—",
                  QString::number(x.f,'f',4),x.jumps,why});
      states->item(int(i),3)->setToolTip(tr("Transition dipole (a.u.): %1, %2, %3").arg(x.d[0],0,'g',4).arg(x.d[1],0,'g',4).arg(x.d[2],0,'g',4));
    }
    Fit(states);
    status->setText(verdict);
    Draw();
  }
  void Say(const QString& s) { status->setText(s); }

private:
  static QString tr(const char *s) { return QCoreApplication::translate("TdResults",s); }
  QLabel *label(const char *name,QVBoxLayout *col) { QLabel *l=new QLabel(this); l->setObjectName(name); l->setWordWrap(true); col->addWidget(l); return l; }
  QVBoxLayout *section(const QString& title,bool open,QVBoxLayout *col) { GuiSection *g=new GuiSection(title,open,this); col->addWidget(g); return g->col; }
  QTableWidget *table(const char *name,const QStringList& head,QVBoxLayout *col)
  {
    QTableWidget *t=new QTableWidget(0,head.size(),this); t->setObjectName(name); t->setHorizontalHeaderLabels(head);
    t->verticalHeader()->hide(); t->setEditTriggers(QAbstractItemView::NoEditTriggers); t->setSelectionMode(QAbstractItemView::NoSelection);
    t->setProperty("fitted",true);   // textos enteros, con barra si no caben (no TableFit)
    t->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents); t->horizontalHeader()->setStretchLastSection(true);
    col->addWidget(t); return t;
  }
  static void Row(QTableWidget *t,const QStringList& cells)
  {
    const int r=t->rowCount(); t->insertRow(r);
    for (int c=0;c<cells.size();c++) { QTableWidgetItem *i=new QTableWidgetItem(cells[c]); i->setToolTip(cells[c]); t->setItem(r,c,i); }
  }
  // la tabla muestra todas sus filas, hasta ocho; despues se desplaza
  static void Fit(QTableWidget *t)
  {
    t->setMinimumHeight(t->horizontalHeader()->sizeHint().height()+std::min(8,t->rowCount())*t->verticalHeader()->defaultSectionSize()+24);
  }
  static QString Mark(const QString& s)
  { return s=="OK"?tr("✓ met"):s=="FAIL"?tr("✕ not met"):s=="WARNING"?tr("! warning"):QString("—"); }
  double X(double ev) const { return axis->currentIndex()?1239.841984/ev:ev; }
  void Draw()
  {
    const bool light=Theme::Light();
    chart->series.clear(); spectrum->series.clear();
    if (!it.empty())
    {
      std::vector<double> x=it,y=res;
      if (x.size()==1) { x={0.97,1.03}; y={res[0],res[0]}; }   // una sola iteracion: que se vea
      chart->series.push_back({tr("res."),Theme::Color("accent",light),x,y});
      chart->series.push_back({"τ",Theme::Color("amber",light),{1.0,std::max(2.0,it.back())},{std::log10(tau),std::log10(tau)}});
    }
    chart->update();
    spectrum->xName=axis->currentIndex()?tr("wavelength / nm · S in 1/eV"):tr("energy / eV · S in 1/eV");
    double lo=1e30,hi=0,fmax=0;
    for (const State& s:list) if (s.status=="OK") { lo=std::min(lo,s.ev); hi=std::max(hi,s.ev); fmax=std::max(fmax,s.f); }
    if (!triplet && hi>0)
    {
      const double g=gamma->value();
      lo=std::max(0.5,lo-2.0); hi+=2.0;
      std::vector<double> x,y; double top=0;
      for (double e=lo;e<=hi;e+=g/20.0)
      {
        double v=0;
        for (const State& s:list) if (s.status=="OK") v+=s.f*g/M_PI/((e-s.ev)*(e-s.ev)+g*g);
        x.push_back(X(e)); y.push_back(v); top=std::max(top,v);
      }
      spectrum->series.push_back({"S",Theme::Color("accent",light),x,y});
      const int chosen=states->selectionModel()->hasSelection()?states->currentRow():-1;
      for (size_t i=0;i<list.size();i++)
      {
        const State &s=list[i];
        if (s.status!="OK") continue;
        const double h=fmax>0?0.8*top*s.f/fmax:0.0;
        if (int(i)==chosen) spectrum->series.push_back({"",Theme::Color("red",light),{X(s.ev),X(s.ev)},{0.0,std::max(h,top)}});
        else spectrum->series.push_back({"",Theme::Color("amber",light),{X(s.ev),X(s.ev)},{0.0,h}});
      }
    }
    note->setText(triplet?tr("Triplet states do not absorb without spin–orbit coupling (f = 0): there is a table but no spectrum."):
                  tr("Curve: Lorentzian broadening. Bars: f on a relative scale. The width is for drawing only."));
    spectrum->update();
  }

  QLabel *status,*progress,*note;
  QTableWidget *reference,*checks,*states;
  RtChart *chart,*spectrum;
  QDoubleSpinBox *gamma;
  QComboBox *axis;
  std::vector<State> list;
  std::vector<double> it,res;
  double tau=1e-5,ionization=0;
  bool triplet=false;
};
#endif
