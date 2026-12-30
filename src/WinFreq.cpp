/*
This file is part of Agave software.

    Agave is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, version 3 of the License.

Cite as follows:
 
R. Flores-Moreno, Agave 2, Guadalajara Jal. (2026)
*/
#if not defined(BATCH)

#include <cmath>
#include <algorithm>

#include <WinFreq.h>
#include <GuiInput.h>
#include <Agave.h>
#include <Atom.h>
#include <Engine.h>
#include <Hessian.h>
#include <Vibrations.h>
#include <WinQM.h>
#include <WinPlot.h>
#include <WinGeo.h>
#include <Viewer.h>
#include <Thermo.h>
#include <Species.h>
#include <Global.h>
#include <OPT.h>
#include <QM.h>
#include <SCF.h>
#include <Structure.h>
#include <System.h>
#include <Theme.h>
#include <Equation.h>
#include <GuiReflow.h>

using namespace std;

SpectrumView::SpectrumView(QWidget* parent) : QWidget(parent)
{
  setObjectName("FreqSpectrum");
  setMinimumHeight(180);setMaximumHeight(340);
  setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Expanding);
}

void SpectrumView::SetModes(const vector<double>& w,const vector<double>& a) { freq=w; inten=a; update(); }

void SpectrumView::paintEvent(QPaintEvent*)
{
  QPainter p(this);
  Paint(p,rect(),Theme::Light(),false);
}

QImage SpectrumView::Render(int width,int height,bool light) const
{
  QImage img(width,height,QImage::Format_ARGB32);
  QPainter p(&img);
  Paint(p,QRect(0,0,width,height),light,true);
  return img;
}

void SpectrumView::Paint(QPainter& p,const QRect& r,bool light,bool paper) const
{
  p.setRenderHint(QPainter::Antialiasing);
  const bool tone=paper || light;   // the PNG is white paper: light-theme inks, as the viewer image
  const QColor ink=Theme::Color("ink",tone),grey=Theme::Color("muted",tone),line=Theme::Color("accent",tone);
  p.fillRect(r,paper ? QColor("white") : Theme::Color("card",light));
  const QRect a=r.adjusted(54,12,-14,-34);
  p.setPen(QPen(grey,1));p.drawRect(a);
  p.setPen(ink);
  if (freq.empty()) { p.drawText(a,Qt::AlignCenter,QObject::tr("Sin frecuencias")); return; }
  double top=0.0,imax=0.0;
  for (size_t k=0;k<freq.size();k++) top=max(top,freq[k]);
  const double wmax=max(500.0,ceil((top+200.0)/500.0)*500.0);
  const int n=max(2,a.width());
  vector<double> w,y;
  Vibrations v; v.frequency=freq; v.intensity=inten; v.Spectrum(fwhm,0.0,wmax,n,w,y);
  for (double t:y) imax=max(imax,t);
  if (imax<=0.0) imax=1.0;
  double smax=0.0; for (double t:inten) smax=max(smax,t);
  auto X=[&](double x){ return a.left()+a.width()*x/wmax; };
  auto Y=[&](double t){ return a.bottom()-a.height()*t/(1.08*imax); };
  p.setPen(QPen(grey,1));
  for (double x=0;x<=wmax+1e-9;x+=500) { p.drawLine(QPointF(X(x),a.bottom()),QPointF(X(x),a.bottom()+4)); p.setPen(ink); p.drawText(QRectF(X(x)-24,a.bottom()+5,48,16),Qt::AlignCenter,QString::number(int(x))); p.setPen(QPen(grey,1)); }
  p.setPen(ink);
  p.drawText(QRect(a.left(),a.bottom()+18,a.width(),16),Qt::AlignCenter,QObject::tr("número de onda (cm⁻¹)"));
  p.save(); p.translate(r.left()+12,a.center().y()); p.rotate(-90);
  p.drawText(QRect(-a.height()/2,-10,a.height(),16),Qt::AlignCenter,QObject::tr("intensidad IR (km/mol por cm⁻¹)")); p.restore();
  p.drawText(QRect(r.left()+14,a.top()-2,38,14),Qt::AlignRight,QString::number(1.08*imax,'g',3));
  QPainterPath path; path.moveTo(X(w[0]),Y(y[0]));
  for (int i=1;i<n;i++) path.lineTo(X(w[i]),Y(y[i]));
  p.setPen(QPen(line,1.8));p.drawPath(path);
  p.setPen(QPen(grey,1));
  for (size_t k=0;k<freq.size() && k<inten.size();k++)   // sticks: height = area of the band (km/mol), scaled to the curve
    if (freq[k]>0.0 && smax>0.0) p.drawLine(QPointF(X(freq[k]),a.bottom()),QPointF(X(freq[k]),Y(imax*inten[k]/smax*0.35)));
}

// lo que el hilo necesita y lo que devuelve
struct FreqRun
{
  explicit FreqRun(QM* qm):engine(qm),hs(&engine) {}
  QMEngine engine;
  Hessian hs;
  Vibrations vib;
  vector<int> fixed,z;
  int retry=0,attempt=0;
  bool good=false;
  string failure;
};

WinFreq::WinFreq( Agave *ix , QM *iqm ) : QWidget( 0 )
{
  agv=ix;qm=iqm;
  setWindowTitle("Frequencies");
  QVBoxLayout *lay=new QVBoxLayout(this);
  lay->addWidget(Equation::Header(tr("Frecuencias · análisis armónico e IR"),
    tr("Hessiano nuclear por diferencias centrales del gradiente analítico; las traslaciones y rotaciones se proyectan. La intensidad IR sale de la derivada numérica del dipolo en los mismos desplazamientos (A = 974.88·|∂μ/∂Q|² km/mol, Q ponderada por masa)."),this));
  Reflow *row=new Reflow;
  stepBox=new QDoubleSpinBox(this);stepBox->setObjectName("FreqStep");stepBox->setDecimals(4);stepBox->setRange(0.0001,0.5);stepBox->setSingleStep(0.001);stepBox->setValue(0.005);stepBox->setPrefix(tr("paso: "));stepBox->setSuffix(" Å");
  forceBox=new QDoubleSpinBox(this);forceBox->setObjectName("FreqMaxForce");forceBox->setDecimals(5);forceBox->setRange(0.00001,1.0);forceBox->setSingleStep(0.0001);forceBox->setValue(0.0003);forceBox->setPrefix(tr("F máx: "));forceBox->setSuffix(" Eh/bohr");forceBox->setToolTip(tr("Fuerza máxima (Eh/bohr) sobre los átomos libres: mayor, el punto no es estacionario y se rechaza"));
  retryBox=new QSpinBox(this);retryBox->setObjectName("FreqRetry");retryBox->setRange(0,20);retryBox->setPrefix(tr("re-OPT: "));retryBox->setToolTip(tr("Optimizaciones permitidas antes de parar si el punto no es estacionario"));
  fixBox=new QLineEdit(this);fixBox->setObjectName("FreqFix");fixBox->setPlaceholderText(tr("fijos"));fixBox->setToolTip(tr("Átomos fijos, base 1, separados por coma"));fixBox->setMinimumWidth(70);
  fwhmBox=new QDoubleSpinBox(this);fwhmBox->setObjectName("FreqFWHM");fwhmBox->setDecimals(1);fwhmBox->setRange(1.0,200.0);fwhmBox->setValue(20.0);fwhmBox->setPrefix(tr("ancho: "));fwhmBox->setSuffix(" cm⁻¹");
  tempBox=new QDoubleSpinBox(this);tempBox->setObjectName("FreqTemperature");tempBox->setRange(5.0,5000.0);tempBox->setDecimals(2);tempBox->setValue(298.15);tempBox->setPrefix("T: ");tempBox->setSuffix(" K");
  presBox=new QDoubleSpinBox(this);presBox->setObjectName("FreqPressure");presBox->setRange(0.0001,10000.0);presBox->setDecimals(4);presBox->setValue(1.0);presBox->setPrefix("P: ");presBox->setSuffix(" bar");
  sigmaBox=new QSpinBox(this);sigmaBox->setObjectName("FreqSigma");sigmaBox->setRange(0,60);sigmaBox->setPrefix(tr("σ: "));sigmaBox->setSpecialValueText(tr("σ: auto"));sigmaBox->setToolTip(tr("Número de simetría; 0 lo calcula por conteo de rotaciones propias"));
  omegaBox=new QDoubleSpinBox(this);omegaBox->setObjectName("FreqOmega0");omegaBox->setRange(1.0,1000.0);omegaBox->setDecimals(0);omegaBox->setValue(100.0);omegaBox->setPrefix("ω0: ");omegaBox->setSuffix(" cm⁻¹");omegaBox->setToolTip(tr("Corte del quasi-RRHO (Grimme): por debajo la entropía tiende a la de un rotor libre"));
  QPushButton *go=new QPushButton(tr("Calcular frecuencias"),this);go->setObjectName("FreqCompute");
  QPushButton *png=new QPushButton(tr("Guardar PNG"),this);png->setObjectName("FreqSavePng");
  row->addWidget(stepBox);row->addWidget(forceBox);row->addWidget(retryBox);row->addWidget(fixBox);
  QPushButton *halt=new QPushButton(tr("Detener"),this);halt->setObjectName("FreqStop");halt->setEnabled(false);
  goButton=go;stopButton=halt;pngButton=png;
  row->addWidget(tempBox);row->addWidget(presBox);row->addWidget(sigmaBox);row->addWidget(omegaBox);row->addWidget(go);row->addWidget(halt);
  lay->addLayout(row);
  status=new QLabel(tr("Requiere una referencia convergida; con átomos fijos solo se mueve el resto."),this);
  status->setObjectName("FreqStatus");status->setWordWrap(true);lay->addWidget(status);
  table=new QTableWidget(0,3,this);table->setObjectName("FreqTable");
  table->setHorizontalHeaderLabels({tr("Modo"),tr("ω (cm⁻¹)"),tr("IR (km/mol)")});
  table->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);table->verticalHeader()->hide();
  table->setEditTriggers(QAbstractItemView::NoEditTriggers);table->setMaximumHeight(170);
  lay->addWidget(table);
  thermo=new QTableWidget(2,3,this);thermo->setObjectName("FreqThermo");
  thermo->setHorizontalHeaderLabels({"S\nJ/K/mol",tr("H térmica\nkJ/mol"),tr("G térmica\nkJ/mol")});
  thermo->setToolTip(tr("Solo la parte térmica: sin la energía electrónica ni el ZPE. H total = E + ZPE + H térmica."));thermo->setVerticalHeaderLabels({"RRHO","qRRHO"});
  thermo->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);thermo->setEditTriggers(QAbstractItemView::NoEditTriggers);thermo->setMaximumHeight(110);
  lay->addWidget(thermo);
  view=new SpectrumView(this);lay->addWidget(view,1);
  QHBoxLayout *r2=new QHBoxLayout;r2->addWidget(fwhmBox);r2->addStretch(1);r2->addWidget(png);lay->addLayout(r2);
  connect(go,&QPushButton::clicked,this,&WinFreq::Compute);
  connect(halt,&QPushButton::clicked,this,&WinFreq::Stop);
  connect(qApp,&QCoreApplication::aboutToQuit,this,[this]{ cancel=true; Join(); });
  connect(png,&QPushButton::clicked,this,&WinFreq::SaveImage);
  connect(fwhmBox,QOverload<double>::of(&QDoubleSpinBox::valueChanged),view,&SpectrumView::SetFWHM);
}

WinFreq::~WinFreq()
{
  cancel=true;
  Join();
}

void WinFreq::Join()
{
  if(worker.joinable()) worker.join();
}

void WinFreq::Lock(bool on)
{
  for(QWidget* w:{(QWidget*)stepBox,(QWidget*)forceBox,(QWidget*)retryBox,(QWidget*)fixBox,(QWidget*)tempBox,(QWidget*)presBox,
                  (QWidget*)sigmaBox,(QWidget*)omegaBox,(QWidget*)goButton,(QWidget*)pngButton}) w->setEnabled(!on);
  stopButton->setEnabled(on);
  if(agv->wingeo) agv->wingeo->setEnabled(!on);
  if(agv->winplot) agv->winplot->setEnabled(!on);   // el hilo escribe las matrices
  if(agv->winqm) agv->winqm->SetTaskMode(this,on);
}

void WinFreq::Stop()
{
  if(!running) return;
  cancel=true;
  status->setText(tr("Deteniendo al terminar el gradiente en curso…"));
}

void WinFreq::Compute()
{
  if(running || (agv->winqm && agv->winqm->TaskRunning())) return;
  if(!qm->setup || !qm->scf->Converged()){
    QMessageBox::warning(this,tr("Frecuencias"),tr("Se requiere una referencia convergida."));return;
  }
  vector<int> fixed;bool ok=true;
  for(const QString& t:fixBox->text().split(',',Qt::SkipEmptyParts)){
    bool good=false;const int n=t.trimmed().toInt(&good);
    if(!good||n<1||n>qm->sys->mol->Natom()) ok=false; else fixed.push_back(n-1);
  }
  if(!ok){status->setText(tr("Átomos fijos: números de 1 a N separados por coma."));return;}
  QStringList fix; for(int a:fixed) fix<<QString::number(a+1);   // lo que se calcula es lo que guarda el .inp
  const std::pair<const char*,QString> used[]={{"FREQUENCY","ON"},{"FREQ_STEP",QString::number(stepBox->value())},{"FREQ_FIX",fix.join(",")},
    {"FREQ_MAX_FORCE",QString::number(forceBox->value())},{"FREQ_RETRY",QString::number(retryBox->value())},{"THERMO",fixed.empty()?"ON":"OFF"},
    {"THERMO_T",QString::number(tempBox->value())},{"THERMO_P",QString::number(presBox->value())},{"THERMO_SIGMA",QString::number(sigmaBox->value())},
    {"THERMO_OMEGA0",QString::number(omegaBox->value())}};
  for(const auto& kv:used) GuiInput::Remember(kv.first,kv.second.toStdString());
  job.reset(new FreqRun(qm));
  FreqRun* r=job.get();
  r->hs.step=stepBox->value();r->hs.fixed=fixed;r->hs.dipole_derivatives=true;r->hs.max_force=forceBox->value();
  r->fixed=fixed;r->retry=retryBox->value();
  r->hs.progress=[this](int done,int total){
    QMetaObject::invokeMethod(this,[=]{ if(running && !cancel) status->setText(tr("Calculando: gradiente %1 de %2.").arg(done).arg(total)); },Qt::QueuedConnection);
    return !cancel.load();
  };
  table->setRowCount(0);view->SetModes(vector<double>(),vector<double>());thermo->clearContents();
  cancel=false;running=true;
  status->setText(tr("Calculando…"));
  Lock(true);
  Join();
  worker=std::thread([this,r]{
    try {
      bool done=false;
      for(r->attempt=0;;r->attempt++){
        done=r->hs.Compute();
        if(done||!r->hs.not_stationary||r->attempt>=r->retry||cancel) break;
        const int n=r->attempt+1;
        QMetaObject::invokeMethod(this,[=]{ if(running && !cancel) status->setText(tr("Punto no estacionario: re-optimizando (%1).").arg(n)); },Qt::QueuedConnection);
        qm->opt->Setup();
        while(!cancel && !qm->opt->Converged() && !qm->opt->Stopped() && qm->opt->Cycle()<qm->opt->MaxCycles()) qm->opt->Step();
        if(cancel||!qm->scf->Converged()) break;
      }
      for(int a=0;a<qm->sys->mol->Natom();a++) r->z.push_back(qm->sys->mol->atom[a]->atomic_number);
      r->good=done && r->vib.Compute(r->z,r->hs.x0,r->hs.h,r->fixed,&r->hs.dmu);
      if(!r->good) r->failure=done?r->vib.failure:r->hs.failure;
    }
    catch(const exception& e) { r->good=false;r->failure=e.what(); }
    QMetaObject::invokeMethod(this,[this]{ Finish(); },Qt::QueuedConnection);
  });
}

void WinFreq::Finish()
{
  Join();
  running=false;
  Lock(false);
  if(agv->wingeo) agv->wingeo->Update();   // una re-OPT mueve los atomos
  if(agv->winplot) { agv->winplot->RebuildLayers(false); agv->winplot->RefreshFields(); }
  agv->viewer->Redraw();
  Hessian& hs=job->hs;
  Vibrations& vib=job->vib;
  const vector<int>& z=job->z;
  const vector<int>& fixed=job->fixed;
  const bool good=job->good;
  QString note;
  if(!good && hs.not_stationary)
    note=tr("Punto no estacionario: fuerza máxima %1 > %2 Eh/bohr (intento %3 de %4).").arg(hs.gmax,0,'e',2).arg(hs.max_force,0,'e',1).arg(job->attempt).arg(job->retry);
  if(cancel && !good) note=tr("■ Detenido: no hay frecuencias.");
  if(!good){status->setText(note.isEmpty()?tr("Falló: %1").arg(QString::fromStdString(job->failure)):note);return;}
  table->setRowCount(int(vib.frequency.size()));
  for(size_t k=0;k<vib.frequency.size();k++){
    table->setItem(int(k),0,new QTableWidgetItem(QString::number(k+1)));
    table->setItem(int(k),1,new QTableWidgetItem(QString::number(vib.frequency[k],'f',1)));
    table->setItem(int(k),2,new QTableWidgetItem(vib.intensity.size()==vib.frequency.size()?QString::number(vib.intensity[k],'f',1):QString("—")));
  }
  view->SetModes(vib.frequency,vib.intensity);view->SetFWHM(fwhmBox->value());
  QString tnote;
  if(!fixed.empty()) tnote=tr(" Termodinámica: no con átomos fijos.");
  else{
    Thermo th;string why;int mult=1;const int ie=qm->sys->FindSpeciesIndex(ELECTRON);
    if(ie>=0) mult=int(lround(qm->sys->species[ie]->npart[ALPHA]-qm->sys->species[ie]->npart[BETA]))+1;
    if(th.Setup(z,hs.x0,vib.frequency,mult,sigmaBox->value(),why)){
      ThermoPoint p;th.Evaluate(tempBox->value(),presBox->value(),omegaBox->value(),p);
      const double v[2][3]={{p.s,p.h,p.g},{p.sq,p.hq,p.gq}};
      for(int i=0;i<2;i++) for(int j=0;j<3;j++) thermo->setItem(i,j,new QTableWidgetItem(QString::number(v[i][j],'f',2)));
      tnote=tr(" σ = %1, ZPE = %2 kJ/mol, Cp = %3 J/K/mol.").arg(th.sigma).arg(p.zpe,0,'f',2).arg(p.cp,0,'f',2);
    } else tnote=tr(" Termodinámica: %1.").arg(QString::fromStdString(why));
  }
  status->setText(tr("%1 modos, %2 imaginarias, ZPE = %3 Eh, %4 evaluaciones.").arg(vib.frequency.size()).arg(vib.nimaginary).arg(vib.zpe,0,'f',6).arg(hs.evaluations)+tnote);
}

void WinFreq::SaveImage()
{
  const QString fn=QFileDialog::getSaveFileName(this,tr("Guardar espectro"),"ir_spectrum.png",tr("PNG image (*.png)"));
  if(fn.isEmpty()) return;
  const QString name=fn.endsWith(".png",Qt::CaseInsensitive)?fn:fn+".png";
  if(!view->Render(1200,700,false).save(name)) status->setText(tr("No se pudo guardar la imagen."));
  else status->setText(tr("Espectro guardado en %1.").arg(name));
}

#endif
