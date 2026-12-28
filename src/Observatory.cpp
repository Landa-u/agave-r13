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
#include <GuiInput.h>
#include <GuiCriteria.h>
#include <GuiMD.h>
#include <GuiReflow.h>
#include <Theme.h>
#include <Criteria.h>
#include <QSettings>
#include <algorithm>
#include <cmath>
#include <limits>
#include <cstdlib>
#include <cstring>
#include <map>

#include <QtWidgets>
#include <QMessageBox>

#include <Global.h>
#include <Units.h>
#include <Element.h>
#include <Atom.h>
#include <Structure.h>
#include <System.h>
#include <Species.h>
#include <QM.h>
#include <SCF.h>
#include <Agave.h>
#include <Viewer.h>
#include <WinGeo.h>
#include <WinPlot.h>
#include <WinQM.h>
#include <WinSCF.h>
#include <WinSpecies.h>
#include <WinOPT.h>
#include <WinAngular.h>
#include <WinRT.h>
#include <WinProp.h>
#include <Observatory.h>

// Functional palette (keep in sync with observatory.qss).
namespace Tone
{
  const QColor electron=Theme::Color("accent",false);   // dark-theme values; a theme switch repaints through the stylesheet
  const QColor proton=Theme::Color("proton",false);
  const QColor certified=Theme::Color("green",false);
  const QColor provisional=Theme::Color("amber",false);
}

// ===========================================================================
// Shell installation
// ===========================================================================
namespace
{
QString FirstFamily(const QStringList& wanted,const QString& fallback)
{
  const QStringList installed=QFontDatabase().families();
  for (const QString& family:wanted)
    if (installed.contains(family,Qt::CaseInsensitive)) return family;
  return fallback;
}

QDockWidget *MakeDock(QMainWindow *win,const QString& title,const char *name,QWidget *body,bool scroll)
{
  QDockWidget *dock=new QDockWidget(title,win);
  dock->setObjectName(name);
  dock->setFeatures(QDockWidget::DockWidgetMovable|QDockWidget::DockWidgetFloatable|
                    QDockWidget::DockWidgetClosable);
  if (scroll)
  {
    QScrollArea *area=new QScrollArea(dock);
    area->setObjectName("DockScroll");
    area->setFrameShape(QFrame::NoFrame);
    area->setWidgetResizable(true);
    area->setWidget(body);
    dock->setWidget(area);
  }
  else dock->setWidget(body);
  return dock;
}

// Tables inside the docks share their width among the columns until the user
// presses a column title to drag it, and a cut text shows whole in its tooltip
// (gate 1366×768). It watches the application, so tables made after Install
// (species pages, result tables) fit too.
class TableFit : public QObject
{
public:
  using QObject::QObject;
  bool eventFilter(QObject *o,QEvent *e) override
  {
    QTableView *t=qobject_cast<QTableView*>(o);
    if (e->type()==QEvent::Show && t && !t->property("fitted").isValid() && Docked(t))
    {
      QHeaderView *head=t->horizontalHeader();
      t->setProperty("fitted",true);
      head->setSectionResizeMode(QHeaderView::Stretch);
      head->setMinimumSectionSize(24);
      head->setTextElideMode(Qt::ElideRight);
      t->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);   // Stretch fits by construction; its rounding shows a 1-pixel bar otherwise
      const auto least=[t,head](){   // never narrower than its columns at their minimum: the dock wraps it instead
        t->setMinimumWidth((head->count()-head->hiddenSectionCount())*head->minimumSectionSize()+2*t->frameWidth()
                           +(t->verticalHeader()->isVisible()?t->verticalHeader()->sizeHint().width():0)+t->style()->pixelMetric(QStyle::PM_ScrollBarExtent)); };
      connect(head,&QHeaderView::sectionCountChanged,t,least);
      least();
    }
    QHeaderView *pressed=o->parent()?qobject_cast<QHeaderView*>(o->parent()):0;
    if (e->type()==QEvent::MouseButtonPress && pressed && (t=qobject_cast<QTableView*>(pressed->parent())) && t->property("fitted").isValid()
        && pressed==t->horizontalHeader() && pressed->sectionResizeMode(0)==QHeaderView::Stretch)
    {
      pressed->setSectionResizeMode(QHeaderView::Interactive);   // before the header sees the press: the widths stay and can now be dragged
      t->setHorizontalScrollBarPolicy(Qt::ScrollBarAsNeeded);
    }
    if (e->type()==QEvent::ToolTip && o->parent())   // a cell or a column title cut short shows whole
    {
      QHeaderView *head=qobject_cast<QHeaderView*>(o->parent());
      t=qobject_cast<QTableView*>(head?head->parent():o->parent());
      if (!t || !t->property("fitted").isValid() || (head && head!=t->horizontalHeader()) || (!head && o!=t->viewport())) return false;
      const QHelpEvent *h=static_cast<QHelpEvent*>(e);
      const int column=head?head->logicalIndexAt(h->pos()):-1;
      const QModelIndex i=head?QModelIndex():t->indexAt(h->pos());
      if (head?column<0:(!i.isValid() || i.data(Qt::ToolTipRole).isValid())) return false;
      const QString text=head?t->model()->headerData(column,Qt::Horizontal).toString():i.data().toString();
      const int room=head?head->sectionSize(column):t->visualRect(i).width();
      if (room<(head?head->fontMetrics():t->fontMetrics()).horizontalAdvance(text)+8) QToolTip::showText(h->globalPos(),text,o==t->viewport()?t->viewport():head->viewport());
      else QToolTip::hideText();
      return true;
    }
    return false;
  }
private:
  static bool Docked(QWidget *w) { for (;w;w=w->parentWidget()) if (qobject_cast<QDockWidget*>(w)) return true; return false; }
};

// Runs Fit again on the first resize of the shown window: AGAVE starts
// maximized, and the window manager gives that size after the first Fit.
class FitOnResize : public QObject
{
public:
  FitOnResize(QWidget *w,std::function<void()> f) : QObject(w),fit(f) { w->installEventFilter(this); }
  bool eventFilter(QObject *o,QEvent *e) override
  {
    if (e->type()==QEvent::Resize && static_cast<QWidget*>(o)->isVisible())
    {
      o->removeEventFilter(this);
      QTimer::singleShot(0,this,[this](){ fit(); deleteLater(); });
    }
    return false;
  }
private:
  std::function<void()> fit;
};
}

bool Observatory::Requested(int argc,char **argv)
{
  for (int i=1;i<argc;++i)
  {   // the command line wins over the environment
    if (argv[i] && std::strcmp(argv[i],"--classic")==0) return false;
    if (argv[i] && std::strcmp(argv[i],"--observatory")==0) return true;
  }
  const char *env=std::getenv("AGAVE_UI");
  return !env || QString(env).compare("classic",Qt::CaseInsensitive)!=0;
}

static QString& ThemeTemplate() { static QString t; return t; }
// Regenerates the style sheet from the token map and repaints the visor; the dark navy theme is the default.
static void ApplyTheme(Agave *a,bool light)
{
  Theme::SetLight(light);
  qApp->setStyleSheet(Theme::Sheet(ThemeTemplate(),light));
  if (a && a->viewer) a->viewer->SetObservatoryTheme(true);
}

void Observatory::Install(Agave *a)
{
  // --- Typography: geometric sans for UI, monospace for data -------------
  const QString sans=FirstFamily(QStringList() << "Inter" << "IBM Plex Sans" << "Manrope"
                                 << "Noto Sans" << "DejaVu Sans",QApplication::font().family());
  const QString mono=FirstFamily(QStringList() << "JetBrains Mono" << "Fira Code" << "IBM Plex Mono"
                                 << "Noto Sans Mono" << "DejaVu Sans Mono","monospace");
  QApplication::setStyle(QStyleFactory::create("Fusion"));
  QFont ui(sans); ui.setPointSizeF(9.5); ui.setHintingPreference(QFont::PreferNoHinting);
  QApplication::setFont(ui);

  QFile qss(":/observatory/observatory.qss");
  if (qss.open(QIODevice::ReadOnly|QIODevice::Text))
  {
    ThemeTemplate()=QString::fromUtf8(qss.readAll()).replace("@SANS@",sans).replace("@MONO@",mono);
    QSettings prefs("AGAVE","R10_1");
    const QByteArray env=qgetenv("AGAVE_THEME");
    ApplyTheme(a,env.isEmpty()?prefs.value("theme","dark").toString()=="light":env=="light");
  }

  // --- Detach the classic pages before the old central widget is deleted --
  a->tabWidget->clear();
  // Pages removed from a QTabWidget stay hidden; show them in their docks.
  a->wingeo->show(); a->winplot->show();
  // WinQM keeps owning its pages' state but is not shown: its species tabs,
  // PBC and calculation pages are re-hosted by the Input Builder accordion.
  a->winqm->setParent(a); a->winqm->hide();
  // Fixed-size micro buttons (periodic table) keep their own paint; drop the
  // theme padding so their glyphs are not clipped.
  for (QWidget *page:{static_cast<QWidget*>(a->wingeo),static_cast<QWidget*>(a->winplot),
                      static_cast<QWidget*>(a->winqm)})
    for (QAbstractButton *b:page->findChildren<QAbstractButton*>())
      if (b->minimumWidth()>0 && b->minimumWidth()==b->maximumWidth() && b->maximumWidth()<=40)
        b->setProperty("compact",true);
  QWidget *stage=new QWidget;
  stage->setObjectName("ObservatoryStage");
  QVBoxLayout *stageLayout=new QVBoxLayout(stage);
  stageLayout->setContentsMargins(0,0,0,0);
  a->viewer->setParent(stage);
  a->viewer->setMinimumSize(320,240);
  stageLayout->addWidget(a->viewer);
  a->viewer->SetObservatoryTheme(true);
  a->setCentralWidget(stage);   // Deletes the old splitter/scroll/tab tree.
  a->tabWidget=0;

  a->setDockOptions(QMainWindow::AnimatedDocks|QMainWindow::AllowTabbedDocks|
                    QMainWindow::AllowNestedDocks);
  a->setCorner(Qt::BottomLeftCorner,Qt::LeftDockWidgetArea);
  a->setCorner(Qt::BottomRightCorner,Qt::RightDockWidgetArea);
  a->setDocumentMode(true);

  // --- Header -----------------------------------------------------------
  ObservatoryHeader *header=new ObservatoryHeader(a);
  QToolBar *bar=new QToolBar(a);
  bar->setObjectName("ObservatoryHeader");
  bar->setMovable(false);
  bar->setFloatable(false);
  bar->addWidget(header);
  a->addToolBar(Qt::TopToolBarArea,bar);

  // --- Docks ------------------------------------------------------------
  InputBuilder *builder=new InputBuilder(a);
  QDockWidget *left=MakeDock(a,QObject::tr("INPUT BUILDER"),"DockInputBuilder",builder,true);
  a->addDockWidget(Qt::LeftDockWidgetArea,left);

  // RENDERING: the Plotter; its own channel selector lists only what exists (gate U3c-2).
  QDockWidget *render=MakeDock(a,QObject::tr("RENDERING"),"DockRendering",a->winplot,true);
  a->addDockWidget(Qt::RightDockWidgetArea,render);

  // Telemetry reporta; los criterios se editan en MÉTODO
  TelemetryPanel *telemetry=new TelemetryPanel(a,[a](){ a->winqm->winscf->Sync(); });
  telemetry->recompute=[a](){ a->winqm->winscf->Setup(); a->winqm->winscf->Go(); };
  QObject::connect(a->winqm,&WinQM::taskModeChanged,telemetry,&TelemetryPanel::SetLocked);
  telemetry->setMinimumHeight(96);
  telemetry->AddPage(a->winqm->winrt->results,"RT");
  QDockWidget *bottom=MakeDock(a,QObject::tr("TELEMETRY"),"DockTelemetry",telemetry,true);   // cards wrap, so it scrolls down, never sideways
  a->addDockWidget(Qt::BottomDockWidgetArea,bottom);

  qApp->installEventFilter(new TableFit(a));

  // A tab widget is as large as its largest page, shown or not: only the current page counts (gate 1366×768).
  for (QTabWidget *t:a->findChildren<QTabWidget*>())
  {
    const auto only=[t](int now){
      for (int i=0;i<t->count();++i)
      {
        QWidget *page=t->widget(i);
        if (!page->property("ownPolicy").isValid()) page->setProperty("ownPolicy",QVariant::fromValue(page->sizePolicy()));
        page->setSizePolicy(i==now?page->property("ownPolicy").value<QSizePolicy>():QSizePolicy(QSizePolicy::Ignored,QSizePolicy::Ignored));
      }
      for (QWidget *w=t;w;w=w->parentWidget()) w->updateGeometry();   // a hidden page does not pass its new policy up
    };
    only(t->currentIndex());
    QObject::connect(t,&QTabWidget::currentChanged,t,only);
  }

  // Collapsible icon rails: a closed dock leaves only its rail button.
  const auto rail=[a](Qt::ToolBarArea area,const char *name,QDockWidget *dock,QStyle::StandardPixmap icon){
    QToolBar *bar=new QToolBar(a);
    bar->setObjectName(name);
    bar->setMovable(false);
    bar->setFloatable(false);
    bar->setOrientation(Qt::Vertical);
    bar->setToolButtonStyle(Qt::ToolButtonIconOnly);
    QAction *toggle=dock->toggleViewAction();
    toggle->setIcon(a->style()->standardIcon(icon));
    toggle->setToolTip(dock->windowTitle());
    bar->addAction(toggle);
    a->addToolBar(area,bar);
  };
  rail(Qt::LeftToolBarArea,"RailLeft",left,QStyle::SP_FileDialogDetailedView);
  rail(Qt::RightToolBarArea,"RailRight",render,QStyle::SP_DesktopIcon);

  // Fit workspace: every dock visible, sized from the current window.
  const auto fit=[a,left,render,bottom,telemetry](){
    for (QDockWidget *d:{left,render,bottom}) { d->setFloating(false); d->show(); }
    const int w=std::max(a->width(),800),h=std::max(a->height(),600);
    a->resizeDocks(QList<QDockWidget*>() << left << render,
                   QList<int>() << w*30/100 << w*24/100,Qt::Horizontal);
    // Telemetry: one line of cards plus its title bar, at most 35 % of the window.
    const int line=telemetry->heightForWidth(1<<16)+bottom->height()-bottom->widget()->height();
    a->resizeDocks(QList<QDockWidget*>() << bottom,QList<int>() << std::max(110,std::min(line,h*35/100)),Qt::Vertical);
    a->layout()->activate();   // the sizes land now, not on the next event pass: the visor is already at its size on return
  };

  QMenu *view=a->menuBar()->addMenu(QObject::tr("&View"));
  view->addAction(left->toggleViewAction());
  view->addAction(render->toggleViewAction());
  view->addAction(bottom->toggleViewAction());
  QAction *fitAction=view->addAction(QObject::tr("Fit workspace"));
  QObject::connect(fitAction,&QAction::triggered,a,fit);

  // Telemetry collapses to the status bar and is reopened from it.
  QToolButton *telemetryToggle=new QToolButton(a->statusBar());
  telemetryToggle->setDefaultAction(bottom->toggleViewAction());
  QToolButton *fitButton=new QToolButton(a->statusBar());
  fitButton->setDefaultAction(fitAction);
  a->statusBar()->addPermanentWidget(telemetryToggle);
  a->statusBar()->addPermanentWidget(fitButton);

  // Persistent dock widths/visibility. Version 3 ignores layouts saved
  // before the 1366×768 gate; without one, Fit runs once the window is shown.
  const int layoutVersion=3;
  if (!a->restoreState(QSettings("AGAVE","Observatory").value("windowState").toByteArray(),layoutVersion))
  {
    QTimer::singleShot(0,a,fit);
    new FitOnResize(a,fit);
  }
  QObject::connect(qApp,&QCoreApplication::aboutToQuit,a,[a](){
    QSettings("AGAVE","Observatory").setValue("windowState",a->saveState(layoutVersion));
  });

  // --- Wiring (snapshots only; no engine access while running) -----------
  WinSCF *scf=a->winqm->winscf;
  QObject::connect(scf,&WinSCF::layersUpdated,telemetry,&TelemetryPanel::Note);
  QObject::connect(scf,&WinSCF::snapshotAccepted,telemetry,&TelemetryPanel::OnSnapshot);
  QObject::connect(scf,&WinSCF::snapshotAccepted,header,&ObservatoryHeader::OnSnapshot);
  QObject::connect(scf,&WinSCF::historyCleared,telemetry,&TelemetryPanel::Clear);
  QObject::connect(scf,&WinSCF::runStateChanged,header,&ObservatoryHeader::OnRunState);
  QObject::connect(scf,&WinSCF::runStateChanged,telemetry,[a,telemetry](bool on){
    // Tolerances are locked during a run; read them once, before it starts.
    if (on && a->qm && a->qm->scf)
      telemetry->SetTolerances(a->qm->scf->Tolerance(),a->qm->scf->ResidualTolerance(),
                               a->qm->scf->DensityTolerance(),a->qm->scf->FitTolerance(),
                               a->qm->scf->MinMaxTolerance(),
                               a->qm->adft!=0,a->qm->scf->orthonormality_tolerance,
                               a->qm->scf->idempotency_tolerance,a->qm->scf->symmetry_tolerance,
                               int(std::lround(a->qm->sys->TotalSystemCharge())));
    telemetry->OnRunState(on);
  });
  WinOPT *opt=a->winqm->winopt;
  QObject::connect(opt,&WinOPT::stepDone,telemetry,&TelemetryPanel::OnOptStep);
  QObject::connect(opt,&WinOPT::reset,telemetry,&TelemetryPanel::OnOptReset);
  QObject::connect(opt,&WinOPT::runStateChanged,telemetry,&TelemetryPanel::OnOptRunState);
  QObject::connect(a->winqm->winangular,&WinAngular::progressChanged,telemetry,&TelemetryPanel::OnAngular);
  QObject::connect(a->winqm->winprop,&WinProp::mp2Progress,telemetry,&TelemetryPanel::OnMP2);
  QObject::connect(a->winqm->winprop,&WinProp::propagatorEvent,telemetry,&TelemetryPanel::OnPropagator);
  QObject::connect(a->winqm->winprop,&WinProp::checkpointLoaded,telemetry,[telemetry,a](){ telemetry->ResetMethods(); telemetry->ShowPropagatorArchive(a->qm->results); });
  // SCF run: show the SCF page.
  QObject::connect(scf,&WinSCF::runStateChanged,telemetry,[telemetry](bool on){ if (on) telemetry->ShowScf(); });

  QWidget *frames=a->winplot->Frames();
  telemetry->AddFrames(frames); a->winplot->RefreshFrames();
  QObject::connect(a->winqm,&WinQM::taskModeChanged,frames,[frames](bool on){ frames->setEnabled(!on); });

  // Alerts of an unreliable state above the Rendering layers (gate U3c-3b): read from the badges, so they say what Telemetry says.
  QWidget *alerts=new QWidget(a->winplot); alerts->setObjectName("RenderingAlerts");
  QVBoxLayout *alertLayout=new QVBoxLayout(alerts); alertLayout->setContentsMargins(0,0,0,0); alertLayout->setSpacing(2);
  static_cast<QVBoxLayout*>(a->winplot->layout())->insertWidget(0,alerts);
  const auto showAlerts=[alerts,alertLayout,telemetry,bottom](bool running){
    for (QPushButton *b:alerts->findChildren<QPushButton*>()) delete b;
    if (!running)
      for (const TelemetryPanel::Alert& x:telemetry->Alerts())
      {
        QPushButton *b=new QPushButton(x.text,alerts); b->setObjectName("StateAlert");
        b->setProperty("state",int(x.state)); b->setToolTip(x.reason); b->setAccessibleDescription(x.reason);
        QObject::connect(b,&QPushButton::clicked,telemetry,[telemetry,bottom,tab=x.tab](){ bottom->show(); bottom->raise(); telemetry->ShowTab(tab); });
        alertLayout->addWidget(b);
      }
    alerts->setVisible(alertLayout->count()>0);
  };
  showAlerts(false);
  // A run clears them; its end, an .agvchk or a cleared history reads them again once every handler of that moment has run
  // (WinSCF leaves task mode before Telemetry marks the halted rows).
  // A task started before the deferred read runs keeps the strip empty.
  const auto later=[alerts,showAlerts](){ QTimer::singleShot(0,alerts,[alerts,showAlerts](){ if (!alerts->property("running").toBool()) showAlerts(false); }); };
  QObject::connect(a->winqm,&WinQM::taskModeChanged,alerts,[alerts,showAlerts,later](bool on){ alerts->setProperty("running",on); if (on) showAlerts(true); else later(); });
  QObject::connect(a->winqm->winprop,&WinProp::checkpointLoaded,alerts,later);
  QObject::connect(scf,&WinSCF::historyCleared,alerts,later);
  // SetTaskMode covers SCF, MP2 (Properties) and Angular tasks.
  QObject::connect(a->winqm,&WinQM::taskModeChanged,builder,[a,builder](bool on){
    builder->SetRunning(on);
    if (!on) builder->SyncFromModel();
  });

  // Idle refresh of header badges and builder values (never during a run).
  QTimer *idle=new QTimer(a);
  QObject::connect(idle,&QTimer::timeout,header,&ObservatoryHeader::RefreshIdle);
  QObject::connect(idle,&QTimer::timeout,builder,[a,builder,scf](){
    QWidget *focus=QApplication::focusWidget();
    if (!scf->Running() && !(focus && builder->isAncestorOf(focus))) builder->SyncFromModel();
    a->wingeo->RefreshAxes();
    if (!scf->Running()) a->wingeo->RefreshMarkers();   // basis/PROTON/HYDROGEN changes elsewhere
  });
  idle->start(1000);
  header->RefreshIdle();
  a->statusBar()->showMessage(QObject::tr("Observatory layout · UI %1 · data %2").arg(sans,mono),6000);
}

// ===========================================================================
// SciField
// ===========================================================================
SciField::SciField(double minimum,double maximum,QWidget *parent)
  : QLineEdit(parent), value(minimum), lo(minimum), hi(maximum)
{
  setObjectName("SciField");
  QDoubleValidator *v=new QDoubleValidator(minimum,maximum,16,this);
  v->setNotation(QDoubleValidator::ScientificNotation);
  v->setLocale(QLocale::c());
  setValidator(v);
  // Width by content: room for "-0.000e-000" plus frame padding.
  setFixedWidth(fontMetrics().horizontalAdvance("-0.000e-000")+24);
  connect(this,&QLineEdit::editingFinished,this,&SciField::Commit);
}

void SciField::SetValue(double x)
{
  value=x;
  setText(QString::number(x,'e',3));
}

void SciField::Commit()
{
  bool ok=false;
  const double x=QLocale::c().toDouble(text(),&ok);
  if (!ok || x<lo || x>hi) { SetValue(value); return; }
  if (x!=value) { value=x; emit valueCommitted(x); }
  SetValue(value);
}

// ===========================================================================
// Sparkline
// ===========================================================================
Sparkline::Sparkline(const QColor& c,QWidget *parent) : QWidget(parent), stroke(c)
{
  setObjectName("Sparkline");
  setMinimumHeight(44);
  setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Expanding);
}

void Sparkline::SetData(const std::vector<double>& d) { data=d; update(); }
void Sparkline::SetReference(bool on,double level) { has_reference=on; reference=level; update(); }

void Sparkline::paintEvent(QPaintEvent*)
{
  QColor stroke=this->stroke;   // the colour was chosen from the dark tokens; follow the active theme
  for (const char* n:{"accent","green","amber","proton"})
    if (Theme::Color(n,false)==this->stroke) stroke=Theme::Color(n,Theme::Light());
  QPainter p(this);
  p.setRenderHint(QPainter::Antialiasing,true);
  const QRectF r=QRectF(rect()).adjusted(2,4,-2,-4);
  if (data.size()<2)
  {
    { QColor c=Theme::Color("ink",Theme::Light()); c.setAlpha(40); p.setPen(c); }
    p.drawLine(QPointF(r.left(),r.center().y()),QPointF(r.right(),r.center().y()));
    return;
  }
  double lo=*std::min_element(data.begin(),data.end());
  double hi=*std::max_element(data.begin(),data.end());
  if (has_reference) { lo=std::min(lo,reference); hi=std::max(hi,reference); }
  if (hi-lo<1e-300) { hi+=0.5; lo-=0.5; }
  const auto map=[&](size_t i,double v){
    return QPointF(r.left()+r.width()*double(i)/double(data.size()-1),
                   r.bottom()-r.height()*(v-lo)/(hi-lo));
  };
  if (has_reference)
  {
    QColor dc=Theme::Color("ink",Theme::Light()); dc.setAlpha(70); QPen dash(dc,1.0,Qt::DashLine);
    p.setPen(dash);
    const double y=map(0,reference).y();
    p.drawLine(QPointF(r.left(),y),QPointF(r.right(),y));
  }
  QPainterPath path(map(0,data[0]));
  for (size_t i=1;i<data.size();++i) path.lineTo(map(i,data[i]));
  QColor glow=stroke; glow.setAlpha(50);
  p.setPen(QPen(glow,4.0,Qt::SolidLine,Qt::RoundCap,Qt::RoundJoin));
  p.drawPath(path);
  p.setPen(QPen(stroke,1.4,Qt::SolidLine,Qt::RoundCap,Qt::RoundJoin));
  p.drawPath(path);
  p.setBrush(stroke); p.setPen(Qt::NoPen);
  p.drawEllipse(map(data.size()-1,data.back()),2.4,2.4);
}

CycleChart::CycleChart(QWidget *parent) : QWidget(parent)
{
  setObjectName("CycleChart");
  setMinimumSize(170,96);
  setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Expanding);
}

void CycleChart::Set(const std::vector<Series>& s) { series=s; update(); }

QString CycleChart::Describe() const
{
  QStringList all;
  for (const Series& s:series)
  {
    QStringList v; for (double y:s.y) v << QString::number(y,'g',17);
    all << s.label+"="+v.join(',');
  }
  return all.join(" ; ");
}

void CycleChart::paintEvent(QPaintEvent*)
{
  const bool light=Theme::Light();
  const QColor ink=Theme::Color("ink",light);
  QColor faint=ink; faint.setAlpha(40);
  QColor soft=ink; soft.setAlpha(150);
  QPainter p(this);
  p.setRenderHint(QPainter::Antialiasing,true);
  QFont f=font(); f.setPointSizeF(7.5); p.setFont(f);
  const QFontMetrics fm(f);
  const size_t n=series.empty()?0:series[0].y.size();
  double lo=0.0,hi=0.0; bool any=false;
  for (const Series& s:series) for (double v:s.y) if (std::isfinite(v)) { lo=any?std::min(lo,v):v; hi=any?std::max(hi,v):v; any=true; }
  if (has_reference) { lo=any?std::min(lo,reference):reference; hi=any?std::max(hi,reference):reference; }
  if (hi-lo<1e-12*std::max(1.0,std::fabs(hi))) { hi+=0.5; lo-=0.5; }   // a flat curve sits in the middle
  const auto tick=[&](double v){ return decades?QString("1e%1").arg(qRound(v)):QString::number(v,'g',6); };
  const int left=std::max(fm.horizontalAdvance(tick(lo)),fm.horizontalAdvance(tick(hi)))+6;
  const QRectF a=QRectF(rect()).adjusted(left,fm.height()+6,-6,-fm.height()-4);   // legend above, cycles below
  // Legend: one sample and its name per curve.
  double x=a.left();
  for (const Series& s:series)
  {
    p.setPen(QPen(Theme::Color(s.token,light),2.0));
    p.drawLine(QPointF(x,fm.height()/2.0+1),QPointF(x+10,fm.height()/2.0+1));
    p.setPen(soft); p.drawText(QPointF(x+14,fm.ascent()+1),s.label);
    x+=14+fm.horizontalAdvance(s.label)+10;
  }
  p.setPen(faint); p.drawLine(a.bottomLeft(),a.bottomRight()); p.drawLine(a.topLeft(),a.bottomLeft());
  if (n<1) return;
  const auto X=[&](size_t i){ return n>1?a.left()+a.width()*double(i)/double(n-1):a.center().x(); };
  const auto Y=[&](double v){ return std::isfinite(v)?a.bottom()-a.height()*(v-lo)/(hi-lo):a.top(); };   // a diverged cycle goes to the top, the rest keeps its scale
  p.setPen(soft);
  p.drawText(QRectF(0,a.top()-fm.height()/2.0,left-4,fm.height()),Qt::AlignRight|Qt::AlignVCenter,tick(hi));
  p.drawText(QRectF(0,a.bottom()-fm.height()/2.0,left-4,fm.height()),Qt::AlignRight|Qt::AlignVCenter,tick(lo));
  p.drawText(QRectF(a.left()-20,a.bottom()+2,40,fm.height()),Qt::AlignCenter,"1");
  if (n>1) p.drawText(QRectF(a.right()-40,a.bottom()+2,40,fm.height()),Qt::AlignRight|Qt::AlignVCenter,QString::number(n));
  if (has_reference)
  {
    const double y=Y(reference);
    if (y-a.top()>fm.height() && a.bottom()-y>fm.height())   // room between the two range labels
      p.drawText(QRectF(0,y-fm.height()/2.0,left-4,fm.height()),Qt::AlignRight|Qt::AlignVCenter,tick(reference));
    QColor dc=ink; dc.setAlpha(90); p.setPen(QPen(dc,1.0,Qt::DashLine));
    p.drawLine(QPointF(a.left(),y),QPointF(a.right(),y));
  }
  { QColor mc=Theme::Color("amber",light); mc.setAlpha(150); p.setPen(QPen(mc,1.0,Qt::DotLine));
    for (size_t i:marks) if (i<n) p.drawLine(QPointF(X(i),a.top()),QPointF(X(i),a.bottom())); }
  if (band && series.size()>1 && n>1 && series[1].y.size()==n)
  {
    QPainterPath area(QPointF(X(0),Y(series[0].y[0])));
    for (size_t i=1;i<n;++i) area.lineTo(X(i),Y(series[0].y[i]));
    for (size_t i=n;i-->0;) area.lineTo(X(i),Y(series[1].y[i]));
    QColor fill=Theme::Color(series[1].token,light); fill.setAlpha(50);
    p.fillPath(area,fill);
  }
  for (const Series& s:series)
  {
    if (s.y.size()!=n) continue;
    const QColor c=Theme::Color(s.token,light);
    QPainterPath path;
    bool pen=false;   // NaN: punto que no existe, se salta
    for (size_t i=0;i<n;++i)
    {
      if (std::isnan(s.y[i])) { pen=false; continue; }
      if (pen) path.lineTo(X(i),Y(s.y[i])); else path.moveTo(X(i),Y(s.y[i]));
      pen=true;
    }
    p.setPen(QPen(c,1.4,Qt::SolidLine,Qt::RoundCap,Qt::RoundJoin)); p.setBrush(Qt::NoBrush);
    p.drawPath(path);
    p.setBrush(c); p.setPen(Qt::NoPen);
    if (!std::isnan(s.y[n-1])) p.drawEllipse(QPointF(X(n-1),Y(s.y[n-1])),2.2,2.2);
  }
}

PoleSpectrum::PoleSpectrum(QWidget *parent) : QWidget(parent)
{
  setObjectName("PoleSpectrum");
  setMinimumSize(90,44);
  setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Expanding);
}

void PoleSpectrum::SetPoles(const std::vector<Pole>& p) { poles=p; selected=-1; update(); }
void PoleSpectrum::Select(int i) { selected=i; update(); }

void PoleSpectrum::paintEvent(QPaintEvent*)
{
  QPainter p(this);
  p.setRenderHint(QPainter::Antialiasing,true);
  const QColor ink=Theme::Color("ink",Theme::Light());
  { QColor axis=ink; axis.setAlpha(70); p.setPen(axis); }
  p.drawLine(QPointF(2,height()-4),QPointF(width()-2,height()-4));
  const QRectF r=QRectF(rect()).adjusted(8,4,-8,-4);   // bars at both ends of the range stay whole
  if (poles.empty()) return;
  double lo=1e300,hi=-1e300,top=0.0;
  for (const Pole& q:poles) if (std::isfinite(q.ev)) { lo=std::min(lo,q.ev); hi=std::max(hi,q.ev); if (std::isfinite(q.strength)) top=std::max(top,q.strength); }
  if (lo>hi) return;
  if (hi-lo<1e-12) { lo-=0.5; hi+=0.5; }
  if (top<=0.0) top=1.0;
  static const char* const tone[4]={"accent","proton","green","amber"};
  for (int i=0;i<Poles();++i)   // the selected bar is drawn in ink and thicker, so it does not rely on colour alone
  {
    if (!std::isfinite(poles[i].ev) || !std::isfinite(poles[i].strength)) continue;
    const double x=r.left()+r.width()*(poles[i].ev-lo)/(hi-lo);
    const double h=r.height()*std::max(0.0,poles[i].strength)/top;
    p.setPen(QPen(i==selected?ink:Theme::Color(tone[poles[i].route%4],Theme::Light()),i==selected?4.0:2.0,Qt::SolidLine,Qt::FlatCap));
    p.drawLine(QPointF(x,r.bottom()),QPointF(x,r.bottom()-h));
  }
}

TrajectoryView::TrajectoryView(QWidget *parent) : QWidget(parent)
{
  setObjectName("TrajectoryView");
  setMinimumSize(90,60);
  setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Expanding);
}

int TrajectoryView::Load(const QString& path)
{
  frames.clear();
  QFile file(path);
  if (!path.isEmpty() && file.open(QIODevice::ReadOnly|QIODevice::Text))   // empty: just clear, without Qt's warning on stderr
  {
    QTextStream in(&file);
    while (!in.atEnd())
    {
      bool ok; const int n=in.readLine().trimmed().toInt(&ok);
      if (!ok || n<=0) break;
      const QString comment=in.readLine();
      const auto field=[&](const char *key){ return QRegularExpression(QString(key)+"=(\\S+)").match(comment).captured(1); };
      Frame f;
      f.cycle=field("opt_cycle").toInt(); f.point=field("scan_point").toInt(); f.energy=field("energy_Eh").toDouble();
      for (int a=0;a<n;++a)
      {
        const QStringList t=in.readLine().simplified().split(' ');
        if (t.size()<4) break;
        int z=0; for (int e=1;e<=MAXATNUM;++e) if (t[0]==ELEMENT_SYMBOL[e]) { z=e; break; }
        f.z.push_back(z); f.r.push_back(QVector3D(t[1].toFloat(),t[2].toFloat(),t[3].toFloat()));
      }
      if (int(f.r.size())!=n) break;   // a frame cut short: keep the complete ones
      frames.push_back(f);
    }
  }
  center=QVector3D(); int count=0;
  for (const Frame& f:frames) for (const QVector3D& r:f.r) { center+=r; ++count; }
  if (count) center/=float(count);
  extent=1.0f;
  for (const Frame& f:frames) for (const QVector3D& r:f.r) extent=std::max(extent,(r-center).length()+0.6f);   // margin for the spheres
  SetFrame(current);
  return Frames();
}

void TrajectoryView::SetFrame(int i) { current=std::max(0,std::min(i,Frames()-1)); update(); }

bool TrajectoryView::Bonded(const Frame& f,size_t i,size_t j) const
{
  return (f.r[i]-f.r[j]).length()<1.2*BohrToAngstrom(ELEMENT_COV_R[f.z[i]]+ELEMENT_COV_R[f.z[j]]);
}

int TrajectoryView::Bonds(void) const
{
  int n=0;
  if (!frames.empty())
    for (size_t i=0;i<frames[current].r.size();++i) for (size_t j=0;j<i;++j) n+=Bonded(frames[current],i,j);
  return n;
}

QString TrajectoryView::Label(void) const
{
  if (frames.empty()) return tr("No trajectory yet");
  const Frame& f=frames[current];
  return tr("point %1 · cycle %2 · E = %3 Eh · %4/%5").arg(f.point).arg(f.cycle).arg(f.energy,0,'f',10).arg(current+1).arg(frames.size());
}

void TrajectoryView::mousePressEvent(QMouseEvent *e) { grab=e->pos(); }

void TrajectoryView::mouseMoveEvent(QMouseEvent *e)
{
  QMatrix4x4 turn;
  turn.rotate(0.5f*(e->pos().x()-grab.x()),0,1,0); turn.rotate(0.5f*(e->pos().y()-grab.y()),1,0,0);
  rotation=turn*rotation; grab=e->pos(); update();
}

void TrajectoryView::paintEvent(QPaintEvent*)
{
  QPainter p(this);
  p.setRenderHint(QPainter::Antialiasing,true);
  const QColor ink=Theme::Color("ink",Theme::Light());
  if (frames.empty())
  {
    QColor c=ink; c.setAlpha(120); p.setPen(c);
    p.drawText(rect(),Qt::AlignCenter,Label());
    return;
  }
  const Frame& f=frames[current];
  const double scale=0.5*std::min(width(),height())/extent;   // pixels per Angstrom
  std::vector<QVector3D> v(f.r.size());
  std::vector<size_t> order(f.r.size());
  for (size_t i=0;i<v.size();++i) { v[i]=rotation.mapVector(f.r[i]-center); order[i]=i; }
  std::sort(order.begin(),order.end(),[&](size_t a,size_t b){ return v[a].z()<v[b].z(); });   // far to near: +z faces the viewer
  const auto at=[&](size_t i){ return QPointF(0.5*width()+scale*v[i].x(),0.5*height()-scale*v[i].y()); };
  const auto radius=[&](size_t i){ return 0.45*scale*ELEMENT_BS_R[f.z[i]]; };
  QColor stick=ink; stick.setAlpha(170);
  for (size_t k=0;k<order.size();++k)
  {
    const size_t i=order[k];
    p.setPen(QPen(stick,std::max(2.0,0.14*scale),Qt::SolidLine,Qt::RoundCap));
    for (size_t m=0;m<k;++m)   // sticks to the atoms behind start at their rim; this atom's sphere then covers the near end
    {
      const size_t j=order[m];
      const QLineF line(at(j),at(i));
      if (Bonded(f,i,j) && line.length()>radius(j)) p.drawLine(line.pointAt(radius(j)/line.length()),at(i));
    }
    const QColor c=QColor::fromRgbF(ELEMENT_COLOR[f.z[i]][0],ELEMENT_COLOR[f.z[i]][1],ELEMENT_COLOR[f.z[i]][2]);
    QRadialGradient shade(at(i)-QPointF(0.3,0.3)*radius(i),1.3*radius(i));   // lit from the upper left
    shade.setColorAt(0,c.lighter(130)); shade.setColorAt(1,c.darker(160));
    p.setPen(QPen(ink,0.8)); p.setBrush(shade);
    p.drawEllipse(at(i),radius(i),radius(i));
  }
}

// ===========================================================================
// InputBuilder
// ===========================================================================
namespace
{
QLabel *SectionHeader(const QString& text,QWidget *parent)
{
  QLabel *label=new QLabel(text,parent);
  label->setObjectName("SectionHeader");
  return label;
}
QFrame *Card(QWidget *parent)
{
  QFrame *card=new QFrame(parent);
  card->setObjectName("GlassCard");
  return card;
}

// Accordion section: a checkable header that shows/hides its card.
QFrame *Section(QVBoxLayout *root,const QString& title,bool open,QWidget *parent)
{
  QToolButton *head=new QToolButton(parent);
  head->setObjectName("SectionToggle");
  head->setText(title);
  head->setCheckable(true);
  head->setChecked(open);
  head->setToolButtonStyle(Qt::ToolButtonTextBesideIcon);
  head->setArrowType(open?Qt::DownArrow:Qt::RightArrow);
  head->setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Fixed);
  QFrame *card=Card(parent);
  card->setVisible(open);
  QObject::connect(head,&QToolButton::toggled,card,[head,card](bool on){
    card->setVisible(on);
    head->setArrowType(on?Qt::DownArrow:Qt::RightArrow);
  });
  root->addWidget(head);
  root->addWidget(card);
  return card;
}
QVBoxLayout *Stack(QFrame *card)
{
  QVBoxLayout *l=new QVBoxLayout(card);
  l->setContentsMargins(8,8,8,8);
  return l;
}
}

InputBuilder::InputBuilder(Agave *a) : QWidget(0), agv(a)
{
  setObjectName("InputBuilder");
  QVBoxLayout *root=new QVBoxLayout(this);
  root->setContentsMargins(12,12,12,12);
  root->setSpacing(6);
  WinQM *qm=agv->winqm;

  // 1 GEOMETRÍA: the existing Builder page and PBC, unchanged.
  QFrame *geo=Section(root,tr("GEOMETRY"),true,this);
  QVBoxLayout *geoLayout=Stack(geo);
  geoLayout->addWidget(agv->wingeo);
  geoLayout->addWidget(qm->PBCBox());
  lockable.push_back(agv->wingeo);

  // 2 PARTÍCULAS · BASES: ELECTRON / POSITRON / HYDROGEN / PROTON pages
  // (basis, pseudopotentials, occupations, guess per species).
  QFrame *model=Section(root,tr("PARTÍCULAS · BASES"),true,this);
  QVBoxLayout *modelLayout=Stack(model);
  if (QTabWidget *species=qm->SpeciesTabs())
  {
    species->setObjectName("SpeciesTabs");
    species->setUsesScrollButtons(true);
    QTabBar *tb=species->tabBar(); tb->setObjectName("SpeciesTabBar"); tb->setProperty("species",species->currentIndex());
    connect(species,&QTabWidget::currentChanged,tb,[tb](int i){ tb->setProperty("species",i); tb->style()->unpolish(tb); tb->style()->polish(tb); });
    species->show();
    modelLayout->addWidget(species);
  }

  // 3 MÉTODO: every WinQM calculation page (SCF, OPT,
  // Angular, Properties, RT, ...), with their own run controls.
  QFrame *calc=Section(root,tr("MÉTODO"),true,this);
  QVBoxLayout *calcLayout=Stack(calc);
  calcLayout->addWidget(qm->CalculationTabs());

  // 4 SALIDA
  QFrame *out=Section(root,tr("SALIDA"),true,this);
  lockable.push_back(out);   // export reads live SCF/species state
  QPushButton *exportButton=new QPushButton(tr("Guardar .inp"),out);
  exportButton->setObjectName("PrimaryAction");
  exportButton->setCursor(Qt::PointingHandCursor);
  exportButton->setToolTip(tr("Write an AGAVE batch input (.inp) and its geometry for the text-mode engine."));
  QVBoxLayout *outLayout=Stack(out);
  outLayout->addWidget(exportButton,0,Qt::AlignLeft);
  QPushButton *previewButton=new QPushButton(tr("Preview .inp"),out);
  previewButton->setCursor(Qt::PointingHandCursor);
  previewButton->setToolTip(tr("Show and edit the input as the text engine will read it."));
  outLayout->addWidget(previewButton,0,Qt::AlignLeft);   // a second Stack(out) was never installed and left the button unplaced
  root->addStretch(1);

  SyncFromModel();

  connect(exportButton,&QPushButton::clicked,this,[this](){ agv->wingeo->ExportBatchInput(); });
  connect(previewButton,&QPushButton::clicked,this,[this](){ GuiInput::Preview(agv); });

}

void InputBuilder::SetRunning(bool on)
{
  for (QWidget *w:lockable) w->setEnabled(!on);
  if (QActionGroup *files=agv->findChild<QActionGroup*>("FileActions")) files->setEnabled(!on);
}

void InputBuilder::SyncFromModel()
{
  if (!agv->qm || !agv->qm->sys || !agv->qm->scf) return;
  // Loads change npart without touching the editors.
  for (WinSpecies *page:{agv->winqm->winelectron,agv->winqm->winpositron,agv->winqm->winhydrogen,agv->winqm->winproton}) page->SyncFromSystem();
}

// ===========================================================================
// TelemetryPanel
// ===========================================================================
namespace
{
QLabel *Metric(QWidget *parent,const char *name="MetricValue")
{
  QLabel *l=new QLabel(QString::fromUtf8("—"),parent);
  l->setObjectName(name);
  l->setTextInteractionFlags(Qt::TextSelectableByMouse);
  return l;
}
QLabel *Caption(const QString& text,QWidget *parent)
{
  QLabel *l=new QLabel(text,parent);
  l->setObjectName("MetricCaption");
  return l;
}
void Repolish(QWidget *w) { w->style()->unpolish(w); w->style()->polish(w); }
// header of a criteria grid: name, value, threshold, restore, state
void Head(QGridLayout *g,int line,QWidget *parent)
{
  const char *t[5]={QT_TRANSLATE_NOOP("TelemetryPanel","Quantity"),QT_TRANSLATE_NOOP("TelemetryPanel","Value"),QT_TRANSLATE_NOOP("TelemetryPanel","Threshold"),
                    "",QT_TRANSLATE_NOOP("TelemetryPanel","State")};
  for (int i=0;i<5;++i) if (*t[i]) g->addWidget(Caption(QObject::tr(t[i]),parent),2*line,i);
}
// line under a card where a refused value says why
QLabel *ErrorLine(QGridLayout *g,int line,QWidget *parent)
{
  QLabel *l=new QLabel(parent); l->setObjectName("CriteriaStatus"); l->setWordWrap(true); l->hide();
  g->addWidget(l,2*line,0,1,5); return l;
}
}

TelemetryPanel::TelemetryPanel(Agave *agv,std::function<void()> changed,QWidget *parent) : QWidget(parent)
{
  setObjectName("Telemetry");
  cells=new GuiCriteria::Cells(agv,this,changed);
  cells->readOnly=true;   // los umbrales se fijan en MÉTODO
  QVBoxLayout *outer=new QVBoxLayout(this);
  outer->setContentsMargins(0,0,0,0);
  tabs=new QTabWidget(this);
  tabs->setObjectName("TelemetryTabs");
  tabs->setDocumentMode(true);
  outer->addWidget(tabs);
  QWidget *scfPage=new QWidget(tabs);
  QVBoxLayout *scfCol=new QVBoxLayout(scfPage);
  scfCol->setContentsMargins(10,8,10,10); scfCol->setSpacing(8);
  scfBand=MakeBand(scfCol,scfPage);
  staleRow=new QWidget(scfPage);
  { QHBoxLayout *h=new QHBoxLayout(staleRow); h->setContentsMargins(0,0,0,0);
    QLabel *w=new QLabel(tr("! Thresholds changed: the state is not judged again without recomputing."),staleRow); w->setObjectName("CritMod"); w->setWordWrap(true);
    QPushButton *again=new QPushButton(tr("Recompute"),staleRow); again->setObjectName("Recompute");
    connect(again,&QPushButton::clicked,this,[this](){ if (recompute) recompute(); });
    h->addWidget(w,1); h->addWidget(again); }
  scfCol->addWidget(staleRow); staleRow->hide();
  cells->onStale=[this](bool on){ staleRow->setVisible(on && last); };
  frameCol=new QVBoxLayout; scfCol->addLayout(frameCol);
  Reflow *row=new Reflow; row->Fill();
  row->setSpacing(10);
  scfCol->addLayout(row,1);
  tabs->addTab(scfPage,tr("SCF"));

  // ALGORITHM: settings and events of the convergence method; nothing here certifies
  QWidget *algoPage=new QWidget(tabs);
  Reflow *lrow=new Reflow(algoPage); lrow->Fill();
  lrow->setContentsMargins(10,8,10,10); lrow->setSpacing(10);
  {
    QFrame *m=Card(algoPage);
    QGridLayout *g=new QGridLayout(m);
    g->setContentsMargins(12,10,12,10);
    g->addWidget(SectionHeader(tr("METHOD"),m),0,0,1,3);
    g->addWidget(Caption(tr("Now"),m),1,1); g->addWidget(Caption(tr("Worry if"),m),1,2);
    const struct { const char *name,*worry; } t[6]={{"DIIS",QT_TR_NOOP("frequent restarts")},{QT_TR_NOOP("Mixing"),"—"},
      {QT_TR_NOOP("Screening"),QT_TR_NOOP("convergence or symmetry failures")},{"ΔP",QT_TR_NOOP("large: the density jumps")},
      {QT_TR_NOOP("Time"),QT_TR_NOOP("far above the mean")},{QT_TR_NOOP("ROKS level shift"),QT_TR_NOOP("the state may stay excited")}};
    for (int i=0;i<6;++i)
    {
      AlgoRow &r=algoRows[i];
      r.name=Caption(tr(t[i].name),m); r.now=Metric(m); r.worry=Caption(tr(t[i].worry),m);
      r.now->setWordWrap(true); r.worry->setWordWrap(true);
      g->addWidget(r.name,i+2,0); g->addWidget(r.now,i+2,1); g->addWidget(r.worry,i+2,2);
    }
    algoRows[0].now->setObjectName("AlgoDiis"); algoRows[5].now->setObjectName("AlgoShift");
    g->setRowStretch(8,1);
    lrow->addWidget(m,4);
    const auto plot=[&](const QString& title,const char *name){
      QFrame *card=Card(algoPage);
      QGridLayout *cg=new QGridLayout(card);
      cg->setContentsMargins(12,10,12,10);
      cg->addWidget(SectionHeader(title,card),0,0);
      CycleChart *c=new CycleChart(card); c->setObjectName(name); c->setMinimumHeight(130);
      cg->addWidget(c,1,0); cg->setRowStretch(1,1);
      lrow->addWidget(card,3); return c; };
    mixChart=plot(tr("MIXING"),"MixChart");
    dpChart=plot(tr("ΔP GUARD"),"DpChart"); dpChart->SetReference(0.0); dpChart->SetDecades(true);
    dpChart->setToolTip(tr("log10(value / tolerance). Below the dashed line the guard is met. Its threshold is set in METHOD."));
  }
  tabs->addTab(algoPage,tr("Algorithm"));

  // ESTABILIDAD: solo lectura, se elige en MÉTODO
  {
    QWidget *page=new QWidget(tabs); QVBoxLayout *col=new QVBoxLayout(page); col->setContentsMargins(10,8,10,10); col->setSpacing(8);
    stabilityBand=MakeBand(col,page); stabilityBand.state->setObjectName("StabilityState");
    const auto table=[&](const char *name,const QStringList& head,int stretch){
      QTableWidget *t=new QTableWidget(0,head.size(),page); t->setObjectName(name); t->setHorizontalHeaderLabels(head);
      t->verticalHeader()->hide(); t->setEditTriggers(QAbstractItemView::NoEditTriggers);
      t->horizontalHeader()->setStretchLastSection(true);
      t->setMinimumHeight(110); t->setTextElideMode(Qt::ElideNone); col->addWidget(t,stretch); return t; };
    stabilityTable=table("StabilityTable",{tr("Cycle"),tr("E / Eh"),tr("Gradient"),tr("Negative"),tr("Lowest eigenvalues / Eh"),tr("Particle and spin"),tr("Main rotation")},3);
    qnTable=table("StabilitySteps",{tr("Cycle"),tr("Gradient"),tr("Step"),tr("Radius"),tr("Result")},2);
    tabs->addTab(page,tr("Stability"));
    ShowStability(nullptr);
  }

  // ENERGY
  QFrame *energy=Card(this);
  QGridLayout *eg=new QGridLayout(energy);
  eg->setContentsMargins(12,10,12,10);
  eg->addWidget(SectionHeader(tr("ENERGY"),energy),0,0,1,2);
  eg->addWidget(Caption(tr("E total / Eh"),energy),1,0);
  energyValue=Metric(energy,"MetricHero");
  eg->addWidget(energyValue,2,0,1,2);
  eg->addWidget(Caption(tr("Φ (the converged one) / Eh"),energy),3,0);
  energyPhi=Metric(energy);
  eg->addWidget(energyPhi,3,1,Qt::AlignRight);
  eg->setRowStretch(4,1);
  row->addWidget(energy,3);

  // CONVERGENCE
  QFrame *conv=Card(this);
  QGridLayout *cg=new QGridLayout(conv);
  cg->setContentsMargins(12,10,12,10);
  cg->addWidget(SectionHeader(tr("CONVERGENCE"),conv),0,0,1,5);
  Head(cg,1,conv);
  const struct { const char *label,*key; } crit[6]={{"ΔΦ / Eh","thermodynamic_change"},{"Residual","global_residual"},{"Block residual","block_residual"},{"ΔP guard","density_guard"},{"ADFT fit","adft_fit"},{"ADFT Min–Max","adft_minmax"}};
  const char *cin[6]={"TOLERANCE","RESIDUAL_TOLERANCE",0,"DENSITY_TOLERANCE","FIT_TOLERANCE","MINMAX_TOLERANCE"};
  QLabel *cerr1=ErrorLine(cg,11,conv);
  for (int i=0;i<6;++i)
  {
    rows[i]=MakeRow(cg,i+2,tr(crit[i].label),crit[i].key,conv,cin[i],cerr1);
  }
  row->addWidget(conv,3);

  // CHARTS: value / tolerance (below 1 meets), the energy above its minimum and, for ADFT, the Coulomb bounds
  const auto plot=[&](const QString& title,const char *name,const QString& tip,int stretch){
    QFrame *card=Card(this);
    QGridLayout *g=new QGridLayout(card);
    g->setContentsMargins(12,10,12,10);
    g->addWidget(SectionHeader(title,card),0,0);
    CycleChart *c=new CycleChart(card); c->setObjectName(name); c->setToolTip(tip); c->setMinimumHeight(130);
    g->addWidget(c,1,0); g->setRowStretch(1,1);
    row->addWidget(card,stretch); return c; };
  convergenceChart=plot(tr("CONVERGENCE · value / tolerance"),"ConvergenceChart",tr("log10(value / tolerance). Below the dashed line the criterion is met; all must be met at once. Amber: DIIS restarts."),5);
  convergenceChart->SetReference(0.0); convergenceChart->SetDecades(true);
  phiChart=plot(tr("Φ − Φmin / Eh"),"PhiChart",tr("How the energy goes down. The minimum is that of this run, not the exact one."),3);
  phiChart->SetDecades(true);
  adftBounds=plot(tr("COULOMB BOUNDS / Eh"),"AdftBounds",tr("Lower / upper bound of the fitted Coulomb energy: with the fit of the previous cycle and with the current one. They should meet."),3);
  adftBounds->SetBand(true);
  adftCard=qobject_cast<QFrame*>(adftBounds->parentWidget());
  SetTolerances(1.0,1.0,1.0,1.0,1.0,false,1.0,1.0,1.0);   // hides what is ADFT only

  // CERTIFICATION: matrix criteria (values only when MATRIX_DIAGNOSTICS CYCLE, or once the run ends) and the streak
  QFrame *cert=Card(this);
  QGridLayout *kg=new QGridLayout(cert);
  kg->setContentsMargins(12,10,12,10);
  kg->addWidget(SectionHeader(tr("CERTIFICATION"),cert),0,0,1,5);
  Head(kg,1,cert);
  const struct { const char *label,*key,*in; } kc[6]={{"Orthonormality","orthonormality","ORTHONORMALITY_TOLERANCE"},{"Idempotency","idempotency","IDEMPOTENCY_TOLERANCE"},
    {"Symmetry","symmetry","SYMMETRY_TOLERANCE"},{"Streak","SCF_STREAK","SCF_STREAK"},{"Contaminación de espín","spin_contamination","SPIN_CONTAMINATION_TOLERANCE"},{"|N−N₀| particles","particles","PARTICLE_TOLERANCE"}};
  QLabel *cerr2=ErrorLine(kg,8,cert);
  for (int i=0;i<6;++i) certRows[i]=MakeRow(kg,i+2,tr(kc[i].label),kc[i].key,cert,kc[i].in,cerr2);
  kg->setRowStretch(18,1);
  row->addWidget(cert,3);

  // METHOD SETTINGS: the SCF keys that judge nothing by themselves
  QFrame *set=Card(this);
  QVBoxLayout *setl=new QVBoxLayout(set);
  setl->setContentsMargins(12,10,12,10);
  QToolButton *open=new QToolButton(set); open->setObjectName("ScfSettingsToggle"); open->setText(tr("Method settings")); open->setCheckable(true);
  open->setArrowType(Qt::RightArrow); open->setToolButtonStyle(Qt::ToolButtonTextBesideIcon); setl->addWidget(open);
  QWidget *box=new QWidget(set); setl->addWidget(box); setl->addStretch(1); box->hide();
  connect(open,&QToolButton::toggled,box,[=](bool on){ box->setVisible(on); open->setArrowType(on?Qt::DownArrow:Qt::RightArrow); });
  QGridLayout *sg=new QGridLayout(box); sg->setContentsMargins(0,0,0,0);
  QLabel *serr=ErrorLine(sg,40,box);
  int line=0; sg->addWidget(Caption(tr("Convergence"),box),2*line++,0);
  for (int g:{0,2}) line=cells->AttachRest("SCF",g,sg,line,serr,box);
  sg->addWidget(Caption(tr("Certification"),box),2*line++,0);
  for (int g:{1,3}) line=cells->AttachRest("SCF",g,sg,line,serr,box);
  row->addWidget(set,3);

  // PERFORMANCE
  QFrame *perf=Card(this);
  QGridLayout *pg=new QGridLayout(perf);
  pg->setContentsMargins(12,10,12,10);
  pg->addWidget(SectionHeader(tr("PERFORMANCE"),perf),0,0,1,2);
  pg->addWidget(Caption(tr("Last cycle"),perf),1,0); cycleTime=Metric(perf);  pg->addWidget(cycleTime,1,1,Qt::AlignRight);
  pg->addWidget(Caption(tr("Mean"),perf),2,0);       meanTime=Metric(perf);   pg->addWidget(meanTime,2,1,Qt::AlignRight);
  pg->addWidget(Caption(tr("Cycles"),perf),3,0);     cycleCount=Metric(perf); pg->addWidget(cycleCount,3,1,Qt::AlignRight);
  pg->setRowStretch(4,1);
  row->addWidget(perf,2);

  // PROOF STREAM
  QFrame *stream=Card(this);
  QVBoxLayout *sl=new QVBoxLayout(stream);
  sl->setContentsMargins(12,10,12,10);
  sl->addWidget(SectionHeader(tr("PROOF STREAM"),stream));
  proof=new QPlainTextEdit(stream);
  proof->setObjectName("ProofStream");
  proof->setReadOnly(true);
  proof->setMaximumBlockCount(4000);
  proof->setLineWrapMode(QPlainTextEdit::NoWrap);
  proof->setFrameShape(QFrame::NoFrame);
  sl->addWidget(proof);
  row->addWidget(stream,5);

  // OPT page
  QWidget *optPage=new QWidget(tabs);
  QVBoxLayout *optCol=new QVBoxLayout(optPage);
  optCol->setContentsMargins(10,8,10,10); optCol->setSpacing(8);
  optBand=MakeBand(optCol,optPage);
  Reflow *orow=new Reflow; orow->Fill();
  orow->setSpacing(10);
  optCol->addLayout(orow,1);
  QFrame *oe=Card(optPage);
  QGridLayout *og=new QGridLayout(oe);
  og->setContentsMargins(12,10,12,10);
  og->addWidget(SectionHeader(tr("OPT ENERGY"),oe),0,0,1,2);
  og->addWidget(Caption(tr("E total / Eh"),oe),1,0);
  optEnergyValue=Metric(oe,"MetricHero"); og->addWidget(optEnergyValue,2,0,1,2);
  og->addWidget(Caption(tr("ΔE step"),oe),3,0); optDelta=Metric(oe); og->addWidget(optDelta,3,1,Qt::AlignRight);
  og->addWidget(Caption(tr("SCF of the step"),oe),4,0); optScf=Metric(oe); og->addWidget(optScf,4,1,Qt::AlignRight);
  og->setRowStretch(5,1);
  orow->addWidget(oe,3);
  QFrame *oc=Card(optPage);
  QGridLayout *ocg=new QGridLayout(oc);
  ocg->setContentsMargins(12,10,12,10);
  ocg->addWidget(SectionHeader(tr("OPT CRITERIA"),oc),0,0,1,5);
  Head(ocg,1,oc);
  const struct { const char *label,*key; } ocrit[4]={{"Max force","max_force"},{"RMS force","rms_force"},{"Max displacement","max_displacement"},{"RMS displacement","rms_displacement"}};
  const char *oin[4]={"OPT_MAX_FORCE","OPT_RMS_FORCE","OPT_MAX_DISPLACEMENT","OPT_RMS_DISPLACEMENT"};
  QLabel *operr=ErrorLine(ocg,14,oc);
  for (int i=0;i<4;++i) optRows[i]=MakeRow(ocg,i+2,tr(ocrit[i].label),ocrit[i].key,oc,oin[i],operr);
  int oline=cells->AttachRest("OPT",0,ocg,6,operr,oc);
  oline=cells->AttachRest("OPT",1,ocg,oline,operr,oc);
  ocg->addWidget(cells->Advanced("OPT",oc),2*oline,0,1,5);
  optReason=Metric(oc); optReason->setWordWrap(true); ocg->addWidget(optReason,2*oline+1,0,1,5);
  orow->addWidget(oc,4);
  QFrame *ot=Card(optPage);
  QGridLayout *otg=new QGridLayout(ot);
  otg->setContentsMargins(12,10,12,10);
  otg->addWidget(SectionHeader(tr("TRAJECTORY"),ot),0,1,1,2);
  optView=new TrajectoryView(ot); optView->setToolTip(tr("Drag to rotate")); otg->addWidget(optView,0,0,4,1);   // beside the controls: the dock is short and wide
  otg->setColumnStretch(0,2); otg->setColumnStretch(2,3); otg->setRowStretch(3,1);
  QToolButton *play=new QToolButton(ot);
  play->setCheckable(true); play->setText(QString::fromUtf8("▶"));
  play->setToolTip(tr("Play the accepted geometries")); play->setAccessibleName(tr("Play trajectory"));
  otg->addWidget(play,1,1);
  optSlider=new QSlider(Qt::Horizontal,ot); optSlider->setObjectName("OptTrajectorySlider");
  optSlider->setRange(0,0); optSlider->setAccessibleName(tr("Trajectory frame"));
  otg->addWidget(optSlider,1,2);
  optFrame=Caption(optView->Label(),ot); optFrame->setWordWrap(true); otg->addWidget(optFrame,2,1,1,2);
  QTimer *film=new QTimer(this); film->setInterval(400);
  connect(optSlider,&QSlider::valueChanged,this,[this](int i){ optView->SetFrame(i); optFrame->setText(optView->Label()); });
  connect(play,&QToolButton::toggled,this,[=](bool on){
    if (on && optSlider->value()==optSlider->maximum()) optSlider->setValue(0);   // at the end, play again from the start
    if (on) film->start(); else film->stop(); });
  connect(film,&QTimer::timeout,this,[=]{
    if (optSlider->value()<optSlider->maximum()) optSlider->setValue(optSlider->value()+1); else play->setChecked(false); });
  orow->addWidget(ot,4);
  const auto oplot=[&](const QString& title,const char *name,const QString& tip){
    QFrame *card=Card(optPage);
    QGridLayout *g=new QGridLayout(card);
    g->setContentsMargins(12,10,12,10);
    g->addWidget(SectionHeader(title,card),0,0);
    CycleChart *c=new CycleChart(card); c->setObjectName(name); c->setToolTip(tip); c->setMinimumHeight(130);
    g->addWidget(c,1,0); g->setRowStretch(1,1);
    orow->addWidget(card,3); return c; };
  optRatios=oplot(tr("CONVERGENCE · value / tolerance per step"),"OptRatios",tr("Below the line it is met. The state rules, not the chart alone."));
  optRatios->SetReference(0.0); optRatios->SetDecades(true);
  optGap=oplot(tr("E − Emin / kcal·mol⁻¹"),"OptGap",tr("How far above the best point found."));
  tabs->addTab(optPage,tr("OPT")); this->optPage=optPage;
  tabs->addTab(agv->winqm->winmd->report,"MD");

  // Angular page
  QWidget *angPage=new QWidget(tabs);
  Reflow *arow=new Reflow(angPage); arow->Fill();
  arow->setContentsMargins(10,8,10,10); arow->setSpacing(10);
  QFrame *ac=Card(angPage);
  QGridLayout *acg=new QGridLayout(ac);
  acg->setContentsMargins(12,10,12,10);
  acg->addWidget(SectionHeader(tr("ANGULAR GRID CHECK"),ac),0,0,1,5);
  acg->addWidget(Caption(tr("Stage"),ac),1,0); angStage=Metric(ac); acg->addWidget(angStage,1,1,1,4,Qt::AlignRight);
  angRows[0]=MakeRow(acg,2,tr("Grid error"),"",ac);
  angRows[1]=MakeRow(acg,3,tr("Terms passing"),"",ac);
  acg->setRowStretch(10,1);
  arow->addWidget(ac,1); arow->addWidget(new QWidget(angPage),1);   // the card keeps half the line
  tabs->addTab(angPage,tr("Angular")); this->angPage=angPage;

  // MP2 page: one evaluation, three short cards (the dock is short and wide)
  QWidget *mp2Page=new QWidget(tabs);
  Reflow *mrow=new Reflow(mp2Page); mrow->Fill();
  mrow->setContentsMargins(10,8,10,10); mrow->setSpacing(10);
  QFrame *me=Card(mp2Page);
  QGridLayout *meg=new QGridLayout(me);
  meg->setContentsMargins(12,10,12,10);
  meg->addWidget(SectionHeader(tr("MP2 ENERGY"),me),0,0,1,2);
  meg->addWidget(Caption(tr("E(MP2) / Eh"),me),1,0);
  mp2Energy=Metric(me,"MetricHero"); meg->addWidget(mp2Energy,2,0,1,2);
  meg->addWidget(Caption(tr("E correlation"),me),3,0); mp2Correlation=Metric(me); meg->addWidget(mp2Correlation,3,1,Qt::AlignRight);
  mp2Status=Metric(me); mp2Status->setWordWrap(true); meg->addWidget(mp2Status,4,0,1,2);
  meg->setRowStretch(5,1);
  mrow->addWidget(me,3);
  const struct { const char *title; struct { const char *label,*key; } row[3]; } mcards[2]={
    {"MP2 PERTURBATIVE",{{"Min |denominator|","mp2_denominator_warning"},{"Max |amplitude|","mp2_amplitude_warning"},{"Small / zero denominators","mp2_denominator_zero"}}},
    {"MP2 AUDIT",{{"Contaminación de espín","mp2_spin"},{"Sector-sum error","mp2_sector_sum"},{"HF stability","mp2_stability"}}}};
  const char *min2[6]={"MP2_DENOMINATOR_WARNING","MP2_AMPLITUDE_WARNING","MP2_DENOMINATOR_ZERO","MP2_SPIN_TOLERANCE","MP2_SECTOR_SUM_TOLERANCE",0};
  for (int c=0;c<2;++c)
  {
    QFrame *card=Card(mp2Page);
    QGridLayout *g=new QGridLayout(card);
    g->setContentsMargins(12,10,12,10);
    g->addWidget(SectionHeader(tr(mcards[c].title),card),0,0,1,5);
    Head(g,1,card);
    QLabel *merr=ErrorLine(g,8,card);
    for (int i=0;i<3;++i) mp2Rows[3*c+i]=MakeRow(g,i+2,tr(mcards[c].row[i].label),mcards[c].row[i].key,card,min2[3*c+i],merr);
    if (c==1) cells->AttachRest("MP2",1,g,5,merr,card);   // what has no value of its own: thresholds only
    g->setRowStretch(18,1);
    mrow->addWidget(card,4);
  }
  tabs->addTab(mp2Page,tr("MP2")); this->mp2Page=mp2Page;

  // G1PP page: the stages of a propagator run and its tables, live from the G1PP page of Properties or from an .agvchk
  QWidget *g1Page=new QWidget(tabs);
  QVBoxLayout *gcol=new QVBoxLayout(g1Page);
  gcol->setContentsMargins(10,8,10,10); gcol->setSpacing(6);
  QHBoxLayout *gbar=new QHBoxLayout;
  for (QLabel*& l:g1Stage) { l=new QLabel(g1Page); l->setObjectName("G1Stage"); gbar->addWidget(l); }
  gbar->addStretch(1);
  gcol->addLayout(gbar);
  Reflow *grow=new Reflow; grow->Fill();
  grow->setSpacing(10);
  gcol->addLayout(grow,1);
  StageBar(-1);
  QFrame *gs=Card(g1Page);
  QGridLayout *gsg=new QGridLayout(gs);
  gsg->setContentsMargins(12,10,12,10);
  gsg->addWidget(SectionHeader(tr("POLE SPECTRUM"),gs),0,0);
  g1Source=Caption(tr("No propagator results loaded"),gs); gsg->addWidget(g1Source,0,1,Qt::AlignRight);   // on the header line: the dock is short and wide
  g1Spectrum=new PoleSpectrum(gs); g1Spectrum->setToolTip(tr("Pole energy (eV) across, pole strength up, one colour per route"));
  gsg->addWidget(g1Spectrum,1,0,1,2);
  gsg->setColumnStretch(1,1); gsg->setRowStretch(1,1);
  grow->addWidget(gs,4);
  QFrame *gc=Card(g1Page);
  QGridLayout *gcg=new QGridLayout(gc);
  gcg->setContentsMargins(12,10,12,10);
  gcg->addWidget(SectionHeader(tr("G1PP CERTIFICATION"),gc),0,0,1,5);
  Head(gcg,1,gc);
  QLabel *gerr=ErrorLine(gcg,12,gc);
  g1Rows[0]=MakeRow(gcg,2,tr("Routes certified"),"propagator_route_status",gc);
  g1Rows[1]=MakeRow(gcg,3,tr("Active-space shift"),"propagator_active_space",gc,"ACTIVE_SPACE_SHIFT_TOL",gerr);
  cells->AttachRest("PROPAGATOR",1,gcg,4,gerr,gc);
  gcg->addWidget(Caption(tr("log |Δω| per added orbital"),gc),20,0,1,5);
  g1Line=new Sparkline(Tone::proton,gc); g1Line->setToolTip(tr("Largest pole shift between consecutive active spaces, logarithmic; dashed: tolerance"));
  gcg->addWidget(g1Line,22,0,1,5);
  gcg->setRowStretch(22,1);
  grow->addWidget(gc,4);
  QFrame *gt=Card(g1Page);
  QVBoxLayout *gtl=new QVBoxLayout(gt);
  gtl->setContentsMargins(12,10,12,10);
  gtl->addWidget(SectionHeader(tr("POLES"),gt));
  g1Table=new QTableWidget(0,7,gt); g1Table->setObjectName("G1PoleTable");
  g1Table->setHorizontalHeaderLabels({tr("Route"),tr("Pole"),tr("ω / Eh"),tr("ω / eV"),tr("Strength"),tr("Character"),tr("Active space")});
  g1Table->verticalHeader()->hide(); g1Table->horizontalHeader()->setStretchLastSection(true);
  g1Table->setSelectionBehavior(QAbstractItemView::SelectRows); g1Table->setEditTriggers(QAbstractItemView::NoEditTriggers);
  gtl->addWidget(g1Table,1);
  grow->addWidget(gt,6);
  tabs->addTab(g1Page,tr("G1PP")); this->g1Page=g1Page;
  cells->Refresh();
  ScfBand(false);
  SetBand(optBand,CRIT_NOT_RUN,tr("– No run"),QString());
  connect(g1Table,&QTableWidget::currentCellChanged,this,[this](int row){
    QTableWidgetItem *it=g1Table->item(row,0); g1Spectrum->Select(it?it->data(Qt::UserRole).toInt():-1); });
}

TelemetryPanel::CritRow TelemetryPanel::MakeRow(QGridLayout *g,int line,const QString& label,const char *key,QWidget *parent,const char *input,QLabel *error)
{
  CritRow r;
  r.name=Caption(label,parent); r.value=Metric(parent); r.value->setProperty("key",QString(key));
  r.badge=new QPushButton(tr(StateText(CRIT_NOT_RUN)),parent);
  r.badge->setObjectName("StateBadge");
  r.badge->setProperty("state",int(CRIT_NOT_RUN));
  r.badge->setProperty("key",QString(key));
  r.badge->setProperty("reason",tr("Not run yet."));
  QPushButton *b=r.badge; QLabel *n=r.name;
  connect(b,&QPushButton::clicked,this,[this,b,n]{
    const QString key=b->property("key").toString();
    QMessageBox::information(this,n->text()+" · "+b->text(),
      b->property("reason").toString()+(key.isEmpty()?QString():"\n\n"+tr("Threshold key: %1").arg(key)));});
  r.name->setWordWrap(true);
  g->addWidget(r.name,2*line,0); g->addWidget(r.value,2*line,1,Qt::AlignRight); g->addWidget(r.badge,2*line,4);
  if (input) cells->Attach(g,line,input,r.name,error,parent);
  return r;
}

TelemetryPanel::Band TelemetryPanel::MakeBand(QVBoxLayout *col,QWidget *parent)
{
  Band b;
  QFrame *f=Card(parent);
  QHBoxLayout *h=new QHBoxLayout(f); h->setContentsMargins(12,6,12,6); h->setSpacing(14);
  b.state=new QLabel(f); b.state->setObjectName("BandState");
  b.why=new QLabel(f); b.why->setObjectName("MetricCaption"); b.why->setWordWrap(true);
  h->addWidget(b.state); h->addWidget(b.why,1);
  col->addWidget(f);
  return b;
}

void TelemetryPanel::SetBand(Band& b,int state,const QString& text,const QString& why)
{
  b.state->setText(text); b.state->setProperty("state",state); b.why->setText(why); Repolish(b.state);
}

void TelemetryPanel::ScfBand(bool active)
{
  if (!last)
  {
    SetBand(scfBand,CRIT_NOT_RUN,active?tr("… Iterating"):tr("– No run"),tr("Thresholds are set in METHOD and used in the next run."));
    return;
  }
  const QString charge=tr("Total system charge: %1").arg(totalCharge);
  if (last->converged) SetBand(scfBand,CRIT_CERTIFIED,tr("✓ SCF certified"),tr("Cycle %1 · every criterion met for %2 cycles in a row").arg(last->cycle).arg(last->streak)+QString::fromUtf8(" · ")+charge);
  else if (last->failed) SetBand(scfBand,CRIT_NOT_CERTIFIED,tr("✕ SCF failed"),last->failure_reason+QString::fromUtf8(" · ")+charge);
  else if (active) SetBand(scfBand,CRIT_PARTIAL,tr("… Iterating · cycle %1").arg(last->cycle),tr("Thresholds are locked until the task ends.")+QString::fromUtf8(" · ")+charge);
  else SetBand(scfBand,CRIT_NOT_CERTIFIED,tr("■ Stopped"),tr("Halted at cycle %1 without meeting the criteria.").arg(last->cycle)+QString::fromUtf8(" · ")+charge);
}

void TelemetryPanel::AddFrames(QWidget *w)
{ frameCol->addWidget(w); }
void TelemetryPanel::AddPage(QWidget *page,const QString& title) { tabs->addTab(page,title); }

// columnas de scf_stability; la ultima es la segunda diferencia
static void FillStability(QTableWidget *t,const QString& text,const vector<int>& columns)
{
  const QStringList lines=text.split('\n',Qt::SkipEmptyParts);
  t->setRowCount(lines.size());
  for (int r=0;r<lines.size();r++)
  {
    QStringList cell(QString{}); bool quoted=false;
    for (const QChar c:lines[r])
      if (c=='"') quoted=!quoted;
      else if (c==',' && !quoted) cell<<QString();
      else cell.last()+=c;
    for (int k=0;k<(int)columns.size();k++)
    {
      const QString raw=cell.value(columns[k]); bool number=false; const double x=raw.toDouble(&number);
      t->setItem(r,k,new QTableWidgetItem(number ? QString::number(x,'g',8) : raw));
      t->item(r,k)->setToolTip(raw);
    }
  }
  t->resizeColumnsToContents(); t->scrollToBottom();
}

void TelemetryPanel::ShowStability(const SCFSnapshot* s)
{
  const QString state=s ? s->stability_state : QString();
  if (state=="STABLE") SetBand(stabilityBand,CRIT_CERTIFIED,tr("✓ STABLE"),tr("No lower solution found nearby; this does not prove the global minimum."));
  else if (state=="UNSTABLE") SetBand(stabilityBand,CRIT_NOT_CERTIFIED,tr("✕ UNSTABLE"),tr("There is a solution with lower energy."));
  else if (state=="INCONCLUSIVE") SetBand(stabilityBand,CRIT_PARTIAL,tr("! INCONCLUSIVE"),tr("The lowest eigenvalue did not converge."));
  else SetBand(stabilityBand,CRIT_NOT_RUN,tr("– Not evaluated"),tr("Choose a stability option in METHOD. It is never read as stable."));
  FillStability(stabilityTable,s ? s->stability_table : QString(),{0,1,2,3,5,6,7});
  FillStability(qnTable,s ? s->qn_table : QString(),{0,1,2,3,4});
}

void TelemetryPanel::SetTolerances(double e,double r,double d,double fit,double minmax,bool adft,double orth,double idem,double sym,int charge)
{
  totalCharge=charge; adftRun=adft;
  tolO=std::max(1e-300,orth); tolI=std::max(1e-300,idem); tolS=std::max(1e-300,sym);
  tolE=std::max(1e-300,e); tolR=std::max(1e-300,r); tolD=std::max(1e-300,d);
  tolF=std::max(1e-300,fit); tolM=std::max(1e-300,minmax);
  for (int i=4;i<6;++i) for (QWidget *w:{(QWidget*)rows[i].name,(QWidget*)rows[i].value,(QWidget*)rows[i].badge}) w->setEnabled(adft);   // dimmed when the run is not ADFT
  adftCard->setVisible(adft);
  RedrawConvergence();
}

// Mid-run an unmet criterion is PARTIAL (still iterating); once the run halts it is NOT CERTIFIED.
void TelemetryPanel::SetRow(CritRow& r,double value,double tolerance,bool halted)
{
  const bool met=std::fabs(value)<=tolerance;
  const CritState s=met?CRIT_CERTIFIED:(halted?CRIT_NOT_CERTIFIED:CRIT_PARTIAL);
  r.value->setText(QString::number(value,'e',2));
  r.value->setProperty("grade",met?"met":"pending");
  r.badge->setText(tr(StateText(s)));
  r.badge->setProperty("state",int(s));
  r.badge->setProperty("reason",tr("Value %1 %2 threshold %3.%4").arg(value,0,'e',2).arg(met?"≤":">").arg(tolerance,0,'e',2)
      .arg(met?QString():(halted?tr(" The run halted without meeting it."):tr(" Still iterating."))));
  Repolish(r.value); Repolish(r.badge);
}

void TelemetryPanel::SetScfRows(const SCFSnapshot& s,bool halted)
{
  const double v[6]={s.energy_error,s.residual_error,s.block_residual,s.density_error,s.fit_error,s.minmax_error};
  const double t[6]={tolE,tolR,tolR,tolD,tolF,tolM};
  for (int i=0;i<(s.has_adft?6:4);++i) SetRow(rows[i],v[i],t[i],halted);
  const CritState unmet=halted?CRIT_NOT_CERTIFIED:CRIT_PARTIAL;
  if (s.cycle<=2) SetState(rows[0],rows[0].value->text(),unmet,tr("The engine does not judge the energy change before cycle 3."));
  if (s.has_adft && s.minmax_error<-1.0e-10) SetState(rows[5],rows[5].value->text(),unmet,tr("Negative Min–Max gap: the lower bound exceeds the upper one."));
}

void TelemetryPanel::SetState(CritRow& r,const QString& value,CritState s,const QString& reason)
{
  r.value->setText(value);
  r.value->setProperty("grade",s==CRIT_CERTIFIED||s==CRIT_INFO?"met":"pending");
  r.badge->setText(tr(StateText(s))); r.badge->setProperty("state",int(s)); r.badge->setProperty("reason",reason);
  Repolish(r.value); Repolish(r.badge);
}

void TelemetryPanel::Log(const QString& tag,const QString& text)
{
  const int cycle=last?last->cycle:0;
  proof->appendPlainText(QString("%1 [%2] %3").arg(cycle,4,10,QChar('0')).arg(tag,-4).arg(text));
}

void TelemetryPanel::OnSnapshot(SCFSnapshotPtr s)
{
  if (!s) return;
  last=s;
  ShowStability(s.get());
  energies.push_back(s->energy);
  phis.push_back(s->phi);
  errors[0].push_back(s->energy_error);
  errors[1].push_back(s->residual_error);
  errors[2].push_back(s->density_error);
  errors[3].push_back(s->fit_error);
  errors[4].push_back(s->minmax_error);
  errors[5].push_back(s->block_residual);
  boundLow.push_back(s->minmax_lower); boundHigh.push_back(s->minmax_upper);
  seconds.push_back(s->cycle_seconds);

  energyValue->setText(QString::number(s->energy,'f',10));
  energyPhi->setText(QString::number(s->phi,'f',10));
  SetScfRows(*s,false);
  SetCert(*s,false);
  cycleTime->setText(QString("%1 s").arg(s->cycle_seconds,0,'f',3));
  double mean=0.0; for (double t:seconds) mean+=t;
  meanTime->setText(QString("%1 s").arg(mean/seconds.size(),0,'f',3));
  cycleCount->setText(QString::number(s->cycle));

  ScfBand(true);
  RedrawConvergence();
  ShowAlgorithm(*s);

  QString line=QString("E=%1  dE=%2  R=%3  dP=%4  %5s")
      .arg(s->energy,0,'f',10).arg(s->energy_error,0,'e',2)
      .arg(s->residual_error,0,'e',2).arg(s->density_error,0,'e',2)
      .arg(s->cycle_seconds,0,'f',2);
  if (s->has_adft) line+=QString("  Fit=%1  M=%2").arg(s->fit_error,0,'e',2).arg(s->minmax_error,0,'e',2);
  Log("SCF",line);
}

void TelemetryPanel::RedrawConvergence()
{
  const auto relative=[](const std::vector<double>& e,double tol){   // an exact zero is drawn at the floor
    std::vector<double> y; for (double v:e) y.push_back(std::log10(std::max(1e-16,std::fabs(v)/tol))); return y; };
  std::vector<double> dphi=relative(errors[0],tolE);
  if (!dphi.empty()) dphi[0]=std::numeric_limits<double>::quiet_NaN();   // cycle 1 has no previous energy
  std::vector<CycleChart::Series> all={{"accent","ΔΦ",dphi},{"proton",tr("Residual"),relative(errors[1],tolR)}};
  if (adftRun) { all.push_back({"green",tr("fit RMS"),relative(errors[3],tolF)}); all.push_back({"amber",tr("Min–Max gap"),relative(errors[4],tolM)}); }
  convergenceChart->Set(all);
  double lowest=0.0; for (size_t i=0;i<phis.size();++i) lowest=i?std::min(lowest,phis[i]):phis[i];
  std::vector<double> gap; for (double v:phis) gap.push_back(std::log10(std::max(1e-10,v-lowest)));   // el minimo se dibuja en el piso
  phiChart->Set({{"accent","Φ − Φmin",gap}});
  adftBounds->Set({{"proton",tr("previous fit"),boundLow},{"green",tr("current fit"),boundHigh}});
}

// Rows without data are not shown: nothing here is invented.
void TelemetryPanel::ShowAlgorithm(const SCFSnapshot& s)
{
  if (s.diis_reset) resets.push_back(energies.size()-1);
  mixes.push_back(s.mixing<0.0?std::numeric_limits<double>::quiet_NaN():s.mixing);
  const auto set=[this](int i,bool on,const QString& text){ algoRows[i].name->setVisible(on); algoRows[i].now->setVisible(on); algoRows[i].worry->setVisible(on); algoRows[i].now->setText(text); };
  set(0,s.diis,resets.empty()?tr("no restarts"):tr("%1 restarts · last cycle %2").arg(resets.size()).arg(resets.back()+1));
  set(1,s.mixing>=0.0,tr("%1 (start %2)").arg(s.mixing,0,'f',3).arg(s.mixing_start,0,'g',3));
  set(2,s.screened>=0.0,tr("threshold %1 · %2 % skipped").arg(s.screening_tolerance,0,'e',0).arg(s.screened,0,'f',1));
  set(3,true,tr("%1 · guard %2").arg(s.density_error,0,'e',2).arg(tolD,0,'g',3));
  double mean=0.0; for (double t:seconds) mean+=t;
  set(4,true,tr("%1 s · mean %2 s").arg(s.cycle_seconds,0,'f',3).arg(mean/seconds.size(),0,'f',3));
  set(5,s.roks_shift_cycle>=0,s.roks_shift_cycle?tr("active since cycle %1 (0.2 Eh)").arg(s.roks_shift_cycle):tr("not active"));
  std::vector<double> dp; for (double v:errors[2]) dp.push_back(std::log10(std::max(1e-16,v/tolD)));
  mixChart->SetMarks(resets); mixChart->Set({{"accent",tr("Mixing"),mixes}});
  dpChart->SetMarks(resets); dpChart->Set({{"proton","ΔP RMS",dp}});
  convergenceChart->SetMarks(resets);
}

void TelemetryPanel::OnRunState(bool on)
{
  running=on;
  if (on) { cells->MarkUsed(); Log("RUN","start"); ScfBand(true); return; }
  ScfBand(false);
  if (!last) { Log("RUN","stopped before the first cycle"); return; }
  if (!last->converged)
  {
    SetScfRows(*last,true);
    SetCert(*last,true);
  }
  if (last->converged) Log("OK","converged · certified by SCF criteria");
  else if (last->failed) Log("FAIL",last->failure_reason);
  else Log("RUN","halted · state is provisional");
}

void TelemetryPanel::Clear()
{
  energies.clear(); phis.clear(); seconds.clear(); last.reset();
  ShowStability(nullptr);
  cells->ForgetUsed(); ScfBand(false);
  resets.clear(); mixes.clear(); convergenceChart->SetMarks(resets); mixChart->SetMarks(resets); dpChart->SetMarks(resets); mixChart->Set({}); dpChart->Set({});
  for (AlgoRow& r:algoRows) r.now->setText(QString::fromUtf8("—"));
  for (auto& e:errors) e.clear();
  boundLow.clear(); boundHigh.clear(); RedrawConvergence();
  for (CritRow& r:rows) ResetRow(r);
  for (CritRow& r:certRows) ResetRow(r);
  for (QLabel *l:{energyValue,energyPhi,cycleTime,meanTime,cycleCount})
  { l->setText(QString::fromUtf8("—")); l->setProperty("grade",QVariant()); Repolish(l); }
  proof->appendPlainText(QString("---- [RST ] history cleared"));
}

void TelemetryPanel::ResetRow(CritRow& r)
{
  r.value->setText(QString::fromUtf8("—")); r.value->setProperty("grade",QVariant()); Repolish(r.value);
  r.badge->setText(tr(StateText(CRIT_NOT_RUN))); r.badge->setProperty("state",int(CRIT_NOT_RUN));
  r.badge->setProperty("reason",tr("Not run yet.")); Repolish(r.badge);
}

QList<TelemetryPanel::Alert> TelemetryPanel::Alerts() const
{
  QList<Alert> out;
  // One alert per group: red if a row is NOT CERTIFIED; amber rows count only where PARTIAL is the warning itself.
  const auto add=[&](const QString& text,int tab,std::initializer_list<const CritRow*> group,bool amber){
    Alert a{CRIT_INFO,text,QString(),tab};
    for (const CritRow *r:group)
    {
      const int s=r->badge->property("state").toInt();
      if (s!=CRIT_NOT_CERTIFIED && !(amber && s==CRIT_PARTIAL)) continue;
      a.state=s==CRIT_NOT_CERTIFIED||a.state==CRIT_NOT_CERTIFIED?CRIT_NOT_CERTIFIED:CRIT_PARTIAL;
      a.reason+=(a.reason.isEmpty()?"":"\n")+r->name->text()+": "+r->badge->property("reason").toString();
    }
    if (a.state!=CRIT_INFO) out << a;
  };
  add(tr("SCF not converged (%1 cycles)").arg(last?last->cycle:0),0,{&rows[0],&rows[1],&rows[2],&rows[3],&rows[4],&rows[5],&certRows[0],&certRows[1],&certRows[2],&certRows[3]},false);
  add(tr("Contaminación de espín %1 (SCF)").arg(certRows[4].value->text()),0,{&certRows[4]},true);
  add(tr("OPT not converged (geometry of step %1)").arg(optEnergies.size()),tabs->indexOf(optPage),{&optRows[0],&optRows[1],&optRows[2],&optRows[3]},false);
  add(tr("Angular terms outside the grid (%1 pass)").arg(angRows[1].value->text()),tabs->indexOf(angPage),{&angRows[0],&angRows[1]},false);
  add(tr("MP2 not certified"),tabs->indexOf(mp2Page),{&mp2Rows[0],&mp2Rows[1],&mp2Rows[2],&mp2Rows[4],&mp2Rows[5]},true);
  add(tr("Contaminación de espín %1 (referencia MP2)").arg(mp2Rows[3].value->text()),tabs->indexOf(mp2Page),{&mp2Rows[3]},true);
  add(tr("G1PP not certified (routes %1)").arg(g1Rows[0].value->text()),tabs->indexOf(g1Page),{&g1Rows[0],&g1Rows[1]},true);
  return out;
}

// Matrix errors arrive per cycle with MATRIX_DIAGNOSTICS CYCLE, otherwise only with the final snapshot (-1 = not evaluated).
void TelemetryPanel::SetCert(const SCFSnapshot& s,bool halted)
{
  const double v[3]={s.orth_error,s.idem_error,s.sym_error},t[3]={tolO,tolI,tolS};
  for (int i=0;i<3;++i)
  {
    if (v[i]>=0.0) { SetRow(certRows[i],v[i],t[i],halted); continue; }
    ResetRow(certRows[i]);
    certRows[i].badge->setProperty("reason",tr("Not evaluated: with MATRIX_DIAGNOSTICS FINAL the value appears when the run ends (idempotency does not apply to thermal electrons)."));
  }
  CritRow& k=certRows[3];
  const bool met=s.streak>=s.streak_required;
  const CritState st=met?CRIT_CERTIFIED:(halted?CRIT_NOT_CERTIFIED:CRIT_PARTIAL);
  k.value->setText(QString("%1 / %2").arg(s.streak).arg(s.streak_required));
  k.value->setProperty("grade",met?"met":"pending");
  k.badge->setText(tr(StateText(st))); k.badge->setProperty("state",int(st));
  k.badge->setProperty("reason",tr("%1 consecutive passing cycles of the %2 required.").arg(s.streak).arg(s.streak_required));
  Repolish(k.value); Repolish(k.badge);
  if (s.particle_error>=0.0) SetRow(certRows[5],s.particle_error,s.particle_tolerance,halted);
  CritRow& c=certRows[4];   // informative like the scf_criteria row: contamination warns (PARTIAL), it never fails
  if (s.spin_contamination<0.0) { ResetRow(c); c.badge->setProperty("reason",tr("Evaluated when the SCF converges.")); }
  else SetState(c,QString::number(s.spin_contamination,'e',2),s.spin_contamination<=s.spin_tolerance?CRIT_INFO:CRIT_PARTIAL,
    tr("Contaminación de espín = mayor |⟨S²⟩ − S(S+1)| entre las especies; tolerancia %1.\n%2").arg(s.spin_tolerance,0,'e',2).arg(s.spin_detail));
}

void TelemetryPanel::OnMP2(const MP2Snapshot& s)
{
  if (!s.done)
  {
    tabs->setCurrentWidget(mp2Page);
    for (CritRow& r:mp2Rows) ResetRow(r);
    mp2Energy->setText(QString::fromUtf8("—")); mp2Correlation->setText(QString::fromUtf8("—")); mp2Status->setText(tr("running"));
    return;
  }
  const auto sci=[](double v){ return QString::number(v,'e',2); };
  mp2Energy->setText(s.completed?QString::number(s.energy,'f',10):QString::fromUtf8("—"));
  mp2Correlation->setText(s.completed?QString::number(s.correlation,'f',10):QString::fromUtf8("—"));
  mp2Status->setText(s.cancelled?tr("cancelled"):s.status);
  if (s.min_denominator>=0.0)   // no excitation was evaluated otherwise: the rows stay NOT RUN
  {
    SetState(mp2Rows[0],sci(s.min_denominator),s.min_denominator>=s.tol_denominator?CRIT_CERTIFIED:CRIT_PARTIAL,
      tr("Smallest |denominator| %1 Eh against the warning level %2 Eh.").arg(sci(s.min_denominator),sci(s.tol_denominator)));
    SetState(mp2Rows[1],sci(s.max_amplitude),s.max_amplitude<s.tol_amplitude?CRIT_CERTIFIED:(s.max_amplitude<s.tol_nonperturbative?CRIT_PARTIAL:CRIT_NOT_CERTIFIED),
      tr("Largest |amplitude| %1: warning from %2, non-perturbative from %3.").arg(sci(s.max_amplitude),sci(s.tol_amplitude),sci(s.tol_nonperturbative)));
    SetState(mp2Rows[2],QString("%1 / %2").arg(s.below_warning).arg(s.zero),s.zero?CRIT_NOT_CERTIFIED:(s.below_warning?CRIT_PARTIAL:CRIT_CERTIFIED),
      tr("%1 denominators under the warning level, %2 treated as zero.").arg(s.below_warning).arg(s.zero));
  }
  if (s.spin_contamination>=0.0)
    SetState(mp2Rows[3],sci(s.spin_contamination),s.spin_contamination<=s.tol_spin?CRIT_CERTIFIED:CRIT_PARTIAL,
      tr("Contaminación de espín de la referencia HF = |⟨S²⟩ − S(S+1)| = %1; tolerancia %2.").arg(sci(s.spin_contamination),sci(s.tol_spin)));
  if (s.sector_sum_error>=0.0 || !s.audit_pass)   // graded by the batch audit verdict, which also covers the pair sum, the counting and a NaN sector
    SetState(mp2Rows[4],s.sector_sum_error>=0.0?sci(s.sector_sum_error):QString("nan"),s.audit_pass?CRIT_CERTIFIED:CRIT_NOT_CERTIFIED,
      tr("Largest sector-sum error %1 against %2. The internal audit (sector sum, pair sum, counting) %3.").arg(sci(s.sector_sum_error),sci(s.tol_sector_sum),s.audit_pass?tr("passed"):tr("failed")));
  if (!s.stability.isEmpty())   // the orbital Hessian is not implemented: PARTIAL with the reason, never a failure
    SetState(mp2Rows[5],s.stability.contains("NOT_AVAILABLE")?tr("not available"):s.stability,CRIT_PARTIAL,
      tr("HF stability: %1. A gap is not an orbital-Hessian eigenvalue; no stability certification is claimed.").arg(s.stability));
  Log("MP2",QString("%1  E=%2  %3").arg(s.status).arg(s.energy,0,'f',10).arg(s.certified?"CERTIFIED":"NOT_CERTIFIED"));
}

namespace
{
// Plain comma CSV with a header, as the batch writers emit (no quoted fields).
QList<QHash<QString,QString> > ReadCsv(const QString& text)
{
  QList<QHash<QString,QString> > rows;
  const QStringList lines=text.split('\n');
  const QStringList head=lines[0].split(',');
  for (int l=1;l<lines.size();++l)
  {
    const QStringList cell=lines[l].split(',');
    if (cell.size()<head.size()) continue;   // a line cut short
    QHash<QString,QString> row;
    for (int i=0;i<head.size();++i) row[head[i]]=cell[i];
    rows.append(row);
  }
  return rows;
}

// A table cell that shows fixed decimals and still sorts by value.
struct NumberItem : QTableWidgetItem
{
  using QTableWidgetItem::QTableWidgetItem;
  bool operator<(const QTableWidgetItem& o) const override { return data(Qt::UserRole+1).toDouble()<o.data(Qt::UserRole+1).toDouble(); }
};
}

static QString ReadText(const QString& path)
{
  QFile f(path);
  return f.open(QIODevice::ReadOnly|QIODevice::Text)?QString::fromUtf8(f.readAll()):QString();
}

void TelemetryPanel::ShowPropagator(const QString& base,const QString& status)
{
  QString run;   // overall status of the run: it caps every route, as in the batch proton-affinity table (DeltaSCF.cpp)
  for (const QString& l:ReadText(base+"_propagator_summary.txt").split('\n')) if (l.startsWith("CERTIFICATION: ")) run=l.mid(15).trimmed();
  if (FillPropagator(QFileInfo(base).fileName(),ReadText(base+"_propagator_poles.csv"),ReadText(base+"_propagator_certification.csv"),
                     ReadText(base+"_propagator_active_space.csv"),run,false)) tabs->setCurrentWidget(g1Page);
  else g1Source->setText(status.isEmpty()?tr("No pole table at %1").arg(base):QString("G1PP: %1").arg(status));
}

void TelemetryPanel::StageBar(int current,const QString& detail)
{
  static const char* names[5]={"MODEL","FCI_SECTOR","SUM_RULES","ETA_SCAN","ACTIVE_SPACE"};
  for (int i=0;i<5;++i)
  {
    const bool off=!g1Plan.isEmpty() && !g1Plan.contains(names[i]);
    g1Stage[i]->setText(i==current && !off?detail:QString(names[i]));
    g1Stage[i]->setProperty("stage",off?"off":(i==current?"current":(i<current?"done":"pending")));
    Repolish(g1Stage[i]);
  }
}

void TelemetryPanel::OnPropagator(const QString& event,const QString& a,const QString& b)
{
  static const QStringList names={"MODEL","FCI_SECTOR","SUM_RULES","ETA_SCAN","ACTIVE_SPACE"};
  if (event=="start")   // the earlier result goes: what the tab shows is this run
  {
    g1Plan=a.split(' '); g1Poles.clear(); g1Space.clear();
    FillPropagator(QString(),QString(),QString(),QString(),QString(),true);
    g1Source->setText(tr("G1PP running")); StageBar(-1); tabs->setCurrentWidget(g1Page);
  }
  else if (event=="stage") StageBar(names.indexOf(a.section(' ',0,0)),a);
  else if (event=="partial")
  {
    (a=="poles"?g1Poles:g1Space)=b;
    FillPropagator(tr("running"),g1Poles,QString(),g1Space,QString(),true);
  }
  else if (event=="finished") { ShowPropagator(a,b); StageBar(g1Table->rowCount()?5:-1); }   // cancelled or failed: nothing stays
}

void TelemetryPanel::ShowPropagatorArchive(const RunArchive& ar)
{
  int last=-1,before=-1;   // the pole tables of the last run and of the one before it
  for (size_t i=0;i<ar.blocks.size();++i) if (ar.blocks[i].name=="propagator_poles") { before=last; last=int(i); }
  if (last<0) return;
  QString cert,space;   // a run archives certification, poles, active space, in that order
  for (int i=before+1;i<int(ar.blocks.size());++i)
  {
    if (i<last && ar.blocks[i].name=="propagator_certification") cert=QString::fromStdString(ar.blocks[i].text);
    if (i>last && ar.blocks[i].name=="propagator_active_space") space=QString::fromStdString(ar.blocks[i].text);
  }
  const auto run=ar.settings.find("propagator_status");
  g1Plan.clear(); StageBar(-1);   // the archive does not say which stages ran
  FillPropagator(".agvchk",QString::fromStdString(ar.blocks[last].text),cert,space,run==ar.settings.end()?tr("not stored in this .agvchk"):QString::fromStdString(run->second),false);   // older archives: routes are capped at PARTIAL
}

// Draws the three tables (CSV text as batch writes it). live: mid-run, routes are not graded and nothing is logged. False: no poles.
bool TelemetryPanel::FillPropagator(const QString& name,const QString& polesCsv,const QString& certCsv,const QString& spaceCsv,const QString& run,bool live)
{
  const QList<QHash<QString,QString> > poles=ReadCsv(polesCsv),cert=live?QList<QHash<QString,QString> >():ReadCsv(certCsv),space=ReadCsv(spaceCsv);
  QStringList routes;   // in file order: the colour index of a route
  std::vector<PoleSpectrum::Pole> bars;
  double lo=0.0,hi=0.0;
  bool ranged=false,broken=false;
  g1Table->setSortingEnabled(false); g1Table->setCurrentItem(0); g1Table->clearContents(); g1Table->setRowCount(poles.size());   // no row of the previous run stays current
  for (int i=0;i<poles.size();++i)
  {
    const QHash<QString,QString>& r=poles[i];
    if (!routes.contains(r.value("route"))) routes.append(r.value("route"));
    const double eh=r.value("energy_hartree").toDouble(),ev=HartreeToeV(eh);
    const double strength=r.value("residue").toDouble();
    const bool finite=std::isfinite(eh);   // a non-finite pole stays in the table, sorts last and draws no bar
    if (finite) { lo=ranged?std::min(lo,ev):ev; hi=ranged?std::max(hi,ev):ev; ranged=true; }
    else broken=true;
    bars.push_back({ev,strength,int(routes.indexOf(r.value("route")))});
    const QString text[7]={r.value("route"),r.value("pole"),QString::number(eh,'f',10),QString::number(ev,'f',6),QString::number(strength,'f',6),
                           r.value("character"),r.value("active_space")};
    const double last=std::numeric_limits<double>::max();
    const double number[7]={0.0,r.value("pole").toDouble(),finite?eh:last,finite?ev:last,std::isfinite(strength)?strength:last,0.0,r.value("active_space").toDouble()};
    for (int c=0;c<7;++c)
    {
      QTableWidgetItem *it=(c==0||c==5)?new QTableWidgetItem(text[c]):new NumberItem(text[c]);
      it->setData(Qt::UserRole,i); it->setData(Qt::UserRole+1,number[c]);
      g1Table->setItem(i,c,it);
    }
  }
  g1Table->setSortingEnabled(true); g1Table->sortByColumn(3,Qt::AscendingOrder);
  g1Spectrum->SetPoles(bars);
  if (!poles.isEmpty()) g1Source->setText(tr("%1 · %2 poles · %3 to %4 eV").arg(name).arg(poles.size()).arg(lo,0,'f',3).arg(hi,0,'f',3));

  int good=0; bool failed=broken; QStringList why(tr("run: %1").arg(run.isEmpty()?tr("no run status, counted as Failed"):run));
  if (broken) why << tr("a pole energy is not finite");
  for (const QHash<QString,QString>& r:cert)
  {
    const QString status=r.value("status");
    const bool bad=run=="Failed"||run.isEmpty()||status=="Failed",warn=run!="Certified"||status=="Warning";   // a run status that is not one of batch's three cannot certify
    good+=!bad&&!warn; failed=failed||bad;
    why << r.value("route")+": "+status;
  }
  if (cert.isEmpty()) ResetRow(g1Rows[0]);
  else SetState(g1Rows[0],QString("%1/%2").arg(good).arg(cert.size()),failed?CRIT_NOT_CERTIFIED:(good==cert.size()?CRIT_CERTIFIED:CRIT_PARTIAL),why.join("\n"));

  std::vector<double> curve;   // log10 of the shift against the next smaller space; an exact zero has no logarithm and is left out
  double tol=0.0;
  ResetRow(g1Rows[1]);
  for (const QHash<QString,QString>& r:space)
  {
    bool ok; const double step=r.value("step_shift_eV").toDouble(&ok);
    tol=r.value("tol_eV").toDouble();
    if (ok && step>0.0 && std::isfinite(step)) curve.push_back(std::log10(step));
    const QString status=r.value("status"),shift=r.value("max_pole_shift_eV");
    if (status!="INFO" && status!="REFERENCE")   // the one row batch grades: the space just below the full one (PASS, FAIL, FAILED, NOT_EVALUATED)
      SetState(g1Rows[1],shift.isEmpty()?status:shift+" eV",status=="NOT_EVALUATED"?CRIT_PARTIAL:ParseState(status.toStdString()),   // not graded is a warning, not a pass
        tr("Space just below the full one: %1. Largest pole shift %2 eV against %3 eV.").arg(status,shift.isEmpty()?QString::fromUtf8("—"):shift,r.value("tol_eV")));
  }
  g1Line->SetData(curve); g1Line->SetReference(tol>0.0,tol>0.0?std::log10(tol):0.0);
  if (poles.isEmpty()) return false;
  if (!live) Log("G1PP",QString("%1  poles=%2  routes certified %3/%4").arg(name).arg(poles.size()).arg(good).arg(cert.size()));
  return true;
}

void TelemetryPanel::SetLocked(bool on) { cells->SetLocked(on); }
void TelemetryPanel::ShowScf() { tabs->setCurrentIndex(0); }
void TelemetryPanel::ShowTab(int i) { tabs->setCurrentIndex(i); }

void TelemetryPanel::ResetMethods()
{
  OnOptReset();
  for (CritRow& r:angRows) ResetRow(r);
  for (CritRow& r:mp2Rows) ResetRow(r);
  for (CritRow& r:g1Rows) ResetRow(r);
}

void TelemetryPanel::OnOptReset()
{
  optEnergies.clear(); for (auto& v:optRatio) v.clear();
  optRatios->Set({}); optGap->Set({});
  SetBand(optBand,CRIT_NOT_RUN,tr("– No run"),QString());
  for (CritRow& r:optRows) { r.value->setText(QString::fromUtf8("—")); r.badge->setText(tr(StateText(CRIT_NOT_RUN))); r.badge->setProperty("state",int(CRIT_NOT_RUN)); r.badge->setProperty("reason",tr("Not run yet.")); Repolish(r.badge); }
  for (QLabel *l:{optEnergyValue,optDelta,optScf,optReason}) l->setText(QString::fromUtf8("—"));
  optView->Load(QString()); optSlider->setRange(0,0); optFrame->setText(optView->Label());
}

void TelemetryPanel::OnOptRunState(bool running)
{
  if (running) tabs->setCurrentWidget(optPage);
}

void TelemetryPanel::OnOptStep(const OptSnapshot& s)
{
  const double previous=optEnergies.empty()?s.energy:optEnergies.back();
  optEnergies.push_back(s.energy);
  optEnergyValue->setText(QString::number(s.energy,'f',10));
  optDelta->setText(QString::number(s.energy-previous,'e',2));
  optScf->setText(QString("%1/%2").arg(s.scf_cycle).arg(s.scf_max));
  {
    const double value[4]={s.max_force,s.rms_force,s.max_disp,s.rms_disp},tol[4]={s.tol_max_force,s.tol_rms_force,s.tol_max_disp,s.tol_rms_disp};
    for (int i=0;i<4;++i) optRatio[i].push_back(value[i]>0.0?std::log10(value[i]/tol[i]):std::numeric_limits<double>::quiet_NaN());
    optRatios->Set({{"accent",tr("F max"),optRatio[0]},{"green",tr("F RMS"),optRatio[1]},{"proton",tr("Step max"),optRatio[2]},{"amber",tr("Step RMS"),optRatio[3]}});
    const double lowest=*std::min_element(optEnergies.begin(),optEnergies.end());
    std::vector<double> gap; for (double e:optEnergies) gap.push_back((e-lowest)*627.5095);
    optGap->Set({{"accent","E − Emin",gap}});
  }
  const bool halted=s.done&&!s.converged;
  SetRow(optRows[0],s.max_force,s.tol_max_force,halted);
  SetRow(optRows[1],s.rms_force,s.tol_rms_force,halted);
  const double disp[2]={s.max_disp,s.rms_disp},disp_tol[2]={s.tol_max_disp,s.tol_rms_disp};
  for (int i=0;i<2;++i)
    if (disp[i]<=0.0) SetState(optRows[2+i],QString::fromUtf8("—"),CRIT_INFO,tr("No data: there is no previous accepted step."));
    else SetRow(optRows[2+i],disp[i],disp_tol[i],halted);
  bool unmet=false; for (const CritRow& r:optRows) unmet=unmet||r.badge->property("state").toInt()==CRIT_NOT_CERTIFIED;
  if (halted && !unmet)   // p. ej. wrong_curvature: umbrales cumplidos sin converger
    for (CritRow& r:optRows)
      if (r.badge->property("state").toInt()==CRIT_CERTIFIED) SetState(r,r.value->text(),CRIT_NOT_CERTIFIED,tr("Threshold met, but the run halted without converging: %1.").arg(s.reason));
  optReason->setText(s.reason);
  {
    // motivos del motor (OPT.cpp) en palabras; el codigo queda a la vista
    const struct { const char *code,*text; } why[]={{"force_converged_partial_gradient",QT_TR_NOOP("Converged, incomplete gradient")},
      {"force_converged_wrong_curvature",QT_TR_NOOP("Small forces, but not the requested kind of point. Distort the geometry and run again.")},
      {"force_converged",QT_TR_NOOP("Forces under tolerance. Confirm with frequencies if a minimum matters.")},{"rfo_step_rejected",QT_TR_NOOP("Step rejected")},
      {"line_search_rejected_energy",QT_TR_NOOP("The energy did not go down")},{"scf_",QT_TR_NOOP("The SCF failed")},
      {"force_verification_failed",QT_TR_NOOP("The force could not be verified")},{"maximum_cycles",QT_TR_NOOP("Step limit")}};
    QString words;
    for (const auto& w:why) if (words.isEmpty() && s.reason.contains(w.code)) words=tr(w.text);
    const QString code=words.isEmpty()?s.reason:words+" ("+s.reason+")";
    if (s.converged) SetBand(optBand,CRIT_CERTIFIED,tr("✓ Converged"),code);
    else if (s.done) SetBand(optBand,CRIT_NOT_CERTIFIED,tr("■ Stopped"),code);
    else SetBand(optBand,CRIT_PARTIAL,tr("… Optimizing · step %1").arg(s.cycle),code);
  }
  const bool follow=optSlider->value()==optSlider->maximum();   // a frame the user picked stays put
  optSlider->setRange(0,std::max(0,optView->Load(s.trajectory)-1));
  if (follow) optSlider->setValue(optSlider->maximum());
  optView->SetFrame(optSlider->value()); optFrame->setText(optView->Label());   // valueChanged is silent when the index did not move
  Log("OPT",QString("cycle %1  E=%2  Fmax=%3").arg(s.cycle).arg(s.energy,0,'f',10).arg(s.max_force,0,'e',2));
}

void TelemetryPanel::OnAngular(const AngularSnapshot& s)
{
  if (!s.done)
  {
    if (!angRunning)
    {
      angRunning=true; tabs->setCurrentWidget(angPage);
      for (CritRow& r:angRows) { r.value->setText(QString::fromUtf8("—")); r.badge->setText(tr(StateText(CRIT_NOT_RUN))); r.badge->setProperty("state",int(CRIT_NOT_RUN)); r.badge->setProperty("reason",tr("Not run yet.")); Repolish(r.badge); }
    }
    angStage->setText(s.stage==2?tr("independent check grid"):tr("main grid"));
    return;
  }
  angRunning=false;
  angStage->setText(s.ok?tr("done"):tr("failed"));
  if (!s.ok)
  {
    // rechazado o cancelado: no se calculo nada, no es un fallo de malla
    angRows[0].badge->setText(tr(StateText(CRIT_NOT_RUN))); angRows[0].badge->setProperty("state",int(CRIT_NOT_RUN));
    angRows[0].badge->setProperty("reason",s.failure); Repolish(angRows[0].badge);
    return;
  }
  SetRow(angRows[0],std::isnan(s.max_error)?HUGE_VAL:s.max_error,s.tolerance,true);
  const CritState st=s.terms==0?CRIT_NOT_RUN:(s.failing?CRIT_NOT_CERTIFIED:CRIT_CERTIFIED);
  angRows[1].value->setText(QString("%1 / %2").arg(s.terms-s.failing).arg(s.terms));
  angRows[1].badge->setText(tr(StateText(st))); angRows[1].badge->setProperty("state",int(st));
  angRows[1].badge->setProperty("reason",tr("%1 of %2 terms pass the independent grid at tolerance %3.").arg(s.terms-s.failing).arg(s.terms).arg(s.tolerance,0,'e',0));
  Repolish(angRows[1].badge);
}

// ===========================================================================
// ObservatoryHeader
// ===========================================================================
namespace
{
QLabel *Badge(const QString& key,QWidget *parent)
{
  QLabel *l=new QLabel(parent);
  l->setObjectName("Badge");
  l->setProperty("key",key);
  return l;
}
}

ObservatoryHeader::ObservatoryHeader(Agave *a) : QWidget(a), agv(a)
{
  setObjectName("HeaderStrip");
  QHBoxLayout *row=new QHBoxLayout(this);
  row->setContentsMargins(10,4,10,4);
  row->setSpacing(8);
  QLabel *brand=new QLabel("AGAVE",this);
  brand->setObjectName("Brand");
  row->addWidget(brand);
  row->addSpacing(12);
  system=Badge("SYS",this);   row->addWidget(system);
  method=Badge("METHOD",this); row->addWidget(method);
  model=Badge("MODEL",this);  row->addWidget(model);
  row->addStretch(1);
  QToolButton *theme=new QToolButton(this);
  theme->setObjectName("ThemeSwitch"); theme->setCheckable(true); theme->setChecked(Theme::Light());
  theme->setText(QString::fromUtf8("◐")); theme->setToolTip(tr("Dark (navy) / light (peach) theme"));
  connect(theme,&QToolButton::toggled,this,[this](bool on){
    ApplyTheme(agv,on); QSettings("AGAVE","R10_1").setValue("theme",on?"light":"dark"); });
  row->addWidget(theme);
  cycle=Badge("CYCLE",this);  row->addWidget(cycle);
  state=Badge("STATE",this);  row->addWidget(state);
  SetState("READY","idle");
  cycle->setText("CYCLE  —");
}

void ObservatoryHeader::SetState(const QString& text,const char *tone)
{
  state->setText(QString("STATE  %1").arg(text));
  state->setProperty("tone",tone);
  Repolish(state);
}

void ObservatoryHeader::RefreshIdle()
{
  if (running || !agv->qm || !agv->sys) return;
  // Hill-ordered formula of the current geometry.
  QString formula=QString::fromUtf8("—");
  if (agv->sys->mol && agv->sys->mol->Natom()>0)
  {
    std::map<int,int> count;
    for (int i=0;i<agv->sys->mol->Natom();++i)
      if (agv->sys->mol->atom[i]) count[agv->sys->mol->atom[i]->atomic_number]++;
    formula.clear();
    const auto put=[&](int z){
      auto it=count.find(z); if (it==count.end()) return;
      formula+=ELEMENT_SYMBOL[z]; if (it->second>1) formula+=QString::number(it->second);
      count.erase(it);
    };
    put(6); put(1);
    for (const auto& kv:std::map<int,int>(count)) put(kv.first);
  }
  system->setText(QString("SYS  %1").arg(formula));
  method->setText(QString("METHOD  %1").arg(agv->qm->scf?agv->qm->scf->method:"—"));
  bool proton=false,hydrogen=false;
  for (Species *sp:agv->qm->species)
  {
    if (!sp || sp->TotalNumberOfParticles()<=0) continue;
    if (sp->type==PROTON) proton=true;
    if (sp->type==HYDROGEN) hydrogen=true;
  }
  const char *tone=proton?"proton":(hydrogen?"proton":"electron");
  model->setText(QString("MODEL  %1").arg(proton&&hydrogen?"PROTON+HYDROGEN":
                                          proton?"PROTON":(hydrogen?"HYDROGEN":"ELECTRONIC")));
  model->setProperty("tone",tone);
  Repolish(model);
}

void ObservatoryHeader::OnSnapshot(SCFSnapshotPtr s)
{
  if (!s) return;
  last=s;
  cycle->setText(QString("CYCLE  %1").arg(s->cycle));
}

void ObservatoryHeader::OnRunState(bool on)
{
  running=on;
  if (on) { last.reset(); SetState("RUNNING","running"); return; }
  if (last && last->converged) SetState("CERTIFIED","certified");
  else if (last && last->failed) SetState("FAILED","error");
  else if (last) SetState("PROVISIONAL","provisional");
  else SetState("READY","idle");
  RefreshIdle();
}

#endif
