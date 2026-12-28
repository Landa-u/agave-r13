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

#include <RunArchive.h>
#include <GuiFock.h>
#include <GuiInput.h>
#if !defined(BATCH)
#include <sstream>
#include <iomanip>
#include <QStackedWidget>
#include <MPPT.h>
#include <SCF.h>
#include <OPT.h>
#include <QLineEdit>
#include <QDialog>
#include <QEventLoop>
#include <QPlainTextEdit>
#include <QToolButton>
#include <QDockWidget>
#include <QScrollArea>
#include <QScrollBar>
#include <QLabel>
#include <QShowEvent>
#include <Structure.h>
#include <Atom.h>
#include <Observatory.h>
#include <Viewer.h>
#include <Theme.h>
#include <WinGeo.h>
#include <QM.h>
#include <RelaxedScan.h>
#include <QTimer>
#endif
#include <sys/stat.h>
#include <fstream>
#include <iostream>

#if defined(BATCH)
  #include <JobManager.h>
#else
  #include <QtWidgets>
  #include <Agave.h>
  #include <Viewer.h>
  #include <Observatory.h>
  #include <WinQM.h>
  #include <WinProp.h>
  #include <WinADPT.h>
  #include <Checkpoint.h>
  #include <WinAngular.h>
  #include <WinPlot.h>
  #include <Plotter.h>
  #include <Grid.h>
  #include <Global.h>
  #include <Surface.h>
  #include <GuiRadial.h>
  #include <JobManager.h>
  #include <WinOPT.h>
  #include <WinSCF.h>
  #include <GuiDriver.h>
  #include <SCFWorker.h>
  #include <WinAngular.h>
#endif
#include <System.h>
#if defined(BATCH)
#include <InputModel.h>
#include <QM.h>
#endif

#if !defined(BATCH)
#include <QTranslator>
#include <QHash>
#include <QFile>
#include <QtWidgets>
// coma decimal tecleada o pegada -> punto en los campos numericos
class DecimalPoint : public QObject
{
  static bool Numeric(const QLineEdit* e)
  {
    return e && (e->property("decimal").toBool() || qobject_cast<const QDoubleSpinBox*>(e->parentWidget())
                 || qobject_cast<const QDoubleValidator*>(e->validator()));
  }
  // antes de pegar: "0,5" del portapapeles pasa a "0.5"
  static void FixClipboard(QClipboard::Mode mode)
  {
    QClipboard* c=QApplication::clipboard();
    QString t=c->text(mode).trimmed();
    if (QRegularExpression("^[-+]?\\d*,\\d+([eE][-+]?\\d+)?$").match(t).hasMatch()) c->setText(t.replace(',','.'),mode);
  }
  bool eventFilter(QObject* o,QEvent* ev) override
  {
    QLineEdit* e=qobject_cast<QLineEdit*>(o);
    if (qobject_cast<QDoubleSpinBox*>(o)) e=o->findChild<QLineEdit*>();   // las teclas llegan al spinbox
    if (!Numeric(e)) return false;
    // el validador rechaza la coma si el maximo es < 1000: hay que cambiarla antes
    if (ev->type()==QEvent::KeyPress)
    {
      QKeyEvent* k=static_cast<QKeyEvent*>(ev);
      if (k->matches(QKeySequence::Paste)) FixClipboard(QClipboard::Clipboard);
      if (k->text()!=",") return false;
      QKeyEvent dot(QEvent::KeyPress,Qt::Key_Period,k->modifiers(),".");
      QApplication::sendEvent(o,&dot);
      return true;
    }
    if (ev->type()==QEvent::ContextMenu) FixClipboard(QClipboard::Clipboard);
    if (ev->type()==QEvent::MouseButtonPress && static_cast<QMouseEvent*>(ev)->button()==Qt::MidButton
        && QApplication::clipboard()->supportsSelection()) FixClipboard(QClipboard::Selection);
    return false;
  }
};
// traductor sin contexto: busca el texto fuente en un catálogo TSV (clave\tvalor, con \n, \t y \\ escapados)
class EsTranslator : public QTranslator
{
  QHash<QString,QString> map;
  static QString Unescape(const QString& t)
  {
    QString r; r.reserve(t.size());
    for (int i=0;i<t.size();i++)
    {
      if (t[i]=='\\' && i+1<t.size()) { const QChar c=t[++i]; r+= c=='n' ? QChar('\n') : c=='t' ? QChar('\t') : c; }
      else r+=t[i];
    }
    return r;
  }
public:
  bool Load(const QString& path)
  {
    QFile f(path); if (!f.open(QIODevice::ReadOnly)) return false;
    for (const QByteArray& line : f.readAll().split('\n'))
    {
      const int tab=line.indexOf('\t'); if (tab<=0) continue;
      map.insert(Unescape(QString::fromUtf8(line.left(tab))),Unescape(QString::fromUtf8(line.mid(tab+1))));
    }
    return !map.isEmpty();
  }
  bool isEmpty() const override { return map.isEmpty(); }
  QString translate(const char*,const char* source,const char*,int) const override
  {
    const auto it=map.constFind(QString::fromUtf8(source)); return it==map.constEnd() ? QString() : it.value();
  }
};
#endif

using namespace std;

#if !defined(BATCH)
// Selftests from before gate U3c-4a keep the box they always had: the atoms + 4 bohr at 0.30 bohr.
static void MoleculeBox(WinPlot *wp)
{
  wp->findChild<QDoubleSpinBox*>("PlotMesh")->setValue(0.30);
  wp->AdjustBox();
}
#endif

int main(int argc, char **argv)
{
  // System
  System* sys = new System();
  int rc=0;

#if defined(BATCH)
  // Text mode.  The first argument is the input file; Agave.inp remains
  // the default for backwards compatibility.
  const char* input_file = (argc>1 && argv[1]) ? argv[1] : "Agave.inp";
  if (argc>2 && std::string(argv[2])=="--list-input-keys")   // name + aliases per line
  {
    for (const Keyword& k : InputKeywords()) std::cout << k.name << ' ' << k.aliases << '\n';
    return 0;
  }
  if (argc>2 && std::string(argv[2])=="--rewrite-input")   // Gate R1b: WriteInput(Fold(Lex(file)))
  {
    std::ifstream in(input_file); std::vector<Statement> st; std::string error;
    if (!in) error="cannot open input";
    if (!in || !Lex(in,st,error)) { std::cerr << "INPUT ERROR: " << error << std::endl; return 1; }
    InputModel m=Fold(st);
    if (argc>3) RebasePaths(m,argv[3]);   // directory of the original file, when writing elsewhere
    std::cout << WriteInput(m);
    return 0;
  }
  if (argc>3 && (std::string(argv[2])=="--export-tables" || std::string(argv[2])=="--export-all"))   // <job>.agvchk --export-tables|--export-all <dir>
  {
    RunArchive archive; std::string error; const std::string path=input_file, dir=argv[3];
    const size_t dot=path.rfind(".agvchk"), slash=path.rfind('/');
    const std::string base=path.substr(slash==std::string::npos?0:slash+1,(dot==std::string::npos?path.size():dot)-(slash==std::string::npos?0:slash+1));
    bool ok=RunArchive::ReadFromCheckpoint(path,archive,&error);
    if (ok && std::string(argv[2])=="--export-tables") { mkdir(dir.c_str(),0755); ok=archive.ExportTables(dir+"/"+base,true,&error); }
    else if (ok) ok=archive.SaveAll(dot==std::string::npos?path:path.substr(0,dot),"",argc>4 && std::string(argv[4])=="--zip",dir,&error);
    if (!ok) std::cerr << "EXPORT ERROR: " << error << std::endl;
    return ok?0:1;
  }
  JobManager jm(sys,input_file);
  if (argc>2 && std::string(argv[2])=="--dump-state") jm.DumpState(std::cout);
  else
  {
    if (!jm.input_valid || !jm.qm || !jm.qm->setup) rc=1;   // entrada invalida o preparacion fallida
    jm.Run();
  }
#else
  // GUI
  // la gui lanza la md como otro proceso de si misma: sin ventanas y sin tocar la sesion
  if (const char* inp = getenv("AGAVE_RUN_INP"))
  {
    setlocale(LC_NUMERIC,"C");
    JobManager jm(sys,inp);
    if (!jm.input_valid || !jm.qm->setup) return 1;
    jm.Run();
    return 0;
  }
  QApplication app(argc, argv);
  setlocale(LC_NUMERIC,"C");   // strtod con es_ES rechaza "0.05"
  // textos en español: catálogo fuente→traducción sin contexto (i18n_es.tsv); AGAVE_LANG=en lo desactiva (pruebas)
  EsTranslator es_translator; const char* lang_env = getenv("AGAVE_LANG");
  if (!(lang_env && std::string(lang_env) == "en") && es_translator.Load(":/i18n/es.tsv")) app.installTranslator(&es_translator);
  QLocale::setDefault(QLocale::c());   // punto decimal siempre; el idioma lo decide el catalogo
  DecimalPoint decimal_point; app.installEventFilter(&decimal_point);
  Agave agv(sys,&app,argc,argv);
  // Docked layout unless ./agave --classic  (or AGAVE_UI=classic); installed once, the selftests below run in it too
  if (Observatory::Requested(argc,argv) || getenv("AGAVE_SELFTEST_OPEN")) Observatory::Install(&agv);   // the selftests look for its docks whatever AGAVE_UI says
  if (const char* script = getenv("AGAVE_DRIVER")) return GuiDriver::Run(&agv,QString::fromLocal8Bit(script));   // guion json de pasos
  if (const char* ui = getenv("AGAVE_DUMP_UI")) { agv.resize(1500, 950); agv.show(); QCoreApplication::processEvents(); return GuiDriver::DumpUI(QString::fromLocal8Bit(ui)) ? 0 : 1; }
  if (const char* png = getenv("AGAVE_SELFTEST_SHOT")) { agv.resize(1500, 950); agv.show(); QCoreApplication::processEvents(); agv.grab().save(png); return 0; }   // captura de la ventana tal como abre
  // Headless check of the .inp path: AGAVE_SELFTEST_OPEN=<in.inp> AGAVE_SELFTEST_SAVE=<out.inp> agave (QT_QPA_PLATFORM=offscreen)
  if (const char* in = getenv("AGAVE_SELFTEST_OPEN"))
  {
    std::string error;
    if (!agv.OpenInputFile(QString::fromLocal8Bit(in),error)) { std::cerr << "OPEN ERROR: " << error << std::endl; return 2; }
    if (const char* then = getenv("AGAVE_SELFTEST_THEN"))   // a second input over the first; failure is reported, not fatal
    {
      std::string e2;
      std::cerr << (agv.OpenInputFile(QString::fromLocal8Bit(then),e2) ? "THEN ok" : "THEN error: "+e2) << std::endl;
    }
    if (QCheckBox* keep = agv.winplot->findChild<QCheckBox*>("PlotKeep")) keep->setChecked(true);   // the selftests stack layers
    if (const char* set = getenv("AGAVE_SELFTEST_SET"))   // "KEY=value;KEY=value" through the same call the criteria rows make
    {
      std::istringstream list(set); std::string item;
      while (std::getline(list,item,';')) {
        const size_t eq=item.find('='); std::string e;
        const bool ok = eq!=std::string::npos && GuiInput::SetKey(&agv,item.substr(0,eq),item.substr(eq+1),e);
        std::cerr << "SET " << item << (ok ? " ok" : " refused: "+e) << std::endl;
      }
      std::cerr << "LIVE opt_max_force " << agv.qm->opt->MaxForceTolerance() << " tolerance " << agv.qm->scf->Tolerance()
                << " streak " << agv.qm->scf->Streak() << " mp2_memory " << agv.qm->mppt->configuration.memory_limit_mb
                << " g_threshold " << agv.sys->GThreshold() << " setup " << agv.qm->setup << std::endl;
      agv.show(); QCoreApplication::processEvents();
      { QEventLoop loop; QTimer::singleShot(1000,&loop,&QEventLoop::quit); loop.exec(); }   // the panel exists since start-up: its own 800 ms refresh picks up the keys, as for a user
      if (const char* png = getenv("AGAVE_SELFTEST_WINSHOT")) { agv.resize(1500, 950); QCoreApplication::processEvents(); agv.grab().save(QString::fromLocal8Bit(png)); }
      if (const char* png = getenv("AGAVE_SELFTEST_CRITSHOT"))   // the criteria live in Telemetry
        if (QWidget* panel = agv.findChild<QWidget*>("Telemetry")) { panel->resize(760, 900); panel->grab().save(QString::fromLocal8Bit(png)); }
      for (QLineEdit* ed : agv.findChildren<QLineEdit*>())
          if (ed->objectName().startsWith("Crit_")) std::cerr << "CRIT " << ed->objectName().mid(5).toStdString() << " " << ed->text().toStdString() << std::endl;
    }
    if (const char* png = getenv("AGAVE_SELFTEST_SCREEN"))   // Gate 1366×768: no dock area scrolls sideways on the smallest target screen
    {
      agv.resize(1366, 768); agv.show(); QCoreApplication::processEvents();   // Fit runs once shown: no saved layout
      const auto least = [](QWidget* w) { return QWidgetItem(w).minimumSize().width(); };   // what a layout gives it: the size hint for Fixed and Minimum policies
      const auto scan = [&](const std::string& tag) {
        QCoreApplication::processEvents(); QCoreApplication::processEvents(); std::cerr << "SCREEN scan " << tag << std::endl;   // a bar shown late belongs to this view, not the next
        for (QAbstractScrollArea* s : agv.findChildren<QAbstractScrollArea*>())
          if (s->isVisible() && s->horizontalScrollBar()->isVisible())
          {
            QWidget* dock = s; while (dock && !qobject_cast<QDockWidget*>(dock)) dock = dock->parentWidget();
            std::cerr << "SCREEN hbar " << tag << " " << (dock ? dock->objectName() : QString("-")).toStdString() << " " << s->metaObject()->className()
                      << " view " << s->viewport()->width() << " range " << s->horizontalScrollBar()->maximum() << std::endl;
            if (QScrollArea* a = qobject_cast<QScrollArea*>(s))   // what forces the width: too wide while none of its children is
              for (QWidget* w : a->widget()->findChildren<QWidget*>())
              {
                const int v = s->viewport()->width(); if (!w->isVisible() || least(w) <= v) continue;
                bool child = false; for (QWidget* c : w->findChildren<QWidget*>(QString(), Qt::FindDirectChildrenOnly)) child |= c->isVisible() && least(c) > v;
                if (child) continue;
                std::string chain; for (QWidget* p = w; p && p != a; p = p->parentWidget()) chain = std::string(p->metaObject()->className()) + (p->objectName().isEmpty() ? "" : ":" + p->objectName().toStdString()) + (chain.empty() ? "" : " > " + chain);
                std::cerr << "SCREEN wide " << tag << " " << least(w) << " " << chain << std::endl;
              }
          }
      };
      scan("start");
      for (QDockWidget* d : agv.findChildren<QDockWidget*>()) std::cerr << "SCREEN dock " << d->objectName().toStdString() << " " << d->width() << "x" << d->height() << std::endl;
      QTabWidget* methods = agv.winqm->CalculationTabs();   // RT-ADFT and TD-DFT stay classic until the final block (contract §1)
      for (int i = 0; i < methods->count(); ++i)
        if (methods->tabText(i) != "RT-ADFT" && methods->tabText(i) != "TD-DFT") { methods->setCurrentIndex(i); for (QToolButton* h : methods->widget(i)->findChildren<QToolButton*>("SectionHead")) h->setChecked(true); scan("method:" + methods->tabText(i).toStdString()); }
      methods->setCurrentIndex(0);
      QTabWidget* tabs = agv.findChild<QDockWidget*>("DockTelemetry")->findChild<QTabWidget*>();
      for (int i = 0; i < tabs->count(); ++i) { tabs->setCurrentIndex(i); scan("telemetry:" + tabs->tabText(i).toStdString()); }
      tabs->setCurrentIndex(0); QCoreApplication::processEvents();
      agv.grab().save(QString::fromLocal8Bit(png));
      QTableView* t = nullptr;   // a stretched table (the geometry one scrolls instead)
      for (QTableView* v : agv.findChildren<QTableView*>())
        if (!t && v->horizontalHeader()->count() && v->horizontalHeader()->sectionResizeMode(0) == QHeaderView::Stretch) t = v;
      if (t)   // pressing a column title lets the user set the widths
      {
        QHeaderView* head = t->horizontalHeader(); std::cerr << "SCREEN table " << head->sectionResizeMode(0) << " " << t->horizontalScrollBarPolicy();
        QMouseEvent press(QEvent::MouseButtonPress, QPointF(4, 4), Qt::LeftButton, Qt::LeftButton, Qt::NoModifier); QApplication::sendEvent(head->viewport(), &press);
        QMouseEvent release(QEvent::MouseButtonRelease, QPointF(4, 4), Qt::LeftButton, Qt::NoButton, Qt::NoModifier); QApplication::sendEvent(head->viewport(), &release);
        std::cerr << " pressed " << head->sectionResizeMode(0) << " " << t->horizontalScrollBarPolicy() << std::endl;
      }
      const auto docks = [&](const char* tag) { for (int k = 0; k < 2; ++k) QCoreApplication::processEvents();
        std::cerr << "SCREEN " << tag << " " << agv.findChild<QDockWidget*>("DockInputBuilder")->width() << " " << agv.findChild<QDockWidget*>("DockRendering")->width() << std::endl; };
      agv.resize(1600, 900); docks("maximized");   // the window manager's size after the first Fit: Fit again, once
      agv.resize(1366, 768); docks("resized");
    }
    if (getenv("AGAVE_SELFTEST_THEMESWAP"))   // Gate U3d: the header switch restyles the widgets that used to carry fixed colours
    {
      agv.show(); QCoreApplication::processEvents();
      QToolButton* sw = agv.findChild<QToolButton*>("ThemeSwitch"); QWidget* box = agv.findChild<QWidget*>("PeriodicBox"); QLabel* help = agv.findChild<QLabel*>("FieldHelp");
      QToolButton* draw = agv.findChild<QToolButton*>("DrawAtom");   // its icon is redrawn from changeEvent, the path WinAngular's tables take too
      QWidget* plot = agv.findChild<QWidget*>("RTPlot");   // a Curve: every method plot of the old pages
      if (!sw || !box || !help || !draw || !plot) { std::cerr << "SWAP missing" << std::endl; return 1; }
      auto report = [&](const char* tag) {
        QCoreApplication::processEvents(); QWidget* page = box->window();   // the page paints the ground the box sits on
        const QImage g = page->grab().toImage(); const QPoint at = box->mapTo(page, QPoint(4, box->height()/2));
        std::cerr << "SWAP " << tag << " light " << Theme::Light() << " box " << g.pixelColor(at).name().toStdString()
                  << " help " << help->palette().color(QPalette::WindowText).name().toStdString()
                  << " muted " << Theme::Color("muted", Theme::Light()).name().toStdString()
                  << " ring " << draw->icon().pixmap(28, 28).toImage().pixelColor(3, 14).name().toStdString()
                  << " curve " << plot->grab().toImage().pixelColor(2, 2).name().toStdString() << std::endl; };
      report("start"); sw->setChecked(!sw->isChecked()); report("switched");
    }
    if (getenv("AGAVE_SELFTEST_TELEMETRY"))   // Gate U3b-2: feed OPT and Angular snapshots through the real signals, report the panel
    {
      agv.show(); QCoreApplication::processEvents();
      QWidget* tel = agv.findChild<QWidget*>("Telemetry"); QTabWidget* tabs = tel ? tel->findChild<QTabWidget*>() : 0;
      if (!tabs) { std::cerr << "TEL missing" << std::endl; return 1; }
      auto report = [&](const char* tag) { std::cerr << "TEL " << tag << " tab " << tabs->currentIndex();
        for (QPushButton* b : tel->findChildren<QPushButton*>("StateBadge")) std::cerr << " | " << b->property("key").toString().toStdString() << "=" << b->text().toStdString();
        std::cerr << std::endl; };
      report("idle");
      std::shared_ptr<SCFSnapshot> sp = std::make_shared<SCFSnapshot>();
      sp->cycle = 5; sp->energy_error = 1e-12; sp->residual_error = 1e-3; sp->block_residual = 1e-3; sp->density_error = 1e-12;
      sp->orth_error = 1e-12; sp->idem_error = 1e-1; sp->sym_error = -1.0; sp->streak = 1; sp->streak_required = 2;
      sp->spin_contamination = 0.3; sp->spin_tolerance = 0.05;
      emit agv.winqm->winscf->runStateChanged(true); emit agv.winqm->winscf->snapshotAccepted(SCFSnapshotPtr(sp)); report("scf");
      OptSnapshot o; o.cycle = 3; o.energy = -1.5; o.max_force = 2e-5; o.tol_max_force = 4.5e-4; o.rms_force = 1e-3; o.tol_rms_force = 3e-4;
      o.max_disp = 1e-4; o.tol_max_disp = 1.8e-3; o.rms_disp = 5e-5; o.tol_rms_disp = 1.2e-3;
      emit agv.winqm->winopt->runStateChanged(true); emit agv.winqm->winopt->stepDone(o); report("opt");
      o.done = true; o.converged = false; emit agv.winqm->winopt->stepDone(o); report("opt-halted");
      AngularSnapshot a; a.stage = 2; emit agv.winqm->winangular->progressChanged(a); report("angular-running");
      a.done = true; a.ok = true; a.terms = 10; a.failing = 2; a.max_error = 3e-4; emit agv.winqm->winangular->progressChanged(a); report("angular-done");
      MP2Snapshot m; emit agv.winqm->winprop->mp2Progress(m); report("mp2-running");   // Gate U3b-3a
      m.done = m.completed = true; m.energy = -76.2; m.correlation = -0.2; m.status = "COMPLETED"; m.stability = "STABILITY_NOT_AVAILABLE";
      m.min_denominator = 0.5; m.tol_denominator = 1e-2; m.max_amplitude = 0.3; m.tol_amplitude = 0.1; m.tol_nonperturbative = 0.5;
      m.below_warning = 0; m.zero = 0; m.spin_contamination = 0.2; m.tol_spin = 1e-6; m.sector_sum_error = 1e-3; m.tol_sector_sum = 1e-10; m.audit_pass = false;
      emit agv.winqm->winprop->mp2Progress(m); report("mp2-done");
      if (const char* png = getenv("AGAVE_SELFTEST_MP2SHOT")) { agv.resize(1500, 950); QCoreApplication::processEvents(); tel->grab().save(QString::fromLocal8Bit(png)); }
      m.min_denominator = m.tol_denominator; m.max_amplitude = m.tol_nonperturbative; m.spin_contamination = 0.0; m.sector_sum_error = 1e-12; m.audit_pass = true;   // on the thresholds: graded like the batch PerturbativeStatus
      emit agv.winqm->winprop->mp2Progress(m); report("mp2-edge");
      sp->cycle = 2; sp->energy_error = 1e-12; sp->has_adft = true; sp->minmax_error = -1e-7;   // the engine needs cycle>2 and a gap >= -1e-10
      emit agv.winqm->winscf->snapshotAccepted(SCFSnapshotPtr(sp)); report("scf-early");
      o = OptSnapshot(); o.cycle = 1; o.max_disp = o.rms_disp = -1.0; o.done = true; o.converged = false; o.reason = "force_converged_wrong_curvature";   // every row meets its threshold
      emit agv.winqm->winopt->stepDone(o); report("opt-saddle");
      if (const char* base = getenv("AGAVE_SELFTEST_G1PP"))   // Gate U3b-3b: the G1PP tab reads the propagator tables of a finished run
      {
        QMetaObject::invokeMethod(tel, "ShowPropagator", Q_ARG(QString, QString::fromLocal8Bit(base))); report("g1pp");
        PoleSpectrum* bars = tel->findChild<PoleSpectrum*>(); QTableWidget* table = tel->findChild<QTableWidget*>("G1PoleTable");
        if (!bars || !table) { std::cerr << "G1 missing" << std::endl; return 1; }
        table->setCurrentCell(0, 0);
        std::cerr << "G1 poles " << bars->Poles() << " rows " << table->rowCount() << " lowest " << table->item(0, 3)->text().toStdString()
                  << " route " << table->item(0, 0)->text().toStdString() << " selected " << bars->Selected() << std::endl;
        table->sortByColumn(4, Qt::DescendingOrder); table->setCurrentCell(0, 0);   // strongest pole first: the bar follows the pole, not the row
        std::cerr << "G1 strongest " << table->item(0, 3)->text().toStdString() << " selected " << bars->Selected() << std::endl;
        if (const char* png = getenv("AGAVE_SELFTEST_G1SHOT")) { agv.resize(1500, 950); QCoreApplication::processEvents(); tel->grab().save(QString::fromLocal8Bit(png)); }
        tabs->setCurrentIndex(0);
        QMetaObject::invokeMethod(tel, "ShowPropagator", Q_ARG(QString, QString::fromLocal8Bit(base) + "_gone")); report("g1pp-gone");   // no tables: the view empties and the tab stays
        std::cerr << "G1 gone poles " << bars->Poles() << " rows " << table->rowCount() << " selected " << bars->Selected() << std::endl;
      }
      if (const char* xyz = getenv("AGAVE_SELFTEST_TRAJECTORY"))   // Gate U3b-2b: the OPT tab draws the trajectory file the snapshot names
      {
        o.trajectory = QString::fromLocal8Bit(xyz); emit agv.winqm->winopt->stepDone(o);
        TrajectoryView* view = tel->findChild<TrajectoryView*>(); QSlider* slider = tel->findChild<QSlider*>("OptTrajectorySlider");
        if (!view || !slider) { std::cerr << "TRAJ missing" << std::endl; return 1; }
        auto traj = [&](const char* tag) { std::cerr << "TRAJ " << tag << " frames " << view->Frames() << " at " << slider->value() << " bonds " << view->Bonds() << " | " << view->Label().toStdString() << std::endl; };
        traj("last"); slider->setValue(0); traj("first");
        if (const char* png = getenv("AGAVE_SELFTEST_TRAJSHOT")) { tabs->setCurrentIndex(2); agv.resize(1500, 950); QCoreApplication::processEvents(); tel->grab().save(QString::fromLocal8Bit(png)); }
        emit agv.winqm->winopt->reset(); traj("reset");
      }
    }
    if (const char* sets = getenv("AGAVE_SELFTEST_G1PANEL"))   // Gate U3b-3d-2: the G1PP page of Properties, driven through its own editors and keys
    {
      agv.show(); QCoreApplication::processEvents();
      QWidget* panel = agv.findChild<QWidget*>("G1ppPanel");
      QLabel* st = panel ? panel->findChild<QLabel*>("G1ppStatus") : 0;
      QPushButton* go = panel ? panel->findChild<QPushButton*>("G1ppGo") : 0; QPushButton* stop = panel ? panel->findChild<QPushButton*>("G1ppStop") : 0;
      QPushButton* save = panel ? panel->findChild<QPushButton*>("G1ppSave") : 0;
      if (!st || !go || !stop || !save) { std::cerr << "G1P missing" << std::endl; return 1; }
      auto say = [&](const char* tag) { std::cerr << "G1P " << tag << " | " << st->text().toStdString() << " | go " << go->isEnabled() << " stop " << stop->isEnabled() << " save " << save->isEnabled() << std::endl; };
      auto edit = [&](const std::string& key, const QString& value) {   // the same signals a user's edit sends
        QWidget* w = panel->findChild<QWidget*>(QString::fromStdString("G1pp_" + key));
        if (!w) w = agv.findChild<QWidget*>(QString::fromStdString("Crit_" + key));   // umbrales: pagina Post-SCF
        if (QToolButton* b = key == "ENABLE" ? panel->findChild<QToolButton*>("G1ppEnable") : 0) b->setChecked(value == "YES");
        else if (QCheckBox* c = qobject_cast<QCheckBox*>(w)) c->setChecked(value == "YES");
        else if (QComboBox* c = qobject_cast<QComboBox*>(w)) { c->setCurrentText(value); emit c->activated(c->currentIndex()); }
        else if (QLineEdit* c = qobject_cast<QLineEdit*>(w)) { c->setText(value); c->setModified(true); emit c->editingFinished(); }
        else std::cerr << "G1P no editor " << key << std::endl;
      };
      auto wait = [&]() { for (int i = 0; i < 6000 && !go->isEnabled(); i++) { QEventLoop loop; QTimer::singleShot(50, &loop, &QEventLoop::quit); loop.exec(); } };
      std::cerr << "G1P editors " << panel->findChildren<QWidget*>(QRegularExpression("^G1pp_")).size() << std::endl;
      say("idle");
      std::istringstream list(sets); std::string item;
      while (std::getline(list, item, ';')) { const size_t eq = item.find('='); edit(item.substr(0, eq), QString::fromStdString(item.substr(eq + 1))); }
      if (const char* fock = getenv("AGAVE_SELFTEST_FOCK"))   // Gate U3b-3d-2b: the Fock selector, by its own keys and real clicks on kets and chips
      {
        QWidget* sel = panel->findChild<QWidget*>("G1ppFock");
        std::cerr << "FOCK start | " << GuiFock::Describe(sel) << " | " << st->text().toStdString() << std::endl;
        std::istringstream steps(fock); std::string step;
        while (std::getline(steps, step, ';'))
        {
          std::istringstream f(step); std::string what, a, b; std::getline(f, what, ':'); std::getline(f, a, ':'); std::getline(f, b, ':');
          bool ok = true;
          if (what == "press") ok = GuiFock::Press(sel, a, b);
          else if (what == "orbitals") { QSpinBox* o = sel ? sel->findChild<QSpinBox*>("FockOrbitals") : 0; ok = o; if (o) o->setValue(std::stoi(a)); }
          else if (QAbstractButton* k = sel ? sel->findChild<QAbstractButton*>(QString::fromStdString("Fock" + what)) : 0) k->click();
          else ok = false;
          if (what == "Go") { go->click(); std::cerr << "FOCK Go | " << st->text().toStdString() << std::endl; continue; }
          std::cerr << "FOCK " << step << " | " << (ok ? GuiFock::Describe(sel) : "refused") << " | " << st->text().toStdString() << std::endl;
        }
        if (const char* png = getenv("AGAVE_SELFTEST_FOCKSHOT"))
        {
          for (QWidget* w = panel; w->parentWidget(); w = w->parentWidget())   // bring the page to the front of every stack above it
          { if (QStackedWidget* k = qobject_cast<QStackedWidget*>(w->parentWidget())) k->setCurrentWidget(w); w->show(); }
          agv.resize(1500, 950); QCoreApplication::processEvents();
          for (int wide = 0; wide < 2; wide++)   // as the Builder shows it, then 900 wide; the page has no background of its own
          {
            if (wide) { panel->resize(900, panel->height()); QCoreApplication::processEvents(); }
            QPixmap shot(panel->size()); shot.fill(agv.palette().color(QPalette::Window));
            panel->render(&shot, QPoint(), QRegion(), QWidget::DrawChildren);
            shot.save(QString::fromLocal8Bit(png) + (wide ? ".wide.png" : ""));
          }
        }
      }
      edit("ETA", "-1"); say("bad");
      if (QLineEdit* c = panel->findChild<QLineEdit*>("G1pp_ETA")) std::cerr << "G1P bad-kept " << c->text().toStdString() << std::endl;
      go->click(); say("no-scf");
      { JobManager jm(agv.sys, in, agv.qm); jm.Run(); }   // a converged reference, as batch gets it
      std::cerr << "G1P scf " << agv.qm->scf->Converged() << std::endl;
      go->click(); say("running");
      if (QWidget* sel = panel->findChild<QWidget*>("G1ppFock")) std::cerr << "G1P fock-locked " << !sel->isEnabled() << std::endl;
      stop->click(); wait(); say("stopped");
      go->click(); wait(); say("done");
      QWidget* tel = agv.findChild<QWidget*>("Telemetry");
      QTableWidget* table = tel ? tel->findChild<QTableWidget*>("G1PoleTable") : 0;
      if (table) std::cerr << "G1P telemetry rows " << table->rowCount() << std::endl;
      // Gate U3b-3d-3: the same run again, watched from Telemetry; then a stopped one, a saved .agvchk and a reopened one
      auto bar = [&]() { std::string s; for (QLabel* l : tel->findChildren<QLabel*>("G1Stage")) s += " " + l->text().section(' ', 0, 0).toStdString() + "=" + l->property("stage").toString().toStdString(); return s; };
      auto badge = [&](const char* key) { for (QPushButton* b : tel->findChildren<QPushButton*>("StateBadge")) if (b->property("key").toString() == key) return b->text().toStdString(); return std::string("?"); };
      if (table && !tel->findChild<QWidget*>("G1Open"))
      {
        int live = 0, graded = 0; bool current = false;   // rows seen while the run was still going, and whether the routes were graded then
        go->click();
        for (int i = 0; i < 6000 && !go->isEnabled(); i++)
        {
          QEventLoop loop; QTimer::singleShot(5, &loop, &QEventLoop::quit); loop.exec();
          if (go->isEnabled()) break;
          live = std::max(live, table->rowCount()); graded += badge("propagator_route_status") != "NOT RUN"; current = current || bar().find("=current") != std::string::npos;
        }
        std::cerr << "G1L live rows " << live << " graded " << graded << " current " << current << " final rows " << table->rowCount() << " |" << bar() << " | " << badge("propagator_route_status") << std::endl;
        const int rows = table->rowCount();
        const std::string chk = std::string(getenv("AGAVE_SELFTEST_SAVE") ? getenv("AGAVE_SELFTEST_SAVE") : "g1") + ".agvchk"; std::string err;
        std::cerr << "G1L saved " << Checkpoint::Save(agv.qm, chk.c_str(), &err) << std::endl;
        go->click(); stop->click(); wait();
        QLabel* src = 0; for (QLabel* l : tel->findChildren<QLabel*>("MetricCaption")) if (l->text().startsWith("G1PP: ")) src = l;
        std::cerr << "G1L stopped rows " << table->rowCount() << " |" << bar() << " | " << (src ? src->text().toStdString() : "?") << std::endl;
        std::cerr << "G1L reopened " << Checkpoint::Load(agv.qm, chk.c_str(), &err); emit agv.winqm->winprop->checkpointLoaded();
        std::cerr << " rows " << table->rowCount() << " same " << (table->rowCount() == rows) << " | " << badge("propagator_route_status") << std::endl;
      }
    }
    if (const char* chk = getenv("AGAVE_SELFTEST_RADIAL"))   // Gate Radial-2: the Radial tab of Angular, filled from an .agvchk batch wrote
    {
      agv.show(); QCoreApplication::processEvents();
      QWidget* tab = agv.winqm->winangular->findChild<QWidget*>("RadialTab");
      QComboBox* pick = agv.winqm->winangular->findChild<QComboBox*>("RadialSpecies"); QComboBox* unit = tab ? tab->findChild<QComboBox*>("RadialUnit") : 0;   // pick vive en la cabecera
      QCheckBox* log = tab ? tab->findChild<QCheckBox*>("RadialLog") : 0;
      if (!pick || !unit || !log) { std::cerr << "RAD missing" << std::endl; return 1; }
      std::cerr << "RAD empty | " << GuiRadial::Describe(tab) << std::endl;
      std::string err; const bool ok = Checkpoint::Load(agv.qm, chk, &err); agv.winqm->winangular->LoadedCheckpoint();
      std::cerr << "RAD loaded " << ok << " | " << GuiRadial::Describe(tab) << std::endl;
      for (int i = 0; i < pick->count(); i++) { pick->setCurrentIndex(i); std::cerr << "RAD species" << i << " | " << GuiRadial::Describe(tab) << std::endl; }
      pick->setCurrentIndex(0); unit->setCurrentIndex(1); std::cerr << "RAD angstrom | " << GuiRadial::Describe(tab) << std::endl;
      unit->setCurrentIndex(0); log->setChecked(true); std::cerr << "RAD log | " << GuiRadial::Describe(tab) << std::endl;
      if (const char* png = getenv("AGAVE_SELFTEST_RADIALSHOT"))
        for (int i = 0; i < pick->count(); i++)   // one capture per species, linear
        { log->setChecked(false); pick->setCurrentIndex(i); tab->resize(1100, 380); QCoreApplication::processEvents(); tab->grab().save(QString::fromLocal8Bit(png) + QString(".%1.png").arg(i)); }
    }
    if (const char* chk = getenv("AGAVE_SELFTEST_LAYERS"))   // Gate U3c-1a: the Rendering layer list, by its own buttons, and its recipe through an .agvchk
    {
      agv.show(); QCoreApplication::processEvents();   // the real Rendering dock
      WinPlot* wp = agv.winplot; std::string err;
      const auto say = [&](const char* what) { QCoreApplication::processEvents(); std::cerr << "LAY " << what << " | " << wp->DescribeLayers().toStdString() << std::endl; };
      const auto rows = [&]() { return wp->findChild<QWidget*>("LayerRows"); };
      const auto pick = [&](const char* field) { wp->SelectField(field); };
      const auto channel = [&](const char* name) { QComboBox* c = wp->SpinSelector(); c->setCurrentIndex(c->findText(name)); wp->ChangeSpin(name); wp->UpdateFieldControls(); };
      const auto style = [&](const char* name) { QComboBox* c = wp->findChild<QComboBox*>("PlotStyle"); c->setCurrentIndex(c->findText(name)); wp->plotter->ChangeStyle(name); };
      QPushButton* build = wp->findChild<QPushButton*>("PlotBuild");
      if (!build || !rows()) { std::cerr << "LAY missing" << std::endl; return 1; }
      std::cerr << "LAY read " << Checkpoint::Load(agv.qm, chk, &err) << std::endl; wp->LoadedCheckpoint();
      say("empty");
      pick("PARTICLE DENSITY"); build->click(); say("density");
      style("Translucent"); build->click(); say("again");   // same combination: replaced, and the style shortcut gives 42 %
      pick("ORBITAL WAVEFUNCTION"); channel("Alpha");
      wp->findChild<QDoubleSpinBox*>("PlotMin")->setValue(-0.5);   // the orbital layer keeps its own colour scale
      wp->findChild<QSpinBox*>("PlotOrbital")->setValue(3); style("Solid"); build->click(); say("orbital");
      rows()->findChildren<QToolButton*>("LayerEye").value(0)->click(); say("hidden");
      rows()->findChildren<QSlider*>("LayerOpacity").value(1)->setValue(60);
      wp->ColourLayer(wp->layers[1].key, 0, QColor(0, 255, 0)); say("styled");
      rows()->findChildren<QPushButton*>("LayerName").value(0)->click();
      std::cerr << "LAY selectors " << wp->CurrentField().toStdString() << " / " << wp->findChild<QComboBox*>("PlotStyle")->currentText().toStdString() << " / " << wp->SpinSelector()->currentText().toStdString() << std::endl;
      say("chosen");
      wp->RebuildLayers(false); say("rebuilt");   // as at the end of an SCF: shown layers again, hidden ones wait
      std::cerr << "LAY selectors-after " << wp->CurrentField().toStdString() << std::endl;
      const std::string out = std::string(chk) + ".layers.agvchk";
      wp->StoreLayers(true); const QStringList recipe = QString::fromStdString(agv.qm->results.settings["rendering_layers"]).split('\n');
      std::cerr << "LAY saved " << Checkpoint::Save(agv.qm, out.c_str(), &err) << std::endl; wp->StoreLayers(false);
      wp->plotter->Clear(); say("cleared");
      std::cerr << "LAY reread " << Checkpoint::Load(agv.qm, out.c_str(), &err) << std::endl; wp->LoadedCheckpoint(); say("reopened");
      rows()->findChildren<QToolButton*>("LayerEye").value(1)->click(); say("computed");
      rows()->findChildren<QToolButton*>("LayerRemove").value(0)->click(); say("removed");
      wp->findChild<QDoubleSpinBox*>("PlotMesh")->setValue(0.45); say("rebox");   // a new box: layers wait for their eye
      wp->findChild<QPushButton*>("LayerClear")->click(); say("clearall");
      {   // recipes from a foreign .agvchk: bad cells are refused, a name in lower case is accepted, a value the selectors cannot take never builds
        const QStringList cell = recipe.value(1).split('\t');
        const auto with = [&](int i, const QString& v) { QStringList c = cell; c[i] = v; return c.join('\t'); };
        agv.qm->results.settings["rendering_layers"] = QStringList({with(0, cell.value(0).toLower()), with(5, "5000"), with(11, "-3"), with(7, "nan"), cell.mid(0, 16).join('\t')}).join('\n').toStdString();
        wp->LoadedCheckpoint(); say("decoded");
        rows()->findChildren<QToolButton*>("LayerEye").value(1)->click(); say("refused");
      }
      if (const char* png = getenv("AGAVE_SELFTEST_LAYERSHOT"))
      {
        Checkpoint::Load(agv.qm, out.c_str(), &err); wp->LoadedCheckpoint(); rows()->findChildren<QToolButton*>("LayerEye").value(1)->click();
        pick("PARTICLE DENSITY"); channel("Total"); build->click();
        agv.resize(1500, 950); QCoreApplication::processEvents(); wp->layout()->activate(); QWidget* box = wp->findChild<QWidget*>("LayerList"); box->grab().save(QString::fromLocal8Bit(png));   // activate: the dock is hidden in this run and Qt lays out only shown widgets
      }
    }
    if (const char* pre = getenv("AGAVE_SELFTEST_VIEWSHOT"))   // real-GL check: what the visor draws, whole window and framebuffer
    {
      agv.resize(1500, 950); agv.show();
      { QEventLoop loop; QTimer::singleShot(3000, &loop, &QEventLoop::quit); loop.exec(); }
      agv.grab().save(QString(pre) + "_window.png");
      if (agv.viewer) { QString e; const bool ok = agv.viewer->SaveImage(QString(pre) + "_saveimage.png", 1, true, &e); std::cerr << "VIEWSHOT SaveImage " << ok << " " << e.toStdString() << std::endl; }
      if (QScreen* sc = QGuiApplication::primaryScreen()) { sc->grabWindow(agv.winId()).save(QString(pre) + "_screen.png"); if (agv.viewer) sc->grabWindow(agv.viewer->winId()).save(QString(pre) + "_screenviewer.png"); }
      if (agv.viewer) { QImage fb = agv.viewer->Grab(); fb.save(QString(pre) + "_viewer.png");
        { agv.viewer->makeCurrent(); const GLubyte *r=glGetString(GL_RENDERER),*v=glGetString(GL_VERSION); std::cerr << "VIEWSHOT gl " << (r?(const char*)r:"?") << " | " << (v?(const char*)v:"?") << " | err " << glGetError() << " | ctx " << (agv.viewer->context()?agv.viewer->context()->format().majorVersion():-1) << "." << (agv.viewer->context()?agv.viewer->context()->format().minorVersion():-1) << " rgba " << agv.viewer->format().rgba() << " alpha " << agv.viewer->format().alpha() << std::endl; }
        { agv.viewer->makeCurrent(); GLubyte px[4]={9,9,9,9}; glClearColor(1,0,0,1); glClear(GL_COLOR_BUFFER_BIT); glFinish(); glReadPixels(100,100,1,1,GL_RGBA,GL_UNSIGNED_BYTE,px);
          std::cerr << "VIEWSHOT direct-clear red -> " << int(px[0]) << "," << int(px[1]) << "," << int(px[2]) << "," << int(px[3]) << " fbo " << agv.viewer->context()->isValid() << std::endl;
          agv.viewer->updateGL(); glFinish(); glReadPixels(100,100,1,1,GL_RGBA,GL_UNSIGNED_BYTE,px);
          { const int W=agv.viewer->width(),H=agv.viewer->height(); std::vector<unsigned char> buf(size_t(W)*H*4); glReadPixels(0,0,W,H,GL_RGBA,GL_UNSIGNED_BYTE,buf.data());
            QImage im(buf.data(),W,H,QImage::Format_RGBA8888); im.mirrored(false,true).save(QString(pre)+"_readpix.png"); } std::cerr << "VIEWSHOT after paintGL -> " << int(px[0]) << "," << int(px[1]) << "," << int(px[2]) << "," << int(px[3]) << std::endl; }
        std::cerr << "VIEWSHOT platform " << QGuiApplication::platformName().toStdString() << " viewer " << agv.viewer->width() << "x" << agv.viewer->height() << " valid " << agv.viewer->isValid() << std::endl; }
      return 0;
    }
    if (const char* spec = getenv("AGAVE_SELFTEST_FIELDVIEW"))   // "prefijo|campo:particula:iso;campo:particula:iso": SCF real, capas en estilo Translucent, imagen del visor
    {
      agv.show(); QCoreApplication::processEvents();
      WinSCF* scf = agv.winqm->winscf;
      { QEventLoop loop; QObject::connect(scf, &WinSCF::runStateChanged, &loop, [&](bool on) { if (!on) loop.quit(); });
        QTimer::singleShot(300000, &loop, &QEventLoop::quit); scf->Setup(); scf->Go(); if (scf->Running()) loop.exec(); }
      std::cerr << "FIELDVIEW converged " << agv.qm->scf->Converged() << std::endl;
      WinPlot* wp = agv.winplot; QPushButton* build = wp->findChild<QPushButton*>("PlotBuild"); wp->LoadedCheckpoint(); MoleculeBox(wp);
      const QStringList parts = QString(spec).split('|'); const QString prefix = parts[0];
      if (QComboBox* st = wp->findChild<QComboBox*>("PlotStyle")) { st->setCurrentText("Translucent"); wp->plotter->ChangeStyle("Translucent"); }
      for (const QString& item : parts[1].split(';')) {
        const QStringList f = item.split(':');
        std::cerr << "FIELDVIEW select " << f[0].toStdString() << " " << wp->SelectField(f[0].toStdString().c_str()) << std::endl;
        if (f.size() > 1 && !f[1].isEmpty()) if (QComboBox* c = wp->findChild<QComboBox*>("PlotParticle")) { c->setCurrentIndex(c->findText(f[1], Qt::MatchContains)); wp->ChangeSpecies(c->currentText()); wp->UpdateFieldControls(); }
        if (f.size() > 2)   // the value of the column of that particle
        { const QString who = f[1].isEmpty() ? QString() : f[1];
          QDoubleSpinBox* box = wp->findChild<QDoubleSpinBox*>(who.isEmpty() || who.startsWith("Electron", Qt::CaseInsensitive) ? QString("PlotIsoPositive") : "PlotIso" + who);
          if (box) box->setValue(f[2].toDouble()); }
        const size_t before = wp->layers.size(); build->click(); QCoreApplication::processEvents();
        std::cerr << "FIELDVIEW built " << (wp->layers.size() > before) << " layers " << wp->layers.size() << " surfaces " << wp->plotter->NSurf() << std::endl;
      }
      QString e; agv.viewer->SaveImage(prefix + "_viewer.png", 1, false, &e); std::cerr << "FIELDVIEW image " << e.toStdString() << std::endl;
      return 0;
    }
    if (getenv("AGAVE_SELFTEST_CAMPOS"))   // campos: Final − initial, rango, camara y caja tras un SCF real
    {
      agv.show(); QCoreApplication::processEvents();
      WinSCF* scf = agv.winqm->winscf; WinPlot* wp = agv.winplot;
      { QEventLoop loop; QObject::connect(scf, &WinSCF::runStateChanged, &loop, [&](bool on) { if (!on) loop.quit(); });
        QTimer::singleShot(300000, &loop, &QEventLoop::quit); scf->Setup(); scf->Go(); if (scf->Running()) loop.exec(); }
      std::cerr << "CAMPOS converged " << agv.qm->scf->Converged() << std::endl;
      QPushButton* build = wp->findChild<QPushButton*>("PlotBuild"); QDoubleSpinBox* lo = wp->findChild<QDoubleSpinBox*>("PlotMin");
      QDoubleSpinBox* hi = wp->findChild<QDoubleSpinBox*>("PlotMax");
      wp->LoadedCheckpoint(); MoleculeBox(wp);
      const auto type = [&](const char* name) { QComboBox* c = wp->findChild<QComboBox*>("PlotType"); c->setCurrentIndex(c->findText(name)); wp->plotter->ChangeType(name); };
      const auto scale = [&](const char* what) { std::cerr << std::setprecision(10) << "CAMPOS " << what << " min " << lo->value() << " max " << hi->value() << std::endl; };
      const auto field = [&](const char* what) { const Surface* s = wp->plotter->NSurf() ? wp->plotter->surface.back() : nullptr;
        std::cerr << std::setprecision(10) << "CAMPOS range-" << what << " " << (s ? s->Minimum() : 0.0) << " " << (s ? s->Maximum() : 0.0) << std::endl; };
      std::cerr << "CAMPOS initial " << agv.qm->results.initial_state.size() << std::endl;
      wp->SelectField("PARTICLE DENSITY"); build->click(); const double finalMax = wp->plotter->adjust_max;
      if (!agv.qm->results.initial_state.empty())   // without it the button would open a modal box
      {
        wp->SelectEndpoint(1); wp->SelectField("PARTICLE DENSITY"); build->click(); const double initialMax = wp->plotter->adjust_max; wp->SelectEndpoint(0);
        std::cerr << "CAMPOS endpoints final " << finalMax << " initial " << initialMax << std::endl;
        wp->SelectField("PARTICLE DENSITY"); const size_t before = wp->layers.size();
        QComboBox* state = wp->findChild<QComboBox*>("PlotEndpoint"); state->setCurrentIndex(2); build->click(); state->setCurrentIndex(0);
        QCoreApplication::processEvents();
        std::cerr << "CAMPOS difference " << (wp->layers.size() - before) << " " << (wp->layers.empty() ? "" : wp->layers.back().key.toStdString()) << std::endl;
      }
      wp->plotter->Clear(); wp->SelectField("KINETIC ENERGY DENSITY"); lo->setValue(-1.0); hi->setValue(1.0); wp->SelectField("PARTICLE DENSITY"); type("Contours"); scale("before");
      build->click(); scale("contours"); field("contours");
      wp->SelectField("WEIZSAECKER KINETIC DENSITY"); scale("other"); build->click(); scale("other-built"); field("other-built");
      wp->SelectField("PARTICLE DENSITY"); lo->setValue(-0.5); hi->setValue(2.5); build->click(); scale("touched");
      wp->findChild<QPushButton*>("LayerClear")->click(); wp->plotter->Clear(); type("Isosurface");
      Viewer* v = agv.viewer; v->ResetRotation(); v->trans[0] = 0.0; v->FitToScene();   // as an input just opened
      const QString shot = QString(getenv("AGAVE_SELFTEST_CAMPOS")) + "_view.png";
      const auto clipped = [&]() { QString e; v->SaveImage(shot, 1, false, &e); const QImage im(shot); int n = 0;   // pixels on the border that are not the white canvas
        for (int x = 0; x < im.width(); x++) for (int y : {0, im.height() - 1}) n += im.pixel(x, y) != qRgb(255, 255, 255);
        for (int y = 0; y < im.height(); y++) for (int x : {0, im.width() - 1}) n += im.pixel(x, y) != qRgb(255, 255, 255); return n; };
      wp->SelectField("PARTICLE DENSITY"); build->click(); QCoreApplication::processEvents();
      const int cut = clipped(); std::cerr << "CAMPOS clipped " << cut << std::endl;
      v->Rotate(40.0, 0.0, 1.0, 0.0); v->scale = 0.6; v->trans[0] = 0.25; v->Redraw();
      GLdouble r0[16]; std::copy(v->rot, v->rot + 16, r0); const double s0 = v->scale, t0 = v->trans[0];
      wp->SelectField("ORBITAL WAVEFUNCTION"); wp->findChild<QSpinBox*>("PlotOrbital")->setValue(1); build->click(); QCoreApplication::processEvents();
      bool same = v->scale == s0 && v->trans[0] == t0; for (int i = 0; i < 16; i++) same = same && v->rot[i] == r0[i];
      std::cerr << "CAMPOS camera " << same << " layers " << wp->layers.size() << std::endl;
      std::cerr << "CAMPOS box " << wp->findChild<QLabel*>("BoxInfo")->text().toStdString() << std::endl;
      return 0;
    }
    if (getenv("AGAVE_SELFTEST_CDFT"))   // Conceptual DFT tab: real SCF on the worker, then the tab's own button, tree and tables dumped
    {
      agv.show(); QCoreApplication::processEvents();
      WinSCF* scf = agv.winqm->winscf; WinADPT* wpr = agv.winqm->winadpt;
      { QEventLoop loop; QObject::connect(scf, &WinSCF::runStateChanged, &loop, [&](bool on) { if (!on) loop.quit(); });
        QTimer::singleShot(300000, &loop, &QEventLoop::quit); scf->Setup(); scf->Go(); if (scf->Running()) loop.exec(); }
      std::cerr << "CDFT converged " << agv.qm->scf->Converged() << std::endl;
      QPushButton* b = wpr->findChild<QPushButton*>("ConceptualCompute"); QTreeWidget* tr = wpr->findChild<QTreeWidget*>("ConceptualTree");
      QTableWidget* ta = wpr->findChild<QTableWidget*>("ConceptualAtoms"); QTableWidget* ts = wpr->findChild<QTableWidget*>("ConceptualSpecies");
      if (!b || !tr || !ta || !ts) { std::cerr << "CDFT missing" << std::endl; return 1; }
      if (QCheckBox* dc = wpr->findChild<QCheckBox*>("ConceptualDelta")) dc->setChecked(std::string(getenv("AGAVE_SELFTEST_CDFT")) == "delta");
      b->click(); QCoreApplication::processEvents();
      { WinPlot* wp = agv.winplot; QPushButton* build = wp->findChild<QPushButton*>("PlotBuild"); wp->LoadedCheckpoint(); MoleculeBox(wp);
        for (const char* f : {"FUKUI REMOVAL", "FUKUI ADDITION", "SOFTNESS REMOVAL", "SOFTNESS ADDITION", "SOFTNESS AVERAGE"}) { const size_t before = wp->layers.size(); std::cerr << "CDFT select " << f << " " << wp->SelectField(f) << std::endl; wp->findChild<QDoubleSpinBox*>("PlotIsoPositive")->setValue(0.02); if (build) build->click(); QCoreApplication::processEvents();
          std::cerr << "CDFT field " << f << " built " << (wp->layers.size() > before) << std::endl; } }
      if (QPushButton* og = wpr->findChild<QPushButton*>("AdptOrbitalGo")) { if (QSpinBox* ob = wpr->findChild<QSpinBox*>("AdptOrbital")) ob->setValue(5); og->click(); }
      if (QPushButton* pg = wpr->findChild<QPushButton*>("AdptPolarGo")) pg->click();
      if (QLabel* l = wpr->findChild<QLabel*>("AdptOrbitalResult")) std::cerr << "CDFT orbital | " << l->text().toStdString() << std::endl;
      if (QLabel* l = wpr->findChild<QLabel*>("AdptAlphaResult")) std::cerr << "CDFT alpha | " << l->text().toStdString() << std::endl;
      std::function<void(QTreeWidgetItem*,int)> dump = [&](QTreeWidgetItem* it, int d) {
        std::cerr << "CDFT tree " << d << " |"; for (int k = 0; k < 5; k++) std::cerr << " " << it->text(k).toStdString() << " |"; std::cerr << std::endl;
        for (int k = 0; k < it->childCount(); k++) dump(it->child(k), d + 1); };
      for (int i = 0; i < tr->topLevelItemCount(); i++) dump(tr->topLevelItem(i), 0);
      for (int r = 0; r < ta->rowCount(); r++) { std::cerr << "CDFT atom"; for (int k = 0; k < ta->columnCount(); k++) std::cerr << " | " << ta->item(r, k)->text().toStdString(); std::cerr << std::endl; }
      for (int r = 0; r < ts->rowCount(); r++) { std::cerr << "CDFT species"; for (int k = 0; k < ts->columnCount(); k++) std::cerr << " | " << ts->item(r, k)->text().toStdString(); std::cerr << std::endl; }
      if (const char* png = getenv("AGAVE_SELFTEST_FULLSHOT")) { agv.resize(1500, 950); QCoreApplication::processEvents(); agv.grab().save(png); }
      if (const char* png = getenv("AGAVE_SELFTEST_CDFTSHOT")) { for (QTabWidget* t : wpr->findChildren<QTabWidget*>()) for (int i = 0; i < t->count(); i++) if (t->tabText(i) == "DFT conceptual") t->setCurrentIndex(i); wpr->resize(980, 860); wpr->show(); QCoreApplication::processEvents(); wpr->grab().save(png); }
      if (const char* png = getenv("AGAVE_SELFTEST_CDFTSHOT")) { QString e; agv.viewer->SaveImage(QString(png)+"_viewer.png",1,false,&e); std::cerr << "CDFT viewer image " << e.toStdString() << " surfaces " << agv.winplot->plotter->NSurf() << std::endl; }
    }
    if (const char* chk = getenv("AGAVE_SELFTEST_LIVE"))   // Gate U3c-1b: layers updated while a real SCF runs on its worker, frames, the slider, one frame per OPT step
    {
      agv.show(); QCoreApplication::processEvents();
      WinPlot* wp = agv.winplot; WinSCF* scf = agv.winqm->winscf; std::string err;
      const auto say = [&](const char* what) { QCoreApplication::processEvents(); std::cerr << "LIVE " << what << " | " << wp->DescribeFrames().toStdString() << " | " << wp->DescribeLayers().toStdString() << std::endl; };
      const auto pick = [&](const char* field) { wp->SelectField(field); };
      const auto channel = [&](const char* name) { QComboBox* c = wp->SpinSelector(); c->setCurrentIndex(c->findText(name)); wp->ChangeSpin(name); wp->UpdateFieldControls(); };
      const auto go = [&]() {   // to the end of the run, through the worker thread and the queued snapshots
        QEventLoop loop; QObject::connect(scf, &WinSCF::runStateChanged, &loop, [&](bool on) { if (!on) loop.quit(); });
        QTimer::singleShot(300000, &loop, &QEventLoop::quit); scf->Go(); if (scf->Running()) loop.exec();
        int updates = 0; std::string at; for (const QString& l : agv.findChild<QPlainTextEdit*>("ProofStream")->toPlainText().section("[RUN ] start", -1).split('\n').filter("Layers updated")) { updates++; at.insert(0, l.section("cycle ", 1).section(' ', 0, 0).toStdString()); }
        std::cerr << "LIVE run cycles " << agv.qm->scf->Cycle() << " converged " << agv.qm->scf->Converged() << " updates " << updates << " held [" << at << "]" << std::endl;
      };
      QPushButton* build = wp->findChild<QPushButton*>("PlotBuild"); QSpinBox* every = agv.findChild<QSpinBox*>("LayerEvery"); QSlider* slider = agv.findChild<QSlider*>("LayerFrame");
      if (!build || !every || !slider) { std::cerr << "LIVE missing" << std::endl; return 1; }
      std::cerr << "LIVE read " << Checkpoint::Load(agv.qm, chk, &err) << std::endl; wp->LoadedCheckpoint(); MoleculeBox(wp);
      pick("PARTICLE DENSITY"); build->click();
      pick("ORBITAL WAVEFUNCTION"); channel("Alpha"); wp->findChild<QSpinBox*>("PlotOrbital")->setValue(3); build->click();
      wp->findChild<QWidget*>("LayerRows")->findChildren<QToolButton*>("LayerEye").value(1)->click(); say("built");   // the orbital layer is hidden
      std::cerr << "LIVE wall-far [" << wp->WallWarning().toStdString() << "]" << std::endl;
      every->setValue(2); scf->Setup(); say("setup");
      go(); say("ran");
      slider->setValue(0); say("first");
      slider->setValue(slider->maximum()); say("last");
      every->setValue(0); scf->Setup(); go(); say("endonly");
      {   // Step after Setup: one cycle, and the wanted layer is built from it
        scf->Setup(); QEventLoop loop; QObject::connect(scf, &WinSCF::runStateChanged, &loop, [&](bool on) { if (!on) loop.quit(); });
        QTimer::singleShot(300000, &loop, &QEventLoop::quit); scf->Step(); if (scf->Running()) loop.exec(); say("stepped");
        go();
      }
      agv.winqm->winopt->Setup(); agv.winqm->winopt->Step(); say("opt");
      agv.sys->mol->atom[0]->x += 4.2; std::cerr << "LIVE wall-near [" << wp->WallWarning().toStdString() << "]" << std::endl; agv.sys->mol->atom[0]->x -= 4.2;
      agv.wingeo->GeometryChanged(); say("edited");
    }
    if (const char* chk = getenv("AGAVE_SELFTEST_FIELDS"))   // Gate U3c-2: the five field subsections and the selectors each field leaves, before and after an .agvchk
    {
      agv.show(); QCoreApplication::processEvents();
      WinPlot* wp = agv.winplot; std::string err;
      const auto say = [&](const std::string& what) { QCoreApplication::processEvents(); std::cerr << "FLD " << what << " | " << wp->DescribeFields().toStdString() << std::endl; };
      const auto channel = [&](const char* name) { QComboBox* c = wp->SpinSelector(); c->setCurrentIndex(c->findText(name)); wp->ChangeSpin(name); wp->UpdateFieldControls(); };
      QPushButton* build = wp->findChild<QPushButton*>("PlotBuild");
      if (!build || !wp->findChild<QComboBox*>("PlotOrbitalList") || agv.findChild<QWidget*>("SpinChannel")) { std::cerr << "FLD missing" << std::endl; return 1; }
      say("start");
      std::cerr << "FLD read " << Checkpoint::Load(agv.qm, chk, &err) << std::endl; wp->LoadedCheckpoint(); MoleculeBox(wp);
      say("loaded");
      for (QListWidget* list : wp->findChildren<QListWidget*>()) for (int i = 0; i < list->count(); i++) if (!list->item(i)->isHidden() && (list->item(i)->flags() & Qt::ItemIsEnabled))
      {   // every listed field, with the selectors it leaves
        const std::string name = list->item(i)->text().replace(' ', '_').toStdString();
        std::cerr << "FLD select " << wp->SelectField(list->item(i)->text()) << std::endl;
        if (QComboBox* p = wp->findChild<QComboBox*>("PlotParticle")) if (p->currentIndex() > 0) { p->setCurrentIndex(0); emit p->activated(0); }   // the first particle, whatever the field before left
        say("pick:" + name);
        const size_t before = wp->layers.size(); wp->findChild<QDoubleSpinBox*>("PlotIsoPositive")->setValue(name.find("POTENTIAL") == std::string::npos ? 0.02 : 5.0); build->click();   // a listed field must build
        std::cerr << "FLD built " << name << " " << (wp->layers.size() > before) << std::endl;
        if (QComboBox* p = wp->findChild<QComboBox*>("PlotParticle")) for (int k = 1; k < p->count() && !p->isHidden(); k++)
        { p->setCurrentIndex(k); emit p->activated(k); say("pick:" + name + ":" + p->currentText().toStdString()); }
      }
      wp->plotter->Clear(); wp->findChild<QDoubleSpinBox*>("PlotIsoPositive")->setValue(0.02);
      wp->SelectField("ORBITAL WAVEFUNCTION"); wp->findChild<QSpinBox*>("PlotOrbital")->setValue(2);
      if (wp->SpinSelector()->findText("Beta") >= 0) { channel("Beta"); say("beta"); }   // the number stays across channels
      wp->SelectField("PARTICLE DENSITY"); wp->SelectField("ORBITAL WAVEFUNCTION"); say("entered");   // entering again: Alpha and the HOMO
      QComboBox* orbitals = wp->findChild<QComboBox*>("PlotOrbitalList"); orbitals->setCurrentIndex(0); emit orbitals->activated(0);
      build->click(); wp->SelectField("PARTICLE DENSITY"); build->click();
      std::cerr << "FLD layers | " << wp->DescribeLayers().toStdString() << std::endl;
      QCoreApplication::processEvents(); wp->findChild<QWidget*>("LayerRows")->findChildren<QPushButton*>("LayerName").value(0)->click(); say("chosen");   // the layer puts field, channel and orbital back
      {   // a recipe the loaded calculation cannot give stays listed with its eye disabled; one it can give keeps its eye
        wp->StoreLayers(true); const QString line = QString::fromStdString(agv.qm->results.settings["rendering_layers"]).split('\n').value(1);
        QStringList fukui = line.split('\t'), spin = fukui, far = fukui, gto = fukui; fukui[0] = "FUKUI DUAL"; spin[2] = "Sideways";
        far[0] = "ORBITAL WAVEFUNCTION"; far[2] = "Alpha"; far[5] = "400"; gto[0] = "GTO WAVEFUNCTION"; gto[2] = "Alpha"; gto[5] = "1";   // gto: a channel the field never read
        agv.qm->results.settings["rendering_layers"] = QStringList({line, fukui.join('\t'), spin.join('\t'), far.join('\t'), gto.join('\t')}).join('\n').toStdString();
        wp->LoadedCheckpoint(); QCoreApplication::processEvents();
        std::cerr << "FLD eyes";
        for (QToolButton* eye : wp->findChild<QWidget*>("LayerRows")->findChildren<QToolButton*>("LayerEye")) std::cerr << " " << eye->isEnabled() << "[" << eye->toolTip().toStdString() << "]";
        std::cerr << std::endl;
      }
      if (const char* png = getenv("AGAVE_SELFTEST_FIELDSHOT"))
      {
        wp->findChild<QWidget*>("LayerRows")->findChildren<QToolButton*>("LayerEye").value(0)->click(); wp->SelectField("ORBITAL WAVEFUNCTION");
        agv.resize(1500, 950); QCoreApplication::processEvents(); wp->layout()->activate(); wp->grab().save(QString::fromLocal8Bit(png));
      }
    }
    if (const char* chk = getenv("AGAVE_SELFTEST_PALETTE"))   // Gate U3c-3a: every field colours, the nine palettes, the pair of each particle, the map of a layer through an .agvchk
    {
      agv.show(); QCoreApplication::processEvents();
      WinPlot* wp = agv.winplot; std::string err;
      const auto say = [&](const char* what) { QCoreApplication::processEvents(); std::cerr << "PAL " << what << " | " << wp->DescribeLayers().toStdString() << std::endl; };
      const auto set = [&](const char* box, const QString& text) { QComboBox* c = wp->findChild<QComboBox*>(box); const int i = c->findText(text); c->setCurrentIndex(i); emit c->activated(i); emit c->activated(text); };
      QPushButton* build = wp->findChild<QPushButton*>("PlotBuild"); QComboBox* palette = wp->findChild<QComboBox*>("PlotPalette");
      if (!build || !palette || !wp->findChild<QComboBox*>("PlotScale") || !wp->findChild<QToolButton*>("PlotCustomLow")) { std::cerr << "PAL missing" << std::endl; return 1; }
      std::cerr << "PAL read " << Checkpoint::Load(agv.qm, chk, &err) << std::endl; wp->LoadedCheckpoint(); MoleculeBox(wp);
      std::cerr << "PAL names";
      for (int i = 0; i < palette->count(); i++) std::cerr << " [" << palette->itemText(i).toStdString() << "]" << !palette->itemIcon(i).isNull();
      std::cerr << " default " << palette->currentText().toStdString() << std::endl;
      std::cerr << "PAL icons";   // the middle pixel of each bar of the selector
      for (int i = 0; i < palette->count(); i++) { const QColor c = palette->itemIcon(i).pixmap(48, 12).toImage().pixelColor(24, 6); std::cerr << " " << c.red() << "," << c.green() << "," << c.blue(); }
      std::cerr << std::endl;
      for (int i = 0; i < NPALETTES; i++)
      {   // three samples of each bar
        ColourMap m; m.palette = i; std::cerr << "PAL bar " << i;
        for (double t : {0.0, 0.5, 1.0}) { double c[3]; PaletteRGB(m, t, c); std::cerr << " " << c[0] << "," << c[1] << "," << c[2]; }
        std::cerr << std::endl;
      }
      for (const char* type : {"Coloured Iso-Density", "Coloured Plane"})
      {   // every listed field, of the first particle, must colour both
        wp->plotter->Clear(); set("PlotType", type);
        for (QListWidget* list : wp->findChildren<QListWidget*>()) for (int i = 0; i < list->count(); i++) if (!list->item(i)->isHidden() && (list->item(i)->flags() & Qt::ItemIsEnabled))
        {
          wp->SelectField(list->item(i)->text());
          if (QComboBox* p = wp->findChild<QComboBox*>("PlotParticle")) if (p->currentIndex() > 0) { p->setCurrentIndex(0); emit p->activated(0); }
          const size_t before = wp->layers.size(); build->click();
          std::cerr << "PAL built " << (type[9] == 'I' ? "iso " : "plane ") << list->item(i)->text().replace(' ', '_').toStdString() << " " << (wp->layers.size() > before) << std::endl;
        }
      }
      wp->plotter->Clear(); set("PlotType", "Isosurface"); wp->findChild<QDoubleSpinBox*>("PlotIsoPositive")->setValue(0.02);
      wp->SelectField("ORBITAL WAVEFUNCTION");
      if (QComboBox* p = wp->findChild<QComboBox*>("PlotParticle")) for (int k = 0; k < std::max(1, p->count()); k++)
      {   // the two lobes of an orbital of each particle: the HOMO of the first, the lowest of the others
        if (k < p->count()) { p->setCurrentIndex(k); emit p->activated(k); }
        if (k) { QComboBox* orbitals = wp->findChild<QComboBox*>("PlotOrbitalList"); orbitals->setCurrentIndex(0); emit orbitals->activated(0); }
        build->click();
      }
      say("lobes");
      wp->plotter->Clear(); set("PlotType", "Coloured Plane"); wp->SelectField("PARTICLE DENSITY"); build->click(); say("plane");
      const QString first = wp->layers.back().key; const void* field = wp->plotter->surface.back()->FieldData().get();
      set("PlotPalette", "Viridis"); say("viridis");
      set("PlotScale", "Signed log"); say("log");
      { double c[3]; wp->plotter->ColourAt(wp->plotter->surface.back()->scale[1], c); std::cerr << "PAL legend " << c[0] << "," << c[1] << "," << c[2] << " same-field " << (wp->plotter->surface.back()->FieldData().get() == field) << std::endl; }
      wp->SelectField("KINETIC ENERGY DENSITY"); build->click();   // a second mapped layer: now the chosen one
      set("PlotPalette", "Custom"); wp->CustomColour(0, QColor(255, 255, 0)); wp->CustomColour(1, QColor(0, 0, 0)); say("custom");
      std::cerr << "PAL buttons " << !wp->findChild<QToolButton*>("PlotCustomLow")->isHidden() << std::endl;
      wp->ChooseLayer(first);
      std::cerr << "PAL chosen " << palette->currentText().toStdString() << " / " << wp->findChild<QComboBox*>("PlotScale")->currentText().toStdString() << " buttons " << !wp->findChild<QToolButton*>("PlotCustomLow")->isHidden() << std::endl;
      wp->RebuildLayers(false); say("rebuilt");   // as at the end of an SCF: each layer keeps its own map
      const std::string out = std::string(chk) + ".palette.agvchk";
      wp->StoreLayers(true); const QStringList recipe = QString::fromStdString(agv.qm->results.settings["rendering_layers"]).split('\n');
      std::cerr << "PAL cells " << recipe.value(0).split('\t').size() << " saved " << Checkpoint::Save(agv.qm, out.c_str(), &err) << std::endl; wp->StoreLayers(false);
      wp->plotter->Clear();
      std::cerr << "PAL reread " << Checkpoint::Load(agv.qm, out.c_str(), &err) << std::endl; wp->LoadedCheckpoint(); say("reopened");
      for (QToolButton* eye : wp->findChild<QWidget*>("LayerRows")->findChildren<QToolButton*>("LayerEye")) { eye->click(); QCoreApplication::processEvents(); break; }
      say("computed");
      {   // a recipe of before this gate (19 cells) loads as Thermal and linear; a wrong count or a wrong palette is refused
        const QStringList cell = recipe.value(0).split('\t');
        const auto with = [&](int i, const QString& v) { QStringList c = cell; c[i] = v; return c.join('\t'); };
        agv.qm->results.settings["rendering_layers"] = QStringList({cell.mid(0, 19).join('\t'), cell.mid(0, 20).join('\t'), with(19, "99"), with(19, "-1"), with(20, "3"), with(21, "nan"), with(24, "1.5"), with(26, "x")}).join('\n').toStdString();
        wp->LoadedCheckpoint(); say("old");
      }
      if (const char* png = getenv("AGAVE_SELFTEST_PALETTESHOT"))
      {
        Checkpoint::Load(agv.qm, out.c_str(), &err); wp->LoadedCheckpoint();
        for (QToolButton* eye : wp->findChild<QWidget*>("LayerRows")->findChildren<QToolButton*>("LayerEye")) { eye->click(); QCoreApplication::processEvents(); }
        agv.resize(1500, 950); QCoreApplication::processEvents(); wp->layout()->activate(); wp->grab().save(QString::fromLocal8Bit(png));
      }
    }
    if (const char* png = getenv("AGAVE_SELFTEST_BAND"))   // System band: press its keys, report, and grab it
    {
      agv.show(); QCoreApplication::processEvents();   // widgets only record geometry edits while visible
      auto key = [&](const char* n) { if (QToolButton* b = agv.findChild<QToolButton*>(n)) b->click(); else if (QAction* a = agv.findChild<QAction*>(n)) a->trigger(); else std::cerr << "BAND missing " << n << std::endl; };
      { QShowEvent shown; QApplication::sendEvent(agv.wingeo,&shown); }   // geometry edits are recorded while the Builder is open
      const size_t n = agv.wingeo->mol->atom.size();
      agv.wingeo->RememberGeometry(); delete agv.wingeo->mol->atom.back(); agv.wingeo->mol->atom.pop_back();
      key("GeoUndo"); std::cerr << "BAND undo " << agv.wingeo->mol->atom.size() << "/" << n << std::endl;
      key("GeoRedo"); std::cerr << "BAND redo " << agv.wingeo->mol->atom.size() << "/" << n - 1 << std::endl;
      key("GeoUndo");
      key("GeoFix"); std::cerr << "BAND axes-without-selection " << agv.qm->scan->axes.size() << std::endl;
      agv.viewer->SetSelection({0, 1}); key("GeoFix"); std::cerr << "BAND axes-distance " << agv.qm->scan->axes.size() << std::endl;
      agv.viewer->SetSelection({0, 1, 2}); key("GeoFix"); std::cerr << "BAND axes-angle " << agv.qm->scan->axes.size() << std::endl;
      agv.viewer->SetSelection({0, 1}); key("GeoFix"); std::cerr << "BAND axes-replace " << agv.qm->scan->axes.size() << std::endl;
      key("GeoCoords"); std::cerr << "BAND zmat " << agv.wingeo->ZMatrixMode() << std::endl;
      key("GeoCoords"); std::cerr << "BAND cart " << !agv.wingeo->ZMatrixMode() << std::endl;
      std::cerr << "BAND palette-before " << agv.wingeo->PaletteVisible() << std::endl; key("DrawAtom"); std::cerr << "BAND palette " << agv.wingeo->PaletteVisible() << " checked " << agv.findChild<QToolButton*>("DrawAtom")->isChecked() << std::endl;
      { // a new edit ends the redo branch
        agv.wingeo->RememberGeometry(); const size_t k = agv.wingeo->mol->atom.size(); key("GeoRedo");
        std::cerr << "BAND redo-cleared " << (agv.wingeo->mol->atom.size() == k) << std::endl;
      }
      { // an axis naming a removed atom is dropped; the one that still holds stays
        const size_t before = agv.qm->scan->axes.size();
        delete agv.wingeo->mol->atom.back(); agv.wingeo->mol->atom.pop_back(); agv.wingeo->GeometryChanged();
        std::cerr << "BAND axes-pruned " << before << "->" << agv.qm->scan->axes.size() << std::endl;
      }
      { if (QAction* a = agv.findChild<QAction*>("FileSaveAll")) a->trigger(); else std::cerr << "BAND missing BandSaveAll" << std::endl; }
      if (QLabel* st = agv.findChild<QLabel*>("GeoStatus")) std::cerr << "BAND status " << st->text().toStdString() << std::endl;
      QWidget* geo = agv.wingeo; QActionGroup* files = agv.findChild<QActionGroup*>("FileActions");
      if (InputBuilder* ib = agv.findChild<InputBuilder*>()) { ib->SetRunning(true); std::cerr << "BAND locked " << (!geo->isEnabledTo(agv.findChild<InputBuilder*>()) && !files->isEnabled()) << std::endl; ib->SetRunning(false); std::cerr << "BAND unlocked " << (geo->isEnabledTo(agv.findChild<InputBuilder*>()) && files->isEnabled()) << std::endl; }
      agv.wingeo->grab().save(QString::fromLocal8Bit(png));
    }
    if (const char* chk = getenv("AGAVE_SELFTEST_ALERTS"))   // Gate U3c-3b: alerts above the Rendering layers, from real SCF runs and the real signals of the other methods
    {
      agv.show(); QCoreApplication::processEvents();
      WinSCF* scf = agv.winqm->winscf; std::string err;
      QWidget* strip = agv.winplot->findChild<QWidget*>("RenderingAlerts"); QWidget* tel = agv.findChild<QWidget*>("Telemetry");
      QTabWidget* tabs = tel ? tel->findChild<QTabWidget*>() : 0;
      if (!strip || !tabs) { std::cerr << "ALR missing" << std::endl; return 1; }
      const auto say = [&](const char* what) { QCoreApplication::processEvents(); std::cerr << "ALR " << what << " shown " << strip->isVisibleTo(agv.winplot);
        for (QPushButton* b : strip->findChildren<QPushButton*>("StateAlert")) std::cerr << " | " << b->property("state").toInt() << " " << b->text().toStdString() << (b->toolTip().isEmpty() ? " [no reason]" : "");
        std::cerr << std::endl; };
      int during = 0;   // alerts seen while an SCF runs: must stay none
      QObject::connect(scf, &WinSCF::snapshotAccepted, strip, [&](SCFSnapshotPtr) { during += strip->findChildren<QPushButton*>("StateAlert").size(); });
      const auto go = [&]() {
        QEventLoop loop; QObject::connect(scf, &WinSCF::runStateChanged, &loop, [&](bool on) { if (!on) loop.quit(); });
        QTimer::singleShot(300000, &loop, &QEventLoop::quit); scf->Setup(); scf->Go(); if (scf->Running()) loop.exec();
        std::cerr << "ALR run cycles " << agv.qm->scf->Cycle() << " converged " << agv.qm->scf->Converged() << " during " << during << std::endl;
      };
      const auto load = [&](const char* what) {   // the notifications Agave::ReadFile sends after a .agvchk
        std::cerr << "ALR read " << Checkpoint::Load(agv.qm, chk, &err) << std::endl;
        agv.winqm->winscf->LoadedCheckpoint(); emit agv.winqm->winprop->checkpointLoaded(); agv.winqm->winangular->LoadedCheckpoint(); agv.winplot->LoadedCheckpoint(); say(what); };
      say("idle");
      load("loaded");
      agv.qm->scf->SetMaxCycles(2); go(); say("halted");
      agv.qm->scf->SetMaxCycles(200); agv.qm->scf->spin_contamination_tolerance = 1e-12; go(); say("contaminated");
      tabs->setCurrentIndex(2); if (QPushButton* b = strip->findChildren<QPushButton*>("StateAlert").value(0)) b->click(); QCoreApplication::processEvents();
      std::cerr << "ALR clicked tab " << tabs->currentIndex() << std::endl;
      agv.winqm->SetTaskMode(agv.winqm->winopt, true); say("opt-running");
      OptSnapshot o; o.cycle = 3; o.energy = -1.5; o.max_force = 2e-3; o.tol_max_force = 4.5e-4; o.rms_force = 1e-4; o.tol_rms_force = 3e-4;
      o.max_disp = 1e-4; o.tol_max_disp = 1.8e-3; o.rms_disp = 5e-5; o.tol_rms_disp = 1.2e-3; o.done = true; o.converged = false;
      emit agv.winqm->winopt->stepDone(o); agv.winqm->SetTaskMode(agv.winqm->winopt, false); say("opt");
      agv.winqm->SetTaskMode(agv.winqm->winangular, true);
      AngularSnapshot an; an.stage = 2; emit agv.winqm->winangular->progressChanged(an); say("angular-running");
      an.done = an.ok = true; an.terms = 10; an.failing = 2; an.max_error = 3e-4; an.tolerance = 1e-5;
      emit agv.winqm->winangular->progressChanged(an); agv.winqm->SetTaskMode(agv.winqm->winangular, false); say("angular");
      agv.winqm->SetTaskMode(agv.winqm->winprop, true);
      MP2Snapshot m; m.done = m.completed = true; m.energy = -76.2; m.correlation = -0.2; m.status = "COMPLETED"; m.stability = "STABILITY_NOT_AVAILABLE";
      m.min_denominator = 0.5; m.tol_denominator = 1e-2; m.max_amplitude = 0.01; m.tol_amplitude = 0.1; m.tol_nonperturbative = 0.5;
      m.spin_contamination = 0.2; m.tol_spin = 1e-6; m.sector_sum_error = 1e-3; m.tol_sector_sum = 1e-10; m.audit_pass = false;
      emit agv.winqm->winprop->mp2Progress(m); agv.winqm->SetTaskMode(agv.winqm->winprop, false); say("mp2");
      agv.winqm->SetTaskMode(agv.winqm->winopt, true); agv.winqm->SetTaskMode(agv.winqm->winopt, false); agv.winqm->SetTaskMode(agv.winqm->winopt, true); say("restarted");
      agv.winqm->SetTaskMode(agv.winqm->winopt, false); say("ended");
      if (const char* base = getenv("AGAVE_SELFTEST_ALERTS_G1PP"))   // tables of a run batch graded Warning
      {
        agv.winqm->SetTaskMode(agv.winqm->winprop, true); emit agv.winqm->winprop->propagatorEvent("start", "MODEL", QString()); say("g1pp-running");
        agv.winqm->SetTaskMode(agv.winqm->winprop, false); emit agv.winqm->winprop->propagatorEvent("finished", base, "Warning"); say("g1pp");
        agv.winqm->SetTaskMode(agv.winqm->winprop, true); emit agv.winqm->winprop->propagatorEvent("start", "MODEL", QString());
        agv.winqm->SetTaskMode(agv.winqm->winprop, false); emit agv.winqm->winprop->propagatorEvent("finished", QString(base) + "_none", "Cancelled"); say("g1pp-cancelled");
      }
      agv.winqm->SetTaskMode(agv.winqm->winprop, true);
      m.spin_contamination = 0.0; m.sector_sum_error = 1e-12; m.audit_pass = true;   // nothing fails: only the unavailable stability is PARTIAL
      emit agv.winqm->winprop->mp2Progress(m); agv.winqm->SetTaskMode(agv.winqm->winprop, false); say("mp2-partial");
      if (const char* png = getenv("AGAVE_SELFTEST_ALERTSHOT")) { agv.resize(1500, 950); QCoreApplication::processEvents(); agv.winplot->layout()->activate(); agv.winplot->grab().save(QString::fromLocal8Bit(png)); }
      load("reloaded");
    }
    if (const char* chk = getenv("AGAVE_SELFTEST_LIGHT"))   // Gate U3c-3b: gloss, azimuth and elevation of the Light box move the light the viewer draws with
    {
      agv.show(); agv.resize(1500, 950); QCoreApplication::processEvents();
      WinPlot* wp = agv.winplot; Viewer* v = agv.viewer; std::string err;
      QSlider* knob[3] = {wp->findChild<QSlider*>("LightGloss"), wp->findChild<QSlider*>("LightAzimuth"), wp->findChild<QSlider*>("LightElevation")};
      QPushButton* reset = wp->findChild<QPushButton*>("LightReset");
      if (!knob[0] || !knob[1] || !knob[2] || !reset) { std::cerr << "LGT missing" << std::endl; return 1; }
      const auto state = [&](const char* what) { QCoreApplication::processEvents();
        std::cerr << "LGT " << what << " knobs " << knob[0]->value() << "," << knob[1]->value() << "," << knob[2]->value()
                  << " gloss " << wp->plotter->gloss << " light " << v->light_azimuth << "," << v->light_elevation << std::endl; };
      int shiny = 0; for (QCheckBox* c : wp->findChildren<QCheckBox*>()) shiny += c->text() == "Shiny";
      std::cerr << "LGT shiny-boxes " << shiny << std::endl;
      state("default");
      std::cerr << "LGT read " << Checkpoint::Load(agv.qm, chk, &err) << std::endl; wp->LoadedCheckpoint(); MoleculeBox(wp);
      wp->SelectField("PARTICLE DENSITY"); wp->findChild<QPushButton*>("PlotBuild")->click(); v->FitToScene();
      const auto shot = [&](const char* what) {   // left and right halves and the brightest pixel of what the viewer draws, through its image export:
        QCoreApplication::processEvents(); QString e;   // offscreen GL keeps the window surface of its first size, and Fit resizes the viewer after that
        const QString file = QString("light-") + what + ".png"; if (!v->SaveImage(file, 1, false, &e)) std::cerr << "LGT export " << e.toStdString() << std::endl;
        const QImage im(file); double half[2] = {0.0, 0.0}; int top = 0;
        for (int y = 0; y < im.height(); y++) for (int x = 0; x < im.width(); x++) {
          if (im.pixel(x, y) == qRgb(255, 255, 255)) continue;   // the export is on white: only the scene counts
          const int g = qGray(im.pixel(x, y)); half[2 * x >= im.width()] += g; top = std::max(top, g); }
        std::cerr << "LGT shot " << what << " size " << im.width() << "x" << im.height() << " left " << half[0] / im.width() / im.height() << " right " << half[1] / im.width() / im.height() << " top " << top << std::endl; };
      knob[1]->setValue(-90); knob[2]->setValue(0); state("left"); shot("left");
      knob[1]->setValue(90); state("right"); shot("right");
      knob[1]->setValue(0); shot("matte");
      knob[0]->setValue(100); state("glossy"); shot("glossy");
      reset->click(); state("reset");
    }
    if (const char* chk = getenv("AGAVE_SELFTEST_BOX"))   // Gate U3c-4a: the three box modes, the points line and the box in the .agvchk
    {
      agv.show(); QCoreApplication::processEvents();
      WinPlot* wp = agv.winplot; std::string err;
      QDoubleSpinBox* margin = wp->findChild<QDoubleSpinBox*>("BoxMargin"); QLabel* info = wp->findChild<QLabel*>("BoxInfo");
      QPushButton* build = wp->findChild<QPushButton*>("PlotBuild"); QDoubleSpinBox* mesh = wp->findChild<QDoubleSpinBox*>("PlotMesh");
      if (!margin || !info || !build || !mesh) { std::cerr << "BOX missing" << std::endl; return 1; }
      QStringList tabs; for (QToolButton* head : wp->findChildren<QToolButton*>("SectionHead")) tabs << head->text().remove(' ');
      int old = 0; for (const char* name : {"BoxMode", "BoxFit", "BoxCoordinates", "BoxAxis00"}) old += wp->findChild<QWidget*>(name) != nullptr;
      std::cerr << "BOX tabs " << tabs.join(",").toStdString() << " old " << old << std::endl;
      const auto say = [&](const char* what) { QCoreApplication::processEvents(); const Grid* g = wp->plotter->grid;
        std::cerr << "BOX " << what << " margin " << margin->value() << " layers " << wp->layers.size() << " box";
        for (int i = 0; i < 4; i++) std::cerr << " " << g->vertex[i].x << "," << g->vertex[i].y << "," << g->vertex[i].z;
        std::cerr << " costly " << info->property("costly").toBool() << " info " << info->text().toStdString() << std::endl; };
      std::cerr << "BOX read " << Checkpoint::Load(agv.qm, chk, &err) << std::endl; wp->LoadedCheckpoint(); say("loaded");
      wp->SelectField("PARTICLE DENSITY"); build->click(); say("plotted");
      margin->setValue(6.0); say("margin");
      wp->ResetEndpoints(); agv.sys->mol->atom[0]->x = 2.0; say("moved");   // as WinGeo and Agave: the reset first, the new geometry after
      wp->ResetEndpoints(); agv.sys->mol->atom[0]->x = 0.0; say("back");
      mesh->setValue(0.05); say("dense");
      mesh->setValue(0.40);
      wp->StoreLayers(true); const QString cells = QString::fromStdString(agv.qm->results.settings["rendering_box"]);
      std::cerr << "BOX cells " << cells.split('\t').size() << " saved " << Checkpoint::Save(agv.qm, "box_saved.agvchk", &err) << std::endl; wp->StoreLayers(false);
      margin->setValue(3.0); mesh->setValue(0.5); say("changed");
      std::cerr << "BOX read " << Checkpoint::Load(agv.qm, "box_saved.agvchk", &err) << std::endl; wp->LoadedCheckpoint(); say("restored");
      std::cerr << "BOX mesh " << mesh->value() << std::endl;
      for (int m : {0, 2})   // From field and Manual of before: they open, as molecule + margin
      {
        std::cerr << "BOX read " << Checkpoint::Load(agv.qm, "box_saved.agvchk", &err) << std::endl;
        QStringList old = cells.split('\t'); old[0] = QString::number(m); old[1] = "5"; for (int c = 3; c < 15; c++) old[c] = c < 6 ? "-9" : "9";
        agv.qm->results.settings["rendering_box"] = old.join('\t').toStdString(); wp->LoadedCheckpoint(); say(m ? "manual" : "fromfield");
      }
      std::cerr << "BOX read " << Checkpoint::Load(agv.qm, "box_saved.agvchk", &err) << std::endl; agv.qm->results.settings.erase("rendering_box");
      wp->LoadedCheckpoint(); say("older");
      std::cerr << "BOX read " << Checkpoint::Load(agv.qm, "box_saved.agvchk", &err) << std::endl;
      agv.qm->results.settings["rendering_box"] = "1\tnan\t0.4\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0"; wp->LoadedCheckpoint(); say("corrupt");
    }
    if (const char* chk = getenv("AGAVE_SELFTEST_IMAGE"))   // Gate U3c-5: the Image box writes the scene on white at x1, x2 and x4, legend or not
    {
      agv.show(); agv.resize(1500, 950); QCoreApplication::processEvents();   // the dark theme, the default
      WinPlot* wp = agv.winplot; Viewer* v = agv.viewer; std::string err;
      QComboBox* scale = wp->findChild<QComboBox*>("ImageScale"); QCheckBox* legend = wp->findChild<QCheckBox*>("ImageLegend");
      QComboBox* type = wp->findChild<QComboBox*>("PlotType");
      if (!scale || !legend || !wp->findChild<QPushButton*>("ImageSave") || !type) { std::cerr << "IMG missing" << std::endl; return 1; }
      std::cerr << "IMG default scale " << scale->currentText().toStdString() << " legend " << legend->isChecked() << " enabled " << legend->isEnabled() << std::endl;
      std::cerr << "IMG read " << Checkpoint::Load(agv.qm, chk, &err) << std::endl; wp->LoadedCheckpoint(); MoleculeBox(wp);
      wp->SelectField("PARTICLE DENSITY"); type->setCurrentText("Coloured Plane"); emit type->activated(QString("Coloured Plane"));
      wp->findChild<QPushButton*>("PlotBuild")->click(); v->FitToScene(); v->ChangeTags("Symbols"); v->SetSelection({0});
      QCoreApplication::processEvents();
      const auto grey = [](const QImage& im) { int n = 0; for (int y = 0; y < im.height(); y++) for (int x = 0; x < im.width(); x++) n += (im.pixel(x, y) & 0xffffff) == 0x8c8c8c; return n; };
      std::cerr << "IMG viewer " << v->width() << "x" << v->height() << " light-theme " << Theme::Light() << " outline-flag " << wp->plotter->plane_frames
                << " legend-enabled " << legend->isEnabled() << " title " << wp->LegendTitle().toStdString() << std::endl;
      const auto write = [&](const char* name, int at, bool with) {
        scale->setCurrentIndex(at); legend->setChecked(with);
        const bool ok = wp->WriteImage(name); const QImage im(name);
        std::cerr << "IMG wrote " << name << " ok " << ok << " size " << im.width() << "x" << im.height() << " dpm " << im.dotsPerMeterX()
                  << " corners " << QColor(im.pixel(0, 0)).name().toStdString() << "," << QColor(im.pixel(im.width() - 1, im.height() - 1)).name().toStdString()
                  << " outline " << grey(im) << " selection " << v->SelectedAtoms().size() << " frames " << wp->plotter->plane_frames
                  << " pen " << wp->plotter->pen << " lists " << wp->plotter->use_lists;
        int box[4] = {im.width(), im.height(), -1, -1};   // the scene left of the legend: it must grow with the scale, not sit in a corner
        for (int y = 0; y < im.height(); y++) for (int x = 0; x < im.width() * 7 / 10; x++) if ((im.pixel(x, y) & 0xffffff) != 0xffffff)
          { box[0] = std::min(box[0], x); box[1] = std::min(box[1], y); box[2] = std::max(box[2], x); box[3] = std::max(box[3], y); }
        std::cerr << " scene " << box[0] << "," << box[1] << "," << box[2] << "," << box[3] << std::endl; };
      write("x1.png", 0, true); write("x2.png", 1, true); write("x2-bare.png", 1, false); write("x4.png", 2, true);
      {   // the scale (right side, 50 px down) and its title row (top) change, nothing else
        const QImage a("x2.png"), b("x2-bare.png"); int in = 0, out = 0;
        for (int y = 0; y < a.height(); y++) for (int x = 0; x < a.width(); x++) if (a.pixel(x, y) != b.pixel(x, y)) (y < 2 * 340 && (x >= a.width() - 2 * 120 || y < 2 * 24) ? in : out)++;   // with the mode and title rows
        std::cerr << "IMG legend-diff in " << in << " out " << out << std::endl;
      }
      std::cerr << "IMG status " << agv.statusBar()->currentMessage().toStdString() << std::endl;
      for (QToolButton* eye : wp->findChildren<QToolButton*>("LayerEye")) { eye->click(); break; }
      QCoreApplication::processEvents();
      std::cerr << "IMG hidden legend-enabled " << legend->isEnabled() << std::endl;
      type->setCurrentText("Isosurface"); emit type->activated(QString("Isosurface"));
      wp->findChild<QPushButton*>("PlotBuild")->click(); v->SetSelection({}); v->FitToScene(); QCoreApplication::processEvents();
      const bool on = legend->isEnabled();
      write("iso.png", 1, true); write("iso-bare.png", 1, false);
      const QImage a("iso.png"), b("iso-bare.png"); int in = 0, out = 0;   // the phase legend, top left
      for (int y = 0; y < a.height(); y++) for (int x = 0; x < a.width(); x++) if (a.pixel(x, y) != b.pixel(x, y)) (y < 2 * 140 && x < a.width() / 2 ? in : out)++;
      std::cerr << "IMG phase enabled " << on << " diff in " << in << " out " << out << std::endl;
      agv.opened_file = chk;
      for (const bool none : {false, true}) {   // a checkpoint without initial state says it
        if (none) agv.qm->results.initial_state.clear();
        wp->RefreshFields();
        std::cerr << "IMG initial " << (none ? "none" : "stored") << " card " << !wp->findChild<QLabel*>("NoInitial")->isHidden()
                  << " state " << !wp->findChild<QComboBox*>("PlotEndpoint")->isHidden() << std::endl;
      }
    }
    if (const char* chk = getenv("AGAVE_SELFTEST_PLANE"))   // Gate U3c-4b: the plane of each layer, its outline, three atoms and the plane in the .agvchk
    {
      agv.show(); agv.resize(1500, 950); QCoreApplication::processEvents();
      WinPlot* wp = agv.winplot; Viewer* v = agv.viewer; Plotter* pl = wp->plotter; std::string err;
      QComboBox* plane = wp->findChild<QComboBox*>("PlaneAxis"); QSlider* slider = wp->findChild<QSlider*>("PlaneSlider");
      QDoubleSpinBox* pos = wp->findChild<QDoubleSpinBox*>("PlanePosition"); QComboBox* frame = wp->findChild<QComboBox*>("BoxFrame");
      QComboBox* atom[3] = {wp->findChild<QComboBox*>("BoxFrameAtom1"), wp->findChild<QComboBox*>("BoxFrameAtom2"), wp->findChild<QComboBox*>("BoxFrameAtom3")};
      QPushButton* build = wp->findChild<QPushButton*>("PlotBuild"); QComboBox* type = wp->findChild<QComboBox*>("PlotType");
      if (!plane || !slider || !pos || !frame || !atom[0] || !atom[1] || !atom[2] || !build || !type) { std::cerr << "PLN missing" << std::endl; return 1; }
      const auto say = [&](const char* what) { QCoreApplication::processEvents(); const Grid* g = pl->grid;
        std::cerr << "PLN " << what << " " << wp->DescribePlane().toStdString() << " box";
        for (int i = 0; i < 4; i++) std::cerr << " " << g->vertex[i].x << "," << g->vertex[i].y << "," << g->vertex[i].z;
        std::cerr << " layers " << wp->layers.size();
        for (const PlotLayer& l : wp->layers) { std::cerr << " | " << l.key.toStdString() << " pending " << l.pending << " drawn";
          for (Surface* s : pl->surface) if (s->layer == l.key.toStdString()) std::cerr << " " << s->plane_axis << ":" << s->plane_layer; }
        std::cerr << std::endl; };
      const auto kind = [&](const char* name) { type->setCurrentText(name); emit type->activated(QString(name)); };
      const auto choose = [&](QComboBox* c, int i) { c->setCurrentIndex(i); emit c->activated(i); };
      // What surface n (n < 0: the outlines) draws, read back through GL feedback in scene coordinates: the range of coordinate c of its vertices.
      const auto drawn = [&](int n, int c) {
        v->makeCurrent(); std::vector<GLfloat> fb(1 << 22); glFeedbackBuffer(GLsizei(fb.size()), GL_3D, fb.data()); glRenderMode(GL_FEEDBACK);
        glMatrixMode(GL_PROJECTION); glPushMatrix(); glLoadIdentity(); glOrtho(-100, 100, -100, 100, -100, 100);
        glMatrixMode(GL_MODELVIEW); glPushMatrix(); glLoadIdentity();
        pl->use_lists = false; if (n < 0) pl->DrawPlaneFrames(); else pl->DoSurface(n); pl->use_lists = true;
        glPopMatrix(); glMatrixMode(GL_PROJECTION); glPopMatrix(); glMatrixMode(GL_MODELVIEW);
        const int m = glRenderMode(GL_RENDER); GLint vp[4]; glGetIntegerv(GL_VIEWPORT, vp);
        double lo = 1e9, hi = -1e9; int count = 0;
        const auto vertex = [&](const GLfloat* x) { const double w[3] = {(x[0] - vp[0]) / vp[2] * 2.0 - 1.0, (x[1] - vp[1]) / vp[3] * 2.0 - 1.0, 1.0 - 2.0 * x[2]};
          lo = std::min(lo, 100.0 * w[c]); hi = std::max(hi, 100.0 * w[c]); count++; };
        for (int i = 0; i < m;) { const int token = int(fb[i++]);
          if (token == GL_POLYGON_TOKEN) { const int k = int(fb[i++]); for (int q = 0; q < k; q++, i += 3) vertex(&fb[i]); }
          else if (token == GL_LINE_TOKEN || token == GL_LINE_RESET_TOKEN) { vertex(&fb[i]); vertex(&fb[i + 3]); i += 6; }
          else if (token == GL_POINT_TOKEN) { vertex(&fb[i]); i += 3; }
          else i++; }
        std::cerr << "PLN drawn " << c << " " << count << " " << lo << " " << hi << std::endl; };
      std::cerr << "PLN read " << Checkpoint::Load(agv.qm, chk, &err) << std::endl; wp->LoadedCheckpoint();
      wp->findChild<QDoubleSpinBox*>("PlotMesh")->setValue(0.30); wp->AdjustBox();
      say("start");
      wp->SelectField("PARTICLE DENSITY"); kind("Contours"); build->click(); say("contour");
      const void* field = pl->surface.back()->FieldData().get();
      slider->setValue(10); say("slid");
      std::cerr << "PLN same-field " << (pl->surface.back()->FieldData().get() == field) << " surfaces " << pl->NSurf() << std::endl;
      drawn(-1, 2); drawn(-1, 0); pl->plane_frames = false; drawn(-1, 2); pl->plane_frames = true;   // the outline, and none for an image file
      emit slider->sliderPressed(); say("held");
      emit slider->sliderReleased(); say("released");
      wp->ChooseLayer(wp->layers[0].key); slider->setValue(20); build->click(); say("second");   // let go of the first: the slider sets only the next Plot
      wp->findChild<QDoubleSpinBox*>("BoxMargin")->setValue(6.0); say("stale");
      QStringList keys; for (const PlotLayer& l : wp->layers) keys << l.key;
      for (const QString& key : keys) wp->ShowLayer(key, true);
      say("rebuilt");
      pos->setValue(50.0); say("outside");
      // Each plane on its grid layer, the last one too: the layers drawn by Coloured Plane, read back from GL.
      wp->layers.clear(); pl->Clear(); kind("Coloured Plane");
      const auto letgo = [&]() { wp->ChooseLayer(wp->layers.back().key); };   // the new layer is the chosen one
      for (int p = 0; p < 3; p++) { choose(plane, p); build->click(); say(QString("plane%1").arg(p).toLatin1().constData()); drawn(pl->NSurf() - 1, 2 - p); letgo(); }
      choose(plane, 0); slider->setValue(slider->maximum()); build->click(); say("last"); drawn(pl->NSurf() - 1, 2); letgo();
      // Three atoms: O, H1, H2 of the water in the laboratory YZ plane.
      choose(atom[0], 0); choose(atom[1], 1); choose(atom[2], 2); choose(frame, 1); say("atoms");
      build->click(); say("atoms-plot"); drawn(pl->NSurf() - 1, 0);
      wp->StoreLayers(true);
      const QString recipe = QString::fromStdString(agv.qm->results.settings["rendering_layers"]), cells = QString::fromStdString(agv.qm->results.settings["rendering_box"]);
      std::cerr << "PLN cells " << recipe.split('\n').value(0).split('\t').size() << " box " << cells.split('\t').size() << " saved " << Checkpoint::Save(agv.qm, "plane_saved.agvchk", &err) << std::endl;
      wp->StoreLayers(false);
      choose(atom[2], 1); say("collinear");   // the same atom twice: back to the laboratory
      std::cerr << "PLN read " << Checkpoint::Load(agv.qm, "plane_saved.agvchk", &err) << std::endl; wp->LoadedCheckpoint(); say("restored");
      const auto load = [&](const QString& line) { Checkpoint::Load(agv.qm, "plane_saved.agvchk", &err); agv.qm->results.settings["rendering_layers"] = line.toStdString(); wp->LoadedCheckpoint(); };
      QStringList old = recipe.split('\n').value(0).split('\t'); old.removeLast(); old.removeLast();
      load(old.join('\t')); say("older");   // a recipe of before this gate: XY through the centre of the box
      QStringList bad = recipe.split('\n').value(0).split('\t'); bad[27] = "5"; load(bad.join('\t')); say("bad-plane");
      bad[27] = "0"; bad[28] = "nan"; load(bad.join('\t')); say("bad-position");
      Checkpoint::Load(agv.qm, "plane_saved.agvchk", &err); agv.qm->results.settings["rendering_box"] = QString(cells).replace(QRegularExpression("\t1\t2\t3$"), "\t1\t1\t2").toStdString();
      wp->LoadedCheckpoint(); say("bad-atoms");   // the same atom twice in the box cells: they are refused
    }
    if (getenv("AGAVE_SELFTEST_ADFT"))   // Gate ADFT in Telemetry: a real SCF on its worker; the common chart and the bounds card
    {
      agv.resize(1366, 768); agv.show(); QCoreApplication::processEvents();
      WinSCF* scf = agv.winqm->winscf; QWidget* tel = agv.findChild<QWidget*>("Telemetry");
      CycleChart* crit = tel ? static_cast<CycleChart*>(tel->findChild<QWidget*>("ConvergenceChart")) : 0;
      CycleChart* bounds = tel ? static_cast<CycleChart*>(tel->findChild<QWidget*>("AdftBounds")) : 0;
      if (!crit || !bounds) { std::cerr << "ADF missing" << std::endl; return 1; }
      const auto say = [&](const char* what) { QCoreApplication::processEvents(); QCoreApplication::processEvents();
        QScrollArea* area = 0; for (QWidget* w = bounds; w && !area; w = w->parentWidget()) area = qobject_cast<QScrollArea*>(w);
        std::cerr << "ADF " << what << " | shown " << bounds->isVisibleTo(tel) << " | hbar " << (area && area->horizontalScrollBar()->isVisible())
                  << " | size " << crit->width() << "x" << crit->height() << " " << bounds->width() << "x" << bounds->height()
                  << " | cycles " << agv.qm->scf->Cycle() << " converged " << agv.qm->scf->Converged()
                  << " | criteria " << crit->Describe().toStdString() << " | bounds " << bounds->Describe().toStdString() << std::endl; };
      say("idle");
      QEventLoop loop; QObject::connect(scf, &WinSCF::runStateChanged, &loop, [&](bool on) { if (!on) loop.quit(); });
      QTimer::singleShot(300000, &loop, &QEventLoop::quit); scf->Setup(); scf->Go(); if (scf->Running()) loop.exec();
      say("run");
      if (const char* png = getenv("AGAVE_SELFTEST_ADFTSHOT"))   // the card sits under ENERGY and CONVERGENCE at this width: scroll to it
      {
        for (QWidget* w = bounds; w; w = w->parentWidget()) if (QScrollArea* s = qobject_cast<QScrollArea*>(w)) { s->ensureWidgetVisible(bounds->parentWidget(), 0, 8); break; }   // the area wraps the whole panel
        QCoreApplication::processEvents(); agv.grab().save(QString::fromLocal8Bit(png));
      }
    }
    if (const char* out = getenv("AGAVE_SELFTEST_SAVE"))
      if (!GuiInput::SaveInput(&agv,out,"geometry.xyz","job",error)) { std::cerr << "SAVE ERROR: " << error << std::endl; return 3; }
    if (const char* shot = getenv("AGAVE_SELFTEST_SHOT"))   // Preview with one bad line, after the live validation ran
    {
      QDialog* d = GuiInput::Preview(&agv);
      if (QPlainTextEdit* e = d->findChild<QPlainTextEdit*>()) e->setPlainText(QString("NOT_A_KEY 1\n")+e->toPlainText());
      QEventLoop loop; QTimer::singleShot(700,&loop,&QEventLoop::quit); loop.exec();
      d->grab().save(QString::fromLocal8Bit(shot));
    }
    return 0;
  }
  agv.showMaximized();
  agv.viewer->FitToScene();
  app.exec();
#endif

  return rc;
}
