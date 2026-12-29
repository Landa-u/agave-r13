#include <GuiDriver.h>
#include <GuiInput.h>
#include <Agave.h>
#include <Theme.h>
#include <Viewer.h>
#include <WinQM.h>
#include <WinSCF.h>
#include <WinProp.h>
#include <WinAngular.h>
#include <WinPlot.h>
#include <Plotter.h>
#include <QM.h>
#include <Checkpoint.h>
#include <QtWidgets>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <iostream>
#include <tuple>

namespace {

QString Clean(QString t) { t.remove('&'); return t.simplified(); }

QString TextOf(QWidget* w)
{
  if (auto b=qobject_cast<QAbstractButton*>(w)) return Clean(b->text());
  if (auto l=qobject_cast<QLabel*>(w)) return Clean(l->text());
  if (auto e=qobject_cast<QLineEdit*>(w)) return e->text();
  if (auto c=qobject_cast<QComboBox*>(w)) return c->currentText();
  if (auto g=qobject_cast<QGroupBox*>(w)) return Clean(g->title());
  if (auto p=qobject_cast<QPlainTextEdit*>(w)) return p->toPlainText();
  if (auto t=qobject_cast<QTextEdit*>(w)) return t->toPlainText();
  if (auto d=qobject_cast<QDockWidget*>(w)) return Clean(d->windowTitle());
  return QString();
}

void Pump(int ms)
{
  QEventLoop loop; QTimer::singleShot(ms,&loop,&QEventLoop::quit); loop.exec();
}

// objectName, "text:Foo" o "class:Win"; prefiere visible y texto exacto
QWidget* Find(const QString& sel,QString& why)
{
  const bool bytext=sel.startsWith("text:"),byclass=sel.startsWith("class:"); const QString key=bytext ? sel.mid(5) : byclass ? sel.mid(6) : sel;
  QWidget* pick=nullptr; int n=0,best=-1;
  for (QWidget* w : QApplication::allWidgets())
  {
    const bool hit = bytext ? (qobject_cast<QAbstractButton*>(w) || qobject_cast<QGroupBox*>(w)) && TextOf(w).contains(key,Qt::CaseInsensitive)
                            : byclass ? key==w->metaObject()->className() : w->objectName()==key;
    if (!hit) continue;
    n++;
    const int score=2*w->isVisibleTo(w->window())+(bytext && TextOf(w).compare(key,Qt::CaseInsensitive)==0);
    if (score>best) { best=score; pick=w; }
  }
  if (!pick) why="no widget for '"+sel+"'";
  else if (n>1) why=QString("%1 matches, using the first visible").arg(n);
  return pick;
}

QTabBar* FindTab(const QString& target,const QString& text,int* idx)
{
  for (QWidget* w : QApplication::allWidgets())
  {
    QTabBar* tb=qobject_cast<QTabBar*>(w); if (!tb) continue;
    QWidget* par=tb->parentWidget();
    if (!target.isEmpty() && tb->objectName()!=target && !(par && par->objectName()==target)) continue;
    for (int i=0;i<tb->count();i++)
      if (Clean(tb->tabText(i)).contains(text,Qt::CaseInsensitive)) { *idx=i; return tb; }
  }
  return nullptr;
}

bool Set(QWidget* w,const QString& v,QString& why)
{
  if (auto e=qobject_cast<QLineEdit*>(w)) { e->setText(v); emit e->textEdited(v); emit e->editingFinished(); return true; }
  if (auto c=qobject_cast<QComboBox*>(w))
  {
    int i=c->findText(v,Qt::MatchFixedString); if (i<0) i=c->findText(v,Qt::MatchContains);
    if (i<0) { why="option '"+v+"' not found"; return false; }
    c->setCurrentIndex(i); emit c->activated(i); emit c->textActivated(c->itemText(i)); emit c->activated(c->itemText(i)); return true;   // como un clic: corren los handlers
  }
  if (auto s=qobject_cast<QSlider*>(w)) { s->setValue(v.toInt()); return true; }
  if (auto s=qobject_cast<QSpinBox*>(w)) { s->setValue(v.toInt()); return true; }
  if (auto s=qobject_cast<QDoubleSpinBox*>(w)) { s->setValue(v.toDouble()); return true; }
  if (auto b=qobject_cast<QAbstractButton*>(w)) { if (!b->isCheckable()) { why="button is not checkable"; return false; } b->setChecked(v=="true"||v=="1"); return true; }
  if (auto g=qobject_cast<QGroupBox*>(w)) { g->setChecked(v=="true"||v=="1"); return true; }
  if (auto p=qobject_cast<QPlainTextEdit*>(w)) { p->setPlainText(v); return true; }
  why=QString("cannot set a %1").arg(w->metaObject()->className()); return false;
}

// lista (campos del plot) que tiene el item; muestra su pestana
QListWidget* FindItem(const QString& text,QListWidgetItem** it,QString& why)
{
  for (QWidget* w : QApplication::allWidgets())
  {
    QListWidget* l=qobject_cast<QListWidget*>(w); if (!l) continue;
    QList<QListWidgetItem*> f=l->findItems(text,Qt::MatchFixedString);
    for (int i=0;f.isEmpty() && i<l->count();i++)   // the key, when the list shows it translated
      if (!l->item(i)->data(Qt::UserRole).toString().compare(text,Qt::CaseInsensitive)) f<<l->item(i);
    if (f.isEmpty()) continue;
    if (f[0]->isHidden() || !(f[0]->flags()&Qt::ItemIsEnabled)) { why="item '"+text+"' is hidden (cannot be computed now)"; return nullptr; }
    for (QWidget* p=l->parentWidget(); p; p=p->parentWidget())
    {
      if (p->property("section").toBool()) if (auto h=p->findChild<QToolButton*>("SectionHead",Qt::FindDirectChildrenOnly)) h->setChecked(true);
      if (auto tw=qobject_cast<QTabWidget*>(p)) { for (int i=0;i<tw->count();i++) if (tw->widget(i)->isAncestorOf(l)) tw->setCurrentIndex(i); break; }
    }
    *it=f[0]; return l;
  }
  why="no list item '"+text+"'"; return nullptr;
}

// grab() no ve el GL del visor: se pega su framebuffer
QImage Capture(QWidget* w)
{
  QImage img=w->grab().toImage().convertToFormat(QImage::Format_ARGB32);
  QList<Viewer*> vs=w->findChildren<Viewer*>(); if (auto v=qobject_cast<Viewer*>(w)) vs<<v;
  for (Viewer* v : vs)
  {
    if (!v->isVisibleTo(v->window())) continue;
    const QImage fb=v->Grab();
    QPainter p(&img); p.drawImage(qobject_cast<Viewer*>(w)==v ? QPoint(0,0) : v->mapTo(w,QPoint(0,0)),fb);
  }
  return img;
}

// cierra el modal de un paso: act tras delay ms; sin act, tras limit ms y FAIL
struct Modal
{
  QString act,shot,title; QJsonObject set; QString miss; int delay=300,limit=5000,tries=0; bool seen=false,forced=false,acted=false; QElapsedTimer t;
  void Tick()
  {
    QWidget* d=QApplication::activeModalWidget();
    if (!d) { seen=false; return; }
    if (!seen) { seen=true; t.start(); title=Clean(d->windowTitle()); }
    if (t.elapsed()<(act.isEmpty() ? limit : delay)) return;
    if (!shot.isEmpty()) { d->grab().save(shot); shot.clear(); }
    if (act.isEmpty()) forced=true; else acted=true;
    for (auto it=set.begin();it!=set.end();++it) { QWidget* w=d->findChild<QWidget*>(it.key()); QString why; if (!w || !Set(w,it.value().toString(),why)) miss=it.key()+" "+why; }
    seen=false;
    if (auto q=qobject_cast<QDialog*>(d)) { if (act=="accept" && tries++==0) q->accept(); else q->reject(); } else d->close();
  }
};

QString Path(QWidget* w)
{
  QStringList p;
  for (QWidget* x=w; x; x=x->parentWidget()) p.prepend(x->objectName().isEmpty() ? x->metaObject()->className() : QString("%1#%2").arg(x->metaObject()->className(),x->objectName()));
  return p.join('/');
}

}

bool GuiDriver::DumpUI(const QString& path,const QString& only)
{
  QJsonArray all;
  QList<QWidget*> ws=QApplication::allWidgets();
  std::sort(ws.begin(),ws.end(),[](QWidget* a,QWidget* b){
    const auto key=[](QWidget* w){ const QPoint p=w->mapTo(w->window(),QPoint(0,0)); return std::make_tuple(Path(w),p.y(),p.x(),TextOf(w)); };
    return key(a)<key(b); });   // orden estable entre corridas
  for (QWidget* w : ws)
  {
    if (w->metaObject()->className()==QString("QWidget") && w->objectName().isEmpty() && TextOf(w).isEmpty()) continue;
    if (!only.isEmpty() && only!=w->metaObject()->className()) continue;
    QJsonObject o;
    o["class"]=w->metaObject()->className(); o["name"]=w->objectName(); o["path"]=Path(w);
    o["text"]=TextOf(w); o["tooltip"]=w->toolTip(); o["enabled"]=w->isEnabled();
    o["shown"]=w->isVisibleTo(w->window());
    if (w->property("key").isValid()) o["key"]=w->property("key").toString();
    const QPoint tl=w->mapTo(w->window(),QPoint(0,0));
    o["rect"]=QJsonArray{tl.x(),tl.y(),w->width(),w->height()};
    if (auto b=qobject_cast<QAbstractButton*>(w)) { o["icon"]=!b->icon().isNull(); if (b->isCheckable()) o["checked"]=b->isChecked(); }
    if (auto sp=qobject_cast<QSpinBox*>(w)) o["value"]=sp->value();
    if (auto sp=qobject_cast<QDoubleSpinBox*>(w)) o["value"]=sp->value();
    if (auto c=qobject_cast<QComboBox*>(w)) { o["current"]=c->currentIndex(); QJsonArray it; for (int i=0;i<c->count();i++) it<<c->itemText(i); o["items"]=it; }
    if (auto l=qobject_cast<QListWidget*>(w)) { QJsonArray it; for (int i=0;i<l->count();i++) if (!l->item(i)->isHidden() && (l->item(i)->flags()&Qt::ItemIsEnabled)) it<<l->item(i)->text(); o["items"]=it; }   // los visibles
    if (auto v=qobject_cast<Viewer*>(w)) { double b[4]; if (v->MoleculeBounds(b)) o["molecule"]=QJsonArray{b[0],b[1],b[2],b[3]}; }   // píxeles del visor
    if (auto t=qobject_cast<QTableWidget*>(w)) { QJsonArray rows; for (int r=0;r<t->rowCount();r++) { QStringList cells; for (int c=0;c<t->columnCount();c++) cells<<(t->item(r,c)?t->item(r,c)->text():QString()); rows<<cells.join('|'); } o["items"]=rows; }
    if (auto t=qobject_cast<QTableWidget*>(w))   // textos que el ancho de su columna cortaría con puntos suspensivos
    {
      QJsonArray cut;
      for (int c=0;c<t->columnCount();c++)
      {
        for (int r=0;r<t->rowCount();r++) if (t->item(r,c)) { QStyleOptionViewItem op; op.initFrom(t); op.widget=t; if (t->itemDelegate()->sizeHint(op,t->model()->index(r,c)).width()>t->columnWidth(c)) cut<<t->item(r,c)->text(); }
        if (QTableWidgetItem* it=t->horizontalHeaderItem(c)) if (t->horizontalHeader()->sectionSizeHint(c)>t->columnWidth(c)) cut<<it->text();
      }
      o["clipped"]=cut;
      QJsonArray cw; for (int c=0;c<t->columnCount();c++) cw<<t->columnWidth(c); o["columns"]=cw;   // anchos de columna
    }
    if (auto t=qobject_cast<QTreeWidget*>(w))
    {
      QJsonArray cut; const QFontMetrics fm(t->font());
      for (QTreeWidgetItemIterator it(t); *it; ++it)
      {
        int depth=0; for (QTreeWidgetItem* p=(*it)->parent(); p; p=p->parent()) depth++;
        for (int c=0;c<t->columnCount();c++)
        {
          if (t->isColumnHidden(c) || (*it)->text(c).isEmpty() || (c>0 && (*it)->isFirstColumnSpanned())) continue;
          const int room=((*it)->isFirstColumnSpanned() ? t->viewport()->width() : t->columnWidth(c))-(c==0 ? t->indentation()*(depth+1) : 0);
          if (fm.horizontalAdvance((*it)->text(c))+6>room) cut<<(*it)->text(c);
        }
      }
      o["clipped"]=cut;
    }
    if (auto t=qobject_cast<QTabBar*>(w)) { QJsonArray tx,en; for (int i=0;i<t->count();i++) { tx<<Clean(t->tabText(i)); en<<t->isTabEnabled(i); } o["tabs"]=tx; o["tabs_enabled"]=en; o["current"]=t->currentIndex(); }
    all<<o;
  }
  QFile f(path); if (!f.open(QIODevice::WriteOnly)) return false;
  f.write(QJsonDocument(all).toJson()); return true;
}

// agvchk como lo abre Agave::ReadFile: carga y refresca las ventanas
bool OpenCheckpoint(Agave* agv,const QString& file,QString& why)
{
  std::string e;
  if (agv->winqm && agv->winqm->winscf) agv->winqm->winscf->ResetForNewGeometry();
  if (agv->viewer && agv->viewer->plotter) agv->viewer->plotter->Clear();
  if (agv->winplot) agv->winplot->ResetEndpoints();
  agv->qm->setup=false;
  if (!Checkpoint::Load(agv->qm,file.toLocal8Bit().constData(),&e)) { why=QString::fromStdString(e); return false; }
  if (agv->viewer && agv->viewer->plotter) agv->viewer->plotter->ClearFieldCache();
  if (agv->winqm && agv->winqm->winscf) agv->winqm->winscf->LoadedCheckpoint();
  if (agv->winqm && agv->winqm->winprop) emit agv->winqm->winprop->checkpointLoaded();
  if (agv->winqm && agv->winqm->winangular) agv->winqm->winangular->LoadedCheckpoint();
  if (agv->winplot) agv->winplot->LoadedCheckpoint();
  agv->opened_file=file; agv->opened_run=agv->qm->results.scf_run;
  return true;
}

// pasos: open save click trigger ctrlclick set select tab dock wait shot dump...
// todo paso acepta modal accept|reject, modal_delay, modal_timeout, modal_shot
int GuiDriver::Run(Agave* agv,const QString& script)
{
  QFile f(script); QJsonParseError pe{};
  const QJsonDocument doc = f.open(QIODevice::ReadOnly) ? QJsonDocument::fromJson(f.readAll(),&pe) : QJsonDocument();
  if (!doc.isArray()) { std::cerr << "DRIVER ERROR: script is not a json array: " << script.toStdString() << std::endl; return 2; }
  agv->resize(1500,950); agv->show(); QCoreApplication::processEvents();
  int fails=0,i=0;
  for (const QJsonValue& v : doc.array())
  {
    const QJsonObject s=v.toObject(); const QString what=s["do"].toString(),target=s["target"].toString(); QString why; bool ok=true;
    Modal md; md.act=s["modal"].toString(); md.shot=s["modal_shot"].toString(); md.delay=s["modal_delay"].toInt(300); md.limit=s["modal_timeout"].toInt(5000); md.set=s["modal_set"].toObject();
    QTimer guard; QObject::connect(&guard,&QTimer::timeout,[&md]{ md.Tick(); }); guard.start(100);
    if (what=="open")
    {
      const QString file=s["file"].toString();
      if (file.endsWith(".agvchk",Qt::CaseInsensitive)) ok=OpenCheckpoint(agv,file,why);
      else { std::string e; ok=agv->OpenInputFile(file,e); why=QString::fromStdString(e); }
      Pump(300);
    }
    else if (what=="select")
    {
      QListWidgetItem* it=nullptr; QListWidget* l=FindItem(s["item"].toString(),&it,why);
      if (!(ok=l)) {} else { l->setCurrentItem(it); emit l->itemClicked(it); Pump(200); }
    }
    else if (what=="wait") Pump(s["ms"].toInt(500));
    else if (what=="resize") { agv->resize(s["w"].toInt(1366),s["h"].toInt(768)); Pump(300); }   // tamaño de la ventana (1366x768 = pantalla mínima)
    else if (what=="save") { std::string e; ok=GuiInput::SaveInput(agv,s["file"].toString().toStdString(),"geometry.xyz","job",e); why=QString::fromStdString(e); }   // como "Guardar .inp", sin dialogo de archivo
    else if (what=="trigger")   // accion de menu por objectName
    {
      QAction* a=agv->findChild<QAction*>(target);
      if (!(ok=a && a->isEnabled())) why=a?"action disabled":"no action"; else { a->trigger(); Pump(200); }
    }
    else if (what=="ctrlclick")   // ctrl+clic en la fila row de una tabla
    {
      QTableWidget* t=qobject_cast<QTableWidget*>(Find(target,why));
      if (!(ok=t && t->item(s["row"].toInt(),0))) why="no table row";
      else { const QPointF at=t->visualItemRect(t->item(s["row"].toInt(),0)).center();
        for (QEvent::Type type:{QEvent::MouseButtonPress,QEvent::MouseButtonRelease}) { QMouseEvent e(type,at,Qt::LeftButton,type==QEvent::MouseButtonPress?Qt::LeftButton:Qt::NoButton,Qt::ControlModifier); QApplication::sendEvent(t->viewport(),&e); }
        Pump(100); }
    }
    else if (what=="dump") ok=DumpUI(s["file"].toString(),s["only"].toString());
    else if (what=="tab")
    {
      int idx=0; QTabBar* tb=FindTab(target,s["text"].toString(),&idx);
      if (!(ok=tb)) why="no tab '"+s["text"].toString()+"'"; else { tb->setCurrentIndex(idx); Pump(200); }
    }
    else if (what=="dock")
    {
      QDockWidget* d=nullptr;
      for (QDockWidget* x : agv->findChildren<QDockWidget*>()) if (Clean(x->windowTitle()).contains(s["text"].toString(),Qt::CaseInsensitive)) d=x;
      if (!(ok=d)) why="no dock '"+s["text"].toString()+"'"; else { d->show(); d->raise(); Pump(200); }
    }
    else if (what=="shot")
    {
      QWidget* w=target.isEmpty() ? static_cast<QWidget*>(agv) : Find(target,why);
      if (!(ok=w)) {} else { QCoreApplication::processEvents(); const bool af=w->autoFillBackground(); const QPalette op=w->palette(); QPalette np=op; np.setColor(QPalette::Window,Theme::Color("card",Theme::Light()));
        if (!target.isEmpty()) { w->setPalette(np); w->setAutoFillBackground(true); }   // fondo del tema bajo widgets transparentes
        ok=Capture(w).save(s["file"].toString()); if (!target.isEmpty()) { w->setPalette(op); w->setAutoFillBackground(af); } if (!ok) why="cannot save png"; }
    }
    else
    {
      QWidget* w=Find(target,why);
      if (!(ok=w)) {}
      else if (what=="scroll") {   // lo deja a la vista en su panel
        for (QWidget* p=w->parentWidget();p;p=p->parentWidget()) if (auto a=qobject_cast<QScrollArea*>(p)) a->ensureWidgetVisible(w,0,0);
        Pump(200); }
      else if (what=="hover") {   // x,y en fraccion del widget
        const QPointF at(w->width()*s["x"].toDouble(0.5),w->height()*s["y"].toDouble(0.5));
        QMouseEvent move(QEvent::MouseMove,at,Qt::NoButton,Qt::NoButton,Qt::NoModifier); QCoreApplication::sendEvent(w,&move); Pump(50); }
      else if (what=="click") { auto b=qobject_cast<QAbstractButton*>(w); if (!b) { ok=false; why="not a button"; } else if (!b->isEnabled()) { ok=s["optional"].toBool(); why="button disabled"; } else { b->click(); Pump(s["ms"].toInt(200)); } }
      else if (what=="type" || what=="paste") {   // teclas o ctrl+v; en una tabla edita la celda row,col
        QTableWidgetItem* cell=nullptr;
        if (auto t=qobject_cast<QTableWidget*>(w)) { cell=t->item(s["row"].toInt(),s["col"].toInt()); if (cell) { t->editItem(cell); Pump(100); w=QApplication::focusWidget(); } }
        auto key=[&](int k,Qt::KeyboardModifiers m,const QString& txt){ QKeyEvent e(QEvent::KeyPress,k,m,txt); QApplication::sendEvent(w,&e); };
        if (!w) { ok=false; why="no editor"; }
        else {
          w->setFocus(); key(Qt::Key_A,Qt::ControlModifier,QString());   // selecciona todo
          if (what=="paste") { QApplication::clipboard()->setText(s["value"].toString()); key(Qt::Key_V,Qt::ControlModifier,QString()); }
          else for (const QChar c : s["value"].toString()) key(0,Qt::NoModifier,QString(c));
          key(Qt::Key_Return,Qt::NoModifier,"\r"); Pump(100); } }
      else if (what=="set") { ok=Set(w,s["value"].toString(),why); Pump(100); }
      else if (what=="waitfor")
      {
        QElapsedTimer t; t.start(); const QString want=s["contains"].toString();
        while (!TextOf(w).contains(want,Qt::CaseInsensitive) && t.elapsed()<s["timeout"].toInt(60000)) Pump(200);
        if (!(ok=TextOf(w).contains(want,Qt::CaseInsensitive))) why="timeout waiting '"+want+"'";
      }
      else { ok=false; why="unknown step '"+what+"'"; }
    }
    guard.stop(); md.Tick();
    if (md.forced) { ok=false; why="modal '"+md.title+"' blocked the step; closed by the driver"; }
    else if (!md.act.isEmpty() && !md.acted) { ok=false; why="no modal appeared"; }
    else if (!md.miss.isEmpty()) { ok=false; why="modal_set: "+md.miss; }
    if (what.isEmpty()) { ok=false; why="step without 'do'"; }
    if (!ok) fails++;
    std::cerr << "DRIVER " << i++ << " " << what.toStdString() << " " << target.toStdString() << " " << (ok?"ok":"FAIL") << (why.isEmpty()?"":": "+why.toStdString()) << std::endl;
  }
  return fails ? 1 : 0;
}
