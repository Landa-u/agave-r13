/*
This file is part of Agave software.
*/
#include <GuiReflow.h>
#include <GuiFock.h>
#include <GuiInput.h>
#include <PropagatorFock.h>
#include <SpinCSF.h>
#include <Theme.h>
#include <algorithm>
#include <cmath>
#include <tuple>
#include <QApplication>
#include <QFontDatabase>
#include <QHBoxLayout>
#include <QHelpEvent>
#include <QLabel>
#include <QMouseEvent>
#include <QPainter>
#include <QPainterPath>
#include <QPushButton>
#include <QScrollArea>
#include <QSignalBlocker>
#include <QSpinBox>
#include <QToolButton>
#include <QToolTip>
#include <QVBoxLayout>
using namespace std;

namespace {
const char* kProcess[3]={"ADDITION","REMOVAL","BOTH"};

QString Half(int twice)   // 2Ms as text: 0, +1, −1/2
{
  if (!twice) return "0";
  const int a=abs(twice);
  return QString::fromUtf8(twice>0?"+":"\xE2\x88\x92")+(a%2?QString("%1/2").arg(a):QString::number(a/2));
}
QString SectorName(int na,int nb) { return QString::fromUtf8("%1\xCE\xB1%2\xCE\xB2").arg(na).arg(nb); }
QString Letter(int two_s) { const char c=SpinCSF::MultipletLetter(two_s); return c?QString(QChar(c)):QString::number(two_s+1); }
QColor Fade(QColor c,int alpha) { c.setAlpha(alpha); return c; }

struct Item
{
  FockKet ket;
  int column;
  QRect box;             // the ket
  vector<QRect> chips;   // one per ket.two_s
};
struct Arrow { int from,to; bool add,alpha; };

// el motivo del motor; el que toda sesion nueva ve, en claro
QString Said(const string& e)
{
  if (e.find("CI_LEVEL MC_CASSCF")!=string::npos) return QObject::tr("The states come back when an implemented option is chosen.");
  return e.find("INITIAL_PARTICLES is required")!=string::npos?QObject::tr("Set the number of initial protons to see the states."):QString::fromStdString(e);
}

// No Q_OBJECT: it paints and takes the mouse, the session is its only state.
struct Canvas : QWidget
{
  Agave* agv=0;
  function<void(const QString&)> changed;
  QSpinBox* orbitals=0;
  QToolButton* mode[3]={0,0,0};
  PropagatorPlan all,now;
  FockSelection chosen;
  FockSelection parked;                     // choices of routes the current PROCESS does not show, for when it shows them again
  bool mine=false;                          // the next Sync follows an edit of this selector
  map<FockRoute,RouteDefinition> offer;     // every route that can run, by what it is
  map<pair<int,int>,QString> ids;           // (2S, 2Ms) -> the IDs of its routes that run
  QString error;                            // nothing to show, or why nothing runs as written
  int np=0,norb=0;
  vector<int> columns;                      // particles of each column, left to right
  vector<Item> items;
  vector<Arrow> arrows;
  vector<pair<QPoint,QString> > labels;     // column and sector titles
  int hover=-1;

  explicit Canvas(QWidget* parent) : QWidget(parent) { setMouseTracking(true); }

  bool InitialOn(int two_s,int two_ms) const
  {
    for (const auto& c:chosen) if (c.first.two_s==two_s && c.first.two_ms==two_ms && !c.second.empty()) return true;
    return false;
  }
  // Routes that land on the sector of a ket of an exit column.
  bool Lands(const RouteDefinition& r,const Item& it) const
  {
    return r.final_nalpha==it.ket.nalpha && r.final_nbeta==it.ket.nbeta && (r.process=="ADDITION")==(columns[it.column]>np);
  }
  bool ChipOn(const Item& it,int two_s) const
  {
    if (columns[it.column]==np) return InitialOn(two_s,it.ket.nalpha-it.ket.nbeta);
    for (const auto& c:chosen)
    {
      const auto r=offer.find(c.first);
      if (c.second.count(two_s) && r!=offer.end() && Lands(r->second,it)) return true;
    }
    return false;
  }
  bool On(const Item& it) const
  {
    for (int s:it.ket.two_s) if (ChipOn(it,s)) return true;
    return false;
  }
  // The arrow is part of a route that runs: a chosen multiplet of its ket to a kept multiplet of its exit.
  bool Runs(const Arrow& a) const
  {
    const Item &f=items[a.from],&t=items[a.to];
    for (int s:f.ket.two_s)
    {
      FockRoute k; k.two_s=s; k.two_ms=f.ket.nalpha-f.ket.nbeta; k.process=a.add?"ADDITION":"REMOVAL"; k.spin=a.alpha?"ALPHA":"BETA";
      const auto c=chosen.find(k);
      if (c==chosen.end()) continue;
      for (int e:t.ket.two_s) if (c->second.count(e)) return true;
    }
    return false;
  }
  // The other Ms of a multiplet that is off here and runs there: batch does not repeat it.
  QString Mirror(const Item& it) const
  {
    const int ms=it.ket.nalpha-it.ket.nbeta;
    QString r;
    if (columns[it.column]!=np || !ms) return r;
    for (int s:it.ket.two_s)
    {
      const auto id=ids.find(make_pair(s,-ms));
      if (!InitialOn(s,ms) && id!=ids.end() && !r.contains(id->second)) r+=(r.isEmpty()?"":" ")+id->second;
    }
    return r;
  }

  void Sync()
  {
    PropagatorSettings s; string e;
    items.clear(); arrows.clear(); columns.clear(); offer.clear(); ids.clear(); hover=-1;
    if (!mine) parked.clear();   // the session changed elsewhere
    mine=false;
    const bool ok=GuiInput::Propagator(s,e) && ReadFockSelection(s,all,now,chosen,e);
    error=Said(e);
    if (ok)
    {
      np=s.Int("INITIAL_PARTICLES"); norb=all.proton_orbitals;
      const string process=s.Text("PROCESS");
      { QSignalBlocker b(orbitals); orbitals->setValue(norb); }
      for (int i=0;i<3;i++) { QSignalBlocker b(mode[i]); mode[i]->setChecked(process==kProcess[i]); }
      if (process=="BOTH" && np>0) columns.push_back(np-1);   // N-1 | N | N+1
      columns.push_back(np);
      if (process!="REMOVAL") columns.push_back(np+1);
      else if (np>0) columns.push_back(np-1);                 // Removal alone: N | N-1
      for (const RouteDefinition& r:all.routes) if (r.status=="READY") offer[FockKey(all,r)]=r;
      for (const RouteDefinition& r:now.routes)
        if (r.status=="READY") { QString& id=ids[make_pair(FockKey(now,r).two_s,FockKey(now,r).two_ms)]; id+=(id.isEmpty()?"":" ")+QString::fromStdString(r.id); }
      // shortcut: a sector over 400 kets is one line even under FOCK_MAX_DETERMINANTS, nobody reads more; raise with a search box.
      const int cap=min(s.Int("FOCK_MAX_DETERMINANTS"),400);
      for (size_t c=0;c<columns.size();c++)
        for (const FockKet& k:FockColumn(norb,columns[c],cap)) { Item it; it.ket=k; it.column=int(c); items.push_back(it); }
      Connect();
    }
    Layout(); update();
  }

  // One arrow per proton that can join (or leave) a ket of the N column.
  void Connect()
  {
    map<tuple<int,unsigned,unsigned>,int> ket;   // (column, alpha, beta)
    map<tuple<int,int,int>,int> sector;          // (column, Nalpha, Nbeta) -> its first entry
    for (size_t i=0;i<items.size();i++)
    {
      const FockKet& k=items[i].ket;
      if (!k.ket.empty()) ket[make_tuple(items[i].column,k.alpha,k.beta)]=int(i);
      sector.insert(make_pair(make_tuple(items[i].column,k.nalpha,k.nbeta),int(i)));
    }
    set<tuple<int,int,bool,bool> > seen;
    for (size_t i=0;i<items.size();i++)
    {
      const FockKet& k=items[i].ket;
      if (columns[items[i].column]!=np) continue;
      for (size_t c=0;c<columns.size();c++)
      {
        if (columns[c]==np) continue;
        const bool add=columns[c]>np;
        for (int spin=0;spin<2;spin++)
          for (int orb=0;orb<norb;orb++)
          {
            const unsigned bit=1u<<orb, mask=spin?k.beta:k.alpha;
            const int d=add?1:-1;
            int to=-1;
            if (!k.ket.empty())
            {
              if (bool(mask&bit)==add) continue;   // occupied: nothing to add; empty: nothing to remove
              const auto t=ket.find(make_tuple(int(c),spin?k.alpha:k.alpha^bit,spin?k.beta^bit:k.beta));
              if (t!=ket.end()) to=t->second;
            }
            // shortcut: a sector shown as one line sends and takes one arrow per spin, at its first entry.
            if (to<0) { const auto t=sector.find(make_tuple(int(c),k.nalpha+(spin?0:d),k.nbeta+(spin?d:0))); if (t!=sector.end()) to=t->second; }
            if (to>=0 && seen.insert(make_tuple(int(i),to,add,!spin)).second) { Arrow a={int(i),to,add,!spin}; arrows.push_back(a); }
          }
      }
    }
  }

  QFont Mono() const { QFont f=QFontDatabase::systemFont(QFontDatabase::FixedFont); f.setPointSizeF(font().pointSizeF()); return f; }

  void Layout()
  {
    const QFontMetrics fm(Mono()), text(font());
    const int line=fm.height(), chip=text.horizontalAdvance("Q")+10, top=error.isEmpty()?6:line+10;
    int kw=text.horizontalAdvance("0000 determinants");
    for (const Item& it:items) kw=max(kw,fm.horizontalAdvance(QString::fromStdString(it.ket.ket)));
    const int n=int(columns.size()), cw=max(kw+12,text.horizontalAdvance("Ms = +3/2")+3*(chip+3)+8);
    const int gap=n>1?max(120,(parentWidget()?parentWidget()->width()-16-n*cw:0)/(n-1)):0;
    labels.clear();
    int height=top+line;
    for (int c=0;c<n;c++)
    {
      const int x=8+c*(cw+gap), N=columns[c];
      labels.push_back(make_pair(QPoint(x,top+line-4),N==np?QString("N = %1").arg(N):QString::fromUtf8(N>np?"N + 1 = %1":"N \xE2\x88\x92 1 = %1").arg(N)));
      int y=top+line+6, na=-1;
      for (Item& it:items)
      {
        if (it.column!=c) continue;
        if (it.ket.nalpha!=na) { na=it.ket.nalpha; y+=line; labels.push_back(make_pair(QPoint(x,y-4),SectorName(na,it.ket.nbeta))); }
        it.box=QRect(x,y,kw+12,line+4);
        it.chips.clear();
        int cx=x+text.horizontalAdvance("Ms = +3/2")+8;
        for (size_t s=0;s<it.ket.two_s.size();s++,cx+=chip+3) it.chips.push_back(QRect(cx,y+line+6,chip,line));
        y+=2*line+14;
      }
      height=max(height,y);
    }
    setMinimumSize(n?16+n*cw+(n-1)*120:200,items.empty()?3*line:height+6);
    if (QScrollArea* area=qobject_cast<QScrollArea*>(parentWidget()?parentWidget()->parentWidget():0)) area->setFixedHeight(min(300,minimumHeight()+16));
    updateGeometry();
  }
  void resizeEvent(QResizeEvent*) override { Layout(); }

  int At(const QPoint& pos,int* chip=0) const
  {
    for (size_t i=0;i<items.size();i++)
    {
      for (size_t c=0;c<items[i].chips.size();c++) if (items[i].chips[c].contains(pos)) { if (chip) *chip=int(c); return int(i); }
      if (items[i].box.contains(pos)) { if (chip) *chip=-1; return int(i); }
    }
    return -1;
  }

  void paintEvent(QPaintEvent*) override
  {
    QPainter p(this);
    p.setRenderHint(QPainter::Antialiasing);
    const QColor text=palette().color(QPalette::WindowText), dim=Fade(text,95), mark=palette().color(QPalette::Highlight);
    const bool light=Theme::Light(); const QColor colors[2]={Theme::Color("beta",light),Theme::Color("alpha",light)};
    const int line=QFontMetrics(Mono()).height();
    if (!error.isEmpty()) { p.setPen(items.empty()?dim:Theme::Color("amber",light)); p.drawText(QRect(8,4,width()-16,items.empty()?height():line+4),Qt::AlignLeft|Qt::AlignTop|Qt::TextWordWrap,error); }
    if (items.empty()) return;

    // Arrows first, under the kets: those of the chosen kets and those that touch the ket under the cursor.
    for (size_t i=0;i<arrows.size();i++)
    {
      const Arrow& a=arrows[i];
      const bool touched=a.from==hover || a.to==hover;
      if (!touched && !On(items[a.from])) continue;
      const bool strong=hover>=0?touched:Runs(a);
      const QRect f=items[a.from].box, t=items[a.to].box;
      const int dir=t.center().x()>f.center().x()?1:-1, dy=a.alpha?-3:3;
      const QPointF s(dir>0?f.right()+3:f.left()-3,f.center().y()+dy), e(dir>0?t.left()-4:t.right()+4,t.center().y()+dy);
      const double bend=(0.33+0.22*((i*7)%10)/9.0)*(e.x()-s.x());   // each arrow its own curve, so they do not pile up
      QPainterPath path(s);
      path.cubicTo(s.x()+bend,s.y(),e.x()-bend,e.y(),e.x(),e.y());
      const QColor c=Fade(colors[a.alpha],strong?235:55);
      p.setBrush(Qt::NoBrush);
      p.setPen(QPen(c,strong?1.6:1.0,a.alpha?Qt::SolidLine:Qt::DashLine));
      p.drawPath(path);
      p.setPen(Qt::NoPen); p.setBrush(c);
      const QPointF head[3]={e,QPointF(e.x()-6*dir,e.y()-3),QPointF(e.x()-6*dir,e.y()+3)};
      p.drawPolygon(head,3);
    }

    QFont bold=font(); bold.setBold(true);
    QFont small=font(); small.setPointSizeF(font().pointSizeF()*0.85);
    for (const auto& l:labels) { const bool title=l.second.contains('='); p.setFont(title?bold:small); p.setPen(title?text:dim); p.drawText(l.first,l.second); }
    for (size_t i=0;i<items.size();i++)
    {
      const Item& it=items[i];
      const bool on=On(it);
      p.setPen(int(i)==hover?QPen(mark,1.2):Qt::NoPen);
      p.setBrush(on?Fade(mark,70):QColor(Qt::transparent));
      p.drawRoundedRect(it.box,4,4);
      p.setFont(Mono()); p.setPen(on?text:dim);
      p.drawText(it.box,Qt::AlignCenter,it.ket.ket.empty()?QString("%1 determinants").arg(it.ket.determinants,0,'f',0):QString::fromStdString(it.ket.ket));
      p.setFont(small); p.setPen(dim);
      const QString mirror=Mirror(it);
      p.drawText(QRect(it.box.left()+2,it.box.bottom()+3,400,line),Qt::AlignLeft|Qt::AlignVCenter,"Ms = "+Half(it.ket.nalpha-it.ket.nbeta));
      if (!mirror.isEmpty() && !it.chips.empty())
        p.drawText(QRect(it.chips.back().right()+6,it.chips.back().top(),400,line),Qt::AlignLeft|Qt::AlignVCenter,QString::fromUtf8("\xE2\x89\xA1 ")+mirror);
      for (size_t c=0;c<it.chips.size();c++)
      {
        const bool lit=ChipOn(it,it.ket.two_s[c]);
        p.setPen(lit?Qt::NoPen:QPen(dim,1)); p.setBrush(lit?mark:QColor(Qt::transparent));
        p.drawRoundedRect(it.chips[c].adjusted(0,1,0,-1),3,3);
        p.setPen(lit?palette().color(QPalette::HighlightedText):dim);
        p.drawText(it.chips[c],Qt::AlignCenter,Letter(it.ket.two_s[c]));
      }
    }
  }

  QString Tip(int i,int chip) const
  {
    const Item& it=items[i];
    const QString where=SectorName(it.ket.nalpha,it.ket.nbeta);
    if (chip>=0)
    {
      const int s=it.ket.two_s[chip];
      const QString name=QString::fromStdString(SpinCSF::MultipletName(s));
      if (it.ket.ket.empty()) return tr("%1 of %2: %3 determinants, not expanded.").arg(name,where).arg(it.ket.determinants,0,'f',0);
      QStringList rows=QString::fromStdString(FockExpansion(norb,it.ket.nalpha,it.ket.nbeta,s)).split('\n');
      if (rows.size()>40) { rows=rows.mid(0,40); rows << QString::fromUtf8("\xE2\x80\xA6"); }
      return QString("<b>%1</b> of %2<pre>%3</pre>").arg(name,where,rows.join('\n').toHtmlEscaped());
    }
    QStringList names;
    for (int s:it.ket.two_s) names << QString::fromStdString(SpinCSF::MultipletName(s));
    QString tip=QString::fromUtf8("%1 \xC2\xB7 Ms = %2 \xC2\xB7 %3").arg(where,Half(it.ket.nalpha-it.ket.nbeta),names.join(", "));
    const QString mirror=Mirror(it);
    if (!mirror.isEmpty()) tip+=tr("\nEquivalent to %1 by spin inversion; not computed again.").arg(mirror);
    return tip;
  }
  bool event(QEvent* e) override
  {
    if (e->type()!=QEvent::ToolTip) return QWidget::event(e);
    int chip=-1;
    const int i=At(static_cast<QHelpEvent*>(e)->pos(),&chip);
    if (i<0) QToolTip::hideText(); else QToolTip::showText(static_cast<QHelpEvent*>(e)->globalPos(),Tip(i,chip),this);
    return true;
  }
  void mouseMoveEvent(QMouseEvent* e) override { const int h=At(e->pos()); if (h!=hover) { hover=h; update(); } }
  void leaveEvent(QEvent*) override { if (hover>=0) { hover=-1; update(); } }
  void mouseReleaseEvent(QMouseEvent* e) override
  {
    int chip=-1;
    const int i=At(e->pos(),&chip);
    if (e->button()==Qt::LeftButton && i>=0 && isEnabled()) Press(i,chip);
  }

  // A chip toggles its multiplet; the ket toggles all of its chips.
  void Press(int i,int chip)
  {
    const Item it=items[i];
    const vector<int> spins=chip<0?it.ket.two_s:vector<int>(1,it.ket.two_s[chip]);
    bool any=false;
    for (int s:spins) any=any || ChipOn(it,s);
    if (columns[it.column]==np)
    {
      const int ms=it.ket.nalpha-it.ket.nbeta;
      for (const auto& r:offer)
        if (r.first.two_ms==ms && std::find(spins.begin(),spins.end(),r.first.two_s)!=spins.end())
        {
          if (any) chosen.erase(r.first);
          else chosen[r.first]=set<int>(r.second.final_two_s.begin(),r.second.final_two_s.end());
        }
    }
    else
    {
      // An exit belongs to the routes that reach it from the chosen initial states.
      bool reached=false;
      for (const auto& r:offer)
      {
        if (!Lands(r.second,it) || !InitialOn(r.first.two_s,r.first.two_ms)) continue;
        for (int s:spins)
          if (std::find(r.second.final_two_s.begin(),r.second.final_two_s.end(),s)!=r.second.final_two_s.end())
          { reached=true; if (any) chosen[r.first].erase(s); else chosen[r.first].insert(s); }
      }
      if (!reached) { if (changed) changed(tr("Choose an initial state that reaches this ket first.")); return; }
    }
    Commit();
  }

  void Commit()
  {
    PropagatorSettings before,s; string e;
    mine=true;
    if (!GuiInput::Propagator(before,e) || !WriteFockSelection(s=before,chosen,e)) { if (changed) changed(Said(e)); return; }
    bool reset=false;
    for (const char* key:{"INITIAL_MULTIPLETS","INITIAL_MS_COMPONENTS","PARTICLE_SPIN","FINAL_MULTIPLETS","ROUTE_MODE"})
      if (before.Text(key)!=s.Text(key)) { reset=reset || string(key)!="INITIAL_MULTIPLETS"; GuiInput::SetKey(agv,key,s.Text(key),e); }
    GuiInput::SetRoutes(s.routes);
    if (changed) changed(reset?tr("Fock selection written; INITIAL_MS_COMPONENTS, PARTICLE_SPIN, FINAL_MULTIPLETS and ROUTE_MODE were set to ALL, BOTH, AUTO and AUTO.")
                              :tr("Fock selection written to the PROPAGATOR and PROPAGATOR_ROUTE blocks."));
  }

  // PROCESS or the orbital count changed: a route chosen in full stays in full, and a route that did not
  // exist before joins its initial state when that one is chosen.
  void Reshape(const string& key,const string& value)
  {
    const map<FockRoute,RouteDefinition> old=offer;
    const FockSelection was=chosen;
    PropagatorSettings s; PropagatorPlan a,n; FockSelection unused; string e;
    if (!GuiInput::SetKey(agv,key,value,e) || !GuiInput::Propagator(s,e) || !ReadFockSelection(s,a,n,unused,e))
    { if (changed) changed(QString::fromStdString(e)); return; }
    chosen.clear();
    for (const auto& r:old) { const auto w=was.find(r.first); parked[r.first]=w==was.end()?set<int>():w->second; }
    for (const RouteDefinition& r:a.routes)
    {
      if (r.status!="READY") continue;
      const FockRoute k=FockKey(a,r);
      const auto back=parked.find(k);
      const auto o=old.find(k);
      const auto w=was.find(k);
      bool state=false;
      for (const auto& c:was) state=state || (c.first.two_s==k.two_s && c.first.two_ms==k.two_ms && !c.second.empty());
      if (o==old.end() && back!=parked.end()) { if (state) for (int f:r.final_two_s) if (back->second.count(f)) chosen[k].insert(f); }
      else if (o==old.end()?state:(w!=was.end() && w->second.size()==o->second.final_two_s.size()))
        chosen[k]=set<int>(r.final_two_s.begin(),r.final_two_s.end());
      else if (w!=was.end()) chosen[k]=w->second;
      parked.erase(k);
    }
    Commit();
  }
};

Canvas* CanvasOf(QWidget* selector) { return selector?static_cast<Canvas*>(selector->findChild<QWidget*>("FockCanvas")):0; }
}

namespace GuiFock {

QWidget* Create(Agave* agv,QWidget* parent,function<void(const QString&)> changed)
{
  QWidget* box=new QWidget(parent);
  box->setObjectName("G1ppFock");
  QVBoxLayout* root=new QVBoxLayout(box);
  root->setContentsMargins(0,0,0,0);
  QScrollArea* scroll=new QScrollArea(box);
  Canvas* c=new Canvas(scroll);
  c->setObjectName("FockCanvas");
  c->agv=agv; c->changed=changed;

  QHBoxLayout* bar=new QHBoxLayout;
  bar->addWidget(new QLabel(QObject::tr("Spatial orbitals"),box));
  c->orbitals=new QSpinBox(box);
  c->orbitals->setObjectName("FockOrbitals"); c->orbitals->setRange(1,SpinCSF::MaxOrbitals); c->orbitals->setKeyboardTracking(false);
  c->orbitals->setToolTip(QObject::tr("Active proton orbitals (ACTIVE_PROTON_ORBITALS): the lowest ones of the reference. Each holds an alpha and a beta proton."));
  bar->addWidget(c->orbitals);
  const char* names[3]={"Addition","Removal","Both"};
  for (int i=0;i<3;i++)
  {
    QToolButton* b=c->mode[i]=new QToolButton(box);
    b->setObjectName(QString("Fock%1").arg(names[i])); b->setText(QObject::tr(names[i])); b->setCheckable(true); b->setAutoExclusive(true);
    QObject::connect(b,&QToolButton::clicked,c,[c,i](){ c->Reshape("PROCESS",kProcess[i]); });
    bar->addWidget(b);
  }
  QPushButton* clear=new QPushButton(QObject::tr("Clear"),box);
  clear->setObjectName("FockClear");
  clear->setToolTip(QObject::tr("Switches every route off."));
  bar->addStretch(1); bar->addWidget(clear);
  QWidget *head=new QWidget(box); head->setLayout(bar); bar->setContentsMargins(0,0,0,0);
  GuiReflow::Rewrap(head); root->addWidget(head);   // se parte en un panel angosto
  QObject::connect(c->orbitals,QOverload<int>::of(&QSpinBox::valueChanged),c,[c](int n){ c->Reshape("ACTIVE_PROTON_ORBITALS",to_string(n)); });
  QObject::connect(clear,&QPushButton::clicked,c,[c](){ c->chosen.clear(); c->Commit(); });

  scroll->setWidget(c); scroll->setWidgetResizable(true); scroll->setFrameShape(QFrame::NoFrame);
  c->setAutoFillBackground(false); scroll->viewport()->setAutoFillBackground(false);   // the page's own background, in either theme
  scroll->setFixedHeight(300);
  root->addWidget(scroll);
  c->Sync();
  return box;
}

void Sync(QWidget* selector) { if (Canvas* c=CanvasOf(selector)) c->Sync(); }

string Describe(QWidget* selector)
{
  Canvas* c=CanvasOf(selector);
  if (!c) return "missing";
  string columns,kets;
  int initial=0,exits=0,shown=0,run=0;
  for (size_t i=0;i<c->columns.size();i++)
  {
    int n=0;
    for (const Item& it:c->items) n+=(it.column==int(i));
    columns+=(i?",":"")+to_string(c->columns[i]); kets+=(i?",":"")+to_string(n);
  }
  for (const Item& it:c->items)
    for (int s:it.ket.two_s) if (c->ChipOn(it,s)) (c->columns[it.column]==c->np?initial:exits)++;
  for (const Arrow& a:c->arrows) if (c->On(c->items[a.from])) { shown++; run+=c->Runs(a); }
  return "columns "+columns+" kets "+kets+" orbitals "+to_string(c->orbitals->value())+" initial "+to_string(initial)+" exits "+to_string(exits)+
         " arrows "+to_string(shown)+" run "+to_string(run)+(c->error.isEmpty()?"":" error "+c->error.toStdString());
}

bool Press(QWidget* selector,const string& ket,const string& chip)
{
  Canvas* c=CanvasOf(selector);
  if (!c) return false;
  for (const Item& it:c->items)
  {
    if (it.ket.ket!=ket) continue;
    QPoint at=it.box.center();
    if (!chip.empty())
    {
      size_t k=0;
      while (k<it.ket.two_s.size() && Letter(it.ket.two_s[k]).toStdString()!=chip) k++;
      if (k==it.ket.two_s.size()) return false;
      at=it.chips[k].center();
    }
    QMouseEvent release(QEvent::MouseButtonRelease,at,Qt::LeftButton,Qt::NoButton,Qt::NoModifier);
    QApplication::sendEvent(c,&release);
    return true;
  }
  return false;
}
}
