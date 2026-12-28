/*
This file is part of Agave software.
*/
#include <GuiReflow.h>
#include <QBoxLayout>
#include <QGridLayout>
#include <QLabel>
#include <QSet>
#include <QWidget>
#include <algorithm>

Reflow::~Reflow() { while (QLayoutItem *i=takeAt(0)) delete i; }

void Reflow::addWidget(QWidget *w,int stretch)
{
  addChildWidget(w);
  items << new QWidgetItem(w); stretches << stretch; ends << false;
  invalidate();
}

void Reflow::Add(QLayoutItem *i,int stretch)
{
  if (QLayout *l=i->layout()) addChildLayout(l);
  items << i; stretches << stretch; ends << false;
  invalidate();
}

void Reflow::Break() { if (!ends.isEmpty()) ends.last()=true; }

QLayoutItem *Reflow::takeAt(int i)
{
  if (i<0 || i>=items.size()) return 0;
  stretches.removeAt(i); ends.removeAt(i);
  return items.takeAt(i);
}

QSize Reflow::minimumSize() const
{
  QSize s;
  for (QLayoutItem *i:items) if (!i->isEmpty()) s=s.expandedTo(i->minimumSize());
  const QMargins m=contentsMargins();
  return s+QSize(m.left()+m.right(),m.top()+m.bottom());
}

QSize Reflow::sizeHint() const
{
  int w=0;
  for (QLayoutItem *i:items) if (!i->isEmpty()) w+=i->sizeHint().width()+std::max(0,spacing());
  const QMargins m=contentsMargins();
  w+=m.left()+m.right();
  return QSize(w,heightForWidth(w));
}

int Reflow::Place(const QRect& r,bool apply) const
{
  const QMargins m=contentsMargins();
  const QRect area=r.marginsRemoved(m);
  const int gap=std::max(0,spacing());
  QList<int> shown;   // visible items, and whether a line must end after each
  QList<bool> end;
  for (int k=0;k<items.size();++k)
  {
    if (!items[k]->isEmpty()) { shown << k; end << false; }
    if (ends[k] && !end.isEmpty()) end.last()=true;
  }
  const auto least=[this](int k){ return items[k]->minimumSize().width(); };
  int y=area.y();
  for (int first=0;first<shown.size();)
  {
    int used=least(shown[first]),last=first+1;
    while (last<shown.size() && !end[last-1] && used+gap+least(shown[last])<=area.width())
      used+=gap+least(shown[last++]);
    int weight=0;
    for (int j=first;j<last;++j) weight+=stretches[shown[j]];
    const int spare=std::max(0,area.width()-used);
    QList<int> widths;
    int given=0,h=0;
    for (int j=first;j<last;++j)
    {
      const QLayoutItem *i=items[shown[j]];
      const int extra=!weight?0:j+1==last?spare-given:spare*stretches[shown[j]]/weight;
      given+=extra;
      widths << least(shown[j])+extra;
      h=std::max(h,std::max(i->minimumSize().height(),i->hasHeightForWidth()?i->heightForWidth(widths.last()):i->sizeHint().height()));
    }
    if (fill && last==shown.size()) h=std::max(h,area.bottom()+1-y);
    if (apply)
      for (int j=first,x=area.x();j<last;++j) { items[shown[j]]->setGeometry(QRect(x,y,widths[j-first],h)); x+=widths[j-first]+gap; }
    y+=h+gap; first=last;
  }
  if (shown.isEmpty()) return m.top()+m.bottom();
  return y-gap-r.y()+m.bottom();
}

void GuiReflow::Rewrap(QWidget *host)
{
  QLayout *old=host->layout();
  if (!old) return;
  QGridLayout *grid=qobject_cast<QGridLayout*>(old);
  struct Cell { int r,c,rs,cs; QLayoutItem *item; };
  QList<Cell> cells;
  for (int i=0;i<old->count();++i)
  {
    Cell x={0,i,1,1,old->itemAt(i)};
    if (grid) grid->getItemPosition(i,&x.r,&x.c,&x.rs,&x.cs);
    if (!x.item->spacerItem()) cells << x;
  }
  std::stable_sort(cells.begin(),cells.end(),[](const Cell& a,const Cell& b){ return a.r<b.r || (a.r==b.r && a.c<b.c); });
  const int columns=grid?grid->columnCount():cells.size();
  Reflow *flow=new Reflow;
  flow->setContentsMargins(old->contentsMargins());
  flow->setSpacing(grid?std::max(grid->horizontalSpacing(),grid->verticalSpacing()):old->spacing());
  while (QLayoutItem *i=old->takeAt(0))
  {
    if (i->spacerItem()) delete i;
    else if (i->layout()) i->layout()->setParent(0);
  }
  delete old;

  QSet<QLayoutItem*> used;
  const auto caption=[](QLayoutItem *i){ return qobject_cast<QLabel*>(i->widget())!=0; };
  const auto at=[&](int r,int c)->QLayoutItem* {
    for (const Cell& x:cells) if (x.r==r && x.c==c && !used.contains(x.item)) return x.item;
    return 0; };
  const auto put=[&](QLayout *into,QLayoutItem *i){   // the spare width goes to fields, not to their captions
    if (QBoxLayout *box=qobject_cast<QBoxLayout*>(into)) { if (i->layout()) box->addLayout(i->layout()); else box->addItem(i); }
    else static_cast<Reflow*>(into)->Add(i,caption(i)?0:1); };
  int row=-1;
  for (const Cell& x:cells)
  {
    if (used.contains(x.item)) continue;
    if (row>=0 && x.r!=row) flow->Break();
    row=x.r; used << x.item;
    QLayoutItem *right=caption(x.item)?at(x.r,x.c+x.cs):0,*below=caption(x.item)?at(x.r+x.rs,x.c):0;
    if (right && caption(right)) right=0;
    if (below && caption(below)) below=0;
    if (right || below)
    {
      // Beside its field when both fit, above it otherwise; a caption row keeps its captions above.
      QLayout *pair=right?static_cast<QLayout*>(new Reflow):new QVBoxLayout;
      pair->setContentsMargins(0,0,0,0); pair->setSpacing(6);
      put(pair,x.item); put(pair,right?right:below);
      used << (right?right:below);
      flow->addItem(pair);
    }
    else if (grid && x.cs*2>columns)
    {
      if (QLabel *l=qobject_cast<QLabel*>(x.item->widget())) l->setWordWrap(true);
      flow->Break(); flow->addItem(x.item); flow->Break();
    }
    else put(flow,x.item);
  }
  host->setLayout(flow);
}
