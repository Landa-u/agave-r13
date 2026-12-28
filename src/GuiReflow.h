/*
This file is part of Agave software.
*/
// Gate 1366×768: controls that wrap instead of scrolling sideways.
// Reflow lays its items in lines: each line takes as many items as their
// minimum widths allow and shares the spare width by stretch; hidden items
// take no room. Rewrap turns the fixed grid or row of a page into Reflow lines.
#ifndef AGV_GUIREFLOW_H
#define AGV_GUIREFLOW_H

#include <QLayout>
#include <QList>

class Reflow : public QLayout
{
public:
  explicit Reflow(QWidget *parent=0) : QLayout(parent) {}
  ~Reflow();
  void addWidget(QWidget *w,int stretch=1);
  void addItem(QLayoutItem *i) override { Add(i,1); }
  void Add(QLayoutItem *i,int stretch);
  void Break();   // the next item starts a line
  void Fill() { fill=true; }   // the last line takes the height left, as cards in a row do
  int count() const override { return items.size(); }
  QLayoutItem *itemAt(int i) const override { return items.value(i); }
  QLayoutItem *takeAt(int i) override;
  Qt::Orientations expandingDirections() const override { return fill?Qt::Horizontal|Qt::Vertical:Qt::Horizontal; }   // spare height goes to its neighbours unless it fills
  bool hasHeightForWidth() const override { return true; }
  int heightForWidth(int w) const override { return Place(QRect(0,0,w,0),false); }
  QSize minimumSize() const override;
  QSize sizeHint() const override;
  void setGeometry(const QRect& r) override { QLayout::setGeometry(r); Place(r,true); }
private:
  QList<QLayoutItem*> items;
  QList<int> stretches;
  QList<bool> ends;
  bool fill=false;
  int Place(const QRect& r,bool apply) const;
};

namespace GuiReflow {
// Each row of the old layout starts a line and wraps only when too wide; a
// label travels with the field to its right, or with the one under it in a
// row of captions; an item wider than half the grid takes a line of its own.
void Rewrap(QWidget *host);
}
#endif
