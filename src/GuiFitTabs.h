#ifndef AGV_GUIFITTABS_H
#define AGV_GUIFITTABS_H

#include <QEvent>
#include <QTabBar>
#include <QTabWidget>

// la altura sigue a la pagina visible, no a la mas alta
class FitTabs : public QTabWidget
{
public:
  explicit FitTabs(QWidget *parent=0) : QTabWidget(parent)
  { connect(this,&QTabWidget::currentChanged,this,[this](){ updateGeometry(); }); }
  bool hasHeightForWidth() const override { return true; }
  bool event(QEvent* e) override { if (e->type()==QEvent::LayoutRequest) updateGeometry(); return QTabWidget::event(e); }
  int heightForWidth(int w) const override {
    QWidget *p=currentWidget();
    if (!p) return QTabWidget::heightForWidth(w);
    const int h=p->hasHeightForWidth()?p->heightForWidth(w):p->sizeHint().height();
    return h+tabBar()->sizeHint().height()+4; }
  QSize sizeHint() const override { return QSize(QTabWidget::sizeHint().width(),heightForWidth(width())); }
  QSize minimumSizeHint() const override { return QSize(QTabWidget::minimumSizeHint().width(),heightForWidth(width())); }
};

#endif
