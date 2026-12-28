#if not defined(BATCH)
#include <FrameChrome.h>
#include <QApplication>
#include <QHBoxLayout>
#include <QMainWindow>
#include <QMenuBar>
#include <QMouseEvent>
#include <QToolButton>
#include <QWindow>

namespace {
const int edge=6;

Qt::Edges EdgesAt(QWidget* w,const QPoint& g)
{
  if (w->isMaximized() || w->isFullScreen()) return Qt::Edges();
  const QPoint p=w->mapFromGlobal(g);
  Qt::Edges e;
  if (p.x()<edge) e|=Qt::LeftEdge;
  if (p.x()>=w->width()-edge) e|=Qt::RightEdge;
  if (p.y()<edge) e|=Qt::TopEdge;
  if (p.y()>=w->height()-edge) e|=Qt::BottomEdge;
  return e;
}

class Filter : public QObject
{
  public:
    Filter(QMainWindow* w):QObject(w),win(w){}
    bool eventFilter(QObject* o,QEvent* ev) override
    {
      const QEvent::Type t=ev->type();
      if (t!=QEvent::MouseButtonPress && t!=QEvent::MouseButtonDblClick && t!=QEvent::MouseMove) return false;
      QWidget* w=qobject_cast<QWidget*>(o);
      if (!w || w->window()!=win) return false;
      QMouseEvent* m=static_cast<QMouseEvent*>(ev);
      const Qt::Edges e=EdgesAt(win,m->globalPos());
      if (t==QEvent::MouseMove)
      {
        if (m->buttons()==Qt::NoButton)
        {
          const bool h=e==(Qt::LeftEdge|Qt::RightEdge) ? false : true;
          Q_UNUSED(h);
          if ((e&Qt::LeftEdge && e&Qt::TopEdge) || (e&Qt::RightEdge && e&Qt::BottomEdge)) win->setCursor(Qt::SizeFDiagCursor);
          else if ((e&Qt::RightEdge && e&Qt::TopEdge) || (e&Qt::LeftEdge && e&Qt::BottomEdge)) win->setCursor(Qt::SizeBDiagCursor);
          else if (e&(Qt::LeftEdge|Qt::RightEdge)) win->setCursor(Qt::SizeHorCursor);
          else if (e&(Qt::TopEdge|Qt::BottomEdge)) win->setCursor(Qt::SizeVerCursor);
          else win->unsetCursor();
        }
        return false;
      }
      if (m->button()!=Qt::LeftButton) return false;
      if (e && t==QEvent::MouseButtonPress && win->windowHandle()) { win->windowHandle()->startSystemResize(e); return true; }
      if (w==win->menuBar() && !win->menuBar()->actionAt(m->pos()))   // zona vacía de la barra: mover o maximizar
      {
        if (t==QEvent::MouseButtonDblClick) { win->isMaximized()?win->showNormal():win->showMaximized(); return true; }
        if (win->windowHandle()) { win->windowHandle()->startSystemMove(); return true; }
      }
      return false;
    }
  private:
    QMainWindow* win;
};
}

namespace FrameChrome {
void Install(QMainWindow* w)
{
  if (qEnvironmentVariableIsSet("AGAVE_NATIVE_FRAME")) return;
  w->setWindowFlag(Qt::FramelessWindowHint,true);
  w->setAttribute(Qt::WA_Hover,true);
  QWidget* box=new QWidget(w->menuBar());
  QHBoxLayout* row=new QHBoxLayout(box);row->setContentsMargins(0,0,2,0);row->setSpacing(2);
  const struct { const char *name,*text,*tip; } b[]={{"WinMin","–","Minimizar"},{"WinMax","□","Maximizar"},{"WinClose","✕","Cerrar"}};
  for (const auto& d:b)
  {
    QToolButton* t=new QToolButton(box);t->setObjectName(d.name);t->setText(QString::fromUtf8(d.text));t->setToolTip(QObject::tr(d.tip));
    t->setAutoRaise(true);t->setFixedSize(34,22);row->addWidget(t);
    if (QString(d.name)=="WinMin") QObject::connect(t,&QToolButton::clicked,w,&QMainWindow::showMinimized);
    else if (QString(d.name)=="WinMax") QObject::connect(t,&QToolButton::clicked,w,[w](){ w->isMaximized()?w->showNormal():w->showMaximized(); });
    else QObject::connect(t,&QToolButton::clicked,w,&QMainWindow::close);
  }
  w->menuBar()->setCornerWidget(box,Qt::TopRightCorner);
  qApp->installEventFilter(new Filter(w));
}
}
#endif
