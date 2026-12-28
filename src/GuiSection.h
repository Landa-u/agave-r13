/*
This file is part of Agave software.
*/
// bloque plegable: encabezado que abre y cierra su cuerpo
#ifndef AGV_GUISECTION_H
#define AGV_GUISECTION_H
#include <QToolButton>
#include <QVBoxLayout>
#include <QWidget>

class GuiSection : public QWidget
{
public:
  QToolButton *head;
  QWidget *body;
  QVBoxLayout *col;
  GuiSection(const QString& title,bool open,QWidget *parent=nullptr) : QWidget(parent)
  {
    setProperty("section",true);
    QVBoxLayout *v=new QVBoxLayout(this);v->setContentsMargins(0,0,0,0);
    head=new QToolButton(this);head->setObjectName("SectionHead");head->setCheckable(true);
    head->setText(title);head->setToolButtonStyle(Qt::ToolButtonTextBesideIcon);
    head->setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Fixed);
    body=new QWidget(this);col=new QVBoxLayout(body);
    v->addWidget(head);v->addWidget(body);
    QObject::connect(head,&QToolButton::toggled,this,[this](bool on){ head->setArrowType(on?Qt::DownArrow:Qt::RightArrow);body->setVisible(on); });
    head->setChecked(open);head->setArrowType(open?Qt::DownArrow:Qt::RightArrow);body->setVisible(open);
  }
};
#endif
