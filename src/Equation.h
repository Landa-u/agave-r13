#if not defined(BATCH)
#ifndef AGV_EQUATION_H
#define AGV_EQUATION_H
// Ecuaciones de la GUI: PNG renderizados con tools/render_equations.py (negro sobre transparente), recoloreados con el tema.
#include <QWidget>
#include <QString>

namespace Equation {
// Imagen de la ecuación `key` (sin título).
QWidget* Image(const QString& key,QWidget* parent);
// Ecuación con su encabezado "Ecuación (n) · nombre" encima.
QWidget* Block(const QString& key,QWidget* parent);
// "Ecuación (n)" y el nombre, para tablas.
QString Caption(const QString& key);
// Título de método con su icono "?" a la derecha.
QWidget* Header(const QString& title,const QString& tip,QWidget* parent);
// Icono "?" que muestra `tip` al colocar el cursor.
QWidget* Info(const QString& tip,QWidget* parent);
}
#endif
#endif
