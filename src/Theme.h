/*
This file is part of Agave software.
*/
// Gate U3a: the two themes as token maps.  observatory.qss names its colours as @token@;
// Sheet() fills them from the dark (navy, default) or light (peach) column.
#ifndef AGV_THEME_H
#define AGV_THEME_H

#include <QColor>
#include <QString>

namespace Theme {
// Stylesheet with every @token@ replaced (and @SANS@/@MONO@ left for the caller).
QString Sheet(const QString& templ,bool light);
// One token as a colour (hex tokens only); the visor and the plots read theirs here.
QColor Color(const char* token,bool light);
bool Light();
void SetLight(bool);
}
#endif
