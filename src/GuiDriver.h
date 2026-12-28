#ifndef GUIDRIVER_H
#define GUIDRIVER_H
#include <QString>

class Agave;

// guion json (AGAVE_DRIVER) y volcado de widgets (AGAVE_DUMP_UI)
namespace GuiDriver
{
  int Run(Agave* agv,const QString& script);
  bool DumpUI(const QString& path,const QString& only=QString());   // only: solo esa clase
}
#endif
