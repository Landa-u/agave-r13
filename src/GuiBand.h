/*
This file is part of Agave software.
*/
// file actions of the Archivo menu in the menu bar
#ifndef AGV_GUIBAND_H
#define AGV_GUIBAND_H

class Agave;
class QMenu;

namespace GuiBand {
void FileActions(Agave*,QMenu*);   // group "FileActions": disabled while a task runs
}
#endif
