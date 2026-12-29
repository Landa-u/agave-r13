/*
This file is part of Agave software.
*/
// Gate U2: one editor per criterion key, on the pages of METODO.
// Every edit goes through GuiInput::SetKey, so the live QM and the .inp it saves see the value batch would read.
#ifndef AGV_GUICRITERIA_H
#define AGV_GUICRITERIA_H

#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>
#include <QObject>
class Agave;
class QGridLayout;
class QVBoxLayout;
class QLabel;
class QWidget;

namespace GuiCriteria {
// (key, default text) of every editable key that lives in the QM (not the PROPAGATOR block).
const std::vector<std::pair<std::string,std::string> >& Defaults();

// pagina de mp2, angular y propagador
QWidget* Thresholds(Agave*,const char* method);

// grupos de filas de cada metodo
enum Group { Convergence=0, Certification=1, Acceleration=2, GMatrix=3, Method=4, Limits=5 };

// logical line = two grid rows: editor and restore in columns 2 and 3,
// default and key on the second one, or beside the editor when wide
class Cells : public QObject
{
  public:
    struct Item;
    Cells(Agave*,QWidget* panel,std::function<void()> changed,bool wide=false);
    ~Cells();
    void Attach(QGridLayout*,int line,const char* key,QWidget* name,QLabel* error,QWidget* parent);
    // the keys of method/tab not attached yet; returns the next line
    int AttachRest(const char* method,int tab,QGridLayout*,int line,QLabel* error,QWidget* parent);
    // titulo, filas del grupo y su linea de error, al final de col
    void Block(const QString& title,const char* method,int tab,QVBoxLayout* col);
    QWidget* Advanced(const char* method,QWidget* parent);   // criteria without an input key: shown, never edited
    void Refresh(void);
    void ShowRow(const char* key,bool on);   // la fila entera
    static void ShowEverywhere(const char* key,bool on);
    static void LockAll(bool);
    bool readOnly=false;   // Telemetry: muestra, no edita
    void SetLocked(bool);   // a task runs: no edits and no engine reads
    // las corridas juzgan con estos umbrales; editarlos despues no cambia el veredicto
    void MarkUsed(void);
    void ForgetUsed(void) { used.clear(); }
    std::function<void(bool stale)> onStale;
  private:
    void AddRow(size_t,QGridLayout*,int line,QWidget* name,QLabel* error,QWidget* parent);
    void Apply(size_t,const std::string&);
    Agave* agv; QWidget* panel; std::function<void()> changed; bool wide,locked=false;
    std::vector<Item> items; std::map<std::string,std::string> used;
};
}
#endif
