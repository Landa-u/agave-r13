/*
This file is part of Agave software.
*/
// MD tab of Telemetry: the MD_* and DISPERSION* keys, the launch (another process of this same binary, so the
// session is never touched while it runs) and the result read from <job>_md_steps.csv.
#ifndef AGV_GUIMD_H
#define AGV_GUIMD_H

#include <map>
#include <string>
#include <vector>
#include <QWidget>

class Agave;
class CycleChart;
class QComboBox;
class QLabel;
class QLineEdit;
class QProcess;
class QPushButton;

class GuiMD : public QWidget
{
  Q_OBJECT
  public:
    GuiMD(Agave*,QWidget* parent);
    ~GuiMD();
    QWidget* report;   // resultado y certificacion: lo adopta Telemetry
    void Refresh(void);   // fields from the session, dimmed ones, launch button
  private:
    struct Field { const char* key; const char* def; QLineEdit* edit; QComboBox* pick; QLabel* name; };
    struct Drift { const char* key; const char* def; QLineEdit* edit; QLabel *value,*limit,*state; };
    Agave* agv;
    std::vector<Field> fields;
    Drift drift[4];
    QLabel *bandState,*bandWhy,*error,*blocked,*where,*driftValue,*tempValue,*tempText,*momValue;
    QPushButton *launch,*stop,*view;
    CycleChart *conserved,*temperature,*momenta;
    QProcess* process=0;
    std::string base;           // <dir>/<job> de la corrida
    double used[4]={1,10,200,0.1},target=300.0;
    int atoms=0,steps=0; bool judged=false;
    std::string Value(const char* key) const;
    void Set(const char* key,const QString& value);
    bool Running(void) const;
    void Launch(void);
    void Read(void);
    void Finished(void);
};

#endif
