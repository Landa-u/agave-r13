/*
This file is part of Agave software.
*/
#include <GuiBand.h>
#include <GuiInput.h>
#include <Agave.h>
#include <QM.h>
#include <RunArchive.h>
#include <SCF.h>
#include <Structure.h>
#include <WinGeo.h>
#include <WinPlot.h>
#include <QActionGroup>
#include <QDir>
#include <QFileDialog>
#include <QFileInfo>
#include <QMenu>
#include <functional>
using namespace std;

namespace GuiBand {

void FileActions(Agave* agv,QMenu* menu)
{
  QActionGroup* group=new QActionGroup(agv); group->setObjectName("FileActions"); group->setExclusive(false);
  auto say=[agv](const QString& t){ agv->wingeo->Say(t); agv->Report("%s",t.toUtf8().constData()); };
  const QString job="agave_run";   // shortcut: fixed run name; the run name lives in the .inp (OUTPUT) for batch
  auto act=[&](const QString& text,const QString& tip,std::function<void()> fn,const char* name){
    QAction* a=menu->addAction(text); a->setToolTip(tip); a->setStatusTip(tip); a->setObjectName(name); group->addAction(a);
    QObject::connect(a,&QAction::triggered,agv,fn); return a; };
  act(QObject::tr("Abrir… (.xyz, .inp, .agvchk)"),QObject::tr("Lee una geometría, un input o un checkpoint"),[agv](){ agv->ReadFile(); },"FileOpen");
  menu->addSeparator();
  act(QObject::tr("Guardar .inp (con su .xyz)"),QObject::tr("Escribe el input portable para agave_batch"),[agv](){ agv->wingeo->ExportBatchInput(); },"FileSaveInp");
  act(QObject::tr("Guardar geometría .xyz"),QObject::tr("Guarda solo la geometría"),[=](){
    if (agv->wingeo->mol->Natom()==0) { say(QObject::tr("No hay geometría que guardar.")); return; }
    QString f=QFileDialog::getSaveFileName(agv,QObject::tr("Guardar .xyz"),QDir::currentPath()+"/geometry.xyz",QObject::tr("Geometría XYZ (*.xyz)"));
    if (f.isEmpty()) return;
    if (!f.endsWith(".xyz",Qt::CaseInsensitive)) f+=".xyz";
    agv->wingeo->mol->WriteXYZ(QFile::encodeName(f).constData()); say(QObject::tr("Guardado %1").arg(f));
  },"FileSaveXyz");
  act(QObject::tr("Vista previa del .inp…"),QObject::tr("Muestra y edita el input tal como lo leerá el motor de texto"),[agv](){ GuiInput::Preview(agv); },"FilePreview");
  menu->addSeparator();
  act(QObject::tr("Exportar tablas (CSV)…"),QObject::tr("Una tabla CSV por cada tabla de resultados"),[=](){
    if (agv->qm->results.blocks.empty()) { say(QObject::tr("Aún no hay resultados: corre un cálculo.")); return; }
    const QString d=QFileDialog::getExistingDirectory(agv,QObject::tr("Exportar tablas a"),QDir::currentPath());
    if (d.isEmpty()) return;
    string error;
    if (agv->qm->results.ExportTables(QFile::encodeName(d+"/"+job).constData(),true,&error)) say(QObject::tr("Tablas escritas en %1").arg(d));
    else say(QString::fromStdString(error));
  },"FileTables");
  act(QObject::tr("Guardar todo…"),QObject::tr("Resultados, tablas, .agvchk, .inp y .xyz en una carpeta"),[=](){
    if (agv->qm->results.blocks.empty()) { say(QObject::tr("Aún no hay resultados: corre un cálculo.")); return; }
    const QString d=QFileDialog::getExistingDirectory(agv,QObject::tr("Guardar todo en"),QDir::currentPath());
    if (d.isEmpty()) return;
    const string folder=QFile::encodeName(d+"/"+job+"_resultados").constData(), base=folder+"/"+QFile::encodeName(job).constData();
    string error;
    if (!QDir().mkpath(QString::fromLocal8Bit(folder.c_str()))) { say(QObject::tr("No se puede crear %1").arg(QString::fromStdString(folder))); return; }
    // the results are written into the folder itself: no loose copy remains in the parent directory
    if (agv->winplot) agv->winplot->StoreLayers(true);   // the Rendering layer recipe travels in this .agvchk only
    const bool saved=agv->qm->scf->SaveResults(base.c_str());
    if (agv->winplot) agv->winplot->StoreLayers(false);
    if (!saved) { say(QObject::tr("No se pudieron guardar los resultados.")); return; }
    if (!agv->qm->results.ExportTables(base,false,&error)) { say(QString::fromStdString(error)); return; }
    if (!GuiInput::SaveInput(agv,base+".inp","geometry.xyz",QFile::encodeName(job).constData(),error)) { say(QString::fromStdString(error)); return; }
    say(QObject::tr("Todo guardado en %1").arg(QString::fromStdString(folder))+" "+GuiInput::Warnings(GuiInput::Current(agv,"geometry.xyz",job.toStdString())));
  },"FileSaveAll");
}
}
