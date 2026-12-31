/*
This file is part of Agave software.

    Agave is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, version 3 of the License.

    Agave is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Agave.  If not, see <http://www.gnu.org/licenses/>.

Cite as follows:

R. Flores-Moreno, Agave 2, Guadalajara Jal. (2026)
*/

#include <GuiInput.h>
#include <stdarg.h>
#include <stdio.h>
//#include <pthread.h>
#include <string.h>

/*
#include <iostream>

#include <QtCore>
#include <QtGui>
*/
#if not defined(BATCH)
  #include <QMainWindow>
#endif
/*
#include <QMessageBox>
#include <QFileDialog>
*/
#include <System.h>
#include <AgaveVersion.h>
#include <Checkpoint.h>
#include <Parameter.h>
#include <QM.h>
#include <Agave.h>
#include <FrameChrome.h>
#if not defined(BATCH)
#include <GuiBand.h>
#include <Model.h>
#include <Viewer.h>
#include <Plotter.h>
#include <WinGeo.h>
#include <WinPlot.h>
#include <WinOPT.h>
#include <WinQM.h>
#include <WinSpecies.h>
#include <WinProp.h>
#include <WinAngular.h>
#include <WinSCF.h>
#include <WinRT.h>
#endif

static const char *READ_FORMATS[] = {"AGV","XYZ","D2K","CHK",NULL};
static const char *WRITE_FORMATS[] = {"AGV","XYZ",NULL};

#if defined(BATCH)
Agave::Agave( System* isys, int argc, char** argv )
#else
Agave::Agave( System* isys, QApplication *iapp, int argc, char** argv )
     : QMainWindow( 0 )
#endif
{
  sys = isys;
  qm = new QM(sys);

  strcpy(input_file,"Agave.inp");

  status = 0;

#if not defined(BATCH)
  app = iapp;

  tabWidget = new QTabWidget;

  model = new Model( this );
  viewer = new Viewer( this, sys );
  wingeo = new WinGeo( this );
  winplot = new WinPlot( this , viewer );
  winqm = 0;   // sus paginas lo consultan al crearse
  winqm = new WinQM(this,sys);

  statusbar = new QStatusBar( this );

  int i;
  i = 0;
  while ( READ_FORMATS[i] != NULL )
  {
    RFMTA.push_back( new QAction( tr( READ_FORMATS[i] ), this ) );
    RFMTA[i]->setStatusTip(tr("Open file in %1 format")
                           .arg(READ_FORMATS[i]));
    RFMTA[i]->setCheckable( true );
    connect( RFMTA[i], SIGNAL(triggered()), this, SLOT( ReadFile() ));
    i++;
  };

  i = 0;
  while ( WRITE_FORMATS[i] != NULL )
  {
    WFMTA.push_back( new QAction( tr( WRITE_FORMATS[i] ), this ) );
    WFMTA[i]->setStatusTip(tr("Open file in %1 format")
                           .arg(WRITE_FORMATS[i]));
    WFMTA[i]->setCheckable( true );
    connect( WFMTA[i], SIGNAL(triggered()), this, SLOT( WriteFile() ));
    i++;
  };

  imgAct = new QAction(tr("&Image"), this);
  imgAct->setStatusTip(tr("Write image file"));
  connect(imgAct, SIGNAL(triggered()), this, SLOT(WriteImage()));

  quitAct = new QAction(tr("&Salir"), this);
  quitAct->setShortcut(tr("Ctrl+Q"));
  quitAct->setStatusTip(tr("Cierra la aplicación"));
  connect(quitAct, SIGNAL(triggered()),
          app, SLOT(closeAllWindows()));

  /*
  runAct = new QAction(tr("&Run"), this);
  runAct->setStatusTip(tr("Run calculation"));
  connect(runAct, SIGNAL(triggered()), this, SLOT(Run()));
  */

  aboutAct = new QAction(tr("&Acerca de"), this);
  aboutAct->setStatusTip(tr("Información de AGAVE"));
  connect(aboutAct, SIGNAL(triggered()), this, SLOT(About()));

  fileMenu = new QMenu(tr("&Archivo"),this);

  // imagen vive en Rendering
  fileMenu->setObjectName("FileMenu");
  GuiBand::FileActions(this,fileMenu);
  fileMenu->addSeparator();
  fileMenu->addAction( quitAct );

  helpMenu = new QMenu(tr("A&yuda"),this);
  helpMenu->addAction(aboutAct);

  //calcMenu = new QMenu(tr("&Calculation"),this);
  //calcMenu->addAction(runAct);


  menuBar()->addMenu(fileMenu);
  menuBar()->addMenu(helpMenu);
  FrameChrome::Install(this);

  QWidget *visualizer = new QWidget(this);
  QHBoxLayout *mainLayout = new QHBoxLayout;
  mainLayout->setContentsMargins(4,4,4,4);
  visualizer->setLayout(mainLayout);


  //tabWidget->addTab( viewer , QString("Display") );
  tabWidget->addTab( wingeo , QString("Builder") );
  tabWidget->addTab( winplot , QString("Plotter") );
  tabWidget->addTab( winqm , QString("Calculator") );

  // The previous fixed grid and 2000x600 window compressed the OpenGL view
  // and clipped controls on ordinary screens.  A splitter gives the molecule
  // most of the space while keeping every control reachable through a scroll
  // area on smaller displays.
  QSplitter *workspace=new QSplitter(Qt::Horizontal,visualizer);
  workspace->setChildrenCollapsible(false);
  viewer->setMinimumSize(480,360);
  viewer->setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Expanding);

  QScrollArea *controlsArea=new QScrollArea(workspace);
  controlsArea->setWidget(tabWidget);
  controlsArea->setWidgetResizable(true);
  controlsArea->setMinimumWidth(400);
  controlsArea->setHorizontalScrollBarPolicy(Qt::ScrollBarAsNeeded);
  controlsArea->setVerticalScrollBarPolicy(Qt::ScrollBarAsNeeded);

  workspace->addWidget(viewer);
  workspace->addWidget(controlsArea);
  workspace->setStretchFactor(0,4);
  workspace->setStretchFactor(1,2);
  workspace->setSizes(QList<int>() << 900 << 480);
  mainLayout->addWidget(workspace);

  setCentralWidget( visualizer );
  setStatusBar(statusbar);

  //timer = new QTimer(this);

  snprintf(program_name,sizeof(program_name),"AGAVE %s",AGAVE_VERSION_NAME);
  setWindowTitle(program_name);
  resize(1400,900);
#endif
}

/*
Agave::~Agave()
{
}
*/


void Agave::Report( const char *fmt, ... )
{
  va_list args;
  char    s[MAXSTR];

#if defined(BATCH)
  const char *shown=fmt;
#else
  const QByteArray text=tr(fmt).toUtf8(); const char *shown=text.constData();
#endif
  va_start( args , fmt );
  vsnprintf(s , sizeof(s), shown , args );
  va_end( args );

#if not defined(BATCH)
  if (statusbar) statusbar->showMessage( QString( s ) );
#endif
}

#if not defined(BATCH)
void Agave::About()
{
  char str[MAXSTR];

  snprintf(str,sizeof(str),"%s\n\nCopyright 2025-2026 Roberto Flores-Moreno\nroberto.floresmoreno.qt@gmail.com",program_name);
  QMessageBox::about( this, "About Agave",str);
}

void Agave::ReadFile()
{
  if (winqm && (winqm->TaskRunning() || (winqm->winopt && winqm->winopt->busy))) return;
  char fileformat[MAXSTR];
  size_t i;

  for ( i = 0 ; i < RFMTA.size() ; i++ )
  {
    if ( RFMTA[i]->isChecked() )
    {
      RFMTA[i]->setChecked( false );
      snprintf(fileformat,sizeof(fileformat),"%s",((RFMTA[i]->text()).toStdString()).c_str());
      break;
    };
  };

  QString filter("All Files (*.*)");
  filter +=      "\nAgave visualization checkpoint (*.agvchk)";
  filter +=      "\nXYZ geometry (*.xyz)";
  filter +=      "\nAGAVE input (*.inp)";
  QString fn = QFileDialog::getOpenFileName(this,
                 QString("Read file"),
                 QDir::currentPath(),
                 filter);
  if ( ! ( fn.isEmpty() || fn.isNull() ) )
  {
    char filename[MAXSTR];

    const QByteArray encoded=QFile::encodeName(fn);
    if (encoded.size()>=MAXSTR)
    {
      QMessageBox::warning(this,tr("Read file"),tr("The selected path is too long for this version of Agave."));
      return;
    }
    snprintf(filename,sizeof(filename),"%s",encoded.constData());
    // Checkpoints are self-describing.  Selecting an .agvchk file must work
    // even when the user did not manually switch the read-format action to CHK.
    const QString lowerName=fn.toLower();
    if (lowerName.endsWith(".inp"))
    {
      std::string error;
      if (!OpenInputFile(fn,error)) QMessageBox::critical(this,tr("Read input"),QString::fromStdString(error));
      return;
    }
    if (lowerName.endsWith(".agvchk") || lowerName.endsWith(".chk"))
      snprintf(fileformat,sizeof(fileformat),"CHK");
    Report( "Reading file %s ...", filename );
    string tit = program_name;
    tit += ":";
    tit += filename;
    setWindowTitle( tit.c_str() );
    // Stop timers and invalidate all SCF results before releasing matrices
    // referenced by the plotting and calculation windows.
    if (winqm && winqm->winscf) winqm->winscf->ResetForNewGeometry();
    #ifndef BATCH
    if (viewer && viewer->plotter){ viewer->plotter->Clear();}
    #endif
    if(winplot)winplot->ResetEndpoints();
    qm->setup=false;
    bool read_ok=true;
    if (strcasecmp(fileformat,"CHK")==0)
    {
      std::string checkpoint_error;
      if (wingeo) wingeo->RememberGeometry();
      read_ok=Checkpoint::Load(qm,filename,&checkpoint_error);
      if (!read_ok)
        QMessageBox::critical(this,tr("Read checkpoint"),QString::fromStdString(checkpoint_error));
      else
      {
        if (viewer && viewer->plotter) viewer->plotter->ClearFieldCache();
        // Preserve the user-selected field box across checkpoint loads.
        if (winqm && winqm->winscf) winqm->winscf->LoadedCheckpoint();
        if (winqm && winqm->winprop) emit winqm->winprop->checkpointLoaded();
        if (winqm && winqm->winangular) winqm->winangular->LoadedCheckpoint();
        if (winplot) winplot->LoadedCheckpoint();
      }
    }
    else
    {
      if (wingeo) wingeo->RememberGeometry();   // one undo step, and no stale redo
      sys->ClearSCFData();
      sys->ReadFile(filename,fileformat);
    }
    if (read_ok)
    {
      viewer->FitToScene();
      viewer->Redraw();
      wingeo->Update();
      opened_file=fn;
      opened_run=qm->results.scf_run;
      if (winplot) winplot->RefreshFields();   // the no-initial-state card
      Report( "Reading file %s ... DONE", filename );
    }
  };
}

bool Agave::OpenInputFile(const QString& fn,std::string& error)
{
  if (winqm && (winqm->TaskRunning() || (winqm->winopt && winqm->winopt->busy))) { error="A calculation is running: stop it first."; return false; }
  if (!GuiInput::Check(QFile::encodeName(fn).constData(),error)) return false;   // before any window is reset
  if (winqm && winqm->winscf) winqm->winscf->ResetForNewGeometry();
  if (viewer && viewer->plotter) viewer->plotter->Clear();
  if (winplot) winplot->ResetEndpoints();
  if (wingeo) wingeo->RememberGeometry();   // one undo step brings the previous geometry back
  if (!GuiInput::Open(this,QFile::encodeName(fn).constData(),error)) return false;
  viewer->FitToScene();
  viewer->Redraw();
  wingeo->Update();
  if (winqm) for (WinSpecies* w:{winqm->winelectron,winqm->winpositron,winqm->winhydrogen,winqm->winproton}) if (w) w->ShowBasis();
  if (winqm) { winqm->winscf->Sync(); winqm->winrt->SyncField(); }
  Report("Read input %s", QFile::encodeName(fn).constData());
  opened_file=fn;
  return true;
}

void Agave::WriteFile()
{
  char sffmt[MAXSTR];
  char fileformat[MAXSTR];
  QString ffmt;
  size_t i;

  for ( i = 0 ; i < WFMTA.size() ; i++ )
  {
    if ( WFMTA[i]->isChecked() )
    {
      WFMTA[i]->setChecked( false );
      snprintf(sffmt,sizeof(sffmt),"%s",((WFMTA[i]->text()).toLatin1()).data());
      snprintf(fileformat,sizeof(fileformat),"%s",sffmt);
      // File extension comes only from first 3 characters
      sffmt[3] = '\0';
      ffmt = sffmt;
      break;
    };
  };
  QString initialPath = QDir::currentPath() + "/untitled.";
  initialPath = initialPath + ffmt.toLower();
  QString fn = QFileDialog::getSaveFileName( this,
               tr( "Write %1 file").arg(ffmt.toUpper()),
               initialPath, tr("All Files (*.%1)").arg(ffmt.toLower()) );
  if ( ! ( fn.isEmpty() || fn.isNull() ) )
  {
    char filename[MAXSTR];

    const QByteArray encoded=QFile::encodeName(fn);
    if (encoded.size()>=MAXSTR)
    {
      QMessageBox::warning(this,tr("Write file"),tr("The selected path is too long for this version of Agave."));
      return;
    }
    snprintf(filename,sizeof(filename),"%s",encoded.constData());
    Report( "Writing file %s ...", filename );
    sys->WriteFile(filename,fileformat);
    // qm->WriteFile(filename);
    Report( "Writing file %s ... DONE", filename );
  };
}
#endif

void Agave::SetCursor( const char *type )
{
#if not defined(BATCH)
  QString typestr = type;
  QCursor cursor;
  if ( typestr == "Normal" )
  {
    cursor = QCursor( Qt::ArrowCursor );
  }
  else if ( typestr == "Wait" )
  {
    cursor = QCursor( Qt::WaitCursor );
  }
  else if ( typestr == "Selection" )
  {
    cursor = QCursor( Qt::PointingHandCursor );
  };
  setCursor( cursor );
#endif
}


#if not defined(BATCH)
void Agave::WriteImage()
{
  winplot->AskImage();
}
#endif

/*
void Agave::Run()
{
  sys->WriteFile("Agave.inp","AGV");
  qm->ReadFile("Agave.inp");
  app->closeAllWindows();
}
*/
