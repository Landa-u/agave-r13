#include <QApplication>
#include <QCheckBox>
#include <QTableWidget>
#include <QListWidget>
#include <QComboBox>
#include <QTabWidget>
#include <Agave.h>
#include <QM.h>
#include <System.h>
#include <Structure.h>
#include <Atom.h>
#include <Checkpoint.h>
#include <WinGeo.h>
#include <WinPlot.h>
#include <WinQM.h>
#include <WinOPT.h>
#include <WinSCF.h>
#include <Viewer.h>
#include <Plotter.h>
#include <Grid.h>
#include <Surface.h>
#include <AutoView.h>
#include <cassert>
#include <cmath>
#include <iostream>
int main(int argc,char** argv) {
  QApplication app(argc,argv);System sys;Agave agave(&sys,&app,1,argv);
  std::string error;assert(argc==2);
  assert(Checkpoint::Load(agave.qm,argv[1],&error));
  agave.wingeo->Update();
  auto atoms=agave.wingeo->findChild<QTableWidget*>();assert(atoms&&atoms->rowCount()==sys.mol->Natom());
  assert(atoms->isColumnHidden(1)&&atoms->isColumnHidden(3)&&atoms->isColumnHidden(5));
  atoms->item(0,9)->setCheckState(Qt::Unchecked);assert(!agave.viewer->AtomVisible(0));
  atoms->item(0,9)->setCheckState(Qt::Checked);assert(agave.viewer->AtomVisible(0));
  const int original=sys.mol->Natom();agave.wingeo->default_element=1;
  agave.wingeo->PlaceAtom(3,0,0,-1);assert(sys.mol->Natom()==original+1&&!agave.qm->setup);
  agave.wingeo->UndoGeometry();assert(sys.mol->Natom()==original);
  assert(Checkpoint::Load(agave.qm,argv[1],&error));
  agave.wingeo->Update();agave.winqm->winscf->LoadedCheckpoint();
  auto r=SuggestView({-2,-1,0,1,2},true);assert(r.valid&&r.positive>0&&r.negative>0&&r.low<r.high);
  assert(!SuggestView({0,0,0},false).valid);
  agave.winplot->AdjustBox();
  for(const char* name:{"PARTICLE DENSITY","ORBITAL WAVEFUNCTION","OPPOSITE SPIN CONTACT","PAIR DENSITY","FERMI HOLE","WEIZSAECKER KINETIC DENSITY","PAULI KINETIC DENSITY"}) {
    Surface surface(&sys,agave.viewer->plotter->grid);
    snprintf(surface.name,sizeof(surface.name),"%s",name);surface.species=0;surface.spin=0;surface.orbital_number=0;surface.reference_atom=0;
    assert(surface.Compute());for(double x:surface.field->scalar)assert(std::isfinite(x));
    Surface copy(surface);assert(copy.SetSampledScalar(surface.field->scalar));assert(copy.IsValid());
  }
  agave.winplot->SelectEndpoint(1);assert(agave.qm->setup);
  agave.winplot->SelectEndpoint(0);assert(agave.qm->setup);
  auto fields=agave.winplot->findChild<QListWidget*>();assert(fields);
  fields->setCurrentRow(2); // This orbital is negative throughout the box.
  agave.winplot->BuildPlot();assert(agave.viewer->plotter->NSurf()>0);
  assert(agave.viewer->plotter->surface.back()->iso<0);
  fields->setCurrentRow(4); // Particle density: the same grid at both endpoints.
  agave.winplot->PlotDifference();assert(agave.viewer->plotter->NSurf()>0);
  agave.wingeo->resize(1000,760);agave.wingeo->grab().save("/tmp/agave-builder.png");
  agave.winplot->resize(1100,700);agave.winplot->grab().save("/tmp/agave-plotter.png");
  agave.winqm->winopt->resize(900,750);agave.winqm->winopt->grab().save("/tmp/agave-opt.png");
  std::cout<<"Builder selection, visibility, drawing/undo, field evaluation and endpoint switching: PASS\n";
}

