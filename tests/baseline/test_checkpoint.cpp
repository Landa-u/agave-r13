#include <Checkpoint.h>
#include <QM.h>
#include <SCF.h>
#include <System.h>
#include <Structure.h>
#include <Atom.h>
#include <sstream>
#include <iostream>
#include <cassert>
#include <cmath>
int main(int argc,char** argv) {
  assert(argc==2); System sys; QM qm(&sys); std::string error;
  if(!Checkpoint::Load(&qm,argv[1],&error)){std::cerr<<error<<'\n';return 1;}
  assert(qm.setup && !qm.results.initial_state.empty());
  const size_t frames=qm.results.trajectory.size(), blocks=qm.results.blocks.size();
  const double final_z=sys.mol->atom.back()->z, energy=qm.scf->PhysicalEnergy();
  std::ostringstream saved; assert(Checkpoint::WriteState(&qm,saved,true,&error));
  assert(Checkpoint::RestoreInitial(&qm,&error));
  assert(qm.results.trajectory.size()==frames && qm.results.blocks.size()==blocks);
  assert(qm.setup && std::isfinite(qm.scf->PhysicalEnergy()));
  std::istringstream restored(saved.str()); assert(Checkpoint::ReadState(&qm,restored,&error));
  assert(std::fabs(sys.mol->atom.back()->z-final_z)<1e-14);
  assert(std::fabs(qm.scf->PhysicalEnergy()-energy)<1e-14);
  assert(qm.results.trajectory.size()==frames && qm.results.blocks.size()==blocks);
  std::istringstream truncated(saved.str().substr(0,saved.str().size()-100));
  assert(!Checkpoint::ReadState(&qm,truncated,&error));
  std::cout<<"Checkpoint final/initial/final roundtrip and truncation detection: PASS\n";
}
