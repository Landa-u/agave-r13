/*
This file is part of Agave software.
*/
#ifndef AGV_DELTASCF_H
#define AGV_DELTASCF_H

#include <string>
#include <vector>

class QM;

// One row per final proton sector (one particle added or removed from a converged SCF).
struct DeltaSCFRow {
  std::string process,spin,status,note;   // process ADD|REMOVE, spin ALPHA|BETA
  int n_initial[2]={0,0},n_final[2]={0,0};
  bool converged=false;
  int cycles=0;
  double e_initial=0,e_final=0,m_initial=0,m_final=0;   // HF and HF+MP2 total energies
  double s2_expected=0,s2_actual=0;
  bool mp2=false;
};

class DeltaSCF {
public:
  // Electron N-1 and N+1 total energies (one electron of the given spin removed or added) from converged SCFs.
  // The initial state is restored before returning; after it the ADPT object of qm is stale and must be prepared again.
  static bool ElectronEnergies(QM*,int spin,double& e0,double& e_minus,double& e_plus,std::string& error);
  // spin: 0 alpha, 1 beta, 2 both. base: file base for <base>_delta_scf.csv (0 = archive only).
  // Restores the initial state before returning; false means nothing usable (see error).
  static bool Run(QM*,bool add,int spin,const char* base,std::vector<DeltaSCFRow>&,std::string& error);
  // <base>_proton_affinity.csv: Koopmans (from the current orbitals) plus whatever of
  // <base>_delta_scf*.csv and <base>_propagator_{poles,certification}.csv exists. False if nothing to write.
  // diag_method (0 = off): G1PP diagonal for one proton orbital (diag_orbital 1-based, 0 = highest occupied).
  static bool WriteAffinity(QM*,const char* base,bool delta,bool propagator,const char* diag_method=0,int diag_spin=0,int diag_orbital=0);   // flags: which of those files this run wrote
};
#endif
