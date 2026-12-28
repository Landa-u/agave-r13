#ifndef AGV_STATIC_ANALYSIS_H
#define AGV_STATIC_ANALYSIS_H
#include <string>
#include <vector>
#include <atomic>
#include <ProtonClusters.h>
class QM;class Species;
struct LocalDescriptors {
  double rho[2]={0,0},gradient[3]={0,0,0},tau=0,weizsaecker=0,pauli=0;
};
struct StaticObservable {
  std::string name,unit,status;
  double value=0,error=0,tol=0;   // tol: la de esta fila
};
// One row per degenerate orbital subspace (occupied up to the LUMO): weights are averaged per orbital, so they sum to 1.
struct StaticOrbitalRow {
  std::string species,spin,role;   // spin is "" for a restricted species; role: occupied, HOMO, LUMO, HOMO/LUMO
  int block=0,first=0;             // spin block and index of the lowest member orbital
  std::vector<int> members;
  double energy=0,occupation=0,beyond=0,error=0;
  bool bad=false;                  // some l term of this row failed the independent grid check
  std::string base;                // term-name prefix of this row
  std::vector<double> weight;      // l = 0..lmax
};
struct StaticReport {
  std::vector<StaticObservable> values;
  std::vector<StaticOrbitalRow> orbitals;
  std::string error;
  std::string cluster_report;      // property,value,unit text of the proton cluster analysis, empty if not run
  std::string radial_report;       // CSV of the spherically averaged density of every species about the origin, main grid
};
class StaticAnalysis {
public:
  static LocalDescriptors Sample(Species*,double,double,double,bool derivatives=true);
  static bool Run(QM*,int origin_atom,StaticReport&,double tolerance=1e-5,
                  const std::atomic<bool>* cancel=0,int lmax=4,double degeneracy_tol=1e-5,
                  std::atomic<int>* stage=0, // stage: 1 main grid, 2 independent check grid
                  const ClusterOptions* clusters=0);
};
#endif
