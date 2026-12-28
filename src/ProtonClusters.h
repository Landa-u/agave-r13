/*
This file is part of Agave software.
*/
#ifndef AGV_PROTONCLUSTERS_H
#define AGV_PROTONCLUSTERS_H

#include <atomic>
#include <map>
#include <ostream>
#include <string>
#include <vector>

class QM;

struct ClusterOptions {
  bool enabled=false;
  std::vector<double> fractions={0.9,0.8,0.7,0.6,0.5,0.4,0.3,0.2,0.1};   // isovalues as fractions of the maximum proton density, descending
  double mesh=0.05;                // bohr
  double tolerance=5e-3;           // bohr: agreement of the cluster distances between the mesh and the half-step mesh
};

// One connected region of the proton density above an isovalue.
struct ClusterRegion {
  double charge=0,distance=0,sigma_radial=0,sigma_perp=0,peak=0;
  double centroid[3]={0,0,0},dipole[3]={0,0,0},quadrupole[6]={0,0,0,0,0,0}; // about the classical nucleus
  double basin_charge=0;           // reference, independent of the isovalue
  double basin_distance=0;
};
struct ClusterSweep {
  double fraction=0,threshold=0;
  std::vector<ClusterRegion> clusters;   // sorted by distance to the nucleus
};
struct ClusterPair { int i=0,j=0; double angle=0,uncertainty=0; bool eligible=false; };

struct ClusterResult {
  std::string error;               // why nothing was computed
  int nprotons=0,origin=0,main=-1;
  double mass=0,rho_max=0,mesh=0;
  double box[6]={0,0,0,0,0,0};
  std::string status;              // STABLE, COUNT_DIFFERS_FROM_N or NO_STABLE_RANGE
  std::vector<ClusterSweep> sweep;
  std::vector<ClusterPair> pairs;  // at the main isovalue
};

// Proton density clumps seen from the single classical nucleus (see the release note):
// the number of clusters, their distances and the angles between them depend on the isovalue
// and on how many lobes the density has; they are not intrinsic properties of the wavefunction.
class ProtonClusters {
public:
  static bool Analyze(QM*,int origin,double mesh,const std::vector<double>& fractions,ClusterResult&,
                      const std::atomic<bool>* cancel=0);
  static void Report(const ClusterResult&,std::ostream&);   // property,value,unit
  static void Observables(const ClusterResult&,std::map<std::string,double>&,std::map<std::string,std::string>&);
};
#endif
