/*
This file is part of Agave software.
*/
#if not defined(BATCH)
#ifndef AGV_TELEMETRY_SNAPSHOTS_H
#define AGV_TELEMETRY_SNAPSHOTS_H

#include <QString>

// Immutable copies handed to Telemetry after each OPT step / Angular progress tick (like SCFSnapshot);
// the panel never reads qm->opt or the analysis while they run.
#include <QStringList>
#include <vector>

struct OptSnapshot
{
  int point=0,cycle=0,scf_cycle=0,scf_max=0;
  double energy=0.0;
  double max_force=0.0,rms_force=0.0,max_disp=0.0,rms_disp=0.0;
  double tol_max_force=1.0,tol_rms_force=1.0,tol_max_disp=1.0,tol_rms_disp=1.0;
  bool done=false,converged=false;
  QString reason;
  std::vector<double> xyz;  // bohr
  QStringList axes;         // coordenadas del scan, "1 2"
  QString trajectory;       // <job>_opt_trajectory.xyz, rewritten by OPT after every accepted step
};

// MP2 is one evaluation: done=false when it starts, then one snapshot with the worst case of the run (-1: not evaluated).
struct MP2Snapshot
{
  bool done=false,completed=false,certified=false,cancelled=false,audit_pass=true;
  double energy=0.0,correlation=0.0;
  double min_denominator=-1.0,tol_denominator=0.0;
  double max_amplitude=-1.0,tol_amplitude=0.0,tol_nonperturbative=0.0;
  long long below_warning=0,zero=0;
  double spin_contamination=-1.0,tol_spin=0.0;
  double sector_sum_error=-1.0,tol_sector_sum=0.0;
  QString status,stability;
};

struct AngularSnapshot
{
  int stage=0;              // 0 idle, 1 main grid, 2 independent check grid
  bool done=false,ok=false;
  int terms=0,failing=0;
  double max_error=0.0,tolerance=1.0e-5;
  QString failure;
};

#endif
#endif
