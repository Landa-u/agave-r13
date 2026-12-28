#ifndef AGV_MDRUN_H
#define AGV_MDRUN_H

#include <string>

class QM;
class System;

// claves MD_* y DISPERSION_* de la entrada
struct MDSettings
{
  bool requested=false;
  int steps=100,equilibration=1,chain=3;
  unsigned seed=1;
  double timestep_fs=0.5,temperature=300.0,frequency=1500.0;   // K, cm-1
  double tau_fs=500.0;              // berendsen, como deMon
  int scale_interval=1;
  bool warm_start=false;
  std::string restart;              // estado a continuar
  std::string thermostat="NONE",velocities,rdf;
  double rdf_max=10.0,rdf_width=0.01;                          // angstrom
  std::string dispersion="NONE";
  double s6=1.0,s8=-1.0,a1=-1.0,a2=-1.0;                       // s8, a1, a2 sin valor por defecto
  // cuando se juzga la deriva y con que limites (meV/atomo/ps); solo los lee la gui
  double drift_warning=1.0,drift_fail=10.0,drift_min_ps=0.1;
  int drift_min_steps=200;
};

// escribe <base>_md_{steps.csv,trajectory.xyz,statistics.csv,rdf.csv,restart.txt}
bool RunMD(QM*,System*,const MDSettings&,const char* base,std::string& error);

#endif
