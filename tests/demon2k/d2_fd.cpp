// Gate demon2k-opt2a: pair dispersion D2 (src/DispersionD2.h) as an additive term of the energy + gradient contract.
// Usage: d2_fd atoms <file> [s6]   (per line: atomic number, x, y, z in angstrom) the term alone and its central differences
//        d2_fd <job.inp>           the term added to the SCF of AGAVE through Engine
#include <Atom.h>
#include <DispersionD2.h>
#include <Engine.h>
#include <JobManager.h>
#include <QM.h>
#include <Structure.h>
#include <System.h>
#include <Units.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
using namespace std;

int main(int argc,char** argv)
{
  if (argc>=3 && !strcmp(argv[1],"atoms"))
  {
    ifstream in(argv[2]); vector<int> z; vector<double> x; int an; double q[3];
    while (in>>an>>q[0]>>q[1]>>q[2]) { z.push_back(an); for (int k=0;k<3;k++) x.push_back(AngstromToBohr(q[k])); }
    DispersionD2 d2(z);
    if (!d2.error.empty() || z.empty()) { printf("FAILURE %s ADD %f\n",z.empty()?"no_atoms":d2.error.c_str(),d2.Add(x,0)); return 1; }
    if (argc>3) d2.s6=atof(argv[3]);
    vector<double> g(x.size(),0.0);
    printf("ENERGY %.15e\n",d2.Add(x,&g));
    const double h=1.0e-4; double worst=0.0;
    for (size_t i=0;i<x.size();i++)
    {
      vector<double> xp=x,xm=x; xp[i]+=h; xm[i]-=h;
      worst=max(worst,fabs(g[i]-(d2.Add(xp,0)-d2.Add(xm,0))/(2.0*h)));
      if (i%3==2) printf("GRAD %.12e %.12e %.12e\n",g[i-2],g[i-1],g[i]);
    }
    printf("MAX_DEVIATION %.3e\n",worst);
    return 0;
  }
  if (argc<2) return 2;
  System* sys=new System();
  JobManager jm(sys,argv[1]);
  if (!jm.input_valid || !jm.qm || !jm.qm->setup) { printf("FAILURE setup\n"); return 1; }
  QMEngine engine(jm.qm);
  vector<int> z;
  for (int a=0;a<engine.Natom();a++) z.push_back(sys->mol->atom[a]->atomic_number);
  DispersionD2 d2(z);
  vector<double> x; engine.Coordinates(x);
  EnergyGradient r0,r1;
  if (!engine.Evaluate(x,true,r0)) { printf("FAILURE %s\n",r0.failure.c_str()); return 1; }
  engine.terms.push_back(&d2);
  if (!engine.Evaluate(x,true,r1)) { printf("FAILURE %s\n",r1.failure.c_str()); return 1; }
  vector<double> g(x.size(),0.0);
  const double e=d2.Add(x,&g);
  double dev=fabs(r1.energy-r0.energy-e)+fabs(r1.terms.back().second-e),size=0.0;
  for (size_t i=0;i<x.size();i++) { dev=max(dev,fabs(r1.gradient[i]-r0.gradient[i]-g[i])); size=max(size,fabs(g[i])); }
  printf("TERM %s %.12e\nGRADIENT_SIZE %.3e\nADDITIVE_DEVIATION %.3e\nCOMPLETE %d\n",r1.terms.back().first.c_str(),e,size,dev,r1.gradient_complete?1:0);
  return 0;
}
