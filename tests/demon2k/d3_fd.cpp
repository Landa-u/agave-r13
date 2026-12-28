// Gate demon2k-opt2b: D3 dispersion with Becke-Johnson damping (src/DispersionD3.h), the term alone and its central differences.
// Usage: d3_fd <file> [s6 s8 a1 a2]   (per line: atomic number, x, y, z in angstrom; a2 in bohr)
#include <DispersionD3.h>
#include <Units.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
using namespace std;

int main(int argc,char** argv)
{
  if (argc<2) return 2;
  ifstream in(argv[1]); vector<int> z; vector<double> x; int an; double q[3];
  while (in>>an>>q[0]>>q[1]>>q[2]) { z.push_back(an); for (int k=0;k<3;k++) x.push_back(AngstromToBohr(q[k])); }
  DispersionD3 d3(z);
  if (argc>5) { d3.s6=atof(argv[2]); d3.s8=atof(argv[3]); d3.a1=atof(argv[4]); d3.a2=atof(argv[5]); }
  vector<double> g(x.size(),0.0);
  const double e=d3.Add(x,&g);
  if (!std::isfinite(e)) { printf("FAILURE %s ADD %f\n",d3.error.c_str(),e); return 1; }
  printf("ENERGY %.15e\n",e);
  for (size_t a=0;a<z.size();a++) printf("CN %.12e\n",d3.coordination[a]);
  const double h=1.0e-4; double worst=0.0;
  for (size_t i=0;i<x.size();i++)
  {
    vector<double> xp=x,xm=x; xp[i]+=h; xm[i]-=h;
    worst=max(worst,fabs(g[i]-(d3.Add(xp,0)-d3.Add(xm,0))/(2.0*h)));
    if (i%3==2) printf("GRAD %.12e %.12e %.12e\n",g[i-2],g[i-1],g[i]);
  }
  printf("MAX_DEVIATION %.3e\n",worst);
  return 0;
}
