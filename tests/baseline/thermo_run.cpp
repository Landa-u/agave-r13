// Gate thermo: src/Thermo.h sin SCF. stdin: natom, z x y z (bohr), nfreq y frecuencias (cm-1), mult, sigma (0 auto), T P omega0.
#include <Thermo.h>
#include <Element.h>
#include <cstdio>
#include <vector>
using namespace std;

int main()
{
  int na,nf,mult,sig; if (scanf("%d",&na)!=1) return 2;
  vector<int> z(na); vector<double> x(3*na);
  for (int a=0;a<na;a++) if (scanf("%d %lf %lf %lf",&z[a],&x[3*a],&x[3*a+1],&x[3*a+2])!=4) return 2;
  if (scanf("%d",&nf)!=1) return 2;
  vector<double> f(nf); for (double& v:f) if (scanf("%lf",&v)!=1) return 2;
  double T,P,w0; if (scanf("%d %d %lf %lf %lf",&mult,&sig,&T,&P,&w0)!=5) return 2;
  Thermo t; string err;
  if (!t.Setup(z,x,f,mult,sig,err)) { printf("FAILURE %s\n",err.c_str()); return 1; }
  ThermoPoint p; t.Evaluate(T,P,w0,p);
  printf("SIGMA %d\nLINEAR %d\nNNEG %d\nI %.9e %.9e %.9e\n",t.sigma,t.linear?1:0,t.nneglected,t.inertia[0],t.inertia[1],t.inertia[2]);
  printf("ZPE %.9e\nCP %.9e\nS %.9e\nH %.9e\nU %.9e\nG %.9e\nSQ %.9e\nHQ %.9e\nGQ %.9e\n",p.zpe,p.cp,p.s,p.h,p.u,p.g,p.sq,p.hq,p.gq);
  return 0;
}
