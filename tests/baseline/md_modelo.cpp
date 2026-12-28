// md con un potencial de morse por pares: solo el integrador y los termostatos
// uso: md_modelo h2|h2o|libre dt_fs pasos T0 nve|nhc|ber eslabones|tau_fs frec semilla traj|stat T_bano [leidas]
#include <Engine.h>
#include <MD.h>
#include <NoseHoover.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
using namespace std;

struct Morse : Engine
{
  vector<double> x0; vector<vector<double> > p;   // i, j, D, a, r0
  int Natom() const { return x0.size()/3; }
  void Coordinates(vector<double>& x) const { x=x0; }
  bool Base(const vector<double>& x,bool grad,EnergyGradient& out)
  {
    out.energy=0; out.gradient_complete=true;
    if (grad) out.gradient.assign(x.size(),0.0);
    for (const vector<double>& t:p)
    {
      const int i=3*int(t[0]),j=3*int(t[1]);
      double d[3],r=0; for (int k=0;k<3;k++) { d[k]=x[i+k]-x[j+k]; r+=d[k]*d[k]; }
      r=sqrt(r);
      const double w=exp(-t[3]*(r-t[4])),f=2*t[2]*t[3]*w*(1-w)/r;
      out.energy+=t[2]*(1-w)*(1-w);
      if (grad) for (int k=0;k<3;k++) { out.gradient[i+k]+=f*d[k]; out.gradient[j+k]-=f*d[k]; }
    }
    return true;
  }
};

int main(int argc,char** argv)
{
  if (argc<11) return 2;
  const string s=argv[1],th=argv[5],mode=argv[9];
  Morse e; vector<double> m;
  if (s=="h2") { e.x0={0,0,0,0,0,1.5}; m={1.00794,1.00794}; e.p={{0,1,0.17,1.0,1.4}}; }
  else
  {
    e.x0={0,0,0.2217,0,1.4309,-0.8867,0,-1.4309,-0.8867}; m={15.9994,1.00794,1.00794};
    if (s=="h2o") e.p={{0,1,0.2,1.2,1.81},{0,2,0.2,1.2,1.81},{1,2,0.1,0.6,2.86}};
  }
  MD md(&e,m); md.timestep_fs=atof(argv[2]);
  const int steps=atoi(argv[3]); const double T=atof(argv[10]);
  NoseHoover bath(T,atof(argv[7]),atoi(argv[6]));
  if (th=="nhc") md.bath=&bath;
  if (th=="ber") { md.target=T; md.coupling=md.timestep_fs/atof(argv[6]); }
  md.RandomVelocities(atof(argv[4]),atoi(argv[8]));
  if (argc>11) { const vector<double> v=md.v; md.SetVelocities(v); }   // como MD_VELOCITIES
  string why;
  if (!md.Start(why)) return 1;
  printf("DOF %d\n",md.DegreesOfFreedom());
  for (size_t i=0;i<md.x.size();i++) printf("X %.17g %.17g\n",md.x[i],md.v[i]);
  double k1=0,k2=0,lo=INFINITY,hi=-INFINITY,P=0,L=0; long n=0;
  for (int i=0;i<=steps;i++)
  {
    if (i && !md.Step(why)) return 1;
    const MD::Row& r=md.rows.back();
    lo=min(lo,r.conserved); hi=max(hi,r.conserved); P=max(P,r.momentum); L=max(L,r.angular);
    if (mode=="traj") printf("R %.10g %.12g %.14g %.14g %.14g\n",r.time_fs,r.temperature,r.total,r.conserved,r.heat);
    if (i>=steps/10) { k1+=r.temperature; k2+=r.temperature*r.temperature; n++; }
  }
  printf("MEAN %.8g\nRATIO %.8g\nRANGE %.6g\nP %.3g\nL %.3g\n",k1/n,k2/n/(k1/n*k1/n),hi-lo,P,L);
  return 0;
}
