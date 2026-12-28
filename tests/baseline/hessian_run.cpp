// Gate freq-2: nuclear Hessian (src/Hessian.h). Usage: hessian_run <job.inp> <step A> <fixed atoms 1-based, comma|-> [hE bohr] [pairs i-j,i-j (0-based coordinates)|all]
// Prints H (FD of the analytic gradient) and, when hE>0, the FD of the energy over the listed coordinates.
#include <Engine.h>
#include <Hessian.h>
#include <JobManager.h>
#include <QM.h>
#include <Structure.h>
#include <System.h>
#include <Vibrations.h>
#include <Atom.h>
#include <cstdio>
#include <cstdlib>
#include <utility>
#include <sstream>
using namespace std;

int main(int argc,char** argv)
{
  if (argc<4) return 2;
  System* sys=new System();
  JobManager jm(sys,argv[1]);
  if (!jm.input_valid || !jm.qm || !jm.qm->setup) { printf("FAILURE setup\n"); return 1; }
  QMEngine engine(jm.qm);
  Hessian hs(&engine);
  hs.step=atof(argv[2]);
  if (string(argv[3])!="-") { stringstream ss(argv[3]); string t; while (getline(ss,t,',')) hs.fixed.push_back(atoi(t.c_str())-1); }
  const bool noh=getenv("HESS_NOH")!=0;   // solo las energias de los pares
  if (noh)
  {
    EnergyGradient r; engine.Coordinates(hs.x0);
    if (!engine.Evaluate(hs.x0,false,r)) { printf("FAILURE %s\n",r.failure.c_str()); return 1; }
    hs.e0=r.energy; hs.h.assign(hs.x0.size()*hs.x0.size(),0.0); hs.g0.assign(hs.x0.size(),0.0);
  }
  else if (!hs.Compute()) { printf("FAILURE %s\n",hs.failure.c_str()); return 1; }
  const int n=hs.N();
  printf("ENERGY %.12f\nN %d\nEVALS %d\nASYM %.6e\n",hs.e0,n,hs.evaluations,hs.asymmetry);
  for (int i=0;i<n;i++) { printf("G %d %.12e\n",i,hs.g0[i]); for (int j=0;j<n;j++) printf("H %d %d %.12e\n",i,j,hs.h[size_t(i)*n+j]); }
  if (!noh)
  {
    vector<int> z; for (int a=0;a<n/3;a++) z.push_back(jm.qm->sys->mol->atom[a]->atomic_number);
    Vibrations vib;
    if (!vib.Compute(z,hs.x0,hs.h,hs.fixed)) printf("VIBFAIL %s\n",vib.failure.c_str());
    else
    {
      printf("NTR %d\nZPE %.10e\nNIMAG %d\nTRRES %.6e\n",vib.ntr,vib.zpe,vib.nimaginary,vib.tr_residual);
      for (size_t k=0;k<vib.frequency.size();k++) printf("W %zu %.4f\n",k,vib.frequency[k]);
      for (size_t k=0;k<vib.projected.size();k++) printf("PE %zu %.6e\n",k,vib.projected[k]);
    }
  }
  const double he=argc>4?atof(argv[4]):0.0;
  if (he>0.0)
  {
    vector< pair<int,int> > pr;
    if (argc>5 && string(argv[5])!="all") { stringstream ss(argv[5]); string t; while (getline(ss,t,',')) { int i,j; sscanf(t.c_str(),"%d-%d",&i,&j); pr.push_back(make_pair(i,j)); } }
    else for (int i=0;i<n;i++) for (int j=i;j<n;j++) pr.push_back(make_pair(i,j));
    EnergyGradient r;
    auto E=[&](int i,double di,int j,double dj)
    {
      vector<double> x=hs.x0; x[i]+=di; if (j>=0) x[j]+=dj;
      if (!engine.Evaluate(x,false,r)) { printf("FAILURE %s\n",r.failure.c_str()); exit(1); }
      if (getenv("HESS_DEBUG")) printf("EV %d %g %d %g %.10f\n",i,di,j,dj,r.energy);
      return r.energy;
    };
    for (size_t p=0;p<pr.size();p++)
    {
      const int i=pr[p].first,j=pr[p].second;
      double v;
      if (i==j) v=(E(i,he,-1,0)-2.0*hs.e0+E(i,-he,-1,0))/(he*he);
      else v=(E(i,he,j,he)-E(i,he,j,-he)-E(i,-he,j,he)+E(i,-he,j,-he))/(4.0*he*he);
      printf("HE %d %d %.12e\n",i,j,v);
    }
  }
  if (getenv("HESS_SCAN"))   // E along one coordinate, 7 points of spacing HESS_SCAN bohr
  {
    const double d=atof(getenv("HESS_SCAN")); const int i=getenv("HESS_SCAN_I")?atoi(getenv("HESS_SCAN_I")):n-1;
    for (int k=-3;k<=3;k++)
    {
      vector<double> x=hs.x0; x[i]+=k*d;
      EnergyGradient r;
      if (!engine.Evaluate(x,false,r)) { printf("FAILURE %s\n",r.failure.c_str()); return 1; }
      printf("SC %d %.12f\n",k,r.energy);
    }
  }
  return 0;
}
