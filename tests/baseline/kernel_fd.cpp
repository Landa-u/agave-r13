// KernelMatrix contra la derivada numerica del potencial ajustado (e-, e+)
#include <JobManager.h>
#include <QM.h>
#include <SCF.h>
#include <ADFT.h>
#include <System.h>
#include <Species.h>
#include <Basis.h>
#include <Array.h>
#include <Matrix.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
using namespace std;

int main(int argc,char** argv)
{
  if (argc<2) return 2;
  System* sys=new System();
  JobManager jm(sys,argv[1]);
  if (!jm.input_valid || !jm.qm || !jm.qm->setup) { printf("FAILURE setup\n"); return 1; }
  while (!jm.qm->scf->Converged() && !jm.qm->scf->Failed()) jm.qm->scf->Step();
  ADFT *a=jm.qm->adft; const int n=sys->auxis_unique->nco;
  for (size_t i=0;i<2;i++) for (size_t j=0;j<2;j++)
  {
    Matrix f(n,n); a->KernelMatrix(&f,i,j,ALPHA,ALPHA);
    Array *x=sys->species[j]->x[ALPHA]; Array x0(*x);
    vector<double> v(n),b[2]; const double h=1.0e-4;
    for (int k=0;k<n;k++) v[k]=x0.Value(k)*(1.0+0.5*sin(double(k)));
    for (int s=0;s<2;s++)
    {
      for (int k=0;k<n;k++) x->ShiftValue(k,(s?-2.0:1.0)*h*v[k]);
      a->PotentialAndEnergy();
      for (int k=0;k<n;k++)
      { double t=0; for (int l=0;l<n;l++) t+=(*sys->G)(k,l)*sys->species[i]->z[ALPHA]->Value(l); b[s].push_back(t); }
    }
    for (int k=0;k<n;k++) x->ShiftValue(k,h*v[k]);
    double worst=0,size=0;
    for (int k=0;k<n;k++)
    {
      double t=0; for (int l=0;l<n;l++) t+=f(k,l)*v[l];
      worst=max(worst,fabs(t-(b[0][k]-b[1][k])/(2*h))); size=max(size,fabs(t));
    }
    printf("KERNEL %d %d %.3e %.3e\n",int(i),int(j),worst/size,size);
  }
  return 0;
}
