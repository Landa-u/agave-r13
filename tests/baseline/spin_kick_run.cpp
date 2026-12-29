// impulso delta por espin sobre un scf cerrado y propagacion con RTADFT::Step sin campo
// uso: spin_kick_run <job.inp> <dt as> <pasos> <kx> <ky> <kz> <signo beta: -1 triplete, +1 singlete>
// salida: SK t(au) dmu_x dmu_y dmu_z dm_x dm_y dm_z E   (dmu = alfa+beta, dm = alfa-beta)
#include <ComplexMatrix.h>
#include <JobManager.h>
#include <Matrix.h>
#include <QM.h>
#include <RTADFT.h>
#include <SCF.h>
#include <Species.h>
#include <System.h>
#include <Units.h>
#include <cstdio>
#include <cstdlib>
using namespace std;

int main(int argc,char** argv)
{
  if (argc<8) return 2;
  const double dtas=atof(argv[2]),dt=AttosecondToAU(dtas),sb=atof(argv[7]);
  const int steps=atoi(argv[3]);
  System* sys=new System();
  JobManager jm(sys,argv[1]);
  if (!jm.input_valid || !jm.qm || !jm.qm->setup) { printf("FAILURE setup\n"); return 1; }
  QM *qm=jm.qm;
  while (!qm->scf->Converged() && !qm->scf->Failed()) qm->scf->Step();
  if (!qm->scf->Converged()) { printf("FAILURE scf\n"); return 1; }
  Species *sp=sys->species[0];
  sp->SynchronizeRestrictedSpin();
  sp->SetRestrictedSpin(false);
  qm->PrepareForRT();
  RTADFT *rt=qm->rtadft;
  if (!rt) { printf("FAILURE rt\n"); return 1; }
  rt->SetTimeStepAttoseconds(dtas);
  rt->SetFockTolerance(1.0e-9);
  rt->SetEnergyTolerance(1.0e-9);
  rt->SetFieldNone();
  if (!rt->Setup()) { printf("FAILURE rt setup\n"); return 1; }
  auto dip=[&](int s,int c){ return -sp->P[s]->QTrace(sp->D[c]); };
  double p0[2][3];
  for (int s=0;s<2;s++) for (int c=0;c<3;c++) p0[s][c]=dip(s,c);
  // P -> exp(-i k D) P exp(i k D), k con signo opuesto en beta
  for (int s=0;s<2;s++)
  {
    Matrix &f=*sp->Fmid[s];
    f.SetZero();
    for (int c=0;c<3;c++)
      for (int i=0;i<f.NRow();i++)
        for (int j=0;j<f.NCol();j++) f.ShiftValue(i,j,(s?sb:1.0)*atof(argv[4+c])/dt*(*sp->D[c])(i,j));
    f.Symmetrize();
  }
  sp->PropagateRT(dt);
  sp->RTDensity();
  sp->SwitchRT();
  for (int n=1;n<=steps;n++)
  {
    if (!rt->Step()) { printf("FAILURE step %d\n",n); return 1; }
    printf("SK %.12f",n*dt);
    for (int m=0;m<2;m++)
      for (int c=0;c<3;c++) printf(" %.14e",(dip(0,c)-p0[0][c])+(m?-1.0:1.0)*(dip(1,c)-p0[1][c]));
    printf(" %.12f\n",rt->Energy());
  }
  return 0;
}
