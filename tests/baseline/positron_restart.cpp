// arranque en dos etapas: guardar a mitad o volver al inicio da la misma energia
#include <Checkpoint.h>
#include <JobManager.h>
#include <QM.h>
#include <SCF.h>
#include <System.h>
#include <cstdio>
using namespace std;

static double Finish(QM *qm)
{
  while (!qm->scf->Converged() && !qm->scf->Failed()) qm->scf->Step();
  return qm->scf->Converged() ? qm->scf->PhysicalEnergy() : 0.0;
}

int main(int argc,char** argv)
{
  if (argc<2) return 2;
  JobManager jm(new System(),argv[1]);
  if (!jm.input_valid || !jm.qm || !jm.qm->setup) { printf("FAILURE setup\n"); return 1; }
  QM *qm=jm.qm; string e;
  for (int i=0;i<3;i++) qm->scf->Step();
  if (!Checkpoint::Save(qm,"mid.agvchk",&e)) { printf("FAILURE %s\n",e.c_str()); return 1; }
  const double whole=Finish(qm);
  if (!Checkpoint::RestoreInitial(qm,&e)) { printf("FAILURE %s\n",e.c_str()); return 1; }
  const double initial=Finish(qm);
  if (!Checkpoint::Load(qm,"mid.agvchk",&e)) { printf("FAILURE %s\n",e.c_str()); return 1; }
  const double middle=Finish(qm);
  printf("RESTART %.10f %.10f %.10f\n",whole,initial,middle);
  return 0;
}
