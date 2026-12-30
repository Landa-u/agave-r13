// polos g1pp diagonales de cada especie, con los dos ordenes de especies
#include <Engine.h>
#include <GAPP.h>
#include <JobManager.h>
#include <QM.h>
#include <Species.h>
#include <System.h>
#include <algorithm>
#include <cstdio>
#include <vector>
using namespace std;

int main(int argc,char** argv)
{
  if (argc<2) return 2;
  System* sys=new System();
  JobManager jm(sys,argv[1]);
  if (!jm.input_valid || !jm.qm || !jm.qm->setup) { printf("FAILURE setup\n"); return 1; }
  QMEngine engine(jm.qm); EnergyGradient r; vector<double> x; engine.Coordinates(x);
  if (!engine.Evaluate(x,false,r)) { printf("FAILURE %s\n",r.failure.c_str()); return 1; }
  System* s=jm.qm->sys;
  const char* m[]={"G1PP-2","G1PP-P3","G1PP-3","G1PP-P4"};
  for (int order=0;order<2;order++)
  {
    for (int k=0;k<(int)s->species.size();k++) for (int sp=0;sp<s->species[k]->nspin;sp++) for (int t=0;t<4;t++)
      for (int o=int(s->species[k]->npart[sp])-1,e=o+2;o<e;o++)
    {
      if (o<0 || o>=s->species[k]->nmo[sp]) continue;
      double w=0.0; GAPP g(s);
      const bool ok=g.Diagonal(m[t],k,k,sp,sp,o,o,&w);
      printf("POLE %d %d %d %d %s %d %.12f %.12f\n",order,int(s->species[k]->type),sp,o,m[t],ok,w,s->species[k]->moe[sp][o]);
    }
    reverse(s->species.begin(),s->species.end());
  }
  return 0;
}
