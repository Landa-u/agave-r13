// Gate demon2k-1: the energy + gradient contract (src/Engine.h) against central differences of its own energy.
// Usage: engine_fd <job.inp> [h in bohr]
#include <Engine.h>
#include <JobManager.h>
#include <QM.h>
#include <System.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
using namespace std;

// 0.5 k |x - x0|^2 on every coordinate: an additive term whose energy and gradient are known exactly.
struct Spring : EnergyTerm
{
  vector<double> x0; double k;
  const char* Name() const { return "spring"; }
  double Add(const vector<double>& x,vector<double>* g)
  {
    double e=0.0;
    for (size_t i=0;i<x.size();i++) { e+=0.5*k*(x[i]-x0[i])*(x[i]-x0[i]); if (g) (*g)[i]+=k*(x[i]-x0[i]); }
    return e;
  }
};

int main(int argc,char** argv)
{
  if (argc<2) return 2;
  const double h=argc>2?atof(argv[2]):1.0e-3;
  System* sys=new System();
  JobManager jm(sys,argv[1]);
  if (!jm.input_valid || !jm.qm || !jm.qm->setup) { printf("FAILURE setup\n"); return 1; }
  QMEngine engine(jm.qm);
  vector<double> x0; engine.Coordinates(x0);
  EnergyGradient r0,r;
  if (!engine.Evaluate(x0,true,r0)) { printf("FAILURE %s\n",r0.failure.c_str()); return 1; }
  printf("ENERGY %.12f\nCOMPLETE %d\n",r0.energy,r0.gradient_complete?1:0);
  double sum=0.0;
  for (size_t t=0;t<r0.terms.size();t++) { printf("TERM %s %.12f\n",r0.terms[t].first.c_str(),r0.terms[t].second); sum+=r0.terms[t].second; }
  printf("TERMS_MINUS_ENERGY %.3e\n",sum-r0.energy);
  for (size_t t=0;t<r0.term_status.size();t++)
    if (r0.term_status[t].required && !r0.term_status[t].implemented) printf("OMITTED %s\n",r0.term_status[t].name.c_str());
  double worst=0.0;
  for (size_t i=0;i<x0.size();i++)
  {
    vector<double> x=x0; double e[2];
    for (int s=0;s<2;s++)
    {
      x[i]=x0[i]+(s?-h:h);
      if (!engine.Evaluate(x,false,r)) { printf("FAILURE %s\n",r.failure.c_str()); return 1; }
      e[s]=r.energy;
    }
    const double fd=(e[0]-e[1])/(2.0*h);
    printf("GRAD %d %d %.9f %.9f %.2e\n",(int)i/3+1,(int)i%3,r0.gradient[i],fd,r0.gradient[i]-fd);
    worst=max(worst,fabs(r0.gradient[i]-fd));
  }
  printf("MAX_DEVIATION %.3e\n",worst);
  double drift=0.0;   // translational invariance of the analytic gradient: independent of the differences above
  for (int k=0;k<3;k++) { double s=0.0; for (size_t i=k;i<x0.size();i+=3) s+=r0.gradient[i]; drift=max(drift,fabs(s)); }
  printf("NET_FORCE %.3e\n",drift);
  // Back at the first geometry: same energy and gradient, whatever was evaluated in between.
  if (!engine.Evaluate(x0,true,r)) { printf("FAILURE %s\n",r.failure.c_str()); return 1; }
  double back=fabs(r.energy-r0.energy);
  for (size_t i=0;i<x0.size();i++) back=max(back,fabs(r.gradient[i]-r0.gradient[i]));
  printf("RETURN_DEVIATION %.3e\n",back);
  // An additive term enters energy, breakdown and gradient.
  Spring spring; spring.k=0.3; spring.x0=x0; for (size_t i=0;i<x0.size();i++) spring.x0[i]+=0.1*(i+1);
  engine.terms.push_back(&spring);
  EnergyGradient rs;
  if (!engine.Evaluate(x0,true,rs)) { printf("FAILURE %s\n",rs.failure.c_str()); return 1; }
  const double es=spring.Add(x0,0);
  double add=fabs(rs.energy-r0.energy-es)+fabs(rs.terms.back().second-es);
  for (size_t i=0;i<x0.size();i++) add=max(add,fabs(rs.gradient[i]-r0.gradient[i]-0.3*(x0[i]-spring.x0[i])));
  printf("ADDITIVE_DEVIATION %.3e\n",add);
  // A wrong-sized geometry is a reported failure, not a crash.
  vector<double> bad(x0.size()+1,0.0);
  printf("BAD_INPUT %s\n",engine.Evaluate(bad,true,r)?"accepted":r.failure.c_str());
  return 0;
}
