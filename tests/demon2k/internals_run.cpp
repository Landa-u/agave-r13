// Gate demon2k-opt4: redundant internal coordinates (src/Internals.h) and model Hessian (src/ModelHessian.h).
// Usage: internals_run atoms <file> [fischer|lindh|baker|unity]   (per line: atomic number, x, y, z in angstrom) geometry checks
//        internals_run bfgs                                       B12 on a quadratic
//        internals_run opt <job.inp> [model] [max cycles]         minimisation through Engine
// The step of the opt mode (Newton on H cut to a fixed radius) belongs to this driver; gate 5 replaces it.
#include <Atom.h>
#include <Engine.h>
#include <Internals.h>
#include <JobManager.h>
#include <Matrix.h>
#include <ModelHessian.h>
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

static const double PI=3.14159265358979323846;

static HessianModel Model(const char* name)
{
  if (!strcmp(name,"lindh")) return HessianModel::Lindh;
  if (!strcmp(name,"baker")) return HessianModel::Baker;
  if (!strcmp(name,"unity")) return HessianModel::Unity;
  return HessianModel::Fischer;
}

static void Eigen(const vector<double>& a,int n,vector<double>& w,vector<double>& v)
{
  Matrix m(n,n); w.assign(n,0.0);
  copy(a.begin(),a.end(),m.values);
  m.Diagonalize(&w[0]);
  v.assign(m.values,m.values+n*n);
}

static void PrintPrimitives(const Internals& ic,const vector<double>& x)
{
  static const char* name[]={"STRETCH","BEND","LINEAR","DIHEDRAL"};
  int count[4]={0,0,0,0};
  for (const Primitive& p:ic.prim)
  {
    count[p.kind]++;
    printf("PRIM %s",name[p.kind]);
    for (int a=0;a<(p.kind==Primitive::Stretch?2:(p.kind==Primitive::Dihedral?4:3));a++) printf(" %d",p.atom[a]+1);
    printf(" %.6f\n",p.kind==Primitive::Stretch?BohrToAngstrom(ic.Value(p,x)):ic.Value(p,x)*180.0/PI);
  }
  printf("COUNT %d %d %d %d\nJOINED %d\nPRUNED %d\nPRUNE_UNDONE %d\nNVAR %d\n",count[0],count[1],count[2],count[3],ic.joined,ic.pruned,ic.prune_undone?1:0,ic.Nvar());
}

static int Atoms(int argc,char** argv)
{
  ifstream in(argv[2]); vector<int> z; vector<double> x; int an; double q[3];
  while (in>>an>>q[0]>>q[1]>>q[2]) { z.push_back(an); for (int k=0;k<3;k++) x.push_back(AngstromToBohr(q[k])); }
  Internals ic(z,x);
  PrintPrimitives(ic,x);
  if (!ic.error.empty()) { printf("FAILURE %s\n",ic.error.c_str()); return 1; }
  const int np=ic.prim.size(),nd=x.size(),nv=ic.Nvar();

  // B against central differences of the values
  vector<double> B; ic.Wilson(x,B);
  const double h=1.0e-5; double worst=0.0,largest=0.0;
  for (int i=0;i<np;i++) for (int j=0;j<nd;j++)
  {
    vector<double> xp=x,xm=x; xp[j]+=h; xm[j]-=h;
    double dq=ic.Value(ic.prim[i],xp)-ic.Value(ic.prim[i],xm);
    if (ic.prim[i].kind==Primitive::Dihedral || ic.prim[i].kind==Primitive::LinearBend) dq-=2.0*PI*floor(dq/(2.0*PI)+0.5);
    worst=max(worst,fabs(B[i*nd+j]-dq/(2.0*h))); largest=max(largest,fabs(B[i*nd+j]));
  }
  printf("WILSON_DEVIATION %.3e\nWILSON_LARGEST %.3e\n",worst,largest);

  // A16: the gradient of a function of the distances is recovered from its active components, g_x = B_s^T g_s
  vector<double> gx(nd,0.0),gs,back(nd,0.0),Bs;
  for (size_t a=0;a<z.size();a++) for (size_t b=a+1;b<z.size();b++)
  {
    double d[3],r=0.0;
    for (int k=0;k<3;k++) { d[k]=x[3*a+k]-x[3*b+k]; r+=d[k]*d[k]; }
    r=sqrt(r);
    for (int k=0;k<3;k++) { const double f=(r-2.0-0.1*(a+b))*d[k]/r; gx[3*a+k]+=f; gx[3*b+k]-=f; }
  }
  ic.Gradient(x,gx,gs);
  ic.Active(x,Bs);
  for (int k=0;k<nv;k++) for (int j=0;j<nd;j++) back[j]+=Bs[k*nd+j]*gs[k];
  worst=largest=0.0;
  for (int j=0;j<nd;j++) { worst=max(worst,fabs(back[j]-gx[j])); largest=max(largest,fabs(gx[j])); }
  printf("GRADIENT_DEVIATION %.3e\nGRADIENT_LARGEST %.3e\n",worst,largest);

  // Model Hessian in the active coordinates; with the full rank of G it must equal U^T diag(k) U
  vector<double> k,hs,w,v;
  const HessianModel model=Model(argc>3?argv[3]:"fischer");
  ModelForceConstants(model,ic,x,k);
  ModelHessian(model,ic,x,hs);
  worst=0.0;
  for (int a=0;a<nv;a++) for (int b=0;b<nv;b++)
  {
    double s=0.0;
    for (int i=0;i<np;i++) s+=ic.U[i*nv+a]*k[i]*ic.U[i*nv+b];
    worst=max(worst,fabs(s-hs[a*nv+b]));
  }
  Eigen(hs,nv,w,v);
  printf("FORCE_CONSTANTS"); for (double value:k) printf(" %.6f",value);
  printf("\nHESSIAN_EIGENVALUES"); for (double value:w) printf(" %.6f",value);
  printf("\nHESSIAN_DEVIATION %.3e\n",worst);

  // A19-A22: a step in the active coordinates and back
  vector<double> ds(nv),xn,done; double scale;
  for (int i=0;i<nv;i++) ds[i]=0.05*sin(1.0+i);
  ic.step_tolerance=1.0e-12; ic.step_iterations=200;
  const bool ok=ic.Step(x,ds,0.0,xn,scale);
  ic.Difference(xn,x,done);
  worst=0.0;
  for (int i=0;i<nv;i++) worst=max(worst,fabs(done[i]-ds[i]));
  printf("STEP_CONVERGED %d\nSTEP_DEVIATION %.3e\nSTEP_SCALE %.6f\n",ok?1:0,worst,scale);
  // A23: the same step under a Cartesian RMS limit
  const double limit=0.004;
  const bool ok2=ic.Step(x,ds,limit,xn,scale);
  ic.Difference(xn,x,done);
  double moved=0.0; worst=0.0;
  for (int j=0;j<nd;j++) moved+=(xn[j]-x[j])*(xn[j]-x[j]);
  for (int i=0;i<nv;i++) worst=max(worst,fabs(done[i]-scale*ds[i]));
  printf("LIMITED_CONVERGED %d\nLIMITED_SCALE %.6f\nLIMITED_RMS %.6f\nLIMITED_DEVIATION %.3e\n",ok2?1:0,scale,sqrt(moved/nd),worst);
  return 0;
}

// f = 0.5 x^T A x: quasi-Newton steps with exact line searches from the unit matrix.
static int Quadratic(void)
{
  const int n=6;
  vector<double> A(n*n),h(n*n,0.0),x(n),g(n),w,v;
  for (int i=0;i<n;i++) for (int j=0;j<n;j++) A[i*n+j]=(i==j?2.0+i:0.0)+0.3*sin(1.0+i+j);   // symmetric, positive definite
  for (int i=0;i<n;i++) { h[i*n+i]=1.0; x[i]=1.0+0.5*i; }
  double secant=0.0,gnorm=0.0; int updates=0,cycle=0;
  for (cycle=0;cycle<60;cycle++)
  {
    gnorm=0.0;
    for (int i=0;i<n;i++) { g[i]=0.0; for (int j=0;j<n;j++) g[i]+=A[i*n+j]*x[j]; gnorm=max(gnorm,fabs(g[i])); }
    if (gnorm<1.0e-10) break;
    vector<double> d(n,0.0),gamma(n,0.0);
    Eigen(h,n,w,v);
    for (int m=0;m<n;m++)
    {
      double p=0.0;
      for (int i=0;i<n;i++) p+=v[i*n+m]*g[i];
      for (int i=0;i<n;i++) d[i]-=v[i*n+m]*p/w[m];
    }
    double gd=0.0,dAd=0.0;   // exact line search: BFGS then ends in n steps with H = A
    for (int i=0;i<n;i++) { gd+=g[i]*d[i]; for (int j=0;j<n;j++) dAd+=d[i]*A[i*n+j]*d[j]; }
    for (int i=0;i<n;i++) d[i]*=-gd/dAd;
    for (int i=0;i<n;i++) { x[i]+=d[i]; for (int j=0;j<n;j++) gamma[i]+=A[i*n+j]*d[j]; }
    if (!UpdateBFGS(h,d,gamma)) continue;
    updates++;
    for (int i=0;i<n;i++) { double s=-gamma[i]; for (int j=0;j<n;j++) s+=h[i*n+j]*d[j]; secant=max(secant,fabs(s)); }
  }
  double asym=0.0,dev=0.0;
  for (int i=0;i<n;i++) for (int j=0;j<n;j++) { asym=max(asym,fabs(h[i*n+j]-h[j*n+i])); dev=max(dev,fabs(h[i*n+j]-A[i*n+j])); }
  printf("BFGS_CYCLES %d\nBFGS_UPDATES %d\nBFGS_GRADIENT %.3e\nBFGS_SECANT %.3e\nBFGS_ASYMMETRY %.3e\nBFGS_HESSIAN_DEVIATION %.3e\n",cycle,updates,gnorm,secant,asym,dev);
  // negative curvature and a null step are refused and leave H alone
  vector<double> before=h,d(n,0.0),gamma(n,0.0);
  d[0]=0.1; gamma[0]=-0.1;
  const bool negative=UpdateBFGS(h,d,gamma);
  d[0]=0.0;
  const bool null=UpdateBFGS(h,d,gamma);
  // a positive curvature along the step on a Hessian that is not positive there: the second guard alone
  vector<double> indefinite(n*n,0.0),copy;
  for (int i=0;i<n;i++) indefinite[i*n+i]=-1.0;
  copy=indefinite; d[0]=0.1; gamma[0]=0.1;
  const bool second=UpdateBFGS(indefinite,d,gamma);
  printf("BFGS_REFUSED %d\n",(!negative && !null && h==before && !second && indefinite==copy)?1:0);
  return 0;
}

static int Optimise(int argc,char** argv)
{
  System* sys=new System();
  JobManager jm(sys,argv[2]);
  if (!jm.input_valid || !jm.qm || !jm.qm->setup) { printf("FAILURE setup\n"); return 1; }
  QMEngine engine(jm.qm);
  const HessianModel model=Model(argc>3?argv[3]:"fischer");
  const int max_cycles=argc>4?atoi(argv[4]):50;
  const double radius=0.3;   // the largest step of deMon2k (bohr and radians mixed, Euclidean norm of the active step)
  vector<double> x,xp,gs,gp,h,w,v,ds; vector<int> z;
  engine.Coordinates(x);
  for (int a=0;a<engine.Natom();a++) z.push_back(sys->mol->atom[a]->atomic_number);
  Internals ic(z,x);
  PrintPrimitives(ic,x);
  if (!ic.error.empty()) { printf("FAILURE %s\n",ic.error.c_str()); return 1; }
  const int nv=ic.Nvar();
  for (int cycle=1;cycle<=max_cycles;cycle++)
  {
    EnergyGradient r;
    if (!engine.Evaluate(x,true,r)) { printf("FAILURE %s\n",r.failure.c_str()); return 1; }
    double gmax=0.0,g2=0.0;
    for (double g:r.gradient) { gmax=max(gmax,fabs(g)); g2+=g*g; }
    const double grms=sqrt(g2/r.gradient.size());
    printf("CYCLE %d %.10f %.3e %.3e\n",cycle,r.energy,gmax,grms); fflush(stdout);
    if (gmax<4.5e-4 && grms<3.0e-4)   // the force thresholds of deMon2k, on the Cartesian gradient as OPT measures them
    {
      printf("CONVERGED %d\nENERGY %.10f\n",cycle,r.energy);
      PrintPrimitives(ic,x);
      for (size_t a=0;a<z.size();a++) printf("XYZ %d %.8f %.8f %.8f\n",z[a],BohrToAngstrom(x[3*a]),BohrToAngstrom(x[3*a+1]),BohrToAngstrom(x[3*a+2]));
      return 0;
    }
    if (!ic.Valid(x)) { printf("FAILURE primitives_invalid\n"); return 1; }   // rebuilding them belongs to the consumer (gate 5)
    ic.Gradient(x,r.gradient,gs);
    if (cycle==1) ModelHessian(model,ic,x,h);
    else
    {
      vector<double> delta,gamma(nv);
      ic.Difference(x,xp,delta);
      for (int i=0;i<nv;i++) gamma[i]=gs[i]-gp[i];
      if (!UpdateBFGS(h,delta,gamma)) printf("BFGS_SKIPPED %d\n",cycle);
    }
    Eigen(h,nv,w,v);
    ds.assign(nv,0.0); double norm=0.0;
    for (int m=0;m<nv;m++)
    {
      double p=0.0;
      for (int i=0;i<nv;i++) p+=v[i*nv+m]*gs[i];
      for (int i=0;i<nv;i++) ds[i]-=v[i*nv+m]*p/max(fabs(w[m]),1.0e-3);
    }
    for (double d:ds) norm+=d*d;
    norm=sqrt(norm);
    if (norm>radius) for (double& d:ds) d*=radius/norm;
    xp=x; gp=gs;
    double scale;
    if (!ic.Step(xp,ds,0.0,x,scale)) { printf("FAILURE back_transformation\n"); return 1; }
  }
  printf("FAILURE not_converged\n");
  return 1;
}

int main(int argc,char** argv)
{
  if (argc>=3 && !strcmp(argv[1],"atoms")) return Atoms(argc,argv);
  if (argc>=2 && !strcmp(argv[1],"bfgs")) return Quadratic();
  if (argc>=3 && !strcmp(argv[1],"opt")) return Optimise(argc,argv);
  return 2;
}
