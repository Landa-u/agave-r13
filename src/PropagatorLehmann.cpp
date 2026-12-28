/*
This file is part of Agave software.

    Agave is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, version 3 of the License.

    Agave is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Agave.  If not, see <http://www.gnu.org/licenses/>.

Cite as follows:

R. Flores-Moreno, Agave 2, Guadalajara Jal. (2026)
*/
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <lapacke.h>

#include <PropagatorLehmann.h>
#include <SpinCSF.h>
#include <Units.h>

using namespace std;

namespace {

const double KcalMolPerHartree=627.509474;
// Roots closer than this (Hartree) make the choice of the initial state arbitrary.
const double DegenerateGap=1.0e-8;

typedef pair<unsigned,unsigned> Key;

string Num(double v)
{
  ostringstream os; os << scientific << setprecision(3) << v; return os.str();
}

struct Sector
{
  vector<SpinDeterminant> dets;
  map<Key,size_t> index;
  vector<double> H, S2;
  vector<LehmannState> states;
  vector<vector<double> > ci;   // determinant coefficients of each state
  double h_asym=0.0, s2_asym=0.0;
  string error;                 // non-empty: sector could not be built
};

// Orthonormal model: m orbitals, h and g already in the phi basis.
struct Orthonormal
{
  int m=0;
  vector<double> h, g, X;       // X: n x m, row-major
  double core=0.0;
};

double Dot(const vector<double>& a,const vector<double>& b)
{
  double s=0.0;
  for (size_t i=0;i<a.size();i++) s+=a[i]*b[i];
  return s;
}

vector<double> MatVec(const vector<double>& a,const vector<double>& x)
{
  const size_t n=x.size();
  vector<double> y(n,0.0);
  for (size_t i=0;i<n;i++)
    for (size_t j=0;j<n;j++) y[i]+=a[i*n+j]*x[j];
  return y;
}

} // namespace

bool CanonicalOrthogonalization(const vector<double>& S,int n,const LehmannTolerances& tol,
                                vector<double>& X,int& m,vector<double>& w,string& error)
{
  if (n<1 || S.size()!=size_t(n)*n) { error="metric S has inconsistent dimensions"; return false; }
  if (SpinCSF::MaxAsymmetry(S,n)>tol.hermiticity)
  { error="metric S is not symmetric within tolerance"; return false; }
  vector<double> u=S;
  w.assign(n,0.0);
  if (LAPACKE_dsyev(LAPACK_ROW_MAJOR,'V','U',n,&u[0],n,&w[0])!=0)
  { error="LAPACKE_dsyev failed on the metric S"; return false; }
  if (w[0]<-tol.metric) { error="metric S is indefinite (eigenvalue "+Num(w[0])+")"; return false; }
  int first=0;
  while (first<n && w[first]<=tol.metric) first++;   // ascending: dropped ones come first
  m=n-first;
  if (m==0) { error="every metric eigenvalue is below the threshold"; return false; }
  X.assign(size_t(n)*m,0.0);
  for (int mu=0;mu<n;mu++)
    for (int k=0;k<m;k++) X[size_t(mu)*m+k]=u[size_t(mu)*n+first+k]/sqrt(w[first+k]);
  return true;
}

bool AOShellsCoverBasis(const vector<pair<int,int> >& shells,int n,string& error)
{
  vector<char> seen(n>0?n:0,0);
  for (size_t i=0;i<shells.size();i++)
  {
    if (shells[i].second<=0) { error="shell without AO functions"; return false; }
    for (int j=0;j<shells[i].second;j++)
    {
      const int k=shells[i].first+j;
      if (k<0 || k>=n || seen[k]++) { error="shells overlap or exceed the "+to_string(n)+" AO functions"; return false; }
    }
  }
  if (n<=0 || count(seen.begin(),seen.end(),0))
  { error="AO basis without shells or with uncovered functions"; return false; }
  return true;
}

LehmannModel ProjectModel(const LehmannModel& in,const vector<double>& X,int m)
{
  const size_t N=in.norb, M=m;
  LehmannModel o; o.norb=m; o.core_energy=in.core_energy;
  o.h.assign(M*M,0.0);
  vector<double> hx(N*M,0.0);
  for (size_t mu=0;mu<N;mu++) for (size_t nu=0;nu<N;nu++)
  {
    const double v=in.h[mu*N+nu]; if (v==0.0) continue;
    for (size_t l=0;l<M;l++) hx[mu*M+l]+=v*X[nu*M+l];
  }
  for (size_t k=0;k<M;k++) for (size_t l=0;l<M;l++)
    for (size_t mu=0;mu<N;mu++) o.h[k*M+l]+=X[mu*M+k]*hx[mu*M+l];
  if (!in.s.empty())
  {
    o.s.assign(M*M,0.0);
    for (size_t k=0;k<M;k++) for (size_t l=0;l<M;l++)
      for (size_t mu=0;mu<N;mu++) for (size_t nu=0;nu<N;nu++)
        o.s[k*M+l]+=X[mu*M+k]*in.s[mu*N+nu]*X[nu*M+l];
  }
  // Four quarter transformations of (pq|rs).
  vector<double> t1(M*N*N*N,0.0), t2(M*M*N*N,0.0), t3(M*M*M*N,0.0);
  o.g.assign(M*M*M*M,0.0);
  for (size_t k=0;k<M;k++) for (size_t p=0;p<N;p++)
  {
    const double x=X[p*M+k]; if (x==0.0) continue;
    for (size_t q=0;q<N*N*N;q++) t1[k*N*N*N+q]+=x*in.g[p*N*N*N+q];
  }
  for (size_t k=0;k<M;k++) for (size_t l=0;l<M;l++) for (size_t q=0;q<N;q++)
  {
    const double x=X[q*M+l]; if (x==0.0) continue;
    for (size_t rs=0;rs<N*N;rs++) t2[(k*M+l)*N*N+rs]+=x*t1[(k*N+q)*N*N+rs];
  }
  for (size_t kl=0;kl<M*M;kl++) for (size_t i=0;i<M;i++) for (size_t r=0;r<N;r++)
  {
    const double x=X[r*M+i]; if (x==0.0) continue;
    for (size_t q=0;q<N;q++) t3[(kl*M+i)*N+q]+=x*t2[(kl*N+r)*N+q];
  }
  for (size_t kli=0;kli<M*M*M;kli++) for (size_t j=0;j<M;j++) for (size_t q=0;q<N;q++)
    o.g[kli*M+j]+=X[q*M+j]*t3[kli*N+q];
  return o;
}

namespace {

bool Orthonormalize(const LehmannModel& in,const LehmannTolerances& tol,Orthonormal& o,
                    LehmannResult& r,string& error)
{
  const int n=in.norb;
  vector<double> w;
  if (in.s.empty())
  {
    o.X.assign(size_t(n)*n,0.0); w.assign(n,1.0);
    for (int i=0;i<n;i++) o.X[size_t(i)*n+i]=1.0;
    o.m=n;
  }
  else if (!CanonicalOrthogonalization(in.s,n,tol,o.X,o.m,w,error)) return false;
  r.min_metric_eigenvalue=w.front();
  r.dropped=n-o.m;
  const int m=o.m;
  r.metric_condition=w.back()/w[n-m];
  double big=0.0;
  for (size_t i=0;i<in.h.size();i++) big=max(big,fabs(in.h[i]));
  for (size_t i=0;i<in.g.size();i++) big=max(big,fabs(in.g[i]));
  r.precision_bound=numeric_limits<double>::epsilon()*r.metric_condition*r.metric_condition*max(1.0,big);
  const LehmannModel t=ProjectModel(in,o.X,m);
  // Input symmetry was verified; restore it exactly against cond(S) round-off.
  o.h=t.h; o.g=t.g;
  const size_t M=m;
  for (size_t k=0;k<M;k++) for (size_t l=0;l<k;l++)
    o.h[k*M+l]=o.h[l*M+k]=0.5*(t.h[k*M+l]+t.h[l*M+k]);
  for (size_t p=0;p<M;p++) for (size_t q=0;q<M;q++) for (size_t r2=0;r2<M;r2++) for (size_t u2=0;u2<M;u2++)
  {
    const size_t i[8]={((p*M+q)*M+r2)*M+u2,((q*M+p)*M+r2)*M+u2,((p*M+q)*M+u2)*M+r2,((q*M+p)*M+u2)*M+r2,
                       ((r2*M+u2)*M+p)*M+q,((u2*M+r2)*M+p)*M+q,((r2*M+u2)*M+q)*M+p,((u2*M+r2)*M+q)*M+p};
    double a=0.0; for (int k=0;k<8;k++) a+=t.g[i[k]];
    o.g[i[0]]=0.125*a;
  }
  o.core=in.core_energy;
  return true;
}

void BuildSector(const Orthonormal& o,int na,int nb,const LehmannTolerances& tol,Sector& sec)
{
  const int m=o.m;
  vector<SpinFunction> csfs;
  if (!SpinCSF::Build(m,na,nb,tol.spin,sec.dets,csfs,sec.error)) return;
  const size_t n=sec.dets.size();
  for (size_t i=0;i<n;i++) sec.index[Key(sec.dets[i].alpha,sec.dets[i].beta)]=i;
  vector<double>& H=sec.H;
  H.assign(n*n,0.0);
  for (size_t j=0;j<n;j++)
  {
    for (int sigma=0;sigma<2;sigma++)
      for (int q=0;q<m;q++)
      {
        SpinDeterminant d=sec.dets[j];
        const int sq=SpinCSF::Apply(false,q,sigma,d);
        if (!sq) continue;
        for (int p=0;p<m;p++)
        {
          SpinDeterminant e=d;
          const int sp=SpinCSF::Apply(true,p,sigma,e);
          if (sp) H[sec.index.at(Key(e.alpha,e.beta))*n+j]+=o.h[p*m+q]*sq*sp;
        }
        // 1/2 (pq|rs) a+_p,sigma a+_r,tau a_s,tau a_q,sigma
        for (int tau=0;tau<2;tau++)
          for (int s=0;s<m;s++)
          {
            SpinDeterminant d3=d;
            const int ss=SpinCSF::Apply(false,s,tau,d3);
            if (!ss) continue;
            for (int r=0;r<m;r++)
            {
              SpinDeterminant d4=d3;
              const int sr=SpinCSF::Apply(true,r,tau,d4);
              if (!sr) continue;
              for (int p=0;p<m;p++)
              {
                SpinDeterminant d5=d4;
                const int sp=SpinCSF::Apply(true,p,sigma,d5);
                if (!sp) continue;
                const double v=o.g[((size_t(p)*m+q)*m+r)*m+s];
                if (v!=0.0) H[sec.index.at(Key(d5.alpha,d5.beta))*n+j]+=0.5*v*sq*ss*sr*sp;
              }
            }
          }
      }
  }
  sec.S2=SpinCSF::S2Matrix(sec.dets,m);
  sec.h_asym=SpinCSF::MaxAsymmetry(H,n);
  sec.s2_asym=SpinCSF::MaxAsymmetry(sec.S2,n);

  // H commutes with S^2: diagonalize inside each S block of CSFs.
  set<int> spins;
  for (size_t k=0;k<csfs.size();k++) spins.insert(csfs[k].two_s);
  for (set<int>::const_iterator it=spins.begin();it!=spins.end();++it)
  {
    vector<vector<double> > C;   // CSFs of this S in the determinant basis
    for (size_t k=0;k<csfs.size();k++)
    {
      if (csfs[k].two_s!=*it) continue;
      vector<double> c(n,0.0);
      for (size_t i=0;i<csfs[k].det.size();i++) c[csfs[k].det[i]]=csfs[k].coef[i];
      C.push_back(c);
    }
    const int k=int(C.size());
    vector<double> hs(size_t(k)*k), w(k);
    for (int a=0;a<k;a++)
    {
      const vector<double> hc=MatVec(H,C[a]);
      for (int b=0;b<k;b++) hs[size_t(b)*k+a]=Dot(C[b],hc);
    }
    for (int a=0;a<k;a++) for (int b=0;b<a;b++)   // symmetrize the projection only
      hs[size_t(a)*k+b]=hs[size_t(b)*k+a]=0.5*(hs[size_t(a)*k+b]+hs[size_t(b)*k+a]);
    if (LAPACKE_dsyev(LAPACK_ROW_MAJOR,'V','U',k,&hs[0],k,&w[0])!=0)
    { sec.error="LAPACKE_dsyev failed on a CSF Hamiltonian block"; return; }
    for (int root=0;root<k;root++)
    {
      vector<double> c(n,0.0);
      for (int a=0;a<k;a++)
        for (size_t i=0;i<n;i++) c[i]+=hs[size_t(a)*k+root]*C[a][i];
      LehmannState s;
      s.nalpha=na; s.nbeta=nb; s.two_s=*it; s.root=root;
      s.eigenvalue=w[root]; s.energy=w[root]+o.core;
      s.sz=0.5*(na-nb);
      const vector<double> s2c=MatVec(sec.S2,c);
      s.s2=Dot(c,s2c);
      s.s2_variance=max(0.0,Dot(s2c,s2c)-s.s2*s.s2);
      vector<double> hc=MatVec(H,c);
      s.rayleigh=Dot(c,hc);
      for (size_t i=0;i<n;i++) hc[i]-=w[root]*c[i];
      s.residual=sqrt(Dot(hc,hc));
      sec.states.push_back(s);
      sec.ci.push_back(c);
    }
  }
}

// op|c> for op = a+_{q,sigma} (create) or a_{q,sigma}, expressed in sector "to".
vector<double> Act(bool create,int q,int sigma,const Sector& from,const vector<double>& c,
                   const Sector& to)
{
  vector<double> w(to.dets.size(),0.0);
  for (size_t j=0;j<from.dets.size();j++)
  {
    if (c[j]==0.0) continue;
    SpinDeterminant d=from.dets[j];
    const int sg=SpinCSF::Apply(create,q,sigma,d);
    if (sg) w[to.index.at(Key(d.alpha,d.beta))]+=sg*c[j];
  }
  return w;
}

double SpinError(const LehmannState& s)
{
  return fabs(s.s2-0.25*s.two_s*(s.two_s+2));
}

} // namespace

LehmannTolerances PropagatorTolerances(const PropagatorSettings& p)
{
  LehmannTolerances t;
  t.metric=p.Real("METRIC_THRESHOLD");
  t.hermiticity=p.Real("HERMITICITY_TOL");
  t.sum_abs=p.Real("SUM_RULE_ABS_TOL");
  t.sum_rel=p.Real("SUM_RULE_REL_TOL");
  t.pole=p.Real("POLE_TOL");
  t.spin=p.Real("SPIN_CONTAMINATION_MAX");
  return t;
}

double PoleShift(const LehmannResult& a,const LehmannResult& b,double cutoff,bool* partial)
{
  double shift=-1.0;
  if (partial) *partial=false;
  const auto strong=[&](const LehmannRoute& r){ vector<double> w;
    for (size_t k=0;k<r.poles.size();k++) if (r.poles[k].strength>=cutoff) w.push_back(HartreeToeV(r.poles[k].omega));
    return w; };
  const auto reach=[](const vector<double>& x,const vector<double>& y){ double m=0.0;
    for (size_t i=0;i<x.size();i++)
    { double d=numeric_limits<double>::infinity();
      for (size_t j=0;j<y.size();j++) d=min(d,fabs(x[i]-y[j]));
      m=max(m,d); }
    return m; };
  for (size_t i=0;i<a.routes.size();i++)
  {
    const LehmannRoute* other=0;
    for (size_t j=0;j<b.routes.size();j++) if (a.routes[i].route.id==b.routes[j].route.id) other=&b.routes[j];
    const vector<double> x=strong(a.routes[i]), y=other?strong(*other):vector<double>();
    if (x.empty() || y.empty()) { if (partial && x.empty()!=y.empty()) *partial=true; continue; }
    shift=max(shift,max(reach(x,y),reach(y,x)));
  }
  for (size_t j=0;partial && j<b.routes.size();j++)   // a route only b has: left out too, when it is strong
  {
    bool found=false;
    for (size_t i=0;i<a.routes.size();i++) found=found || a.routes[i].route.id==b.routes[j].route.id;
    if (!found && !strong(b.routes[j]).empty()) *partial=true;
  }
  return shift;
}

bool RunLehmann(const LehmannModel& model,const PropagatorPlan& plan,
                const LehmannTolerances& tol,LehmannResult& r,string& error,const PropagatorStage& stage,
                const PropagatorPartial& partial)
{
  r=LehmannResult();
  const size_t n=size_t(model.norb);
  if (model.norb<1 || model.h.size()!=n*n || model.g.size()!=n*n*n*n ||
      (!model.s.empty() && model.s.size()!=n*n))
  { error="Lehmann model has inconsistent dimensions"; return false; }
  if (model.norb!=plan.proton_orbitals)
  { error="Lehmann model has "+to_string(model.norb)+" basis functions, plan expects "+
          to_string(plan.proton_orbitals); return false; }
  if (SpinCSF::MaxAsymmetry(model.h,n)>tol.hermiticity)
  { error="one-body Hamiltonian h is not symmetric within tolerance"; return false; }
  // Real (pq|rs): (pq|rs) = (qp|rs) = (pq|sr) = (rs|pq).
  for (size_t p=0;p<n;p++) for (size_t q=0;q<n;q++) for (size_t a=0;a<n;a++) for (size_t b=0;b<n;b++)
  {
    const double v=model.g[((p*n+q)*n+a)*n+b];
    if (fabs(v-model.g[((q*n+p)*n+a)*n+b])>tol.hermiticity || fabs(v-model.g[((p*n+q)*n+b)*n+a])>tol.hermiticity ||
        fabs(v-model.g[((a*n+b)*n+p)*n+q])>tol.hermiticity)
    { error="two-body integrals (pq|rs) lack the real 8-fold symmetry"; return false; }
  }
  r.basis_functions=model.norb;
  Orthonormal o;
  if (!Orthonormalize(model,tol,o,r,error)) return false;
  r.orbitals=o.m;
  const int m=o.m;
  const bool ill=r.precision_bound>tol.pole;
  if (ill)
    r.notes.push_back("metric condition "+Num(r.metric_condition)+" limits integral precision to ~"+
                      Num(r.precision_bound)+" Ha (> pole tolerance)");
  if (r.dropped)
    r.notes.push_back(to_string(r.dropped)+" metric direction(s) below "+Num(tol.metric)+
                      " dropped (smallest eigenvalue "+Num(r.min_metric_eigenvalue)+")");

  map<Key,Sector> sectors;
  auto sector=[&](int na,int nb)->const Sector&
  {
    const Key k(na,nb);
    if (!sectors.count(k)) BuildSector(o,na,nb,tol,sectors[k]);
    return sectors[k];
  };
  map<string,const StateDefinition*> states;
  for (size_t i=0;i<plan.states.size();i++) states[plan.states[i].id]=&plan.states[i];

  // With a stage callback the FCI goes first, sector by sector, so progress and cancellation have a boundary
  // between sectors; the route loop below then finds every sector already built.
  if (stage)
  {
    for (size_t ir=0;ir<plan.routes.size();ir++)
    {
      const RouteDefinition& route=plan.routes[ir];
      if (route.status!="READY") continue;
      const StateDefinition& sd=*states.at(route.initial_state);
      const int sigma=(route.spin=="ALPHA")?0:1;
      // Announces and builds a sector not built yet; false when cancelled there.
      const auto build=[&](int na,int nb)->bool
      {
        if (sectors.count(Key(na,nb))) return true;
        if (!stage("FCI_SECTOR "+to_string(na)+"a"+to_string(nb)+"b")) return false;
        sector(na,nb); return true;
      };
      if (!build(sd.nalpha,sd.nbeta) || !build(route.final_nalpha,route.final_nbeta)) { error="CANCELLED"; return false; }
      // The N-1 sector only where the route loop asks for it: both sectors built and the initial root present.
      const Sector& is=sector(sd.nalpha,sd.nbeta);
      bool init=false;
      for (size_t k=0;k<is.states.size();k++) init=init || (is.states[k].two_s==sd.two_s && is.states[k].root==0);
      if (!is.error.empty() || !sector(route.final_nalpha,route.final_nbeta).error.empty() || !init ||
          (sigma?sd.nbeta:sd.nalpha)==0) continue;
      if (!build(sd.nalpha-(sigma?0:1),sd.nbeta-(sigma?1:0))) { error="CANCELLED"; return false; }
    }
    if (!stage("SUM_RULES")) { error="CANCELLED"; return false; }
  }

  for (size_t ir=0;ir<plan.routes.size();ir++)
  {
    const RouteDefinition& route=plan.routes[ir];
    if (route.status!="READY") continue;
    LehmannRoute lr;
    lr.route=route;
    const StateDefinition& sd=*states.at(route.initial_state);
    const bool add=(route.process=="ADDITION");
    const int sigma=(route.spin=="ALPHA")?0:1;
    const Sector& is=sector(sd.nalpha,sd.nbeta);
    const Sector& fs=sector(route.final_nalpha,route.final_nbeta);
    const string bad=!is.error.empty()?is.error:fs.error;
    if (!bad.empty())
    { lr.status="Failed"; lr.notes.push_back("sector unavailable: "+bad); r.routes.push_back(lr); continue; }

    int init=-1;
    for (size_t k=0;k<is.states.size();k++)
      if (is.states[k].two_s==sd.two_s && is.states[k].root==0) init=int(k);
    if (init<0)
    { lr.status="Failed"; lr.notes.push_back("no initial state of the requested multiplet");
      r.routes.push_back(lr); continue; }
    lr.initial=is.states[init];
    lr.initial_gap=1.0e300;
    for (size_t k=0;k<is.states.size();k++)
      if (is.states[k].two_s==sd.two_s && is.states[k].root==1)
        lr.initial_gap=is.states[k].energy-lr.initial.energy;
    const vector<double>& ci=is.ci[init];

    // gamma_pq = <i|a+_p a_q|i> = (a_p|i>).(a_q|i>), spin sigma.
    vector<double> gamma(size_t(m)*m,0.0);
    const int nsig=sigma?sd.nbeta:sd.nalpha;
    if (nsig>0)
    {
      const Sector& rs=sector(sd.nalpha-(sigma?0:1),sd.nbeta-(sigma?1:0));
      vector<vector<double> > u(m);
      for (int q=0;q<m;q++) u[q]=Act(false,q,sigma,is,ci,rs);
      for (int p=0;p<m;p++) for (int q=0;q<m;q++) gamma[p*m+q]=Dot(u[p],u[q]);
    }
    double trace=0.0;
    for (int q=0;q<m;q++) trace+=gamma[q*m+q];
    lr.number_error=fabs(trace-nsig);

    vector<vector<double> > w(m);
    for (int q=0;q<m;q++) w[q]=Act(add,q,sigma,is,ci,fs);
    lr.residue_sum.assign(size_t(m)*m,0.0);
    for (size_t f=0;f<fs.states.size();f++)
    {
      const LehmannState& st=fs.states[f];
      vector<double> x(m);
      for (int q=0;q<m;q++) x[q]=Dot(fs.ci[f],w[q]);
      const double z=Dot(x,x);
      for (int p=0;p<m;p++) for (int q=0;q<m;q++) lr.residue_sum[p*m+q]+=x[p]*x[q];
      if (abs(st.two_s-sd.two_s)!=1) lr.selection_rule_error+=z;
      if (find(route.final_two_s.begin(),route.final_two_s.end(),st.two_s)==route.final_two_s.end())
        continue;
      LehmannPole pole;
      pole.final_state=st;
      pole.omega=add?st.eigenvalue-lr.initial.eigenvalue:lr.initial.eigenvalue-st.eigenvalue;
      const double rq=add?st.rayleigh-lr.initial.rayleigh:lr.initial.rayleigh-st.rayleigh;
      lr.pole_error=max(lr.pole_error,fabs(pole.omega-rq));
      pole.strength=z;
      pole.amplitude=x;
      pole.contravariant.assign(n,0.0);
      for (size_t mu=0;mu<n;mu++)
        for (int k=0;k<m;k++) pole.contravariant[mu]+=o.X[mu*m+k]*x[k];
      pole.covariant=model.s.empty()?pole.contravariant:MatVec(model.s,pole.contravariant);
      lr.poles.push_back(pole);
    }
    sort(lr.poles.begin(),lr.poles.end(),
         [](const LehmannPole& a,const LehmannPole& b){ return a.omega<b.omega; });
    // Addition: delta_qp - gamma_pq ; removal: gamma_pq (orthonormal phi basis).
    for (int p=0;p<m;p++) for (int q=0;q<m;q++)
    {
      const double target=add?((p==q)?1.0:0.0)-gamma[q*m+p]:gamma[q*m+p];
      lr.sum_rule_error=max(lr.sum_rule_error,fabs(lr.residue_sum[p*m+q]-target));
      lr.sum_rule_scale=max(lr.sum_rule_scale,fabs(target));
    }
    lr.residue_asymmetry=SpinCSF::MaxAsymmetry(lr.residue_sum,m);

    // Certification of this route.
    double spin_err=SpinError(lr.initial), var=lr.initial.s2_variance, res=lr.initial.residual;
    for (size_t f=0;f<fs.states.size();f++)
    {
      spin_err=max(spin_err,SpinError(fs.states[f]));
      var=max(var,fs.states[f].s2_variance);
      res=max(res,fs.states[f].residual);
    }
    r.max_spin_error=max(r.max_spin_error,spin_err);
    r.max_s2_variance=max(r.max_s2_variance,var);
    r.max_residual=max(r.max_residual,res);
    r.max_pole_error=max(r.max_pole_error,lr.pole_error);
    r.hamiltonian_asymmetry=max(r.hamiltonian_asymmetry,max(is.h_asym,fs.h_asym));
    r.s2_asymmetry=max(r.s2_asymmetry,max(is.s2_asym,fs.s2_asym));
    vector<string> fails;
    if (max(is.h_asym,fs.h_asym)>tol.hermiticity) fails.push_back("H not Hermitian");
    if (max(is.s2_asym,fs.s2_asym)>tol.hermiticity) fails.push_back("S^2 not Hermitian");
    if (spin_err>tol.spin) fails.push_back("<S^2> != S(S+1)");
    if (var>tol.spin) fails.push_back("S^2 variance");
    if (res>tol.pole) fails.push_back("eigenpair residual");
    if (lr.pole_error>tol.pole) fails.push_back("pole != energy difference");
    if (lr.sum_rule_error>tol.sum_abs+tol.sum_rel*lr.sum_rule_scale) fails.push_back("sum rule");
    if (lr.selection_rule_error>tol.sum_abs) fails.push_back("spin selection rule");
    if (lr.residue_asymmetry>tol.hermiticity) fails.push_back("residue matrix not Hermitian");
    if (lr.number_error>tol.sum_abs) fails.push_back("particle number");
    for (size_t k=0;k<fails.size();k++) lr.notes.push_back("FAILED: "+fails[k]);
    if (lr.initial_gap<DegenerateGap)
      lr.notes.push_back("initial root degenerate within "+Num(DegenerateGap)+" Ha: state choice is arbitrary");
    lr.status=!fails.empty()?"Failed":
              ((r.dropped || lr.initial_gap<DegenerateGap)?"Warning":"Certified");
    r.routes.push_back(lr);
    if (partial) { ostringstream o; WriteLehmannPoles(o,r,plan.proton_orbitals); partial("poles",o.str()); }
  }

  // Anticommutator {a_q,a+_p} = delta (orthonormal) and = S_mu,nu (input basis):
  // needs ADDITION and REMOVAL of the same spin from the same initial state.
  // A partner blocked by occupation (N_sigma=0 or full active space) has a zero
  // residue; a partner excluded by input leaves the identity not evaluated.
  bool total_failed=false;
  const vector<double> zero(size_t(m)*m,0.0);
  for (size_t i=0;i<r.routes.size();i++)
  {
    const LehmannRoute& a=r.routes[i];
    if (a.residue_sum.empty()) continue;
    const string other=a.route.process=="ADDITION"?"REMOVAL":"ADDITION";
    const vector<double>* b=0;
    for (size_t j=0;j<r.routes.size();j++)
      if (r.routes[j].route.process==other && !r.routes[j].residue_sum.empty() &&
          r.routes[j].route.initial_state==a.route.initial_state && r.routes[j].route.spin==a.route.spin)
        b=&r.routes[j].residue_sum;
    if (b && a.route.process=="REMOVAL") continue;   // counted from the addition side
    if (!b)
      for (size_t j=0;j<plan.routes.size();j++)
      {
        const RouteDefinition& q=plan.routes[j];
        if (q.process==other && q.initial_state==a.route.initial_state && q.spin==a.route.spin &&
            q.status.compare(0,8,"BLOCKED_")==0 && q.status!="BLOCKED_BY_SELECTION") b=&zero;
      }
    if (!b) continue;
    r.total_pairs++;
    vector<double> t(size_t(m)*m);
    for (int p=0;p<m;p++) for (int q=0;q<m;q++)
    {
      t[p*m+q]=a.residue_sum[p*m+q]+(*b)[p*m+q];
      r.total_sum_rule_error=max(r.total_sum_rule_error,fabs(t[p*m+q]-(p==q?1.0:0.0)));
    }
    // Covariant: S X t X^T S, compared with S.
    vector<double> xt(n*m,0.0), c(n*n,0.0);
    for (size_t mu=0;mu<n;mu++) for (int q=0;q<m;q++)
      for (int k=0;k<m;k++) xt[mu*m+q]+=o.X[mu*m+k]*t[k*m+q];
    for (size_t mu=0;mu<n;mu++) for (size_t nu=0;nu<n;nu++)
      for (int q=0;q<m;q++) c[mu*n+nu]+=xt[mu*m+q]*o.X[nu*m+q];
    if (!model.s.empty()) { const vector<double> sc=c; c.assign(n*n,0.0);
      for (size_t mu=0;mu<n;mu++) for (size_t nu=0;nu<n;nu++)
        for (size_t a2=0;a2<n;a2++) for (size_t b2=0;b2<n;b2++)
          c[mu*n+nu]+=model.s[mu*n+a2]*sc[a2*n+b2]*model.s[b2*n+nu]; }
    for (size_t mu=0;mu<n;mu++) for (size_t nu=0;nu<n;nu++)
    {
      const double target=model.s.empty()?(mu==nu?1.0:0.0):model.s[mu*n+nu];
      r.covariant_sum_rule_error=max(r.covariant_sum_rule_error,fabs(c[mu*n+nu]-target));
    }
  }
  if (r.total_sum_rule_error>tol.sum_abs+tol.sum_rel)
  { total_failed=true; r.notes.push_back("FAILED: total sum rule add+remove != I"); }
  if (r.covariant_sum_rule_error>tol.sum_abs+tol.sum_rel)
  {
    if (r.dropped) r.notes.push_back("covariant sum rule != S because metric directions were dropped");
    else { total_failed=true; r.notes.push_back("FAILED: covariant sum rule add+remove != S"); }
  }
  if (!r.total_pairs)
    r.notes.push_back("total sum rule add+remove = I not evaluated (no ADDITION/REMOVAL pair)");
  bool failed=total_failed, warn=r.dropped>0 || !r.total_pairs || ill;
  for (size_t i=0;i<r.routes.size();i++)
  {
    failed=failed || r.routes[i].status=="Failed";
    warn=warn || r.routes[i].status=="Warning";
  }
  r.status=failed?"Failed":(warn?"Warning":"Certified");
  return true;
}

void WriteLehmannSummary(ostream& out,const PropagatorSettings& p,const LehmannResult& r)
{
  const vector<string> units=p.List("OUTPUT_UNITS");
  const double cutoff=p.Real("RESIDUE_CUTOFF");
  auto unit_value=[](const string& u,double ha)
  { return u=="EV"?HartreeToeV(ha):(u=="KCAL_MOL"?ha*KcalMolPerHartree:ha); };
  out << "AGAVE PROPAGATOR SUMMARY\n"
      << "phase: C (exact Lehmann, active space full CI over spin-pure CSF blocks)\n"
      << "species: " << p.Text("SPECIES") << "  method: " << p.Text("METHOD")
      << "  ci_level: " << p.Text("CI_LEVEL") << "\n"
      << "eigensolver: dense LAPACK dsyev per S block (requested " << p.Text("EIGENSOLVER") << ")\n"
      << "basis functions: " << r.basis_functions << "  orthonormal orbitals: " << r.orbitals
      << "  dropped: " << r.dropped << "  min metric eigenvalue: " << Num(r.min_metric_eigenvalue)
      << "  condition: " << Num(r.metric_condition) << "  precision bound: " << Num(r.precision_bound) << " Ha\n"
      << "orbital convention: Dyson c contravariant (psi = sum c_mu chi_mu); covariant = S c; Z = c^T S c\n"
      << "pole convention: addition Omega = E(N+1)-E(N); removal Omega = E(N)-E(N-1); "
         "PA_PER_POLE = -Omega (addition only)\n\n"
      << "CERTIFICATION: " << r.status << "\n"
      << "  max |H - H^T|              " << Num(r.hamiltonian_asymmetry) << "\n"
      << "  max |S2 - S2^T|            " << Num(r.s2_asymmetry) << "\n"
      << "  max |<S^2> - S(S+1)|       " << Num(r.max_spin_error) << "\n"
      << "  max S^2 variance           " << Num(r.max_s2_variance) << "\n"
      << "  max ||Hc - Ec||            " << Num(r.max_residual) << "\n"
      << "  max |Omega - drho|         " << Num(r.max_pole_error) << "\n";
  if (r.total_pairs)
    out << "  add+remove = I  (pairs " << r.total_pairs << ")  " << Num(r.total_sum_rule_error) << "\n"
        << "  add+remove = S  (input basis) " << Num(r.covariant_sum_rule_error) << "\n";
  else out << "  add+remove = I  NOT EVALUATED\n";
  for (size_t i=0;i<r.notes.size();i++) out << "  note: " << r.notes[i] << "\n";
  for (size_t i=0;i<r.routes.size();i++)
  {
    const LehmannRoute& lr=r.routes[i];
    const bool add=lr.route.process=="ADDITION";
    out << "\nROUTE " << lr.route.id << "  " << lr.route.initial_state << "  " << lr.route.process
        << " " << lr.route.spin << "  status " << lr.status << "\n"
        << "  initial: E = " << fixed << setprecision(10) << lr.initial.energy << " Ha  2S = "
        << lr.initial.two_s << "  2Ms = " << int(lround(2*lr.initial.sz))
        << "  <S^2> = " << setprecision(8) << lr.initial.s2 << defaultfloat << "\n"
        << "  sum rule error " << Num(lr.sum_rule_error) << "  selection " << Num(lr.selection_rule_error)
        << "  number " << Num(lr.number_error) << "\n";
    for (size_t k=0;k<lr.notes.size();k++) out << "  note: " << lr.notes[k] << "\n";
    out << "  " << left << setw(6) << "pole" << setw(6) << "2S_f" << setw(6) << "root";
    for (size_t u=0;u<units.size();u++) out << setw(18) << ("Omega_"+units[u]);
    out << setw(14) << "Z";
    if (add) for (size_t u=0;u<units.size();u++) out << setw(23) << ("PA_PER_POLE_"+units[u]);
    out << "\n" << right;
    int shown=0;
    for (size_t k=0;k<lr.poles.size();k++)
    {
      const LehmannPole& pl=lr.poles[k];
      if (pl.strength<cutoff) continue;
      out << "  " << left << setw(6) << ++shown << setw(6) << pl.final_state.two_s
          << setw(6) << pl.final_state.root << fixed << setprecision(8);
      for (size_t u=0;u<units.size();u++) out << setw(18) << unit_value(units[u],pl.omega);
      out << setw(14) << setprecision(10) << pl.strength << setprecision(8);
      if (add) for (size_t u=0;u<units.size();u++) out << setw(23) << unit_value(units[u],-pl.omega);
      out << defaultfloat << right << "\n";
    }
    out << "  poles with Z >= " << cutoff << ": " << shown << " of " << lr.poles.size() << "\n";
  }
}

void WriteLehmannSpectrum(ostream& out,const PropagatorSettings& p,const LehmannResult& r)
{
  const double lo=p.Real("OMEGA_MIN"), hi=p.Real("OMEGA_MAX"), eta=p.Real("ETA");
  const int np=p.Int("OMEGA_POINTS");
  const double pi=acos(-1.0);
  out << "# Lorentzian broadening eta=" << eta << " eV only; poles are exact. A in 1/eV.\n"
      << "omega_eV";
  for (size_t i=0;i<r.routes.size();i++) out << "," << r.routes[i].route.id;
  out << "\n" << setprecision(10);
  for (int k=0;k<np;k++)
  {
    const double w=lo+(hi-lo)*k/(np-1);
    out << w;
    for (size_t i=0;i<r.routes.size();i++)
    {
      double a=0.0;
      for (size_t j=0;j<r.routes[i].poles.size();j++)
      {
        const double d=w-HartreeToeV(r.routes[i].poles[j].omega);
        a+=r.routes[i].poles[j].strength*eta/(pi*(d*d+eta*eta));
      }
      out << "," << a;
    }
    out << "\n";
  }
}

void WriteLehmannCertification(ostream& out,const LehmannResult& r,const LehmannTolerances& tol,double capture)
{
  out << "route,status,metric_dropped,hermiticity_error,pole_residual_max,pole_vs_gap_error,s2_error,s2_variance,"
         "spin_selection_error,sum_rule_error,sum_rule_tol,particle_number_error,capture_error,initial_gap,"
         "degenerate_gap,min_residue,residue_positive,metric_condition,precision_bound,metric_ok\n" << setprecision(10);
  for (size_t i=0;i<r.routes.size();i++)
  {
    const LehmannRoute& lr=r.routes[i];
    double residual=lr.initial.residual, s2e=0.0, var=lr.initial.s2_variance, zmin=1.0e300;
    for (size_t j=0;j<lr.poles.size();j++)
    {
      const LehmannState& f=lr.poles[j].final_state;
      residual=max(residual,f.residual); var=max(var,f.s2_variance);
      s2e=max(s2e,fabs(f.s2-0.25*f.two_s*(f.two_s+2)));
      zmin=min(zmin,lr.poles[j].strength);
    }
    s2e=max(s2e,fabs(lr.initial.s2-0.25*lr.initial.two_s*(lr.initial.two_s+2)));
    const bool no_poles=lr.poles.empty();
    out << lr.route.id << "," << lr.status << "," << r.dropped << "," << r.hamiltonian_asymmetry << ","
        << residual << "," << lr.pole_error << "," << s2e << "," << var << "," << lr.selection_rule_error << ","
        << lr.sum_rule_error << "," << tol.sum_abs+tol.sum_rel*lr.sum_rule_scale << "," << lr.number_error << ","
        << capture << "," << lr.initial_gap << "," << (lr.initial_gap<DegenerateGap?1:0) << ","
        << (no_poles?string():to_string(zmin)) << "," << (no_poles?string():string(zmin>=-tol.sum_abs?"1":"0")) << "," << r.metric_condition << "," << r.precision_bound << ","
        << (r.precision_bound<=tol.pole?1:0) << "\n";
  }
}

void WriteLehmannPoles(ostream& out,const LehmannResult& r,int active)
{
  out << "route,pole,energy_hartree,residue,character,active_space\n" << setprecision(12);
  for (size_t i=0;i<r.routes.size();i++)
    for (size_t j=0;j<r.routes[i].poles.size();j++)
    {
      const LehmannPole& p=r.routes[i].poles[j];
      out << r.routes[i].route.id << "," << j+1 << "," << p.omega << "," << p.strength << ","
          << SpinCSF::MultipletName(p.final_state.two_s) << ":root" << p.final_state.root << "," << active << "\n";
    }
}
