// Gate C: exact Lehmann propagator.  Analytic models, fermionic signs,
// spin purity, sum rules, non-orthogonal and near-singular metrics.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <string>
#include <vector>

#include <Propagator.h>
#include <PropagatorLehmann.h>
#include <SpinCSF.h>

using namespace std;

static int failures=0;
#define CHECK(c) do { if (!(c)) { printf("FAIL %s:%d: %s\n",__FILE__,__LINE__,#c); failures++; } } while (0)
static bool Near(double a,double b,double tol) { return fabs(a-b)<=tol; }

static PropagatorPlan Plan(int norb,int np,const string& mults,const string& process="BOTH")
{
  ostringstream in;
  in << "PROPAGATOR {\n ENABLE YES\n INITIAL_PARTICLES " << np << "\n INITIAL_MULTIPLETS " << mults
     << "\n ACTIVE_PROTON_ORBITALS " << norb << "\n PROCESS " << process << "\n}\n";
  istringstream is(in.str());
  PropagatorSettings s; PropagatorPlan p; string e;
  if (!ParsePropagatorInput(is,s,e) || !BuildPropagatorPlan(s,p,e)) { printf("plan: %s\n",e.c_str()); exit(1); }
  return p;
}

static LehmannResult Run(const LehmannModel& m,const PropagatorPlan& p)
{
  LehmannResult r; string e;
  if (!RunLehmann(m,p,LehmannTolerances(),r,e)) { printf("run: %s\n",e.c_str()); exit(1); }
  return r;
}

static const LehmannRoute* Route(const LehmannResult& r,const string& state,const string& process,
                                 const string& spin)
{
  for (size_t i=0;i<r.routes.size();i++)
    if (r.routes[i].route.initial_state==state && r.routes[i].route.process==process &&
        r.routes[i].route.spin==spin) return &r.routes[i];
  return 0;
}

static LehmannModel Model(int n)
{
  LehmannModel m; m.norb=n;
  m.h.assign(n*n,0.0); m.g.assign(n*n*n*n,0.0);
  return m;
}

// Random real model with the full 8-fold (pq|rs) symmetry.
static LehmannModel RandomModel(int n,unsigned seed)
{
  srand(seed);
  LehmannModel m=Model(n);
  auto rnd=[](){ return double(rand())/RAND_MAX-0.5; };
  for (int p=0;p<n;p++) for (int q=0;q<=p;q++) m.h[p*n+q]=m.h[q*n+p]=rnd()+(p==q?p:0.0);
  // Positive semidefinite (pq|rs) = sum_K L_pq^K L_rs^K, symmetric in pq and rs.
  for (int K=0;K<3;K++)
  {
    vector<double> L(n*n);
    for (int p=0;p<n;p++) for (int q=0;q<=p;q++) L[p*n+q]=L[q*n+p]=0.4*rnd();
    for (int pq=0;pq<n*n;pq++) for (int rs=0;rs<n*n;rs++) m.g[pq*n*n+rs]+=L[pq]*L[rs];
  }
  return m;
}

// chi_mu = sum_k phi_k A_k,mu: S = A^T A, h' = A^T h A, g' likewise.
static LehmannModel Transform(const LehmannModel& o,const vector<double>& A,int nb)
{
  const int n=o.norb;
  LehmannModel t=Model(nb); t.s.assign(nb*nb,0.0);
  for (int a=0;a<nb;a++) for (int b=0;b<nb;b++)
    for (int k=0;k<n;k++)
    {
      t.s[a*nb+b]+=A[k*nb+a]*A[k*nb+b];
      for (int l=0;l<n;l++) t.h[a*nb+b]+=A[k*nb+a]*o.h[k*n+l]*A[l*nb+b];
    }
  for (int a=0;a<nb;a++) for (int b=0;b<nb;b++) for (int c=0;c<nb;c++) for (int d=0;d<nb;d++)
  {
    double v=0.0;
    for (int p=0;p<n;p++) for (int q=0;q<n;q++) for (int r=0;r<n;r++) for (int s=0;s<n;s++)
      v+=A[p*nb+a]*A[q*nb+b]*A[r*nb+c]*A[s*nb+d]*o.g[((p*n+q)*n+r)*n+s];
    t.g[((a*nb+b)*nb+c)*nb+d]=v;
  }
  return t;
}

static void SamePoles(const LehmannResult& a,const LehmannResult& b,double tol)
{
  CHECK(a.routes.size()==b.routes.size());
  for (size_t i=0;i<a.routes.size() && i<b.routes.size();i++)
  {
    CHECK(a.routes[i].poles.size()==b.routes[i].poles.size());
    for (size_t k=0;k<a.routes[i].poles.size() && k<b.routes[i].poles.size();k++)
    {
      CHECK(Near(a.routes[i].poles[k].omega,b.routes[i].poles[k].omega,tol));
      CHECK(Near(a.routes[i].poles[k].strength,b.routes[i].poles[k].strength,tol));
    }
  }
}

int main()
{
  // 1. Fermionic sign (-1)^{N_<q} and anticommutators on explicit bitstrings.
  {
    const int n=3;
    for (int na=0;na<=n;na++) for (int nb=0;nb<=n;nb++)
    {
      const vector<SpinDeterminant> dets=SpinCSF::Determinants(n,na,nb);
      for (size_t i=0;i<dets.size();i++)
        for (int P=0;P<2*n;P++)
        {
          const int p=P%n, sp=P/n;
          SpinDeterminant d=dets[i];
          const unsigned occ=dets[i].alpha|(dets[i].beta<<n);   // spin-orbital bitstring
          int before=0; for (int k=0;k<P;k++) before+=(occ>>k)&1;
          const int s=SpinCSF::Apply(true,p,sp,d);
          CHECK(s==(((occ>>P)&1)?0:((before%2)?-1:1)));
          for (int Q=0;Q<2*n;Q++)
          {
            const int q=Q%n, sq=Q/n;
            // {a_Q, a+_P}|D> = delta_PQ |D> ; {a+_Q, a+_P}|D> = 0
            double anti=0.0, cc=0.0;
            SpinDeterminant x=dets[i]; int s1=SpinCSF::Apply(true,p,sp,x); if (s1) s1*=SpinCSF::Apply(false,q,sq,x);
            SpinDeterminant y=dets[i]; int s2=SpinCSF::Apply(false,q,sq,y); if (s2) s2*=SpinCSF::Apply(true,p,sp,y);
            if (s1 && s2) CHECK(x.alpha==y.alpha && x.beta==y.beta);
            if (s1 && x.alpha==dets[i].alpha && x.beta==dets[i].beta) anti+=s1;
            if (s2 && y.alpha==dets[i].alpha && y.beta==dets[i].beta) anti+=s2;
            if (s1 && !(x.alpha==dets[i].alpha && x.beta==dets[i].beta)) CHECK(s2==-s1);
            CHECK(anti==(P==Q?1.0:0.0));
            SpinDeterminant u=dets[i]; int t1=SpinCSF::Apply(true,p,sp,u); if (t1) t1*=SpinCSF::Apply(true,q,sq,u);
            SpinDeterminant v=dets[i]; int t2=SpinCSF::Apply(true,q,sq,v); if (t2) t2*=SpinCSF::Apply(true,p,sp,v);
            cc=t1+t2; CHECK(cc==0.0);
          }
        }
    }
  }

  // 2. Vacuum: one orbital, N=0.  Only addition, Omega = eps, Z = 1 (= 1 - n).
  {
    LehmannModel m=Model(1); m.h[0]=-0.7; m.g[0]=0.9;
    const LehmannResult r=Run(m,Plan(1,0,"SINGLET"));
    const LehmannRoute* a=Route(r,"MOL_S0_M0","ADDITION","ALPHA");
    CHECK(a && a->poles.size()==1 && Near(a->poles[0].omega,-0.7,1e-13) && Near(a->poles[0].strength,1.0,1e-13));
    CHECK(!Route(r,"MOL_S0_M0","REMOVAL","ALPHA"));   // blocked: N_alpha=0
    CHECK(r.status=="Certified" && r.total_pairs>0 && r.total_sum_rule_error<1e-13);
  }

  // 3. One occupied spin-orbital: removal Omega = eps (Z = n = 1); addition of the
  //    other spin Omega = eps + U (singlet only: a doublet cannot become a triplet in one orbital).
  {
    LehmannModel m=Model(1); m.h[0]=-0.7; m.g[0]=0.9;
    const LehmannResult r=Run(m,Plan(1,1,"DOUBLET"));
    const LehmannRoute* rem=Route(r,"MOL_D0_M1/2","REMOVAL","ALPHA");
    const LehmannRoute* add=Route(r,"MOL_D0_M1/2","ADDITION","BETA");
    CHECK(rem && rem->poles.size()==1 && Near(rem->poles[0].omega,-0.7,1e-13) && Near(rem->poles[0].strength,1.0,1e-13));
    CHECK(add && add->poles.size()==1 && Near(add->poles[0].omega,0.2,1e-13) && add->poles[0].final_state.two_s==0);
    CHECK(r.status=="Certified" && r.total_pairs>0 && r.total_sum_rule_error<1e-13);
  }

  // 4. Hubbard dimer, N=2: E0 = (U - sqrt(U^2+16t^2))/2, N=1: -+t, N=3: U -+ t.
  {
    const double t=0.4, U=1.3;
    LehmannModel m=Model(2);
    m.h[1]=m.h[2]=-t;
    m.g[0]=U; m.g[15]=U;   // (00|00), (11|11)
    const LehmannResult r=Run(m,Plan(2,2,"SINGLET TRIPLET"));
    const double E0=0.5*(U-sqrt(U*U+16*t*t));
    const LehmannRoute* rem=Route(r,"MOL_S0_M0","REMOVAL","ALPHA");
    const LehmannRoute* add=Route(r,"MOL_S0_M0","ADDITION","BETA");
    CHECK(rem && add && Near(rem->initial.energy,E0,1e-12));
    CHECK(rem && rem->poles.size()==2 && Near(rem->poles[0].omega,E0-t,1e-12) && Near(rem->poles[1].omega,E0+t,1e-12));
    CHECK(add && add->poles.size()==2 && Near(add->poles[0].omega,U-t-E0,1e-12) && Near(add->poles[1].omega,U+t-E0,1e-12));
    // Removal strength sums to n_q,sigma = 1/2 per orbital -> 1 in total; addition likewise.
    double zr=0, za=0;
    for (size_t k=0;rem && k<rem->poles.size();k++) zr+=rem->poles[k].strength;
    for (size_t k=0;add && k<add->poles.size();k++) za+=add->poles[k].strength;
    CHECK(Near(zr,1.0,1e-12) && Near(za,1.0,1e-12));
    // Triplet -> N=3 in two orbitals: only doublets exist, no quartet is invented.
    const LehmannRoute* ta=Route(r,"MOL_T1_M0","ADDITION","ALPHA");
    CHECK(ta && !ta->poles.empty());
    for (size_t k=0;ta && k<ta->poles.size();k++) CHECK(ta->poles[k].final_state.two_s==1);
    CHECK(r.status=="Certified" && r.total_pairs>0 && r.total_sum_rule_error<1e-12);
  }

  // 5. Random 3-orbital model: certification, pure spin, quartet only from the triplet.
  const LehmannModel ref=RandomModel(3,7);
  const PropagatorPlan plan=Plan(3,2,"SINGLET TRIPLET");
  const LehmannResult r0=Run(ref,plan);
  {
    CHECK(r0.status=="Certified");
    CHECK(r0.max_spin_error<1e-10 && r0.max_s2_variance<1e-10 && r0.hamiltonian_asymmetry<1e-12);
    CHECK(r0.total_pairs>=4 && r0.total_sum_rule_error<1e-10);
    bool quartet=false;
    for (size_t i=0;i<r0.routes.size();i++)
    {
      const LehmannRoute& lr=r0.routes[i];
      CHECK(lr.status=="Certified" && lr.sum_rule_error<1e-10 && lr.selection_rule_error<1e-12);
      CHECK(lr.pole_error<1e-12);   // Omega vs independent Rayleigh quotients
      CHECK(Near(lr.initial.s2,0.25*lr.initial.two_s*(lr.initial.two_s+2),1e-10));
      CHECK(Near(2*lr.initial.sz,lr.initial.nalpha-lr.initial.nbeta,0.0));
      for (size_t k=0;k<lr.poles.size();k++)
      {
        const int tf=lr.poles[k].final_state.two_s;
        CHECK(abs(tf-lr.initial.two_s)==1);
        if (tf==3) { quartet=true; CHECK(lr.initial.two_s==2 && lr.route.process=="ADDITION"); }
      }
    }
    CHECK(quartet);
    // Spin inversion partners R1/R2, R3/R8, R4/R7, R5/R6 share their pole spectra.
    for (size_t i=0;i<r0.routes.size();i++)
      for (size_t j=0;j<r0.routes.size();j++)
        if (r0.routes[i].route.equivalent_route==r0.routes[j].route.id)
        {
          CHECK(r0.routes[i].poles.size()==r0.routes[j].poles.size());
          for (size_t k=0;k<r0.routes[i].poles.size() && k<r0.routes[j].poles.size();k++)
            CHECK(Near(r0.routes[i].poles[k].omega,r0.routes[j].poles[k].omega,1e-10) &&
                  Near(r0.routes[i].poles[k].strength,r0.routes[j].poles[k].strength,1e-10));
        }
  }

  // 6. Well-conditioned non-orthogonal basis: same poles and strengths; add+remove = S.
  {
    vector<double> A={1.0,0.3,-0.2, 0.1,0.9,0.25, -0.15,0.2,1.1};
    const LehmannModel nm=Transform(ref,A,3);
    const LehmannResult r=Run(nm,plan);
    CHECK(r.dropped==0 && r.status=="Certified");
    CHECK(r.covariant_sum_rule_error<1e-10);
    SamePoles(r0,r,1e-9);
    // Z = c^T S c with c contravariant.
    for (size_t i=0;i<r.routes.size();i++)
      for (size_t k=0;k<r.routes[i].poles.size();k++)
      {
        const LehmannPole& p=r.routes[i].poles[k];
        double z=0; for (int mu=0;mu<3;mu++) z+=p.contravariant[mu]*p.covariant[mu];
        CHECK(Near(z,p.strength,1e-10));
      }
  }

  // 7. Singular metric: a 4th function inside the span of the first 3 is dropped
  //    explicitly (Warning) and the poles of the 3-orbital space are kept.
  {
    vector<double> A={1.0,0.0,0.0,0.7, 0.0,1.0,0.0,0.7, 0.0,0.0,1.0,1e-9};
    const LehmannModel nm=Transform(ref,A,4);
    const LehmannResult r=Run(nm,Plan(4,2,"SINGLET TRIPLET"));
    CHECK(r.dropped==1 && r.status=="Warning" && r.orbitals==3);
    CHECK(r.min_metric_eigenvalue<1e-8);
    // Routes that also exist in the 3-orbital plan keep their poles.
    for (size_t i=0;i<r0.routes.size();i++)
    {
      const LehmannRoute& a=r0.routes[i];
      const LehmannRoute* b=Route(r,a.route.initial_state,a.route.process,a.route.spin);
      CHECK(b && b->poles.size()==a.poles.size());
      for (size_t k=0;b && k<a.poles.size() && k<b->poles.size();k++)
        CHECK(Near(a.poles[k].omega,b->poles[k].omega,1e-8) && Near(a.poles[k].strength,b->poles[k].strength,1e-8));
    }
    // Every direction dropped is rejected, never silently regularized away.
    LehmannTolerances tol; tol.metric=1e3; LehmannResult rr; string e;
    CHECK(!RunLehmann(nm,Plan(4,2,"SINGLET TRIPLET"),tol,rr,e) && !e.empty());
  }

  // 8. Full occupation (N=2 in one orbital): additions blocked, removal alone = I.
  {
    LehmannModel m=Model(1); m.h[0]=-0.7; m.g[0]=0.9;
    const LehmannResult r=Run(m,Plan(1,2,"SINGLET"));
    const LehmannRoute* rem=Route(r,"MOL_S0_M0","REMOVAL","ALPHA");
    CHECK(rem && rem->poles.size()==1 && Near(rem->poles[0].omega,0.2,1e-13) && Near(rem->poles[0].strength,1.0,1e-13));
    CHECK(r.status=="Certified" && r.total_pairs==2 && r.total_sum_rule_error<1e-13);
  }

  // 9. ADDITION only: the total identity is not evaluated and never certified.
  {
    const LehmannResult r=Run(ref,Plan(3,2,"SINGLET TRIPLET","ADDITION"));
    CHECK(r.total_pairs==0 && r.status=="Warning");
    PropagatorSettings s; ostringstream sum; WriteLehmannSummary(sum,s,r);
    CHECK(sum.str().find("add+remove = I  NOT EVALUATED")!=string::npos);
  }

  // 10. Indefinite metric is rejected; a round-off negative eigenvalue is dropped.
  {
    LehmannModel m=Model(2); m.h[0]=-1; m.h[3]=0.5;
    m.s={1.0,0.0,0.0,-0.5};
    LehmannResult r; string e;
    CHECK(!RunLehmann(m,Plan(2,1,"DOUBLET"),LehmannTolerances(),r,e) && e.find("indefinite")!=string::npos);
    m.s={1.0,0.0,0.0,-1e-14};
    CHECK(RunLehmann(m,Plan(2,0,"SINGLET"),LehmannTolerances(),r,e) && r.dropped==1 && r.status=="Warning");
    // The shared routine used by the batch driver rejects the same metrics.
    vector<double> X,w; int mm=0;
    CHECK(!CanonicalOrthogonalization({1.0,0.0,0.0,-0.5},2,LehmannTolerances(),X,mm,w,e));
    CHECK(!CanonicalOrthogonalization({1.0,0.1,0.0,1.0},2,LehmannTolerances(),X,mm,w,e));   // not symmetric
    CHECK(!CanonicalOrthogonalization({1e-12,0.0,0.0,1e-12},2,LehmannTolerances(),X,mm,w,e)); // rank 0
    CHECK(CanonicalOrthogonalization({2.0,0.0,0.0,1e-14},2,LehmannTolerances(),X,mm,w,e) && mm==1 &&
          Near(X[0]*X[0]*2.0+X[1]*X[1]*1e-14,1.0,1e-15));
    // A non-symmetric (pq|rs) is rejected before any projection.
    LehmannModel bad=RandomModel(2,3); bad.g[1]+=1e-6;
    CHECK(!RunLehmann(bad,Plan(2,1,"DOUBLET"),LehmannTolerances(),r,e) && e.find("8-fold")!=string::npos);
  }

  // 11. A constant core energy changes no pole, residue or certification.
  {
    LehmannModel shifted=ref; shifted.core_energy=1.0e6;
    const LehmannResult r=Run(shifted,plan);
    CHECK(r.status==r0.status && Near(r.routes[0].initial.energy-1.0e6,r0.routes[0].initial.energy,1e-9));
    SamePoles(r0,r,0.0);
  }

  // 12. Full-rank metrics.  Moderate condition: Certified and invariant.  Nearly singular
  //     (lambda_min ~ 1e-6 > threshold): kept, poles invariant to the declared precision
  //     bound eps*cond^2, and Warning because that bound exceeds the pole tolerance.
  {
    const vector<double> B={1.0,0.3,-0.2, 0.1,0.9,0.25, -0.15,0.2,1.1};
    const double scale[2]={0.3,1.0e-3};
    for (int c=0;c<2;c++)
    {
      vector<double> A(9);
      const double d[3]={1.0,1.0,scale[c]};
      for (int k=0;k<3;k++) for (int mu=0;mu<3;mu++) A[k*3+mu]=d[k]*B[k*3+mu];
      const LehmannModel nm=Transform(ref,A,3);
      const LehmannResult r=Run(nm,plan);
      CHECK(r.dropped==0 && r.min_metric_eigenvalue>1e-8 && r.covariant_sum_rule_error<1e-8);
      if (c==0) { CHECK(r.status=="Certified" && r.precision_bound<1e-12); SamePoles(r0,r,1e-11); }
      else
      {
        CHECK(r.min_metric_eigenvalue<1e-5 && r.status=="Warning" && r.precision_bound>1e-12);
        SamePoles(r0,r,r.precision_bound);
      }
    }
  }

  // 13. Exactly degenerate initial root inside one S block: Warning, explicit note.
  {
    LehmannModel m=Model(3); m.h[0]=0.0; m.h[4]=0.0; m.h[8]=1.0;
    const LehmannResult r=Run(m,Plan(3,1,"DOUBLET"));
    const LehmannRoute* a=Route(r,"MOL_D0_M1/2","ADDITION","BETA");
    CHECK(a && a->status=="Warning" && a->initial_gap<1e-12 && !a->notes.empty());
    CHECK(r.status=="Warning");
  }

  // 14. AO shell tiling used by the proton ERI builder.
  {
    string e;
    CHECK(AOShellsCoverBasis({{0,1},{1,3},{4,1}},5,e));
    CHECK(!AOShellsCoverBasis({{0,3},{1,2}},5,e));      // sizes sum to n, but overlap + gap
    CHECK(!AOShellsCoverBasis({},0,e) && !AOShellsCoverBasis({{0,0},{0,2}},2,e) && !AOShellsCoverBasis({{0,2}},3,e));
  }

  // 15. Writers produce the documented sections.
  {
    PropagatorSettings s; ostringstream sum, spec;
    WriteLehmannSummary(sum,s,r0); WriteLehmannSpectrum(spec,s,r0);
    CHECK(sum.str().find("CERTIFICATION: Certified")!=string::npos);
    CHECK(sum.str().find("PA_PER_POLE_EV")!=string::npos);
    CHECK(spec.str().find("omega_eV,R1")!=string::npos);
  }

  // 16. Gate U3b-3d-1: the stage callback names every sector once and then the sum rules, changes no result,
  //     and cancels at the stage that returns false.
  {
    LehmannModel m=Model(1); m.h[0]=-0.7; m.g[0]=0.9;
    const PropagatorPlan p=Plan(1,1,"DOUBLET");
    vector<string> seen; LehmannResult r, rc; string e;
    CHECK(RunLehmann(m,p,LehmannTolerances(),r,e,[&](const string& s){ seen.push_back(s); return true; }));
    const LehmannResult plain=Run(m,p);
    SamePoles(plain,r,0.0);
    CHECK(r.status==plain.status && r.total_pairs==plain.total_pairs && r.total_sum_rule_error==plain.total_sum_rule_error);
    CHECK(seen.size()>=3 && seen.back()=="SUM_RULES");
    for (size_t i=0;i+1<seen.size();i++)
    {
      CHECK(seen[i].compare(0,11,"FCI_SECTOR ")==0);
      for (size_t j=0;j<i;j++) CHECK(seen[j]!=seen[i]);
    }
    for (size_t stop=0;stop<seen.size();stop++)
    {
      size_t n=0;
      CHECK(!RunLehmann(m,p,LehmannTolerances(),rc,e,[&](const string&){ return n++!=stop; }));
      CHECK(e=="CANCELLED" && n==stop+1);
    }
  }

  // 18. Gate U3b-3d-3: the partial callback gets the pole table after every route solved, never shrinking, and the
  //     last one is the table of the finished run; it changes no result.
  {
    LehmannModel m=Model(1); m.h[0]=-0.7; m.g[0]=0.9;
    const PropagatorPlan p=Plan(1,1,"DOUBLET");
    vector<string> got; LehmannResult r; string e;
    CHECK(RunLehmann(m,p,LehmannTolerances(),r,e,PropagatorStage(),[&](const string& t,const string& csv){ CHECK(t=="poles"); got.push_back(csv); }));
    SamePoles(Run(m,p),r,0.0);
    size_t with=0;
    for (size_t i=0;i<r.routes.size();i++) with+=!r.routes[i].poles.empty();
    ostringstream all; WriteLehmannPoles(all,r,p.proton_orbitals);
    CHECK(with>0 && got.size()>=with && got.back()==all.str());
    for (size_t i=0;i+1<got.size();i++) CHECK(got[i].size()<=got[i+1].size() && got[i+1].compare(0,got[i].size(),got[i])==0);
  }

  // 17. Gate U3b-3d-1: PoleShift is partial when a route is strong in only one of the two results or is
  //     missing from one of them, whichever argument comes first; the shift is that of the routes compared.
  {
    LehmannResult a; a.routes.resize(2);
    a.routes[0].route.id="R1"; a.routes[1].route.id="R2";
    LehmannPole q; q.strength=1.0;
    q.omega=0.5; a.routes[0].poles.push_back(q); a.routes[1].poles.push_back(q);
    LehmannResult b=a; b.routes[0].poles[0].omega=0.6;
    bool partial=false;
    const double full=PoleShift(a,b,0.1,&partial);
    CHECK(!partial && Near(full,PoleShift(b,a,0.1),0.0) && full>2.7 && full<2.8);   // 0.1 Eh in eV
    LehmannResult weak=b; weak.routes[1].poles[0].strength=0.01;
    LehmannResult gone=b; gone.routes.pop_back();
    const LehmannResult* cut[2]={&weak,&gone};
    for (int c=0;c<2;c++)
    {
      bool ab=false, ba=false;
      CHECK(Near(PoleShift(a,*cut[c],0.1,&ab),full,0.0) && Near(PoleShift(*cut[c],a,0.1,&ba),full,0.0) && ab && ba);
    }
    LehmannResult none=a; none.routes[1].poles[0].strength=0.01;   // weak in both: nothing is left out
    partial=true; PoleShift(none,weak,0.1,&partial); CHECK(!partial);   // and a flag left set is cleared
    LehmannResult empty;
    partial=false; CHECK(PoleShift(empty,empty,0.1,&partial)<0 && !partial);
  }

  printf("Propagator phase C (Lehmann exact, signs, spin, sum rules, metric): %s\n",failures?"FAIL":"PASS");
  return failures?1:0;
}
