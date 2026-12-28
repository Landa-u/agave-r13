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
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <strings.h>
#include <unistd.h>
#include <sys/stat.h>
#include <cerrno>
#include <cstdio>
#include <lapacke.h>

#include <Basis.h>
#include <Global.h>
#include <Matrix.h>
#include <MPPT.h>
#include <PropagatorFock.h>
#include <PropagatorLehmann.h>
#include <PropagatorRun.h>
#include <QM.h>
#include <cstring>
#include <SCF.h>
#include <Species.h>
#include <System.h>
#include <Units.h>

using namespace std;

namespace {

typedef chrono::steady_clock Clock;
double Since(const Clock::time_point& t)
{ return chrono::duration<double>(Clock::now()-t).count(); }

string Sci(double v) { ostringstream os; os << scientific << setprecision(3) << v; return os.str(); }

// Why the model cannot be built, or empty.
string Unsupported(const PropagatorSettings& p,QM* qm)
{
  if (p.Text("METHOD")!="EXACT_LEHMANN_ACTIVE_SPACE")
    return "METHOD "+p.Text("METHOD")+" is phase E (not available in this build)";
  if (p.Text("CI_LEVEL")!="PROTON_CI")
    return "CI_LEVEL "+p.Text("CI_LEVEL")+" is not available in this build; use PROTON_CI";
  if (p.Text("REFERENCE_METHOD")!="HF")
    return "REFERENCE_METHOD "+p.Text("REFERENCE_METHOD")+" is not available: h = F - G is exact only for HF";
  if (p.Text("ORBITAL_POLICY")!="COMMON")
    return "ORBITAL_POLICY "+p.Text("ORBITAL_POLICY")+" is not available in this build";
  if (!qm || !qm->scf || !qm->scf->Converged())
    return "the SCF reference is not converged";
  if (qm->scf->Fractional())
    return "smeared (fractional) occupations are not supported";
  // The label alone is not enough: h = F - J + K holds only if F is the HF operator.
  if (strcasecmp(qm->scf->method,"Hartree-Fock")!=0 || qm->adft)
    return string("SCF method ")+qm->scf->method+" is not Hartree-Fock: h = F - J + K would keep XC terms";
  if (strcasecmp(qm->epc_functional,"NONE")!=0)
    return string("EPC functional ")+qm->epc_functional+" adds a density-dependent proton potential";
  return "";
}

// Lorentzian peak of every isolated certified pole at three broadenings: eta must only widen the line.
string EtaScan(const PropagatorSettings& p,const LehmannResult& r)
{
  const double eta0=p.Real("ETA"), tol=p.Real("ETA_SHIFT_TOL"), pi=acos(-1.0);
  ostringstream o;
  o << "eta_eV,isolated_poles,max_certified_pole_shift_eV,tol_eV,status\n" << setprecision(10);
  const double factor[3]={0.25,1.0,4.0};
  for (int k=0;k<3;k++)
  {
    const double eta=eta0*factor[k];
    double shift=0.0; int n=0;
    for (size_t i=0;i<r.routes.size();i++)
    {
      vector<double> w, z;
      for (size_t j=0;j<r.routes[i].poles.size();j++)
        if (r.routes[i].poles[j].strength>=p.Real("RESIDUE_CUTOFF"))   // an invisible line has no peak to measure
      { w.push_back(HartreeToeV(r.routes[i].poles[j].omega)); z.push_back(r.routes[i].poles[j].strength); }
      for (size_t a=0;a<w.size();a++)
      {
        double near=1.0e300;    // equal energies are one line, not a neighbour
        for (size_t b=0;b<w.size();b++) if (fabs(w[b]-w[a])>1.0e-9) near=min(near,fabs(w[b]-w[a]));
        if (near<=50.0*eta) continue;
        double lo=w[a]-eta, hi=w[a]+eta;
        for (int it=0;it<80;it++)
        {
          const double x1=lo+(hi-lo)/3.0, x2=hi-(hi-lo)/3.0;
          double f1=0.0,f2=0.0;
          for (size_t b=0;b<w.size();b++)
          {
            f1+=z[b]*eta/(pi*((x1-w[b])*(x1-w[b])+eta*eta));
            f2+=z[b]*eta/(pi*((x2-w[b])*(x2-w[b])+eta*eta));
          }
          if (f1<f2) lo=x1; else hi=x2;
        }
        shift=max(shift,fabs(0.5*(lo+hi)-w[a])); n++;
      }
    }
    o << eta << "," << n << "," << shift << "," << tol << "," << (n==0?"NOT_EVALUATED":(shift<=tol?"PASS":"FAIL")) << "\n";
  }
  return o.str();
}

} // namespace

namespace {

// Builds the model and runs Lehmann.  Writes only to the in-memory streams;
// summary/spectrum are filled only when true is returned.
bool Compute(QM* qm,const PropagatorSettings& p,const PropagatorPlan& plan,ostream& log,
             ostream& sum,ostream& spec,vector<pair<string,string> >& extra,string& status,
             const PropagatorStage& stage,const PropagatorPartial& partial)
{
  log << "AGAVE PROPAGATOR RUN LOG\n";
  status=Unsupported(p,qm);
  if (!status.empty()) { log << "NOT RUN: " << status << "\n"; status="NOT RUN: "+status; return false; }
  // Announces a stage; true when the caller cancelled there.
  const auto cancelled=[&](const string& s)->bool
  {
    if (!stage || stage(s)) return false;
    status="CANCELLED"; log << "CANCELLED at stage " << s << "\n"; return true;
  };
  if (cancelled("MODEL")) return false;

  Species* sp=0;
  for (size_t i=0;i<qm->sys->species.size();i++)
  {
    Species* s=qm->sys->species[i];
    if (s->type!=PROTON || s->hydrogen_hartree_block) continue;
    if (sp) { status="NOT RUN: more than one quantum proton species"; log << status << "\n"; return false; }
    sp=s;
  }
  if (!sp || !sp->S || !sp->F[0] || !sp->C[0])
  { status="NOT RUN: no converged quantum proton species"; log << status << "\n"; return false; }

  const LehmannTolerances tol=PropagatorTolerances(p);
  const int n=sp->basis->nco;
  Matrix* F[2]={sp->F[0],sp->F[1]?sp->F[1]:sp->F[0]};
  Matrix* C[2]={sp->C[0],sp->C[1]?sp->C[1]:sp->C[0]};

  // Occupied reference orbitals; fractional occupations have no determinant reference.
  vector<int> occ[2];
  int np=0;
  for (int s=0;s<2;s++)
    for (int i=0;i<C[s]->NCol() && i<MAXSTO;i++)
    {
      const double o=sp->oo[s][i];
      if (fabs(o)>1e-12 && fabs(o-1.0)>1e-12)
      { status="NOT RUN: fractional proton occupations"; log << status << "\n"; return false; }
      if (o>0.5) { occ[s].push_back(i); np++; }
    }
  if (np!=p.Int("INITIAL_PARTICLES"))
  {
    status="NOT RUN: reference has "+to_string(np)+" protons, INITIAL_PARTICLES is "+p.Text("INITIAL_PARTICLES");
    log << status << "\n"; return false;
  }

  const Clock::time_point ti=Clock::now();
  LehmannModel ao; ao.norb=n;
  string error;
  if (!SpeciesAOERI(sp,ao.g,error)) { status="NOT RUN: "+error; log << status << "\n"; return false; }
  const double t_eri=Since(ti);
  log << "proton AO functions: " << n << "  ERI time " << t_eri << " s\n";

  // P_sigma = sum_occ c c^T ; h_sigma = F_sigma - J[P] + K[P_sigma].
  const size_t N=n;
  vector<double> P[2], h[2];
  for (int s=0;s<2;s++)
  {
    P[s].assign(N*N,0.0);
    for (size_t k=0;k<occ[s].size();k++)
      for (size_t mu=0;mu<N;mu++) for (size_t nu=0;nu<N;nu++)
        P[s][mu*N+nu]+=(*C[s])(int(mu),occ[s][k])*(*C[s])(int(nu),occ[s][k]);
  }
  vector<double> J(N*N,0.0), K[2]={vector<double>(N*N,0.0),vector<double>(N*N,0.0)};
  for (size_t mu=0;mu<N;mu++) for (size_t nu=0;nu<N;nu++)
    for (size_t la=0;la<N;la++) for (size_t si=0;si<N;si++)
    {
      J[mu*N+nu]+=ao.g[((mu*N+nu)*N+la)*N+si]*(P[0][la*N+si]+P[1][la*N+si]);
      const double x=ao.g[((mu*N+la)*N+nu)*N+si];
      K[0][mu*N+nu]+=x*P[0][la*N+si];
      K[1][mu*N+nu]+=x*P[1][la*N+si];
    }
  double spin_split=0.0, e_proton=0.0;
  for (int s=0;s<2;s++)
  {
    h[s].assign(N*N,0.0);
    for (size_t mu=0;mu<N;mu++) for (size_t nu=0;nu<N;nu++)
      h[s][mu*N+nu]=(*F[s])(int(mu),int(nu))-J[mu*N+nu]+K[s][mu*N+nu];
  }
  ao.h.assign(N*N,0.0); ao.s.assign(N*N,0.0);
  vector<double> fbar(N*N);
  for (size_t mu=0;mu<N;mu++) for (size_t nu=0;nu<N;nu++)
  {
    const size_t i=mu*N+nu;
    spin_split=max(spin_split,fabs(h[0][i]-h[1][i]));
    ao.h[i]=0.5*(h[0][i]+h[1][i]);
    ao.s[i]=(*sp->S)(int(mu),int(nu));
    fbar[i]=0.5*((*F[0])(int(mu),int(nu))+(*F[1])(int(mu),int(nu)));
    for (int s=0;s<2;s++) e_proton+=P[s][i]*(ao.h[i]+0.5*(J[i]-K[s][i]));
  }
  // Constant: the reference determinant reproduces the SCF energy.
  ao.core_energy=qm->scf->Energy()-e_proton;
  log << "max |h_alpha - h_beta| = " << Sci(spin_split) << " Ha\n";
  if (spin_split>tol.pole)
  { status="NOT RUN: frozen-electron proton Hamiltonian is spin dependent ("+Sci(spin_split)+" Ha)";
    log << status << "\n"; return false; }

  // Common orbitals: canonical orbitals of Fbar in the canonically orthogonalized AO space.
  vector<double> X, w;
  int m=0;
  if (!CanonicalOrthogonalization(ao.s,n,tol,X,m,w,error))
  { status="NOT RUN: proton metric: "+error; log << status << "\n"; return false; }
  vector<double> fo(size_t(m)*m,0.0), e(m);
  for (int k=0;k<m;k++) for (int l=0;l<m;l++)
    for (size_t mu=0;mu<N;mu++) for (size_t nu=0;nu<N;nu++)
      fo[k*m+l]+=X[mu*m+k]*fbar[mu*N+nu]*X[nu*m+l];
  if (LAPACKE_dsyev(LAPACK_ROW_MAJOR,'V','U',m,&fo[0],m,&e[0])!=0)
  { status="NOT RUN: Fbar diagonalization failed"; log << status << "\n"; return false; }
  const int na=plan.proton_orbitals;
  if (na>m)
  { status="NOT RUN: ACTIVE_PROTON_ORBITALS="+to_string(na)+" exceeds the "+to_string(m)+" independent AO directions";
    log << status << "\n"; return false; }
  // Lowest nact canonical orbitals as the active space; capture = worst occupied-orbital leak.
  const auto Solve=[&](int nact,const PropagatorPlan& pl,LehmannResult& res,double& cap,string& err,
                       const PropagatorStage& st,const PropagatorPartial& pt)->bool
  {
    vector<double> Ca(N*nact,0.0);
    for (size_t mu=0;mu<N;mu++) for (int a=0;a<nact;a++)
      for (int k=0;k<m;k++) Ca[mu*nact+a]+=X[mu*m+k]*fo[k*m+a];
    cap=0.0;
    for (int s=0;s<2;s++)
      for (size_t k=0;k<occ[s].size();k++)
      {
        double in=0.0;
        for (int a=0;a<nact;a++)
        {
          double ov=0.0;
          for (size_t mu=0;mu<N;mu++) for (size_t nu=0;nu<N;nu++)
            ov+=Ca[mu*nact+a]*ao.s[mu*N+nu]*(*C[s])(int(nu),occ[s][k]);
          in+=ov*ov;
        }
        cap=max(cap,fabs(1.0-in));
      }
    return RunLehmann(ProjectModel(ao,Ca,nact),pl,tol,res,err,st,pt);   // keeps S' = Ca^T S Ca, checked by the engine
  };

  const Clock::time_point tl=Clock::now();
  LehmannResult r;
  double capture=0.0;
  if (!Solve(na,plan,r,capture,error,stage,partial))
  { status=error=="CANCELLED"?error:"FAILED: "+error; log << status << "\n"; return false; }
  log << "active proton orbitals: " << na << " of " << m << "  reference capture error " << Sci(capture) << "\n";
  const double t_fci=Since(tl);
  if (capture>tol.sum_abs && r.status=="Certified") r.status="Warning";
  if (capture>tol.sum_abs)
    r.notes.push_back("occupied reference orbitals leave the active space by "+Sci(capture)+
                      "; E_core is not exact for the CI reference");
  for (size_t i=0;i<r.routes.size();i++)
    log << "route " << r.routes[i].route.id << " " << r.routes[i].status << " poles "
        << r.routes[i].poles.size() << " sum rule " << Sci(r.routes[i].sum_rule_error) << "\n";
  log << "Lehmann (sectors, FCI, amplitudes) time " << t_fci << " s\n";
  {
    ostringstream cs, po;
    WriteLehmannCertification(cs,r,tol,capture); WriteLehmannPoles(po,r,na);
    extra.push_back(make_pair(string("_propagator_certification.csv"),cs.str()));
    extra.push_back(make_pair(string("_propagator_poles.csv"),po.str()));
  }
  if (p.Flag("ETA_SCAN"))
  {
    if (cancelled("ETA_SCAN")) return false;
    extra.push_back(make_pair(string("_propagator_eta.csv"),EtaScan(p,r)));
  }
  if (p.Flag("ACTIVE_SPACE_SCAN"))
  {
    ostringstream o;
    o << "n_active_p,max_pole_shift_eV,tol_eV,capture_error,status,step_shift_eV\n" << setprecision(10);
    const double stol=p.Real("ACTIVE_SPACE_SHIFT_TOL");
    LehmannResult before; bool have=false;   // the next smaller space, when it was solved: step_shift_eV is the shift against it
    for (int ns=max(1,na-3);ns<=na;ns++)
    {
      LehmannResult res; double cap=0.0; string e;
      if (ns==na) { res=r; cap=capture; }
      else
      {
        if (cancelled("ACTIVE_SPACE "+to_string(ns))) return false;   // between sizes only: the sectors of a size are not announced
        PropagatorSettings q=p; q.values["ACTIVE_PROTON_ORBITALS"]=to_string(ns);
        PropagatorPlan pl;
        if (!BuildPropagatorPlan(q,pl,e) || !Solve(ns,pl,res,cap,e,PropagatorStage(),PropagatorPartial()))   // the poles of a smaller space are not the run's
        { o << ns << ",,," << ",FAILED,\n"; have=false; if (partial) partial("active_space",o.str()); continue; }
      }
      bool left_out=false;
      const double shift=PoleShift(res,r,p.Real("RESIDUE_CUTOFF"),&left_out);
      // only the step just below the full space is a convergence test; smaller ones are the curve.
      // A route left out of the comparison cannot pass it: NOT_EVALUATED, with the shift of the routes compared.
      const auto put=[&o](double s){ if (s>=0) o << s; };   // undefined shift: empty cell
      o << ns << ","; put(shift); o << "," << stol << "," << cap << ","
        << (ns==na?"REFERENCE":(ns==na-1?(shift>stol?"FAIL":(shift<0 || left_out?"NOT_EVALUATED":"PASS")):"INFO")) << ",";
      if (have) put(PoleShift(before,res,p.Real("RESIDUE_CUTOFF")));
      o << "\n";
      if (partial) partial("active_space",o.str());
      before=res; have=true;
    }
    extra.push_back(make_pair(string("_propagator_active_space.csv"),o.str()));
  }

  sum << "reference: frozen electrons at the converged HF reference, E_SCF = " << fixed
      << setprecision(10) << qm->scf->Energy() << " Ha\n" << defaultfloat
      << "proton model: h = F_sigma - J[P] + K[P_sigma], max|h_a-h_b| = " << Sci(spin_split)
      << ", E_core = " << setprecision(12) << ao.core_energy << " Ha\n"
      << "active orbitals: lowest " << na << " canonical orbitals of (F_a+F_b)/2, "
      << "reference capture error " << Sci(capture) << "\n";
  WriteLehmannSummary(sum,p,r);
  WriteLehmannSpectrum(spec,p,r);
  status=r.status;
  return true;
}

// All-or-nothing publication: unique temporaries, previous results kept as
// backups and restored if any rename fails.
bool Publish(const vector<pair<string,string> >& files)
{
  const string tag="."+to_string(long(getpid()));
  vector<string> tmp, prev;
  bool ok=true;
  for (size_t i=0;i<files.size() && ok;i++)
  {
    tmp.push_back(files[i].first+tag+".tmp");
    ofstream f(tmp.back().c_str());
    f << files[i].second;
    f.close();
    ok=!f.fail();
  }
  // backed[i]: the previous result i sits in prev[i]; done[i]: the new file is in place.
  vector<char> backed, placed;
  for (size_t i=0;i<files.size() && ok;i++)
  {
    const char* dest=files[i].first.c_str();
    prev.push_back(files[i].first+tag+".prev"); backed.push_back(0); placed.push_back(0);
    struct stat st;
    if (lstat(dest,&st)==0)
    {
      if (!S_ISREG(st.st_mode) || rename(dest,prev[i].c_str())!=0) { ok=false; break; }   // symlinks, dirs untouched
      backed[i]=1;
    }
    else if (errno!=ENOENT) { ok=false; break; }
    if (rename(tmp[i].c_str(),dest)!=0) { ok=false; break; }
    placed[i]=1;
  }
  if (!ok)
    for (size_t k=prev.size();k-->0;)
    {
      if (placed[k]) remove(files[k].first.c_str());
      if (backed[k] && rename(prev[k].c_str(),files[k].first.c_str())==0) backed[k]=0;   // else keep .prev
    }
  for (size_t i=0;i<tmp.size();i++) remove(tmp[i].c_str());
  if (ok) for (size_t i=0;i<prev.size();i++) if (backed[i]) remove(prev[i].c_str());
  return ok;
}

} // namespace

bool RunPropagator(QM* qm,const PropagatorSettings& p,const PropagatorPlan& plan,
                   const char* base,string& status,const PropagatorStage& stage,const PropagatorPartial& partial)
{
  const Clock::time_point t0=Clock::now();
  // Results of an earlier run with this base must not outlive this one, whatever happens (failure, exception, publish error).
  for (const char* tail:{"_propagator_certification.csv","_propagator_poles.csv","_propagator_spectrum.csv",
                         "_propagator_summary.txt","_propagator_eta.csv","_propagator_active_space.csv"})
  { // files and symlinks (the link, not its target); a directory in the way is not ours, Publish refuses it
    struct stat st;
    if (lstat((string(base)+tail).c_str(),&st)==0 && !S_ISDIR(st.st_mode)) remove((string(base)+tail).c_str());
  }
  ostringstream log, sum, spec;
  vector<pair<string,string> > extra;
  const bool ok=Compute(qm,p,plan,log,sum,spec,extra,status,stage,partial);
  log << "total time " << Since(t0) << " s\nstatus " << status << "\n";
  vector<pair<string,string> > files(1,make_pair(string(base)+"_propagator_run.log",log.str()));
  { // the Fock space and the route graph need only the plan, so they exist even when the run does not
    ostringstream fock, routes;
    WritePropagatorFock(fock,p,plan); WritePropagatorRoutes(routes,plan);
    files.push_back(make_pair(string(base)+"_propagator_fock.csv",fock.str()));
    files.push_back(make_pair(string(base)+"_propagator_routes.csv",routes.str()));
  }
  if (ok)
  {
    for (size_t i=0;i<extra.size();i++) files.push_back(make_pair(string(base)+extra[i].first,extra[i].second));
    files.push_back(make_pair(string(base)+"_propagator_summary.txt",sum.str()));
    files.push_back(make_pair(string(base)+"_propagator_spectrum.csv",spec.str()));
  }
  if (!Publish(files)) { status="FAILED: output write ("+string(base)+"_propagator_*)"; return false; }
  for (size_t i=0;i<files.size();i++)   // the same text goes to the run archive, so the .agvchk carries every table
  {
    const string tail=files[i].first.substr(strlen(base)+1);
    if (qm && tail.size()>4 && tail.compare(tail.size()-4,4,".csv")==0 && tail!="propagator_spectrum.csv")
      qm->results.Add(tail.substr(0,tail.size()-4),files[i].second);
  }
  if (qm && ok) qm->results.settings["propagator_status"]=status;   // of the run whose tables were just archived: they do not say it, a reader of the .agvchk needs it
  return ok;
}
