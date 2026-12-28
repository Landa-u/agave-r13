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
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sstream>

#include <ADPT.h>

#include <Atom.h>
#include <Engine.h>
#include <MPPT.h>
#include <Matrix.h>
#include <QM.h>
#include <SCF.h>
#include <Species.h>
#include <Structure.h>
#include <System.h>
#include <Vector.h>

using namespace std;

bool Engine::Evaluate(const vector<double>& x,bool want_gradient,EnergyGradient& out)
{
  out=EnergyGradient();
  if ((int)x.size()!=3*Natom()) { out.failure="wrong_number_of_coordinates"; return false; }
  if (!Base(x,want_gradient,out)) return false;
  if (want_gradient && out.gradient.size()!=x.size()) { out.failure="wrong_gradient_size"; return false; }
  for (EnergyTerm* t:terms)
  {
    const double e=t->Add(x,want_gradient?&out.gradient:0);
    out.terms.push_back(make_pair(string(t->Name()),e));
    out.energy+=e;
  }
  bool finite=std::isfinite(out.energy);
  for (double g:out.gradient) finite=finite && std::isfinite(g);
  if (!finite) { out.failure="non_finite_result"; return false; }
  out.ok=true;
  return true;
}

QMEngine::QMEngine(QM* iqm) { qm=iqm; }

int QMEngine::Natom() const { return qm->sys->mol->Natom(); }

void QMEngine::Coordinates(vector<double>& x) const
{
  x.resize(3*Natom());
  for (int a=0;a<Natom();a++) for (int k=0;k<3;k++) x[3*a+k]=(*qm->sys->mol->atom[a])[k];
}

int QMEngine::LastSCFCycles() const { return qm->scf->Cycle(); }

double QMEngine::TightenResidual(double tol)
{
  if (input_residual>0.0) qm->scf->SetResidualTolerance(input_residual);
  input_residual=0.0;
  if (tol>0.0 && tol<qm->scf->ResidualTolerance())
  {
    input_residual=qm->scf->ResidualTolerance();
    qm->scf->SetResidualTolerance(tol);
    stale=true;   // el SCF ya hecho no cumple este residuo
  }
  return qm->scf->ResidualTolerance();
}

bool QMEngine::Solve(const vector<double>& x,string& failure)
{
  vector<double> now; Coordinates(now);
  // reuse the SCF already converged at this geometry (first call after the run)
  if (stale || now!=x || !qm->setup || !qm->scf->Converged())
  {
    vector<Matrix> fock;   // PrepareForSCF rebuilds the species: keep the converged Fock matrices
    if (warm_start && qm->setup && !qm->pbc && qm->scf->Converged())
      for (Species* s:qm->sys->species) for (int spin=0;spin<s->ActiveSpinBlocks();spin++) fock.push_back(*s->F[spin]);
    for (int a=0;a<Natom();a++) for (int k=0;k<3;k++) qm->sys->mol->atom[a]->SetValue(k,x[3*a+k]);
    qm->PrepareForSCF(false);
    if (!qm->setup) { failure="setup_failed"; return false; }
    size_t n=0; bool same=!fock.empty();
    for (Species* s:qm->sys->species) for (int spin=0;spin<s->ActiveSpinBlocks();spin++,n++)
      same=same && n<fock.size() && fock[n].NRow()==s->F[spin]->NRow();
    if (same && n==fock.size())
    {
      n=0;
      for (Species* s:qm->sys->species)
      {
        for (int spin=0;spin<s->ActiveSpinBlocks();spin++) s->F[spin]->Copy(&fock[n++]);
        s->NewMOs();   // previous Fock in the new orthogonal basis: orthonormal for the new overlap
      }
    }
    qm->scf->SeekConvergence();
  }
  if (!qm->scf->Converged())
  {
    ostringstream why; why << "scf_not_converged: " << qm->scf->FailureReason();
    if (input_residual>0.0) why << " (the numerical derivatives need RESIDUAL_TOLERANCE " << qm->scf->ResidualTolerance() << ", reached " << qm->scf->ResidualError() << "; raise MAX_CYCLES)";
    failure=why.str(); return false;
  }
  stale=false;
  return true;
}

bool QMEngine::Base(const vector<double>& x,bool want_gradient,EnergyGradient& out)
{
  if (!Solve(x,out.failure)) return false;
  const double scf=qm->scf->OptimizationEnergy();
  out.energy=scf;
  out.terms.push_back(make_pair(string("scf"),scf));
  if (qm->mppt->Enabled())
  {
    double total=scf; string error;
    if (!qm->mppt->EvaluateEnergy(total,error)) { out.failure="mp2_failed: "+error; return false; }
    out.terms.push_back(make_pair(string("mp2_correlation"),total-scf));
    out.energy=total;
  }
  if (want_dipole)
  {
    for (Species* s:qm->sys->species) if (!s->D[0]) s->EvaluateDipoleMatrices();
    out.dipole.resize(3); qm->sys->Dipole(&out.dipole[0]);
  }
  if (!want_gradient) return !want_polar || Polarizability(x,out);
  Gradient g(qm);
  if (!g.EvaluateForOptimization()) { out.failure="gradient_unavailable"; return false; }
  out.gradient.resize(x.size());
  for (int a=0;a<Natom();a++) for (int k=0;k<3;k++) out.gradient[3*a+k]=(*g.gradient[a])[k];
  out.gradient_complete=g.IsComplete();
  out.term_status=g.term_status;
  return !want_polar || Polarizability(x,out);
}

// alpha(i,j)=d mu_i/d F_j; the SCF is left perturbed (stale)
bool QMEngine::Polarizability(const vector<double>& x,EnergyGradient& out)
{
  out.polar.assign(9,0.0);
  if (want_polar==1)
  {
    double al[3][3];
    vector<Species*> restricted;   // adpt unrestricts; keep the warm start
    for (Species* s:qm->sys->species) if (s->IsRestrictedSpin()) restricted.push_back(s);
    if (qm->adft) qm->PrepareForADPT();
    const bool ok=qm->adft && qm->adpt && qm->adpt->Polarizability(al);
    for (Species* s:restricted) s->SetRestrictedSpin(true);
    stale=true;
    if (!ok) { out.failure="adpt_polarizability_unavailable"+(qm->adpt_refusal.empty()?string():": "+qm->adpt_refusal); return false; }
    for (int i=0;i<9;i++) out.polar[i]=al[i/3][i%3];
    return true;
  }
  const char* sf=getenv("AGAVE_STATIC_FIELD");
  const string user=sf?sf:"";   // external field: kept and restored
  double f0[3]={0.0,0.0,0.0};
  if (sf) sscanf(sf,"%lf %lf %lf",&f0[0],&f0[1],&f0[2]);
  const double h=0.002;
  bool ok=true;
  for (int k=0;k<6 && ok;k++)
  {
    const int j=k/2;
    const double sign=k%2?-1.0:1.0;
    double f[3]={f0[0],f0[1],f0[2]},mu[3];
    f[j]+=sign*h;
    char text[128]; snprintf(text,sizeof text,"%.10f %.10f %.10f",f[0],f[1],f[2]);
    setenv("AGAVE_STATIC_FIELD",text,1);
    stale=true;
    if (!(ok=Solve(x,out.failure))) break;
    for (Species* s:qm->sys->species) if (!s->D[0]) s->EvaluateDipoleMatrices();
    qm->sys->Dipole(mu);
    for (int i=0;i<3;i++) out.polar[3*i+j]+=sign*mu[i]/(2.0*h);
  }
  if (sf) setenv("AGAVE_STATIC_FIELD",user.c_str(),1); else unsetenv("AGAVE_STATIC_FIELD");
  stale=true;
  return ok;
}
