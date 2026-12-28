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
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <sstream>
#include <vector>
#include <strings.h>

#include <ADFT.h>
#include <Atom.h>
#include <Basis.h>
#include <Checkpoint.h>
#include <Element.h>
#include <Engine.h>
#include <Hessian.h>
#include <Internals.h>
#include <ModelHessian.h>
#include <GeometryConstraints.h>
#include <Gradient.h>
#include <Math.h>
#include <OPT.h>
#include <MPPT.h>
#include <QM.h>
#include <SCF.h>
#include <Species.h>
#include <Structure.h>
#include <System.h>
#include <Time.h>
#include <Units.h>

using namespace std;

OPT::OPT(QM *iqm)
{
  qm = iqm;
  sys = qm->sys;
  gradient = 0;
  max_force_tolerance = 3.0e-4;   // criteria are set once: Setup() keeps what the GUI or the .inp chose
  rms_force_tolerance = 1.0e-4;
  max_displacement_tolerance = 1.2e-3;
  rms_displacement_tolerance = 8.0e-4;
  Setup();
}

void OPT::Setup()
{
  cycle = 0;
  constraints.axes.clear(); constraints.targets.clear();
  step_size = 0.05;
  last_max_displacement = 0.0;
  last_rms_displacement = 0.0;
  judged_max_displacement = judged_rms_displacement = -1.0;
  max_cycles = 100;
  converged = false;
  stopped = false;
  last_reason = "ready";
  current_max_force=current_rms_force=0;
  method = "BFGS";
  if (output_base.empty()) output_base="opt";
  inverse_hessian.clear();
  previous_coordinates.clear();
  previous_gradient.clear();
  lbfgs_s.clear(); lbfgs_y.clear(); lbfgs_rho.clear();
  have_quasi_newton_reference=false;
  lbfgs_max_history=7;
  quasi_newton_updates=0;
  model_seeded=false; model_active=false;
  internals.reset(); internal_x0.clear(); internal_hessian.clear(); internal_x.clear(); internal_g.clear();
  prfo=PRFO(); follow_direction.clear();
  error = 99999.0;
  energy = (qm && qm->scf) ? qm->scf->OptimizationEnergy() : 99999.0;
}

void OPT::Step()
{
  if (converged || stopped || !qm || !qm->scf || !sys || !sys->mol) return;
  if (cycle>=max_cycles)
  {
    stopped=true;
    last_reason="maximum_cycles";
    return;
  }
  if (!qm->scf->Converged()) { stopped=true; last_reason="scf_not_converged"; return; }
  qm->results.optimizing=true; qm->results.UpdateModel(qm);
  if (cycle==0) {
    string capture_error;
    qm->results.initial_state.clear();   // OPT parte del SCF convergido, no del estado previo al SCF
    if (!Checkpoint::CaptureInitial(qm,&capture_error)) { stopped=true; last_reason=capture_error; return; }
    qm->results.opt_cycle=0;
    qm->results.CaptureGeometry(qm,true,"initial_geometry");
  }
  cycle++;
  qm->results.opt_cycle=cycle;
  const double prev_disp_max=last_max_displacement,prev_disp_rms=last_rms_displacement; // displacement that led to this geometry
  judged_max_displacement=cycle>1?prev_disp_max:-1.0; judged_rms_displacement=cycle>1?prev_disp_rms:-1.0;

  Time time;
  time.Start();
  gradient = new Gradient(qm);
  bool gradient_ok=gradient->EvaluateForOptimization(std::min(max_force_tolerance,rms_force_tolerance)*0.1);

  const int ndof=std::max(1,3*sys->mol->Natom());
  std::vector<double> coordinates(ndof,0.0),gvector(ndof,0.0);
  double max_force=0.0,gnorm2=0.0;
  for (int a=0;a<sys->mol->Natom();a++) for (int xyz=0;xyz<3;xyz++)
  {
    const int i=3*a+xyz;
    coordinates[i]=(*sys->mol->atom[a])[xyz];
    gvector[i]=(*gradient->gradient[a])[xyz];
    max_force=std::max(max_force,std::fabs(gvector[i]));
    gnorm2+=gvector[i]*gvector[i];
  }
  string constraint_error;
  if (!constraints.Project(coordinates,gvector,constraint_error)) gradient_ok=false;
  max_force=gnorm2=0.0;
  for (double g:gvector) { max_force=std::max(max_force,std::fabs(g)); gnorm2+=g*g; }
  double rms_force=std::sqrt(gnorm2/double(ndof));
  const bool no_forces=!gradient->RejectReason().empty();
  if (no_forces) max_force=rms_force=-1.0;   // no evaluadas
  current_max_force=max_force; current_rms_force=rms_force;
  string rfo_error;
  if (gradient_ok && IsRFO())
  {
    gradient_ok=constraints.axes.empty() && PrepareRFO(coordinates,gvector,rfo_error);
    if (!constraints.axes.empty()) rfo_error="rfo_with_constraints_unsupported";
  }
  else if (gradient_ok) { UpdateQuasiNewton(coordinates,gvector); if (!model_seeded) SeedModelHessian(coordinates); }

  double old_energy=qm->scf->OptimizationEnergy();
  string energy_error;
  if(qm->mppt->Enabled() && !qm->mppt->EvaluateEnergy(old_energy,energy_error)) gradient_ok=false;
  bool accepted=false;
  bool scf_ok=false;
  bool force_verified=false;
  bool force_verification_failed=false;
  std::string reason="gradient_ready";
  double accepted_step=0.0;
  double new_energy=old_energy;
  double directional_derivative=0.0;
  int line_attempts=0;
  std::ostringstream line_rows; line_rows<<std::setprecision(16); // one row per line-search attempt
  const auto record_attempt=[&](int attempt,double scale,double trial_energy,double bound,bool armijo_ok,bool scf_pass,bool force_ok,const char* why)
  { line_rows<<cycle<<','<<attempt<<','<<scale<<','<<trial_energy<<','<<bound<<','<<(armijo_ok?1:0)<<','<<(scf_pass?1:0)<<','<<(qm->scf?qm->scf->Cycle():0)<<','<<(force_ok?1:0)<<','<<why<<'\n'; };
  const double nan_value=std::numeric_limits<double>::quiet_NaN();
  double last_trial_energy=nan_value,last_bound=nan_value; bool any_energy_ok=false;
  double step_max_displacement=0.0,step_rms_displacement=0.0;

  const bool partial_gradient=!gradient->IsComplete();
  if (partial_gradient && !no_forces)
    cout << "OPT WARNING: the gradient omits terms (see gradient_status.csv); "
         << "the geometry is not the definitive minimum of the requested energy." << endl;
  if (!gradient_ok)
  {
    reason=!rfo_error.empty() ? rfo_error : !gradient->RejectReason().empty() ? gradient->RejectReason() : constraint_error.empty() ? "gradient_unavailable" : constraint_error;
    stopped=true;
  }
  else if (max_force<max_force_tolerance && rms_force<rms_force_tolerance &&
           (cycle==1 || (last_max_displacement<=max_displacement_tolerance &&
                         last_rms_displacement<=rms_displacement_tolerance)))
  {
    converged=true;
    reason=partial_gradient ? "force_converged_partial_gradient" : "force_converged";
    if (method=="PRFO" || method=="RFO")
    {
      const int wanted=method=="PRFO"?1:0;
      std::vector<double> s; double predicted=0;
      PRFO probe=prfo;
      std::vector<double> gs; internals->Gradient(coordinates,gvector,gs);
      probe.Step(internal_hessian,gs,internal_trust,s,predicted);
      prfo.negative=probe.negative;
      if (probe.negative!=wanted) { converged=false; stopped=true; reason="force_converged_wrong_curvature"; }
    }
  }
  else if (IsRFO())
  {
    // sin busqueda en linea: el radio de confianza controla el paso
    std::vector<double> trial;
    double predicted=0;
    string move_error;
    for (int attempt=0;attempt<8 && !accepted;attempt++)
    {
      line_attempts=attempt+1;
      if (!RFOMove(coordinates,trial,predicted,move_error)) { reason=move_error; break; }
      for(int a=0;a<sys->mol->Natom();++a)for(int k=0;k<3;++k)sys->mol->atom[a]->SetValue(k,trial[3*a+k]);
      qm->PrepareForSCF(false);
      if (qm->setup) qm->scf->SeekConvergence();
      scf_ok=qm->setup && qm->scf->Converged();
      if (scf_ok) { new_energy=qm->scf->OptimizationEnergy(); if (qm->mppt->Enabled()) scf_ok=qm->mppt->EvaluateEnergy(new_energy,energy_error); }
      const double change=new_energy-old_energy;
      // en minimizacion se rechaza una subida apreciable mientras el radio pueda bajar
      const bool uphill=method=="RFO" && change>1.0e-5 && internal_trust>0.0101;
      accepted=scf_ok && std::isfinite(new_energy) && !uphill;
      record_attempt(attempt+1,internal_trust,new_energy,nan_value,false,scf_ok,false,
                     accepted?"accepted":scf_ok?"uphill_rejected":"scf_failed");
      if (accepted)
      {
        double length=0; std::vector<double> ds; internals->Difference(trial,coordinates,ds);
        for (double d:ds) length+=d*d;
        const double ratio=std::fabs(predicted)>1.0e-12?change/predicted:1.0;
        accepted_step=internal_trust;
        if (std::fabs(change)>1.0e-7) UpdateTrust(internal_trust,ratio,std::sqrt(length),method=="PRFO",trust_max);
        reason=method=="PRFO"?"prfo_step":"rfo_step";
      }
      else internal_trust*=0.5;
    }
    if (!accepted)
    {
      for(int a=0;a<sys->mol->Natom();++a)for(int k=0;k<3;++k)sys->mol->atom[a]->SetValue(k,coordinates[3*a+k]);
      qm->PrepareForSCF(false);
      qm->scf->SeekConvergence();
      new_energy=qm->scf->OptimizationEnergy();
      if (reason=="gradient_ready") reason="rfo_step_rejected";
      stopped=true;
      last_max_displacement=last_rms_displacement=0.0;
    }
    else
    {
      double displacement2=0.0;
      for (int i=0;i<ndof;i++)
      {
        const double d=(*sys->mol->atom[i/3])[i%3]-coordinates[i];
        step_max_displacement=std::max(step_max_displacement,std::fabs(d));
        displacement2+=d*d;
      }
      step_rms_displacement=std::sqrt(displacement2/double(ndof));
      last_max_displacement=step_max_displacement;
      last_rms_displacement=step_rms_displacement;
    }
  }
  else
  {
    std::vector<double> direction;
    BuildDirection(gvector,direction);
    if (!constraints.Project(coordinates,direction,constraint_error)) direction=gvector;
    for (int i=0;i<ndof;i++) directional_derivative+=gvector[i]*direction[i];
    if (!(directional_derivative<0.0) || !std::isfinite(directional_derivative))
    {
      ResetQuasiNewton(ndof);
      directional_derivative=0.0;
      for (int i=0;i<ndof;i++)
      {
        direction[i]=-gvector[i];
        directional_derivative-=gvector[i]*gvector[i];
      }
    }

    // con Hessiano inverso aprendido la direccion ya es el paso de Newton: se prueba 1.0 (acotado por la region de confianza); step_size solo escala el primer paso
    double trial_step=(quasi_newton_updates>0 || model_active ? 1.0 : step_size);
    double direction_max=0.0,direction_rms2=0.0;
    for (int i=0;i<ndof;i++)
    {
      direction_max=std::max(direction_max,std::fabs(direction[i]));
      direction_rms2+=direction[i]*direction[i];
    }
    const double direction_rms=std::sqrt(direction_rms2/double(ndof));
    // The displacement tolerances above are convergence criteria, not a
    // trust radius.  Keep a separate conservative Cartesian trust bound.
    const double trust_max_displacement=trust_max;
    const double trust_rms_displacement=trust_rms;
    if (direction_max>0.0)
      trial_step=std::min(trial_step,trust_max_displacement/direction_max);
    if (direction_rms>0.0)
      trial_step=std::min(trial_step,trust_rms_displacement/direction_rms);
    for (int attempt=0;attempt<16 && !accepted;attempt++)
    {
      line_attempts=attempt+1;
      for (int a=0;a<sys->mol->Natom();a++)
      {
        sys->mol->atom[a]->x=coordinates[3*a+0];
        sys->mol->atom[a]->y=coordinates[3*a+1];
        sys->mol->atom[a]->z=coordinates[3*a+2];
        for (int xyz=0;xyz<3;xyz++)
          sys->mol->atom[a]->Translate(trial_step*direction[3*a+xyz],xyz);
      }

      std::vector<double> trial(ndof);
      for(int a=0;a<sys->mol->Natom();++a)for(int k=0;k<3;++k)trial[3*a+k]=(*sys->mol->atom[a])[k];
      if (!constraints.Retract(trial,constraint_error)) { record_attempt(attempt+1,trial_step,nan_value,nan_value,false,false,false,"retract_failed"); trial_step*=0.5; continue; }
      for(int a=0;a<sys->mol->Natom();++a)for(int k=0;k<3;++k)sys->mol->atom[a]->SetValue(k,trial[3*a+k]);
      qm->PrepareForSCF(false);
      if (!qm->setup) { record_attempt(attempt+1,trial_step,nan_value,nan_value,false,false,false,"setup_failed"); trial_step*=0.5; continue; }
      qm->scf->SeekConvergence();
      scf_ok=qm->scf->Converged();
      new_energy=qm->scf->OptimizationEnergy();
      if(scf_ok && qm->mppt->Enabled()) scf_ok=qm->mppt->EvaluateEnergy(new_energy,energy_error);
      const bool energy_ok=scf_ok && std::isfinite(new_energy) &&
        new_energy<=old_energy+armijo*trial_step*directional_derivative;
      const double armijo_bound=old_energy+armijo*trial_step*directional_derivative;
      last_trial_energy=new_energy; last_bound=armijo_bound; any_energy_ok=any_energy_ok||energy_ok;
      if (!energy_ok) record_attempt(attempt+1,trial_step,new_energy,armijo_bound,false,scf_ok,false,scf_ok?"armijo_rejected":"scf_failed");
      if (energy_ok)
      {
        Gradient trial_gradient(qm);
        force_verified=trial_gradient.EvaluateForOptimization(std::min(max_force_tolerance,rms_force_tolerance)*0.1);
        for (int a=0;a<sys->mol->Natom() && force_verified;a++)
          for (int xyz=0;xyz<3;xyz++)
            if (!std::isfinite((*trial_gradient.gradient[a])[xyz]))
              force_verified=false;
        record_attempt(attempt+1,trial_step,new_energy,armijo_bound,true,true,force_verified,force_verified?"accepted":"force_verification_failed");
        if (force_verified)
        {
          accepted=true;
          accepted_step=trial_step;
          reason="accepted_armijo_force_verified";
        }
        else force_verification_failed=true;
      }
      if (!accepted) trial_step*=0.5;
    }

    if (!accepted)
    {
      for (int a=0;a<sys->mol->Natom();a++)
      {
        sys->mol->atom[a]->x=coordinates[3*a+0];
        sys->mol->atom[a]->y=coordinates[3*a+1];
        sys->mol->atom[a]->z=coordinates[3*a+2];
      }
      qm->PrepareForSCF(false);
      qm->scf->SeekConvergence();
      new_energy=qm->scf->OptimizationEnergy();
      if(qm->mppt->Enabled()) qm->mppt->EvaluateEnergy(new_energy,energy_error);
      reason=force_verification_failed ? "line_search_force_verification_failed" :
             (scf_ok ? "line_search_rejected_energy" : "line_search_scf_failed");
      step_size=std::max(1.0e-8,trial_step);
      last_max_displacement=last_rms_displacement=0.0;
    }
    else
    {
      step_size=std::min(0.2,accepted_step*1.2);
      double displacement2=0.0;
      for (int i=0;i<ndof;i++)
      {
        const double displacement=(*sys->mol->atom[i/3])[i%3]-coordinates[i];
        step_max_displacement=std::max(step_max_displacement,std::fabs(displacement));
        displacement2+=displacement*displacement;
      }
      step_rms_displacement=std::sqrt(displacement2/double(ndof));
      last_max_displacement=step_max_displacement;
      last_rms_displacement=step_rms_displacement;
      previous_coordinates=coordinates;
      previous_gradient=gvector;
      have_quasi_newton_reference=true;
    }
  }

  error=old_energy-new_energy;
  energy=new_energy;
  last_reason=reason;
  if (!converged && !stopped && cycle>=max_cycles)
  {
    stopped=true;
    last_reason="maximum_cycles";
  }

  std::ios_base::openmode mode=(cycle==1 ? std::ios::out : std::ios::out|std::ios::app);
  // Largest ratio of a convergence quantity to its threshold; the displacement of the previous step does not exist at cycle 1.
  const double convergence_ratio=no_forces ? -1.0 : std::max(std::max(max_force/max_force_tolerance,rms_force/rms_force_tolerance),
    cycle>1?std::max(prev_disp_max/max_displacement_tolerance,prev_disp_rms/rms_displacement_tolerance):0.0);
  ResultTable out(qm,"opt_steps",mode);
  if (out.good())
  {
    if (cycle==1)
      out << "cycle,method,old_energy,new_energy,delta_energy,max_force,rms_force,"
             "max_displacement,rms_displacement,step,directional_derivative,line_attempts,"
             "accepted,scf_certified,gradient_complete,force_verified,quasi_newton_updates,"
             "reason,seconds,max_force_tol,rms_force_tol,max_disp_tol,rms_disp_tol,convergence_ratio,trust_max,trust_rms,scf_run,scf_cycles\n";
    out << cycle << "," << method << "," << std::setprecision(16) << old_energy << "," << new_energy
        << "," << new_energy-old_energy << "," << max_force << "," << rms_force
        << "," << step_max_displacement << "," << step_rms_displacement
        << "," << accepted_step << "," << directional_derivative << "," << line_attempts
        << "," << (accepted?1:0)
        << "," << ((qm->scf && qm->scf->Converged())?1:0)
        << "," << (gradient->IsComplete()?1:0)
        << "," << (force_verified?1:0)
        << "," << quasi_newton_updates
        << "," << reason << "," << time.Seconds() << "," << max_force_tolerance << "," << rms_force_tolerance
        << "," << max_displacement_tolerance << "," << rms_displacement_tolerance << "," << convergence_ratio
        << "," << trust_max << "," << trust_rms << "," << qm->results.scf_run << "," << (qm->scf?qm->scf->Cycle():0) << "\n";
  }

  out.close();
  { // criteria of this step; PARTIAL when the gradient lacks terms (the result is not definitive)
    ResultTable crit(qm,"opt_criteria");
    crit<<"cycle,term,value,threshold,status,unit\n"<<std::setprecision(16);
    const auto row=[&](const char* term,double value,double threshold,const char* status,const char* unit)
    { crit<<cycle<<','<<term<<','<<value<<','<<threshold<<','<<status<<','<<unit<<'\n'; };
    const char* ok=partial_gradient?"PARTIAL":"PASS";
    if (!no_forces) {
    row("opt_convergence",convergence_ratio,1.0,converged?ok:"FAIL","ratio");
    row("max_force",max_force,max_force_tolerance,max_force<max_force_tolerance?"PASS":"FAIL","Eh/bohr");
    row("rms_force",rms_force,rms_force_tolerance,rms_force<rms_force_tolerance?"PASS":"FAIL","Eh/bohr");
    }
    if (cycle>1) {
      row("max_displacement",prev_disp_max,max_displacement_tolerance,prev_disp_max<=max_displacement_tolerance?"PASS":"FAIL","bohr");
      row("rms_displacement",prev_disp_rms,rms_displacement_tolerance,prev_disp_rms<=rms_displacement_tolerance?"PASS":"FAIL","bohr");
    }
    row("gradient_complete",partial_gradient?0:1,1,partial_gradient?"PARTIAL":"PASS","bool");
    row("scf_certified",(qm->scf&&qm->scf->Converged())?1:0,1,(qm->scf&&qm->scf->Converged())?"PASS":"FAIL","bool");
    if (line_attempts>0) {
      if (std::isfinite(last_bound)) row("armijo",last_trial_energy,last_bound,accepted?"PASS":"FAIL","Eh");   // last attempt: trial energy against its bound
      if (any_energy_ok) row("force_verified",force_verified?1:0,1,force_verified?"PASS":"FAIL","bool");
    }
    crit.close();
    if (line_attempts>0) { ResultTable ls(qm,"opt_line_search"); ls<<"cycle,attempt,step_scale,energy_trial,armijo_bound,armijo_ok,scf_ok,scf_cycles,force_verified,reason\n"<<line_rows.str(); ls.close(); }
  }
  WriteStepArtifacts(accepted,last_reason);

  cout << "OPT: cycle=" << cycle
       << " E=" << std::setprecision(12) << energy
       << " maxF=" << max_force
       << " rmsF=" << rms_force
       << " maxD=" << step_max_displacement
       << " accepted=" << (accepted?"yes":"no")
       << " reason=" << reason << endl;

  delete gradient;
  gradient=0;
}


bool OPT::Converged()
{
  return converged;
}

bool OPT::Stopped() const { return stopped; }
void OPT::WriteSettings(ostream& out) const
{
  out << "OPT_SETTINGS " << method << ' ' << max_cycles << ' ' << setprecision(17) << step_size
      << ' ' << max_force_tolerance << ' ' << rms_force_tolerance
      << ' ' << max_displacement_tolerance << ' ' << rms_displacement_tolerance << "\n";
}
bool OPT::ReadSettings(istream& in)
{
  string tag,m; int n; double s,mf,rf,md,rd;
  if (!(in>>tag>>m>>n>>s>>mf>>rf>>md>>rd) || tag!="OPT_SETTINGS" ||
      (m!="BFGS" && m!="LBFGS" && m!="RFO" && m!="PRFO") || n<1 || !(s>0) || !(mf>0) || !(rf>0) || !(md>0) || !(rd>0)) return false;
  SetMethod(m.c_str()); SetMaxCycles(n); SetStep(s); SetForceTolerances(mf,rf); SetDisplacementTolerances(md,rd);
  return true;
}

// un Hessiano de otra base, metodo u ocupacion no sirve al reiniciar
string OPT::Theory() const
{
  ostringstream t;
  t << qm->scf->method << '/' << qm->scf->ReferenceModeName() << '/' << (qm->mppt && qm->mppt->Enabled()?"MP2":"-") << '/'
    << (qm->scf->MerminEnabled()?"MERMIN":"-") << '/' << qm->epc_functional;
  for (Species* sp:sys->species) t << '/' << qm->scf->SpeciesLabel(sp->type) << ':' << sp->basisname << ':' << sp->ParticleText(ALPHA) << ':' << sp->ParticleText(BETA);
  string s=t.str(); for (char& c:s) if (isspace((unsigned char)c)) c='_';
  return s;
}

bool OPT::WriteHessian(const string& file) const
{
  vector<double> now;
  for (int i=0;i<3*sys->mol->Natom();i++) now.push_back((*sys->mol->atom[i/3])[i%3]);
  const vector<double>& here=now;
  const string tmp=file+".tmp";
  ofstream out(tmp.c_str());
  out << setprecision(17) << "agave_opt_hessian 2 " << method << ' ' << Theory() << ' ' << quasi_newton_updates << ' '
      << have_quasi_newton_reference << ' ' << model_active << ' ' << internal_trust << '\n';
  for (const vector<double>* v:{&here,&inverse_hessian,&previous_coordinates,&previous_gradient,
                                &internal_x0,&internal_hessian,&internal_x,&internal_g,&prfo.direction})
  { out << v->size(); for (double d:*v) out << ' ' << d; out << '\n'; }
  out.close();
  return out && rename(tmp.c_str(),file.c_str())==0;
}

bool OPT::ReadHessian(const string& file,string& why)
{
  ifstream in(file.c_str());
  string tag,m,theory; int version=0,updates=0; bool reference=false,model=false; double trust=0;
  why="no readable file "+file;
  if (!(in>>tag>>version>>m>>theory>>updates>>reference>>model>>trust) || tag!="agave_opt_hessian" || version!=2) return false;
  if (m!=method) { why="it was made with OPT_METHOD "+m; return false; }
  if (theory!=Theory()) { why="it was made with "+theory; return false; }
  const size_t n=3*sys->mol->Natom();
  vector<double> v[9];
  for (vector<double>& a:v)
  {
    size_t k=0;
    if (!(in>>k) || k>100000000) return false;
    a.resize(k); for (double& d:a) if (!(in>>d)) return false;
  }
  why="it belongs to another geometry";
  if (v[0].size()!=n) return false;
  for (size_t i=0;i<n;i++) if (std::fabs(v[0][i]-(*sys->mol->atom[i/3])[i%3])>1.0e-6) return false;
  why="it is incomplete";
  if (IsRFO())
  {
    if (v[4].size()!=n || v[6].size()!=n || v[5].empty()) return false;
    BuildInternals(v[4]);
    const size_t q=v[7].size();
    if (!internals->error.empty() || v[5].size()!=q*q) { internals.reset(); return false; }
    internal_hessian=v[5]; internal_x=v[6]; internal_g=v[7]; prfo.direction=v[8];
    internal_trust=std::min(trust,trust_max);
    return true;
  }
  if (method!="BFGS" || v[1].size()!=n*n || (reference && (v[2].size()!=n || v[3].size()!=n))) return false;
  inverse_hessian=v[1]; previous_coordinates=v[2]; previous_gradient=v[3];
  quasi_newton_updates=updates; have_quasi_newton_reference=reference;
  model_active=model; model_seeded=true;
  return true;
}

const char* OPT::LastReason() const { return last_reason.c_str(); }

void OPT::SetMaxCycles(int n)
{
  if (n>0) max_cycles=n;
}

void OPT::SetStep(double value)
{
  if (value>0.0 && std::isfinite(value)) step_size=value;
}

void OPT::SetForceTolerances(double maxf,double rmsf)
{
  if (maxf>0.0) max_force_tolerance=maxf;
  if (rmsf>0.0) rms_force_tolerance=rmsf;
}

void OPT::SetDisplacementTolerances(double maxd,double rmsd)
{
  if (maxd>0.0 && std::isfinite(maxd)) max_displacement_tolerance=maxd;
  if (rmsd>0.0 && std::isfinite(rmsd)) rms_displacement_tolerance=rmsd;
}

void OPT::SetMethod(const char *value)
{
  if (!value) return;
  if (strcasecmp(value,"BFGS")==0) method="BFGS";
  else if (strcasecmp(value,"LBFGS")==0) method="LBFGS";
  else if (strcasecmp(value,"RFO")==0) method="RFO";
  else if (strcasecmp(value,"PRFO")==0) method="PRFO";
  else return;
  ResetQuasiNewton(sys && sys->mol ? 3*sys->mol->Natom() : 0);
}

void OPT::SetOutputBase(const char *value)
{
  if (value && value[0]) output_base=value;
}

int OPT::MaxCycles(void) const
{
  return max_cycles;
}

void OPT::ResetQuasiNewton(int ndof)
{
  inverse_hessian.clear();
  if (ndof>0)
  {
    inverse_hessian.assign(ndof*ndof,0.0);
    for (int i=0;i<ndof;i++) inverse_hessian[i*ndof+i]=1.0;
  }
  previous_coordinates.clear();
  previous_gradient.clear();
  lbfgs_s.clear();
  lbfgs_y.clear();
  lbfgs_rho.clear();
  have_quasi_newton_reference=false;
  quasi_newton_updates=0;
  model_seeded=false; model_active=false;
}

// Hessiano inicial modelo de Lindh (CPL 241, 423, 1995) en primitivas r, angulo y diedro; su inverso (con piso en los modos blandos) siembra BFGS
void OPT::SeedModelHessian(const vector<double>& x)
{
  model_seeded=true; model_active=false;
  const int n=(int)x.size(), na=n/3;
  if (method!="BFGS" || na<2 || n>450 || quasi_newton_updates>0 || getenv("AGAVE_OPT_IDENTITY")) return;   // AGAVE_OPT_IDENTITY: H0 = 1 (comparación)
  static const double alpha[3][3]={{1.0,0.3949,0.3949},{0.3949,0.28,0.28},{0.3949,0.28,0.28}};
  static const double rref[3][3]={{1.35,2.10,2.53},{2.10,2.87,3.40},{2.53,3.40,3.40}};
  const double kr=0.45,kphi=0.15,ktau=0.005,cut=1.0e-3;
  vector<int> per(na,0);
  for (int a=0;a<na;a++) { const int z=std::max(1,std::min(18,sys->mol->atom[a]->atomic_number)); per[a]=z<=2?0:(z<=10?1:2); }
  vector<vector<double> > rho(na,vector<double>(na,0.0));
  for (int a=0;a<na;a++) for (int b=0;b<na;b++) if (a!=b)
  {
    double r2=0; for (int k=0;k<3;k++) { const double d=x[3*a+k]-x[3*b+k]; r2+=d*d; }
    rho[a][b]=std::exp(alpha[per[a]][per[b]]*(rref[per[a]][per[b]]*rref[per[a]][per[b]]-r2));
  }
  vector<double> h(n*n,0.0);
  const auto add=[&](ScanAxis::Kind kind,int a0,int a1,int a2,int a3,double k)
  {
    ScanAxis ax; ax.kind=kind; ax.atoms.push_back(a0); ax.atoms.push_back(a1);
    if (kind!=ScanAxis::Distance) ax.atoms.push_back(a2);
    if (kind==ScanAxis::Dihedral) ax.atoms.push_back(a3);
    vector<double> j; double v;
    if (!ax.Value(x,v) || !ax.Jacobian(x,j)) return;
    if (kind==ScanAxis::Angle && (v<0.05 || v>3.141592653589793-0.05)) return;   // lineal: singular
    for (int i=0;i<n;i++) if (j[i]!=0.0) for (int l=0;l<n;l++) h[i*n+l]+=k*j[i]*j[l];
  };
  for (int a=0;a<na;a++) for (int b=a+1;b<na;b++) if (rho[a][b]>cut) add(ScanAxis::Distance,a,b,0,0,kr*std::max(1.0,rho[a][b]));
  for (int b=0;b<na;b++) for (int a=0;a<na;a++) for (int c=a+1;c<na;c++)
    if (a!=b && c!=b && rho[a][b]*rho[b][c]>cut) add(ScanAxis::Angle,a,b,c,0,kphi*rho[a][b]*rho[b][c]);
  for (int b=0;b<na;b++) for (int c=0;c<na;c++) if (b!=c && rho[b][c]>cut)
    for (int a=0;a<na;a++) if (a!=b && a!=c && rho[a][b]>cut)
      for (int d=0;d<na;d++) if (d!=a && d!=b && d!=c && (b<c) && rho[c][d]>cut && rho[a][b]*rho[b][c]*rho[c][d]>cut)
        add(ScanAxis::Dihedral,a,b,c,d,ktau*rho[a][b]*rho[b][c]*rho[c][d]);

  // Jacobi cíclico: H0 = V diag(w) V^T; H0^-1 con w >= piso
  vector<double> v(n*n,0.0);
  for (int i=0;i<n;i++) v[i*n+i]=1.0;
  for (int sweep=0;sweep<60;sweep++)
  {
    double off=0; for (int i=0;i<n;i++) for (int l=i+1;l<n;l++) off+=h[i*n+l]*h[i*n+l];
    if (off<1.0e-22) break;
    for (int p=0;p<n;p++) for (int q=p+1;q<n;q++)
    {
      const double apq=h[p*n+q]; if (std::fabs(apq)<1.0e-300) continue;
      const double theta=(h[q*n+q]-h[p*n+p])/(2.0*apq);
      const double t=(theta>=0?1.0:-1.0)/(std::fabs(theta)+std::sqrt(theta*theta+1.0));
      const double c=1.0/std::sqrt(t*t+1.0), s=t*c;
      for (int k=0;k<n;k++) { const double kp=h[k*n+p],kq=h[k*n+q]; h[k*n+p]=c*kp-s*kq; h[k*n+q]=s*kp+c*kq; }
      for (int k=0;k<n;k++) { const double pk=h[p*n+k],qk=h[q*n+k]; h[p*n+k]=c*pk-s*qk; h[q*n+k]=s*pk+c*qk; }
      for (int k=0;k<n;k++) { const double kp=v[k*n+p],kq=v[k*n+q]; v[k*n+p]=c*kp-s*kq; v[k*n+q]=s*kp+c*kq; }
    }
  }
  const double floor_value=0.01;
  inverse_hessian.assign(n*n,0.0);
  for (int m=0;m<n;m++)
  {
    const double w=std::max(h[m*n+m],floor_value);
    for (int i=0;i<n;i++) for (int l=0;l<n;l++) inverse_hessian[i*n+l]+=v[i*n+m]*v[l*n+m]/w;
  }
  model_active=true;
}

void OPT::UpdateQuasiNewton(const vector<double>& coordinates,
                            const vector<double>& current_gradient)
{
  const int n=(int)current_gradient.size();
  if (n==0) return;
  if ((int)inverse_hessian.size()!=n*n)
  {
    inverse_hessian.assign(n*n,0.0);
    for (int i=0;i<n;i++) inverse_hessian[i*n+i]=1.0;
  }
  if (!have_quasi_newton_reference ||
      previous_coordinates.size()!=coordinates.size() ||
      previous_gradient.size()!=current_gradient.size()) return;

  vector<double> s(n,0.0),y(n,0.0);
  double sy=0.0,ss=0.0,yy=0.0;
  for (int i=0;i<n;i++)
  {
    s[i]=coordinates[i]-previous_coordinates[i];
    y[i]=current_gradient[i]-previous_gradient[i];
    sy+=s[i]*y[i]; ss+=s[i]*s[i]; yy+=y[i]*y[i];
  }

  // Consume this reference exactly once.  A rejected line search must not
  // apply the same secant pair again on the following optimization cycle.
  have_quasi_newton_reference=false;
  previous_coordinates=coordinates;
  previous_gradient=current_gradient;

  const double curvature_floor=1.0e-10*std::sqrt(std::max(0.0,ss*yy));
  if (!(sy>curvature_floor) || !std::isfinite(sy))
  {
    // Skipping an indefinite/noisy pair preserves positive definiteness.
    return;
  }

  if (method=="LBFGS")
  {
    if ((int)lbfgs_s.size()>=lbfgs_max_history)
    {
      lbfgs_s.erase(lbfgs_s.begin());
      lbfgs_y.erase(lbfgs_y.begin());
      lbfgs_rho.erase(lbfgs_rho.begin());
    }
    lbfgs_s.push_back(s);
    lbfgs_y.push_back(y);
    lbfgs_rho.push_back(1.0/sy);
    quasi_newton_updates++;
    return;
  }

  vector<double> hy(n,0.0);
  for (int i=0;i<n;i++)
    for (int j=0;j<n;j++) hy[i]+=inverse_hessian[i*n+j]*y[j];
  double yhy=0.0;
  for (int i=0;i<n;i++) yhy+=y[i]*hy[i];
  const double ss_factor=(sy+yhy)/(sy*sy);
  for (int i=0;i<n;i++) for (int j=0;j<n;j++)
    inverse_hessian[i*n+j]+=ss_factor*s[i]*s[j]
      -(hy[i]*s[j]+s[i]*hy[j])/sy;
  quasi_newton_updates++;
}

void OPT::BuildDirection(const vector<double>& current_gradient,
                         vector<double>& direction)
{
  const int n=(int)current_gradient.size();
  direction.assign(n,0.0);
  if (method=="LBFGS" && !lbfgs_s.empty())
  {
    vector<double> q=current_gradient;
    vector<double> alpha(lbfgs_s.size(),0.0);
    for (int k=(int)lbfgs_s.size()-1;k>=0;k--)
    {
      for (int i=0;i<n;i++) alpha[k]+=lbfgs_s[k][i]*q[i];
      alpha[k]*=lbfgs_rho[k];
      for (int i=0;i<n;i++) q[i]-=alpha[k]*lbfgs_y[k][i];
    }
    const vector<double>& slast=lbfgs_s.back();
    const vector<double>& ylast=lbfgs_y.back();
    double sy=0.0,yy=0.0;
    for (int i=0;i<n;i++) { sy+=slast[i]*ylast[i]; yy+=ylast[i]*ylast[i]; }
    const double gamma=(yy>0.0 ? sy/yy : 1.0);
    vector<double> r=q;
    for (int i=0;i<n;i++) r[i]*=gamma;
    for (size_t k=0;k<lbfgs_s.size();k++)
    {
      double beta=0.0;
      for (int i=0;i<n;i++) beta+=lbfgs_y[k][i]*r[i];
      beta*=lbfgs_rho[k];
      for (int i=0;i<n;i++) r[i]+=lbfgs_s[k][i]*(alpha[k]-beta);
    }
    for (int i=0;i<n;i++) direction[i]=-r[i];
    return;
  }

  if ((int)inverse_hessian.size()!=n*n)
  {
    inverse_hessian.assign(n*n,0.0);
    for (int i=0;i<n;i++) inverse_hessian[i*n+i]=1.0;
  }
  for (int i=0;i<n;i++)
    for (int j=0;j<n;j++) direction[i]-=inverse_hessian[i*n+j]*current_gradient[j];
}

void OPT::BuildInternals(const vector<double>& x)
{
  vector<int> z; for (int a=0;a<sys->mol->Natom();a++) z.push_back(sys->mol->atom[a]->atomic_number);
  internals=std::make_shared<Internals>(z,x);
  internal_x0=x;
  prfo.follow=method=="PRFO"?std::max(0,follow_mode-1):-1;
}

// internas, Hessiano inicial y actualizacion con el par del paso anterior
bool OPT::PrepareRFO(const vector<double>& x,const vector<double>& gx,string& why)
{
  const bool ts=method=="PRFO";
  if (sys->mol->Natom()<2) { why="rfo_needs_two_atoms"; return false; }
  if (!internals || !internals->Valid(x))
  {
    BuildInternals(x);
    if (!internals->error.empty()) { why="internals: "+internals->error; return false; }
    internal_hessian.clear(); internal_x.clear();
    prfo.direction.clear();
    internal_trust=std::min(0.1,trust_max);
  }
  vector<double> g;
  internals->Gradient(x,gx,g);
  if (internal_hessian.empty())
  {
    const string model=hessian_model.empty()?(ts?"NUMERIC":"FISCHER"):hessian_model;
    if (model=="NUMERIC")
    {
      QMEngine engine(qm);
      Hessian numeric(&engine);
      EnergyGradient back;
      if (!numeric.Compute()) { why="numeric_hessian: "+numeric.failure; return false; }
      if (!engine.Evaluate(x,false,back)) { why="numeric_hessian_restore: "+back.failure; return false; }
      internals->Hessian(x,numeric.h,internal_hessian);
      cout<<"OPT: numeric initial Hessian, evaluations="<<numeric.evaluations<<endl;
    }
    else
    {
      const HessianModel kind=model=="LINDH"?HessianModel::Lindh:model=="BAKER"?HessianModel::Baker:
                              model=="UNITY"?HessianModel::Unity:HessianModel::Fischer;
      ModelHessian(kind,*internals,x,internal_hessian);
    }
    if (ts && !follow_direction.empty())
    {
      vector<double> shifted(x);
      double norm=0; for (double d:follow_direction) norm+=d*d;
      for (size_t i=0;i<x.size() && norm>0;i++) shifted[i]+=1.0e-3*follow_direction[i]/std::sqrt(norm);
      internals->Difference(shifted,x,prfo.direction);
    }
  }
  else if (!internal_x.empty())
  {
    vector<double> delta,gamma(g);
    internals->Difference(x,internal_x,delta);
    for (size_t i=0;i<g.size();i++) gamma[i]-=internal_g[i];
    const string update=hessian_update.empty()?(ts?"MSP":"BFGS"):hessian_update;
    if (update=="BFGS") UpdateBFGS(internal_hessian,delta,gamma);
    else UpdateMSP(internal_hessian,delta,gamma,update=="SR1");
  }
  internal_x=x; internal_g=g;
  return true;
}

bool OPT::RFOMove(const vector<double>& x,vector<double>& trial,double& predicted,string& why)
{
  PRFO next=prfo;
  vector<double> s;
  next.Step(internal_hessian,internal_g,internal_trust,s,predicted);
  double scale=1.0;
  if (!internals->Step(x,s,0.0,trial,scale)) { why="internal_step_failed"; return false; }
  predicted*=scale;
  prfo=next;
  cout<<"OPT: "<<method<<" trust="<<internal_trust<<" negative="<<prfo.negative;
  if (method=="PRFO") cout<<" followed_eigenvalue="<<prfo.followed_eigenvalue;
  cout<<endl;
  return true;
}

void OPT::WriteStepArtifacts(bool accepted,const string& reason)
{
  if (!gradient || !sys || !sys->mol) return;
  qm->results.CaptureGeometry(qm,accepted,reason);
  GeometryFrame& frame=qm->results.trajectory.back();
  frame.targets=constraints.targets;
  for(const ScanAxis& axis:constraints.axes) { double value=0; if(axis.Value(frame.xyz,value))frame.achieved.push_back(value); }
  ResultTable terms(qm,"opt_gradient_terms");
  terms << "cycle,term,required,implemented,evaluation,certified,norm\n";
  for(const auto& t:gradient->term_status) {
    terms << cycle << ',' << t.name << ',' << t.required << ',' << t.implemented << ",\"" << t.evaluation << "\"," << (t.certified?1:0) << ',';
    if(t.norm>=0 && t.implemented) terms << std::setprecision(16) << t.norm;   // blank: the term is not separable in the production vector
    terms << '\n';
  }
  terms.close();
  { // one frame per accepted geometry, rewritten whole so the file is valid if the job stops (Angstrom)
    ofstream xyz((output_base+"_opt_trajectory.xyz").c_str());
    bool seen_initial=false;   // a restart re-captures the initial geometry; keep the first
    for(const GeometryFrame& f:qm->results.trajectory) {
      if(!f.accepted) continue;
      if(f.reason=="initial_geometry"){ if(seen_initial) continue; seen_initial=true; }
      xyz<<f.xyz.size()/3<<"\nopt_cycle="<<f.cycle<<" scan_point="<<f.scan_point<<" energy_Eh="<<setprecision(14)<<f.energy<<"\n";
      for(size_t a=0;a<f.xyz.size()/3 && int(a)<sys->mol->Natom();a++)
        xyz<<ELEMENT_SYMBOL[sys->mol->atom[a]->atomic_number]<<' '<<setprecision(10)<<BohrToAngstrom(f.xyz[3*a])<<' '<<BohrToAngstrom(f.xyz[3*a+1])<<' '<<BohrToAngstrom(f.xyz[3*a+2])<<'\n';
    }
  }
  string checkpoint_error;
  bool ok=qm->results.WriteCSV(output_base,&checkpoint_error);
  const string hessian=output_base+"_opt_hessian.txt";
  if (constraints.axes.empty() && method!="LBFGS") ok=WriteHessian(hessian) && ok;
  else remove(hessian.c_str());   // el de una corrida anterior ya no corresponde
  ok=Checkpoint::Save(qm,(output_base+".agvchk").c_str(),&checkpoint_error) && ok;
  if(!ok) { stopped=true; last_reason="output_failure: "+checkpoint_error; cerr << last_reason << endl; }
}

void OPT::Move()
{
  int i,iatom;
  double shift,step;

  step = 0.0001; // FIXME: Small step for safety

  for (iatom=0;iatom<sys->mol->Natom();iatom++)
  {
    for (i=0;i<3;i++)
    {
      shift = -step*(*gradient->gradient[iatom])[i];
      sys->mol->atom[iatom]->Translate(shift,i);
    }
  }
}
