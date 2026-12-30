/*
This file is part of Agave software.

Electronic RT-ADFT implementation.

The propagated density obeys, in an orthonormal representation,
    i dP/dt = [F[P(t),t],P(t)].
The first operational propagator is a self-consistent midpoint Magnus step:
    U = exp[-i F(t+dt/2) dt]
    P(t+dt)=U P(t) U^dagger.
The midpoint Fock matrix is obtained by predictor-corrector iteration from
0.5*(F(t)+F(t+dt)).  Only the electronic ADFT route is enabled in this
version; multicomponent real-time propagation is deliberately deferred.
*/
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <vector>

#include <ADFT.h>
#include <Global.h>
#include <Matrix.h>
#include <QM.h>
#include <RunArchive.h>
#include <RTADFT.h>
#include <SCF.h>
#include <Species.h>
#include <System.h>
#include <Units.h>

using namespace std;

RTADFT::RTADFT(QM *iqm)
{
  qm=iqm;
  sys=qm ? qm->sys : 0;
  energy=field_free_energy=field_coupling_energy=0.0;
  rtt=0.0;
  rtstep=AttosecondToAU(0.1);
  fock_tolerance=1.0e-8;
  energy_tolerance=1.0e-7;
  inner_max_iterations=50;
  rtcycle=0;
  last_inner_iterations=0;
  last_fock_error=last_energy_error=std::numeric_limits<double>::infinity();
  ready=false;
  last_inner_converged=false;
  field_type=FIELD_NONE;
  field_amplitude[0]=field_amplitude[1]=field_amplitude[2]=0.0;
  field[0]=field[1]=field[2]=0.0;
  initial_dipole[0]=initial_dipole[1]=initial_dipole[2]=0.0;
  gaussian_center_au=AttosecondToAU(10.0);
  gaussian_sigma_au=AttosecondToAU(2.0);
  gaussian_omega_au=0.1;
}

void RTADFT::SetTimeStepAttoseconds(double value)
{ if (value>0.0) rtstep=AttosecondToAU(value); }
void RTADFT::SetInnerMaxIterations(int value)
{ if (value>0) inner_max_iterations=value; }
void RTADFT::SetFockTolerance(double value)
{ if (value>0.0) fock_tolerance=value; }
void RTADFT::SetEnergyTolerance(double value)
{ if (value>0.0) energy_tolerance=value; }

void RTADFT::SetFieldNone(void)
{
  field_type=FIELD_NONE;
  field_amplitude[0]=field_amplitude[1]=field_amplitude[2]=0.0;
}

void RTADFT::SetFieldKick(double x,double y,double z)
{
  field_type=FIELD_KICK;
  field_amplitude[0]=x; field_amplitude[1]=y; field_amplitude[2]=z;
}

void RTADFT::SetFieldGaussian(double x,double y,double z,
                             double center_as,double sigma_as,double omega_au)
{
  field_type=FIELD_GAUSSIAN;
  field_amplitude[0]=x; field_amplitude[1]=y; field_amplitude[2]=z;
  gaussian_center_au=AttosecondToAU(std::max(0.0,center_as));
  gaussian_sigma_au=AttosecondToAU(std::max(1.0e-12,sigma_as));
  gaussian_omega_au=omega_au;
}

bool RTADFT::Setup()
{
  ready=false;
  if (!qm || !sys || !qm->adft || !qm->scf)
  {
    cerr << "RT-ADFT SETUP ERROR: ADFT/SCF state is incomplete." << endl;
    return false;
  }
  if (qm->scf->Fractional())
  {
    cerr << "RT-ADFT SETUP ERROR: smeared (fractional) occupations are not supported." << endl;
    return false;
  }
  if (!qm->scf->Converged())
  {
    cerr << "RT-ADFT SETUP ERROR: a certified stationary ADFT state is required." << endl;
    return false;
  }
  if (!sys->OnlyElectrons())
  {
    cerr << "RT-ADFT SETUP ERROR: this version implements electronic RT-ADFT only. "
         << "Quantum proton/other-species propagation is reserved for the next RT stage." << endl;
    return false;
  }

  const bool restart=qm->scf->propagated;
  double restored_energy=0.0;
  if (restart)   // volver a la densidad certificada del scf
  {
    RestoreReference();
    double zero[3]={0.0,0.0,0.0};
    restored_energy=qm->scf->BuildRTFock(zero);
    qm->scf->propagated=false;
  }

  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    if (!sp) return false;
    sp->EvaluateDipoleMatrices();
    if (!sp->PrepareForRT()) return false;
    sp->InitRT();
  }

  rtt=0.0;
  rtcycle=0;
  sign_changes=0;
  last_inner_iterations=0;
  last_fock_error=last_energy_error=std::numeric_limits<double>::infinity();
  last_inner_converged=false;
  field_free_energy=restart ? restored_energy : qm->scf->PhysicalEnergy();
  double dipole[3]={0.0,0.0,0.0};
  ComputeDipole(dipole);
  for (int i=0;i<3;i++) initial_dipole[i]=dipole[i];
  EvaluateField(0.0,field);
  if (field_type==FIELD_KICK)
    for (int i=0;i<3;i++) field[i]=field_amplitude[i];
  field_coupling_energy=-(field[0]*dipole[0]+field[1]*dipole[1]+field[2]*dipole[2]);
  energy=field_free_energy+field_coupling_energy;
  ready=true;

  cout << "RT-ADFT SETUP: electronic adiabatic ADFT, propagator=MAGNUS2-MIDPOINT"
       << " dt=" << TimeStepAttoseconds() << " as"
       << " inner_max=" << inner_max_iterations
       << " fock_tol=" << scientific << fock_tolerance
       << " energy_tol=" << energy_tolerance
       << " field=" << FieldTypeName() << endl;
  return true;
}

void RTADFT::StoreReference()
{
  for (Species *sp:sys->species)
    for (int spin=0;spin<sp->nspin && spin<2;spin++)
    {
      Matrix &p=*sp->P[spin];
      std::vector<double> &v=sp->rt_reference[spin];
      v.clear();
      for (int i=0;i<p.NRow();i++) for (int j=0;j<p.NCol();j++) v.push_back(p(i,j));
    }
}

void RTADFT::RestoreReference()
{
  for (Species *sp:sys->species)
    for (int spin=0;spin<sp->nspin && spin<2;spin++)
    {
      Matrix &p=*sp->P[spin];
      size_t n=0;
      for (int i=0;i<p.NRow();i++) for (int j=0;j<p.NCol();j++) p(i,j)=sp->rt_reference[spin][n++];
    }
}

void RTADFT::EvaluateField(double time_au,double *out) const
{
  out[0]=out[1]=out[2]=0.0;
  if (field_type==FIELD_NONE) return;
  if (field_type==FIELD_KICK)
  {
    // KICK is applied explicitly by Step() for the first real-time interval.
    // Outside that interval the external field is zero.
    return;
  }
  if (field_type==FIELD_GAUSSIAN)
  {
    const double dt=time_au-gaussian_center_au;
    const double env=std::exp(-0.5*(dt/gaussian_sigma_au)*(dt/gaussian_sigma_au));
    const double carrier=std::cos(gaussian_omega_au*dt);
    for (int i=0;i<3;i++) out[i]=field_amplitude[i]*env*carrier;
  }
}

void RTADFT::ComputeDipole(double *dipole) const
{
  if (!dipole) return;
  dipole[0]=dipole[1]=dipole[2]=0.0;
  if (sys) sys->Dipole(dipole);
}

double RTADFT::TotalParticleNumber(void) const
{
  double value=0.0;
  if (!sys) return value;
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    if (!sp) continue;
    for (int spin=0;spin<sp->nspin;spin++) value+=sp->ParticleNumber(spin);
  }
  return value;
}

double RTADFT::MaximumHermiticityError(void) const
{
  double value=0.0;
  if (!sys) return value;
  for (size_t is=0;is<sys->species.size();is++)
    for (int spin=0;spin<sys->species[is]->nspin;spin++)
      value=std::max(value,sys->species[is]->RTHermiticityError(spin));
  return value;
}

double RTADFT::MaximumIdempotencyError(void) const
{
  double value=0.0;
  if (!sys) return value;
  for (size_t is=0;is<sys->species.size();is++)
    for (int spin=0;spin<sys->species[is]->nspin;spin++)
      value=std::max(value,sys->species[is]->RTIdempotencyError(spin));
  return value;
}

double RTADFT::MaximumImaginaryTraceError(void) const
{
  double value=0.0;
  if (!sys) return value;
  for (size_t is=0;is<sys->species.size();is++)
    for (int spin=0;spin<sys->species[is]->nspin;spin++)
      value=std::max(value,sys->species[is]->RTImaginaryTraceError(spin));
  return value;
}

bool RTADFT::Step()
{
  if (!ready) return false;
  if (!qm->scf->propagated) StoreReference();
  qm->scf->propagated=true;

  const double t0=rtt;
  const double t1=rtt+rtstep;
  double field_start[3],field_end[3];
  EvaluateField(t0,field_start);
  EvaluateField(t1,field_end);
  if (field_type==FIELD_KICK && rtcycle==0)
    for (int i=0;i<3;i++) field_start[i]=field_end[i]=field_amplitude[i];

  // Rebuild F(t) from the accepted current density and the field at t.
  // BuildRTFock first evaluates the field-free energy and then adds the
  // length-gauge field to the propagation Fock matrix.
  field_free_energy=qm->scf->BuildRTFock(field_start);
  if (rtcycle==0) negative_reference=qm->adft->negative_points;
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    for (int spin=0;spin<sp->nspin;spin++)
    {
      sp->Fcur[spin]->Copy(sp->F[spin]);
      sp->Fmid[spin]->Copy(sp->Fcur[spin]);
    }
  }

  double previous_energy=std::numeric_limits<double>::infinity();
  last_inner_converged=false;
  last_fock_error=last_energy_error=std::numeric_limits<double>::infinity();
  last_inner_iterations=0;

  for (int iter=1;iter<=inner_max_iterations;iter++)
  {
    last_inner_iterations=iter;

    // Preserve the old midpoint matrices so the self-consistency error can
    // be measured without modifying the accepted density P(t).
    vector<Matrix*> old_mid;
    for (size_t is=0;is<sys->species.size();is++)
    {
      Species *sp=sys->species[is];
      for (int spin=0;spin<sp->nspin;spin++)
      {
        Matrix *m=new Matrix(sp->Fmid[spin]->NRow(),sp->Fmid[spin]->NCol());
        m->Copy(sp->Fmid[spin]);
        old_mid.push_back(m);
      }
    }

    // P(t+dt) = exp[-i F_mid dt] P(t) exp[+i F_mid dt].
    for (size_t is=0;is<sys->species.size();is++) sys->species[is]->PropagateRT(rtstep);
    for (size_t is=0;is<sys->species.size();is++) sys->species[is]->RTDensity();

    // Construct F[P(t+dt), E(t+dt)] and the field-free stationary energy
    // corresponding to the trial density.
    field_free_energy=qm->scf->BuildRTFock(field_end);
    for (size_t is=0;is<sys->species.size();is++)
    {
      Species *sp=sys->species[is];
      for (int spin=0;spin<sp->nspin;spin++) sp->Fnew[spin]->Copy(sp->F[spin]);
      sp->InterpolateRT();
    }

    double sumsq=0.0;
    long long count=0;
    size_t im=0;
    for (size_t is=0;is<sys->species.size();is++)
    {
      Species *sp=sys->species[is];
      for (int spin=0;spin<sp->nspin;spin++,im++)
      {
        Matrix *old=old_mid[im];
        const int nr=sp->Fmid[spin]->NRow(), nc=sp->Fmid[spin]->NCol();
        for (int i=0;i<nr;i++) for (int j=0;j<nc;j++)
        {
          const double d=(*sp->Fmid[spin])(i,j)-(*old)(i,j);
          sumsq+=d*d; count++;
        }
      }
    }
    for (size_t i=0;i<old_mid.size();i++) delete old_mid[i];
    last_fock_error=std::sqrt(sumsq/std::max(1LL,count));

    double dipole_trial[3]={0.0,0.0,0.0};
    ComputeDipole(dipole_trial);
    const double coupling=-(field_end[0]*dipole_trial[0]+field_end[1]*dipole_trial[1]+field_end[2]*dipole_trial[2]);
    const double trial_energy=field_free_energy+coupling;
    last_energy_error=std::isfinite(previous_energy) ? std::fabs(trial_energy-previous_energy)
                                                     : std::numeric_limits<double>::infinity();
    previous_energy=trial_energy;

    if (iter>=2 && last_fock_error<fock_tolerance && last_energy_error<energy_tolerance)
    {
      last_inner_converged=true;
      break;
    }
  }

  // Even when the inner iteration does not meet tolerance, leave the accepted
  // state unchanged and report failure.  This prevents a non-self-consistent
  // propagation point from contaminating subsequent time steps.
  if (!last_inner_converged)
  {
    // Restore the accepted density and all state-dependent ADFT/Fock quantities.
    for (size_t is=0;is<sys->species.size();is++) sys->species[is]->RestoreRTCurrentDensity();
    qm->scf->BuildRTFock(field_start);
    for (size_t is=0;is<sys->species.size();is++)
    {
      Species *sp=sys->species[is];
      for (int spin=0;spin<sp->nspin;spin++) sp->Fcur[spin]->Copy(sp->F[spin]);
    }
    cerr << "RT-ADFT STEP " << rtcycle+1 << " FAILED: midpoint predictor-corrector did not converge in "
         << inner_max_iterations << " iterations. fock_rms=" << scientific << last_fock_error
         << " dE=" << last_energy_error << endl;
    return false;
  }

  for (size_t is=0;is<sys->species.size();is++) sys->species[is]->SwitchRT();
  rtt=t1;
  rtcycle++;
  EvaluateField(rtt,field);
  if (field_type==FIELD_KICK) field[0]=field[1]=field[2]=0.0;
  double dipole[3]={0.0,0.0,0.0};
  ComputeDipole(dipole);
  field_coupling_energy=-(field[0]*dipole[0]+field[1]*dipole[1]+field[2]*dipole[2]);
  // Rebuild the accepted Fock matrix at t+dt so x/z and the reported
  // field-free energy correspond to the accepted propagated density.
  field_free_energy=qm->scf->BuildRTFock(field);
  energy=field_free_energy+field_coupling_energy;
  if (field_type==FIELD_KICK)
    sign_changes=std::max(sign_changes,std::llabs(qm->adft->negative_points-negative_reference));
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    for (int spin=0;spin<sp->nspin;spin++) sp->Fcur[spin]->Copy(sp->F[spin]);
  }

  cout << "RT STEP " << rtcycle
       << " time=" << fixed << setprecision(6) << AUToAttosecond(rtt) << " as"
       << " inner=" << last_inner_iterations
       << " Fmid_rms=" << scientific << last_fock_error
       << " dE_inner=" << last_energy_error
       << " E=" << setprecision(12) << energy
       << " N=" << TotalParticleNumber() << endl;
  qm->results.settings["rt_mode"]="RT-ADFT";
  qm->results.UpdateModel(qm);
  ResultTable trace(qm,"rtadft");
  trace << "step,time_au,time_as,inner_iterations,inner_converged,field_x,field_y,field_z,"
           "field_free_energy,field_coupling_energy,total_energy,particle_number,dipole_x,dipole_y,dipole_z,"
           "delta_dipole_x,delta_dipole_y,delta_dipole_z,fock_midpoint_rms,inner_energy_error,"
           "hermiticity_max,idempotency_max,imaginary_trace_max\n";
  trace << rtcycle << ',' << setprecision(16) << rtt << ',' << AUToAttosecond(rtt) << ','
        << last_inner_iterations << ',' << (last_inner_converged?1:0) << ','
        << field[0] << ',' << field[1] << ',' << field[2] << ','
        << field_free_energy << ',' << field_coupling_energy << ',' << energy << ','
        << TotalParticleNumber() << ',' << dipole[0] << ',' << dipole[1] << ',' << dipole[2] << ','
        << dipole[0]-initial_dipole[0] << ',' << dipole[1]-initial_dipole[1] << ','
        << dipole[2]-initial_dipole[2] << ',' << last_fock_error << ',' << last_energy_error << ','
        << MaximumHermiticityError() << ',' << MaximumIdempotencyError() << ','
        << MaximumImaginaryTraceError() << '\n';
  return true;
}

bool RTADFT::Run(int nsteps,const char *base)
{
  if (!ready || nsteps<1) return false;
  string prefix=(base && base[0]) ? string(base) : string("Agave");
  const string methodname=prefix+"_rtadft_method.txt";

  ofstream method(methodname.c_str());
  if (method.good())
  {
    method << "AGAVE ELECTRONIC RT-ADFT METHOD REPORT\n"
           << "===================================\n"
           << "Propagator              : " << PropagatorName() << "\n"
           << "Time step (as)          : " << TimeStepAttoseconds() << "\n"
           << "Requested steps         : " << nsteps << "\n"
           << "Inner max iterations    : " << inner_max_iterations << "\n"
           << "Midpoint Fock RMS tol   : " << scientific << fock_tolerance << "\n"
           << "Inner energy tol (Eh)   : " << energy_tolerance << "\n"
           << "External field          : " << FieldTypeName() << "\n"
           << "Initial dipole (a.u.)   : " << initial_dipole[0] << " "
           << initial_dipole[1] << " " << initial_dipole[2] << "\n"
           << "Adiabatic approximation : instantaneous ADFT functional evaluated at rho(t)\n"
           << "XC temperature/model    : stationary ADFT functional; no memory kernel\n"
           << "Species implemented     : electrons only\n"
           << "Equation                 : i dP/dt = [F[P(t),t],P(t)] in orthonormal representation\n"
           << "Step                     : P(t+dt)=exp(-i Fmid dt) P(t) exp(+i Fmid dt)\n";
  }

  bool all=true;
  for (int istep=0;istep<nsteps;istep++)
  {
    const bool ok=Step();
    if (!ok) { all=false; break; }
  }
  if (sign_changes>0)
  {
    ostringstream w;
    w << "WARNING: the kick changes the sign of the fitted density at " << sign_changes
      << " or more grid points; the response may not be linear. Repeat with kappa/2 and compare the peaks.";
    cout << w.str() << endl;
    method << w.str() << "\n";
  }
  qm->scf->SaveResults(prefix.c_str());
  cout << "RT-ADFT ARCHIVE: " << prefix << ".agvchk" << endl;
  cout << "RT-ADFT METHOD: " << methodname << endl;
  return all;
}

bool RTADFT::Ready(void) const { return ready; }
long long RTADFT::SignChanges(void) const { return sign_changes; }
bool RTADFT::LastInnerConverged(void) const { return last_inner_converged; }
void RTADFT::Dipole(double *value) const { ComputeDipole(value); }
double RTADFT::ParticleNumber(void) const { return TotalParticleNumber(); }
double RTADFT::InitialDipole(int i) const { return (i>=0 && i<3) ? initial_dipole[i] : 0.0; }
double RTADFT::Energy(void) const { return energy; }
double RTADFT::Field(int i) const { return (i>=0 && i<3) ? field[i] : 0.0; }
double RTADFT::TotalTime(void) const { return rtt; }
double RTADFT::TimeStepAttoseconds(void) const { return AUToAttosecond(rtstep); }
double RTADFT::FockTolerance(void) const { return fock_tolerance; }
double RTADFT::EnergyTolerance(void) const { return energy_tolerance; }
int RTADFT::InnerMaxIterations(void) const { return inner_max_iterations; }
int RTADFT::LastInnerIterations(void) const { return last_inner_iterations; }
double RTADFT::LastFockError(void) const { return last_fock_error; }
double RTADFT::LastEnergyError(void) const { return last_energy_error; }
double RTADFT::FieldFreeEnergy(void) const { return field_free_energy; }
double RTADFT::FieldCouplingEnergy(void) const { return field_coupling_energy; }
const char* RTADFT::FieldTypeName(void) const
{
  if (field_type==FIELD_KICK) return "KICK";
  if (field_type==FIELD_GAUSSIAN) return "GAUSSIAN";
  return "NONE";
}
const char* RTADFT::PropagatorName(void) const { return "MAGNUS2-MIDPOINT-PC"; }
