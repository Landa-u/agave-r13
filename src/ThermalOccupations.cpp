/*
This file is part of Agave software.

Finite-temperature electronic occupations and thermodynamic bookkeeping.
*/
#include <algorithm>
#include <cmath>
#include <limits>

#include <Global.h>
#include <Species.h>
#include <ThermalOccupations.h>

namespace
{
const double KB_HARTREE_PER_KELVIN=3.166811563e-6;
}

ThermalOccupations::ThermalOccupations(void)
{
  enabled=false;
  temperature=0.0;
  beta=std::numeric_limits<double>::infinity();
  ensemble=DISABLED;
  spin_constraint=FIXED_MAGNETIZATION;
  chemical_potential[0]=chemical_potential[1]=0.0;
  particle_error[0]=particle_error[1]=0.0;
  occupation_sum[0]=occupation_sum[1]=0.0;
  entropy[0]=entropy[1]=0.0;
  mu_tolerance=1.0e-10;
}

void ThermalOccupations::SetEnabled(bool value)
{
  enabled=value;
  if (!value) ensemble=DISABLED;
}

void ThermalOccupations::SetTemperature(double kelvin)
{
  temperature=std::max(0.0,kelvin);
  beta=(temperature>0.0) ? 1.0/(KB_HARTREE_PER_KELVIN*temperature)
                         : std::numeric_limits<double>::infinity();
}

void ThermalOccupations::SetEnsemble(Ensemble value)
{
  ensemble=value;
  enabled=(value!=DISABLED);
}

void ThermalOccupations::SetSpinConstraint(SpinConstraint value)
{ spin_constraint=value; }

void ThermalOccupations::SetChemicalPotential(double a,double b)
{ chemical_potential[0]=a; chemical_potential[1]=b; }

void ThermalOccupations::SetChemicalPotentialTolerance(double value)
{ if (value>0.0) mu_tolerance=value; }
double ThermalOccupations::ChemicalPotentialTolerance(void) const
{ return mu_tolerance; }

bool ThermalOccupations::Requested(void) const
{ return enabled && ensemble!=DISABLED; }

bool ThermalOccupations::Enabled(void) const
{
  // T=0 is a meaningful validation endpoint. At T=0 the FD distribution
  // is evaluated in its limiting step-function form rather than disabling Mermin.
  return Requested();
}

bool ThermalOccupations::StrictCanonicalAvailable(void) const { return false; }
double ThermalOccupations::Temperature(void) const { return temperature; }
double ThermalOccupations::Beta(void) const { return beta; }
ThermalOccupations::Ensemble ThermalOccupations::GetEnsemble(void) const { return ensemble; }
ThermalOccupations::SpinConstraint ThermalOccupations::GetSpinConstraint(void) const { return spin_constraint; }
double ThermalOccupations::ChemicalPotential(int spin) const
{ return (spin>=0 && spin<2) ? chemical_potential[spin] : 0.0; }
double ThermalOccupations::ParticleError(int spin) const
{ return (spin>=0 && spin<2) ? particle_error[spin] : 0.0; }
double ThermalOccupations::OccupationSumStored(int spin) const
{ return (spin>=0 && spin<2) ? occupation_sum[spin] : 0.0; }
double ThermalOccupations::Entropy(int spin) const
{ return (spin>=0 && spin<2) ? entropy[spin] : 0.0; }
double ThermalOccupations::TotalEntropy(void) const { return entropy[0]+entropy[1]; }
double ThermalOccupations::Magnetization(void) const { return occupation_sum[0]-occupation_sum[1]; }

bool ThermalOccupations::ParticleConstraintAppliesPerSpin(void) const
{ return ensemble==CANON_FD && spin_constraint==FIXED_MAGNETIZATION; }

bool ThermalOccupations::ParticleConstraintAppliesTotal(void) const
{ return ensemble==CANON_FD && spin_constraint==FREE_MAGNETIZATION; }

double ThermalOccupations::Fermi(double epsilon,double mu,double ibeta)
{
  if (!std::isfinite(ibeta))
  {
    if (epsilon<mu) return 1.0;
    if (epsilon>mu) return 0.0;
    return 0.5;
  }
  const double x=ibeta*(epsilon-mu);
  if (x>50.0) return 0.0;
  if (x<-50.0) return 1.0;
  return 1.0/(1.0+std::exp(x));
}

double ThermalOccupations::OccupationSum(const double *epsilon,int n,double mu,double ibeta)
{
  double sum=0.0;
  for (int i=0;i<n;i++) sum+=Fermi(epsilon[i],mu,ibeta);
  return sum;
}

bool ThermalOccupations::SolveChemicalPotential(const double *epsilon,int n,double target,
                                                 double ibeta,double tolerance,double *mu)
{
  if (!epsilon || !mu || n<1 || target<0.0 || target>double(n)) return false;

  // At T=0 choose a value inside the HOMO-LUMO interval for integer target.
  if (!std::isfinite(ibeta))
  {
    const int ni=int(std::floor(target+0.5));
    if (std::fabs(target-double(ni))>tolerance || ni<0 || ni>n) return false;
    if (ni==0) *mu=epsilon[0]-1.0;
    else if (ni==n) *mu=epsilon[n-1]+1.0;
    else *mu=0.5*(epsilon[ni-1]+epsilon[ni]);
    return true;
  }

  // la mu del ciclo anterior sirve mientras cumpla: la biseccion cambiaba de punto final entre ciclos y movia la energia ~5e-11
  if (std::isfinite(*mu) && std::fabs(OccupationSum(epsilon,n,*mu,ibeta)-target)<tolerance) return true;
  if (target<=tolerance) { *mu=epsilon[0]-100.0/std::max(ibeta,1.0); return true; }
  if (double(n)-target<=tolerance) { *mu=epsilon[n-1]+100.0/std::max(ibeta,1.0); return true; }

  const double thermal_span=80.0/std::max(ibeta,1.0e-16);
  double lo=epsilon[0]-std::max(10.0,thermal_span);
  double hi=epsilon[n-1]+std::max(10.0,thermal_span);
  double flo=OccupationSum(epsilon,n,lo,ibeta)-target;
  double fhi=OccupationSum(epsilon,n,hi,ibeta)-target;
  if (!(flo<=0.0 && fhi>=0.0)) return false;

  for (int iter=0;iter<256;iter++)
  {
    const double mid=0.5*(lo+hi);
    const double fm=OccupationSum(epsilon,n,mid,ibeta)-target;
    if (std::fabs(fm)<tolerance || std::fabs(hi-lo)<tolerance)
    { *mu=mid; return true; }
    if (fm>0.0) hi=mid; else lo=mid;
  }
  *mu=0.5*(lo+hi);
  return std::fabs(OccupationSum(epsilon,n,*mu,ibeta)-target)<10.0*tolerance;
}

bool ThermalOccupations::SolveCommonChemicalPotential(Species *sp,double target,double *mu) const
{
  if (!sp || !mu || sp->nspin<1) return false;
  int total_states=0;
  double emin=std::numeric_limits<double>::infinity();
  double emax=-std::numeric_limits<double>::infinity();
  for (int spin=0;spin<sp->nspin;spin++)
  {
    total_states+=sp->nmo[spin];
    if (sp->nmo[spin]>0)
    {
      emin=std::min(emin,sp->moe[spin][0]);
      emax=std::max(emax,sp->moe[spin][sp->nmo[spin]-1]);
    }
  }
  if (total_states<1 || target<0.0 || target>double(total_states)) return false;

  if (!std::isfinite(beta))
  {
    std::vector<double> levels;
    for (int spin=0;spin<sp->nspin;spin++)
      for (int i=0;i<sp->nmo[spin];i++) levels.push_back(sp->moe[spin][i]);
    std::sort(levels.begin(),levels.end());
    const int ni=int(std::floor(target+0.5));
    if (std::fabs(target-double(ni))>mu_tolerance) return false;
    if (ni==0) *mu=levels.front()-1.0;
    else if (ni==(int)levels.size()) *mu=levels.back()+1.0;
    else *mu=0.5*(levels[ni-1]+levels[ni]);
    return true;
  }

  if (std::isfinite(*mu))
  {
    double sum=0.0;
    for (int spin=0;spin<sp->nspin;spin++) sum+=OccupationSum(&sp->moe[spin][0],sp->nmo[spin],*mu,beta);
    if (std::fabs(sum-target)<mu_tolerance) return true;
  }
  const double thermal_span=80.0/std::max(beta,1.0e-16);
  double lo=emin-std::max(10.0,thermal_span);
  double hi=emax+std::max(10.0,thermal_span);
  for (int iter=0;iter<256;iter++)
  {
    const double mid=0.5*(lo+hi);
    double sum=0.0;
    for (int spin=0;spin<sp->nspin;spin++)
      sum+=OccupationSum(&sp->moe[spin][0],sp->nmo[spin],mid,beta);
    const double f=sum-target;
    if (std::fabs(f)<mu_tolerance || std::fabs(hi-lo)<mu_tolerance)
    { *mu=mid; return true; }
    if (f>0.0) hi=mid; else lo=mid;
  }
  *mu=0.5*(lo+hi);
  double sum=0.0;
  for (int spin=0;spin<sp->nspin;spin++) sum+=OccupationSum(&sp->moe[spin][0],sp->nmo[spin],*mu,beta);
  return std::fabs(sum-target)<10.0*mu_tolerance;
}

double ThermalOccupations::EntropyFromOccupations(Species *sp,int spin) const
{
  if (!sp || spin<0 || spin>=sp->nspin || temperature<=0.0) return 0.0;
  double dimensionless=0.0;
  for (int i=0;i<sp->nmo[spin];i++)
  {
    const double f=std::max(0.0,std::min(1.0,sp->oo[spin][i]));
    if (f>1.0e-15) dimensionless-=f*std::log(f);
    const double one=1.0-f;
    if (one>1.0e-15) dimensionless-=one*std::log(one);
  }
  return KB_HARTREE_PER_KELVIN*dimensionless;
}

bool ThermalOccupations::UpdateElectronicSpecies(Species *sp)
{
  if (!sp || sp->type!=ELECTRON || !Enabled() || !sp->basis) return true;
  if (ensemble==CANONICO) return false;

  if (ensemble==CANON_FD && spin_constraint==FREE_MAGNETIZATION)
  {
    const double target=sp->ParticleTarget(ALPHA)+sp->ParticleTarget(BETA);
    double mu=0.5*(chemical_potential[ALPHA]+chemical_potential[BETA]);
    if (sp->IsRestrictedSpin())
    {
      if (!SolveChemicalPotential(&sp->moe[ALPHA][0],sp->nmo[ALPHA],
                                  0.5*target,beta,mu_tolerance,&mu)) return false;
    }
    else if (!SolveCommonChemicalPotential(sp,target,&mu)) return false;
    chemical_potential[ALPHA]=chemical_potential[BETA]=mu;
  }
  else if (ensemble==MACROCANON && spin_constraint==FREE_MAGNETIZATION)
  {
    // Equilibrium spin reservoir: one common chemical potential.  The GUI/input
    // still stores two values; alpha is the common value and beta is mirrored.
    chemical_potential[BETA]=chemical_potential[ALPHA];
  }

  for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
  {
    const int n=sp->nmo[spin];
    if (n<1) return false;
    double mu=chemical_potential[spin];
    if (ensemble==CANON_FD && spin_constraint==FIXED_MAGNETIZATION)
    {
      if (!SolveChemicalPotential(&sp->moe[spin][0],n,sp->ParticleTarget(spin),beta,mu_tolerance,&mu))
        return false;
      chemical_potential[spin]=mu;
    }

    double sum=0.0;
    for (int i=0;i<n;i++)
    {
      sp->oo[spin][i]=Fermi(sp->moe[spin][i],mu,beta);
      sum+=sp->oo[spin][i];
    }
    for (int i=n;i<MAXSTO;i++) sp->oo[spin][i]=0.0;
    occupation_sum[spin]=sum;
    entropy[spin]=EntropyFromOccupations(sp,spin);
    particle_error[spin]=(ensemble==CANON_FD && spin_constraint==FIXED_MAGNETIZATION)
                         ? sum-sp->ParticleTarget(spin) : 0.0;
  }

  if (sp->IsRestrictedSpin())
  {
    chemical_potential[BETA]=chemical_potential[ALPHA];
    occupation_sum[BETA]=occupation_sum[ALPHA];
    entropy[BETA]=entropy[ALPHA];
    particle_error[BETA]=particle_error[ALPHA];
    sp->SynchronizeRestrictedSpin();
  }

  if (ensemble==CANON_FD && spin_constraint==FREE_MAGNETIZATION)
  {
    const double target=sp->ParticleTarget(ALPHA)+sp->ParticleTarget(BETA);
    const double total=sp->IsRestrictedSpin() ? 2.0*occupation_sum[ALPHA]
                                               : occupation_sum[ALPHA]+occupation_sum[BETA];
    // Store the total constraint error in alpha and zero in beta for compact reporting.
    particle_error[ALPHA]=total-target;
    particle_error[BETA]=0.0;
  }
  return true;
}
