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
#include <stdlib.h>
#include <string.h>

#include <fstream>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <sstream>
#include <vector>
#include <limits>

#include <ADFT.h>
#include <Array.h>
#include <Atom.h>
#include <Basis.h>
#include <Checkpoint.h>
#include <CFunctional.h>
#include <Global.h>
#include <Math.h>
#include <Matrix.h>
#include <Criteria.h>
#include <MPPT.h>
#include <MulticomponentDIIS.h>
#include <PBC.h>
#include <QM.h>
#include <SCF.h>
#include <AgaveVersion.h>
#include <Species.h>
#include <Set.h>
#include <Structure.h>
#include <System.h>
#include <ThermalOccupations.h>
#include <Time.h>

using namespace std;

SCF::SCF(QM *iqm)
{
  qm=iqm;
  sys=qm->sys;
  rt=false;

  // Production convergence: energy plus the coupled commutator residual.
  // Density change is retained only as a broad safety guard.
  tolerance=1.0e-6;
  residual_tolerance=1.0e-5;
  fit_tolerance=1.0e-5;
  minmax_tolerance=1.0e-6;
  mermin_particle_tolerance=1.0e-6;
  density_tolerance=1.0e-1;
  mixing=0.30;
  active_mixing=mixing;
  max_cycles=500;
  convergence_streak_required=2;

  diis_enabled=true;
  fock_damping_enabled=true;
  diis_start=3;
  diis_size=8;
  diis_cooldown=0;
  diis_used=false;
  diis=new MulticomponentDIIS();
  thermal=new ThermalOccupations();

  screening_enabled=true;
  screening_tolerance=1.0e-12;
#ifdef AGAVE_OPENMP
  parallel_integrals=true;
#else
  parallel_integrals=false;
#endif
  proton_exact_exchange=true;
  strcpy(proton_exchange_model,"EXACT");
  strcpy(proton_correlation_model,"NONE");
  strcpy(reference_mode,"AUTO");

  ChangeMethod("Hartree-Fock");
  Setup(true);
}

SCF::~SCF()
{
  ClearWorkingFockHistory();
  delete diis;
  diis=0;
  delete thermal;
  thermal=0;
}

void SCF::Setup(bool iprint)
{
  ++qm->results.scf_run;
  propagated=false;
  for (Species *sp:sys->species) for (auto &r:sp->rt_reference) r.clear();
  for (Species *sp:sys->species) sp->excited=ExcitedStates();
  print=iprint;
  cycle=0;
  error=99999.0;
  energy=99999.0;
  entropy=0.0;
  free_energy=99999.0;
  grand_potential=99999.0;
  thermodynamic_potential=99999.0;
  thermodynamic_error=99999.0;
  density_error=99999.0;
  density_error_max=99999.0;
  residual_error=99999.0;
  residual_error_max=99999.0;
  residual_element_max=99999.0;
  previous_residual=99999.0;
  retry_config=USER; retry_next=retry_best=retry_loose=-1; retry_rerun=false;
  stag_best=99999.0; stag_cycle=0;
  mix_in.clear(); mix_res.clear(); density_gap=0.0;
  active_mixing=mixing;
  convergence_streak=0;
  stability_follows=0; stability_status.clear();
  ResetOrbitalQN();
  certification_mode=false;
  certified=false;
  diis_cooldown=0;
  diis_used=false;
  diis_event="none";
  roks_shift_cycle=0;
  positron_hold=false;
  checkpoint_timing_rows.clear();
  matrix_cache_cycle=-1;
  energy_pass=global_residual_pass=block_residual_pass=false;
  density_guard_pass=matrix_diagnostics_pass=adft_fit_pass=adft_minmax_pass=false;
  quartets_evaluated=0;
  quartets_screened=0;
  three_center_fit_triples=three_center_fock_triples=0;
  three_center_fit_integrals=three_center_fock_integrals=0;
  metric_shell_pairs=metric_integrals=proton_exchange_quartets=hf_coulomb_exchange_quartets=0;
  time_three_center_fock=time_proton_exchange=time_hf_four_center=0.0;
  failed=false;
  failure_reason[0]='\0';
  energy_history.clear();
  thermodynamic_history.clear(); entropy_history.clear();
  free_energy_history.clear(); grand_potential_history.clear();
  error_history.clear();
  density_history.clear();
  residual_history.clear();
  residual_max_history.clear();
  fit_history.clear();
  minmax_history.clear();
  ClearWorkingFockHistory();
  ConfigureDIIS();
  time_density=time_fitting=time_core=time_xc=0.0;
  time_two_particle=time_energy_checks=time_diagonalization=0.0;
  time_three_center_fock=time_proton_exchange=time_hf_four_center=0.0;
  time_reporting=time_total=0.0;
  time_diis=time_kinetic_energy=time_external_energy=0.0;
  time_diagonalization_species.clear();
}

void SCF::Guess()
{
  ConfigureSpinSymmetry();
  // H
  if (qm->pbc) qm->pbc->FockFromCore();
  else
    for (size_t ispec=0;ispec<sys->species.size();ispec++)
      sys->species[ispec]->FockFromCore();

    // C
  if (qm->pbc) qm->pbc->NewMOs();
  else
    for (size_t ispec=0;ispec<sys->species.size();ispec++)
      sys->species[ispec]->NewMOs();
  UpdateThermalOccupations();
  const bool bn=qm->adft && (strncasecmp(qm->epc_functional,"BN",2)==0 ||
                             strcasecmp(qm->epc_functional,"EPC-BN")==0);
  if (!qm->pbc && bn && sys->species.size()>1)
    for (size_t is=0;is<sys->species.size();is++)
      if (sys->species[is]->SinglePositron()) positron_hold=true;
}

// los electrones se relajan primero con el positron casi vacio
// solo dentro de un ciclo: al salir P y x son los de la ocupacion pedida
void SCF::ScalePositron(double f)
{
  for (size_t is=0;is<sys->species.size();is++) if (sys->species[is]->SinglePositron())
  {
    Species *sp=sys->species[is];
    for (int s=0;s<sp->nspin;s++)
    {
      if (sp->P[s]) sp->P[s]->Scale(f);
      if (sp->x[s]) sp->x[s]->Scale(f);
    }
  }
}

void SCF::ConfigureDIIS()
{
  if (diis) diis->Configure(DIISNow(),diis_start,diis_size,20.0,1.0e-12);
}

const char* SCF::RetryName() const
{
  const char* const name[NCONFIG]={"","LEVEL_SHIFT 0.2","SMEAR 0.001","SMEAR 0.001 + LEVEL_SHIFT 0.2",
                                   "DENSITY MIXING","DIIS OFF","MIXING 0.1"};
  return name[retry_config];
}

double SCF::SmearNow() const
{
  if (MerminEnabled()) return 0.0;
  return (retry_config==SMEAR || retry_config==SMEAR_SHIFT) && smear_width<=0.0 ? 0.001 : smear_width;
}

double SCF::ShiftNow() const
{
  return retry_config==SHIFT || retry_config==SMEAR_SHIFT ? std::max(0.2,level_shift) : level_shift;
}

bool SCF::Fractional() const
{
  for (size_t i=0;sys && i<sys->species.size();i++)
    if (sys->species[i]->smeared) return true;
  return false;
}

void SCF::PrintSmearing(ostream& out) const
{
  if (!Fractional()) return;
  out << "SCF SMEARING: ";
  if (SmearNow()>0.0)   // un checkpoint no guarda la ventana
    out << "window " << std::defaultfloat << SmearNow() << " Eh around the HOMO; ";
  out << "fractional occupations (per spin orbital):\n";
  for (size_t i=0;i<sys->species.size();i++)
  {
    Species *sp=sys->species[i];
    if (!sp->smeared) continue;
    for (int s=0;s<sp->ActiveSpinBlocks();s++)
      for (int p=0;p<sp->nmo[s];p++)
        if (sp->oo[s][p]>1.0e-6 && sp->oo[s][p]<1.0-1.0e-6)
          out << "  " << (sp->IsRestrictedSpin()?"alpha=beta":(s==ALPHA?"alpha":"beta")) << " MO " << p+1
              << " occupation " << std::fixed << std::setprecision(4) << sp->oo[s][p]
              << " energy " << std::setprecision(6) << sp->moe[s][p] << " Eh\n";
  }
}

// mermin frio con orbitales degenerados a medias: puede no ser el minimo
std::string SCF::HalfFilledWarning() const
{
  if (!certified || !MerminEnabled() || qm->pbc || thermal->Temperature()>300.0) return "";
  for (size_t i=0;i<sys->species.size();i++)
  {
    Species *sp=sys->species[i];
    if (sp->type!=ELECTRON) continue;
    for (int s=0;s<sp->ActiveSpinBlocks();s++)
      for (int p=0;p+1<sp->nmo[s];p++)
      {
        const double a=sp->oo[s][p],b=sp->oo[s][p+1];
        if (std::min(a,b)<0.05 || std::max(a,b)>0.95 || ABS(sp->moe[s][p]-sp->moe[s][p+1])>1.0e-3) continue;
        std::ostringstream out;
        out << "SCF WARNING: near-degenerate orbitals " << p+1 << " and " << p+2 << " (spin " << s
            << ") are partly filled; a lower state may exist. Repeat with LEVEL_SHIFT 0.2 or DIIS OFF\n";
        return out.str();
      }
  }
  return "";
}

// con desplazamiento el scf puede parar con un virtual bajo un ocupado
std::string SCF::AufbauWarning() const
{
  std::ostringstream out;
  if (!certified || MerminEnabled() || qm->pbc || (ShiftNow()<=0.0 && !QuasiNewtonActive())) return "";
  for (size_t i=0;i<sys->species.size();i++)
  {
    Species *sp=sys->species[i];
    if (sp->type!=ELECTRON || sp->IsROKS()) continue;
    for (int s=0;s<sp->ActiveSpinBlocks();s++)
    {
      double top=-1.0e30,bottom=1.0e30;
      for (int p=0;p<sp->nmo[s];p++)
        if (sp->oo[s][p]>0.5) top=std::max(top,sp->moe[s][p]);
        else bottom=std::min(bottom,sp->moe[s][p]);
      if (top<=bottom+1.0e-5) continue;
      out << "SCF WARNING: non-aufbau solution (spin " << s << ": occupied " << top
          << " above virtual " << bottom << " Eh); a lower state may exist\n";
    }
  }
  return out.str();
}

vector<double> SCF::ElectronDensity() const
{
  vector<double> v;
  for (size_t i=0;i<sys->species.size();i++)
  {
    Species *sp=sys->species[i];
    if (sp->type!=ELECTRON) continue;
    const int n=sp->basis->nco;
    for (int s=0;s<sp->ActiveSpinBlocks();s++)
      for (int m=0;m<n;m++) for (int k=0;k<n;k++) v.push_back((*sp->P[s])(m,k));
  }
  return v;
}

// pulay sobre P: con niveles degenerados el diis de F no ve las ocupaciones
void SCF::MixDensity(const vector<double>& in)
{
  const vector<double> out=ElectronDensity();
  if (out.size()!=in.size()) return;
  vector<double> res(in.size());
  for (size_t k=0;k<in.size();k++) res[k]=out[k]-in[k];
  mix_in.push_back(in); mix_res.push_back(res);
  if (mix_in.size()>8) { mix_in.erase(mix_in.begin()); mix_res.erase(mix_res.begin()); }
  // min |suma c r| con suma c = 1
  const int m=(int)mix_in.size(),d=m+1;
  vector<double> a(size_t(d)*d,0.0),c(d,0.0);
  for (int i=0;i<m;i++)
  {
    for (int j=0;j<m;j++)
      for (size_t k=0;k<res.size();k++) a[i*d+j]+=mix_res[i][k]*mix_res[j][k];
    a[i*d+i]*=1.0+1.0e-8;
    a[i*d+m]=a[m*d+i]=1.0;
  }
  c[m]=1.0;
  double big=0.0;
  for (int i=0;i<m;i++) big=std::max(big,a[i*d+i]);
  for (int i=0;i<m && big>0.0;i++) for (int j=0;j<m;j++) a[i*d+j]/=big;
  bool solved=true;
  for (int p=0;p<d && solved;p++)
  {
    int top=p;
    for (int i=p+1;i<d;i++) if (std::fabs(a[i*d+p])>std::fabs(a[top*d+p])) top=i;
    if (std::fabs(a[top*d+p])<1.0e-14) { solved=false; break; }
    for (int j=0;j<d;j++) std::swap(a[p*d+j],a[top*d+j]);
    std::swap(c[p],c[top]);
    for (int i=0;i<d;i++)
    {
      if (i==p) continue;
      const double f=a[i*d+p]/a[p*d+p];
      for (int j=p;j<d;j++) a[i*d+j]-=f*a[p*d+j];
      c[i]-=f*c[p];
    }
  }
  double size=0.0;
  for (int i=0;i<m && solved;i++) { c[i]/=a[i*d+i]; size+=std::fabs(c[i]); }
  if (!solved || !(size<20.0))   // extrapolacion mala: empezar de nuevo
  {
    mix_in.assign(1,in); mix_res.assign(1,res);
    c.assign(1,1.0);
  }
  vector<double> next(in.size(),0.0);
  for (size_t i=0;i<mix_in.size();i++)
    for (size_t k=0;k<next.size();k++) next[k]+=c[i]*(mix_in[i][k]+0.2*mix_res[i][k]);
  size_t q=0;
  for (size_t i=0;i<sys->species.size();i++)
  {
    Species *sp=sys->species[i];
    if (sp->type!=ELECTRON) continue;
    const int n=sp->basis->nco;
    for (int s=0;s<sp->ActiveSpinBlocks();s++)
      for (int k=0;k<n;k++) for (int j=0;j<n;j++) (*sp->P[s])(k,j)=next[q++];
    sp->SynchronizeRestrictedSpin();
  }
}

// fermi (mermin) o ventana (smear) sobre los niveles nuevos
bool SCF::NewOccupations()
{
  if (!UpdateThermalOccupations()) return false;
  const double width=SmearNow();
  for (size_t i=0;width>0.0 && i<sys->species.size();i++)
  {
    Species *sp=sys->species[i];
    if (sp->type!=ELECTRON) continue;
    for (int s=0;s<sp->ActiveSpinBlocks();s++) sp->SmearOccupations(s,width);
    sp->SynchronizeRestrictedSpin();
    sp->DetectSmeared();
  }
  return true;
}

// tras un intento: probar otra opcion, repetir la de menor Phi o fallar
void SCF::Retry()
{
  const double phi=thermodynamic_potential;
  bool rejected=false;
  // el shift del rescate no certifica un estado no aufbau
  if (certified && retry_config && level_shift<=0.0 && !AufbauWarning().empty())
  {
    cout << "SCF RETRY: " << RetryName() << " gave a non-aufbau state, rejected" << endl;
    certified=false; rejected=true;
  }
  // un tope bajo de ciclos pide no rescatar
  if (rescue && !rt && !retry_rerun && max_cycles>=100)
  {
    if (certified && (retry_best<0 || phi<retry_phi-1.0e-6))
    { retry_best=retry_config; retry_phi=phi; }
    if (retry_config==USER && !certified) retry_user_phi=phi;
    if (!certified && !rejected && (retry_loose<0 || phi<retry_loose_phi-1.0e-6))
    { retry_loose=retry_config; retry_loose_phi=phi; }
    // solo las que cambian algo respecto a lo que pidio el usuario
    bool integer=!qm->pbc;   // sin roks ni fraccion pedida: admite smear y shift
    for (size_t i=0;i<sys->species.size();i++)
    {
      Species *sp=sys->species[i];
      if (sp->type==ELECTRON && (sp->IsROKS() || sp->frac[ALPHA]>0.0 || sp->frac[BETA]>0.0)) integer=false;
    }
    const bool thermal_run=MerminEnabled();
    const bool fraction=!thermal_run && integer && smear_width<=0.0;
    const bool useful[NCONFIG]={false,
      !thermal_run && integer && level_shift<0.2,
      fraction,
      fraction && level_shift<0.2,
      thermal_run,
      thermal_run && diis_enabled,
      thermal_run && fock_damping_enabled && mixing>0.1};
    // un shift aufbau basta; smear certificado no necesita ademas el shift
    const bool enough=certified && ((retry_config==SHIFT && AufbauWarning().empty()) || retry_config==SMEAR);
    for (int k=retry_config+1;k<NCONFIG && retry_next<0 && !enough;k++) if (useful[k]) retry_next=k;
    if (retry_next<0 && retry_best>=0 && !(certified && phi<=retry_phi+1.0e-6))
    { retry_next=retry_best; retry_rerun=true; }
    // nada certifico: el estado final es el de menor Phi
    // solo si baja de verdad (1e-3) respecto al del usuario
    const int last=retry_loose>=0 && retry_loose_phi<retry_user_phi-1.0e-3 ? retry_loose : USER;
    if (retry_next<0 && !certified && retry_config!=last)
    { retry_next=last; retry_rerun=true; }
  }
  if (retry_next>=0)
  {
    cout << "SCF RETRY: " << (retry_config?RetryName():"user options")
         << (certified?" certified, ":" not certified, ") << PotentialSymbol() << "="
         << fixed << setprecision(12) << phi << endl;
    certified=failed=false;
    convergence_streak=0;
    failure_reason[0]='\0';
    return;
  }
  if (!certified && !failed)
  {
    failed=true;
    strcpy(failure_reason,cycle<max_cycles?"SCF stagnated: residual stopped decreasing":"Maximum number of SCF cycles reached");
  }
  if (retry_config)
    cout << "SCF RETRY: " << (certified?"certified with ":"not certified with ")
         << RetryName() << ", " << PotentialSymbol() << "=" << fixed << setprecision(12) << phi
         << " (user options unchanged)" << endl;
  else if (retry_rerun)
    cout << "SCF RETRY: no configuration certified; final state is that of the user options" << endl;
}

// misma guess que el primer intento, con una opcion cambiada
void SCF::Restart(int config)
{
  const int best=retry_best,loose=retry_loose;   // Setup los borra
  const double phi=retry_phi;
  const bool rerun=retry_rerun;
  qm->results.CompactRun(qm->results.scf_run);   // el intento que se abandona
  Setup(print);
  retry_config=config; retry_best=best; retry_loose=loose; retry_phi=phi; retry_rerun=rerun;
  ConfigureDIIS();
  active_mixing=MixingNow();
  cout << "SCF RETRY: restarting with " << (config?RetryName():"user options") << endl;
  // ocupaciones y fock reales de roks cambiarian la guess
  for (Species* s:sys->species) { s->ForgetTrueFock(); s->IntegerOccupations(); }
  Guess();
}

// fock fisico de todas las especies desde las densidades actuales
void SCF::BuildFock()
{
  Time section;
  for (size_t ispec=0;ispec<sys->species.size();ispec++)
  {
    sys->species[ispec]->three_center_fit_shell_triples=0;
    sys->species[ispec]->three_center_fit_integrals=0;
    sys->species[ispec]->three_center_fock_shell_triples=0;
    sys->species[ispec]->three_center_fock_integrals=0;
  }

  vector<double> old_charge_fit;
  if (!qm->pbc && qm->adft)
  {
    old_charge_fit=qm->adft->GlobalChargeCoefficients();
    for (size_t ispec=0;ispec<sys->species.size();ispec++)
      sys->species[ispec]->EvaluateFittingCoefficients();
    qm->adft->EvaluateMinMaxDiagnostics(old_charge_fit);
  }
  time_fitting=section.Seconds();
  for (size_t ispec=0;ispec<sys->species.size();ispec++)
  {
    three_center_fit_triples+=sys->species[ispec]->three_center_fit_shell_triples;
    three_center_fit_integrals+=sys->species[ispec]->three_center_fit_integrals;
  }
  metric_shell_pairs=sys->metric_shell_pairs_evaluated;
  metric_integrals=sys->metric_integrals_evaluated;
  section.Start();

  if (qm->pbc) qm->pbc->FockFromCore();
  else
    for (size_t ispec=0;ispec<sys->species.size();ispec++)
      sys->species[ispec]->FockFromCore();
  time_core=section.Seconds(); section.Start();

  if (!qm->pbc && qm->adft) qm->adft->PotentialAndEnergy();
  time_xc=section.Seconds(); section.Start();

  if (!qm->pbc)
    for (size_t ispec=0;ispec<sys->species.size();ispec++)
    {
      Species *sp=sys->species[ispec];
      if (qm->adft)
      {
        // ADFT Coulomb uses only three-centre integrals. Clear the legacy
        // four-centre counters before the fitted-Fock path so that any
        // reported quartets come exclusively from exact proton exchange.
        sp->integral_quartets_evaluated=0;
        sp->integral_quartets_screened=0;
        Time t3;
        sp->TwoParticleMatrixDF(false);
        time_three_center_fock+=t3.Seconds();
        three_center_fock_triples+=sp->three_center_fock_shell_triples;
        three_center_fock_integrals+=sp->three_center_fock_integrals;
        // Four-centre work in local ADFT is restricted to exact proton exchange.
        if (proton_exact_exchange && sp->CoulombFactor(sp)!=0.0 &&
            (sp->type==PROTON || sp->type==HYDROGEN))
        {
          Time tx;
          sp->ExactExchangeMatrix(screening_enabled ? screening_tolerance : 0.0,
                                  parallel_integrals);
          time_proton_exchange+=tx.Seconds();
          proton_exchange_quartets+=sp->integral_quartets_evaluated;
        }
      }
      else
      {
        Time thf;
        if (strcasecmp(method,"Hartree-None")==0)
          sp->TwoParticleMatrix(false,screening_enabled ? screening_tolerance : 0.0,
                                parallel_integrals);
        else
          sp->TwoParticleMatrix(true,screening_enabled ? screening_tolerance : 0.0,
                                parallel_integrals);
        time_hf_four_center+=thf.Seconds();
        hf_coulomb_exchange_quartets+=sp->integral_quartets_evaluated;
      }
      quartets_evaluated+=sp->integral_quartets_evaluated;
      quartets_screened+=sp->integral_quartets_screened;
    }
  time_two_particle=section.Seconds();
}

void SCF::Step()
{
  if (!qm || !sys || !qm->setup || sys->species.empty() || failed) return;
  if (retry_next>=0) Restart(retry_next);
  // con mermin, lejos de converger, refinar lleva a puntos silla
  sys->g_refine=!MerminEnabled() || previous_residual<1.0e-5;
  if (SmearNow()>0.0)
    for (Species* s:sys->species)
      if (s->type==ELECTRON && (s->IsROKS() || s->frac[ALPHA]>0.0 || s->frac[BETA]>0.0))
      { failed=true; strcpy(failure_reason,"SMEAR needs REFERENCE R or U and integer particle numbers"); cout << "SCF FAILED: " << failure_reason << endl; return; }

  // Ensemble and spin controls may be changed after the initial core guess
  // (notably by the GUI).  Select the independent blocks before building the
  // first density and refresh finite-temperature occupations accordingly.
  ConfigureSpinSymmetry();
  // roks+mermin: orbitales compartidos, mu por espin; con magnetizacion libre ambos espines se igualan y no hay capa abierta
  if (MerminEnabled() && thermal->GetSpinConstraint()==ThermalOccupations::FREE_MAGNETIZATION)
    for (size_t i=0;i<sys->species.size();i++)
      if (sys->species[i]->type==ELECTRON && sys->species[i]->IsROKS() && sys->species[i]->npart[ALPHA]!=sys->species[i]->npart[BETA])
      { failed=true; strcpy(failure_reason,"ROKS with Mermin requires FIXED magnetization"); cout << "SCF FAILED: " << failure_reason << endl; return; }
  if (!UpdateThermalOccupations())
  {
    failed=true;
    strcpy(failure_reason,"Unable to initialize Mermin occupations");
    return;
  }

  if (cycle==0 && smear_width>0.0 && MerminEnabled())
    cout << "SCF WARNING: SMEAR is ignored with Mermin (Fermi-Dirac occupations)" << endl;

  Time total,section;
  cycle++;
  diis_used=false;
  diis_event="none";
  quartets_evaluated=0;
  quartets_screened=0;
  three_center_fit_triples=three_center_fock_triples=0;
  three_center_fit_integrals=three_center_fock_integrals=0;
  metric_shell_pairs=metric_integrals=proton_exchange_quartets=hf_coulomb_exchange_quartets=0;
  // Per-cycle timers.  Previously these three counters accumulated over the
  // whole run while total_seconds was per-cycle, yielding impossible timing
  // percentages for medium multicomponent systems.
  time_three_center_fock=time_proton_exchange=time_hf_four_center=0.0;
  time_diis=time_kinetic_energy=time_external_energy=0.0;
  time_diagonalization_species.assign(sys->species.size(),0.0);

  // Densities are always rebuilt from occupied orbitals without density
  // damping.  This preserves Tr(P S)=N and P S P=P at every ordinary SCF
  // iteration.  Stabilisation is applied later to the Fock matrix used for
  // diagonalisation, not to the physical density used for energies/residuals.
  density_error=0.0;
  density_error_max=0.0;
  if (rt)
  {
    for (size_t ispec=0;ispec<sys->species.size();ispec++)
      sys->species[ispec]->RTDensity();
  }
  else if (qm->pbc)
  {
    qm->pbc->NewDensity(1.0);
  }
  else
  {
    const bool mix=DampedDensity() && cycle>1 && !QuasiNewtonActive();
    const vector<double> in=mix ? ElectronDensity() : vector<double>();
    density_gap=0.0;
    for (size_t ispec=0;ispec<sys->species.size();ispec++)
    {
      Species *sp=sys->species[ispec];
      sp->NewDensity(1.0);
      for (int ispin=0;ispin<sp->ActiveSpinBlocks();ispin++)
      {
        density_error=MAX(density_error,sp->density_change[ispin]);
        density_error_max=MAX(density_error_max,sp->density_change_max[ispin]);
        if (sp->type==ELECTRON) density_gap=MAX(density_gap,sp->density_change[ispin]);
      }
    }
    if (mix) MixDensity(in);
  }
  time_density=section.Seconds(); section.Start();
  if (cycle==1 && qm->results.initial_state.empty()) { string e; Checkpoint::CaptureInitial(qm,&e); }   // densidad de la guess, antes de iterar
  const bool hold=positron_hold;
  if (hold) ScalePositron(1.0/1048576.0);

  BuildFock();
  section.Start();

  // roks: nivel 0.2 solo si no converge (antes fija estados excitados)
  // ROKS/ROHF: la energia sale de los Fock reales; despues F pasa a ser el Fock efectivo (DIIS, residuo y diagonalizacion lo usan)
  bool roks_active=false; double roks_energy=0.0;
  for (size_t ispec=0;ispec<sys->species.size();ispec++) if (sys->species[ispec]->IsROKS()) roks_active=true;
  if (roks_active)
  {
    roks_energy=Energy();
    const double shift=std::max(ShiftNow(),cycle>60 && !(thermal && thermal->Enabled()) ? 0.2 : 0.0);
    if (shift>0.0 && !roks_shift_cycle) roks_shift_cycle=cycle;
    for (size_t ispec=0;ispec<sys->species.size();ispec++)
      if (sys->species[ispec]->IsROKS() && !sys->species[ispec]->BuildROKSFock(shift))
      { failed=true; strcpy(failure_reason,"ROKS requires alpha >= beta electrons"); }
  }

  // Physical residuals are evaluated before DIIS/Fock damping modifies the
  // matrix used only for the next diagonalisation.
  {
    Time diis_timer;
    residual_error=(!qm->pbc && diis && !QuasiNewtonActive()) ? diis->Push(sys,cycle)
                                      : MulticomponentDIIS::GlobalResidualRMS(sys);
    time_diis+=diis_timer.Seconds();
  }
  residual_error_max=MaximumBlockResidualRMS();
  residual_element_max=MaximumElementCommutator();
  const bool release=positron_hold && (residual_error<1.0e-3 || cycle>=15);

  const double previous_energy=energy;
  const double previous_thermodynamic=thermodynamic_potential;
  energy=roks_active ? roks_energy : Energy();
  error=(cycle==1 ? 99999.0 : previous_energy-energy);
  // M3: the variational scalar is ensemble dependent.  Entropy is stored in
  // Hartree/K, so T*S is directly in Hartree.  Dirac-VWN remains explicitly
  // the zero-temperature XC approximation in this first thermal implementation.
  entropy=(thermal && thermal->Enabled()) ? thermal->TotalEntropy() : 0.0;
  free_energy=energy-((thermal && thermal->Enabled()) ? thermal->Temperature()*entropy : 0.0);
  grand_potential=free_energy;
  if (thermal && thermal->Enabled() && thermal->GetEnsemble()==ThermalOccupations::MACROCANON)
  {
    for (size_t is=0;is<sys->species.size();is++)
    {
      Species *sp=sys->species[is];
      if (!sp || sp->type!=ELECTRON) continue;
      for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
        grand_potential-=sp->SpinWeight(spin)*thermal->ChemicalPotential(spin)*
                         sp->ParticleNumber(spin);
    }
  }
  if (thermal && thermal->Enabled() && thermal->GetEnsemble()==ThermalOccupations::MACROCANON)
    thermodynamic_potential=grand_potential;
  else if (thermal && thermal->Enabled())
    thermodynamic_potential=free_energy;
  else
    thermodynamic_potential=energy;
  thermodynamic_error=(cycle==1 ? 99999.0 : previous_thermodynamic-thermodynamic_potential);
  if (!std::isfinite(energy) || !std::isfinite(residual_error) ||
      !std::isfinite(residual_error_max))
  {
    failed=true;
    strcpy(failure_reason,"Non-finite SCF energy or residual");
  }
  for (size_t ispec=0;ispec<sys->species.size() && !failed;ispec++)
    if (!sys->species[ispec]->MatricesFinite())
    {
      failed=true;
      strcpy(failure_reason,"Non-finite or missing SCF matrix");
    }

  const bool bad_step=(cycle>2 && std::isfinite(previous_thermodynamic) &&
                       (thermodynamic_potential>previous_thermodynamic+1.0e-4 ||
                        residual_error>2.5*previous_residual));
  if (bad_step && DIISNow() && diis)
  {
    diis->Reset();
    diis_event="reset-bad-step";
    diis_cooldown=2;
    active_mixing=std::max(std::min(0.05,MixingNow()),0.5*active_mixing);   // el piso no sube lo pedido
  }
  else if (diis_cooldown>0)
  {
    diis_cooldown--;
  }
  else if (cycle>2 && thermodynamic_error>0.0 && residual_error<=previous_residual)
  {
    active_mixing=std::min(MixingNow(),active_mixing*1.10+0.01);
  }

  energy_pass=(cycle>2 && ABS(thermodynamic_error)<tolerance);
  global_residual_pass=(residual_error<residual_tolerance);
  if (residual_error<0.9*stag_best) { stag_best=residual_error; stag_cycle=cycle; }
  block_residual_pass=(residual_error_max<residual_tolerance);
  density_guard_pass=(density_error<density_tolerance);
  adft_fit_pass=(!qm->adft || (qm->adft->fitting_residual_rms<fit_tolerance && sys->g_solve_error<G_SOLVE_LIMIT));
  if (!failed && qm->adft && !(sys->g_solve_error<G_SOLVE_LIMIT))   // no mejora con mas ciclos
  {
    failed=true;
    snprintf(failure_reason,sizeof failure_reason,"Density fitting solve is not reliable: relative correction %.1e > %.0e (raise AUX_METRIC_THRESHOLD or change the auxiliary basis)",sys->g_solve_error,G_SOLVE_LIMIT);
  }
  adft_minmax_pass=(!qm->adft || (qm->adft->minmax_gap>=-1.0e-10 &&
                                  qm->adft->minmax_gap<minmax_tolerance));
  const bool scalar_pass=(energy_pass && global_residual_pass &&
                          block_residual_pass && density_guard_pass &&
                          adft_fit_pass && adft_minmax_pass &&
                          (!DampedDensity() || density_gap<1.0e-5));
  matrix_diagnostics_pass=FinalMatrixDiagnosticsPass();
  if(matrix_per_cycle){double o,i,s;MatrixErrors(o,i,s);}
  const bool matrix_pass=scalar_pass && matrix_diagnostics_pass;

  convergence_streak=matrix_pass ? convergence_streak+1 : 0;
  certified=(convergence_streak>=convergence_streak_required);
  certification_mode=matrix_pass && !certified;

  // Extrapolate one coupled multicomponent Fock only when the current
  // physical state has not already passed all convergence checks.  If DIIS
  // is unavailable/unsafe, damp the Fock matrix against the previous working
  // Fock.  In both cases P remains an undamped occupied-orbital projector.
  if (!failed && !certified)
  {
    if (!matrix_pass &&
        !qm->pbc && DIISNow() && diis_cooldown==0 && diis)
    {
      vector<double> coeff;
      Time diis_timer;
      diis_used=diis->Extrapolate(sys,&coeff);
      time_diis+=diis_timer.Seconds();
      diis_event=diis->LastStatus();
      if (!diis_used && cycle>=diis_start && diis->HistorySize()>=2)
      {
        diis_event="reset-"+diis->LastStatus();
        diis->Reset();
        diis_cooldown=1;
        active_mixing=std::max(std::min(0.05,MixingNow()),0.7*active_mixing);
      }
    }
    const bool certification_step=certification_mode;
    if (!diis_used && fock_damping_enabled && !DampedDensity() && !QuasiNewtonActive())
    {
      ApplyFockDamping(active_mixing);
      if (diis_event=="none")
        diis_event=certification_step ? "certification-damping" : "fock-damping";
    }
    else if (!diis_used && !matrix_pass && (!fock_damping_enabled || DampedDensity()) && diis_event=="none")
      diis_event="undamped-fock";
    StoreWorkingFock();
  }

  previous_residual=residual_error;
  if (release)
  {
    positron_hold=false;
    if (diis) diis->Reset();
  }
  time_energy_checks=section.Seconds(); section.Start();

  // hessiano orbital: informa cada n ciclos; con FOLLOW manda el paso cuasi newton, sin diagonalizar
  bool hessian_step=false;
  const char* no_hessian=0;
  if (!failed && stability && !hold && HessianAvailable(&no_hessian))
  {
    const bool periodic=stability_every>0 && cycle%stability_every==0 && !certified;
    const bool at_end=stability==2 && certified;
    const bool down=(periodic || at_end) && HessianAnalysis(false);
    if (down && certified && stability_follows>=20)
    { certified=false; failed=true; strcpy(failure_reason,"SCF stability: still unstable after 20 follows"); }
    else if (down && certified) { stability_follows++; certified=false; convergence_streak=0; certification_mode=false; }
    if (stability==2 && !certified && !failed && (QuasiNewtonActive() || periodic || down))
    {
      for (size_t ispec=0;ispec<sys->species.size();ispec++) sys->species[ispec]->RestoreSpinFock();
      if (!QuasiNewtonActive()) BuildFock();   // F venia amortiguado o de diis
      OrbitalStep();
      hessian_step=true;
      ClearWorkingFockHistory();
      if (diis) diis->Reset();
      sys->TouchFieldData();
    }
    else if (certified && QuasiNewtonActive()) Canonicalize();
  }

  if (!failed && !certified && !hessian_step)
  {
    if (qm->pbc) qm->pbc->NewMOs();
    else
      for (size_t ispec=0;ispec<sys->species.size();ispec++)
      {
        Time diagonalization_timer;
        Species *sp=sys->species[ispec];
        sp->level_shift=(sp->type==ELECTRON && !sp->IsROKS()) ? ShiftNow() : 0.0;
        sp->NewMOs();
        sp->level_shift=0.0;
        sp->UnshiftROKS();
        time_diagonalization_species[ispec]=diagonalization_timer.Seconds();
      }
    if (!NewOccupations())
    {
      failed=true;
      strcpy(failure_reason,"Mermin occupation/chemical-potential update failed");
    }
    sys->TouchFieldData();
  }
  for (size_t ispec=0;ispec<sys->species.size();ispec++) sys->species[ispec]->RestoreSpinFock();   // ROKS: F reales otra vez
  time_diagonalization=section.Seconds(); section.Start();

  // residuo sin bajar 10 % en stag_window ciclos: rescate sin esperar max_cycles
  const bool stagnant=rescue && !rt && !retry_rerun && max_cycles>=100 && stag_window>0 && cycle-stag_cycle>=stag_window;
  const bool exhausted=!failed && !certified && (cycle>=max_cycles || stagnant);
  if (exhausted || (retry_config && (certified || failed))) Retry();
  if (certified && !MerminEnabled() && !qm->pbc)
  {
    PrintSmearing(cout);
    cout << AufbauWarning();
  }
  if (certified) cout << HalfFilledWarning();
  if (failed) matrix_cache_cycle=-1; // NewMOs may have run after the per-cycle measurement: report the state the run stopped in, as FINAL does

  energy_history.push_back(energy);
  thermodynamic_history.push_back(thermodynamic_potential);
  entropy_history.push_back(entropy);
  free_energy_history.push_back(free_energy);
  grand_potential_history.push_back(grand_potential);
  error_history.push_back(error);
  density_history.push_back(density_error);
  residual_history.push_back(residual_error);
  residual_max_history.push_back(residual_error_max);
  fit_history.push_back(qm->adft ? qm->adft->fitting_residual_rms : 0.0);
  minmax_history.push_back(qm->adft ? qm->adft->minmax_gap : 0.0);

  const bool full_report=(cycle==1 || cycle%10==0 || Converged() || failed);
  WriteEnergyReport(full_report);
  WriteEnergyTermTimingReport();
  if (hold) ScalePositron(1048576.0);
  time_reporting=section.Seconds();
  time_total=total.Seconds();
  WriteTimingReport();

  if (print)
  {
    cout << "Energy: " << cycle << " " << fixed << setprecision(12) << energy
         << " dE=" << scientific << error;
    if (PotentialKind())
      cout << " " << PotentialSymbol() << "=" << thermodynamic_potential
           << " d" << PotentialSymbol() << "=" << thermodynamic_error;
    cout << " Rglobal=" << residual_error
         << " Rblock_rms_max=" << residual_error_max
         << " R_element_max=" << residual_element_max
         << " dP_rms=" << density_error
         << " dP_max=" << density_error_max
         << " Fmix=" << active_mixing
         << " DIIS=" << (diis_used?"yes":"no")
         << " diis_event=" << diis_event
         << " pass[E,Rg,Rb,P,fit,M]="
         << energy_pass << global_residual_pass << block_residual_pass
         << density_guard_pass << adft_fit_pass << adft_minmax_pass
         << " certify=" << (certified?"passed":(certification_mode?"pending":"no")) << endl;
    if (failed) cout << "SCF FAILED: " << failure_reason << endl;
    cout << fixed << setprecision(6)
         << "TIME (SCF Step): " << time_total << " s (" << time_total/60.0 << " min)"
         << " [density=" << time_density << " s, fitting=" << time_fitting
         << " s, core=" << time_core << " s, xc=" << time_xc
         << " s, two-particle=" << time_two_particle
         << " s, energy/checks=" << time_energy_checks
         << " s, diagonalization=" << time_diagonalization
         << " s, reporting=" << time_reporting
         << " s, 3c_fit_triples=" << three_center_fit_triples
         << ", 3c_fock_triples=" << three_center_fock_triples
         << ", metric_pairs=" << metric_shell_pairs
         << ", hf_quartets=" << hf_coulomb_exchange_quartets
         << ", proton_x_quartets=" << proton_exchange_quartets
         << ", screened=" << quartets_screened << "]" << endl;
  }
}

void SCF::SetTolerance(double tol)
{
  if (tol>0.0) tolerance=tol;
}

void SCF::SetDensityTolerance(double tol)
{
  if (tol>0.0) density_tolerance=tol;
}

void SCF::SetResidualTolerance(double tol)
{
  if (tol>0.0) residual_tolerance=tol;
}

void SCF::SetFitTolerance(double tol)
{
  if (tol>0.0) fit_tolerance=tol;
}

void SCF::SetMinMaxTolerance(double tol)
{
  if (tol>0.0) minmax_tolerance=tol;
}

void SCF::SetFockDamping(bool enabled)
{
  fock_damping_enabled=enabled;
}

void SCF::SetMixing(double mix)
{
  mixing=MAX(0.0,MIN(1.0,mix));
  active_mixing=mixing;
}

void SCF::SetDIIS(bool enabled)
{
  diis_enabled=enabled;
  ConfigureDIIS();
}

void SCF::SetDIISStart(int n)
{
  if (n>0)
  {
    diis_start=n;
    ConfigureDIIS();
  }
}

void SCF::SetDIISSize(int n)
{
  if (n>=2)
  {
    diis_size=n;
    ConfigureDIIS();
  }
}

void SCF::SetScreening(bool enabled,double tol)
{
  screening_enabled=enabled;
  if (tol>0.0) screening_tolerance=tol;
}

void SCF::SetParallelIntegrals(bool enabled)
{
#ifdef AGAVE_OPENMP
  parallel_integrals=enabled;
#else
  parallel_integrals=false;
  (void)enabled;
#endif
}


void SCF::SetMermin(bool enabled)
{
  if (!thermal) return;
  thermal->SetEnabled(enabled);
  if (enabled && thermal->GetEnsemble()==ThermalOccupations::DISABLED)
    thermal->SetEnsemble(ThermalOccupations::CANON_FD);
}

void SCF::SetMerminTemperature(double kelvin)
{
  if (thermal) thermal->SetTemperature(kelvin);
}

void SCF::SetMerminEnsemble(const char *name)
{
  if (!thermal) return;
  if (name && (strcasecmp(name,"MACROCANON")==0 || strcasecmp(name,"FIXED_MU")==0 ||
               strcasecmp(name,"GRAND_CANONICAL")==0 || strcasecmp(name,"GRAND-CANONICAL")==0))
    thermal->SetEnsemble(ThermalOccupations::MACROCANON);
  else if (name && (strcasecmp(name,"CANON_FD")==0 || strcasecmp(name,"FIXED_N")==0 ||
                    strcasecmp(name,"PSEUDO_CANONICAL")==0))
    thermal->SetEnsemble(ThermalOccupations::CANON_FD);
  else if (name && (strcasecmp(name,"CANONICO")==0 || strcasecmp(name,"STRICT_CANONICAL")==0))
    thermal->SetEnsemble(ThermalOccupations::CANONICO);
  else thermal->SetEnsemble(ThermalOccupations::DISABLED);
}

void SCF::SetMerminSpinConstraint(const char *name)
{
  if (!thermal) return;
  if (name && (strcasecmp(name,"FREE")==0 || strcasecmp(name,"FREE_MAGNETIZATION")==0))
    thermal->SetSpinConstraint(ThermalOccupations::FREE_MAGNETIZATION);
  else
    thermal->SetSpinConstraint(ThermalOccupations::FIXED_MAGNETIZATION);
}

void SCF::SetMerminChemicalPotential(double mua,double mub)
{
  if (thermal) thermal->SetChemicalPotential(mua,mub);
}

void SCF::SetMerminMuTolerance(double value)
{
  if (thermal && value>0.0) thermal->SetChemicalPotentialTolerance(value);
}

void SCF::SetMerminParticleTolerance(double value)
{
  if (value>0.0) mermin_particle_tolerance=value;
}

double SCF::MerminMuTolerance(void) const
{
  return thermal ? thermal->ChemicalPotentialTolerance() : 0.0;
}

double SCF::MerminParticleTolerance(void) const
{
  return mermin_particle_tolerance;
}

bool SCF::UpdateThermalOccupations(void)
{
  if (!thermal || !thermal->Enabled()) return true;
  if (thermal->GetEnsemble()==ThermalOccupations::CANONICO) return false;
  for (size_t i=0;i<sys->species.size();i++)
  {
    Species *sp=sys->species[i];
    if (sp->type!=ELECTRON) continue;
    double keep[2][MAXSTO];
    const bool swapped=sp->SetROKSLevels(keep);
    const bool ok=thermal->UpdateElectronicSpecies(sp);
    if (swapped) for (int s=0;s<2;s++) for (int p=0;p<sp->basis->nco;p++) sp->moe[s][p]=keep[s][p];
    if (!ok) return false;
  }
  return true;
}

void SCF::ConfigureSpinSymmetry(void)
{
  if (!sys) return;
  bool route_changed=false;
  for (size_t i=0;i<sys->species.size();i++)
  {
    Species *sp=sys->species[i];
    if (!sp) continue;
    bool restricted=!rt && !qm->pbc && sp->nspin==2 &&
                    sp->ParticleTarget(ALPHA)==sp->ParticleTarget(BETA);
    if (strcasecmp(reference_mode,"R")==0) restricted=!sp->hydrogen_hartree_block;
    else if (strcasecmp(reference_mode,"U")==0) restricted=false;
    else if (strcasecmp(reference_mode,"ROKS")==0) restricted=false;
    const char *force_unrestricted=getenv("AGAVE_FORCE_UNRESTRICTED");
    if (strcasecmp(reference_mode,"AUTO")==0 && force_unrestricted &&
        strcmp(force_unrestricted,"0")!=0)
      restricted=false;
    if (restricted && thermal && thermal->Enabled() && sp->type==ELECTRON)
    {
      const ThermalOccupations::Ensemble ensemble=thermal->GetEnsemble();
      if (ensemble==ThermalOccupations::CANONICO) restricted=false;
      if (ensemble==ThermalOccupations::MACROCANON &&
          thermal->GetSpinConstraint()==ThermalOccupations::FIXED_MAGNETIZATION &&
          std::fabs(thermal->ChemicalPotential(ALPHA)-
                    thermal->ChemicalPotential(BETA))>
          thermal->ChemicalPotentialTolerance())
        restricted=false;
      // FREE magnetization already enforces a common chemical potential.
      // No independent magnetic/spin field exists in this baseline; when one
      // is introduced it must explicitly disable this restricted branch.
    }
    sp->SetROKS(strcasecmp(reference_mode,"ROKS")==0 && (sp->type==ELECTRON || (sp->type==PROTON && proton_roks)) && sp->nspin==2 && sp->npart[ALPHA]>=sp->npart[BETA]);
        const bool changed=(sp->IsRestrictedSpin()!=restricted);
    route_changed=route_changed || changed;
    sp->SetRestrictedSpin(restricted);
    if (changed && print)
      cout << "SPIN ROUTE: species " << i << " (" << SpeciesLabel(sp->type)
           << ") " << (restricted ? "RESTRICTED/CLOSED-SHELL: 1 independent block, weight 2"
                                    : "UNRESTRICTED/OPEN-SHELL: 2 independent blocks")
           << endl;
  }
  if (route_changed)
  {
    if (diis) diis->Reset();
    ClearWorkingFockHistory();
  }
}

bool SCF::SetReferenceMode(const char *mode)
{
  if (!mode) return false;
  if (strcasecmp(mode,"R")==0 || strcasecmp(mode,"RESTRICTED")==0)
    strcpy(reference_mode,"R");
  else if (strcasecmp(mode,"U")==0 || strcasecmp(mode,"UNRESTRICTED")==0)
    strcpy(reference_mode,"U");
  else if (strcasecmp(mode,"ROKS")==0 || strcasecmp(mode,"ROHF")==0 || strcasecmp(mode,"RO")==0)
    strcpy(reference_mode,"ROKS");
  else if (strcasecmp(mode,"AUTO")==0 || strcasecmp(mode,"LEGACY")==0)
    strcpy(reference_mode,"AUTO");
  else return false;
  return true;
}

const char* SCF::ReferenceModeName(void) const
{ return reference_mode; }

bool SCF::ValidateReferenceSelection(const vector<Species*>& configured,string& reason) const
{
  if (strcasecmp(reference_mode,"R")!=0) return true;
  for (size_t i=0;i<configured.size();i++)
  {
    Species *sp=configured[i];
    if (!sp) continue;
    const bool hartree_h=(sp->hydrogen_hartree_block ||
      (sys && sys->HydrogenModelActive() && sys->HydrogenHartreeProduct() && sp->type==HYDROGEN));
    if (hartree_h) continue;
    if (sp->ParticleTarget(ALPHA)!=sp->ParticleTarget(BETA))
    {
      ostringstream msg;
      msg << "Restricted reference requested for species " << SpeciesLabel(sp->type)
          << " with Nalpha=" << sp->ParticleTarget(ALPHA) << " and Nbeta=" << sp->ParticleTarget(BETA)
          << ". Select U or use equal populations.";
      reason=msg.str();
      return false;
    }
  }
  return true;
}

void SCF::SetProtonExactExchange(bool enabled)
{
  proton_exact_exchange=enabled;
  strcpy(proton_exchange_model,enabled ? "EXACT" : "NONE");
}

bool SCF::SetProtonExchangeModel(const char *model)
{
  if (!model) return false;
  if (strcasecmp(model,"EXACT")==0)
  {
    proton_exact_exchange=true;
    strcpy(proton_exchange_model,"EXACT");
    return true;
  }
  if (strcasecmp(model,"LDA_DIRAC")==0 || strcasecmp(model,"LDA-DIRAC")==0 ||
      strcasecmp(model,"DIRAC")==0)
  {
    proton_exact_exchange=false;
    strcpy(proton_exchange_model,"LDA_DIRAC");
    return true;
  }
  if (strcasecmp(model,"NONE")==0 || strcasecmp(model,"OFF")==0)
  {
    proton_exact_exchange=false;
    strcpy(proton_exchange_model,"NONE");
    return true;
  }
  return false;
}

bool SCF::SetProtonCorrelationModel(const char *model)
{
  if (CFunctional::ProtonModelSupported(model))
  {
    strcpy(proton_correlation_model,"NONE");
    return true;
  }
  return false;
}

void SCF::SetMaxCycles(int n)
{
  if (n>0) max_cycles=n;
}

bool SCF::Converged()
{
  return !failed && certified;
}

void SCF::ClearWorkingFockHistory()
{
  for (size_t i=0;i<previous_working_fock.size();i++)
    delete previous_working_fock[i];
  previous_working_fock.clear();
}

void SCF::StoreWorkingFock()
{
  ClearWorkingFockHistory();
  if (!sys) return;
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    if (!sp || !sp->basis) continue;
    const int n=sp->basis->nco;
    for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
    {
      if (!sp->F[spin]) continue;
      Matrix *copy=new Matrix(n,n);
      copy->Copy(sp->F[spin]);
      previous_working_fock.push_back(copy);
    }
  }
}

bool SCF::ApplyFockDamping(double alpha)
{
  if (!sys || previous_working_fock.empty()) return false;
  alpha=std::max(0.0,std::min(1.0,alpha));
  size_t iblock=0;
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    if (!sp || !sp->basis) continue;
    const int n=sp->basis->nco;
    for (int spin=0;spin<sp->ActiveSpinBlocks();spin++,iblock++)
    {
      if (!sp->F[spin] || iblock>=previous_working_fock.size() ||
          !previous_working_fock[iblock] ||
          previous_working_fock[iblock]->NRow()!=n ||
          previous_working_fock[iblock]->NCol()!=n)
        return false;
      Matrix current(n,n);
      current.Copy(sp->F[spin]);
      for (int k=0;k<n*n;k++)
        sp->F[spin]->values[k]=(1.0-alpha)*previous_working_fock[iblock]->values[k]
                              +alpha*current.values[k];
      sp->F[spin]->Symmetrize();
    }
    sp->SynchronizeRestrictedSpin();
  }
  return iblock==previous_working_fock.size();
}

double SCF::MaximumBlockResidualRMS() const
{
  if (!sys) return std::numeric_limits<double>::infinity();
  double value=0.0; bool any=false;
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    if (!sp || !sp->basis) continue;
    for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
    {
      value=std::max(value,sp->CommutatorRMSError(spin));
      any=true;
    }
  }
  return any ? value : std::numeric_limits<double>::infinity();
}

double SCF::MaximumElementCommutator() const
{
  if (!sys) return std::numeric_limits<double>::infinity();
  double value=0.0; bool any=false;
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    if (!sp || !sp->basis) continue;
    for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
    {
      value=std::max(value,sp->CommutatorError(spin));
      any=true;
    }
  }
  return any ? value : std::numeric_limits<double>::infinity();
}

bool SCF::FinalMatrixDiagnosticsPass() const
{
  if (!sys) return false;
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    if (!sp || !sp->basis || !sp->MatricesFinite()) return false;
    double electron_total=0.0;
    for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
    {
      const bool thermal_e=(thermal && thermal->Enabled() && sp->type==ELECTRON);
      bool particle_ok=true;
      if (!thermal_e || thermal->ParticleConstraintAppliesPerSpin())
        particle_ok=(std::fabs(sp->ParticleNumber(spin)-sp->ParticleTarget(spin))<=mermin_particle_tolerance);
      electron_total+=sp->SpinWeight(spin)*sp->ParticleNumber(spin);
      if (!particle_ok || sp->P[spin]->MaxAsymmetry()>symmetry_tolerance ||
          sp->F[spin]->MaxAsymmetry()>symmetry_tolerance ||
          sp->OrthonormalityError(spin)>orthonormality_tolerance ||
          (!thermal_e && sp->IdempotencyError(spin)>idempotency_tolerance) ||
          sp->CommutatorRMSError(spin)>residual_tolerance)
        return false;
    }
    if (thermal && thermal->Enabled() && sp->type==ELECTRON &&
        thermal->ParticleConstraintAppliesTotal())
    {
      const double target=sp->ParticleTarget(ALPHA)+sp->ParticleTarget(BETA);
      if (std::fabs(electron_total-target)>mermin_particle_tolerance) return false;
    }
  }
  return true;
}

void SCF::SeekConvergence()
{
  while (!Converged() && !failed && (cycle<max_cycles || retry_next>=0)) Step();
  if (!Converged() && !failed && cycle>=max_cycles)
  {
    failed=true;
    strcpy(failure_reason,"Maximum number of SCF cycles reached");
    matrix_cache_cycle=-1; // same as the failure inside Step
    WriteEnergyReport(true);
  }
}

const char* SCF::SpeciesLabel(size_t type) const
{
  if (type==ELECTRON) return "ELECTRON";
  if (type==POSITRON) return "POSITRON";
  if (type==HYDROGEN) return "HYDROGEN";
  if (type==PROTON) return "PROTON";
  return "UNKNOWN";
}

bool SCF::MatrixErrors(double& orth,double& idem,double& sym) const
{
  if(matrix_cache_cycle!=cycle) { // worst matrix error over every species and spin block
    double o=0,i=0,y=0;bool idem_seen=false;
    for(size_t is=0;is<sys->species.size();is++) {
      Species* sp=sys->species[is];
      if(!sp||!sp->basis||!sp->S) continue;
      if(!sp->MatricesFinite()){o=i=y=INFINITY;idem_seen=true;continue;} // std::max would drop a NaN
      for(int spin=0;spin<sp->ActiveSpinBlocks();spin++) {
        o=max(o,sp->OrthonormalityError(spin));
        const double e=thermal&&thermal->Enabled()&&sp->type==ELECTRON?-1.0:sp->IdempotencyError(spin);
        if(e>=0.0){i=max(i,e);idem_seen=true;} // -1: no evaluada
        y=max(y,max(sp->P[spin]->MaxAsymmetry(),sp->F[spin]->MaxAsymmetry()));
      }
    }
    matrix_orth=o;matrix_idem=i;matrix_sym=y;matrix_idem_seen=idem_seen;matrix_cache_cycle=cycle;
  }
  orth=matrix_orth;idem=matrix_idem;sym=matrix_sym;
  return matrix_idem_seen;
}

bool SCF::SpinSquared(size_t is,double& value,double& expected) const
{
  Species* sp=sys->species[is];
  if(!sp||!sp->basis||!sp->S||!sp->C[ALPHA]||(sp->npart[ALPHA]+sp->npart[BETA])==0) return false;
  if((sp->type!=ELECTRON&&sp->type!=PROTON&&sp->type!=HYDROGEN)||sp->hydrogen_hartree_block) return false;
  const double s=0.5*fabs(double(sp->npart[ALPHA]-sp->npart[BETA]));
  expected=s*(s+1.0);value=SpinSquaredOf(sp);
  return true;
}

double SCF::WorstSpinContamination(string& detail) const
{
  double worst=-1.0,value,expected;
  ostringstream text;
  for(size_t is=0;is<sys->species.size();is++) {
    if(!SpinSquared(is,value,expected)) continue;
    const double c=fabs(value-expected);
    if(!std::isnan(worst)&&(std::isnan(c)||c>worst)) worst=c; // a NaN contamination wins and stays
    text<<SpeciesLabel(sys->species[is]->type)<<"_"<<is<<": ⟨S²⟩ calculado = "<<value<<", S(S+1) esperado = "<<expected
        <<", diferencia = "<<c<<(c<=spin_contamination_tolerance?"  (sin contaminación)":"  (contaminado)")<<"\n";
  }
  detail=text.str();
  return worst;
}

void SCF::WriteEnergyReport(bool full)
{
  if (!sys || sys->species.empty()) return;
  ios_base::openmode mode=(cycle==1 ? ios::out : ios::out|ios::app);

  ResultTable cyc(qm,"scf_cycles",mode);
  const bool adft_cols=CriterionApplies("adft_fit",qm->adft!=0);
  if (cycle==1)
    cyc << "cycle,total_energy,delta_energy,entropy_Eh_per_K,free_energy,grand_potential,thermodynamic_potential,delta_thermodynamic_potential,ensemble,spin_constraint,global_residual,max_block_residual_rms,max_commutator_element,density_change_rms,density_change_max,active_mixing,diis_used,diis_event,thermodynamic_pass,global_residual_pass,block_residual_pass,density_guard_pass,"<<(adft_cols?"adft_fit_pass,adft_minmax_pass,":"")<<"matrix_diagnostics_pass,convergence_streak,certification_mode,certified,converged,failed,proton_basis_placement,quantum_hydrogens_mode,hydrogen_model,hydrogen_wavefunction,proton_fixed_template,ghost_h_count,total_system_charge"<<(matrix_per_cycle?",orthonormality_error,idempotency_error,symmetry_error":"")<<"\n";
  cyc << cycle << "," << setprecision(16) << energy << "," << error << ","
      << entropy << "," << free_energy << "," << grand_potential << ","
      << thermodynamic_potential << "," << thermodynamic_error << ","
      << MerminEnsembleName() << "," << MerminSpinConstraintName() << ","
      << residual_error << "," << residual_error_max << "," << residual_element_max << ","
      << density_error << "," << density_error_max << ","
      << active_mixing << "," << (diis_used?1:0) << "," << diis_event << ","
      << (energy_pass?1:0) << "," << (global_residual_pass?1:0) << ","
      << (block_residual_pass?1:0) << "," << (density_guard_pass?1:0) << ","
      << (adft_cols ? string(adft_fit_pass?"1":"0")+","+(adft_minmax_pass?"1":"0")+"," : string()) << ""
      << (matrix_diagnostics_pass?1:0) << "," << convergence_streak << "," << (certification_mode?1:0) << ","
      << (certified?1:0) << "," << (Converged()?1:0) << "," << (failed?1:0)
      << "," << sys->ProtonBasisPlacement() << ",\"" << sys->QuantumHydrogensMode() << "\""
      << "," << (sys->HydrogenModelActive()?"HYDROGEN":"PROTON_OR_NONE")
      << "," << sys->HydrogenWavefunction()
      << "," << sys->ProtonFixedTemplate() << "," << sys->GhostHydrogenCount()
      << "," << sys->TotalSystemCharge();
  if (matrix_per_cycle) { double o,i,y;const bool seen=MatrixErrors(o,i,y); cyc << "," << o << "," << (seen?i:std::numeric_limits<double>::quiet_NaN()) << "," << y; }
  cyc << "\n";
  cyc.close();
  ResultTable limits(qm,"scf_criteria");
  limits << "cycle,term,value,threshold,status,unit\n";
  const auto criterion=[&](const char* name,double value,double threshold,bool pass,const char* unit) {
    limits<<cycle<<','<<name<<','<<setprecision(17)<<value<<','<<threshold<<','<<(pass?"PASS":"FAIL")<<','<<unit<<'\n';
  };
  criterion("thermodynamic_change",fabs(thermodynamic_error),tolerance,energy_pass,"Eh");
  criterion("global_residual",residual_error,residual_tolerance,global_residual_pass,"Eh");
  criterion("block_residual",residual_error_max,residual_tolerance,block_residual_pass,"Eh");
  criterion("density_guard",density_error,density_tolerance,density_guard_pass,"density");
  if(CriterionApplies("adft_fit",qm->adft!=0)) {
    criterion("adft_fit",qm->adft->fitting_residual_rms,fit_tolerance,adft_fit_pass,"residual");
    criterion("aux_metric_solve",sys->g_solve_error,G_SOLVE_LIMIT,sys->g_solve_error<G_SOLVE_LIMIT,"relative");
    criterion("adft_minmax",fabs(qm->adft->minmax_gap),minmax_tolerance,adft_minmax_pass,"Eh");
  }
  {
    double orth,idem,sym;const bool idem_seen=MatrixErrors(orth,idem,sym);
    criterion("orthonormality",orth,orthonormality_tolerance,orth<orthonormality_tolerance,"max element");
    if(idem_seen) criterion("idempotency",idem,idempotency_tolerance,idem<idempotency_tolerance,"max element");
    criterion("symmetry",sym,symmetry_tolerance,sym<symmetry_tolerance,"max element");
  }
  if(Converged()) { // (only a converged state has a meaningful determinant) <S^2> of the single determinant of each species: informative, contamination warns but never fails
    for(size_t is=0;is<sys->species.size();is++) {
      Species* sp=sys->species[is];
      double value,expected;
      if(!SpinSquared(is,value,expected)) continue;
      const bool warn=!(fabs(value-expected)<=spin_contamination_tolerance);
      const string tag=string(SpeciesLabel(sp->type))+"_"+to_string(is),unit=qm->adft?"S(S+1) Kohn-Sham determinant":"S(S+1)";
      limits<<cycle<<",spin_squared."<<tag<<','<<setprecision(17)<<value<<','<<expected<<",INFO,"<<unit<<'\n';
      limits<<cycle<<",spin_contamination."<<tag<<','<<fabs(value-expected)<<','<<spin_contamination_tolerance<<','<<(warn?"PARTIAL":"INFO")<<','<<unit<<'\n';
      if(warn) cout<<"SPIN CONTAMINATION: species "<<is<<" ("<<SpeciesLabel(sp->type)<<") <S^2>="<<value<<" expected "<<expected<<endl;
    }
  }
  limits.close();

  ResultTable spinout(qm,"scf_spin_routes",mode);
  if (cycle==1)
    spinout << "cycle,species_index,species,N_alpha,N_beta,route,stored_channels,independent_blocks,alpha_weight,beta_weight\n";
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    if (!sp) continue;
    spinout << cycle << "," << is << "," << SpeciesLabel(sp->type) << ","
            << sp->ParticleText(ALPHA) << "," << sp->ParticleText(BETA) << ","
            << (sp->hydrogen_hartree_block?"HARTREE_PRODUCT_ONE_PARTICLE":
                (sp->IsRestrictedSpin()?"RESTRICTED_CLOSED_SHELL":"UNRESTRICTED_OPEN_SHELL")) << ","
            << sp->nspin << "," << sp->ActiveSpinBlocks() << ","
            << sp->SpinWeight(ALPHA) << "," << sp->SpinWeight(BETA) << "\n";
  }
  spinout.close();

  WriteHydrogenReports();

  ResultTable dio(qm,"scf_diis",mode);
  if (cycle==1) dio << "cycle,event,used,history,max_coefficient,condition_proxy,coefficients\n";
  dio << cycle << "," << diis_event << "," << (diis_used?1:0) << ","
      << (diis?diis->HistorySize():0) << ","
      << (diis?diis->LastMaxCoefficient():0.0) << ","
      << (diis?diis->LastConditionProxy():0.0) << ",\"";
  if (diis)
  {
    const vector<double>& dc=diis->LastCoefficients();
    for (size_t i=0;i<dc.size();i++) dio << (i?";":"") << dc[i];
  }
  dio << "\"\n";
  dio.close();

  if (thermal && thermal->Enabled())
  {
    ResultTable th(qm,"scf_thermal_occupations",mode);
    if (cycle==1)
      th << "cycle,species_index,spin,ensemble,spin_constraint,temperature_K,chemical_potential,constraint_particles,density_particles,orbital_occupation_sum,particle_error,particle_constraint_error,entropy_Eh_per_K,min_occupation,max_occupation,occupations\n";
    for (size_t is=0;is<sys->species.size();is++)
    {
      Species *sp=sys->species[is];
      if (!sp || sp->type!=ELECTRON) continue;
      for (int spin=0;spin<sp->nspin;spin++)
      {
        double sum=0.0,minocc=1.0,maxocc=0.0;
        ostringstream occ;
        for (int i=0;i<sp->nmo[spin];i++)
        {
          const double f=sp->oo[spin][i];
          sum+=f; minocc=std::min(minocc,f); maxocc=std::max(maxocc,f);
          if (i) occ << ";";
          occ << setprecision(16) << f;
        }
        const bool per_spin_constraint=thermal->ParticleConstraintAppliesPerSpin();
        const double constraint_target=per_spin_constraint ? sp->ParticleTarget(spin) : -1.0;
        // The energy and thermodynamic potential of this cycle use P, while
        // oo may already contain occupations of the next diagonalisation.
        // Report both explicitly; otherwise a failed open-system SCF can
        // appear to have an electron count incompatible with its energy.
        const double density_particles=sp->ParticleNumber(spin);
        const double constraint_error=per_spin_constraint ? (density_particles-sp->ParticleTarget(spin)) :
          ((thermal->ParticleConstraintAppliesTotal() && spin==ALPHA) ? thermal->ParticleError(ALPHA) : 0.0);
        th << cycle << "," << is << "," << spin << "," << MerminEnsembleName()
        << "," << MerminSpinConstraintName() << "," << thermal->Temperature() << "," << thermal->ChemicalPotential(spin)
           << "," << constraint_target << "," << setprecision(16) << density_particles << "," << sum
           << "," << constraint_error << "," << constraint_error << "," << thermal->Entropy(spin)
           << "," << minocc << "," << maxocc
           << ",\"" << occ.str() << "\"\n";
      }
    }
  }

  if (thermal && thermal->Enabled())
  {
    ResultTable td(qm,"scf_thermodynamics",mode);
    if (cycle==1)
      td << "cycle,ensemble,spin_constraint,temperature_K,total_energy,entropy_Eh_per_K,T_times_S_Eh,helmholtz_A,grand_potential_Omega,thermodynamic_potential,delta_thermodynamic_potential,mu_alpha,mu_beta,mu_charge,mu_spin,N_alpha,N_beta,magnetization\n";
    double electron_na=0.0,electron_nb=0.0;
    for (size_t is=0;is<sys->species.size();is++)
    {
      Species *sp=sys->species[is];
      if (!sp || sp->type!=ELECTRON) continue;
      if (sp->nspin>ALPHA) electron_na+=sp->ParticleNumber(ALPHA);
      if (sp->nspin>BETA) electron_nb+=sp->ParticleNumber(BETA);
    }
    td << cycle << "," << MerminEnsembleName() << "," << MerminSpinConstraintName() << ","
       << setprecision(16) << thermal->Temperature() << "," << energy << "," << entropy << ","
       << thermal->Temperature()*entropy << "," << free_energy << "," << grand_potential << ","
       << thermodynamic_potential << "," << thermodynamic_error << ","
       << thermal->ChemicalPotential(ALPHA) << "," << thermal->ChemicalPotential(BETA) << ","
       << 0.5*(thermal->ChemicalPotential(ALPHA)+thermal->ChemicalPotential(BETA)) << ","
       << 0.5*(thermal->ChemicalPotential(ALPHA)-thermal->ChemicalPotential(BETA)) << ","
       << electron_na << "," << electron_nb << "," << electron_na-electron_nb << "\n";
  }

  if (qm && qm->adft)
  {
    ResultTable mm(qm,"scf_adft_minmax",mode);
    if (cycle==1) mm << "cycle,coulomb_lower,coulomb_upper,minmax_gap,minmax_tolerance,minmax_pass,fitting_residual_rms,fit_tolerance,fit_pass,total_aux_projection_residual_e,total_aux_projection_residual_p\n";
    mm << cycle << "," << setprecision(17) << qm->adft->minmax_lower << ","
       << qm->adft->minmax_upper << "," << qm->adft->minmax_gap << ","
       << minmax_tolerance << "," << (adft_minmax_pass?1:0) << ","
       << qm->adft->fitting_residual_rms << "," << fit_tolerance << ","
       << (adft_fit_pass?1:0) << "," << qm->adft->total_z_residual_e << ","
       << qm->adft->total_z_residual_p << "\n";
  }

  (void)full; // Every SCF cycle has its complete physical decomposition.

  const size_t ns=sys->species.size();
  vector<double> cross_allocated(ns,0.0);
  vector<double> pair_energy;
  vector<double> pair_reciprocity;
  for (size_t i=0;i<ns;i++)
    for (size_t j=i+1;j<ns;j++)
    {
      double eij=0.0,eji=0.0,epair=0.0;
      if (qm->adft && i<qm->adft->fitted_coulomb_pair.size() &&
          j<qm->adft->fitted_coulomb_pair[i].size())
      {
        epair=qm->adft->fitted_coulomb_pair[i][j];
        // The common auxiliary basis produces one variational pair energy;
        // expose it in both directional columns for a compatible report.
        eij=epair;
        eji=epair;
      }
      else
      {
        eij=sys->species[i]->InteractionTrace(j);
        eji=sys->species[j]->InteractionTrace(i);
        epair=0.5*(eij+eji);
      }
      cross_allocated[i]+=0.5*epair;
      cross_allocated[j]+=0.5*epair;
      pair_energy.push_back(epair);
      pair_reciprocity.push_back(std::fabs(eij-eji));
    }

  ResultTable pair(qm,"scf_pair_interactions",mode);
  if (cycle==1)
    pair << "cycle,species_i,type_i,species_j,type_j,trace_i_from_j,trace_j_from_i,pair_energy,reciprocity_error\n";
  size_t ipair=0;
  for (size_t i=0;i<ns;i++)
    for (size_t j=i+1;j<ns;j++,ipair++)
      pair << cycle << "," << i << "," << SpeciesLabel(sys->species[i]->type)
           << "," << j << "," << SpeciesLabel(sys->species[j]->type)
           << "," << setprecision(16) << (qm->adft ? pair_energy[ipair] : sys->species[i]->InteractionTrace(j))
           << "," << (qm->adft ? pair_energy[ipair] : sys->species[j]->InteractionTrace(i))
           << "," << pair_energy[ipair]
           << "," << pair_reciprocity[ipair] << "\n";

  vector<double> dft_exchange(ns,0.0),same_correlation(ns,0.0),cross_correlation(ns,0.0);
  if (qm->adft)
  {
    if (qm->adft->ex_species.size()==ns) dft_exchange=qm->adft->ex_species;
    if (qm->adft->ec_same_species.size()==ns) same_correlation=qm->adft->ec_same_species;
    if (qm->adft->ec_pair.size()==ns)
      for (size_t i=0;i<ns;i++) for (size_t j=i+1;j<ns;j++)
      {
        const double pair=qm->adft->ec_pair[i][j];
        cross_correlation[i]+=0.5*pair;
        cross_correlation[j]+=0.5*pair;
      }
  }

  ResultTable xcfile(qm,"scf_xc_components",mode);
  if (cycle==1)
    xcfile << "cycle,species_index,species,dft_exchange,same_species_correlation,cross_species_correlation_allocated,xc_allocated\n";

  const double nuclear=sys->mol ? sys->mol->NuclearRepulsionEnergy() : 0.0;
  double reconstructed=nuclear;
  ResultTable comp(qm,"scf_energy_components",mode);
  if (cycle==1)
    comp << "cycle,species_index,species,basis,nalpha,nbeta,kinetic,external_potential,self_coulomb,exact_exchange,dft_exchange,same_species_correlation,cross_species_correlation_allocated,cross_coulomb_allocated,species_total,nuclear_repulsion,total_energy\n";
  for (size_t i=0;i<ns;i++)
  {
    Species *sp=sys->species[i];
    double kinetic=sp->KineticEnergy();
    double external=sp->ExternalPotentialEnergy();
    double selfj=(qm->adft && i<qm->adft->fitted_coulomb_self.size()) ?
                 qm->adft->fitted_coulomb_self[i] : sp->SelfCoulombEnergy();
    double exchange=sp->ExactExchangeEnergy();
    const double xc=dft_exchange[i]+same_correlation[i]+cross_correlation[i];
    double stotal=kinetic+external+selfj+exchange+xc+cross_allocated[i];
    reconstructed+=stotal;
    comp << cycle << "," << i << "," << SpeciesLabel(sp->type) << ","
         << sp->basisname << "," << sp->ParticleText(ALPHA) << "," << sp->ParticleText(BETA)
         << "," << setprecision(16) << kinetic << "," << external << ","
         << selfj << "," << exchange << "," << dft_exchange[i] << ","
         << same_correlation[i] << "," << cross_correlation[i] << ","
         << cross_allocated[i] << "," << stotal << "," << nuclear << ","
         << energy << "\n";
    xcfile << cycle << "," << i << "," << SpeciesLabel(sp->type) << ","
           << dft_exchange[i] << "," << same_correlation[i] << ","
           << cross_correlation[i] << "," << xc << "\n";
  }

  ResultTable diag(qm,"scf_diagnostics",mode);
  if (cycle==1)
    diag << "cycle,species_index,species,spin,expected_particles,TrPS,particle_error,density_change_rms,density_change_max,P_asymmetry,F_asymmetry,CtSC_error,PSP_minus_P,commutator_error,finite,pass\n";
  for (size_t i=0;i<ns;i++)
  {
    Species *sp=sys->species[i];
    const int diagnostic_blocks=sp->hydrogen_hartree_block
                                ? sp->ActiveSpinBlocks() : sp->nspin;
    for (int ispin=0;ispin<diagnostic_blocks;ispin++)
    {
      double n=sp->ParticleNumber(ispin);
      const bool thermal_electronic=(thermal && thermal->Enabled() && sp->type==ELECTRON);
      const bool per_spin_particle_constraint=(!thermal_electronic) || thermal->ParticleConstraintAppliesPerSpin();
      const double expected=per_spin_particle_constraint ? sp->ParticleTarget(ispin) : -1.0;
      double nerr=per_spin_particle_constraint ? std::fabs(n-sp->ParticleTarget(ispin)) : 0.0;
      double pasym=sp->P[ispin]->MaxAsymmetry();
      double fasym=sp->F[ispin]->MaxAsymmetry();
      double orth=sp->OrthonormalityError(ispin);
      double idem=sp->IdempotencyError(ispin);
      double comm=sp->CommutatorError(ispin);
      bool finite=sp->MatricesFinite();
      bool pass=finite && (!per_spin_particle_constraint || nerr<mermin_particle_tolerance) &&
                pasym<symmetry_tolerance && fasym<symmetry_tolerance && orth<orthonormality_tolerance;
      if (Converged())
      {
        if (!thermal_electronic) pass=pass && idem<idempotency_tolerance;
        pass=pass && comm<1.0e-5;
      }
      diag << cycle << "," << i << "," << SpeciesLabel(sp->type) << ","
           << ispin << "," << expected << "," << setprecision(16) << n
           << "," << nerr << "," << sp->density_change[ispin] << ","
           << sp->density_change_max[ispin] << "," << pasym << "," << fasym << "," << orth << ","
           << (idem<0.0?string("n/e"):(ostringstream()<<setprecision(16)<<idem).str()) << ","
           << comm << "," << (finite?1:0) << "," << (pass?1:0) << "\n";
    }
  }

  ResultTable check(qm,"scf_global_checks",mode);
  if (cycle==1)
    check << "cycle,reconstructed_energy,reported_energy,reconstruction_error,max_pair_reciprocity,all_finite\n";
  double maxrec=0.0;
  for (size_t i=0;i<pair_reciprocity.size();i++) maxrec=MAX(maxrec,pair_reciprocity[i]);
  bool allfinite=std::isfinite(reconstructed) && std::isfinite(energy);
  check << cycle << "," << setprecision(16) << reconstructed << "," << energy
        << "," << std::fabs(reconstructed-energy) << "," << maxrec << ","
        << (allfinite?1:0) << "\n";
}

void SCF::WriteHydrogenReports()
{
  if (!sys || !sys->HydrogenModelActive()) return;
  const ios_base::openmode mode=(cycle==1 ? ios::out : ios::out|ios::app);
  const vector<int> owners=sys->QuantumHydrogenOwners();

  if (cycle==1)
  {
    ResultTable centers(qm,"hydrogen_centers");
    centers << "center_id,atom_index,atom_label,x_bohr,y_bohr,z_bohr,quantum,effective_nuclear_charge,basis_name,basis_first,basis_last,nfunctions,wavefunction_model\n";
    Species *global=0;
    for (size_t is=0;is<sys->species.size();is++)
      if (sys->species[is]->type==HYDROGEN) { global=sys->species[is]; break; }
    for (size_t ih=0;ih<owners.size();ih++)
    {
      const int ia=owners[ih]; Atom *a=sys->mol->atom[ia];
      Species *sp=global;
      for (size_t is=0;is<sys->species.size();is++)
        if (sys->species[is]->hydrogen_hartree_block &&
            sys->species[is]->hydrogen_atom_index==ia) sp=sys->species[is];
      int first=0,last=-1,nfunc=0;
      if (sp && sp->basis && ia<(int)sp->basis->set.size())
      {
        Set *set=sp->basis->set[ia]; first=set->ll; last=set->ul; nfunc=set->nco;
      }
      centers << ih << "," << ia << "," << a->label << "," << setprecision(17)
              << a->x << "," << a->y << "," << a->z << ",1," << a->zeff << ","
              << (sp?sp->basisname:"-") << "," << first << "," << last << ","
              << nfunc << "," << sys->HydrogenWavefunction() << "\n";
    }

    ResultTable manifest(qm,"hydrogen_basis_manifest");
    manifest << "basis,source,doi,sha256,spherical,lmax,shell_count,function_count\n";
    if (global && global->basis)
      manifest << global->basisname << ",Yu-Pavosevic-Hammes-Schiffer_Table1_and_CP2K,"
               << "10.1063/5.0009233," << global->basis->nuclear_basis_hash << ",1,"
               << global->basis->LMax() << "," << global->basis->NumberOfShells() << ","
               << (global->hydrogen_hartree_block ? global->basis->nco :
                   (owners.empty()?0:global->basis->nco/(int)owners.size())) << "\n";
  }

  ResultTable blocks(qm,"hydrogen_blocks",mode);
  if (cycle==1)
    blocks << "cycle,center_id,atom_index,atom_label,TrPS,particle_error,density_change_rms,residual_rms,commutator_error,idempotency_error,kinetic,external,electron_hydrogen,hydrogen_hydrogen_coulomb,mean_x,mean_y,mean_z,variance_available,variance,finite,pass\n";
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    if (!sp || sp->type!=HYDROGEN) continue;
    double eh=0.0,hh=0.0;
    for (size_t js=0;js<sys->species.size();js++) if (js!=is)
    {
      const double pair=0.5*(sp->InteractionTrace(js)+sys->species[js]->InteractionTrace(is));
      if (sys->species[js]->type==ELECTRON) eh+=pair;
      if (sys->species[js]->type==HYDROGEN) hh+=0.5*pair;
    }
    if (sp->hydrogen_slater_local) hh=sp->SelfCoulombEnergy();
    const double n=sp->ChargeIntegral();
    const double expected=sp->hydrogen_hartree_block ? 1.0 : sp->TotalNumberOfParticles();
    const double nerr=std::fabs(n-expected);
    const double residual=sp->CommutatorRMSError(ALPHA);
    const double comm=sp->CommutatorError(ALPHA);
    const double idem=sp->IdempotencyError(ALPHA);
    const bool finite=sp->MatricesFinite();
    const bool pass=finite && nerr<mermin_particle_tolerance &&
                    residual<residual_tolerance && idem<1.0e-5;
    double mean[3]; const double variance=sp->PositionVariance(mean);
    blocks << cycle << "," << sp->hydrogen_center_id << ","
           << sp->hydrogen_atom_index << ","
           << (sp->hydrogen_atom_label.empty()?"GLOBAL":sp->hydrogen_atom_label) << ","
           << setprecision(16) << n << "," << nerr << "," << sp->density_change[ALPHA]
           << "," << residual << "," << comm << "," << idem << ","
           << sp->KineticEnergy() << "," << sp->ExternalPotentialEnergy() << ","
           << eh << "," << hh << "," << mean[0] << "," << mean[1] << ","
           << mean[2] << ",1," << variance << "," << (finite?1:0) << ","
           << (pass?1:0) << "\n";
  }

  ResultTable pairs(qm,"hydrogen_pair_interactions",mode);
  if (cycle==1)
    pairs << "cycle,center_i,center_j,distance,overlap_metric,J_ij,K_ij_diagnostic,K_over_J,reciprocity_error,physical_exchange,diagnostic_enabled,diagnostic_time_seconds\n";
  const bool diagnostic=getenv("AGAVE_HYDROGEN_DIAGNOSTIC_K") &&
                        strcmp(getenv("AGAVE_HYDROGEN_DIAGNOSTIC_K"),"0")!=0;
  for (size_t i=0;i<sys->species.size();i++)
  {
    Species *a=sys->species[i];
    if (!a || !a->hydrogen_hartree_block) continue;
    for (size_t j=i+1;j<sys->species.size();j++)
    {
      Species *b=sys->species[j];
      if (!b || !b->hydrogen_hartree_block) continue;
      const double ij=a->InteractionTrace(j),ji=b->InteractionTrace(i);
      const double jpair=0.5*(ij+ji);
      double kdiag=0.0,tdiag=0.0;
      if (diagnostic) { Time timer; kdiag=a->HartreePairExchangeDiagnostic(b); tdiag=timer.Seconds(); }
      const double distance=sys->mol->atom[a->hydrogen_atom_index]->Distance(
                            sys->mol->atom[b->hydrogen_atom_index]);
      pairs << cycle << "," << a->hydrogen_center_id << "," << b->hydrogen_center_id
            << "," << setprecision(16) << distance << "," << a->CrossOverlapMetric(b)
            << "," << jpair << "," << kdiag << ","
            << (std::fabs(jpair)>0.0?std::fabs(kdiag/jpair):0.0) << ","
            << std::fabs(ij-ji) << ",0," << (diagnostic?1:0) << "," << tdiag << "\n";
    }
  }
}

void SCF::WriteTimingReport()
{
  double hf_coulomb=0.0,hf_exchange=0.0,fit_three_center=0.0;
  double g_solve=0.0,grid_exchange=0.0,grid_correlation=0.0,grid_epc=0.0;
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    if (!sp) continue;
    hf_coulomb+=sp->time_coulomb_build;
    hf_exchange+=sp->time_exchange_build;
    fit_three_center+=sp->time_fitting_vector;
    g_solve+=sp->time_fitting_solve;
  }
  if (qm && qm->adft)
  {
    for (size_t is=0;is<qm->adft->time_grid_exchange_species.size();is++)
      grid_exchange+=qm->adft->time_grid_exchange_species[is];
    for (size_t is=0;is<qm->adft->time_grid_correlation_species.size();is++)
      grid_correlation+=qm->adft->time_grid_correlation_species[is];
    for (size_t is=0;is<qm->adft->time_grid_epc_species.size();is++)
      grid_epc+=qm->adft->time_grid_epc_species[is];
    for (size_t is=0;is<qm->adft->time_z_solve_species.size();is++)
      g_solve+=qm->adft->time_z_solve_species[is];
  }
  const double metric_build=(cycle==1 && sys) ? sys->metric_build_seconds : 0.0;
  ios_base::openmode mode=(cycle==1 ? ios::out : ios::out|ios::app);
  ResultTable out(qm,"scf_timing",mode);
  if (cycle==1)
    out << "cycle,total_seconds,total_minutes,density_seconds,fitting_seconds,core_seconds,xc_seconds,two_particle_seconds,three_center_fock_seconds,proton_exact_exchange_seconds,hf_four_center_seconds,energy_checks_seconds,diagonalization_seconds,reporting_seconds,kinetic_trace_seconds,external_trace_seconds,hf_coulomb_seconds,hf_exchange_seconds,adft_fit_three_center_seconds,aux_metric_build_seconds,g_solve_seconds,adft_grid_exchange_seconds,adft_grid_correlation_seconds,adft_epc_seconds,diis_seconds,three_center_fit_shell_triples,three_center_fit_integrals,three_center_fock_shell_triples,three_center_fock_integrals,metric_shell_pairs,metric_integrals,hf_four_center_quartets,proton_exchange_quartets,quartets_evaluated,quartets_screened,screened_fraction,parallel_integrals\n";
  out << cycle << "," << setprecision(16) << time_total << "," << time_total/60.0
      << "," << time_density << "," << time_fitting << "," << time_core
      << "," << time_xc << "," << time_two_particle
      << "," << time_three_center_fock << "," << time_proton_exchange
      << "," << time_hf_four_center << "," << time_energy_checks
      << "," << time_diagonalization << "," << time_reporting
      << "," << time_kinetic_energy << "," << time_external_energy
      << "," << hf_coulomb << "," << hf_exchange
      << "," << fit_three_center << "," << metric_build << "," << g_solve
      << "," << grid_exchange << "," << grid_correlation << "," << grid_epc
      << "," << time_diis
      << "," << three_center_fit_triples << "," << three_center_fit_integrals
      << "," << three_center_fock_triples << "," << three_center_fock_integrals
      << "," << metric_shell_pairs << "," << metric_integrals
      << "," << hf_coulomb_exchange_quartets << "," << proton_exchange_quartets
      << "," << quartets_evaluated << "," << quartets_screened
      << "," << ((quartets_evaluated+quartets_screened)>0 ?
                   double(quartets_screened)/double(quartets_evaluated+quartets_screened) : 0.0)
      << "," << (parallel_integrals?1:0) << "\n";
}

void SCF::WriteEnergyTermTimingReport()
{
  if (!sys) return;
  ios_base::openmode mode=(cycle==1 ? ios::out : ios::out|ios::app);
  ResultTable out(qm,"scf_energy_term_timing",mode);
  if (!out.good()) return;
  if (cycle==1)
    out << "cycle,species,term,energy,time_seconds,integral_count\n";

  if (cycle==1) checkpoint_timing_rows.clear();
  const auto row=[&](const string& species,const char *term,double term_energy,
                     double seconds,long long count)
  {
    ostringstream record;
    record << cycle << "," << species << "," << term << ","
           << setprecision(16) << term_energy << "," << seconds << "," << count;
    out << record.str() << "\n";
    checkpoint_timing_rows.push_back(record.str());
  };

  time_kinetic_energy=0.0;
  time_external_energy=0.0;
  const size_t ns=sys->species.size();
  for (size_t is=0;is<ns;is++)
  {
    Species *sp=sys->species[is];
    if (!sp) continue;
    string label=std::to_string(is)+":"+SpeciesLabel(sp->type);
    if (sp->hydrogen_hartree_block)
      label+="["+sp->hydrogen_atom_label+"]";

    Time kinetic_timer;
    const double kinetic=sp->KineticEnergy();
    const double kinetic_seconds=kinetic_timer.Seconds();
    time_kinetic_energy+=kinetic_seconds;
    row(label,"T",kinetic,kinetic_seconds,0);

    Time external_timer;
    const double external=sp->ExternalPotentialEnergy();
    const double external_seconds=external_timer.Seconds();
    time_external_energy+=external_seconds;
    row(label,"V_EXT",external,external_seconds,0);

    if (qm && qm->adft)
    {
      double coulomb=0.0;
      if (is<qm->adft->fitted_coulomb_self.size())
        coulomb=qm->adft->fitted_coulomb_self[is];
      if (is<qm->adft->fitted_coulomb_pair.size())
        for (size_t js=0;js<qm->adft->fitted_coulomb_pair[is].size();js++)
          if (js!=is) coulomb+=0.5*qm->adft->fitted_coulomb_pair[is][js];
      row(label,"ADFT_COULOMB_3C",coulomb,sp->time_three_center_fock_build,
          sp->three_center_fock_integrals);

      const double x=(is<qm->adft->ex_species.size()) ? qm->adft->ex_species[is] : 0.0;
      const double tx=(is<qm->adft->time_grid_exchange_species.size()) ?
                      qm->adft->time_grid_exchange_species[is] : 0.0;
      const long long nx=(is<qm->adft->grid_exchange_evaluations.size()) ?
                         qm->adft->grid_exchange_evaluations[is] : 0;
      const bool proton=(sp->type==PROTON || sp->type==HYDROGEN);
      row(label,proton ? "X_LDA_PROTON" : "X_LDA",x,tx,nx);

      const double c=(is<qm->adft->ec_same_species.size()) ?
                     qm->adft->ec_same_species[is] : 0.0;
      const double tc=(is<qm->adft->time_grid_correlation_species.size()) ?
                      qm->adft->time_grid_correlation_species[is] : 0.0;
      const long long nc=(is<qm->adft->grid_correlation_evaluations.size()) ?
                         qm->adft->grid_correlation_evaluations[is] : 0;
      row(label,proton ? "C_PROTON" : "C_LDA",c,tc,nc);

      const double epc=(is<qm->adft->epc_species.size()) ? qm->adft->epc_species[is] : 0.0;
      const double tepc=(is<qm->adft->time_grid_epc_species.size()) ?
                        qm->adft->time_grid_epc_species[is] : 0.0;
      const long long nepc=(is<qm->adft->grid_epc_evaluations.size()) ?
                           qm->adft->grid_epc_evaluations[is] : 0;
      row(label,"EPC",epc,tepc,nepc);

      row(label,"FITTING_3C",0.0,sp->time_fitting_vector,
          sp->three_center_fit_integrals);
      const double tz=(is<qm->adft->time_z_solve_species.size()) ?
                      qm->adft->time_z_solve_species[is] : 0.0;
      row(label,"Gx=b",0.0,sp->time_fitting_solve+tz,0);
    }
    else
    {
      double coulomb=sp->SelfCoulombEnergy();
      double electron_h=0.0,hydrogen_h=0.0;
      double electron_h_time=0.0,hydrogen_h_time=0.0;
      long long electron_h_count=0,hydrogen_h_count=0;
      for (size_t js=0;js<ns;js++) if (js!=is)
      {
        const double pair=0.5*(sp->InteractionTrace(js)+
                               sys->species[js]->InteractionTrace(is));
        coulomb+=0.5*pair;
        const double seconds=js<sp->time_coulomb_from.size()?sp->time_coulomb_from[js]:0.0;
        const long long count=js<sp->coulomb_quartets_from.size()?sp->coulomb_quartets_from[js]:0;
        if (sys->species[js]->type==ELECTRON)
        { electron_h+=0.5*pair; electron_h_time+=seconds; electron_h_count+=count; }
        if (sys->species[js]->type==HYDROGEN)
        { hydrogen_h+=0.5*pair; hydrogen_h_time+=seconds; hydrogen_h_count+=count; }
      }
      if (sp->type==HYDROGEN && sys->HydrogenModelActive())
      {
        if (sys->HydrogenSlaterLocal())
        {
          hydrogen_h=sp->SelfCoulombEnergy();
          hydrogen_h_time=is<sp->time_coulomb_from.size()
                          ? sp->time_coulomb_from[is] : 0.0;
          hydrogen_h_count=is<sp->coulomb_quartets_from.size()
                           ? sp->coulomb_quartets_from[is] : 0;
        }
        const double one_body_spherical=cycle==1 ?
          sp->time_spherical_transform_one_body : 0.0;
        const double one_body_exclusive=cycle==1 ?
          std::max(0.0,sp->time_one_body_build-one_body_spherical) : 0.0;
        row(label,"HYDROGEN_ONE_BODY",0.0,one_body_exclusive,0);
        row(label,"ELECTRON_HYDROGEN_J",electron_h,electron_h_time,electron_h_count);
        row(label,"HYDROGEN_HYDROGEN_J",hydrogen_h,hydrogen_h_time,hydrogen_h_count);
        row(label,"HYDROGEN_SPHERICAL_TRANSFORM",0.0,
            sp->time_spherical_transform+one_body_spherical,0);
      }
      else
        row(label,"J",coulomb,sp->time_coulomb_build,
            sp->coulomb_quartets_evaluated);
    }

    row(label,(sp->type==HYDROGEN && sys->HydrogenSlaterLocal()) ?
              "HYDROGEN_EXACT_EXCHANGE" : "K_EXACT",
        sp->ExactExchangeEnergy(),sp->time_exchange_build,
        sp->exchange_quartets_evaluated);
    const double td=(is<time_diagonalization_species.size()) ?
                    time_diagonalization_species[is] : 0.0;
    row(label,sp->type==HYDROGEN ? "HYDROGEN_DIAGONALIZATION" : "DIAGONALIZATION",0.0,td,0);
  }

  row("GLOBAL","AUX_METRIC_G",0.0,
      cycle==1 ? sys->metric_build_seconds : 0.0,
      cycle==1 ? sys->metric_integrals_evaluated : 0);
  row(sys->HydrogenModelActive()?"MULTICOMPONENT_HYDROGEN":"GLOBAL",
      sys->HydrogenModelActive()?"HYDROGEN_DIIS":"DIIS",0.0,time_diis,0);
}

void SCF::WriteCheckpointTiming(std::ostream& out) const
{
  // Embed only rows generated by (or restored into) this SCF object. Reading
  // a process-global CSV here allowed a different calculation in the same
  // directory to contaminate checkpoint provenance.
  out << "TIMING_CSV_SCHEMA cycle,species,term,energy,time_seconds,integral_count\n";
  out << "TIMING_CSV_ROWS " << checkpoint_timing_rows.size() << "\n";
  for (size_t i=0;i<checkpoint_timing_rows.size();i++)
    out << "TIMING_CSV " << checkpoint_timing_rows[i] << "\n";
}

void SCF::RestoreCheckpointTiming(const vector<string>& rows)
{
  checkpoint_timing_rows=rows;
}

void SCF::RestoreThermodynamicState(double restored_entropy,
                                    double restored_free_energy,
                                    double restored_grand_potential)
{
  entropy=restored_entropy;
  free_energy=restored_free_energy;
  grand_potential=restored_grand_potential;
  thermodynamic_potential=(thermal && thermal->Enabled())
                          ? ((thermal->GetEnsemble()==ThermalOccupations::MACROCANON)
                             ? grand_potential : free_energy)
                          : energy;
}

void SCF::WriteProtonAffinityAudit(const char *base_name)
{
  if (!base_name || !sys) return;
  const string base(base_name);
  ofstream out((base+"_proton_affinity_audit.csv").c_str());
  if (!out.good()) return;

  double ea=0.0,eb=0.0,pa=0.0,pb=0.0;
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    if (!sp) continue;
    if (sp->type==ELECTRON) { ea+=sp->npart[ALPHA]; eb+=sp->npart[BETA]; }
    if (sp->type==PROTON || sp->type==HYDROGEN)
    { pa+=sp->npart[ALPHA]; pb+=sp->npart[BETA]; }
  }
  const string checkpoint=Converged() ? base+".agvchk" : base+"_last.agvchk";
  out << "result_base,status,physical_energy_Eh,electron_alpha,electron_beta,electron_total,"
         "proton_alpha,proton_beta,proton_total,proton_x,proton_c,epc,"
         "energy_components_csv,energy_term_timing_csv,checkpoint\n";
  out << base << "," << (Converged()?"CERTIFIED":(failed?"FAILED":"NOT_CERTIFIED"))
      << "," << setprecision(16) << energy << "," << ea << "," << eb << "," << ea+eb
      << "," << pa << "," << pb << "," << pa+pb << "," << proton_exchange_model
      << "," << proton_correlation_model << "," << (qm?qm->epc_functional:"NONE")
      << "," << base << "_energy_components.csv," << base << "_energy_term_timing.csv,"
      << checkpoint << "\n";
}

static bool CopyTextFile(const string& source,const string& target)
{
  ifstream in(source.c_str(),ios::binary);
  if (!in.good()) return false;
  ofstream out(target.c_str(),ios::binary);
  out << in.rdbuf();
  return out.good();
}

bool SCF::SaveResults(const char* base_name)
{
  if (!base_name || strlen(base_name)==0 || energy_history.empty()) return false;
  string base(base_name);
  qm->results.UpdateModel(qm);
  string checkpoint_error;
  if (qm->results.initial_state.empty()) Checkpoint::CaptureInitial(qm,&checkpoint_error);
  bool ok=qm->results.WriteCSV(base,&checkpoint_error);
  ok=qm->results.WriteTeX(base,&checkpoint_error) && ok;
  const string checkpoint_name=base+".agvchk";
  ok=Checkpoint::Save(qm,checkpoint_name.c_str(),&checkpoint_error) && ok;
  if (!checkpoint_error.empty()) cerr << "Output warning: " << checkpoint_error << endl;

  ofstream out((base+"_summary.txt").c_str());
  if (!out.good()) return false;
  out << "AGAVE STATIONARY SCF RESULT\n";
  out << "AGAVE version: " << AGAVE_VERSION_NAME << "\n";
  out << "Result schema: " << AGAVE_RESULT_SCHEMA << "\n";
  sys->WriteProtonSettings(out);
  out << "============================\n";
  out << "Method: " << method << "\n";
  out << "Calculation type: " << (sys->species.size()>1 ? "MULTICOMPONENT" : "SINGLE COMPONENT") << "\n";
  out << "Spin routes:\n";
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    out << "  species " << is << " " << SpeciesLabel(sp->type) << ": "
        << (sp->hydrogen_hartree_block?"Hartree-product centre (1 particle, weight 1)":
            (sp->IsRestrictedSpin()?"restricted closed-shell (1 independent block, multiplicity 2)"
                                  :"unrestricted open-shell (2 independent blocks)")) << "\n";
  }
  out << "Status: " << (Converged()?"CONVERGED AND CERTIFIED":(failed?"FAILED":"NOT CONVERGED")) << "\n";
  out << "Certified final matrices: " << (certified?"YES":"NO") << "\n";
  if (stability) out << "Orbital stability: " << (stability_status.empty()?"NOT EVALUATED":stability_status) << "\n";
  if (retry_config) out << "SCF retry configuration: " << RetryName() << "\n";
  PrintSmearing(out);
  out << AufbauWarning() << HalfFilledWarning();
  if (smear_width>0.0 && MerminEnabled()) out << "SMEAR ignored: Mermin uses Fermi-Dirac occupations\n";
  if (failed) out << "Failure reason: " << failure_reason << "\n";
  out << "Cycles: " << cycle << " / " << max_cycles << "\n";
  out << setprecision(16) << "Final energy: " << energy << "\n";
  out << "Final delta E (diagnostic, Eh): " << error << "\n";
  out << "Final delta " << PotentialSymbol() << " (Eh): " << thermodynamic_error
      << " (convergence tolerance " << tolerance << ")\n";
  out << "Final global residual RMS: " << residual_error << " (tolerance " << residual_tolerance << ")\n";
  out << "Final maximum block residual RMS: " << residual_error_max
      << " (tolerance " << residual_tolerance << ")\n";
  out << "Final maximum AO commutator element: " << residual_element_max
      << " (diagnostic only)\n";
  out << "Final density change guard: " << density_error << " (guard " << density_tolerance << ")\n";
  out << "DIIS: " << (diis_enabled?"enabled":"disabled") << " start=" << diis_start << " history=" << diis_size << "\n";
  out << "Integral screening: " << (screening_enabled?"enabled":"disabled") << " tolerance=" << screening_tolerance << "\n";
  out << "Fock damping: " << (fock_damping_enabled?"ON":"OFF") << "\n";
  out << "Fock mixing parameter: " << mixing << "\n";
  out << "DIIS final event: " << diis_event << "\n";
  if (diis)
  {
    out << "DIIS final history size: " << diis->HistorySize() << "\n";
    out << "DIIS final max coefficient: " << diis->LastMaxCoefficient() << "\n";
    out << "DIIS final condition proxy: " << diis->LastConditionProxy() << "\n";
  }
  if (sys->adpt_kernel_rho_min>0.0) out << "ADPT kernel rho_min: " << sys->adpt_kernel_rho_min << " (f_xc smoothed below it in every ADPT response)\n";
  out << "Proton exchange model in ADFT: " << proton_exchange_model << "\n";
  out << "Proton correlation model: " << proton_correlation_model << "\n";
  if (thermal && thermal->Enabled())
  {
    out << "Mermin finite-temperature DFT: ON\n";
    out << "Mermin ensemble: " << MerminEnsembleName() << "\n";
    out << "Spin constraint: " << MerminSpinConstraintName() << "\n";
    out << "Temperature (K): " << thermal->Temperature() << "\n";
    out << "Chemical potential alpha/beta: " << thermal->ChemicalPotential(ALPHA)
        << "/" << thermal->ChemicalPotential(BETA) << "\n";
    out << "Charge/spin chemical potentials mu/h_s: "
        << 0.5*(thermal->ChemicalPotential(ALPHA)+thermal->ChemicalPotential(BETA)) << "/"
        << 0.5*(thermal->ChemicalPotential(ALPHA)-thermal->ChemicalPotential(BETA)) << "\n";
    out << "Average particles alpha/beta: " << thermal->OccupationSumStored(ALPHA)
        << "/" << thermal->OccupationSumStored(BETA) << "\n";
    out << "Magnetization Nalpha-Nbeta: " << thermal->Magnetization() << "\n";
    out << "Entropy (Eh/K): " << entropy << "\n";
    out << "Helmholtz free energy A (Eh): " << free_energy << "\n";
    out << "Grand potential Omega (Eh): " << grand_potential << "\n";
    out << "Convergence potential " << PotentialSymbol() << " (Eh): " << thermodynamic_potential
        << "  d" << PotentialSymbol() << "=" << thermodynamic_error << "\n";
    out << "Chemical-potential solver tolerance: " << thermal->ChemicalPotentialTolerance() << "\n";
    out << "CANON_FD particle tolerance: " << mermin_particle_tolerance << "\n";
    out << "Thermal XC model: ZERO-T XC APPROXIMATION (Dirac-VWN evaluated on thermal density)\n";
  }
  out << "EPC functional: " << (qm?qm->epc_functional:"NONE") << "\n";
  const string warning=RunArchive::ModelWarning(qm);
  if (!warning.empty()) out << "WARNING: " << warning << "\n";
  out << "Nuclear repulsion: " << (sys->mol?sys->mol->NuclearRepulsionEnergy():0.0) << "\n";
  if (qm->adft)
  {
    out << "ADFT grid: " << qm->grid_radial << "x" << qm->grid_angular << " radial=" << qm->GridRadialName() << "\n";
    out << "Auxiliary basis: " << (sys?sys->AuxiliaryBasisName():"NONE") << "\n";
    out << "Auxiliary metric rank: " << (sys?sys->auxiliary_metric_rank:0) << "\n";
    out << "Auxiliary metric relative cutoff: " << (sys?sys->auxiliary_metric_threshold:0.0) << "\n";
    out << "Variational fitted Coulomb total: " << qm->adft->fitted_coulomb_total << "\n";
    out << "ADFT Coulomb lower bound: " << qm->adft->minmax_lower << "\n";
    out << "ADFT Coulomb upper bound: " << qm->adft->minmax_upper << "\n";
    out << "ADFT MinMax gap: " << qm->adft->minmax_gap
        << " (tolerance " << minmax_tolerance << ", pass " << (adft_minmax_pass?"YES":"NO") << ")\n";
    out << "ADFT fitting residual RMS: " << qm->adft->fitting_residual_rms
        << " (tolerance " << fit_tolerance << ", pass " << (adft_fit_pass?"YES":"NO") << ")\n";
    out << "ADFT total auxiliary projection residual electron: " << qm->adft->total_z_residual_e << "\n";
    out << "ADFT total auxiliary projection residual proton: " << qm->adft->total_z_residual_p << "\n";
  }
  out << "\n";

  vector<double> cross(sys->species.size(),0.0);
  for (size_t i=0;i<sys->species.size();i++)
    for (size_t j=i+1;j<sys->species.size();j++)
    {
      double ep=0.0;
      if (qm->adft && i<qm->adft->fitted_coulomb_pair.size() &&
          j<qm->adft->fitted_coulomb_pair[i].size())
        ep=qm->adft->fitted_coulomb_pair[i][j];
      else
        ep=0.5*(sys->species[i]->InteractionTrace(j)+sys->species[j]->InteractionTrace(i));
      cross[i]+=0.5*ep; cross[j]+=0.5*ep;
    }
  out << "ENERGY BY QUANTUM SPECIES\n";
  out << "-------------------------\n";
  double rec=sys->mol?sys->mol->NuclearRepulsionEnergy():0.0;
  for (size_t i=0;i<sys->species.size();i++)
  {
    Species *sp=sys->species[i];
    double k=sp->KineticEnergy(),v=sp->ExternalPotentialEnergy();
    double j=(qm->adft && i<qm->adft->fitted_coulomb_self.size()) ?
               qm->adft->fitted_coulomb_self[i] : sp->SelfCoulombEnergy();
    double x=sp->ExactExchangeEnergy();
    double dftx=0.0,csame=0.0,ccross=0.0;
    if (qm->adft)
    {
      if (i<qm->adft->ex_species.size()) dftx=qm->adft->ex_species[i];
      if (i<qm->adft->ec_same_species.size()) csame=qm->adft->ec_same_species[i];
      if (i<qm->adft->ec_pair.size())
        for (size_t jj=0;jj<qm->adft->ec_pair[i].size();jj++)
          if (jj!=i) ccross+=0.5*qm->adft->ec_pair[i][jj];
    }
    double total=k+v+j+x+dftx+csame+ccross+cross[i]; rec+=total;
    out << "Species " << i << " " << SpeciesLabel(sp->type) << "\n";
    out << "  basis: " << sp->basisname << "\n";
    out << "  particles alpha/beta: " << sp->ParticleText(ALPHA) << "/" << sp->ParticleText(BETA) << "\n";
    out << "  Tr(P_alpha S): " << sp->ParticleNumber(ALPHA) << "\n";
    out << "  Tr(P_beta S): " << sp->ParticleNumber(BETA) << "\n";
    out << "  kinetic: " << k << "\n";
    out << "  external potential: " << v << "\n";
    out << "  self Coulomb: " << j << "\n";
    out << "  exact exchange: " << x << "\n";
    out << "  DFT exchange: " << dftx << "\n";
    out << "  same-species correlation: " << csame << "\n";
    out << "  allocated cross-species correlation: " << ccross << "\n";
    out << "  allocated cross-species Coulomb interaction: " << cross[i] << "\n";
    out << "  allocated species total: " << total << "\n";
  }
  out << "\nReconstructed total: " << rec << "\n";
  out << "Energy reconstruction error: " << std::fabs(rec-energy) << "\n";
  out << "\nResult files:\n  " << base << ".energy.csv\n  " << base
      << ".timers.csv\n  " << base << ".certification.csv\n  " << base << ".agvchk\n";
  return ok && out.good();
}

void SCF::RestoreVisualizationState(double restored_energy,bool converged,
                                    int restored_cycle,bool restored_failed,
                                    const char *termination)
{
  energy=restored_energy;
  cycle=std::max(0,restored_cycle);
  matrix_cache_cycle=-1; // a restored cycle number may equal the one cached by an earlier run
  error=0.0;
  residual_error=0.0;
  residual_error_max=0.0;
  density_error=0.0;
  density_error_max=0.0;
  convergence_streak=converged ? convergence_streak_required : 0;
  certified=converged;
  if (converged || cycle>=15) positron_hold=false;
  certification_mode=false;
  failed=restored_failed && !converged;
  if (termination && termination[0])
  {
    strncpy(failure_reason,termination,sizeof(failure_reason)-1);
    failure_reason[sizeof(failure_reason)-1]='\0';
  }
  else failure_reason[0]='\0';
  energy_history.clear(); error_history.clear(); density_history.clear(); residual_history.clear();
  residual_max_history.clear();
  energy_history.push_back(energy); error_history.push_back(error);
  density_history.push_back(density_error); residual_history.push_back(residual_error);
  residual_max_history.push_back(residual_error_max);
}


double SCF::BuildRTFock(const double *efield)
{
  // Build a physical adiabatic ADFT Fock/Kohn-Sham matrix for a supplied
  // real-time trial density.  No diagonalization, DIIS, density mixing or
  // SCF convergence logic is invoked here.
  if (!qm || !sys || !qm->adft) return std::numeric_limits<double>::quiet_NaN();

  for (size_t is=0;is<sys->species.size();is++)
    sys->species[is]->EvaluateFittingCoefficients();

  for (size_t is=0;is<sys->species.size();is++)
    sys->species[is]->FockFromCore();

  qm->adft->PotentialAndEnergy();

  for (size_t is=0;is<sys->species.size();is++)
    sys->species[is]->TwoParticleMatrixDF(false);

  // The stationary functional energy is evaluated before adding the explicit
  // time-dependent electric field. RTADFT reports the field coupling
  // separately as -E(t).mu(t), avoiding the 1/2 factor implicit in the
  // ordinary SCF trace expression when a field is added only to F.
  const double field_free=Energy();

  for (size_t is=0;is<sys->species.size();is++)
    sys->species[is]->AddElectricFieldToFock(efield);

  return field_free;
}

double SCF::Energy()
{
  double energy = sys->Energy();
  if (qm->adft) energy += qm->adft->exc;
  return energy;
}

double SCF::PhysicalEnergy(void) const
{
  return energy;
}

double SCF::OptimizationEnergy(void) const
{
  return MerminEnabled() ? free_energy : energy;
}

double SCF::Error()
{
  return error;
}

double SCF::DensityError() { return density_error; }
double SCF::Tolerance() { return tolerance; }
double SCF::DensityTolerance() { return density_tolerance; }
double SCF::ResidualTolerance() { return residual_tolerance; }
double SCF::ResidualError() { return residual_error; }
bool SCF::DIISEnabled() { return diis_enabled; }
bool SCF::ScreeningEnabled() { return screening_enabled; }
double SCF::ScreeningTolerance() { return screening_tolerance; }
bool SCF::ParallelIntegrals() { return parallel_integrals; }
bool SCF::ProtonExactExchange() { return proton_exact_exchange; }
const char* SCF::ProtonExchangeModel() const { return proton_exchange_model; }
const char* SCF::ProtonCorrelationModel() const { return proton_correlation_model; }
double SCF::Mixing() { return mixing; }
int SCF::Cycle() { return cycle; }
int SCF::MaxCycles() { return max_cycles; }
bool SCF::Failed() { return failed; }
const char* SCF::FailureReason() { return failure_reason; }
const vector<double>& SCF::EnergyHistory() const { return energy_history; }
const vector<double>& SCF::ErrorHistory() const { return error_history; }
const vector<double>& SCF::DensityHistory() const { return density_history; }
const vector<double>& SCF::ResidualHistory() const { return residual_history; }
const vector<double>& SCF::MaximumResidualHistory() const { return residual_max_history; }
const vector<double>& SCF::FitHistory() const { return fit_history; }
const vector<double>& SCF::MinMaxHistory() const { return minmax_history; }


void SCF::ChangeMethod(const char *new_method)
{
  strcpy(method,new_method);
}

void SCF::EnableRT(bool usert)
{
  rt = usert;
}



int SCF::DIISStart() const { return diis_start; }
int SCF::DIISSize() const { return diis_size; }
double SCF::FitTolerance() const { return fit_tolerance; }
double SCF::MinMaxTolerance() const { return minmax_tolerance; }
int SCF::ROKSShiftCycle() const
{
  for (Species *sp:sys->species) if (sp->IsROKS()) return roks_shift_cycle;
  return -1;
}
double SCF::ScreenedPercent() const
{
  const long long all=quartets_evaluated+quartets_screened;
  return all>0 ? 100.0*quartets_screened/all : -1.0;
}
double SCF::ParticleError() const
{
  double worst=-1.0;
  for (Species *sp:sys->species)
  {
    if (thermal && thermal->Enabled() && sp->type==ELECTRON && !thermal->ParticleConstraintAppliesPerSpin()) continue;
    const int blocks=sp->hydrogen_hartree_block ? sp->ActiveSpinBlocks() : sp->nspin;
    for (int i=0;i<blocks;i++) worst=std::max(worst,std::fabs(sp->ParticleNumber(i)-sp->ParticleTarget(i)));
  }
  return worst;
}
bool SCF::FockDampingEnabled() const { return fock_damping_enabled; }
bool SCF::MerminEnabled() const { return thermal && thermal->Enabled(); }
double SCF::MerminTemperature() const { return thermal ? thermal->Temperature() : 0.0; }
const char* SCF::MerminEnsembleName() const
{
  if (!thermal) return "DISABLED";
  if (thermal->GetEnsemble()==ThermalOccupations::MACROCANON) return "MACROCANON";
  if (thermal->GetEnsemble()==ThermalOccupations::CANON_FD) return "CANON_FD";
  if (thermal->GetEnsemble()==ThermalOccupations::CANONICO) return "CANONICO";
  return "DISABLED";
}
double SCF::MerminChemicalPotential(int spin) const
{ return thermal ? thermal->ChemicalPotential(spin) : 0.0; }
const char* SCF::MerminSpinConstraintName(void) const
{
  return (thermal && thermal->GetSpinConstraint()==ThermalOccupations::FREE_MAGNETIZATION)
       ? "FREE" : "FIXED";
}
double SCF::MerminEntropy(void) const { return entropy; }
double SCF::MerminFreeEnergy(void) const { return free_energy; }
double SCF::MerminGrandPotential(void) const { return grand_potential; }
double SCF::ThermodynamicPotential(void) const { return thermodynamic_potential; }
int SCF::PotentialKind(void) const
{ return !(thermal && thermal->Enabled()) ? 0 : thermal->GetEnsemble()==ThermalOccupations::MACROCANON ? 2 : 1; }
double SCF::ThermodynamicError(void) const { return thermodynamic_error; }
double SCF::MerminAverageParticles(int spin) const
{ return thermal ? thermal->OccupationSumStored(spin) : 0.0; }
double SCF::MerminMagnetization(void) const
{ return thermal ? thermal->Magnetization() : 0.0; }
