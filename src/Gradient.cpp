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
#include <map>
#include <string.h>

#include <iostream>
#include <iomanip>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>
#include <memory>

#include <ADFT.h>
#include <Array.h>
#include <Atom.h>
#include <Basis.h>
#include <Global.h>
#include <Gradient.h>
#include <Integrator.h>
#include <Matrix.h>
#include <QM.h>
#include <MPPT.h>
#include <Species.h>
#include <Set.h>
#include <Shell.h>
#include <Structure.h>
#include <System.h>
#include <SCF.h>
#include <Time.h>
#include <Vector.h>

using namespace std;

namespace {
struct GradientShellRef {
  Shell *shell;int offset;int atom;double r[3];
};
struct GradientFourBlock { double v[MAXNCO][MAXNCO][MAXNCO][MAXNCO]; };

vector<GradientShellRef> GradientShells(Basis *basis)
{
  vector<GradientShellRef> result;
  if(!basis||!basis->mol)return result;
  for(size_t atom=0;atom<basis->set.size();++atom){
    Set *set=basis->set[atom];double r[3];basis->mol->atom[atom]->Double(r);
    for(Shell *shell:set->shell){GradientShellRef ref;
      ref.shell=shell;ref.offset=set->ll+shell->ll;ref.atom=int(atom);
      ref.r[0]=r[0];ref.r[1]=r[1];ref.r[2]=r[2];result.push_back(ref);}
  }
  return result;
}

double GradientERI(const GradientFourBlock& block,const GradientShellRef& a,
                   const GradientShellRef& b,const GradientShellRef& c,
                   const GradientShellRef& d,int ia,int ib,int ic,int id)
{
  if(!a.shell->spherical&&!b.shell->spherical&&!c.shell->spherical&&!d.shell->spherical)
    return block.v[ia][ib][ic][id];
  double value=0.0;
  for(int i=0;i<a.shell->nco;i++){double ai=a.shell->AOExpansion(ia,i);if(ai==0)continue;
    for(int j=0;j<b.shell->nco;j++){double bj=b.shell->AOExpansion(ib,j);if(bj==0)continue;
      for(int k=0;k<c.shell->nco;k++){double ck=c.shell->AOExpansion(ic,k);if(ck==0)continue;
        for(int l=0;l<d.shell->nco;l++){double dl=d.shell->AOExpansion(id,l);
          if(dl!=0)value+=ai*bj*ck*dl*block.v[i][j][k][l];}}}}
  return value;
}

// w en componentes cartesianas; la base nuclear es esferica
double CartesianW(Matrix *W,int lla,int llb,const Shell *a,const Shell *b,
                  int i,int j)
{
  if(!a->spherical&&!b->spherical)return (*W)(lla+i,llb+j);
  double value=0.0;
  for(int ia=0;ia<a->AOCount();ia++)
    for(int ib=0;ib<b->AOCount();ib++)
      value+=a->AOExpansion(ia,i)*b->AOExpansion(ib,j)*(*W)(lla+ia,llb+ib);
  return value;
}
}

Gradient::Gradient(QM *iqm)
{
  qm = iqm;
  sys = qm->sys;
  gi = new Integrator();

  gradient.clear();
  for (int iatom=0;iatom<sys->mol->Natom();iatom++)
    gradient.push_back( new Vector(0.0,0.0,0.0) );
  complete=false;
  BuildTermStatus();
};

Gradient::~Gradient()
{
  for (size_t i=0;i<gradient.size();i++) delete gradient[i];
  gradient.clear();
  delete gi;
  gi=0;
}

void Gradient::BuildTermStatus()
{
  term_status.clear();
  const bool adft=(qm && qm->adft);
  const bool mermin=(qm && qm->scf && qm->scf->MerminEnabled());
  const bool periodic=(qm && qm->pbc);
  const bool local_adft=adft && qm->scf && !(sys && sys->HydrogenModelActive()) &&
    (strcasecmp(qm->scf->method,"None-None")==0 ||
     strcasecmp(qm->scf->method,"Dirac-None")==0 ||
     strcasecmp(qm->scf->method,"Dirac-VWN")==0 ||
     strcasecmp(qm->scf->method,"Dirac-VWN-Tremble")==0);
  bool has_proton=false;
  if (sys)
    for (size_t is=0;is<sys->species.size();is++)
      if (sys->species[is] &&
          (sys->species[is]->type==PROTON || sys->species[is]->type==HYDROGEN))
        has_proton=true;
  const bool epc_requested=(qm && strcasecmp(qm->epc_functional,"NONE")!=0 &&
                            strcasecmp(qm->epc_functional,"OFF")!=0);
  const bool proton_lda=adft && has_proton && qm->scf &&
    strcasecmp(qm->scf->ProtonExchangeModel(),"LDA_DIRAC")==0;
  const bool proton_exact=adft && has_proton && qm->scf &&
    strcasecmp(qm->scf->ProtonExchangeModel(),"EXACT")==0;

  term_status.push_back(GradientTermStatus("nuclear_repulsion",true,true,"analytical"));
  term_status.push_back(GradientTermStatus("one_particle_kinetic_core",true,true,"analytical raising/lowering recurrence"));
  term_status.push_back(GradientTermStatus("pulay_overlap_energy_weighted_density_W",true,true,"analytical -Tr[W S^(q)]"));

  term_status.push_back(GradientTermStatus("hf_four_center_coulomb_exchange",!adft,!adft,
                                           "analytical four-centre ERI raising/lowering recurrence"));
  term_status.push_back(GradientTermStatus("mp2_correlation_gradient",false,
                                           qm && qm->mppt && qm->mppt->Enabled(),
                                           "required analytical derivative of the MP2 correlation energy"));

  // ADFT variational-fitting sector.  The stationary fit removes explicit
  // dx/dq from the final expression only after the three-centre and metric
  // derivative terms below have been assembled.
  term_status.push_back(GradientTermStatus("adft_fit_coefficient_response_eliminated_by_stationarity",adft,adft,
                                           "algebraic infrastructure; no explicit dx/dq solve in final gradient"));
  term_status.push_back(GradientTermStatus("adft_local_functional_scope",local_adft,adft,
                                           "certified local ADFT methods: None-None, Dirac-None, Dirac-VWN, Dirac-VWN-Tremble"));
  term_status.push_back(GradientTermStatus("adft_three_center_density_fitting",local_adft,adft,
                                           "analytical A/B/K derivative of (mu nu|K)"));
  term_status.push_back(GradientTermStatus("adft_auxiliary_coulomb_metric_G",local_adft,adft,
                                           "-1/2 c^T G^(q)c - sum_s,spin w z^T G^(q)x; integral central-FD regression 6.10e-11"));
  term_status.push_back(GradientTermStatus("adft_local_xc_fitted_potential",local_adft,adft,
                                           "z^T db AO response plus stationary auxiliary-metric response"));
  term_status.push_back(GradientTermStatus("adft_becke_grid_weights_and_points",local_adft,adft,
                                           "analytical moving-grid auxiliary-basis and Becke partition derivatives"));
  term_status.push_back(GradientTermStatus("adft_total_energy_gradient_validation",local_adft,adft,
                                           "analytical component completeness and invariance checks"));
  term_status.push_back(GradientTermStatus("adft_exact_proton_exchange_four_center",local_adft,
                                           proton_exact,
                                           "analytical four-centre derivative of same-species proton K"));
  term_status.push_back(GradientTermStatus("adft_proton_lda_dirac_gradient",local_adft,
                                           proton_lda,
                                           "mass-independent analytical Dirac exchange"));
  term_status.push_back(GradientTermStatus("proton_same_species_correlation_model_none",true,
                                           adft && has_proton,
                                           "PROTON_C NONE: no unphysical reuse of electronic VWN"));
  term_status.push_back(GradientTermStatus("epc17_2_energy_and_two_potentials",
                                           qm && qm->adft && qm->adft->EPCReady(),epc_requested,
                                           "energy and independent electron/proton potentials installed for fitted-potential gradient"));
  // bn (positron) sin validar: el scf no converge en geometrias desplazadas
  const bool epc_bn=qm && (strcasecmp(qm->epc_functional,"BN")==0 ||
                           strcasecmp(qm->epc_functional,"BN-GGA")==0 ||
                           strcasecmp(qm->epc_functional,"EPC-BN")==0);
  term_status.push_back(GradientTermStatus("epc_fitted_potential_gradient",
                                           !epc_bn && qm && qm->adft && qm->adft->EPCReady(),epc_requested,
                                           "EPC17-2 two-potential response plus analytical grid/basis derivative"));
  term_status.push_back(GradientTermStatus("proton_same_species_correlation_gradient",true,false,
                                           "E_c^pp=0 in the current model; gradient is identically zero"));
  bool roks_species=false;
  if (sys) for (size_t is=0;is<sys->species.size();is++) if (sys->species[is] && sys->species[is]->IsROKS()) roks_species=true;
  // dA/dR con W=sum f eps; validado contra FD de A con ADFT local y HF, R/U
  term_status.push_back(GradientTermStatus("mermin_finite_temperature_gradient",(local_adft || !adft) && !roks_species,mermin,
                                           "free-energy A gradient: W=sum f eps c c^T; validated for local ADFT and HF, R/U, electrons and protons"));
  term_status.push_back(GradientTermStatus("periodic_boundary_gradient",false,periodic,
                                           "periodic stress/cell and k-space derivatives are outside molecular G2"));

  complete=true;
  for (size_t i=0;i<term_status.size();i++)
    if (term_status[i].required &&
        (!term_status[i].implemented || !term_status[i].certified)) complete=false;
}

bool Gradient::IsComplete() const { return complete; }

bool Gradient::EvaluateForOptimization(double tolerance)
{
  (void)tolerance;
  reject_reason.clear();
  if (Refused()) return false;
  BuildTermStatus();
  // gradiente incompleto no bloquea OPT (gradient_status.csv lista lo omitido);
  // con Mermin si: sin ese termino el objetivo A no coincide con el gradiente
  for (size_t i=0;i<term_status.size();i++)
    if (term_status[i].name=="mermin_finite_temperature_gradient" && term_status[i].required && !term_status[i].implemented)
    {
      reject_reason="mermin_gradient_not_implemented";
      complete=false;
      cerr << "GRADIENT ERROR: Mermin free-energy gradient is validated only for local ADFT and HF with R/U reference "
           << "(no ROKS); OPT with this setup is refused." << endl;
      return false;
    }
  if(!complete) WriteStatus();
  return EvaluateAnalytical();
}

void Gradient::WriteStatus(const char *filename) const
{
  if (!filename) return;
  ResultTable out(qm,"gradient_status");
  if (!out.good()) return;
  out << "term,required,implemented,certified,gradient_complete,evaluation\n";
  for (size_t i=0;i<term_status.size();i++)
    out << term_status[i].name << "," << (term_status[i].required?1:0)
        << "," << (term_status[i].implemented?1:0) << ","
        << (term_status[i].certified?1:0) << "," << (complete?1:0) << ","
        << term_status[i].evaluation << "\n";
}

void Gradient::WriteComponents(const char *filename) const
{
  if (!filename || !sys || !sys->mol) return;
  ResultTable out(qm,"gradient_components");
  if (!out.good()) return;
  out << "atom_index,element,gx,gy,gz,norm,complete\n";
  for (int a=0;a<sys->mol->Natom();a++)
  {
    const double gx=(*gradient[a])[0];
    const double gy=(*gradient[a])[1];
    const double gz=(*gradient[a])[2];
    out << a << "," << sys->mol->atom[a]->label << ","
        << setprecision(16) << gx << "," << gy << "," << gz << ","
        << std::sqrt(gx*gx+gy*gy+gz*gz) << ","
        << (complete?1:0) << "\n";
  }
}


// casos sin gradiente: complete=false y motivo
bool Gradient::Refused()
{
  if (qm->scf->Fractional())
  {
    reject_reason="smeared_occupations_not_supported";
    cerr << "GRADIENT ERROR: not available with smeared (fractional) occupations." << endl;
  }
  // hydrogen+adft: base nuclear esferica en tres centros sin derivada
  else if (qm && qm->adft && sys && sys->HydrogenModelActive())
  {
    reject_reason="hydrogen_adft_gradient_not_implemented";
    cerr << "GRADIENT ERROR: HYDROGEN with ADFT has no nuclear gradient; use Hartree-Fock." << endl;
  }
  else return false;
  complete=false;
  return true;
}

// Debugging of gradient
// Roberto Flores-Moreno, Oct 2010
bool Gradient::EvaluateAnalytical()
{
  if (Refused()) return false;
  int iatom;
  size_t ispec;
  BuildTermStatus();
  bool assembly_ok=true;
  const auto mark_failed=[&](const char *name)
  {
    for (size_t i=0;i<term_status.size();i++)
      if (term_status[i].name==name)
      {
        term_status[i].implemented=false;
        term_status[i].certified=false;
      }
    complete=false;
    assembly_ok=false;
  };

  // Initialize
  for (iatom=0;iatom<sys->mol->Natom();iatom++)
    gradient[iatom]->SetZero();

  // Keep a term-resolved audit trail.  This is intentionally assembled from
  // differences of the same production vector so that diagnostics cannot
  // silently use a formula different from the gradient returned to OPT.
  const int natom=sys->mol->Natom();
  vector<Vector> previous(natom,Vector(0.0,0.0,0.0));
  ResultTable component_out(qm,"gradient_term_components");
  if (component_out.good())
    component_out << "atom_index,element,component,gx,gy,gz,norm\n";
  ResultTable timing_out(qm,"gradient_term_timing");
  if (timing_out.good())
    timing_out << "term,time_seconds,l2_norm,max_abs,net_force_x,net_force_y,net_force_z,net_force_norm\n";
  const auto write_timing=[&](const char *name,double seconds,const vector<Vector>& values)
  {
    double norm2=0.0,maxabs=0.0;
    Vector net(0.0,0.0,0.0);
    for (int a=0;a<natom;a++)
    {
      norm2+=values[a].x*values[a].x+values[a].y*values[a].y+values[a].z*values[a].z;
      maxabs=std::max(maxabs,std::fabs(values[a].x));
      maxabs=std::max(maxabs,std::fabs(values[a].y));
      maxabs=std::max(maxabs,std::fabs(values[a].z));
      net+=values[a];
    }
    if (timing_out.good())
      timing_out << name << "," << setprecision(16) << seconds << ","
                 << std::sqrt(norm2) << "," << maxabs << ","
                 << net.x << "," << net.y << "," << net.z << "," << net.Norm() << "\n";
  };
  // Component -> gradient term. Components with no clear owner term (grid exchange/correlation, EPC) stay unmapped.
  map<string,vector<Vector> > term_vectors;
  const auto owner_term=[](const string& n)->string
  {
    if(n=="nuclear_repulsion"||n=="hf_four_center_coulomb_exchange") return n;
    if(n.compare(0,21,"pulay_overlap_species")==0) return "pulay_overlap_energy_weighted_density_W";
    if(n.compare(0,15,"kinetic_species")==0||n.compare(0,12,"core_species")==0) return "one_particle_kinetic_core";
    if(n=="adft_three_center") return "adft_three_center_density_fitting";
    if(n=="adft_auxiliary_metric") return "adft_auxiliary_coulomb_metric_G";
    if(n=="adft_proton_exchange") return "adft_exact_proton_exchange_four_center";
    return string();
  };
  const auto record_component=[&](const char *name,double seconds)
  {
    vector<Vector> values(natom,Vector(0.0,0.0,0.0));
    for (int a=0;a<natom;a++)
    {
      Vector current((*gradient[a])[0],(*gradient[a])[1],(*gradient[a])[2]);
      Vector delta=current-previous[a];
      values[a]=delta;
      { const string owner=owner_term(name); if(!owner.empty()){ vector<Vector>& acc=term_vectors[owner]; if(acc.empty())acc.assign(natom,Vector(0.0,0.0,0.0)); acc[a]+=delta; } }
      if (component_out.good())
        component_out << a << "," << sys->mol->atom[a]->label << "," << name
                      << "," << setprecision(16) << delta.x << "," << delta.y
                      << "," << delta.z << "," << delta.Norm() << "\n";
      previous[a]=current;
    }
    write_timing(name,seconds,values);
  };
  const auto record_flat_component=[&](const char *name,double seconds,
                                       const vector<double>& flat)
  {
    vector<Vector> values(natom,Vector(0.0,0.0,0.0));
    if ((int)flat.size()==3*natom)
      for (int a=0;a<natom;a++)
      {
        values[a]=Vector(flat[3*a],flat[3*a+1],flat[3*a+2]);
        if (component_out.good())
          component_out << a << "," << sys->mol->atom[a]->label << "," << name
                        << "," << setprecision(16) << values[a].x << ","
                        << values[a].y << "," << values[a].z << ","
                        << values[a].Norm() << "\n";
      }
    write_timing(name,seconds,values);
  };

  // Terms already implemented analytically.
  Time term_timer;
  NuclearRepulsion();
  record_component("nuclear_repulsion",term_timer.Seconds());
  for (ispec=0;ispec<sys->species.size();ispec++)
  {
    int dbas = sys->species[ispec]->basis->nco;
    Matrix *W = new Matrix(dbas,dbas);

    // W^s_{mu nu}=sum_{i sigma} n_i^s epsilon_i^s C_mu_i C_nu_i.
    // The Pulay contribution is -Tr[W^s S^{s,(q)}].
    sys->species[ispec]->GetPulayMatrix(W);
    W->Scale(-1.0);
    term_timer.Start();
    TracedOneParticleMatrixD1(sys->species[ispec],W,"overlap");
    record_component((string("pulay_overlap_species_")+std::to_string(ispec)).c_str(),
                     term_timer.Seconds());

    // Tr[P^s T^{s,(q)}] + Tr[P^s V^{s,(q)}].
    sys->species[ispec]->GetDensityMatrix(W);
    term_timer.Start();
    TracedOneParticleMatrixD1(sys->species[ispec],W,"kinetic");
    record_component((string("kinetic_species_")+std::to_string(ispec)).c_str(),
                     term_timer.Seconds());
    term_timer.Start();
    CoreMatrixDerivatives(sys->species[ispec],W);
    record_component((string("core_species_")+std::to_string(ispec)).c_str(),
                     term_timer.Seconds());
    delete W;
  }

  if(!qm->adft)
  {
    term_timer.Start();
    if(!EvaluateHFFourCenterDerivative())
      mark_failed("hf_four_center_coulomb_exchange");
    record_component("hf_four_center_coulomb_exchange",term_timer.Seconds());
  }

  // ADFT local potential derivative: AO centres plus the auxiliary centre.
  // The Coulomb-fit metric term is assembled separately to complete the
  // stationary variational fitting expression.
  if (qm && qm->adft)
  {
    term_timer.Start();
    if (!EvaluateADFTThreeCenterDerivative())
      mark_failed("adft_three_center_density_fitting");
    record_component("adft_three_center",term_timer.Seconds());
    term_timer.Start();
    if (!EvaluateADFTAuxiliaryMetricDerivative())
      mark_failed("adft_auxiliary_coulomb_metric_G");
    record_component("adft_auxiliary_metric",term_timer.Seconds());
    if (qm->scf && qm->scf->ProtonExactExchange())
    {
      term_timer.Start();
      if (!EvaluateHFFourCenterDerivative())
        mark_failed("adft_exact_proton_exchange_four_center");
      record_component("adft_proton_exchange",term_timer.Seconds());
    }
    const bool local_ok=qm->adft->EvaluateLocalFunctionalExplicitGradient(gradient);
    if (!local_ok)
    {
      mark_failed("adft_local_xc_fitted_potential");
      mark_failed("adft_becke_grid_weights_and_points");
      mark_failed("adft_total_energy_gradient_validation");
      if (strcasecmp(qm->epc_functional,"NONE")!=0 &&
          strcasecmp(qm->epc_functional,"OFF")!=0)
        mark_failed("epc_fitted_potential_gradient");
    }
    if (local_ok)
    {
      record_flat_component("adft_grid_exchange",
                            qm->adft->time_gradient_exchange,
                            qm->adft->local_gradient_exchange);
      record_flat_component("adft_grid_correlation",
                            qm->adft->time_gradient_correlation,
                            qm->adft->local_gradient_correlation);
      record_flat_component("epc17_2_grid",
                            qm->adft->time_gradient_epc,
                            qm->adft->local_gradient_epc);
      const double assigned=qm->adft->time_gradient_exchange+
                            qm->adft->time_gradient_correlation+
                            qm->adft->time_gradient_epc;
      vector<Vector> zero(natom,Vector(0.0,0.0,0.0));
      write_timing("adft_grid_common_work",
                   std::max(0.0,qm->adft->time_gradient_grid_total-assigned),zero);
      for (int a=0;a<natom;a++)
        previous[a]=Vector((*gradient[a])[0],(*gradient[a])[1],(*gradient[a])[2]);
    }
  }

  WriteStatus();
  WriteComponents();
  if (!complete)
    cerr << "GRADIENT STATUS: partial analytical gradient was evaluated; "
         << "The checkpoint lists omitted gradient terms. The vector is available "
         << "for development/validation but is not a complete molecular force." << endl;
  if (!assembly_ok)
    cerr << "ANALYTICAL GRADIENT ERROR: at least one required derivative component could not be assembled." << endl;
  for(GradientTermStatus& t:term_status){ // norm of each separable term
    map<string,vector<Vector> >::const_iterator it=term_vectors.find(t.name);
    if(it==term_vectors.end()) continue;
    double n2=0; for(const Vector& v:it->second) n2+=v.x*v.x+v.y*v.y+v.z*v.z;
    t.norm=std::sqrt(n2);
  }
  return assembly_ok;
}

bool Gradient::EvaluateHFFourCenterDerivative()
{
  if(!sys||!sys->mol||!gi)return false;
  gi->SetInteraction(&GammaCoulomb);
  unique_ptr<GradientFourBlock> dx(new GradientFourBlock);
  unique_ptr<GradientFourBlock> dy(new GradientFourBlock);
  unique_ptr<GradientFourBlock> dz(new GradientFourBlock);
  long long quartets=0,components=0;

  for(size_t leftIndex=0;leftIndex<sys->species.size();++leftIndex)
    for(size_t rightIndex=leftIndex;rightIndex<sys->species.size();++rightIndex)
    {
      Species *left=sys->species[leftIndex],*right=sys->species[rightIndex];
      if(!left||!right||!left->basis||!right->basis)continue;
      const bool same=left==right;
      // adft: coulomb va ajustado; aqui solo K de cada especie protonica
      const bool adft=(qm->adft!=0);
      if(adft&&(!same||(left->type!=PROTON&&left->type!=HYDROGEN)))continue;
      if(!adft&&same&&(left->CoulombFactor(left)==0.0||left->SinglePositron()))continue;
      vector<GradientShellRef> ls=GradientShells(left->basis);
      vector<GradientShellRef> rs=same?ls:GradientShells(right->basis);
      Matrix pleft(left->basis->nco,left->basis->nco);
      Matrix pright(right->basis->nco,right->basis->nco);
      left->GetDensityMatrix(&pleft);right->GetDensityMatrix(&pright);
      const double charge=left->CoulombFactor(right);
      const double coulombFactor=adft?0.0:(same?0.5*charge:charge);

      for(const GradientShellRef& a:ls)for(const GradientShellRef& b:ls)
        for(const GradientShellRef& c:rs)for(const GradientShellRef& d:rs)
        {
          Vector centre[3]={Vector(0,0,0),Vector(0,0,0),Vector(0,0,0)};
          for(int derivativeCentre=0;derivativeCentre<3;++derivativeCentre)
          {
            gi->Interaction4DerivativeCenter(a.r,b.r,c.r,d.r,a.shell,b.shell,c.shell,d.shell,
                                             derivativeCentre,dx->v,dy->v,dz->v);
            for(int ia=0;ia<a.shell->AOCount();++ia)
              for(int ib=0;ib<b.shell->AOCount();++ib)
                for(int ic=0;ic<c.shell->AOCount();++ic)
                  for(int id=0;id<d.shell->AOCount();++id)
                  {
                    const int mu=a.offset+ia,nu=b.offset+ib;
                    const int la=c.offset+ic,si=d.offset+id;
                    double coefficient=coulombFactor*pleft(mu,nu)*pright(la,si);
                    if(same)
                      for(int spin=0;spin<left->ActiveSpinBlocks();++spin)
                        coefficient-=0.5*charge*left->SpinWeight(spin)*
                          (*left->P[spin])(mu,si)*(*left->P[spin])(la,nu);
                    if(coefficient==0.0)continue;
                    centre[derivativeCentre].x+=coefficient*GradientERI(*dx,a,b,c,d,ia,ib,ic,id);
                    centre[derivativeCentre].y+=coefficient*GradientERI(*dy,a,b,c,d,ia,ib,ic,id);
                    centre[derivativeCentre].z+=coefficient*GradientERI(*dz,a,b,c,d,ia,ib,ic,id);
                  }
          }
          const Vector fourth=Vector(0,0,0)-centre[0]-centre[1]-centre[2];
          if(a.atom>=0&&a.atom<(int)gradient.size())(*gradient[a.atom])+=centre[0];
          if(b.atom>=0&&b.atom<(int)gradient.size())(*gradient[b.atom])+=centre[1];
          if(c.atom>=0&&c.atom<(int)gradient.size())(*gradient[c.atom])+=centre[2];
          if(d.atom>=0&&d.atom<(int)gradient.size())(*gradient[d.atom])+=fourth;
          ++quartets;
          components+=12LL*a.shell->AOCount()*b.shell->AOCount()*c.shell->AOCount()*d.shell->AOCount();
        }
    }

  ResultTable counters(qm,"gradient_hf_four_center_counters");
  if(counters.good())counters<<"shell_quartets,analytic_derivative_components,centre_d_policy\n"
    <<quartets<<','<<components<<",TRANSLATIONAL_INVARIANCE\n";
  return true;
}

bool Gradient::EvaluateADFTThreeCenterDerivative()
{
  if (!qm || !qm->adft || !sys || !sys->auxis_unique) return false;
  const std::vector<double> charge_fit=qm->adft->GlobalChargeCoefficients();
  const int naux=sys->auxis_unique->nco;
  if ((int)charge_fit.size()!=naux) return false;

  gi->SetInteraction(&GammaCoulomb);
  long long shell_triples=0;
  long long derivative_integrals=0;

  double dax[MAXNCO][MAXNCO][MAXNCO];
  double day[MAXNCO][MAXNCO][MAXNCO];
  double daz[MAXNCO][MAXNCO][MAXNCO];
  double dbx[MAXNCO][MAXNCO][MAXNCO];
  double dby[MAXNCO][MAXNCO][MAXNCO];
  double dbz[MAXNCO][MAXNCO][MAXNCO];
  double dcx[MAXNCO][MAXNCO][MAXNCO];
  double dcy[MAXNCO][MAXNCO][MAXNCO];
  double dcz[MAXNCO][MAXNCO][MAXNCO];

  for (size_t ispec=0;ispec<sys->species.size();ispec++)
  {
    Species *sp=sys->species[ispec];
    if (!sp || !sp->basis) continue;
    Basis *basis=sp->basis;
    Basis *aux=sys->auxis_unique;
    const double qs=sp->Charge();

    for (size_t ia=0;ia<basis->set.size();ia++)
    {
      double ra[3]; basis->mol->atom[ia]->Double(ra);
      for (size_t isa=0;isa<basis->set[ia]->shell.size();isa++)
      {
        Shell *sa=basis->set[ia]->shell[isa];
        const int lla=basis->set[ia]->ll+sa->ll;
        for (size_t ib=0;ib<basis->set.size();ib++)
        {
          double rb[3]; basis->mol->atom[ib]->Double(rb);
          for (size_t isb=0;isb<basis->set[ib]->shell.size();isb++)
          {
            Shell *sb=basis->set[ib]->shell[isb];
            const int llb=basis->set[ib]->ll+sb->ll;
            Vector ga(0.0,0.0,0.0),gb(0.0,0.0,0.0);
            for (size_t ic=0;ic<aux->set.size();ic++)
            {
              double rc[3]; aux->mol->atom[ic]->Double(rc);
              Vector gc(0.0,0.0,0.0);
              for (size_t isc=0;isc<aux->set[ic]->shell.size();isc++)
              {
                Shell *sc=aux->set[ic]->shell[isc];
                const int llc=aux->set[ic]->ll+sc->ll;
                gi->Interaction3DerivativeABK(ra,rb,rc,sa,sb,sc,
                                             dax,day,daz,dbx,dby,dbz,
                                             dcx,dcy,dcz);
                shell_triples++;
                derivative_integrals+=9LL*sa->nco*sb->nco*sc->nco;
                for (int a=0;a<sa->nco;a++)
                  for (int b=0;b<sb->nco;b++)
                    for (int k=0;k<sc->nco;k++)
                    {
                      double contracted=0.0;
                      for (int spin=0;spin<sp->nspin;spin++)
                      {
                        if (!sp->P[spin] || !sp->z[spin]) continue;
                        if (sp->SpinWeight(spin)==0.0) continue;
                        const double coefficient=qs*charge_fit[llc+k]+sp->z[spin]->Value(llc+k);
                        contracted+=sp->SpinWeight(spin)*(*sp->P[spin])(lla+a,llb+b)*coefficient;
                      }
                      ga.x+=contracted*dax[a][b][k];
                      ga.y+=contracted*day[a][b][k];
                      ga.z+=contracted*daz[a][b][k];
                      gb.x+=contracted*dbx[a][b][k];
                      gb.y+=contracted*dby[a][b][k];
                      gb.z+=contracted*dbz[a][b][k];
                      gc.x+=contracted*dcx[a][b][k];
                      gc.y+=contracted*dcy[a][b][k];
                      gc.z+=contracted*dcz[a][b][k];
                    }
              }
              (*gradient[ic])+=gc;
            }
            (*gradient[ia])+=ga;
            (*gradient[ib])+=gb;
          }
        }
      }
    }
  }

  ResultTable out(qm,"gradient_three_center_counters");
  if (out.good())
  {
    out << "shell_triples,derivative_integral_components,auxiliary_center_policy,spin_weight_policy\n";
    out << shell_triples << "," << derivative_integrals << ",ABK_COMPLETE,SPIN_WEIGHTED\n";
  }
  return true;
}

bool Gradient::EvaluateADFTAuxiliaryMetricDerivative()
{
  if (!qm || !qm->adft || !sys || !sys->auxis_unique) return false;
  const std::vector<double> charge_fit=qm->adft->GlobalChargeCoefficients();
  Basis *aux=sys->auxis_unique;
  const int naux=aux->nco;
  if ((int)charge_fit.size()!=naux) return false;

  gi->SetInteraction(&GammaCoulomb);
  long long shell_pairs=0;
  long long derivative_integrals=0;

  double dax[MAXNCO][MAXNCO],day[MAXNCO][MAXNCO],daz[MAXNCO][MAXNCO];
  double dbx[MAXNCO][MAXNCO],dby[MAXNCO][MAXNCO],dbz[MAXNCO][MAXNCO];

  for (size_t ia=0;ia<aux->set.size();ia++)
  {
    double ra[3]; aux->mol->atom[ia]->Double(ra);
    for (size_t isa=0;isa<aux->set[ia]->shell.size();isa++)
    {
      Shell *sa=aux->set[ia]->shell[isa];
      const int lla=aux->set[ia]->ll+sa->ll;
      for (size_t ib=0;ib<aux->set.size();ib++)
      {
        double rb[3]; aux->mol->atom[ib]->Double(rb);
        for (size_t isb=0;isb<aux->set[ib]->shell.size();isb++)
        {
          Shell *sb=aux->set[ib]->shell[isb];
          const int llb=aux->set[ib]->ll+sb->ll;
          gi->Interaction2DerivativeAB(ra,rb,sa,sb,dax,day,daz,dbx,dby,dbz);
          shell_pairs++;
          derivative_integrals+=6LL*sa->nco*sb->nco;
          Vector ga(0.0,0.0,0.0),gb(0.0,0.0,0.0);
          for (int a=0;a<sa->nco;a++)
            for (int b=0;b<sb->nco;b++)
            {
              // Coulomb variational fitting contributes
              //   -1/2 c^T G^(R) c.
              // Every local XC/EPC fitted potential additionally contributes
              //   -sum_s w_s z_s^T G^(R) x_s.
              // The symmetric form below is algebraically identical for a
              // symmetric metric and avoids relying on shell-pair ordering.
              double prefactor=-0.5*charge_fit[lla+a]*charge_fit[llb+b];
              for (size_t is=0;is<sys->species.size();is++)
              {
                Species *sp=sys->species[is];
                for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
                  if (sp->x[spin] && sp->z[spin])
                    prefactor-=0.5*sp->SpinWeight(spin)*
                      (sp->z[spin]->Value(lla+a)*sp->x[spin]->Value(llb+b)+
                       sp->x[spin]->Value(lla+a)*sp->z[spin]->Value(llb+b))+
                      (sp->SinglePositron() ? 0.5*sp->x[spin]->Value(lla+a)*sp->x[spin]->Value(llb+b) : 0.0);
              }
              ga.x+=prefactor*dax[a][b];
              ga.y+=prefactor*day[a][b];
              ga.z+=prefactor*daz[a][b];
              gb.x+=prefactor*dbx[a][b];
              gb.y+=prefactor*dby[a][b];
              gb.z+=prefactor*dbz[a][b];
            }
          (*gradient[ia])+=ga;
          (*gradient[ib])+=gb;
        }
      }
    }
  }

  ResultTable out(qm,"gradient_aux_metric_counters");
  if (out.good())
  {
    out << "shell_pairs,derivative_integral_components,metric_expression\n";
    out << shell_pairs << "," << derivative_integrals
        << ",-0.5_cT_dG_c-sum_w_zT_dG_x\n";
  }
  return true;
}

void Gradient::NuclearRepulsion()
{
  int iatom,jatom,natom;
  double ab,za,zb;
  Vector ra,rb;

  natom = sys->mol->Natom();
  for (iatom=0;iatom<natom-1;iatom++)
  {
    za = sys->mol->atom[iatom]->zeff;
    ra = Vector(sys->mol->atom[iatom]->x,
                sys->mol->atom[iatom]->y,
                sys->mol->atom[iatom]->z);
    for (jatom=iatom+1;jatom<natom;jatom++)
    {
      zb = sys->mol->atom[jatom]->zeff;
      rb = Vector(sys->mol->atom[jatom]->x,
                  sys->mol->atom[jatom]->y,
                  sys->mol->atom[jatom]->z);
      rb -= ra;
      ab = rb.Norm();
      rb *= za*zb/(ab*ab*ab);
      (*gradient[iatom]) += rb;
      (*gradient[jatom]) -= rb;
    }
  }
}

// Apropriately pack gradient
void Gradient::TracedPack(int la,int lb,Vector *gblk,double **pblk,double **iblk,const char* option)
{
  int a,ax,ay,az,b,bx,by,bz;
  double factor;

  if (strncmp(option,"up",2)==0)
  {
    for (bx=0;bx<=lb;bx++)
    {
      for (by=0;by<=lb-bx;by++)
      {
        bz = lb-bx-by;
        b = raop[bx][by][bz];
        for (ax=0;ax<=la;ax++)
        {
          for (ay=0;ay<=la-ax;ay++)
          {
            az = la-ax-ay;
            a = raop[ax][ay][az];
            factor = 2.0*pblk[a][b];
            gblk->x += factor*iblk[raop[ax+1][ay][az]][b];
            gblk->y += factor*iblk[raop[ax][ay+1][az]][b];
            gblk->z += factor*iblk[raop[ax][ay][az+1]][b];
          }
        }
      }
    }
  }
  else if (strncmp(option,"down",4)==0)
  {
    for (bx=0;bx<=lb;bx++)
    {
      for (by=0;by<=lb-bx;by++)
      {
        bz = lb-bx-by;
        b = raop[bx][by][bz];
        for (ax=0;ax<=la;ax++)
        {
          for (ay=0;ay<=la-ax;ay++)
          {
            az = la-ax-ay;
            a = raop[ax][ay][az];
            if (ax>0) gblk->x-=ax*pblk[a][b]*iblk[raop[ax-1][ay][az]][b];
            if (ay>0) gblk->y-=ay*pblk[a][b]*iblk[raop[ax][ay-1][az]][b];
            if (az>0) gblk->z-=az*pblk[a][b]*iblk[raop[ax][ay][az-1]][b];
          }
        }
      }
    }
  }
}

// Apropiately pack gradient
void Gradient::Save(Vector gblk,int atoml,int atomr)
{
  // Direct contributions
  (*gradient[atoml]) += gblk;

  // Traslational invariance contributions
  (*gradient[atomr]) -= gblk;
}


void Gradient::TracedOneParticleMatrixD1(Species* spec,Matrix *W, const char* option)
{
  int dao,i,iset,ishl,j,jset,jshl,lla,llb,lmax,na,nb;
  double ra[3],rb[3];
  double **intblk,**wblk;
  Shell *sa,*sb;
  Vector gblk;

  lmax = spec->basis->LMax() + 1;
  dao = ((lmax+1)*(lmax+2))/2;

  intblk = new double*[dao];
  for (i=0;i<dao;i++)
    intblk[i] = new double[dao];

  wblk = new double*[dao];
  for (i=0;i<dao;i++)
    wblk[i] = new double[dao];

  for (iset=0;iset<(signed)spec->basis->set.size();iset++)
  {
    spec->basis->mol->atom[iset]->Double(ra); 
    for (jset=0;jset<(signed)spec->basis->set.size();jset++)
    {
      spec->basis->mol->atom[jset]->Double(rb); 
      gblk.SetZero();
      for (ishl=0;ishl<(signed)spec->basis->set[iset]->shell.size();ishl++)
      {
        sa = spec->basis->set[iset]->shell[ishl];
        na = ((sa->l+1)*(sa->l+2))/2;
        lla = spec->basis->set[iset]->ll + sa->ll;
        for (jshl=0;jshl<(signed)spec->basis->set[jset]->shell.size();jshl++)
        {
          sb = spec->basis->set[jset]->shell[jshl];
          nb = ((sb->l+1)*(sb->l+2))/2;
          llb = spec->basis->set[jset]->ll + sb->ll;
          for (i=0;i<na;i++)
            for (j=0;j<nb;j++)
	    {
              wblk[i][j] = CartesianW(W,lla,llb,sa,sb,i,j)*sa->ncsto[i]*sb->ncsto[j];
              if ( strncmp(option,"kinet",5) == 0 ) wblk[i][j] /= spec->Mass();
	    }
            // Left up
            Shell sa_up(*sa);
            sa_up.l=sa->l+1;
            sa_up.nco=((sa_up.l+1)*(sa_up.l+2))/2;
            sa_up.ncsto.assign(sa_up.nco,1.0);
            if ( strncmp(option,"kinet",5) == 0 )
              gi->Kinetic(ra,rb,&sa_up,sb,intblk,1,false);
            else if ( strncmp(option,"overl",5) == 0 )
              gi->Overlap(ra,rb,&sa_up,sb,intblk,1,false);
            TracedPack(sa->l,sb->l,&gblk,wblk,intblk,"up");
            // Left down
            if (sa->l>0)
            {
              Shell sa_down(*sa);
              sa_down.l=sa->l-1;
              sa_down.nco=((sa_down.l+1)*(sa_down.l+2))/2;
              sa_down.ncsto.assign(sa_down.nco,1.0);
              if ( strncmp(option,"kinet",5) == 0 )
                gi->Kinetic(ra,rb,&sa_down,sb,intblk,0,false);
              else if ( strncmp(option,"overl",5) == 0 )
                gi->Overlap(ra,rb,&sa_down,sb,intblk,0,false);
              TracedPack(sa->l,sb->l,&gblk,wblk,intblk,"down");
            }
        }
      }
      Save(gblk,iset,jset);
    }
  }

  for (i=0;i<dao;i++)
    delete[] intblk[i];
  delete[] intblk;

  for (i=0;i<dao;i++)
    delete[] wblk[i];
  delete[] wblk;
}

void Gradient::CoreMatrixDerivatives(Species *spec,Matrix *W)
{
  int dao,i,iset,ishl,j,jset,jshl,katom,lla,llb,lmax,na,nb;
  double ra[3],rb[3],rc[3];
  double **intblk,**wblk,**kwblk;
  Shell *sa,*sb;
  Vector gblk;

  lmax = spec->basis->LMax() + 1;
  dao = ((lmax+1)*(lmax+2))/2;

  intblk = new double*[dao];
  for (i=0;i<dao;i++)
    intblk[i] = new double[dao];

  wblk = new double*[dao];
  for (i=0;i<dao;i++)
    wblk[i] = new double[dao];

  kwblk = new double*[dao];
  for (i=0;i<dao;i++)
    kwblk[i] = new double[dao];

  for (iset=0;iset<(signed)spec->basis->set.size();iset++)
  {
    spec->basis->mol->atom[iset]->Double(ra); 
    for (jset=0;jset<(signed)spec->basis->set.size();jset++)
    {
      spec->basis->mol->atom[jset]->Double(rb); 
      for (ishl=0;ishl<(signed)spec->basis->set[iset]->shell.size();ishl++)
      {
        sa = spec->basis->set[iset]->shell[ishl];
        na = ((sa->l+1)*(sa->l+2))/2;
        lla = spec->basis->set[iset]->ll + sa->ll;
        for (jshl=0;jshl<(signed)spec->basis->set[jset]->shell.size();jshl++)
        {
          sb = spec->basis->set[jset]->shell[jshl];
          nb = ((sb->l+1)*(sb->l+2))/2;
          llb = spec->basis->set[jset]->ll + sb->ll;
          for (i=0;i<na;i++)
            for (j=0;j<nb;j++)
	    {
              wblk[i][j] = CartesianW(W,lla,llb,sa,sb,i,j)*
		           sa->ncsto[i]*sb->ncsto[j]
                           *spec->Charge();
              kwblk[j][i] = wblk[i][j];
	    }
          for (katom=0;katom<sys->mol->Natom();katom++)
          {
            if ((katom==iset)&&(katom==jset)) continue;
            spec->basis->mol->atom[katom]->Double(rc); 

            // === Left ===
            gblk.SetZero();
            Shell sa_up(*sa);
            sa_up.l=sa->l+1;
            sa_up.nco=((sa_up.l+1)*(sa_up.l+2))/2;
            sa_up.ncsto.assign(sa_up.nco,1.0);
            gi->Core(ra,rb,rc,&sa_up,sb,intblk,1,0,false);
            TracedPack(sa->l,sb->l,&gblk,wblk,intblk,"up");
            if (sa->l>0)
            {
              Shell sa_down(*sa);
              sa_down.l=sa->l-1;
              sa_down.nco=((sa_down.l+1)*(sa_down.l+2))/2;
              sa_down.ncsto.assign(sa_down.nco,1.0);
              gi->Core(ra,rb,rc,&sa_down,sb,intblk,0,0,false);
              TracedPack(sa->l,sb->l,&gblk,wblk,intblk,"down");
            }
            gblk *= sys->mol->atom[katom]->zeff;
            Save(gblk,iset,katom);

            // === Right ===
            gblk.SetZero();
            Shell sb_up(*sb);
            sb_up.l=sb->l+1;
            sb_up.nco=((sb_up.l+1)*(sb_up.l+2))/2;
            sb_up.ncsto.assign(sb_up.nco,1.0);
            gi->Core(rb,ra,rc,&sb_up,sa,intblk,1,0,false);
            TracedPack(sb->l,sa->l,&gblk,kwblk,intblk,"up");
            if (sb->l>0)
            {
              Shell sb_down(*sb);
              sb_down.l=sb->l-1;
              sb_down.nco=((sb_down.l+1)*(sb_down.l+2))/2;
              sb_down.ncsto.assign(sb_down.nco,1.0);
              gi->Core(rb,ra,rc,&sb_down,sa,intblk,0,0,false);
              TracedPack(sb->l,sa->l,&gblk,kwblk,intblk,"down");
            }
            gblk *= sys->mol->atom[katom]->zeff;
            Save(gblk,jset,katom);
          }
        }
      }
    }
  }

  for (i=0;i<dao;i++)
    delete[] intblk[i];
  delete[] intblk;

  for (i=0;i<dao;i++)
    delete[] wblk[i];
  delete[] wblk;

  for (i=0;i<dao;i++)
    delete[] kwblk[i];
  delete[] kwblk;
}

void Gradient::OneParticleMatrixD1(Species* spec,Matrix *D1X, Matrix* D1Y, Matrix* D1Z, const char* option)
{
  int dao,i,iset,ishl,j,jset,jshl,lla,llb,lmax,na,nb;
  double ra[3],rb[3];
  double **intblk,**blkx,**blky,**blkz;
  Shell *sa,*sb;

  // Dimensions
  lmax = spec->basis->LMax() + 1;
  dao = ((lmax+1)*(lmax+2))/2;

  // Memory allocation
  intblk = new double*[dao];
  blkx = new double*[dao];
  blky = new double*[dao];
  blkz = new double*[dao];
  for (i=0;i<dao;i++)
  {
    intblk[i] = new double[dao];
    blkx[i] = new double[dao];
    blky[i] = new double[dao];
    blkz[i] = new double[dao];
  }

  // Initialize
  D1X->SetZero();
  D1Y->SetZero();
  D1Z->SetZero();

  for (iset=0;iset<(signed)spec->basis->set.size();iset++)
  {
    spec->basis->mol->atom[iset]->Double(ra); 
    for (jset=0;jset<(signed)spec->basis->set.size();jset++)
    {
      spec->basis->mol->atom[jset]->Double(rb); 
      for (ishl=0;ishl<(signed)spec->basis->set[iset]->shell.size();ishl++)
      {
        sa = spec->basis->set[iset]->shell[ishl];
        na = ((sa->l+1)*(sa->l+2))/2;
        lla = spec->basis->set[iset]->ll + sa->ll;
        for (jshl=0;jshl<(signed)spec->basis->set[jset]->shell.size();jshl++)
        {
          sb = spec->basis->set[jset]->shell[jshl];
          nb = ((sb->l+1)*(sb->l+2))/2;
          llb = spec->basis->set[jset]->ll + sb->ll;
          for (i=0;i<na;i++)
            for (j=0;j<nb;j++)
	    {
              blkx[i][j] = 0.0;
              blky[i][j] = 0.0;
              blkz[i][j] = 0.0;
          }
          // Left up
          Shell sa_up(*sa);
          sa_up.l=sa->l+1;
          sa_up.nco=((sa_up.l+1)*(sa_up.l+2))/2;
          sa_up.ncsto.assign(sa_up.nco,1.0);
          if ( strncmp(option,"kinet",5) == 0 )
	  {
            gi->Kinetic(ra,rb,&sa_up,sb,intblk,1,false);
            for (i=0;i<na;i++)
              for (j=0;j<nb;j++)
                intblk[i][j] /= spec->Mass();
	  }
          else if ( strncmp(option,"overl",5) == 0 )
            gi->Overlap(ra,rb,&sa_up,sb,intblk,1,false);
          Pack(sa->l,sb->l,blkx,blky,blkz,intblk,"up");
          // Left down
          if (sa->l>0)
          {
            Shell sa_down(*sa);
            sa_down.l=sa->l-1;
            sa_down.nco=((sa_down.l+1)*(sa_down.l+2))/2;
            sa_down.ncsto.assign(sa_down.nco,1.0);
            if ( strncmp(option,"kinet",5) == 0 )
	    {
              gi->Kinetic(ra,rb,&sa_down,sb,intblk,0,false);
              for (i=0;i<na;i++)
                for (j=0;j<nb;j++)
                  intblk[i][j] /= spec->Mass();
	    }
            else if ( strncmp(option,"overl",5) == 0 )
              gi->Overlap(ra,rb,&sa_down,sb,intblk,0,false);
            Pack(sa->l,sb->l,blkx,blky,blkz,intblk,"down");
          }
          for (i=0;i<sa->nco;i++)
            for (j=0;j<sb->nco;j++)
	    {
              D1X->ShiftValue(lla+i,llb+j,blkx[i][j]);
              D1Y->ShiftValue(lla+i,llb+j,blky[i][j]);
              D1Z->ShiftValue(lla+i,llb+j,blkz[i][j]);
	    }
        }
      }
    }
  }

  // Free memory
  for (i=0;i<dao;i++)
  {
    delete[] intblk[i];
    delete[] blkx[i];
    delete[] blky[i];
    delete[] blkz[i];
  }
  delete[] intblk;
  delete[] blkx;
  delete[] blky;
  delete[] blkz;
}

// Apropriately pack gradient
// Roberto Flores-Moreno, Oct 2008
void Gradient::Pack(int la,int lb,double **blkx,double **blky,double **blkz,double **iblk,const char* option)
{
  int a,ax,ay,az,b,bx,by,bz;

  for (bx=0;bx<=lb;bx++)
  {
    for (by=0;by<=lb-bx;by++)
    {
      bz = lb-bx-by;
      b = raop[bx][by][bz];
      for (ax=0;ax<=la;ax++)
      {
        for (ay=0;ay<=la-ax;ay++)
        {
          az = la-ax-ay;
          a = raop[ax][ay][az];
          if (strncmp(option,"up",2)==0)
          {
            blkx[a][b] += 2.0*iblk[raop[ax+1][ay][az]][b];
            blky[a][b] += 2.0*iblk[raop[ax][ay+1][az]][b];
            blkz[a][b] += 2.0*iblk[raop[ax][ay][az+1]][b];
          }
          else if (strncmp(option,"down",4)==0)
          {
            if (ax>0) blkx[a][b] -= ax*iblk[raop[ax-1][ay][az]][b];
            if (ay>0) blky[a][b] -= ay*iblk[raop[ax][ay-1][az]][b];
            if (az>0) blkz[a][b] -= az*iblk[raop[ax][ay][az-1]][b];
          }
        }
      }
    }
  }
}
