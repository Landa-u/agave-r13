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
#include <math.h>
#include <string.h>

#include <algorithm>
#include <chrono>
#include <iostream>
#include <fstream>

#include <Array.h>
#include <ADFT.h>
#include <RunArchive.h>
#include <Basis.h>
#include <CFunctional.h>
#include <Evaluator.h>
#include <Species.h>

// especie totalmente polarizada (sin electrones de un espin): zeta=+-1 en todo el espacio. el espin ausente
// se sube a 2*MINRHO para que tenga potencial; solo donde hay densidad del otro espin
static inline double PolFloor(Species *sp,int spin,double rho,double other)
{
  const bool absent=(sp->nspin>1 && sp->npart[spin]<=0 && sp->npart[1-spin]>0);
  return (absent && other>=MINRHO && rho<2.0*MINRHO) ? 2.0*MINRHO : rho;
}
#include <EPCFunctional.h>
#include <QM.h>
#include <Becke.h>
#include <SCF.h>
#include <Set.h>
#include <Shell.h>
#include <Species.h>
#include <Structure.h>
#include <System.h>
#include <Vector.h>
#include <XFunctional.h>
/*
#include <Atom.h>
#include <DFT.h>
#include <Global.h>
#include <Lebedev.h>
#include <Math.h>
#include <Spin.h>
#include <Spin.h>
#include <Set.h>
*/

using namespace std;

namespace
{
typedef std::chrono::steady_clock ADFTClock;
double ADFTSeconds(const ADFTClock::time_point& begin)
{
  return std::chrono::duration<double>(ADFTClock::now()-begin).count();
}
}

ADFT::ADFT(QM *iqm)
    : DFT(iqm)
{
  qm = iqm;
  sys = qm ? qm->sys : 0;
  fitted_coulomb_total=0.0;
  epc_energy=0.0;
  epc_functional_name="NONE";
  epc_available=true;
  minmax_lower=minmax_upper=minmax_gap=0.0;
  fitting_residual_rms=0.0;
  total_z_residual_e=total_z_residual_p=0.0;
}

ADFT::ADFT(System *isys)
    : DFT(isys)
{
  qm=0;
  sys=isys;
  fitted_coulomb_total=0.0;
  epc_energy=0.0;
  epc_functional_name="NONE";
  epc_available=true;
  minmax_lower=minmax_upper=minmax_gap=0.0;
  fitting_residual_rms=0.0;
  total_z_residual_e=total_z_residual_p=0.0;
}

static int EPCKindOf(const string &n)
{
  if (strcasecmp(n.c_str(),"EPC17")==0 || strcasecmp(n.c_str(),"EPC17-2")==0) return 1;
  if (strcasecmp(n.c_str(),"BN")==0 || strcasecmp(n.c_str(),"EPC-BN")==0) return 2;
  if (strcasecmp(n.c_str(),"BN-GGA")==0) return 3;
  return 0;
}
// especie que acompana al electron en el funcional: protones/hidrogenos (EPC17) o positron (BN)
static bool EPCPartner(int kind,int t)
{
  return kind==1 ? (t==PROTON || t==HYDROGEN) : (kind>=2 && t==POSITRON);
}

bool ADFT::SetEPCFunctional(const char *name)
{
  epc_functional_name=(name && strlen(name)>0) ? name : "NONE";
  epc_available=(strcasecmp(epc_functional_name.c_str(),"NONE")==0 ||
                 strcasecmp(epc_functional_name.c_str(),"OFF")==0 ||
                 strcasecmp(epc_functional_name.c_str(),"EPC17")==0 ||
                 EPCKindOf(epc_functional_name)!=0);
  if (!epc_available)
    cerr << "EPC FUNCTIONAL [" << epc_functional_name
         << "] is not installed. Available choices: NONE, EPC17-2, BN, BN-GGA." << endl;
  return epc_available;
}

bool ADFT::EPCReady() const { return epc_available; }

vector<double> ADFT::GlobalChargeCoefficients() const
{
  vector<double> c;
  if (!sys || !sys->auxis_unique) return c;
  const int n=sys->auxis_unique->nco;
  c.assign(n,0.0);
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    const double q=sp->Charge();
    for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
      if (sp->x[spin])
        for (int k=0;k<n;k++)
          c[k]+=q*sp->SpinWeight(spin)*sp->x[spin]->Value(k);
  }
  return c;
}

void ADFT::EvaluateMinMaxDiagnostics(const vector<double>& oldc)
{
  minmax_lower=minmax_upper=minmax_gap=0.0;
  fitting_residual_rms=0.0;
  if (!sys || !sys->G || !sys->auxis_unique) return;
  const int n=sys->auxis_unique->nco;
  vector<double> newc=GlobalChargeCoefficients();
  if ((int)newc.size()!=n) return;

  // Build the exact charge fitting vector b_K=sum_s q_s (rho_s|K).
  Array b(n);
  b.SetZero();
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
    {
      Array bs(n);
      sp->FittingVector(sp->basis,sys->auxis_unique,sp->P[spin],&bs);
      bs.Scale(sp->Charge()*sp->SpinWeight(spin));
      b.Add(&bs);
    }
  }

  vector<double> gc(n,0.0),gco(n,0.0);
  for (int i=0;i<n;i++)
    for (int j=0;j<n;j++)
    {
      gc[i]+=(*sys->G)(i,j)*newc[j];
      if ((int)oldc.size()==n) gco[i]+=(*sys->G)(i,j)*oldc[j];
    }
  double bnew=0.0,newgnew=0.0,bold=0.0,oldgold=0.0,r2=0.0;
  for (int i=0;i<n;i++)
  {
    bnew+=newc[i]*b.Value(i);
    newgnew+=newc[i]*gc[i];
    const double r=gc[i]-b.Value(i);
    r2+=r*r;
    if ((int)oldc.size()==n)
    {
      bold+=oldc[i]*b.Value(i);
      oldgold+=oldc[i]*gco[i];
    }
  }
  minmax_upper=bnew-0.5*newgnew;
  minmax_lower=((int)oldc.size()==n) ? bold-0.5*oldgold : minmax_upper;
  minmax_gap=minmax_upper-minmax_lower;
  if (minmax_gap<0.0 && minmax_gap>-1.0e-10) minmax_gap=0.0;
  fitting_residual_rms=std::sqrt(r2/double(n));
  if (sys->CertifyGSolver())
    cout << "CERTIFY_SOLVER: G_solver=" << sys->GMatrixSolverName()
         << " condition=" << sys->g_matrix_condition
         << " reconstruction_error=" << sys->g_reconstruction_error
         << " fitting_residual_rms=" << fitting_residual_rms << endl;
}

void ADFT::EvaluateFittedCoulombEnergy()
{
  fitted_coulomb_total=0.0;
  fitted_coulomb_self.clear();
  fitted_coulomb_pair.clear();
  if (!sys || !sys->G || !sys->auxis_unique) return;

  const size_t ns=sys->species.size();
  const int naux=sys->auxis_unique->nco;
  fitted_coulomb_self.assign(ns,0.0);
  fitted_coulomb_pair.assign(ns,vector<double>(ns,0.0));
  vector<Array*> xtotal(ns,(Array*)0);
  vector<Array*> gxtotal(ns,(Array*)0);

  for (size_t is=0;is<ns;is++)
  {
    xtotal[is]=new Array(naux);
    gxtotal[is]=new Array(naux);
    Species *sp=sys->species[is];
    for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
      if (sp->x[spin])
      {
        Array weighted(*sp->x[spin]);
        weighted.Scale(sp->SpinWeight(spin));
        xtotal[is]->Add(&weighted);
      }
    xtotal[is]->Transform(sys->G,gxtotal[is]);
    fitted_coulomb_self[is]=0.5*sys->species[is]->CoulombFactor(sys->species[is])*xtotal[is]->SumProduct(gxtotal[is]);
    fitted_coulomb_total+=fitted_coulomb_self[is];
  }

  for (size_t is=0;is<ns;is++)
    for (size_t js=is+1;js<ns;js++)
    {
      const double pair=sys->species[is]->CoulombFactor(sys->species[js])
                       *xtotal[is]->SumProduct(gxtotal[js]);
      fitted_coulomb_pair[is][js]=pair;
      fitted_coulomb_pair[js][is]=pair;
      fitted_coulomb_total+=pair;
    }

  for (size_t is=0;is<ns;is++)
  {
    delete xtotal[is];
    delete gxtotal[is];
  }
}

// acumuladores de una capa radial de la malla xc
struct XcPart
{
  double ex,ec,epc_energy;
  long long negative;
  vector<double> ex_species,ec_same_species,epc_species,time_grid_exchange_species,time_grid_correlation_species,time_grid_epc_species;
  vector< vector<double> > ec_pair,z;
  vector<long long> grid_exchange_evaluations,grid_correlation_evaluations,grid_epc_evaluations;
  void Init(size_t ns,size_t nz,int dabas)
  {
    ex=ec=epc_energy=0.0; negative=0;
    ex_species.assign(ns,0.0); ec_same_species.assign(ns,0.0); epc_species.assign(ns,0.0);
    time_grid_exchange_species.assign(ns,0.0); time_grid_correlation_species.assign(ns,0.0); time_grid_epc_species.assign(ns,0.0);
    ec_pair.assign(ns,vector<double>(ns,0.0)); z.assign(nz,vector<double>(dabas,0.0));
    grid_exchange_evaluations.assign(ns,0); grid_correlation_evaluations.assign(ns,0); grid_epc_evaluations.assign(ns,0);
  }
  void MergeInto(ADFT *a,const vector<size_t>& zoff,int dabas) const;
};

void XcPart::MergeInto(ADFT *a,const vector<size_t>& zoff,int dabas) const
{
  const size_t ns=ex_species.size();
  a->ex+=ex; a->ec+=ec; a->epc_energy+=epc_energy; a->negative_points+=negative;
  for (size_t is=0;is<ns;is++)
  {
    a->ex_species[is]+=ex_species[is]; a->ec_same_species[is]+=ec_same_species[is]; a->epc_species[is]+=epc_species[is];
    a->time_grid_exchange_species[is]+=time_grid_exchange_species[is];
    a->time_grid_correlation_species[is]+=time_grid_correlation_species[is];
    a->time_grid_epc_species[is]+=time_grid_epc_species[is];
    a->grid_exchange_evaluations[is]+=grid_exchange_evaluations[is];
    a->grid_correlation_evaluations[is]+=grid_correlation_evaluations[is];
    a->grid_epc_evaluations[is]+=grid_epc_evaluations[is];
    for (size_t js=0;js<ns;js++) a->ec_pair[is][js]+=ec_pair[is][js];
    Species *sp=a->sys->species[is];
    for (size_t spin=zoff[is];spin<zoff[is+1];spin++)
      for (int k=0;k<dabas;k++) sp->z[spin-zoff[is]]->ShiftValue(k,z[spin][k]);
  }
}

void ADFT::PotentialAndEnergy()
{
  const int dabas=sys->auxis_unique->nco;
  const size_t ns=sys->species.size();
  const int block_size=GetGrid().block_size;
  vector<size_t> zoff(ns+1,0);
  for (size_t is=0;is<ns;is++) zoff[is+1]=zoff[is]+sys->species[is]->nspin;
  exc=ex=ec=epc_energy=0.0; negative_points=0;
  total_z_residual_e=total_z_residual_p=0.0;
  ex_species.assign(ns,0.0);
  ec_same_species.assign(ns,0.0);
  ec_pair.assign(ns,vector<double>(ns,0.0));
  epc_species.assign(ns,0.0);
  time_grid_exchange_species.assign(ns,0.0);
  time_grid_correlation_species.assign(ns,0.0);
  time_grid_epc_species.assign(ns,0.0);
  time_z_solve_species.assign(ns,0.0);
  grid_exchange_evaluations.assign(ns,0);
  grid_correlation_evaluations.assign(ns,0);
  grid_epc_evaluations.assign(ns,0);
  EvaluateFittedCoulombEnergy();
  for (size_t is=0;is<ns;is++)
    for (int spin=0;spin<sys->species[is]->nspin;spin++)
      sys->species[is]->z[spin]->SetZero();

  const int epc_kind=EPCKindOf(epc_functional_name);
  const bool use_epc=(epc_kind!=0);

  // cada capa acumula aparte y se suma en orden, sin depender de los hilos
  const bool par=(!qm || !qm->scf || qm->scf->ParallelIntegrals());
  for (int iatom=0;iatom<sys->mol->Natom();iatom++)
  {
    PrepareGrid(iatom);
    Neighbors(iatom,0,sys->auxis_unique,"clear");
    vector<XcPart> part(nradp);
#ifdef AGAVE_OPENMP
#pragma omp parallel if(par)
#endif
    {
      vector<double> basis_block(size_t(block_size)*dabas);
      vector<double> total(ns,0.0),dbas(epc_kind==3 ? 3*dabas : 0);
      vector< vector<double> > rho(ns),potential(ns);
      for (size_t is=0;is<ns;is++)
      {
        rho[is].resize(sys->species[is]->nspin);
        potential[is].resize(sys->species[is]->nspin);
      }
#ifdef AGAVE_OPENMP
#pragma omp for schedule(dynamic)
#endif
      for (int irad=0;irad<nradp;irad++)
      {
        XcPart &P=part[irad];
        P.Init(ns,zoff[ns],dabas);
        const int ll=irad*nangp;
        const int ul=(irad+1)*nangp;
        for (int begin=ll;begin<ul;begin+=block_size)
        {
          const int end=std::min(ul,begin+block_size);
          for (int igp=begin;igp<end;igp++)
            GetBasis(sys->auxis_unique,gx[igp],gy[igp],gz[igp],
                     &basis_block[size_t(igp-begin)*dabas]);
          for (int igp=begin;igp<end;igp++)
          {
          double *abas=&basis_block[size_t(igp-begin)*dabas];
          std::fill(total.begin(),total.end(),0.0);
          for (size_t is=0;is<ns;is++)
          {
            Species *sp=sys->species[is];
            std::fill(rho[is].begin(),rho[is].end(),0.0);
            for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
            {
              rho[is][spin]=sp->x[spin]->SumProduct(abas);
              total[is]+=sp->SpinWeight(spin)*rho[is][spin];
              if (rho[is][spin]<MINRHO) P.negative++;
            }
            if (sp->IsRestrictedSpin() && sp->nspin>1)
              rho[is][BETA]=rho[is][ALPHA];
          }
  
          for (size_t is=0;is<ns;is++)
          {
            const ADFTClock::time_point exchange_start=ADFTClock::now();
            Species *sp=sys->species[is];
            std::fill(potential[is].begin(),potential[is].end(),0.0);
            for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
            {
              const double eloc=xfunctional[sp->type]->Energy(rho[is][spin]);
              const double contribution=0.5*sp->SpinWeight(spin)*gw[igp]*eloc;
              P.ex+=contribution; P.ex_species[is]+=contribution;
              potential[is][spin]+=xfunctional[sp->type]->Potential(rho[is][spin]);
              P.grid_exchange_evaluations[is]++;
            }
            P.time_grid_exchange_species[is]+=ADFTSeconds(exchange_start);
          }
  
          // Same-species and installed generic pair correlation functionals.
          for (size_t is=0;is<ns;is++)
            for (size_t js=is;js<ns;js++)
            {
              const ADFTClock::time_point correlation_start=ADFTClock::now();
              double eloc=0.0;
              if (js==is)
                eloc=cfunctional[sys->species[is]->type][sys->species[is]->type]
                      ->Energy(PolFloor(sys->species[is],ALPHA,rho[is][ALPHA],rho[is][BETA]),PolFloor(sys->species[is],BETA,rho[is][BETA],rho[is][ALPHA]));
              else
                eloc=cfunctional[sys->species[is]->type][sys->species[js]->type]
                      ->Energy(total[is],total[js]);
              const double contribution=gw[igp]*eloc;
              P.ec+=contribution;
              if (js==is) P.ec_same_species[is]+=contribution;
              else { P.ec_pair[is][js]+=contribution; P.ec_pair[js][is]+=contribution; }
              const double elapsed=ADFTSeconds(correlation_start);
              if (js==is) P.time_grid_correlation_species[is]+=elapsed;
              else
              {
                P.time_grid_correlation_species[is]+=0.5*elapsed;
                P.time_grid_correlation_species[js]+=0.5*elapsed;
              }
              P.grid_correlation_evaluations[is]++;
              if (js!=is) P.grid_correlation_evaluations[js]++;
            }
  
          for (size_t is=0;is<ns;is++)
            for (size_t js=0;js<ns;js++)
            {
              const ADFTClock::time_point correlation_start=ADFTClock::now();
              Species *si=sys->species[is],*sj=sys->species[js];
              if (js==is)
              {
                for (int spin=0;spin<si->ActiveSpinBlocks();spin++)
                  potential[is][spin]+=
                    cfunctional[si->type][si->type]->Potential(PolFloor(si,ALPHA,rho[is][ALPHA],rho[is][BETA]),PolFloor(si,BETA,rho[is][BETA],rho[is][ALPHA]),spin);
              }
              else
              {
                const double vpair=cfunctional[si->type][sj->type]->Potential(total[is],total[js],0);
                for (int spin=0;spin<si->ActiveSpinBlocks();spin++) potential[is][spin]+=vpair;
              }
              // This ordered loop builds the potential of species is.  Charge
              // the work to that species so no pair operation is counted twice.
              P.time_grid_correlation_species[is]+=ADFTSeconds(correlation_start);
              P.grid_correlation_evaluations[is]++;
            }
  
          // EPC17-2 is spin-summed and has two independent functional derivatives.
          if (use_epc)
            for (size_t ie=0;ie<ns;ie++) if (sys->species[ie]->type==ELECTRON)
              for (size_t ip=0;ip<ns;ip++)
                if (EPCPartner(epc_kind,sys->species[ip]->type))
                {
                  const ADFTClock::time_point epc_start=ADFTClock::now();
                  double dn[3]={0.0,0.0,0.0};
                  if (epc_kind==3 && total[ie]>=1.0e-12)
                    DensityGradient(ie,gx[igp],gy[igp],gz[igp],&dbas[0],dn);
                  const EPCResult r=EPCFunctional::Pair(epc_kind,total[ie],total[ip],
                                                        dn[0]*dn[0]+dn[1]*dn[1]+dn[2]*dn[2]);
                  if (r.electron_gradient!=0.0)
                    for (int spin=0;spin<sys->species[ie]->ActiveSpinBlocks();spin++)
                      for (int k=0;k<dabas;k++)
                        P.z[zoff[ie]+spin][k]+=(gw[igp]*r.electron_gradient*
                          (dn[0]*dbas[k]+dn[1]*dbas[dabas+k]+dn[2]*dbas[2*dabas+k]));
                  const double contribution=gw[igp]*r.energy_density;
                  P.epc_energy+=contribution; P.ec+=contribution;
                  P.epc_species[ie]+=0.5*contribution;
                  P.epc_species[ip]+=0.5*contribution;
                  P.ec_pair[ie][ip]+=contribution; P.ec_pair[ip][ie]+=contribution;
                  for (int spin=0;spin<sys->species[ie]->ActiveSpinBlocks();spin++)
                    potential[ie][spin]+=r.electron_potential;
                  for (int spin=0;spin<sys->species[ip]->ActiveSpinBlocks();spin++)
                    potential[ip][spin]+=r.proton_potential;
                  const double elapsed=ADFTSeconds(epc_start);
                  P.time_grid_epc_species[ie]+=0.5*elapsed;
                  P.time_grid_epc_species[ip]+=0.5*elapsed;
                  P.grid_epc_evaluations[ie]++;
                  P.grid_epc_evaluations[ip]++;
                }
  
          for (size_t is=0;is<ns;is++)
            for (int spin=0;spin<sys->species[is]->ActiveSpinBlocks();spin++)
            {
              const double weighted=gw[igp]*potential[is][spin];
              for (int k=0;k<dabas;k++)
                P.z[zoff[is]+spin][k]+=(abas[k]*weighted);
            }
        }
        }
        }
    }
    for (int irad=0;irad<nradp;irad++) part[irad].MergeInto(this,zoff,dabas);
  }
  Neighbors(0,0,sys->auxis_unique,"clear");
  for (size_t is=0;is<ns;is++)
    for (int spin=0;spin<sys->species[is]->ActiveSpinBlocks();spin++)
    {
      Species *sp=sys->species[is];
      Array projected(*sp->z[spin]);
      const ADFTClock::time_point solve_start=ADFTClock::now();
      sys->SolveGxb(sp->z[spin]);
      time_z_solve_species[is]+=ADFTSeconds(solve_start);
      Array gz(dabas);
      sp->z[spin]->Transform(sys->G,&gz);
      double r2=0.0;
      for (int k=0;k<dabas;k++)
      {
        const double r=gz.Value(k)-projected.Value(k);
        r2+=r*r;
      }
      const double rms=std::sqrt(r2/std::max(1,dabas));
      if (sp->type==ELECTRON) total_z_residual_e=std::max(total_z_residual_e,rms);
      if (sp->type==PROTON || sp->type==HYDROGEN)
        total_z_residual_p=std::max(total_z_residual_p,rms);
    }
  // un solo positron no se repele a si mismo: z-=x cancela su coulomb ajustado
  for (size_t is=0;is<ns;is++) if (sys->species[is]->SinglePositron())
  {
    for (int spin=0;spin<sys->species[is]->ActiveSpinBlocks();spin++)
      for (int k=0;k<dabas;k++)
        sys->species[is]->z[spin]->ShiftValue(k,-sys->species[is]->x[spin]->Value(k));
    ex-=fitted_coulomb_self[is]; ex_species[is]-=fitted_coulomb_self[is];
  }
  exc=ex+ec;
  for (size_t is=0;is<ns;is++) sys->species[is]->SynchronizeRestrictedSpin();
}

// Explicit nuclear derivative of the local XC/EPC quadrature at fixed
// auxiliary coefficients.  Coefficient response is assembled separately in
// Gradient through z^T db-z^T(dG)x.  This routine contains the two remaining
// local terms: motion of auxiliary basis functions/grid points and analytical
// Becke partition-weight derivatives.
// acumuladores de una capa radial del gradiente local de la malla
struct GradPart
{
  vector<double> lx,lc,le,g;
  double tcommon,texchange,tcorrelation,tepc;
  long long grid_points,basis_derivative_values,weight_derivatives;
  void Init(int natom)
  {
    lx.assign(3*natom,0.0); lc.assign(3*natom,0.0); le.assign(3*natom,0.0); g.assign(3*natom,0.0);
    tcommon=texchange=tcorrelation=tepc=0.0;
    grid_points=basis_derivative_values=weight_derivatives=0;
  }
  void MergeInto(ADFT *a,vector<Vector*>& gradient,long long& gp,long long& bv,long long& wd) const
  {
    for (size_t i=0;i<g.size();i++)
    {
      a->local_gradient_exchange[i]+=lx[i]; a->local_gradient_correlation[i]+=lc[i]; a->local_gradient_epc[i]+=le[i];
    }
    for (size_t at=0;at<gradient.size();at++)
    { gradient[at]->x+=g[3*at]; gradient[at]->y+=g[3*at+1]; gradient[at]->z+=g[3*at+2]; }
    a->time_gradient_grid_common+=tcommon; a->time_gradient_exchange+=texchange;
    a->time_gradient_correlation+=tcorrelation; a->time_gradient_epc+=tepc;
    gp+=grid_points; bv+=basis_derivative_values; wd+=weight_derivatives;
  }
};

bool ADFT::EvaluateLocalFunctionalExplicitGradient(vector<Vector*>& gradient)
{
  if (!sys || !sys->mol || !sys->auxis_unique ||
      gradient.size()!=size_t(sys->mol->Natom())) return false;
  const int natom=sys->mol->Natom();
  const int naux=sys->auxis_unique->nco;
  const size_t ns=sys->species.size();
  const ADFTClock::time_point total_gradient_start=ADFTClock::now();
  time_gradient_exchange=0.0;
  time_gradient_correlation=0.0;
  time_gradient_epc=0.0;
  time_gradient_grid_common=0.0;
  time_gradient_grid_total=0.0;
  local_gradient_exchange.assign(3*natom,0.0);
  local_gradient_correlation.assign(3*natom,0.0);
  local_gradient_epc.assign(3*natom,0.0);
  vector<int> auxiliary_center(naux,-1);
  for (size_t ia=0;ia<sys->auxis_unique->set.size();ia++)
  {
    Set *set=sys->auxis_unique->set[ia];
    for (size_t ish=0;ish<set->shell.size();ish++)
    {
      Shell *shell=set->shell[ish];
      const int first=set->ll+shell->ll;
      for (int k=0;k<shell->nco;k++) auxiliary_center[first+k]=int(ia);
    }
  }
  if (std::find(auxiliary_center.begin(),auxiliary_center.end(),-1)!=auxiliary_center.end())
    return false;
  const int epc_kind=EPCKindOf(epc_functional_name);
  const bool use_epc=(epc_kind!=0);
  // cada capa radial acumula en un GradPart; se suman en orden de capa
  const bool par=(!qm || !qm->scf || qm->scf->ParallelIntegrals());
  long long grid_points=0,basis_derivative_values=0,weight_derivatives=0;
  for (int owner=0;owner<natom;owner++)
  {
    PrepareGrid(owner,false);
    Neighbors(owner,0,sys->auxis_unique,"clear");
    vector<GradPart> part(nradp);
#ifdef AGAVE_OPENMP
#pragma omp parallel if(par)
#endif
    {
      Becke bk=*becke;   // el espacio de trabajo de becke no se comparte entre hilos
      vector<double> abas(naux),dax(naux),day(naux),daz(naux);
      vector<double> dpartx(natom),dparty(natom),dpartz(natom);
      vector< vector<double> > rho(ns),potential_x(ns),potential_c(ns),potential_epc(ns);
      vector<double> total(ns,0.0);
      vector<Vector> centre(natom,Vector(0.0,0.0,0.0));
      for (size_t is=0;is<ns;is++)
      {
        rho[is].resize(sys->species[is]->nspin);
        potential_x[is].resize(sys->species[is]->nspin);
        potential_c[is].resize(sys->species[is]->nspin);
        potential_epc[is].resize(sys->species[is]->nspin);
      }
#ifdef AGAVE_OPENMP
#pragma omp for schedule(dynamic)
#endif
      for (int irad=0;irad<nradp;irad++)
      {
        GradPart &P=part[irad];
        P.Init(natom);
        const int ll=irad*nangp,ul=(irad+1)*nangp;
        for (int igp=ll;igp<ul;igp++)
        {
          ADFTClock::time_point common_start=ADFTClock::now();
          P.grid_points++;
          GetBasis(sys->auxis_unique,gx[igp],gy[igp],gz[igp],&abas[0]);
          GetBasisDerivatives(sys->auxis_unique,gx[igp],gy[igp],gz[igp],
                              &dax[0],&day[0],&daz[0]);
          P.basis_derivative_values+=3LL*naux;
  
          std::fill(total.begin(),total.end(),0.0);
          for (size_t is=0;is<ns;is++)
          {
            Species *sp=sys->species[is];
            std::fill(rho[is].begin(),rho[is].end(),0.0);
            std::fill(potential_x[is].begin(),potential_x[is].end(),0.0);
            std::fill(potential_c[is].begin(),potential_c[is].end(),0.0);
            std::fill(potential_epc[is].begin(),potential_epc[is].end(),0.0);
            for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
            {
              rho[is][spin]=sp->x[spin]->SumProduct(&abas[0]);
              total[is]+=sp->SpinWeight(spin)*rho[is][spin];
            }
            if (sp->IsRestrictedSpin() && sp->nspin>1)
              rho[is][BETA]=rho[is][ALPHA];
          }
          P.tcommon+=ADFTSeconds(common_start);
  
          double energy_x=0.0,energy_c=0.0,energy_epc=0.0;
          ADFTClock::time_point term_start=ADFTClock::now();
          for (size_t is=0;is<ns;is++)
          {
            Species *sp=sys->species[is];
            for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
            {
              energy_x+=0.5*sp->SpinWeight(spin)*
                        xfunctional[sp->type]->Energy(rho[is][spin]);
              potential_x[is][spin]+=xfunctional[sp->type]->Potential(rho[is][spin]);
            }
          }
          P.texchange+=ADFTSeconds(term_start);
          term_start=ADFTClock::now();
          for (size_t is=0;is<ns;is++) for (size_t js=is;js<ns;js++)
          {
            Species *si=sys->species[is],*sj=sys->species[js];
            if (is==js)
              energy_c+=cfunctional[si->type][si->type]
                        ->Energy(PolFloor(sys->species[is],ALPHA,rho[is][ALPHA],rho[is][BETA]),PolFloor(sys->species[is],BETA,rho[is][BETA],rho[is][ALPHA]));
            else
              energy_c+=cfunctional[si->type][sj->type]
                        ->Energy(total[is],total[js]);
          }
          for (size_t is=0;is<ns;is++) for (size_t js=0;js<ns;js++)
          {
            Species *si=sys->species[is],*sj=sys->species[js];
            if (is==js)
            {
              for (int spin=0;spin<si->ActiveSpinBlocks();spin++)
                potential_c[is][spin]+=cfunctional[si->type][si->type]
                  ->Potential(PolFloor(si,ALPHA,rho[is][ALPHA],rho[is][BETA]),PolFloor(si,BETA,rho[is][BETA],rho[is][ALPHA]),spin);
            }
            else
            {
              const double vp=cfunctional[si->type][sj->type]
                              ->Potential(total[is],total[js],0);
              for (int spin=0;spin<si->ActiveSpinBlocks();spin++)
                potential_c[is][spin]+=vp;
            }
          }
          P.tcorrelation+=ADFTSeconds(term_start);
          term_start=ADFTClock::now();
          if (use_epc)
            for (size_t ie=0;ie<ns;ie++) if (sys->species[ie]->type==ELECTRON)
              for (size_t ip=0;ip<ns;ip++)
                if (EPCPartner(epc_kind,sys->species[ip]->type))
                {
                  const EPCResult e=EPCFunctional::Pair(epc_kind,total[ie],total[ip]);
                  energy_epc+=e.energy_density;
                  for (int spin=0;spin<sys->species[ie]->ActiveSpinBlocks();spin++)
                    potential_epc[ie][spin]+=e.electron_potential;
                  for (int spin=0;spin<sys->species[ip]->ActiveSpinBlocks();spin++)
                    potential_epc[ip][spin]+=e.proton_potential;
                }
          P.tepc+=ADFTSeconds(term_start);
  
          common_start=ADFTClock::now();
          const double partition=bk.PartitionWeightAndDerivatives(
            sys->mol,owner,gx[igp],gy[igp],gz[igp],
            &dpartx[0],&dparty[0],&dpartz[0]);
          const double weight=gwref[igp]*partition;
          for (int a=0;a<natom;a++)
          {
            const double wx=gwref[igp]*dpartx[a];
            const double wy=gwref[igp]*dparty[a];
            const double wz=gwref[igp]*dpartz[a];
            const double dx=wx*energy_x,dy=wy*energy_x,dz=wz*energy_x;
            const double cx=wx*energy_c,cy=wy*energy_c,cz=wz*energy_c;
            const double ex=wx*energy_epc,ey=wy*energy_epc,ez=wz*energy_epc;
            P.lx[3*a]+=dx;
            P.lx[3*a+1]+=dy;
            P.lx[3*a+2]+=dz;
            P.lc[3*a]+=cx;
            P.lc[3*a+1]+=cy;
            P.lc[3*a+2]+=cz;
            P.le[3*a]+=ex;
            P.le[3*a+1]+=ey;
            P.le[3*a+2]+=ez;
            P.g[3*a]+=dx+cx+ex;
            P.g[3*a+1]+=dy+cy+ey;
            P.g[3*a+2]+=dz+cz+ez;
            P.weight_derivatives+=3;
          }
          P.tcommon+=ADFTSeconds(common_start);
  
          // derivada de la densidad a x fijo; si a==owner, el punto movil
          // suma la derivada opuesta de todos los centros auxiliares
          for (size_t is=0;is<ns;is++)
          {
            Species *sp=sys->species[is];
            for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
            {
              common_start=ADFTClock::now();
              std::fill(centre.begin(),centre.end(),Vector(0.0,0.0,0.0));
              Vector all(0.0,0.0,0.0);
              for (int k=0;k<naux;k++)
              {
                const int a=auxiliary_center[k];
                if (a<0 || a>=natom) continue;
                const double coefficient=sp->x[spin]->Value(k);
                centre[a].x+=coefficient*dax[k];
                centre[a].y+=coefficient*day[k];
                centre[a].z+=coefficient*daz[k];
              }
              for (int a=0;a<natom;a++) all+=centre[a];
              P.tcommon+=ADFTSeconds(common_start);
              const double factor_x=weight*sp->SpinWeight(spin)*potential_x[is][spin];
              const double factor_c=weight*sp->SpinWeight(spin)*potential_c[is][spin];
              const double factor_epc=weight*sp->SpinWeight(spin)*potential_epc[is][spin];
              for (int a=0;a<natom;a++)
              {
                Vector drho=centre[a];
                if (a==owner) drho-=all;
                const double dx=factor_x*drho.x,dy=factor_x*drho.y,dz=factor_x*drho.z;
                const double cx=factor_c*drho.x,cy=factor_c*drho.y,cz=factor_c*drho.z;
                const double ex=factor_epc*drho.x,ey=factor_epc*drho.y,ez=factor_epc*drho.z;
                P.lx[3*a]+=dx;
                P.lx[3*a+1]+=dy;
                P.lx[3*a+2]+=dz;
                P.lc[3*a]+=cx;
                P.lc[3*a+1]+=cy;
                P.lc[3*a+2]+=cz;
                P.le[3*a]+=ex;
                P.le[3*a+1]+=ey;
                P.le[3*a+2]+=ez;
                P.g[3*a]+=dx+cx+ex;
                P.g[3*a+1]+=dy+cy+ey;
                P.g[3*a+2]+=dz+cz+ez;
              }
            }
          }
        }
      }
    }
    for (int irad=0;irad<nradp;irad++)
      part[irad].MergeInto(this,gradient,grid_points,basis_derivative_values,weight_derivatives);
  }
  Neighbors(0,0,sys->auxis_unique,"clear");
  ResultTable out(qm,"gradient_local_grid_counters");
  if (out.good())
  {
    out << "grid_points,basis_derivative_values,becke_weight_derivatives,policy\n";
    out << grid_points << "," << basis_derivative_values << ","
        << weight_derivatives << ",ANALYTICAL_AUX_BASIS_AND_BECKE\n";
  }
  time_gradient_grid_total=ADFTSeconds(total_gradient_start);
  return true;
}

// grad de la densidad ajustada; d guarda dx,dy,dz de la base auxiliar
void ADFT::DensityGradient(size_t is,double x,double y,double z,double *d,double *dn)
{
  const int n=sys->auxis_unique->nco;
  Species *sp=sys->species[is];
  GetBasisDerivatives(sys->auxis_unique,x,y,z,d,d+n,d+2*n);
  for (int c=0;c<3;c++)
  {
    dn[c]=0.0;
    for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
      dn[c]+=sp->SpinWeight(spin)*sp->x[spin]->SumProduct(d+c*n);
  }
}

void ADFT::KernelMatrix(Matrix *f, size_t speca, size_t specb, size_t spina,size_t spinb)
{
  double fxc,rhoa,rhob;
  int dabas,iatom,ibas,igp,jbas,natom;
  double *abas;

  dabas = sys->auxis_unique->nco;
  abas = new double[dabas];

  // Initialize
  f->SetZero();
 
  const int epc_kind=EPCKindOf(epc_functional_name);
  const bool use_epc=(epc_kind!=0);
  const size_t ns=sys->species.size();
  const int ta=sys->species[speca]->type,tb=sys->species[specb]->type;
  // nucleo identicamente nulo: espin vacio del bloque de hartree, H-H, H-e sin epc
  if ((int)spina>=sys->species[speca]->ActiveSpinBlocks() ||
      (int)spinb>=sys->species[specb]->ActiveSpinBlocks() ||
      (ta==HYDROGEN && tb==HYDROGEN && speca!=specb) ||
      (!use_epc && (ta==HYDROGEN)!=(tb==HYDROGEN)))
  {
    delete[] abas;
    return;
  }
  vector<double> total(ns,0.0);
  // f_xc ~ rho^-2/3 diverge en los nodos de la densidad ajustada: entre 0 y rho_min se cambia por
  // f(rho_min) t(16-15t), t=rho/rho_min: va a 0 con rho y empalma en rho_min. la integral de f, v(rho_min)=3 rho_min f(rho_min),
  // solo se conserva en el intercambio; en la correlacion (dos espines, otra ley) no.
  // vale para nodos (rho cruza 0 casi lineal); en una cola difusa sesga: alfa de H 5.20 -> 4.9 a 6.3 segun rho_min
  auto soft=[](double t){ return t*(16.0-15.0*t); };
  const double rho_min=sys->adpt_kernel_rho_min;
  // un espin sin particulas no se toca (ver PolFloor)
  auto low=[&](size_t spin,double rho){ Species *s=sys->species[speca]; return rho>0.0 && rho<rho_min && s->npart[spin]+s->frac[spin]>0; };
  vector<double> dbas(epc_kind==3 ? 3*dabas : 0),dn2(dabas);

  natom = sys->mol->Natom();
  for (iatom=0;iatom<natom;iatom++)
  {
    PrepareGrid(iatom);
    Neighbors(iatom,0,sys->auxis_unique,"clear");
    for (igp=0;igp<ngp;igp++)
    {
      GetBasis(sys->auxis_unique,gx[igp],gy[igp],gz[igp],abas);
      rhoa = sys->species[speca]->x[spina]->SumProduct(abas);
      rhob = sys->species[specb]->x[spinb]->SumProduct(abas);
      fxc = 0.0;
      double fepc = 0.0;
      if (use_epc)
      {
        for (size_t is=0;is<ns;is++)
        {
          Species *sp=sys->species[is];
          total[is]=0.0;
          for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
            total[is]+=sp->SpinWeight(spin)*sp->x[spin]->SumProduct(abas);
        }
        const bool pa=EPCPartner(epc_kind,ta),pb=EPCPartner(epc_kind,tb);
        double kee,kep,kpp;
        if (epc_kind>=2)
        {
          size_t ie=ns; double p=0.0;
          for (size_t js=0;js<ns;js++)
          {
            if (sys->species[js]->type==ELECTRON) ie=js;
            if (EPCPartner(epc_kind,sys->species[js]->type)) p+=total[js];
          }
          const bool ee=(ta==ELECTRON && speca==specb),ep=(ta==ELECTRON && pb),pe=(pa && tb==ELECTRON);
          if (ie<ns && total[ie]>=1.0e-12 && (ee || ep || pe))
          {
            double dn[3]={0.0,0.0,0.0};
            BNTerms h;
            if (epc_kind==3) DensityGradient(ie,gx[igp],gy[igp],gz[igp],&dbas[0],dn);
            EPCFunctional::BNGradient(total[ie],dn[0]*dn[0]+dn[1]*dn[1]+dn[2]*dn[2],
                                      epc_kind==3 ? BN_ALPHA : 0.0,h);
            if (ee) fepc=p*h.nn; else fepc=h.n;
            if (epc_kind==3)
            {
              const double *d=&dbas[0];
              for (int k=0;k<dabas;k++)
                dn2[k]=2.0*(dn[0]*d[k]+dn[1]*d[dabas+k]+dn[2]*d[2*dabas+k]);
              for (int k=0;k<dabas;k++)
                for (int l=0;l<dabas;l++)
                {
                  double v;
                  if (ee) v=p*(h.ng*(dn2[k]*abas[l]+abas[k]*dn2[l])+h.gg*dn2[k]*dn2[l]+
                    2.0*h.g*(d[k]*d[l]+d[dabas+k]*d[dabas+l]+d[2*dabas+k]*d[2*dabas+l]));
                  else v=h.g*(ep ? dn2[k]*abas[l] : abas[k]*dn2[l]);
                  f->ShiftValue(k,l,gw[igp]*v);
                }
            }
          }
        }
        else if (speca==specb)
        {
          for (size_t js=0;js<ns;js++)
          {
            const int tj=sys->species[js]->type;
            if (ta==ELECTRON && EPCPartner(epc_kind,tj))
            { EPCFunctional::Kernel17_2(total[speca],total[js],kee,kep,kpp); fepc+=kee; }
            else if (pa && tj==ELECTRON)
            { EPCFunctional::Kernel17_2(total[js],total[speca],kee,kep,kpp); fepc+=kpp; }
          }
        }
        else if ((ta==ELECTRON && pb) || (pa && tb==ELECTRON))
        {
          const size_t ie=(ta==ELECTRON)?speca:specb,ip=(ta==ELECTRON)?specb:speca;
          EPCFunctional::Kernel17_2(total[ie],total[ip],kee,kep,kpp); fepc+=kep;
        }
      }
      if (speca==specb)
      {
        // misma especie: el nucleo de correlacion depende de (rho_alfa,rho_beta) de la especie, no de x[spina],x[spinb]
        const size_t nsp=sys->species[speca]->nspin;
        const double xa=sys->species[speca]->x[ALPHA]->SumProduct(abas);
        const double xb=sys->species[speca]->x[nsp>1?BETA:ALPHA]->SumProduct(abas);
        double ra=PolFloor(sys->species[speca],ALPHA,xa,xb);
        double rb=PolFloor(sys->species[speca],BETA,xb,xa);
        const bool la=low(ALPHA,ra),lb=low(nsp>1?BETA:ALPHA,rb);
        const double sa=ra/rho_min,sb=rb/rho_min;
        if (la) ra=rho_min;
        if (lb) rb=rho_min;
        fxc = cfunctional[sys->species[speca]->type][sys->species[specb]->type]->Kernel(ra,rb,spina,spinb);
        if (la && lb) fxc*=soft(0.5*(sa+sb));
        else if (spina==spinb && (spina==ALPHA ? la : lb)) fxc*=soft(spina==ALPHA ? sa : sb);
      }
      else
      {
        fxc = cfunctional[sys->species[speca]->type][sys->species[specb]->type]->Kernel(rhoa,rhob,speca,specb);
      }
      if ((speca==specb)&&(spina==spinb)) 
        fxc += low(spina,rhoa) ? soft(rhoa/rho_min)*xfunctional[sys->species[speca]->type]->Kernel(rho_min)
                               : xfunctional[sys->species[speca]->type]->Kernel(rhoa);
      fxc += fepc;
      fxc = gw[igp]*fxc;
      if (fxc==0.0) continue;
      for (ibas=0;ibas<dabas;ibas++)
      {
        double *row=f->values+size_t(ibas)*dabas;
        const double t=fxc*abas[ibas];
        for (jbas=0;jbas<dabas;jbas++) row[jbas]+=t*abas[jbas];
      }
    }
  }

  if (speca==specb && spina==spinb && sys->species[speca]->SinglePositron())
    for (ibas=0;ibas<dabas;ibas++)
      for (jbas=0;jbas<dabas;jbas++)
        f->ShiftValue(ibas,jbas,-(*sys->G)(ibas,jbas));

  delete[] abas;
}
