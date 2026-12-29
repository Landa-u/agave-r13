/*
This file is part of Agave software.

Cite as follows:
R. Flores-Moreno, Agave 2, Guadalajara Jal. (2026)
*/
#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <sstream>
#include <strings.h>
#include <vector>

#include <Basis.h>
#include <Atom.h>
#include <Array.h>
#include <Evaluator.h>
#include <EPCFunctional.h>
#include <XFunctional.h>
#include <CFunctional.h>
#include <Global.h>
#include <Grid.h>
#include <Integrator.h>
#include <Math.h>
#include <Matrix.h>
#include <PlotTypes.h>
#include <Set.h>
#include <Shell.h>
#include <Species.h>
#include <Structure.h>
#include <Surface.h>
#include <System.h>
#include <Time.h>
#include <StaticAnalysis.h>

using namespace std;

SurfaceFieldData::SurfaceFieldData()
  : grid_revision(0),system_revision(0),minimum(0.0),maximum(0.0),
    integral(0.0),squared_integral(0.0),evaluation_seconds(0.0),valid(false)
{
}

Surface::Surface(System *s,Grid *g)
  : sys(s),grid(g),type(ISO),style(SOLID_STYLE),species(-1),
    spin(ALPHA),orbital_number(0),reference_atom(0),point_size(1),line_width(1),nscalar(0),
    triangle_count(0),iso(0.0),list(0),field(new SurfaceFieldData),color_field(),visible(true),
    plane_axis(2),plane_layer(0)
{
  name[0]='\0';
  scale[0]=-1.0; scale[1]=1.0; scale[2]=0.1;
  color[0]=1.0; color[1]=0.0; color[2]=0.0; color[3]=1.0;
}

Surface::Surface(const Surface& other)
  : sys(other.sys),grid(other.grid),type(other.type),style(other.style),
    species(other.species),spin(other.spin),
    orbital_number(other.orbital_number),reference_atom(other.reference_atom),point_size(other.point_size),
    line_width(other.line_width),nscalar(other.nscalar),
    triangle_count(other.triangle_count),iso(other.iso),list(other.list),
    field(other.field),color_field(other.color_field),color_field_name(other.color_field_name),
    layer(other.layer),visible(other.visible),cmap(other.cmap),
    plane_axis(other.plane_axis),plane_layer(other.plane_layer)
{
  std::strncpy(name,other.name,MAXSTR-1); name[MAXSTR-1]='\0';
  for (int i=0;i<4;i++) color[i]=other.color[i];
  for (int i=0;i<3;i++) scale[i]=other.scale[i];
}

Surface::~Surface() {}

SurfaceFieldKind Surface::FieldKind() const
{
  if(strcasecmp(name,"OPPOSITE SPIN CONTACT")==0)return FIELD_CONTACT;
  if(strcasecmp(name,"WEIZSAECKER KINETIC DENSITY")==0)return FIELD_WEIZSAECKER;
  if(strcasecmp(name,"PAULI KINETIC DENSITY")==0)return FIELD_PAULI;
  if(strcasecmp(name,"KINETIC ENERGY DENSITY")==0)return FIELD_KINETIC_DENSITY;
  if(strcasecmp(name,"PAIR DENSITY")==0)return FIELD_PAIR_DENSITY;
  if(strcasecmp(name,"FERMI HOLE")==0)return FIELD_FERMI_HOLE;
  if (strcasecmp(name,"GTO DENSITY")==0) return FIELD_GTO_DENSITY;
  if (strcasecmp(name,"GTO")==0 || strcasecmp(name,"GTO WAVEFUNCTION")==0)
    return FIELD_GTO;
  if (strcasecmp(name,"ORBITAL DENSITY")==0) return FIELD_ORBITAL_DENSITY;
  if (strcasecmp(name,"ORBITAL")==0 ||
      strcasecmp(name,"ORBITAL WAVEFUNCTION")==0 ||
      strcasecmp(name,"WAVEFUNCTION")==0)
    return FIELD_ORBITAL;
  if (strcasecmp(name,"PARTICLE DENSITY")==0)
  {
    if (spin==ALPHA) return FIELD_ALPHA_DENSITY;
    if (spin==BETA) return FIELD_BETA_DENSITY;
    if (spin==2) return FIELD_SPIN_DENSITY;
    return FIELD_TOTAL_PARTICLE_DENSITY;
  }
  if (strcasecmp(name,"TOTAL PARTICLE DENSITY")==0 ||
      strcasecmp(name,"ELECTRON DENSITY")==0 ||
      strcasecmp(name,"PROTON DENSITY")==0 ||
      strcasecmp(name,"POSITRON DENSITY")==0)
    return FIELD_TOTAL_PARTICLE_DENSITY;
  if (strcasecmp(name,"ALPHA DENSITY")==0 ||
      strcasecmp(name,"PARTICLE DENSITY ALPHA")==0 ||
      strcasecmp(name,"ELECTRON DENSITY ALPHA")==0 ||
      strcasecmp(name,"PROTON DENSITY ALPHA")==0) return FIELD_ALPHA_DENSITY;
  if (strcasecmp(name,"BETA DENSITY")==0 ||
      strcasecmp(name,"PARTICLE DENSITY BETA")==0 ||
      strcasecmp(name,"ELECTRON DENSITY BETA")==0 ||
      strcasecmp(name,"PROTON DENSITY BETA")==0) return FIELD_BETA_DENSITY;
  if (strcasecmp(name,"SPIN DENSITY")==0 ||
      strcasecmp(name,"PARTICLE SPIN DENSITY")==0 ||
      strcasecmp(name,"ELECTRON SPIN DENSITY")==0 ||
      strcasecmp(name,"PROTON SPIN DENSITY")==0) return FIELD_SPIN_DENSITY;
  if (strcasecmp(name,"CHARGE DENSITY")==0 ||
      strcasecmp(name,"QUANTUM CHARGE DENSITY")==0)
    return FIELD_QUANTUM_CHARGE_DENSITY;
  if (strcasecmp(name,"RESPONSE")==0 || strcasecmp(name,"RESPONSE DENSITY")==0)
  {
    if (spin==ALPHA) return FIELD_ALPHA_RESPONSE_DENSITY;
    if (spin==BETA) return FIELD_BETA_RESPONSE_DENSITY;
    if (spin==2) return FIELD_SPIN_RESPONSE_DENSITY;
    return FIELD_TOTAL_RESPONSE_DENSITY;
  }
  if (strcasecmp(name,"TOTAL RESPONSE DENSITY")==0)
    return FIELD_TOTAL_RESPONSE_DENSITY;
  if (strcasecmp(name,"ALPHA RESPONSE DENSITY")==0)
    return FIELD_ALPHA_RESPONSE_DENSITY;
  if (strcasecmp(name,"BETA RESPONSE DENSITY")==0)
    return FIELD_BETA_RESPONSE_DENSITY;
  if (strcasecmp(name,"SPIN RESPONSE DENSITY")==0)
    return FIELD_SPIN_RESPONSE_DENSITY;
  if (strcasecmp(name,"RESPONSE CHARGE DENSITY")==0)
    return FIELD_RESPONSE_CHARGE_DENSITY;
  if (strcasecmp(name,"FUKUI REMOVAL")==0) return FIELD_FUKUI_REMOVAL;
  if (strcasecmp(name,"FUKUI ADDITION")==0) return FIELD_FUKUI_ADDITION;
  if (strcasecmp(name,"FUKUI AVERAGE")==0) return FIELD_FUKUI_AVERAGE;
  if (strcasecmp(name,"SOFTNESS REMOVAL")==0) return FIELD_SOFTNESS_REMOVAL;
  if (strcasecmp(name,"SOFTNESS ADDITION")==0) return FIELD_SOFTNESS_ADDITION;
  if (strcasecmp(name,"SOFTNESS AVERAGE")==0) return FIELD_SOFTNESS_AVERAGE;
  if (strcasecmp(name,"FUKUI DUAL")==0) return FIELD_FUKUI_DUAL;
  if (strcasecmp(name,"XC POTENTIAL")==0 || strcasecmp(name,"ELECTRON XC POTENTIAL")==0)
    return FIELD_XC_POTENTIAL;
  if (strcasecmp(name,"EPC POTENTIAL ELECTRON")==0 || strcasecmp(name,"EPC ELECTRON POTENTIAL")==0)
    return FIELD_EPC_ELECTRON_POTENTIAL;
  if (strcasecmp(name,"EPC POTENTIAL PROTON")==0 || strcasecmp(name,"EPC PROTON POTENTIAL")==0)
    return FIELD_EPC_PROTON_POTENTIAL;
  if (strcasecmp(name,"EXTERNAL POTENTIAL")==0) return FIELD_EXTERNAL_POTENTIAL;
  if (strcasecmp(name,"INDUCED DENSITY")==0) return FIELD_INDUCED_DENSITY;
  if (strcasecmp(name,"TRANSITION DENSITY")==0) return FIELD_TRANSITION_DENSITY;
  if (strcasecmp(name,"DIFFERENCE DENSITY")==0) return FIELD_DIFFERENCE_DENSITY;
  if (strcasecmp(name,"COULOMB POTENTIAL")==0 || strcasecmp(name,"FITTED COULOMB POTENTIAL")==0)
    return FIELD_COULOMB_POTENTIAL;
  if (strcasecmp(name,"LOCAL KS POTENTIAL")==0 || strcasecmp(name,"KS LOCAL POTENTIAL")==0)
    return FIELD_LOCAL_KS_POTENTIAL;
  return FIELD_UNKNOWN;
}

bool Surface::IsNonNegativeField() const
{
  const SurfaceFieldKind kind=FieldKind();
  return kind==FIELD_PAIR_DENSITY || kind==FIELD_CONTACT || kind==FIELD_WEIZSAECKER || kind==FIELD_KINETIC_DENSITY || kind==FIELD_GTO_DENSITY || kind==FIELD_ORBITAL_DENSITY ||
         kind==FIELD_TOTAL_PARTICLE_DENSITY ||
         kind==FIELD_ALPHA_DENSITY || kind==FIELD_BETA_DENSITY;
}

bool Surface::IsSignedField() const
{
  return !IsNonNegativeField();
}

string Surface::CacheKey() const
{
  ostringstream key;
  key << (int)FieldKind() << ':' << species << ':' << spin << ':'
      << orbital_number;
  if(FieldKind()==FIELD_PAIR_DENSITY || FieldKind()==FIELD_FERMI_HOLE)
    key << ":reference_atom=" << reference_atom;
  if((FieldKind()==FIELD_TRANSITION_DENSITY || FieldKind()==FIELD_DIFFERENCE_DENSITY) &&
     sys && species>=0 && species<(int)sys->species.size())
    key << ":run=" << sys->species[species]->excited.run;
  return key.str();
}

bool Surface::CanReuseField(const Surface& other) const
{
  return grid && sys && other.field && other.field->valid &&
         CacheKey()==other.CacheKey() &&
         other.field->grid_revision==grid->revision &&
         other.field->system_revision==sys->field_revision;
}

void Surface::ShareFieldFrom(const Surface& other)
{
  field=other.field;
  nscalar=field ? (int)field->scalar.size() : 0;
}

shared_ptr<SurfaceFieldData> Surface::FieldData() const
{
  return field;
}

void Surface::SetFieldData(const shared_ptr<SurfaceFieldData>& data)
{
  field=data;
  nscalar=field ? (int)field->scalar.size() : 0;
}

void Surface::SetColorFieldData(const shared_ptr<SurfaceFieldData>& data,const std::string& name)
{
  color_field=data;
  color_field_name=name;
}

bool Surface::SetSampledScalar(const vector<double>& values)
{
  if(!grid || values.size()!=size_t(grid->npoint[0]))return false;
  field.reset(new SurfaceFieldData);field->scalar=values;
  FinalizeField();field->grid_revision=grid->revision;
  field->system_revision=sys->field_revision;field->valid=true;
  nscalar=values.size();return true;
}

void Surface::SetTriangleCount(int n)
{
  triangle_count=n;
}

void Surface::SetError(const string& error)
{
  if (!field) field.reset(new SurfaceFieldData);
  field->valid=false;
  field->error=error;
  field->scalar.clear(); field->gx.clear(); field->gy.clear(); field->gz.clear();
  nscalar=0;
  cerr << "SURFACE ERROR [" << name << "]: " << error << endl;
}

void Surface::EnsureStorage()
{
  if (!field) field.reset(new SurfaceFieldData);
  if (!grid || grid->npoint[0]<=0)
  {
    field->scalar.clear(); nscalar=0; return;
  }
  field->scalar.assign(grid->npoint[0],0.0);
  nscalar=grid->npoint[0];
}

bool Surface::ValidateField(string *reason)
{
  if (!sys || !grid)
  {
    if (reason) *reason="missing system or grid";
    return false;
  }
  if (grid->npoint[0]<=0)
  {
    if (reason) *reason="empty visualization grid";
    return false;
  }
  const SurfaceFieldKind kind=FieldKind();
  if (kind==FIELD_UNKNOWN)
  {
    if (reason) *reason=string("unknown field: ")+name;
    return false;
  }
  return Available(reason);
}

// Setup allocates the density matrices empty: one that holds nothing is as good as absent.
static bool Filled(Matrix *m,int n)
{
  if (!m) return false;
  for (int i=0;i<n;i++) for (int j=0;j<n;j++) if ((*m)(i,j)!=0.0) return true;
  return false;
}

static bool HasDensity(Species *sp,bool response)
{
  if (!sp || !sp->basis) return false;
  for (int s=0;s<sp->nspin && s<2;s++)
    if (Filled(response ? sp->P1[s] : sp->P[s],sp->basis->nco)) return true;
  return false;
}

// The one rule of what can be computed from what the system holds now (gate U3c-2):
// the Rendering field list asks it and Compute refuses on it. It needs no grid.
bool Surface::Available(string *reason)
{
  string scratch;
  string &why=reason ? *reason : scratch;
  why.clear();
  if (!sys) { why="missing system"; return false; }
  const SurfaceFieldKind kind=FieldKind();
  if (kind==FIELD_UNKNOWN) { why=string("unknown field: ")+name; return false; }

  // Fields of the whole system: the selected species does not matter.
  if (kind>=FIELD_FUKUI_REMOVAL && kind<=FIELD_FUKUI_DUAL)
  {
    Species *e=(species<0 || species>=(int)sys->species.size()) ? 0 : sys->species[species];
    if (!e || !e->basis) { why="an active species is required for Fukui fields"; return false; }
    const bool needL=(kind!=FIELD_FUKUI_ADDITION && kind!=FIELD_SOFTNESS_ADDITION);
    const bool needR=(kind!=FIELD_FUKUI_REMOVAL && kind!=FIELD_SOFTNESS_REMOVAL);
    if ((needL && e->response_status[0]==2) || (needR && e->response_status[1]==2))
    { why="not certified: the linear response of this field did not converge"; return false; }
    if ((needL && e->FUKUIL && e->response_status[0]!=1) || (needR && e->FUKUIR && e->response_status[1]!=1))
    { why="this file does not record whether the field converged"; return false; }
    if ((needL && !e->FUKUIL) || (needR && !e->FUKUIR) ||
        (kind>=FIELD_SOFTNESS_REMOVAL && kind<=FIELD_SOFTNESS_AVERAGE && e->global_softness<=0.0))
    { why="Fukui matrices are not available; calculate the corresponding property first"; return false; }
    return true;
  }
  if (kind==FIELD_QUANTUM_CHARGE_DENSITY || kind==FIELD_RESPONSE_CHARGE_DENSITY)
  {
    const bool response=(kind==FIELD_RESPONSE_CHARGE_DENSITY);
    for (size_t i=0;response && i<sys->species.size();i++)
      if (sys->species[i]->response_status[2]==2) { why="not certified: the linear response did not converge"; return false; }
    for (size_t i=0;i<sys->species.size();i++) if (HasDensity(sys->species[i],response)) return true;
    why=response ? "response matrices are not available for any active species"
                 : "density matrices are not available for any active species";
    return false;
  }

  const bool epc=(kind==FIELD_EPC_ELECTRON_POTENTIAL || kind==FIELD_EPC_PROTON_POTENTIAL);
  if (epc)
  {
    int iproton=sys->FindSpeciesIndex(PROTON);
    if (iproton<0) iproton=sys->FindSpeciesIndex(HYDROGEN);
    if (sys->FindSpeciesIndex(ELECTRON)<0 || iproton<0)
    { why="EPC potential requires active electron and proton species"; return false; }
  }
  if (species<0 || species>=(int)sys->species.size() || !sys->species[species])
  { why="selected quantum species is not active"; return false; }
  Species *sp=sys->species[species];
  if (!sp->basis || sp->basis->nco<1) { why="selected species has no prepared basis"; return false; }
  if (kind==FIELD_GTO || kind==FIELD_GTO_DENSITY || kind==FIELD_EXTERNAL_POTENTIAL) return true;

  if (kind==FIELD_ORBITAL || kind==FIELD_ORBITAL_DENSITY)   // coefficients, not the density, are what BuildOrbital reads
  {
    if (spin<0 || spin>=sp->nspin || !Filled(sp->C[spin],sp->basis->nco))
    { why="requested molecular orbital is not available"; return false; }
    return true;
  }

  if (kind==FIELD_INDUCED_DENSITY)
  {
    if (sp->rt_reference[0].empty()) { why="propagate RT-ADFT first"; return false; }
    return true;
  }

  if (kind==FIELD_TRANSITION_DENSITY || kind==FIELD_DIFFERENCE_DENSITY)
  {
    if (!sp->excited.Count() || sp->excited.revision!=sys->field_revision) { why="compute the TD-DFT excitations first"; return false; }
    if (kind==FIELD_TRANSITION_DENSITY && sp->excited.triplet) { why="triplet states have no transition density"; return false; }
    if (orbital_number<0 || orbital_number>=sp->excited.Count()) { why="that excited state was not computed"; return false; }
    return true;
  }

  const bool response=(kind==FIELD_TOTAL_RESPONSE_DENSITY || kind==FIELD_ALPHA_RESPONSE_DENSITY ||
                       kind==FIELD_BETA_RESPONSE_DENSITY || kind==FIELD_SPIN_RESPONSE_DENSITY);
  if (response && sp->response_status[2]==2) { why="not certified: the linear response did not converge"; return false; }
  if (!HasDensity(sp,response))
  {
    why=response ? "response-density matrices are not available; run ADPT/linear response first"
                 : "particle-density matrices are not available; prepare or run the SCF first";
    return false;
  }
  Matrix **p=response ? sp->P1 : sp->P;
  const int n=sp->basis->nco;
  const bool both=(sp->nspin>BETA && p[ALPHA] && p[BETA]);

  switch (kind)
  {
    case FIELD_COULOMB_POTENTIAL:
    case FIELD_LOCAL_KS_POTENTIAL:
      if (!sys->gaussi) { why="unable to evaluate the electrostatic potential of the fitted ADFT charge density"; return false; }
      // fall through
    case FIELD_XC_POTENTIAL:
    case FIELD_EPC_ELECTRON_POTENTIAL:
    case FIELD_EPC_PROTON_POTENTIAL:
      if (!sys->auxis_unique || sys->auxis_unique->nco<1)
      { why="ADFT auxiliary basis is required for local XC/EPC/KS/Coulomb potential fields"; return false; }
      if (epc && strcasecmp(sys->active_epc_functional.c_str(),"EPC17-2")!=0 &&
                 strcasecmp(sys->active_epc_functional.c_str(),"EPC17")!=0)
      { why="EPC17-2 is not active in the loaded calculation"; return false; }
      if (kind==FIELD_XC_POTENTIAL && sp->type!=ELECTRON)
      { why="XC potential visualization currently supports the electronic species"; return false; }
      return true;
    case FIELD_ALPHA_DENSITY:
    case FIELD_ALPHA_RESPONSE_DENSITY:
      if (!Filled(p[ALPHA],n)) { why="the alpha channel of this species is empty"; return false; }
      return true;
    case FIELD_BETA_DENSITY:
    case FIELD_BETA_RESPONSE_DENSITY:
      if (sp->nspin<=BETA || !Filled(p[BETA],n)) { why="the beta channel of this species is empty"; return false; }
      return true;
    case FIELD_SPIN_DENSITY:
    case FIELD_SPIN_RESPONSE_DENSITY:
      if (!both)
      {
        why=response ? "both alpha and beta response matrices are required for spin response density"
                     : "both alpha and beta matrices are required for spin density";
        return false;
      }
      if (sp->ActiveSpinBlocks()<2) { why="the spin density of a restricted species is zero"; return false; }
      return true;
    case FIELD_CONTACT:
    case FIELD_PAULI:
      if (sp->hydrogen_hartree_block)
      { why="Pauli/opposite-spin contact is not a same-species determinant property for a distinguishable Hartree block"; return false; }
      if (kind==FIELD_CONTACT && (!both || !Filled(p[ALPHA],n) || !Filled(p[BETA],n)))
      { why="opposite-spin contact requires particles in both spin channels"; return false; }
      return true;
    case FIELD_PAIR_DENSITY:
    case FIELD_FERMI_HOLE:
      if (sp->hydrogen_hartree_block) { why="Pair density requires a fermionic species"; return false; }
      return true;
    default:
      return true;
  }
}

bool Surface::BuildDensityLike(Matrix *P,Matrix *Q,Basis *basis,
                               const char *option,vector<double> *target)
{
  if (!P || !basis || basis->nco<1 || !target) return false;
  const int nco=basis->nco;
  const int ni=grid->npoint[1],nj=grid->npoint[2],nk=grid->npoint[3];
  target->assign(grid->npoint[0],0.0);
  const bool average=Q && strncasecmp(option,"Average",7)==0;
  const bool subtract=Q && strncasecmp(option,"Substract",9)==0;
  const bool add=Q && strncasecmp(option,"Add",3)==0;

#ifdef AGAVE_OPENMP
#pragma omp parallel
#endif
  {
    vector<double> x(ni),y(ni),z(ni);
    vector<double> basis_values((size_t)ni*nco,0.0);
#ifdef AGAVE_OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
    for (int k=0;k<nk;k++) for (int j=0;j<nj;j++)
    {
      grid->GetRowOfPoints(1,j,k,&x[0],&y[0],&z[0]);
      GetBasisBatch(basis,&x[0],&y[0],&z[0],&basis_values[0],ni);
      for (int ip=0;ip<ni;ip++)
      {
        const double *g=&basis_values[(size_t)ip*nco];
        double pv=0.0,qv=0.0;
        for (int mu=0;mu<nco;mu++)
        {
          pv += (*P)(mu,mu)*g[mu]*g[mu];
          if (average || subtract || add) qv += (*Q)(mu,mu)*g[mu]*g[mu];
          for (int nu=mu+1;nu<nco;nu++)
          {
            pv += ((*P)(mu,nu)+(*P)(nu,mu))*g[mu]*g[nu];
            if (average || subtract || add)
              qv += ((*Q)(mu,nu)+(*Q)(nu,mu))*g[mu]*g[nu];
          }
        }
        const double value=average ? 0.5*(pv+qv) :
                           (subtract ? pv-qv : (add ? pv+qv : pv));
        (*target)[grid->Index(ip,j,k)]=value;
      }
    }
  }
  return true;
}

bool Surface::BuildParticleDensity(int species_index,int spin_mode,bool response)
{
  if (species_index<0 || species_index>=(int)sys->species.size()) return false;
  Species *sp=sys->species[species_index];
  if (!sp || !sp->basis) return false;

  // cada H cuantico es una especie: la densidad de HYDROGEN las suma
  const bool all=sp->type==HYDROGEN;
  vector<double> sum,one;
  for (size_t is=0;is<sys->species.size();is++)
  {
    sp=sys->species[is];
    if (all ? !sp || sp->type!=HYDROGEN || !sp->basis : (int)is!=species_index) continue;
    Matrix *pa=(sp->nspin>ALPHA) ? (response ? sp->P1[ALPHA] : sp->P[ALPHA]) : 0;
    Matrix *pb=(sp->nspin>BETA)  ? (response ? sp->P1[BETA]  : sp->P[BETA])  : 0;
    Matrix *first=0,*second=0;
    const char *option="None";

    if (spin_mode==ALPHA) first=pa;
    else if (spin_mode==BETA) first=pb;
    else if (spin_mode==2)
    {
      first=pa; second=pb; option="Substract";
    }
    else
    {
      first=pa ? pa : pb;
      second=(pa && pb) ? pb : 0;
      option=second ? "Add" : "None";
    }

    if (!first)
    {
      SetError(response ? "response-density matrices are not available; run ADPT/linear response first"
                        : "particle-density matrices are not available; prepare or run the SCF first");
      return false;
    }
    if (spin_mode==2 && !second)
    {
      SetError(response ? "both alpha and beta response matrices are required for spin response density"
                        : "both alpha and beta matrices are required for spin density");
      return false;
    }
    if (!BuildDensityLike(first,second,sp->basis,option,&one)) return false;
    if (sum.empty()) sum=one;
    else for (size_t k=0;k<sum.size();k++) sum[k]+=one[k];
  }
  field->scalar.swap(sum);
  return true;
}

bool Surface::BuildChargeDensity(bool response)
{
  field->scalar.assign(grid->npoint[0],0.0);
  vector<double> component;
  bool any=false;
  for (size_t ispec=0;ispec<sys->species.size();ispec++)
  {
    Species *sp=sys->species[ispec];
    if (!sp || !sp->basis) continue;
    Matrix *pa=(sp->nspin>ALPHA) ? (response ? sp->P1[ALPHA] : sp->P[ALPHA]) : 0;
    Matrix *pb=(sp->nspin>BETA)  ? (response ? sp->P1[BETA]  : sp->P[BETA])  : 0;
    Matrix *first=pa ? pa : pb;
    Matrix *second=(pa && pb) ? pb : 0;
    if (!first) continue;
    if (!BuildDensityLike(first,second,sp->basis,second ? "Add" : "None",&component)) continue;
    const double charge=sp->Charge();
    for (size_t i=0;i<field->scalar.size();i++) field->scalar[i]+=charge*component[i];
    any=true;
  }
  if (!any)
  {
    SetError(response ? "response matrices are not available for any active species"
                      : "density matrices are not available for any active species");
    return false;
  }
  return true;
}

bool Surface::BuildFukui()
{
  Species *sp=(species<0 || species>=(int)sys->species.size()) ? 0 : sys->species[species];
  if (!sp || !sp->basis)
  {
    SetError("an active species is required for Fukui fields");
    return false;
  }
  Matrix *p=0,*q=0;
  const char *option="None";
  switch (FieldKind())
  {
    case FIELD_FUKUI_REMOVAL: p=sp->FUKUIL; break;
    case FIELD_FUKUI_ADDITION: p=sp->FUKUIR; break;
    case FIELD_FUKUI_AVERAGE: p=sp->FUKUIL; q=sp->FUKUIR; option="Average"; break;
    case FIELD_FUKUI_DUAL: p=sp->FUKUIR; q=sp->FUKUIL; option="Substract"; break;
    case FIELD_SOFTNESS_REMOVAL: p=sp->FUKUIL; break;
    case FIELD_SOFTNESS_ADDITION: p=sp->FUKUIR; break;
    case FIELD_SOFTNESS_AVERAGE: p=sp->FUKUIL; q=sp->FUKUIR; option="Average"; break;
    default: return false;
  }
  const bool soft=(FieldKind()>=FIELD_SOFTNESS_REMOVAL && FieldKind()<=FIELD_SOFTNESS_AVERAGE);
  if (soft && sp->global_softness<=0.0)
  {
    SetError("global softness is not available; compute the Conceptual DFT descriptors first");
    return false;
  }
  if (!p || ((q==0) && (FieldKind()==FIELD_FUKUI_AVERAGE || FieldKind()==FIELD_FUKUI_DUAL || FieldKind()==FIELD_SOFTNESS_AVERAGE)))
  {
    SetError("Fukui matrices are not available; calculate the corresponding property first");
    return false;
  }
  const bool built=BuildDensityLike(p,q,sp->basis,option,&field->scalar);
  if (built && soft) for (double &v:field->scalar) v*=sp->global_softness;   // s(r) = S f(r)
  return built;
}

bool Surface::BuildGTO(bool density)
{
  Species *sp=sys->species[species];
  if (!sp || !sp->basis || orbital_number<0 || orbital_number>=sp->basis->nco)
  {
    SetError("requested GTO index is outside the active basis");
    return false;
  }
  const int ni=grid->npoint[1],nj=grid->npoint[2],nk=grid->npoint[3];
  vector<double> x(ni),y(ni),z(ni),v(ni);
  field->scalar.assign(grid->npoint[0],0.0);
  for (int k=0;k<nk;k++) for (int j=0;j<nj;j++)
  {
    grid->GetRowOfPoints(1,j,k,&x[0],&y[0],&z[0]);
    GetGTO(sp->basis,orbital_number,&x[0],&y[0],&z[0],&v[0],ni);
    for (int i=0;i<ni;i++)
      field->scalar[grid->Index(i,j,k)]=density ? v[i]*v[i] : v[i];
  }
  return true;
}

bool Surface::BuildOrbital(bool density)
{
  Species *sp=sys->species[species];
  if (!sp || !sp->basis || spin<0 || spin>=sp->nspin || !sp->C[spin] ||
      orbital_number<0 || orbital_number>=sp->nmo[spin])
  {
    SetError("requested molecular orbital is not available");
    return false;
  }
  const int nco=sp->basis->nco;
  const int ni=grid->npoint[1],nj=grid->npoint[2],nk=grid->npoint[3];
  vector<double> moc(nco);
  sp->C[spin]->GetColValues(orbital_number,&moc[0]);
  field->scalar.assign(grid->npoint[0],0.0);
#ifdef AGAVE_OPENMP
#pragma omp parallel
#endif
  {
    vector<double> x(ni),y(ni),z(ni),basis_values((size_t)ni*nco);
#ifdef AGAVE_OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
    for (int k=0;k<nk;k++) for (int j=0;j<nj;j++)
    {
      grid->GetRowOfPoints(1,j,k,&x[0],&y[0],&z[0]);
      GetBasisBatch(sp->basis,&x[0],&y[0],&z[0],&basis_values[0],ni);
      for (int ip=0;ip<ni;ip++)
      {
        const double *g=&basis_values[(size_t)ip*nco];
        double value=0.0;
        for (int mu=0;mu<nco;mu++) value+=moc[mu]*g[mu];
        field->scalar[grid->Index(ip,j,k)]=density ? value*value : value;
      }
    }
  }
  return true;
}



static double ExternalPotentialAtPoint(System *sys,Species *sp,double x,double y,double z)
{
  if (!sys || !sp || !sys->mol) return 0.0;
  const double q=sp->Charge();
  double v=0.0;
  for (int a=0;a<sys->mol->Natom();a++)
  {
    Atom *at=sys->mol->atom[a];
    const double dx=x-at->x,dy=y-at->y,dz=z-at->z;
    const double r=std::sqrt(dx*dx+dy*dy+dz*dz);
    if (r>1.0e-10) v+=q*at->zeff/r;
  }
  return v;
}

// Evaluate q_s * integral rho_charge_fit(r')/|r-r'| dr' using the same
// atom-centred auxiliary Gaussian basis and fitted coefficients that enter
// the ADFT Coulomb functional.  A zero-exponent s shell is used only as the
// constant second factor in Integrator::Core, so this is the electrostatic
// potential of the fitted density, not the fitted density itself.
static bool FittedCoulombPotentialOnGrid(System *sys,Species *target,Grid *grid,
                                         vector<double> *values)
{
  if (!sys || !target || !grid || !values || !sys->auxis_unique || !sys->gaussi)
    return false;
  Basis *aux=sys->auxis_unique;
  const int naux=aux->nco;
  if (naux<1) return false;

  vector<double> c(naux,0.0);
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    const double q=sp->Charge();
    for (int spn=0;spn<sp->nspin;spn++)
      if (sp->x[spn])
        for (int a=0;a<naux;a++) c[a]+=q*sp->x[spn]->Value(a);
  }

  Shell unit;
  unit.l=0; unit.nco=1; unit.ll=0; unit.ul=1; unit.type=PRIMARY;
  unit.z.push_back(0.0); unit.d.push_back(1.0); unit.ncsto.push_back(1.0);

  const int lmax=aux->LMax();
  const int dao=((lmax+1)*(lmax+2))/2;
  double **blk=new double*[dao];
  for (int i=0;i<dao;i++) blk[i]=new double[1];

  const int ni=grid->npoint[1],nj=grid->npoint[2],nk=grid->npoint[3];
  values->assign(grid->npoint[0],0.0);
  vector<double> xx(ni),yy(ni),zz(ni);
  const double qtarget=target->Charge();
  for (int kg=0;kg<nk;kg++) for (int jg=0;jg<nj;jg++)
  {
    grid->GetRowOfPoints(1,jg,kg,&xx[0],&yy[0],&zz[0]);
    for (int gp=0;gp<ni;gp++)
    {
      double rc[3]={xx[gp],yy[gp],zz[gp]};
      double phi=0.0;
      for (size_t iset=0;iset<aux->set.size();iset++)
      {
        if (iset>=(size_t)sys->mol->Natom()) continue;
        double ra[3]; sys->mol->atom[iset]->Double(ra);
        Set *aset=aux->set[iset];
        for (size_t ishl=0;ishl<aset->shell.size();ishl++)
        {
          Shell *sa=aset->shell[ishl];
          const int lla=aset->ll+sa->ll;
          sys->gaussi->Core(ra,ra,rc,sa,&unit,blk,0,0,true);
          for (int a=0;a<sa->nco;a++)
            if (lla+a<naux) phi+=c[lla+a]*blk[a][0];
        }
      }
      (*values)[grid->Index(gp,jg,kg)]=qtarget*phi;
    }
  }

  for (int i=0;i<dao;i++) delete[] blk[i];
  delete[] blk;
  return true;
}

bool Surface::BuildLocalPotential()
{
  if (!sys || !grid) return false;
  const SurfaceFieldKind kind=FieldKind();
  const int ni=grid->npoint[1],nj=grid->npoint[2],nk=grid->npoint[3];
  field->scalar.assign(grid->npoint[0],0.0);

  if (species<0 || species>=(int)sys->species.size())
  { SetError("a target quantum species must be selected for potential fields"); return false; }
  Species *target=sys->species[species];

  if (kind==FIELD_EXTERNAL_POTENTIAL)
  {
    vector<double> x(ni),y(ni),z(ni);
    for (int k=0;k<nk;k++) for (int j=0;j<nj;j++)
    {
      grid->GetRowOfPoints(1,j,k,&x[0],&y[0],&z[0]);
      for (int ip=0;ip<ni;ip++)
        field->scalar[grid->Index(ip,j,k)]=ExternalPotentialAtPoint(sys,target,x[ip],y[ip],z[ip]);
    }
    return true;
  }

  if (kind==FIELD_COULOMB_POTENTIAL)
  {
    if (!FittedCoulombPotentialOnGrid(sys,target,grid,&field->scalar))
    { SetError("unable to evaluate the electrostatic potential of the fitted ADFT charge density"); return false; }
    return true;
  }

  if (!sys->auxis_unique || sys->auxis_unique->nco<1)
  { SetError("ADFT auxiliary basis is required for local XC/EPC/KS potential fields"); return false; }
  const int naux=sys->auxis_unique->nco;
  const int ie=sys->FindSpeciesIndex(ELECTRON);
  int iproton=sys->FindSpeciesIndex(PROTON);
  if (iproton<0) iproton=sys->FindSpeciesIndex(HYDROGEN);
  if ((kind==FIELD_EPC_ELECTRON_POTENTIAL || kind==FIELD_EPC_PROTON_POTENTIAL) &&
      (ie<0 || iproton<0))
  { SetError("EPC potential requires active electron and proton species"); return false; }

  vector<double> coulomb;
  if (kind==FIELD_LOCAL_KS_POTENTIAL)
  {
    if (!FittedCoulombPotentialOnGrid(sys,target,grid,&coulomb))
    { SetError("unable to evaluate fitted Coulomb contribution to the local KS potential"); return false; }
  }

  XFunctional xfunc((sys->active_method.find("Dirac")==0) ? "dirac" : "none");
  CFunctional cfunc((sys->active_method.find("VWN")!=string::npos) ? "VWN" : "none");
  const bool epc_active=(strcasecmp(sys->active_epc_functional.c_str(),"EPC17-2")==0 ||
                         strcasecmp(sys->active_epc_functional.c_str(),"EPC17")==0);
  vector<double> xx(ni),yy(ni),zz(ni),abas((size_t)ni*naux,0.0);
  for (int k=0;k<nk;k++) for (int j=0;j<nj;j++)
  {
    grid->GetRowOfPoints(1,j,k,&xx[0],&yy[0],&zz[0]);
    GetBasisBatch(sys->auxis_unique,&xx[0],&yy[0],&zz[0],&abas[0],ni);
    for (int gp=0;gp<ni;gp++)
    {
      const double *g=&abas[(size_t)gp*naux];
      double rhoe[2]={0.0,0.0},rhop[2]={0.0,0.0};
      if (ie>=0)
      {
        Species *e=sys->species[ie];
        for (int spn=0;spn<e->nspin && spn<2;spn++)
          if (e->x[spn]) for (int a=0;a<naux;a++) rhoe[spn]+=e->x[spn]->Value(a)*g[a];
      }
      if (iproton>=0)
      {
        Species *p=sys->species[iproton];
        for (int spn=0;spn<p->nspin && spn<2;spn++)
          if (p->x[spn]) for (int a=0;a<naux;a++) rhop[spn]+=p->x[spn]->Value(a)*g[a];
      }
      const double etot=rhoe[0]+rhoe[1],ptot=rhop[0]+rhop[1];
      const EPCResult ep=epc_active ? EPCFunctional::EPC17_2(etot,ptot) : EPCResult();
      double v=0.0;
      if (kind==FIELD_EPC_ELECTRON_POTENTIAL || kind==FIELD_EPC_PROTON_POTENTIAL)
      {
        if (!epc_active)
        { SetError("EPC17-2 is not active in the loaded calculation"); return false; }
        v=(kind==FIELD_EPC_ELECTRON_POTENTIAL) ? ep.electron_potential : ep.proton_potential;
      }
      else if (kind==FIELD_XC_POTENTIAL)
      {
        if (target->type!=ELECTRON)
        { SetError("XC potential visualization currently supports the electronic species"); return false; }
        const int spn=(spin==BETA ? BETA : ALPHA);
        v=xfunc.Potential(rhoe[spn])+cfunc.Potential(rhoe[ALPHA],rhoe[BETA],spn);
      }
      else if (kind==FIELD_LOCAL_KS_POTENTIAL)
      {
        const int idx=grid->Index(gp,j,k);
        v=ExternalPotentialAtPoint(sys,target,xx[gp],yy[gp],zz[gp])+coulomb[idx];
        if (target->type==ELECTRON)
        {
          const int spn=(spin==BETA ? BETA : ALPHA);
          v+=xfunc.Potential(rhoe[spn])+cfunc.Potential(rhoe[ALPHA],rhoe[BETA],spn);
          if (epc_active) v+=ep.electron_potential;
        }
        else if (target->type==PROTON || target->type==HYDROGEN)
        {
          if (epc_active) v+=ep.proton_potential;
          // The exact proton-exchange operator is nonlocal and is deliberately
          // excluded from this scalar local KS field.
        }
      }
      field->scalar[grid->Index(gp,j,k)]=v;
    }
  }
  return true;
}

// densidad de transicion o diferencia del estado orbital_number
bool Surface::BuildExcitedDensity(bool difference)
{
  Species *sp=(species<0 || species>=(int)sys->species.size()) ? 0 : sys->species[species];
  if (!sp || !sp->basis || sp->excited.nbas!=(int)sp->basis->nco) return false;
  Matrix d(sp->excited.nbas,sp->excited.nbas);
  return sp->ExcitedDensity(orbital_number,difference,d) && BuildDensityLike(&d,0,sp->basis,"None",&field->scalar);
}

// rho(t) - rho(0): la densidad actual menos la guardada antes de propagar
bool Surface::BuildInducedDensity()
{
  Species *sp=(species<0 || species>=(int)sys->species.size()) ? 0 : sys->species[species];
  if (!sp || !sp->basis || sp->rt_reference[0].empty()) return false;
  vector<double> sum,one;
  for (int spin=0;spin<sp->nspin && spin<2;spin++)
  {
    const int n=sp->basis->nco;
    if (sp->rt_reference[spin].size()!=size_t(n)*n) return false;
    Matrix d(n,n);
    for (int i=0;i<n;i++) for (int j=0;j<n;j++) d(i,j)=(*sp->P[spin])(i,j)-sp->rt_reference[spin][size_t(i)*n+j];
    if (!BuildDensityLike(&d,0,sp->basis,"None",&one)) return false;
    if (sum.empty()) sum=one; else for (size_t k=0;k<sum.size();k++) sum[k]+=one[k];
  }
  field->scalar.swap(sum);
  return true;
}

double Surface::ExpectedIntegral(bool *defined) const
{
  if (defined) *defined=false;
  if (!sys) return 0.0;
  const SurfaceFieldKind kind=FieldKind();
  if (kind==FIELD_TOTAL_PARTICLE_DENSITY || kind==FIELD_ALPHA_DENSITY ||
      kind==FIELD_BETA_DENSITY || kind==FIELD_SPIN_DENSITY)
  {
    if (species<0 || species>=(int)sys->species.size() || !sys->species[species])
      return 0.0;
    double na=0.0,nb=0.0;
    const bool all=sys->species[species]->type==HYDROGEN;
    for (size_t is=0;is<sys->species.size();is++)
    {
      Species *sp=sys->species[is];
      if (all ? !sp || sp->type!=HYDROGEN : (int)is!=species) continue;
      if (sp->nspin>ALPHA) na+=sp->ParticleNumber(ALPHA);
      if (sp->nspin>BETA) nb+=sp->ParticleNumber(BETA);
    }
    if (defined) *defined=true;
    if (kind==FIELD_ALPHA_DENSITY) return na;
    if (kind==FIELD_BETA_DENSITY) return nb;
    if (kind==FIELD_SPIN_DENSITY) return na-nb;
    return na+nb;
  }
  if (kind==FIELD_ORBITAL_DENSITY)
  {
    if (defined) *defined=true;
    return 1.0;
  }
  if (kind==FIELD_QUANTUM_CHARGE_DENSITY)
  {
    double q=0.0;
    bool any=false;
    for (size_t is=0;is<sys->species.size();is++)
    {
      Species *sp=sys->species[is];
      if (!sp || !sp->basis) continue;
      double n=0.0;
      for (int spin_id=0;spin_id<sp->nspin;spin_id++) n+=sp->ParticleNumber(spin_id);
      q+=sp->Charge()*n;
      any=true;
    }
    if (defined) *defined=any;
    return q;
  }
  return 0.0;
}

bool Surface::BuildStaticField()
{
  if(species<0||species>=int(sys->species.size()))return false;
  Species* sp=sys->species[species];
  const SurfaceFieldKind kind=FieldKind();
  if(sp->hydrogen_hartree_block && (kind==FIELD_PAULI||kind==FIELD_CONTACT)) {
    SetError("Pauli/opposite-spin contact is not a same-species determinant property for a distinguishable Hartree block");return false;
  }
  const int n=sp->basis->nco;
  const int ni=grid->npoint[1],nj=grid->npoint[2],nk=grid->npoint[3];
  const bool derivatives=kind!=FIELD_CONTACT;
  field->scalar.assign(grid->npoint[0],0);

  // StaticAnalysis::Sample used to toggle neighbour flags and allocate five
  // vectors for every grid point.  Hold the complete basis active once and
  // reuse thread-local workspaces for an entire set of rows.
  vector<pair<Set*,bool> > neighbors;
  for(Set *set:sp->basis->set){neighbors.push_back({set,set->is_neighbor});set->is_neighbor=true;}
#ifdef AGAVE_OPENMP
#pragma omp parallel
#endif
  {
    vector<double>x(ni),y(ni),z(ni),g(n),dx(n),dy(n),dz(n);
#ifdef AGAVE_OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
    for(int k=0;k<nk;k++)for(int j=0;j<nj;j++){
      grid->GetRowOfPoints(1,j,k,x.data(),y.data(),z.data());
      for(int i=0;i<ni;i++){
        GetBasis(sp->basis,x[i],y[i],z[i],g.data());
        if(derivatives)GetBasisDerivatives(sp->basis,x[i],y[i],z[i],dx.data(),dy.data(),dz.data());
        double rho[2]={0.0,0.0},gradient[3]={0.0,0.0,0.0},tau=0.0;
        for(int spin=0;spin<sp->nspin && spin<2;spin++)if(sp->P[spin])
          for(int mu=0;mu<n;mu++)for(int nu=0;nu<n;nu++){
            const double p=(*sp->P[spin])(mu,nu);
            rho[spin]+=p*g[mu]*g[nu];
            if(!derivatives)continue;
            gradient[0]+=p*(dx[mu]*g[nu]+g[mu]*dx[nu]);
            gradient[1]+=p*(dy[mu]*g[nu]+g[mu]*dy[nu]);
            gradient[2]+=p*(dz[mu]*g[nu]+g[mu]*dz[nu]);
            tau+=p*(dx[mu]*dx[nu]+dy[mu]*dy[nu]+dz[mu]*dz[nu])/(2*sp->Mass());
          }
        const double total=rho[0]+rho[1];
        const double weiz=total>1.0e-30 ?
          (gradient[0]*gradient[0]+gradient[1]*gradient[1]+gradient[2]*gradient[2])/
          (8*sp->Mass()*total) : 0.0;
        field->scalar[grid->Index(i,j,k)]=kind==FIELD_CONTACT?rho[0]*rho[1]:
          kind==FIELD_WEIZSAECKER?weiz:(kind==FIELD_PAULI?tau-weiz:tau);
      }
    }
  }
  for(auto p:neighbors)p.first->is_neighbor=p.second;
  return true;
}
bool Surface::BuildPairField()
{
  if(species<0 || species>=int(sys->species.size()) || reference_atom<0 ||
     reference_atom>=sys->mol->Natom())return false;
  Species *sp=sys->species[species];
  if(sp->hydrogen_hartree_block){SetError("Pair density requires a fermionic species");return false;}
  const int n=sp->basis->nco;
  const Atom *anchor=sys->mol->atom[reference_atom];
  vector<double> reference(n);
  vector<pair<Set*,bool> > neighbors;
  for(Set *set:sp->basis->set){neighbors.push_back({set,set->is_neighbor});set->is_neighbor=true;}
  GetBasis(sp->basis,anchor->x,anchor->y,anchor->z,reference.data());
  double rho_reference[2]={0,0};
  vector<double> projected[2]={vector<double>(n),vector<double>(n)};
  for(int spin=0;spin<sp->nspin;spin++)if(sp->P[spin])
    for(int mu=0;mu<n;mu++)for(int nu=0;nu<n;nu++){
      double p=(*sp->P[spin])(mu,nu);
      rho_reference[spin]+=p*reference[mu]*reference[nu];
      projected[spin][nu]+=p*reference[mu];
    }
  const double total_reference=rho_reference[0]+rho_reference[1];
  if(FieldKind()==FIELD_FERMI_HOLE && total_reference<1e-15){
    for(auto p:neighbors)p.first->is_neighbor=p.second;
    SetError("Reference atom lies in a negligible-density region");return false;
  }
  const int ni=grid->npoint[1],nj=grid->npoint[2],nk=grid->npoint[3];
  field->scalar.assign(grid->npoint[0],0);
#ifdef AGAVE_OPENMP
#pragma omp parallel
#endif
  {
    vector<double>x(ni),y(ni),z(ni),local_g(n);
#ifdef AGAVE_OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
    for(int k=0;k<nk;k++)for(int j=0;j<nj;j++){
      grid->GetRowOfPoints(1,j,k,x.data(),y.data(),z.data());
      for(int i=0;i<ni;i++){
        GetBasis(sp->basis,x[i],y[i],z[i],local_g.data());
        double density=0,exchange=0;
        for(int spin=0;spin<sp->nspin;spin++)if(sp->P[spin]){
          double gamma=0;
          for(int nu=0;nu<n;nu++)gamma+=projected[spin][nu]*local_g[nu];
          exchange+=gamma*gamma;
          for(int mu=0;mu<n;mu++)for(int nu=0;nu<n;nu++)
            density+=(*sp->P[spin])(mu,nu)*local_g[mu]*local_g[nu];
        }
        field->scalar[grid->Index(i,j,k)]=FieldKind()==FIELD_FERMI_HOLE?
          -exchange/total_reference:total_reference*density-exchange;
      }
    }
  }
  for(auto p:neighbors)p.first->is_neighbor=p.second;
  return true;
}
bool Surface::Compute()
{
  string reason;
  if (!ValidateField(&reason)) { SetError(reason); return false; }
  if (field && field->valid && field->grid_revision==grid->revision &&
      field->system_revision==sys->field_revision) return true;

  field.reset(new SurfaceFieldData);
  Time timer;
  bool ok=false;
  switch (FieldKind())
  {
    case FIELD_CONTACT: case FIELD_WEIZSAECKER: case FIELD_PAULI: case FIELD_KINETIC_DENSITY: ok=BuildStaticField();break;
    case FIELD_PAIR_DENSITY: case FIELD_FERMI_HOLE: ok=BuildPairField();break;
    case FIELD_GTO: ok=BuildGTO(false); break;
    case FIELD_GTO_DENSITY: ok=BuildGTO(true); break;
    case FIELD_ORBITAL: ok=BuildOrbital(false); break;
    case FIELD_ORBITAL_DENSITY: ok=BuildOrbital(true); break;
    case FIELD_TOTAL_PARTICLE_DENSITY: ok=BuildParticleDensity(species,-1,false); break;
    case FIELD_ALPHA_DENSITY: ok=BuildParticleDensity(species,ALPHA,false); break;
    case FIELD_BETA_DENSITY: ok=BuildParticleDensity(species,BETA,false); break;
    case FIELD_SPIN_DENSITY: ok=BuildParticleDensity(species,2,false); break;
    case FIELD_QUANTUM_CHARGE_DENSITY: ok=BuildChargeDensity(false); break;
    case FIELD_INDUCED_DENSITY: ok=BuildInducedDensity(); break;
    case FIELD_TRANSITION_DENSITY: ok=BuildExcitedDensity(false); break;
    case FIELD_DIFFERENCE_DENSITY: ok=BuildExcitedDensity(true); break;
    case FIELD_TOTAL_RESPONSE_DENSITY: ok=BuildParticleDensity(species,-1,true); break;
    case FIELD_ALPHA_RESPONSE_DENSITY: ok=BuildParticleDensity(species,ALPHA,true); break;
    case FIELD_BETA_RESPONSE_DENSITY: ok=BuildParticleDensity(species,BETA,true); break;
    case FIELD_SPIN_RESPONSE_DENSITY: ok=BuildParticleDensity(species,2,true); break;
    case FIELD_RESPONSE_CHARGE_DENSITY: ok=BuildChargeDensity(true); break;
    case FIELD_FUKUI_REMOVAL:
    case FIELD_FUKUI_ADDITION:
    case FIELD_FUKUI_AVERAGE:
    case FIELD_SOFTNESS_REMOVAL:
    case FIELD_SOFTNESS_ADDITION:
    case FIELD_SOFTNESS_AVERAGE:
    case FIELD_FUKUI_DUAL: ok=BuildFukui(); break;
    case FIELD_XC_POTENTIAL:
    case FIELD_EPC_ELECTRON_POTENTIAL:
    case FIELD_EPC_PROTON_POTENTIAL:
    case FIELD_EXTERNAL_POTENTIAL:
    case FIELD_COULOMB_POTENTIAL:
    case FIELD_LOCAL_KS_POTENTIAL: ok=BuildLocalPotential(); break;
    default: break;
  }
  field->evaluation_seconds=timer.Seconds();
  if (!ok || field->scalar.size()!=(size_t)grid->npoint[0])
  {
    if (field->error.empty()) SetError("field construction did not produce a complete grid");
    return false;
  }
  FinalizeField();
  field->grid_revision=grid->revision;
  field->system_revision=sys->field_revision;
  field->valid=true;
  nscalar=(int)field->scalar.size();

  bool expected_defined=false;
  const double expected=ExpectedIntegral(&expected_defined);
  cout << "FIELD [" << name << "]: points=" << nscalar
       << " range=[" << field->minimum << ", " << field->maximum << "]"
       << " integral=" << field->integral;
  if (expected_defined)
    cout << " expected=" << expected
         << " grid_error=" << std::fabs(field->integral-expected);
  cout << " integral(field^2)=" << field->squared_integral
       << " TIME=" << timer.Human() << endl;
  return true;
}

void Surface::Setup() { Compute(); }
void Surface::Build() { Compute(); }

void Surface::FinalizeField()
{
  if (field->scalar.empty()) return;
  pair<vector<double>::const_iterator,vector<double>::const_iterator> mm=
      minmax_element(field->scalar.begin(),field->scalar.end());
  field->minimum=*mm.first; field->maximum=*mm.second;
  field->integral=Integrate(field->scalar);
  vector<double> squared(field->scalar.size(),0.0);
#ifdef AGAVE_OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i=0;i<(int)field->scalar.size();i++)
    squared[i]=field->scalar[i]*field->scalar[i];
  field->squared_integral=Integrate(squared);
  BuildGradient();
}

double Surface::Integrate(const vector<double>& values) const
{
  if (!grid || values.size()!=(size_t)grid->npoint[0]) return 0.0;
  const Vector a=grid->dstep[1],b=grid->dstep[2],c=grid->dstep[3];
  const double volume=fabs(a.x*(b.y*c.z-b.z*c.y)-a.y*(b.x*c.z-b.z*c.x)+
                           a.z*(b.x*c.y-b.y*c.x));
  const int ni=grid->npoint[1],nj=grid->npoint[2],nk=grid->npoint[3];
  double sum=0.0;
#ifdef AGAVE_OPENMP
#pragma omp parallel for collapse(3) reduction(+:sum) schedule(static)
#endif
  for (int k=0;k<nk;k++) for (int j=0;j<nj;j++) for (int i=0;i<ni;i++)
  {
    const double wi=(i==0 || i==ni-1) ? 0.5 : 1.0;
    const double wj=(j==0 || j==nj-1) ? 0.5 : 1.0;
    const double wk=(k==0 || k==nk-1) ? 0.5 : 1.0;
    sum+=wi*wj*wk*values[grid->Index(i,j,k)];
  }
  return sum*volume;
}

double Surface::Integral() const { return field ? field->integral : 0.0; }
double Surface::SquaredIntegral() const { return field ? field->squared_integral : 0.0; }

double Surface::Minimum() const { return field ? field->minimum : 0.0; }
double Surface::Maximum() const { return field ? field->maximum : 0.0; }
double Surface::EvaluationSeconds() const { return field ? field->evaluation_seconds : 0.0; }
bool Surface::IsValid() const { return field && field->valid; }

void Surface::BuildGradient()
{
  const int ni=grid->npoint[1],nj=grid->npoint[2],nk=grid->npoint[3];
  const size_t n=field->scalar.size();
  field->gx.assign(n,0.0); field->gy.assign(n,0.0); field->gz.assign(n,0.0);
  const Vector a=grid->dstep[1],b=grid->dstep[2],c=grid->dstep[3];
  const double det=a.x*(b.y*c.z-b.z*c.y)-a.y*(b.x*c.z-b.z*c.x)+
                   a.z*(b.x*c.y-b.y*c.x);
  if (fabs(det)<1.0e-18) return;

#ifdef AGAVE_OPENMP
#pragma omp parallel for collapse(3) schedule(static)
#endif
  for (int k=0;k<nk;k++) for (int j=0;j<nj;j++) for (int i=0;i<ni;i++)
  {
    const int im=max(0,i-1),ip=min(ni-1,i+1);
    const int jm=max(0,j-1),jp=min(nj-1,j+1);
    const int km=max(0,k-1),kp=min(nk-1,k+1);
    const double di=(field->scalar[grid->Index(ip,j,k)]-field->scalar[grid->Index(im,j,k)])/(ip-im==0?1:ip-im);
    const double dj=(field->scalar[grid->Index(i,jp,k)]-field->scalar[grid->Index(i,jm,k)])/(jp-jm==0?1:jp-jm);
    const double dk=(field->scalar[grid->Index(i,j,kp)]-field->scalar[grid->Index(i,j,km)])/(kp-km==0?1:kp-km);
    const int idx=grid->Index(i,j,k);
    field->gx[idx]=(di*(b.y*c.z-b.z*c.y)-dj*(a.y*c.z-a.z*c.y)+dk*(a.y*b.z-a.z*b.y))/det;
    field->gy[idx]=(-di*(b.x*c.z-b.z*c.x)+dj*(a.x*c.z-a.z*c.x)-dk*(a.x*b.z-a.z*b.x))/det;
    field->gz[idx]=(di*(b.x*c.y-b.y*c.x)-dj*(a.x*c.y-a.y*c.x)+dk*(a.x*b.y-a.y*b.x))/det;
  }
}

bool Surface::Interpolate(const vector<double>& values,double x,double y,double z,double *v) const
{
  if (!grid || values.size()!=(size_t)grid->npoint[0] || !v) return false;
  double fi,fj,fk;
  if (!grid->FractionalCoordinates(x,y,z,&fi,&fj,&fk)) return false;
  const int ni=grid->npoint[1],nj=grid->npoint[2],nk=grid->npoint[3];
  if (ni<2 || nj<2 || nk<2) return false;
  fi=max(0.0,min(fi,(double)(ni-1))); fj=max(0.0,min(fj,(double)(nj-1))); fk=max(0.0,min(fk,(double)(nk-1)));
  const int i0=min((int)floor(fi),ni-2),j0=min((int)floor(fj),nj-2),k0=min((int)floor(fk),nk-2);
  const int i1=i0+1,j1=j0+1,k1=k0+1;
  const double tx=fi-i0,ty=fj-j0,tz=fk-k0;
  double result=0.0;
  for (int dz=0;dz<2;dz++) for (int dy=0;dy<2;dy++) for (int dx=0;dx<2;dx++)
  {
    const double w=(dx?tx:1.0-tx)*(dy?ty:1.0-ty)*(dz?tz:1.0-tz);
    result+=w*values[grid->Index(dx?i1:i0,dy?j1:j0,dz?k1:k0)];
  }
  *v=result; return true;
}

void Surface::GetCubeValues(int i,int j,int k,double *val)
{
  if (!val || !field || !field->valid) { if (val) for (int q=0;q<8;q++) val[q]=0.0; return; }
  val[0]=field->scalar[grid->Index(i-1,j,k-1)];
  val[1]=field->scalar[grid->Index(i,j,k-1)];
  val[2]=field->scalar[grid->Index(i,j-1,k-1)];
  val[3]=field->scalar[grid->Index(i-1,j-1,k-1)];
  val[4]=field->scalar[grid->Index(i-1,j,k)];
  val[5]=field->scalar[grid->Index(i,j,k)];
  val[6]=field->scalar[grid->Index(i,j-1,k)];
  val[7]=field->scalar[grid->Index(i-1,j-1,k)];
}

void Surface::GetColorCubeValues(int i,int j,int k,double *val)
{
  const shared_ptr<SurfaceFieldData> source=(color_field && color_field->valid) ? color_field : field;
  if (!val || !source || !source->valid)
  { if (val) for (int q=0;q<8;q++) val[q]=0.0; return; }
  val[0]=source->scalar[grid->Index(i-1,j,k-1)];
  val[1]=source->scalar[grid->Index(i,j,k-1)];
  val[2]=source->scalar[grid->Index(i,j-1,k-1)];
  val[3]=source->scalar[grid->Index(i-1,j-1,k-1)];
  val[4]=source->scalar[grid->Index(i-1,j,k)];
  val[5]=source->scalar[grid->Index(i,j,k)];
  val[6]=source->scalar[grid->Index(i,j-1,k)];
  val[7]=source->scalar[grid->Index(i-1,j-1,k)];
}

void Surface::GetDerivatives(double *x,double *y,double *z,double *dx,double *dy,double *dz,int n)
{
  for (int i=0;i<n;i++)
  {
    dx[i]=dy[i]=dz[i]=0.0;
    if (!field || !field->valid) continue;
    Interpolate(field->gx,x[i],y[i],z[i],&dx[i]);
    Interpolate(field->gy,x[i],y[i],z[i],&dy[i]);
    Interpolate(field->gz,x[i],y[i],z[i],&dz[i]);
  }
}

void Surface::GetValues(double *x,double *y,double *z,double *v,int n)
{
  for (int i=0;i<n;i++)
  {
    v[i]=0.0;
    if (field && field->valid) Interpolate(field->scalar,x[i],y[i],z[i],&v[i]);
  }
}

void Surface::GetColorValues(double *x,double *y,double *z,double *v,int n)
{
  for (int i=0;i<n;i++)
  {
    v[i]=0.0;
    const shared_ptr<SurfaceFieldData> source=(color_field && color_field->valid) ? color_field : field;
    if (source && source->valid) Interpolate(source->scalar,x[i],y[i],z[i],&v[i]);
  }
}
