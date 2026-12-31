/*
This file is part of Agave software.

    Agave is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, version 3 of the License.
*/
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <strings.h>
#include <vector>
#include <climits>
#include <lapacke.h>
#ifdef AGAVE_OPENMP
#include <omp.h>
#endif

#include <Atom.h>
#include <AgaveVersion.h>
#include <Basis.h>
#include <Evaluator.h>
#include <Global.h>
#include <Integrator.h>
#include <Matrix.h>
#include <MP2Algebra.h>
#include <MPPT.h>
#include <PropagatorLehmann.h>
#include <QM.h>
#include <SCF.h>
#include <Set.h>
#include <Shell.h>
#include <Species.h>
#include <Structure.h>
#include <System.h>

using namespace std;

namespace
{
typedef chrono::steady_clock MP2Clock;

double Seconds(const MP2Clock::time_point& start)
{ return chrono::duration<double>(MP2Clock::now()-start).count(); }

const double NaN=numeric_limits<double>::quiet_NaN();

string SpinName(int spin) { return spin==ALPHA ? "ALPHA" : "BETA"; }

string TypeName(size_t type)
{
  if (type==ELECTRON) return "ELECTRON";
  if (type==PROTON) return "PROTON";
  if (type==HYDROGEN) return "HYDROGEN";
  if (type==POSITRON) return "POSITRON";
  return "UNKNOWN";
}

string SpeciesName(const Species *sp,int index)
{
  ostringstream out;
  out << TypeName(sp ? sp->type : size_t(-1)) << "[" << index << "]";
  if (sp && sp->hydrogen_hartree_block)
    out << ":H_BLOCK_" << sp->hydrogen_center_id << ":" << sp->hydrogen_atom_label;
  return out.str();
}

struct SectorRow
{
  string sector,model,status;
  bool present,computed;
  double energy;
  long long excitations;
  SectorRow():present(false),computed(false),energy(0.0),excitations(0) {}
};

struct ChannelRow
{
  string sector,model,channel,status;
  double energy;
  long long excitations;
  ChannelRow():energy(0.0),excitations(0) {}
};

struct PairRow
{
  string sector,model,channel,species_a,species_b;
  int spin_a,spin_b,occupied_a,occupied_b;
  double energy;
  PairRow():spin_a(0),spin_b(0),occupied_a(-1),occupied_b(-1),energy(0.0) {}
};

struct AmplitudeRow
{
  string sector,model,channel,species_a,species_b,flags;
  int spin_a,spin_b,occupied_a,occupied_b,virtual_a,virtual_b;
  double integral,denominator,amplitude,contribution,prefactor;
};

struct DenominatorRow
{
  string sector,status,min_excitation;
  double minimum_absolute,maximum_amplitude,amplitude_norm;
  long long count_total,count_below_warning,count_below_ten_warning,count_zero;
  DenominatorRow():minimum_absolute(numeric_limits<double>::infinity()),
    maximum_amplitude(0.0),amplitude_norm(0.0),count_total(0),
    count_below_warning(0),count_below_ten_warning(0),count_zero(0) {}
};

struct SpinRow
{
  string species,model,status;
  int nalpha,nbeta;
  double ms,target_s,target_s2,value,contamination;
};

struct AuditRow
{
  string sector;
  double sector_sum_error,counting_error;
  long long count_mismatch;
  bool pass;
};

struct TimerRow
{
  string stage,sector;
  double wall;
  int threads;
  size_t peak_bytes;
};

struct FrozenOrbitalRow
{
  string species;
  int spin,index;
  double energy;
};

struct RunData
{
  bool completed,certified,algebra_ok,amplitudes_truncated;
  string status,route,calculation_id,reference_requested,reference_used;
  string stability_status,perturbative_status,failure;
  double hf_energy,correlation_energy,mp2_energy,minimum_gap_proxy,total_wall,hessian_lowest=0.0;
  size_t peak_bytes;
  int frozen_core_orbitals;
  vector<int> frozen_indices;
  vector<FrozenOrbitalRow> frozen_orbitals;
  vector<string> warnings;
  vector<SectorRow> sectors;
  vector<ChannelRow> channels;
  vector<PairRow> pairs;
  vector<AmplitudeRow> amplitudes;
  map<string,DenominatorRow> denominators;
  vector<SpinRow> spins;
  vector<AuditRow> audit;
  vector<TimerRow> timers;
  RunData():completed(false),certified(false),algebra_ok(false),
    amplitudes_truncated(false),status("NOT_RUN"),route("NONE"),
    stability_status("STABILITY_NOT_AVAILABLE"),perturbative_status("NOT_EVALUATED"),
    hf_energy(NaN),correlation_energy(NaN),mp2_energy(NaN),minimum_gap_proxy(NaN),
    total_wall(0.0),peak_bytes(0),frozen_core_orbitals(0) {}
};

struct TransitionSpace
{
  vector<int> occupied,virtuals;
  vector<double> occupied_energy,virtual_energy;
};

struct ShellRef
{
  Shell *shell;
  int offset;
  double r[3];
};

struct IntegralBlock
{ double v[MAXNCO][MAXNCO][MAXNCO][MAXNCO]; };

vector<ShellRef> FlattenShells(Basis *basis)
{
  vector<ShellRef> result;
  if (!basis || !basis->mol) return result;
  for (size_t ib=0;ib<basis->set.size();ib++)
  {
    Set *set=basis->set[ib];
    if (!set) continue;
    for (size_t is=0;is<set->shell.size();is++)
    {
      ShellRef ref;
      ref.shell=set->shell[is];
      ref.offset=set->ll+ref.shell->ll;
      basis->mol->atom[ib]->Double(ref.r);
      result.push_back(ref);
    }
  }
  return result;
}

double SphericalERI(const IntegralBlock& block,const ShellRef& a,
                    const ShellRef& b,const ShellRef& c,const ShellRef& d,
                    int ia,int jb,int kc,int ld)
{
  if (!a.shell->spherical && !b.shell->spherical &&
      !c.shell->spherical && !d.shell->spherical)
    return block.v[ia][jb][kc][ld];
  double value=0.0;
  for (int i=0;i<a.shell->nco;i++)
  {
    const double ai=a.shell->AOExpansion(ia,i); if (ai==0.0) continue;
    for (int j=0;j<b.shell->nco;j++)
    {
      const double bj=b.shell->AOExpansion(jb,j); if (bj==0.0) continue;
      for (int k=0;k<c.shell->nco;k++)
      {
        const double ck=c.shell->AOExpansion(kc,k); if (ck==0.0) continue;
        for (int l=0;l<d.shell->nco;l++)
        {
          const double dl=d.shell->AOExpansion(ld,l);
          if (dl!=0.0) value+=ai*bj*ck*dl*block.v[i][j][k][l];
        }
      }
    }
  }
  return value;
}

bool IntegralMatrix(System *sys,Species *left,int spin_left,
                    const TransitionSpace& ls,Species *right,int spin_right,
                    const TransitionSpace& rs,const MP2Configuration& config,
                    vector<double>& result,double& elapsed,size_t& peak,int& used_threads,
                    string& error,const atomic<bool> *cancel)
{
  (void)sys;
  const size_t nl=ls.occupied.size()*ls.virtuals.size();
  const size_t nr=rs.occupied.size()*rs.virtuals.size();
  if (nl==0 || nr==0) { result.clear(); elapsed=0.0; return true; }
  if (nr>numeric_limits<size_t>::max()/nl || nl*nr>numeric_limits<size_t>::max()/sizeof(double))
  { error="MP2 transition tensor size overflow"; return false; }
  const size_t bytes=nl*nr*sizeof(double);
  if (nl>numeric_limits<size_t>::max()-nr ||
      (nl+nr)>numeric_limits<size_t>::max()/sizeof(double))
  { error="MP2 workspace size overflow"; return false; }
  const size_t vector_bytes=(nl+nr)*sizeof(double);
  if (vector_bytes>numeric_limits<size_t>::max()-sizeof(IntegralBlock) ||
      bytes>numeric_limits<size_t>::max()-sizeof(IntegralBlock)-vector_bytes)
  { error="MP2 workspace size overflow"; return false; }
  const size_t per_thread_bytes=bytes+sizeof(IntegralBlock)+vector_bytes;
  const size_t memory_limit=size_t(config.memory_limit_mb*1024.0*1024.0);
  int workers=1;
#ifdef AGAVE_OPENMP
  if (memory_limit>bytes)
  {
    const size_t memory_workers=(memory_limit-bytes)/per_thread_bytes;
    workers=max(1,min(omp_get_max_threads(),int(min<size_t>(memory_workers,size_t(INT_MAX)))));
  }
#endif
  const size_t work_bytes=bytes+size_t(workers)*per_thread_bytes;
  if (work_bytes>memory_limit)
  {
    ostringstream msg; msg << "MP2 block requires " << double(work_bytes)/(1024.0*1024.0)
                            << " MiB, above limit " << config.memory_limit_mb << " MiB";
    error=msg.str(); return false;
  }
  used_threads=workers;
  peak=max(peak,work_bytes);
  result.assign(nl*nr,0.0);
  if (!left || !right || !left->C[spin_left] || !right->C[spin_right])
  { error="Missing HF orbital coefficients"; return false; }

  const MP2Clock::time_point start=MP2Clock::now();
  vector<ShellRef> a=FlattenShells(left->basis),b=FlattenShells(right->basis);
  const double charge=left->CoulombFactor(right);
  if (a.empty() || b.empty()) { elapsed=Seconds(start); return true; }
  if (a.size()>size_t(LLONG_MAX)/a.size() || a.size()*a.size()>size_t(LLONG_MAX)/b.size() ||
      a.size()*a.size()*b.size()>size_t(LLONG_MAX)/b.size())
  { error="MP2 shell-quartet count overflow"; return false; }
  const long long quartet_count=static_cast<long long>(a.size()*a.size()*b.size()*b.size());
  atomic<bool> cancelled(false);
#ifdef AGAVE_OPENMP
#pragma omp parallel num_threads(workers)
#endif
  {
    Integrator integrator;
    integrator.SetInteraction(&GammaCoulomb);
    unique_ptr<IntegralBlock> block(new IntegralBlock);
    vector<double> lw(nl),rw(nr),local(nl*nr,0.0);
    bool skip[2];
#ifdef AGAVE_OPENMP
#pragma omp for schedule(dynamic)
#endif
    for (long long quartet=0;quartet<quartet_count;quartet++)
    {
      if (cancel && cancel->load()) { cancelled.store(true); continue; }
      size_t index=size_t(quartet);
      const size_t sd=index%b.size();index/=b.size();
      const size_t sc=index%b.size();index/=b.size();
      const size_t sb=index%a.size();index/=a.size();
      const size_t sa=index;
      if (cancel && cancel->load())
      { cancelled.store(true); continue; }
      integrator.Interaction(a[sa].r,a[sb].r,b[sc].r,b[sd].r,
                             a[sa].shell,a[sb].shell,b[sc].shell,b[sd].shell,
                             block->v,TOLNUM,skip,0,0,0);
      for (int ia=0;ia<a[sa].shell->AOCount();ia++)
        for (int jb=0;jb<a[sb].shell->AOCount();jb++)
        {
          const int mu=a[sa].offset+ia,nu=a[sb].offset+jb;
          size_t x=0;
          for (size_t io=0;io<ls.occupied.size();io++)
            for (size_t av=0;av<ls.virtuals.size();av++,x++)
              lw[x]=(*left->C[spin_left])(mu,ls.occupied[io])*
                    (*left->C[spin_left])(nu,ls.virtuals[av]);
          for (int kc=0;kc<b[sc].shell->AOCount();kc++)
            for (int ld=0;ld<b[sd].shell->AOCount();ld++)
            {
              const double eri=charge*SphericalERI(*block,a[sa],a[sb],b[sc],b[sd],ia,jb,kc,ld);
              if (eri==0.0) continue;
              const int la=b[sc].offset+kc,si=b[sd].offset+ld;
              size_t y=0;
              for (size_t jo=0;jo<rs.occupied.size();jo++)
                for (size_t bv=0;bv<rs.virtuals.size();bv++,y++)
                  rw[y]=(*right->C[spin_right])(la,rs.occupied[jo])*
                        (*right->C[spin_right])(si,rs.virtuals[bv]);
              for (x=0;x<nl;x++) if (lw[x]!=0.0)
                for (y=0;y<nr;y++) if (rw[y]!=0.0)
                  local[x*nr+y]+=eri*lw[x]*rw[y];
            }
        }
    }
#ifdef AGAVE_OPENMP
#pragma omp critical(agave_mp2_tensor_reduction)
#endif
    if (!cancelled.load())
      for (size_t i=0;i<result.size();++i) result[i]+=local[i];
  }
  if (cancelled.load())
  { error="CANCELLED_BY_USER"; elapsed=Seconds(start); result.clear(); return false; }
  elapsed=Seconds(start);
  return true;
}

TransitionSpace MakeSpace(Species *sp,int spin,int frozen)
{
  TransitionSpace s;
  if (!sp || spin<0 || spin>=sp->nspin) return s;
  const int first=min(max(0,frozen),sp->npart[spin]);
  for (int i=first;i<sp->npart[spin];i++)
  { s.occupied.push_back(i); s.occupied_energy.push_back(sp->moe[spin][i]); }
  for (int a=sp->npart[spin];a<sp->nmo[spin];a++)
  { s.virtuals.push_back(a); s.virtual_energy.push_back(sp->moe[spin][a]); }
  return s;
}

SectorRow& Sector(RunData& data,const string& name,const string& model)
{
  for (size_t i=0;i<data.sectors.size();i++) if (data.sectors[i].sector==name)
  {
    if (!model.empty() && data.sectors[i].model.find(model)==string::npos)
      data.sectors[i].model+=(data.sectors[i].model.empty()?"":"+")+model;
    return data.sectors[i];
  }
  SectorRow row; row.sector=name; row.model=model; row.present=true;
  row.computed=true; row.status="IMPLEMENTED"; data.sectors.push_back(row);
  return data.sectors.back();
}

void AddPair(RunData& data,const string& sector,const string& model,
             const string& channel,const string& sa,const string& sb,
             int spa,int spb,int i,int j,double contribution)
{
  for (size_t k=0;k<data.pairs.size();k++)
  {
    PairRow& p=data.pairs[k];
    if (p.sector==sector && p.model==model && p.channel==channel &&
        p.species_a==sa && p.species_b==sb && p.spin_a==spa &&
        p.spin_b==spb && p.occupied_a==i && p.occupied_b==j)
    { p.energy+=contribution; return; }
  }
  PairRow p; p.sector=sector; p.model=model; p.channel=channel;
  p.species_a=sa; p.species_b=sb; p.spin_a=spa; p.spin_b=spb;
  p.occupied_a=i; p.occupied_b=j; p.energy=contribution;
  data.pairs.push_back(p);
}

string ExcitationText(const string& sa,int spa,int i,int a,
                      const string& sb,int spb,int j,int b)
{
  ostringstream out;
  out << sa << ":" << SpinName(spa) << ":" << i << "->" << a << ";"
      << sb << ":" << SpinName(spb) << ":" << j << "->" << b;
  return out.str();
}

void UpdateDiagnostic(RunData& data,const MP2Configuration& config,
                      const string& sector,double denominator,double amplitude,
                      const string& excitation)
{
  DenominatorRow& d=data.denominators[sector]; d.sector=sector; d.count_total++;
  const double ad=fabs(denominator),at=fabs(amplitude);
  if (ad<d.minimum_absolute) { d.minimum_absolute=ad; d.min_excitation=excitation; }
  d.maximum_amplitude=max(d.maximum_amplitude,at);
  d.amplitude_norm+=amplitude*amplitude;
  if (ad<=config.denominator_zero) d.count_zero++;
  if (ad<config.denominator_warning) d.count_below_warning++;
  if (ad<10.0*config.denominator_warning) d.count_below_ten_warning++;
}

string Flags(const MP2Configuration& config,double denominator,double amplitude)
{
  string result="OK";
  if (fabs(denominator)<=config.denominator_zero) result="DENOMINATOR_ZERO";
  else if (fabs(amplitude)>=config.amplitude_nonperturbative) result="NONPERTURBATIVE";
  else if (fabs(denominator)<config.denominator_warning ||
           fabs(amplitude)>=config.amplitude_warning) result="NEAR_DEGENERATE";
  return result;
}

void ExportAmplitude(RunData& data,const MP2Configuration& config,
                     const AmplitudeRow& row)
{
  if (fabs(row.amplitude)<config.amplitude_export_threshold) return;
  if ((long long)data.amplitudes.size()>=config.maximum_export_rows)
  { data.amplitudes_truncated=true; return; }
  data.amplitudes.push_back(row);
}

bool SameSpinChannel(RunData& data,const MP2Configuration& config,
                     const string& sector,const string& model,const string& channel,
                     const string& species,int spin,const TransitionSpace& s,
                     const vector<double>& eri)
{
  ChannelRow row; row.sector=sector; row.model=model; row.channel=channel;
  row.status="IMPLEMENTED";
  const size_t nt=s.occupied.size()*s.virtuals.size();
  if (eri.size()!=nt*nt) { row.status="NUMERIC_FAILURE"; data.channels.push_back(row); return false; }
  bool ok=true;
  for (size_t i=0;i<s.occupied.size();i++) for (size_t j=i+1;j<s.occupied.size();j++)
    for (size_t a=0;a<s.virtuals.size();a++) for (size_t b=a+1;b<s.virtuals.size();b++)
    {
      const double direct=eri[MP2Algebra::TransitionIndex(i,a,s.virtuals.size())*nt+
                              MP2Algebra::TransitionIndex(j,b,s.virtuals.size())];
      const double exchange=eri[MP2Algebra::TransitionIndex(i,b,s.virtuals.size())*nt+
                                MP2Algebra::TransitionIndex(j,a,s.virtuals.size())];
      const double numerator=direct-exchange;
      const double denominator=s.occupied_energy[i]+s.occupied_energy[j]-
                               s.virtual_energy[a]-s.virtual_energy[b];
      const string excitation=ExcitationText(species,spin,s.occupied[i],s.virtuals[a],
                                             species,spin,s.occupied[j],s.virtuals[b]);
      if (fabs(denominator)<=config.denominator_zero)
      {
        UpdateDiagnostic(data,config,sector,denominator,numeric_limits<double>::infinity(),excitation);
        ok=false; row.status="DENOMINATOR_ZERO"; continue;
      }
      const double amplitude=numerator/denominator;
      const double contribution=numerator*amplitude;
      UpdateDiagnostic(data,config,sector,denominator,amplitude,excitation);
      row.energy+=contribution; row.excitations++;
      AddPair(data,sector,model,channel,species,species,spin,spin,
              s.occupied[i],s.occupied[j],contribution);
      AmplitudeRow ar; ar.sector=sector; ar.model=model; ar.channel=channel;
      ar.species_a=species; ar.species_b=species; ar.spin_a=spin; ar.spin_b=spin;
      ar.occupied_a=s.occupied[i]; ar.occupied_b=s.occupied[j];
      ar.virtual_a=s.virtuals[a]; ar.virtual_b=s.virtuals[b]; ar.integral=numerator;
      ar.denominator=denominator; ar.amplitude=amplitude; ar.contribution=contribution;
      ar.prefactor=1.0; ar.flags=Flags(config,denominator,amplitude); ExportAmplitude(data,config,ar);
    }
  data.channels.push_back(row);
  SectorRow& sr=Sector(data,sector,model); sr.energy+=row.energy; sr.excitations+=row.excitations;
  if (!ok) { sr.computed=false; sr.status="DENOMINATOR_ZERO"; }
  return ok;
}

bool DistinguishableChannel(RunData& data,const MP2Configuration& config,
                            const string& sector,const string& model,const string& channel,
                            const string& species_a,int spin_a,const TransitionSpace& a,
                            const string& species_b,int spin_b,const TransitionSpace& b,
                            const vector<double>& eri)
{
  ChannelRow row; row.sector=sector; row.model=model; row.channel=channel;
  row.status="IMPLEMENTED";
  const size_t nta=a.occupied.size()*a.virtuals.size();
  const size_t ntb=b.occupied.size()*b.virtuals.size();
  if (eri.size()!=nta*ntb) { row.status="NUMERIC_FAILURE"; data.channels.push_back(row); return false; }
  bool ok=true;
  for (size_t i=0;i<a.occupied.size();i++) for (size_t av=0;av<a.virtuals.size();av++)
    for (size_t j=0;j<b.occupied.size();j++) for (size_t bv=0;bv<b.virtuals.size();bv++)
    {
      const double integral=eri[MP2Algebra::TransitionIndex(i,av,a.virtuals.size())*ntb+
                                MP2Algebra::TransitionIndex(j,bv,b.virtuals.size())];
      const double denominator=a.occupied_energy[i]+b.occupied_energy[j]-
                               a.virtual_energy[av]-b.virtual_energy[bv];
      const string excitation=ExcitationText(species_a,spin_a,a.occupied[i],a.virtuals[av],
                                             species_b,spin_b,b.occupied[j],b.virtuals[bv]);
      if (fabs(denominator)<=config.denominator_zero)
      {
        UpdateDiagnostic(data,config,sector,denominator,numeric_limits<double>::infinity(),excitation);
        ok=false; row.status="DENOMINATOR_ZERO"; continue;
      }
      const double amplitude=integral/denominator;
      const double contribution=integral*amplitude;
      UpdateDiagnostic(data,config,sector,denominator,amplitude,excitation);
      row.energy+=contribution; row.excitations++;
      AddPair(data,sector,model,channel,species_a,species_b,spin_a,spin_b,
              a.occupied[i],b.occupied[j],contribution);
      AmplitudeRow ar; ar.sector=sector; ar.model=model; ar.channel=channel;
      ar.species_a=species_a; ar.species_b=species_b; ar.spin_a=spin_a; ar.spin_b=spin_b;
      ar.occupied_a=a.occupied[i]; ar.occupied_b=b.occupied[j];
      ar.virtual_a=a.virtuals[av]; ar.virtual_b=b.virtuals[bv]; ar.integral=integral;
      ar.denominator=denominator; ar.amplitude=amplitude; ar.contribution=contribution;
      ar.prefactor=1.0; ar.flags=Flags(config,denominator,amplitude); ExportAmplitude(data,config,ar);
    }
  data.channels.push_back(row);
  SectorRow& sr=Sector(data,sector,model); sr.energy+=row.energy; sr.excitations+=row.excitations;
  if (!ok) { sr.computed=false; sr.status="DENOMINATOR_ZERO"; }
  return ok;
}

int FrozenCoreForZ(int z)
{
  if (z<=2) return 0;
  if (z<=10) return 1;
  if (z<=18) return 5;
  if (z<=36) return 9;
  if (z<=54) return 18;
  if (z<=86) return 27;
  return 43;
}

bool DetermineFrozenCore(QM *qm,const MP2Configuration& config,RunData& data,string& error)
{
  if (!config.frozen_core) return true;
  int count=0;
  for (int i=0;i<qm->sys->mol->Natom();i++) count+=FrozenCoreForZ(qm->sys->mol->atom[i]->atomic_number);
  for (size_t is=0;is<qm->sys->species.size();is++)
  {
    Species *sp=qm->sys->species[is];
    if (sp->type!=ELECTRON) continue;
    if (count>min(sp->npart[ALPHA],sp->npart[BETA]))
    {
      error="FROZEN CORE is ambiguous: tabulated core exceeds doubly occupied electronic orbitals";
      return false;
    }
    for (int spin=0;spin<sp->nspin;spin++)
    {
      for (int p=0;p<sp->nmo[spin];p++)
      {
        if (!isfinite(sp->moe[spin][p]))
        { error="FROZEN CORE requires finite canonical electronic orbital energies"; return false; }
        if (p>0 && sp->moe[spin][p]+1.0e-10<sp->moe[spin][p-1])
        { error="FROZEN CORE requires electronic orbitals ordered by canonical energy"; return false; }
      }
      for (int p=0;p<count;p++)
      {
        FrozenOrbitalRow row; row.species=SpeciesName(sp,int(is)); row.spin=spin;
        row.index=p; row.energy=sp->moe[spin][p]; data.frozen_orbitals.push_back(row);
      }
    }
  }
  data.frozen_core_orbitals=count;
  for (int i=0;i<count;i++) data.frozen_indices.push_back(i);
  return true;
}

bool OccupationsAreIntegral(QM *qm,string& error)
{
  for (size_t is=0;is<qm->sys->species.size();is++)
  {
    Species *sp=qm->sys->species[is];
    for (int spin=0;spin<sp->nspin;spin++) for (int p=0;p<sp->nmo[spin];p++)
    {
      const double expected=p<sp->npart[spin] ? 1.0 : 0.0;
      if (fabs(sp->oo[spin][p]-expected)>1.0e-10)
      { error="MP2 v1 requires an integer-occupation zero-temperature HF reference"; return false; }
    }
  }
  return true;
}

// ROHF/ROKS: orbitales semicanonicos (ocupados, congelados y virtuales por separado) y simples
struct SemiGuard
{
  struct Saved { Species *sp; Matrix *c[2]; vector<double> e[2]; };
  vector<Saved> saved;
  ~SemiGuard()
  {
    for (size_t k=0;k<saved.size();k++) for (int s=0;s<2;s++)
    {
      saved[k].sp->C[s]->Copy(saved[k].c[s]); delete saved[k].c[s];
      for (size_t i=0;i<saved[k].e[s].size();i++) saved[k].sp->moe[s][i]=saved[k].e[s][i];
    }
  }
};

bool SemiCanonicalize(Species *sp,int frozen,SemiGuard& guard,double& singles,long long& count)
{
  singles=0.0; count=0;
  const int n=sp->basis->nco;
  SemiGuard::Saved sv; sv.sp=sp;
  for (int s=0;s<2;s++)
  { sv.c[s]=new Matrix(*sp->C[s]); sv.e[s].assign(sp->moe[s],sp->moe[s]+sp->nmo[s]); }
  guard.saved.push_back(sv);
  for (int s=0;s<2;s++)
  {
    const int nm=sp->nmo[s],no=int(sp->npart[s]),fz=min(max(0,frozen),no);
    const Matrix *F=sp->TrueFock(s); Matrix *C=sp->C[s];
    vector<double> c(size_t(n)*nm),fm(size_t(nm)*nm);
    auto mo=[&](){
      vector<double> fc(size_t(n)*nm,0.0);
      for (int m=0;m<n;m++) for (int l=0;l<n;l++) { const double f=(*F)(m,l); if (f==0.0) continue;
        for (int i=0;i<nm;i++) fc[size_t(m)*nm+i]+=f*c[size_t(l)*nm+i]; }
      for (int i=0;i<nm;i++) for (int j=0;j<nm;j++) { double v=0.0;
        for (int m=0;m<n;m++) v+=c[size_t(m)*nm+i]*fc[size_t(m)*nm+j]; fm[size_t(i)*nm+j]=v; } };
    for (int m=0;m<n;m++) for (int i=0;i<nm;i++) c[size_t(m)*nm+i]=(*C)(m,i);
    mo();
    const int lim[4]={0,fz,no,nm};
    for (int b=0;b<3;b++)
    {
      const int lo=lim[b],hi=lim[b+1],k=hi-lo; if (k<2) continue;
      vector<double> a(size_t(k)*k),w(k);
      for (int i=0;i<k;i++) for (int j=0;j<k;j++) a[size_t(i)*k+j]=fm[size_t(lo+i)*nm+lo+j];
      if (LAPACKE_dsyev(LAPACK_ROW_MAJOR,'V','U',k,&a[0],k,&w[0])!=0) return false;
      for (int m=0;m<n;m++)
      {
        vector<double> row(k);
        for (int q=0;q<k;q++) { double v=0.0; for (int j=0;j<k;j++) v+=c[size_t(m)*nm+lo+j]*a[size_t(j)*k+q]; row[q]=v; }
        for (int q=0;q<k;q++) c[size_t(m)*nm+lo+q]=row[q];
      }
      for (int q=0;q<k;q++) sp->moe[s][lo+q]=w[q];
    }
    mo();
    for (int m=0;m<n;m++) for (int i=0;i<nm;i++) C->SetValue(m,i,c[size_t(m)*nm+i]);
    for (int i=fz;i<no;i++) for (int a=no;a<nm;a++)
    { const double d=sp->moe[s][i]-sp->moe[s][a]; const double f=fm[size_t(i)*nm+a];
      if (fabs(d)<1.0e-12) return false;
      singles+=f*f/d; count++; }
  }
  return true;
}

void AddSingles(RunData& data,const string& sector,const string& model,const string& species,
                double energy,long long count)
{
  ChannelRow row; row.sector=sector; row.model=model; row.channel="SINGLES"; row.status="IMPLEMENTED";
  row.energy=energy; row.excitations=count; data.channels.push_back(row);
  AddPair(data,sector,model,"SINGLES",species,species,ALPHA,ALPHA,0,0,energy);
  SectorRow& sr=Sector(data,sector,model); sr.energy+=energy; sr.excitations+=count;
}

bool SameSpecies(QM *qm,RunData& data,const MP2Configuration& config,
                 int species_index,const string& sector,const string& model,int frozen,string& error,
                 const atomic<bool> *cancel)
{
  Species *sp=qm->sys->species[species_index];
  const string label=SpeciesName(sp,species_index);
  TransitionSpace space[2]={MakeSpace(sp,ALPHA,frozen),MakeSpace(sp,BETA,frozen)};
  bool ok=true;
  for (int spin=0;spin<2;spin++)
  {
    const string channel=spin==ALPHA ? "ALPHA_ALPHA" : "BETA_BETA";
    if (space[spin].occupied.size()<2 || space[spin].virtuals.size()<2)
    {
      ChannelRow row; row.sector=sector; row.model=model; row.channel=channel;
      row.status="IMPLEMENTED_ZERO_DIMENSION"; data.channels.push_back(row);
      Sector(data,sector,model);
      continue;
    }
    vector<double> eri; double seconds=0.0;int threads=1;
    if (!IntegralMatrix(qm->sys,sp,spin,space[spin],sp,spin,space[spin],config,
                        eri,seconds,data.peak_bytes,threads,error,cancel)) return false;
    TimerRow timer; timer.stage="AO_TO_MO"; timer.sector=sector+":"+channel;
    timer.wall=seconds; timer.threads=threads; timer.peak_bytes=data.peak_bytes; data.timers.push_back(timer);
    ok=SameSpinChannel(data,config,sector,model,channel,label,spin,space[spin],eri) && ok;
  }
  if (!space[ALPHA].occupied.empty() && !space[ALPHA].virtuals.empty() &&
      !space[BETA].occupied.empty() && !space[BETA].virtuals.empty())
  {
    vector<double> eri; double seconds=0.0;int threads=1;
    if (!IntegralMatrix(qm->sys,sp,ALPHA,space[ALPHA],sp,BETA,space[BETA],config,
                        eri,seconds,data.peak_bytes,threads,error,cancel)) return false;
    TimerRow timer; timer.stage="AO_TO_MO"; timer.sector=sector+":ALPHA_BETA";
    timer.wall=seconds; timer.threads=threads; timer.peak_bytes=data.peak_bytes; data.timers.push_back(timer);
    ok=DistinguishableChannel(data,config,sector,model,"ALPHA_BETA",label,ALPHA,space[ALPHA],
                              label,BETA,space[BETA],eri) && ok;
  }
  else
  {
    ChannelRow row; row.sector=sector; row.model=model; row.channel="ALPHA_BETA";
    row.status="IMPLEMENTED_ZERO_DIMENSION"; data.channels.push_back(row); Sector(data,sector,model);
  }
  return ok;
}

bool CrossSpecies(QM *qm,RunData& data,const MP2Configuration& config,
                  int ia,int ib,const string& sector,const string& model,
                  int frozen_a,int frozen_b,string& error,const atomic<bool> *cancel)
{
  Species *a=qm->sys->species[ia],*b=qm->sys->species[ib];
  const string la=SpeciesName(a,ia),lb=SpeciesName(b,ib);
  bool ok=true;
  for (int sa=0;sa<2;sa++) for (int sb=0;sb<2;sb++)
  {
    TransitionSpace as=MakeSpace(a,sa,frozen_a),bs=MakeSpace(b,sb,frozen_b);
    ostringstream cname; cname << SpinName(sa) << "_" << SpinName(sb);
    if (as.occupied.empty() || as.virtuals.empty() || bs.occupied.empty() || bs.virtuals.empty())
    {
      ChannelRow row; row.sector=sector; row.model=model; row.channel=cname.str();
      row.status="IMPLEMENTED_ZERO_DIMENSION"; data.channels.push_back(row); Sector(data,sector,model);
      continue;
    }
    vector<double> eri; double seconds=0.0;int threads=1;
    if (!IntegralMatrix(qm->sys,a,sa,as,b,sb,bs,config,eri,seconds,data.peak_bytes,threads,error,cancel)) return false;
    TimerRow timer; timer.stage="AO_TO_MO"; timer.sector=sector+":"+cname.str();
    timer.wall=seconds; timer.threads=threads; timer.peak_bytes=data.peak_bytes; data.timers.push_back(timer);
    ok=DistinguishableChannel(data,config,sector,model,cname.str(),la,sa,as,lb,sb,bs,eri) && ok;
  }
  return ok;
}

double SpinSquared(Species *sp)
{
  const int na=sp->npart[ALPHA],nb=sp->npart[BETA],n=sp->basis->nco;
  Matrix* ca=sp->C[ALPHA];
  Matrix* cb=(sp->ActiveSpinBlocks()==1||!sp->C[BETA])?ca:sp->C[BETA]; // restricted: one orbital set for both spins
  if(!ca||!sp->S) return numeric_limits<double>::quiet_NaN();
  // shortcut: occupied orbitals are the first npart columns of C (aufbau); a DeltaSCF hole or excitation needs the occupation vector.
  vector<double> sc(size_t(n)*nb,0.0); // S*Cbeta, once
  for (int mu=0;mu<n;mu++) for (int j=0;j<nb;j++)
  {
    double t=0.0;
    for (int nu=0;nu<n;nu++) t+=(*sp->S)(mu,nu)*(*cb)(nu,j);
    sc[size_t(mu)*nb+j]=t;
  }
  double overlap=0.0;
  for (int i=0;i<na;i++) for (int j=0;j<nb;j++)
  {
    double sij=0.0;
    for (int mu=0;mu<n;mu++) sij+=(*ca)(mu,i)*sc[size_t(mu)*nb+j];
    overlap+=sij*sij;
  }
  const double ms=0.5*double(na-nb);
  return ms*ms+0.5*double(na+nb)-overlap;
}

void BuildSpinDiagnostics(QM *qm,RunData& data,const MP2Configuration& config)
{
  for (size_t i=0;i<qm->sys->species.size();i++)
  {
    Species *sp=qm->sys->species[i];
    if (sp->type!=ELECTRON && sp->type!=PROTON && sp->type!=HYDROGEN) continue;
    SpinRow row; row.species=SpeciesName(sp,int(i)); row.nalpha=sp->npart[ALPHA];
    row.nbeta=sp->npart[BETA]; row.ms=0.5*double(row.nalpha-row.nbeta);
    row.target_s=0.5*fabs(double(row.nalpha-row.nbeta));
    row.target_s2=row.target_s*(row.target_s+1.0);
    if (sp->hydrogen_hartree_block)
    {
      row.model="HYDROGEN_HARTREE_DISTINGUISHABLE"; row.status="MODEL_UNDEFINED";
      row.value=NaN; row.contamination=NaN;
    }
    else
    {
      row.model=sp->type==PROTON ? "PROTON_FERMIONIC_DETERMINANT" :
                (sp->type==HYDROGEN ? "HYDROGEN_SLATER_LOCAL" : "ELECTRONIC_DETERMINANT");
      row.value=SpinSquared(sp);
      row.contamination=row.value-row.target_s2;
      row.status=fabs(row.contamination)<=config.spin_tolerance ?
                 "TESTED" : "SPIN_CONTAMINATION_WARNING";
    }
    data.spins.push_back(row);
  }
}

void GapProxy(QM *qm,RunData& data)
{
  double gap=numeric_limits<double>::infinity();
  for (size_t is=0;is<qm->sys->species.size();is++)
  {
    Species *sp=qm->sys->species[is];
    if (sp->hydrogen_hartree_block) continue;
    for (int spin=0;spin<2;spin++) if (sp->npart[spin]>0 && sp->npart[spin]<sp->nmo[spin])
      gap=min(gap,sp->moe[spin][sp->npart[spin]]-sp->moe[spin][sp->npart[spin]-1]);
  }
  data.minimum_gap_proxy=isfinite(gap)?gap:NaN;
  data.stability_status="STABILITY_NOT_AVAILABLE";
}

// referencia estable segun el hessiano orbital; sin el queda no disponible
void ReferenceStability(QM *qm,RunData& data)
{
  const char* why=0;
  if (qm->scf->Converged() && qm->scf->HessianAvailable(&why))
  {
    qm->scf->CheckStability();
    if (qm->scf->stability_status=="STABLE") data.stability_status="STABLE_REFERENCE";
    else if (qm->scf->stability_status=="UNSTABLE") data.stability_status="UNSTABLE_REFERENCE";
    data.hessian_lowest=qm->scf->stability_lowest;
  }
  if (data.stability_status=="STABILITY_NOT_AVAILABLE")
    data.warnings.push_back("The orbital Hessian of the HF reference was not evaluated, so stability is not certified.");
}

void FinalizeDiagnostics(RunData& data,const MP2Configuration& config)
{
  string global="PERTURBATIVE_OK";
  for (map<string,DenominatorRow>::iterator it=data.denominators.begin();it!=data.denominators.end();++it)
  {
    DenominatorRow& d=it->second;
    d.amplitude_norm=sqrt(d.amplitude_norm);
    d.status=MP2Algebra::PerturbativeStatus(d.minimum_absolute,d.maximum_amplitude,
      d.count_zero,config.denominator_warning,config.amplitude_warning,
      config.amplitude_nonperturbative);
    if (d.status=="DENOMINATOR_ZERO") global="DENOMINATOR_ZERO";
    else if (d.status=="NONPERTURBATIVE" && global!="DENOMINATOR_ZERO") global="NONPERTURBATIVE";
    else if (d.status=="NEAR_DEGENERATE" && global=="PERTURBATIVE_OK") global="NEAR_DEGENERATE";
    for (size_t i=0;i<data.sectors.size();i++) if (data.sectors[i].sector==d.sector)
      data.sectors[i].status=d.status;
  }
  data.perturbative_status=global;
}

bool AuditSectorSums(RunData& data,const MP2Configuration& config)
{
  bool ok=true;
  for (size_t is=0;is<data.sectors.size();is++)
  {
    const SectorRow& sector=data.sectors[is];
    double channel_sum=0.0,pair_sum=0.0;
    long long channel_count=0;
    for (size_t i=0;i<data.channels.size();i++)
      if (data.channels[i].sector==sector.sector)
      { channel_sum+=data.channels[i].energy; channel_count+=data.channels[i].excitations; }
    for (size_t i=0;i<data.pairs.size();i++)
      if (data.pairs[i].sector==sector.sector) pair_sum+=data.pairs[i].energy;
    const double scale=1.0+fabs(sector.energy);
    AuditRow row; row.sector=sector.sector;
    row.sector_sum_error=fabs(channel_sum-sector.energy)/scale;   // relative, like the tolerance test
    row.counting_error=fabs(pair_sum-sector.energy)/scale;
    row.count_mismatch=channel_count>sector.excitations ? channel_count-sector.excitations : sector.excitations-channel_count;
    row.pass=row.sector_sum_error<=config.sector_sum_tolerance &&
             row.counting_error<=config.counting_tolerance && row.count_mismatch==0;
    data.audit.push_back(row);
    if (!row.pass)
    {
      ostringstream warning;
      warning << "Internal sector audit failed for " << sector.sector
              << ": sector=" << setprecision(17) << sector.energy
              << " channels=" << channel_sum << " pairs=" << pair_sum
              << " counts=" << sector.excitations << "/" << channel_count;
      data.warnings.push_back(warning.str());
      ok=false;
    }
  }
  return ok;
}

bool WriteOutputs(QM *qm,const MP2Configuration& config,RunData& d,const string& base)
{
  const MP2Clock::time_point write_start=MP2Clock::now();
  bool ok=true;
  ofstream report((base+"_mp2_report.txt").c_str());
  ok=report.good() && ok;
  if (report.good())
  {
    report << "AGAVE MULTICOMPONENT MP2 V1 REPORT\n"
           << "AGAVE version: " << AGAVE_VERSION_NAME << "\n"
           << "Result schema: " << AGAVE_RESULT_SCHEMA << "\n"
           << "Baseline: R9_PROTON_GRID_PARTIAL commit 05035ad4fd62d41e635bb69dc0d94f7851b05471\n"
           << "Calculation ID: " << d.calculation_id << "\n"
           << "Output base: " << base << "\n"
           << "Method: " << (qm&&qm->scf?qm->scf->method:"UNKNOWN") << "\n"
           << "Reference requested: " << d.reference_requested << "\n"
           << "Reference used: " << d.reference_used << "\n"
           << "MP2 route: " << d.route << "\n"
           << "Core policy: " << (config.frozen_core?"FROZEN_CORE":"ALL_ELECTRONS") << "\n"
           << "Frozen electronic spatial orbitals: " << d.frozen_core_orbitals << "\n"
           << "Frozen electronic spatial indices:";
    for (size_t i=0;i<d.frozen_indices.size();i++) report << " " << d.frozen_indices[i];
    report << "\n"
           << setprecision(17)
           << "HF energy / Eh: " << d.hf_energy << "\n"
           << "E_corr^(2) / Eh: " << d.correlation_energy << "\n"
           << "MP2 energy / Eh: " << d.mp2_energy << "\n"
           << "|E_corr^(2)/E_HF|: " << (isfinite(d.correlation_energy) && isfinite(d.hf_energy) && d.hf_energy!=0.0 ?
                                             fabs(d.correlation_energy/d.hf_energy) : NaN) << "\n"
           << "HF stability: " << d.stability_status << "\n"
           << "Minimum orbital gap proxy / Eh: " << d.minimum_gap_proxy << "\n"
           << "Perturbative diagnostic: " << d.perturbative_status << "\n"
           << "Counting/sector audit: " << (d.algebra_ok?"PASS":"FAIL") << "\n"
           << "Denominator zero/warning / Eh: " << config.denominator_zero << " / " << config.denominator_warning << "\n"
           << "Amplitude warning/nonperturbative: " << config.amplitude_warning << " / " << config.amplitude_nonperturbative << "\n"
           << "Sector/counting/spin tolerances: " << config.sector_sum_tolerance << " / "
           << config.counting_tolerance << " / " << config.spin_tolerance << "\n"
           << "Peak MP2 buffer / bytes: " << d.peak_bytes << "\n"
           << "Amplitude export threshold: " << config.amplitude_export_threshold << "\n"
           << "Amplitude rows truncated: " << (d.amplitudes_truncated?"YES":"NO") << "\n\n";
    if (!d.frozen_orbitals.empty())
    {
      report << "FROZEN ELECTRONIC ORBITALS\n";
      for (size_t i=0;i<d.frozen_orbitals.size();i++)
        report << "  " << d.frozen_orbitals[i].species << " " << SpinName(d.frozen_orbitals[i].spin)
               << " index=" << d.frozen_orbitals[i].index
               << " energy/Eh=" << d.frozen_orbitals[i].energy << "\n";
      report << "\n";
    }
    report << "SPECIES AND BASES\n";
    if (qm && qm->sys) for (size_t i=0;i<qm->sys->species.size();i++)
    {
      Species *sp=qm->sys->species[i];
      report << "  " << SpeciesName(sp,int(i)) << " basis=" << sp->basisname
             << " mass=" << sp->Mass() << " nalpha=" << sp->npart[ALPHA]
             << " nbeta=" << sp->npart[BETA] << " restricted="
             << (sp->IsRestrictedSpin()?"yes":"no") << "\n";
    }
    report << "\nGEOMETRY (bohr)\n";
    if (qm && qm->sys && qm->sys->mol)
      for (int i=0;i<qm->sys->mol->Natom();i++)
      {
        Atom *atom=qm->sys->mol->atom[i];
        report << "  " << i << " " << atom->label << " " << atom->x << " " << atom->y
               << " " << atom->z << " zeff=" << atom->zeff << "\n";
      }
    report << "\nSECTORS\n";
    for (size_t i=0;i<d.sectors.size();i++)
      report << "  " << d.sectors[i].sector << " model=" << d.sectors[i].model
             << " energy=" << d.sectors[i].energy << " count=" << d.sectors[i].excitations
             << " status=" << d.sectors[i].status << "\n";
    report << "\nDENOMINATORS AND AMPLITUDES\n";
    for (map<string,DenominatorRow>::const_iterator it=d.denominators.begin();it!=d.denominators.end();++it)
      report << "  " << it->first << " min|Delta|=" << it->second.minimum_absolute
             << " max|t|=" << it->second.maximum_amplitude
             << " ||t||_2=" << it->second.amplitude_norm
             << " below-warning=" << it->second.count_below_warning
             << " zero=" << it->second.count_zero << " status=" << it->second.status
             << " excitation=" << it->second.min_excitation << "\n";
    report << "\nHF SPIN DIAGNOSTICS\n";
    for (size_t i=0;i<d.spins.size();i++)
      report << "  " << d.spins[i].species << " <S^2>=" << d.spins[i].value
             << " target=" << d.spins[i].target_s2 << " contamination="
             << d.spins[i].contamination << " status=" << d.spins[i].status << "\n";
    report << "\nPERMANENT WARNINGS\n";
    for (size_t i=0;i<d.warnings.size();i++) report << "  - " << d.warnings[i] << "\n";
    if (!d.failure.empty()) report << "  - FAILURE: " << d.failure << "\n";
    report << "\nFINAL STATUS: " << d.status << "\n"
           << "CERTIFICATION: " << (d.certified?"CERTIFIED":"NOT_CERTIFIED") << "\n";
  }

  ResultTable summary(qm,"mp2_summary"); ok=summary.good()&&ok;
  summary << "schema_version,calculation_id,sector,model,energy_hartree,excitation_count,status,hf_energy_hartree,total_correlation_hartree,mp2_energy_hartree,reference_requested,reference_used,route,core_policy\n";
  for (size_t i=0;i<d.sectors.size();i++)
    summary << "AGAVE_MP2_V1," << d.calculation_id << "," << d.sectors[i].sector << ","
            << d.sectors[i].model << "," << setprecision(17) << d.sectors[i].energy << ","
            << d.sectors[i].excitations << "," << d.sectors[i].status << "," << d.hf_energy << ","
            << d.correlation_energy << "," << d.mp2_energy << "," << d.reference_requested << ","
            << d.reference_used << "," << d.route << "," << (config.frozen_core?"FROZEN_CORE":"ALL_ELECTRONS") << "\n";
  summary << "AGAVE_MP2_V1," << d.calculation_id << ",TOTAL,SECTOR_SUM," << d.correlation_energy
          << ",0," << d.status << "," << d.hf_energy << "," << d.correlation_energy << ","
          << d.mp2_energy << "," << d.reference_requested << "," << d.reference_used << ","
          << d.route << "," << (config.frozen_core?"FROZEN_CORE":"ALL_ELECTRONS") << "\n";

  ResultTable channels(qm,"mp2_spin_channels"); ok=channels.good()&&ok;
  channels << "schema_version,calculation_id,sector,model,spin_channel,energy_hartree,excitation_count,status\n";
  for (size_t i=0;i<d.channels.size();i++) channels << "AGAVE_MP2_V1," << d.calculation_id << ","
    << d.channels[i].sector << "," << d.channels[i].model << "," << d.channels[i].channel << ","
    << setprecision(17) << d.channels[i].energy << "," << d.channels[i].excitations << "," << d.channels[i].status << "\n";

  ResultTable pairs(qm,"mp2_pair_contributions"); ok=pairs.good()&&ok;
  pairs << "schema_version,calculation_id,sector,model,spin_channel,species_a,species_b,spin_a,spin_b,occupied_a,occupied_b,energy_hartree,percent_of_sector\n";
  for (size_t i=0;i<d.pairs.size();i++)
  {
    double sector_energy=0.0; for (size_t j=0;j<d.sectors.size();j++) if (d.sectors[j].sector==d.pairs[i].sector) sector_energy=d.sectors[j].energy;
    const double percent=fabs(sector_energy)>0.0 ? 100.0*d.pairs[i].energy/sector_energy : 0.0;
    pairs << "AGAVE_MP2_V1," << d.calculation_id << "," << d.pairs[i].sector << ","
          << d.pairs[i].model << "," << d.pairs[i].channel << "," << d.pairs[i].species_a << ","
          << d.pairs[i].species_b << "," << SpinName(d.pairs[i].spin_a) << ","
          << SpinName(d.pairs[i].spin_b) << "," << d.pairs[i].occupied_a << ","
          << d.pairs[i].occupied_b << "," << setprecision(17) << d.pairs[i].energy << "," << percent << "\n";
  }

  ResultTable amplitudes(qm,"mp2_amplitudes"); ok=amplitudes.good()&&ok;
  amplitudes << "schema_version,calculation_id,sector,model,spin_channel,species_a,species_b,spin_a,spin_b,occupied_a,occupied_b,virtual_a,virtual_b,integral_hartree,denominator_hartree,amplitude,prefactor,contribution_hartree,flags\n";
  for (size_t i=0;i<d.amplitudes.size();i++)
  {
    const AmplitudeRow& a=d.amplitudes[i];
    amplitudes << "AGAVE_MP2_V1," << d.calculation_id << "," << a.sector << "," << a.model << ","
               << a.channel << "," << a.species_a << "," << a.species_b << "," << SpinName(a.spin_a)
               << "," << SpinName(a.spin_b) << "," << a.occupied_a << "," << a.occupied_b << ","
               << a.virtual_a << "," << a.virtual_b << "," << setprecision(17) << a.integral << ","
               << a.denominator << "," << a.amplitude << "," << a.prefactor << "," << a.contribution
               << "," << a.flags << "\n";
  }

  ResultTable den(qm,"mp2_denominators"); ok=den.good()&&ok;
  den << "schema_version,calculation_id,sector,minimum_absolute_denominator_hartree,minimum_excitation,maximum_absolute_amplitude,amplitude_l2_norm,count_total,count_below_warning,count_below_ten_times_warning,count_zero,status\n";
  for (map<string,DenominatorRow>::const_iterator it=d.denominators.begin();it!=d.denominators.end();++it)
    den << "AGAVE_MP2_V1," << d.calculation_id << "," << it->first << "," << setprecision(17)
        << it->second.minimum_absolute << "," << it->second.min_excitation << ","
        << it->second.maximum_amplitude << "," << it->second.amplitude_norm << ","
        << it->second.count_total << "," << it->second.count_below_warning << ","
        << it->second.count_below_ten_warning << "," << it->second.count_zero << "," << it->second.status << "\n";

  ResultTable audit(qm,"mp2_audit"); ok=audit.good()&&ok;
  audit << "schema_version,calculation_id,sector,sector_sum_error,sector_sum_tol,counting_error,counting_tol,count_mismatch,pass\n";
  for (size_t i=0;i<d.audit.size();i++) audit << "AGAVE_MP2_V1," << d.calculation_id << "," << d.audit[i].sector
    << "," << setprecision(17) << d.audit[i].sector_sum_error << "," << config.sector_sum_tolerance << ","
    << d.audit[i].counting_error << "," << config.counting_tolerance << "," << d.audit[i].count_mismatch
    << "," << (d.audit[i].pass?1:0) << "\n";

  ResultTable stability(qm,"hf_stability"); ok=stability.good()&&ok;
  stability << "schema_version,calculation_id,mode,eigenvalue_hartree,tolerance_hartree,classification,note\n"
            << "AGAVE_MP2_V1," << d.calculation_id << "," << (d.stability_status=="STABILITY_NOT_AVAILABLE"
                 ? "ORBITAL_GAP_PROXY_NOT_HESSIAN," : "ORBITAL_HESSIAN,")
            << setprecision(17) << (d.stability_status=="STABILITY_NOT_AVAILABLE" ? d.minimum_gap_proxy : d.hessian_lowest)
            << ",nan," << d.stability_status << (d.stability_status=="STABILITY_NOT_AVAILABLE"
                 ? ",A gap is not an orbital-Hessian eigenvalue; no stability certification is claimed\n"
                 : ",Lowest eigenvalue of the orbital Hessian; it does not prove the global minimum\n");

  ResultTable spin(qm,"hf_spin_diagnostics"); ok=spin.good()&&ok;
  spin << "schema_version,calculation_id,species,model,nalpha,nbeta,ms,target_s,target_s_times_s_plus_one,s2_hf,contamination,status\n";
  for (size_t i=0;i<d.spins.size();i++) spin << "AGAVE_MP2_V1," << d.calculation_id << ","
    << d.spins[i].species << "," << d.spins[i].model << "," << d.spins[i].nalpha << ","
    << d.spins[i].nbeta << "," << setprecision(17) << d.spins[i].ms << "," << d.spins[i].target_s
    << "," << d.spins[i].target_s2 << "," << d.spins[i].value << "," << d.spins[i].contamination
    << "," << d.spins[i].status << "\n";


  TimerRow write; write.stage="WRITE_OUTPUTS"; write.sector="ALL"; write.wall=Seconds(write_start);
  write.threads=1; write.peak_bytes=d.peak_bytes; d.timers.push_back(write);

  ResultTable timers(qm,"mp2_timers"); ok=timers.good()&&ok;
  timers << "schema_version,calculation_id,stage,sector,wall_seconds,cpu_seconds,threads,peak_memory_bytes\n";
  for (size_t i=0;i<d.timers.size();i++) timers << "AGAVE_MP2_V1," << d.calculation_id << ","
    << d.timers[i].stage << "," << d.timers[i].sector << "," << setprecision(12) << d.timers[i].wall
    << ",NOT_MEASURED," << d.timers[i].threads << "," << d.timers[i].peak_bytes << "\n";
  timers << "AGAVE_MP2_V1," << d.calculation_id << ",TOTAL,ALL," << d.total_wall
         << ",NOT_MEASURED,1," << d.peak_bytes << "\n";

  return ok && report.good() && summary.good() && channels.good() && pairs.good() &&
         amplitudes.good() && den.good() && stability.good() && spin.good() &&
         timers.good();
}
}

struct MPPT::Impl
{
  RunData last;
  atomic<bool> cancel_requested;
  Impl():cancel_requested(false) {}
};

MP2Configuration::MP2Configuration()
  : enabled(false),frozen_core(false),run_as_diagnostic(true),
    electronic_contact(true),protonic_contact(true),denominator_zero(1.0e-12),
    denominator_warning(1.0e-3),amplitude_warning(0.20),
    amplitude_nonperturbative(0.50),amplitude_export_threshold(0.0),
    sector_sum_tolerance(1.0e-10),counting_tolerance(1.0e-12),
    spin_tolerance(1.0e-6),contact_tolerance(1.0e-5),memory_limit_mb(512.0),
    maximum_export_rows(200000) {}

MPPT::MPPT(QM *iqm):qm(iqm),impl(new Impl) {}
MPPT::~MPPT() { delete impl; }

void MPPT::ResetLastRun() { impl->last=RunData(); }
void MPPT::SetEnabled(bool value) { configuration.enabled=value; }
bool MPPT::Enabled() const { return configuration.enabled; }
void MPPT::SetFrozenCore(bool value) { configuration.frozen_core=value; }
void MPPT::SetRunAsDiagnostic(bool) { configuration.run_as_diagnostic=true; } // Legacy input accepted; retention is unconditional.
void MPPT::SetContacts(bool electronic,bool protonic)
{ configuration.electronic_contact=electronic; configuration.protonic_contact=protonic; }
void MPPT::SetMaximumExportRows(long long value)
{ if (value>0) configuration.maximum_export_rows=value; }

bool MPPT::SetThreshold(const char *name,double value)
{
  if (!name || !(value>=0.0) || !isfinite(value)) return false;
  if (strcasecmp(name,"DENOMINATOR_ZERO")==0 && value>0.0) configuration.denominator_zero=value;
  else if (strcasecmp(name,"DENOMINATOR_WARNING")==0 && value>0.0) configuration.denominator_warning=value;
  else if (strcasecmp(name,"AMPLITUDE_WARNING")==0 && value>0.0) configuration.amplitude_warning=value;
  else if (strcasecmp(name,"AMPLITUDE_NONPERTURBATIVE")==0 && value>0.0) configuration.amplitude_nonperturbative=value;
  else if (strcasecmp(name,"AMPLITUDE_EXPORT")==0) configuration.amplitude_export_threshold=value;
  else if ((strcasecmp(name,"SECTOR_SUM")==0 || strcasecmp(name,"SECTOR_SUM_TOLERANCE")==0) && value>0.0)
    configuration.sector_sum_tolerance=value;
  else if ((strcasecmp(name,"COUNTING")==0 || strcasecmp(name,"COUNTING_TOLERANCE")==0) && value>0.0)
    configuration.counting_tolerance=value;
  else if ((strcasecmp(name,"SPIN")==0 || strcasecmp(name,"SPIN_TOLERANCE")==0) && value>0.0)
    configuration.spin_tolerance=value;
  else if ((strcasecmp(name,"CONTACT")==0 || strcasecmp(name,"CONTACT_TOLERANCE")==0) && value>0.0)
    configuration.contact_tolerance=value;
  else if (strcasecmp(name,"MEMORY_MB")==0 && value>0.0) configuration.memory_limit_mb=value;
  else return false;
  return true;
}

bool MPPT::ThresholdsOrdered() const
{
  return configuration.denominator_zero<configuration.denominator_warning &&
         configuration.amplitude_warning<configuration.amplitude_nonperturbative;
}

bool MPPT::CountingSelfTest(ostream *report)
{
  vector<double> occupied; occupied.push_back(-1.1); occupied.push_back(-0.7);
  vector<double> virtuals; virtuals.push_back(0.2); virtuals.push_back(0.9);
  const double transition[4]={0.20,0.07,-0.11,0.19};
  vector<double> eri(16);
  for (int i=0;i<4;i++) for (int j=0;j<4;j++) eri[i*4+j]=transition[i]*transition[j];
  const double unique=MP2Algebra::SameSpinUnique(eri,occupied,virtuals);
  const double full=MP2Algebra::SameSpinFullOrdered(eri,occupied,virtuals);
  const double opposite=MP2Algebra::Distinguishable(eri,occupied,virtuals,occupied,virtuals);
  double spatial=0.0;
  for (int i=0;i<2;i++) for (int j=0;j<2;j++) for (int a=0;a<2;a++) for (int b=0;b<2;b++)
  {
    const size_t ia=MP2Algebra::TransitionIndex(i,a,2),jb=MP2Algebra::TransitionIndex(j,b,2);
    const size_t ib=MP2Algebra::TransitionIndex(i,b,2),ja=MP2Algebra::TransitionIndex(j,a,2);
    const double direct=eri[ia*4+jb],exchange=eri[ib*4+ja];
    spatial+=(2.0*direct-exchange)*direct/(occupied[i]+occupied[j]-virtuals[a]-virtuals[b]);
  }
  const double spin_orbital=2.0*unique+opposite;
  const bool ok=isfinite(unique) && isfinite(full) && isfinite(opposite) &&
                fabs(unique-full)<1.0e-13 && fabs(spatial-spin_orbital)<1.0e-13 &&
                fabs(opposite)>1.0e-15;
  if (report)
    (*report) << setprecision(17) << "same_spin_unique=" << unique
              << " same_spin_full_quarter=" << full << " distinguishable=" << opposite
              << " distinguishable_wrong_quarter=" << 0.25*opposite
              << " rmp2_spatial=" << spatial << " spin_orbital=" << spin_orbital
              << " status=" << (ok?"PASS":"FAIL") << "\n";
  return ok;
}

bool MPPT::Run(const char *output_base) { return RunInternal(output_base,true); }
void MPPT::RequestCancel() { impl->cancel_requested.store(true); }
bool MPPT::CancellationRequested() const { return impl->cancel_requested.load(); }

double MPPT::LastEnergy() const { return impl->last.mp2_energy; }

bool MPPT::EvaluateEnergy(double& energy,string& error)
{
  if(!RunInternal("",false)) { error=impl->last.failure.empty()?impl->last.status:impl->last.failure; return false; }
  for(const auto& sector:impl->last.sectors)
    if(!sector.computed) { error="An MP2 sector is not implemented"; return false; }
  energy=impl->last.mp2_energy;
  return isfinite(energy);
}

bool MPPT::RunInternal(const char *output_base,bool diagnostics)
{
  impl->cancel_requested.store(false);
  ResetLastRun();
  RunData& data=impl->last;
  const MP2Clock::time_point total_start=MP2Clock::now();
  const string base=(output_base && output_base[0]) ? output_base : "Agave";
  ostringstream id; id << "MP2V1-" << base.substr(base.find_last_of("/")+1)
                       << "-cycle" << (qm&&qm->scf?qm->scf->Cycle():0);
  data.calculation_id=id.str();
  data.algebra_ok=CountingSelfTest(0);
  data.reference_requested=(qm&&qm->scf)?qm->scf->ReferenceModeName():"UNKNOWN";
  data.reference_used="UNKNOWN";

  if (!configuration.enabled) { data.status="MP2_DISABLED"; return false; }
  if (!qm || !qm->sys || !qm->scf) { data.failure="Missing QM/SCF state"; data.status="NOT_IMPLEMENTED"; }
  else if (strcasecmp(qm->scf->method,"Hartree-Fock")!=0)
  { data.failure="MP2 v1 accepts only Hartree-Fock references"; data.status="MODEL_UNDEFINED"; }
  else if (!qm->scf->Converged())
  { data.failure="HF reference is not converged and certified"; data.status="NOT_CERTIFIED"; }
  else if (qm->scf->Fractional())
  { data.failure="Smeared (fractional) occupations are outside MP2"; data.status="MODEL_UNDEFINED"; }
  else if (qm->scf->MerminEnabled())
  { data.failure="Finite-temperature/fractional-occupation MP2 is outside v1"; data.status="MODEL_UNDEFINED"; }
  else if (!data.algebra_ok)
  { data.failure="Internal MP2 counting self-test failed"; data.status="NUMERIC_FAILURE"; }
  string preflight_error;
  if (data.failure.empty() && !OccupationsAreIntegral(qm,preflight_error))
  { data.failure=preflight_error; data.status="MODEL_UNDEFINED"; }
  if (data.failure.empty() && !DetermineFrozenCore(qm,configuration,data,preflight_error))
  { data.failure=preflight_error; data.status="MODEL_UNDEFINED"; }

  if (data.failure.empty())
  {
    bool any_unrestricted=false;
    for (size_t i=0;i<qm->sys->species.size();i++)
      if (!qm->sys->species[i]->hydrogen_hartree_block && !qm->sys->species[i]->IsRestrictedSpin())
        any_unrestricted=true;
    data.route=any_unrestricted?"UMP2":"RMP2";
    data.reference_used=any_unrestricted?"U":"R";
    SemiGuard semi; map<int,pair<double,long long> > singles_of;
    for (size_t i=0;i<qm->sys->species.size();i++)
    {
      Species *sp=qm->sys->species[i];
      if (sp->type!=ELECTRON || !sp->IsROKS() || sp->nspin<2 || sp->npart[ALPHA]==sp->npart[BETA] ||
          !sp->TrueFock(ALPHA) || !sp->TrueFock(BETA)) continue;
      double e=0.0; long long c=0;
      if (!SemiCanonicalize(sp,data.frozen_core_orbitals,semi,e,c))
      { data.failure="ROMP2 semicanonicalization failed"; data.status="NUMERIC_FAILURE"; break; }
      singles_of[int(i)]=make_pair(e,c);
      data.route="ROMP2"; data.reference_used="RO";
    }
    if (!data.failure.empty()) data.warnings.push_back(data.failure);
    data.hf_energy=qm->scf->PhysicalEnergy();
    BuildSpinDiagnostics(qm,data,configuration);
    GapProxy(qm,data);
    ReferenceStability(qm,data);

    bool numeric_ok=true;
    for (size_t i=0;i<qm->sys->species.size();i++)
    {
      Species *sp=qm->sys->species[i];
      if (sp->type==ELECTRON)
      {
        numeric_ok=SameSpecies(qm,data,configuration,int(i),"ee","ELECTRON_FERMIONIC",
                               data.frozen_core_orbitals,preflight_error,&impl->cancel_requested) && numeric_ok;
        if (singles_of.count(int(i)))
          AddSingles(data,"ee","ELECTRON_FERMIONIC",SpeciesName(sp,int(i)),singles_of[int(i)].first,singles_of[int(i)].second);
      }
      else if (sp->type==PROTON)
        numeric_ok=SameSpecies(qm,data,configuration,int(i),"pp","PROTON_FERMIONIC",0,
                               preflight_error,&impl->cancel_requested) && numeric_ok;
      else if (sp->type==HYDROGEN && sp->hydrogen_slater_local)
      {
        numeric_ok=SameSpecies(qm,data,configuration,int(i),"pp",
          "HYDROGEN_SLATER_FERMIONIC",0,preflight_error,&impl->cancel_requested) && numeric_ok;
      }
    }
    vector<int> hartree;
    for (size_t i=0;i<qm->sys->species.size();i++)
      if (qm->sys->species[i]->type==HYDROGEN && qm->sys->species[i]->hydrogen_hartree_block)
        hartree.push_back(int(i));
    for (size_t a=0;a<hartree.size();a++) for (size_t b=a+1;b<hartree.size();b++)
      numeric_ok=CrossSpecies(qm,data,configuration,hartree[a],hartree[b],"pp",
                              "HYDROGEN_HARTREE_DISTINGUISHABLE",0,0,preflight_error,
                              &impl->cancel_requested) && numeric_ok;

    for (size_t e=0;e<qm->sys->species.size();e++) if (qm->sys->species[e]->type==ELECTRON)
      for (size_t p=0;p<qm->sys->species.size();p++)
        if (qm->sys->species[p]->type==PROTON || qm->sys->species[p]->type==HYDROGEN)
          numeric_ok=CrossSpecies(qm,data,configuration,int(e),int(p),"ep",
                                  qm->sys->species[p]->hydrogen_hartree_block ?
                                  "ELECTRON_HYDROGEN_HARTREE_DISTINGUISHABLE":"ELECTRON_PROTON_DISTINGUISHABLE",
                                  data.frozen_core_orbitals,0,preflight_error,
                                  &impl->cancel_requested) && numeric_ok;

    if (!numeric_ok)
    {
      data.failure=preflight_error.empty()?"A sector contains a zero denominator":preflight_error;
      data.warnings.push_back(data.failure);
    }
    // Contacts are independent SCF static observables, not MP2 diagnostics.
    FinalizeDiagnostics(data,configuration);
    const bool sector_audit_ok=AuditSectorSums(data,configuration);
    data.algebra_ok=data.algebra_ok && sector_audit_ok;
    numeric_ok=numeric_ok && sector_audit_ok;
    double sum=0.0; bool complete=true;
    for (size_t i=0;i<data.sectors.size();i++)
    {
      sum+=data.sectors[i].energy;
      complete=complete && data.sectors[i].computed;
    }
    data.correlation_energy=sum;
    data.mp2_energy=data.hf_energy+sum;
    data.completed=numeric_ok;
    data.certified=numeric_ok && complete && data.algebra_ok &&
                   data.stability_status=="STABLE_REFERENCE" &&
                   data.perturbative_status=="PERTURBATIVE_OK";
    if (impl->cancel_requested.load()) data.status="CANCELLED_SAVED_PARTIAL";
    else if (data.certified) data.status="CERTIFIED";
    else if (!numeric_ok) data.status="PARTIAL_NUMERIC_FAILURE";
    else if (!complete) data.status="PARTIAL_SECTOR_NOT_IMPLEMENTED";
    else if (data.stability_status=="STABILITY_NOT_AVAILABLE")
      data.status="PARTIAL_STABILITY_NOT_AVAILABLE";
    else if (data.perturbative_status!="PERTURBATIVE_OK") data.status="NOT_CERTIFIED_"+data.perturbative_status;
    else data.status="NOT_CERTIFIED";
    // All computed results are retained with their actual certification state.
    if (data.amplitudes_truncated)
      data.warnings.push_back("Amplitude CSV reached MAXIMUM_EXPORT_ROWS; the energy used the complete unfiltered excitation set.");
  }
  data.total_wall=Seconds(total_start);
  if (!diagnostics) return data.completed;
  const bool report_ok=WriteOutputs(qm,configuration,data,base);
  qm->results.UpdateModel(qm);
  const bool outputs=qm->results.WriteCSV(base) && qm->results.WriteTeX(base) && report_ok;
  if (!outputs)
  {
    data.failure+=(data.failure.empty()?"":"; "); data.failure+="One or more MP2 output files could not be written";
    data.status="NUMERIC_FAILURE"; data.certified=false;
  }
  cout << "MP2 STATUS: " << data.status << " route=" << data.route
       << " Ecorr=" << setprecision(16) << data.correlation_energy
       << " outputs=" << base << ".{scf,angular,properties,opt,timers,conditions}.tex, "
       << base << ".{energy,timers,certification}.csv and " << base << "_mp2_report.txt" << endl;
  return data.completed && outputs;
}

bool MPPT::LastRunCompleted() const { return impl->last.completed; }
bool MPPT::LastRunCertified() const { return impl->last.certified; }
const char* MPPT::LastStatus() const { return impl->last.status.c_str(); }
const char* MPPT::LastRoute() const { return impl->last.route.c_str(); }

MP2Diagnostics MPPT::LastDiagnostics() const
{
  const RunData& d=impl->last;
  MP2Diagnostics m;
  m.completed=d.completed;m.certified=d.certified;m.energy=d.mp2_energy;m.correlation=d.correlation_energy;
  m.status=d.status;m.stability=d.stability_status;m.reference_used=d.reference_used;
  m.min_denominator=m.max_amplitude=m.spin_contamination=m.sector_sum_error=-1.0;m.below_warning=m.zero=0;
  for (map<string,DenominatorRow>::const_iterator it=d.denominators.begin();it!=d.denominators.end();++it)
  {
    if (it->second.count_total==0) continue;
    if (m.min_denominator<0.0 || it->second.minimum_absolute<m.min_denominator) m.min_denominator=it->second.minimum_absolute;
    m.max_amplitude=max(m.max_amplitude,it->second.maximum_amplitude);
    m.below_warning+=it->second.count_below_warning;m.zero+=it->second.count_zero;
  }
  for (size_t i=0;i<d.spins.size();i++)
    m.spin_contamination=fmax(m.spin_contamination,fabs(d.spins[i].contamination)); // fmax skips the NaN of a species that was not evaluated
  m.audit_pass=true;
  for (size_t i=0;i<d.audit.size();i++)
  { m.sector_sum_error=fmax(m.sector_sum_error,fabs(d.audit[i].sector_sum_error));m.audit_pass=m.audit_pass&&d.audit[i].pass; }
  return m;
}

void MPPT::WriteCheckpoint(ostream& out) const
{
  out << setprecision(17) << "MP2_CONFIG " << (configuration.enabled?1:0) << ' '
      << (configuration.frozen_core?"FROZEN_CORE":"ALL_ELECTRONS") << ' '
      << (configuration.run_as_diagnostic?1:0) << ' '
      << (configuration.electronic_contact?1:0) << ' ' << (configuration.protonic_contact?1:0) << ' '
      << configuration.denominator_zero << ' ' << configuration.denominator_warning << ' '
      << configuration.amplitude_warning << ' ' << configuration.amplitude_nonperturbative << ' '
      << configuration.amplitude_export_threshold << ' '
      << configuration.sector_sum_tolerance << ' ' << configuration.counting_tolerance << ' '
      << configuration.spin_tolerance << ' ' << configuration.contact_tolerance << ' '
      << configuration.memory_limit_mb << ' '
      << configuration.maximum_export_rows << "\n";
}

bool MPPT::ReadCheckpoint(istream& in,string *error)
{
  string tag,core; int enabled=0,diagnostic=0,ec=0,pc=0;
  if (!(in>>tag>>enabled>>core>>diagnostic>>ec>>pc
        >>configuration.denominator_zero>>configuration.denominator_warning
        >>configuration.amplitude_warning>>configuration.amplitude_nonperturbative
        >>configuration.amplitude_export_threshold
        >>configuration.sector_sum_tolerance>>configuration.counting_tolerance
        >>configuration.spin_tolerance>>configuration.contact_tolerance
        >>configuration.memory_limit_mb
        >>configuration.maximum_export_rows) || tag!="MP2_CONFIG" ||
      (core!="FROZEN_CORE" && core!="ALL_ELECTRONS"))
  { if (error) *error="Invalid MP2_CONFIG checkpoint record"; return false; }
  configuration.enabled=enabled!=0; configuration.frozen_core=core=="FROZEN_CORE";
  configuration.run_as_diagnostic=true; configuration.electronic_contact=ec!=0;
  configuration.protonic_contact=pc!=0;
  if (!isfinite(configuration.denominator_zero) ||
      !isfinite(configuration.denominator_warning) ||
      !isfinite(configuration.amplitude_warning) ||
      !isfinite(configuration.amplitude_nonperturbative) ||
      !isfinite(configuration.amplitude_export_threshold) ||
      !isfinite(configuration.sector_sum_tolerance) ||
      !isfinite(configuration.counting_tolerance) ||
      !isfinite(configuration.spin_tolerance) ||
      !isfinite(configuration.contact_tolerance) ||
      !isfinite(configuration.memory_limit_mb) ||
      configuration.denominator_zero<=0.0 ||
      configuration.denominator_warning<=configuration.denominator_zero ||
      configuration.amplitude_warning<=0.0 ||
      configuration.amplitude_nonperturbative<=configuration.amplitude_warning ||
      configuration.amplitude_export_threshold<0.0 ||
      configuration.sector_sum_tolerance<=0.0 || configuration.counting_tolerance<=0.0 ||
      configuration.spin_tolerance<=0.0 || configuration.contact_tolerance<=0.0 ||
      configuration.memory_limit_mb<=0.0 || configuration.maximum_export_rows<=0)
  { if (error) *error="Invalid numeric value in MP2_CONFIG checkpoint record"; return false; }
  return true;
}

bool SpeciesAOERI(Species *sp,vector<double>& eri,string& error)
{
  if (!sp || !sp->basis) { error="species without basis"; return false; }
  const size_t n=size_t(sp->basis->nco);
  // shortcut: dense n^4 tensor, fine for active-space proton bases; switch to blocked storage above the cap.
  if (n>96) { error="AO basis of "+to_string(n)+" functions exceeds the dense ERI limit (96)"; return false; }
  vector<ShellRef> a=FlattenShells(sp->basis);
  vector<pair<int,int> > shells;
  for (size_t i=0;i<a.size();i++)
    shells.push_back(make_pair(a[i].offset,a[i].shell?a[i].shell->AOCount():0));
  if (!AOShellsCoverBasis(shells,int(n),error)) return false;
  const double charge=sp->CoulombFactor(sp);
  eri.assign(n*n*n*n,0.0);
  Integrator integrator;
  integrator.SetInteraction(&GammaCoulomb);
  unique_ptr<IntegralBlock> block(new IntegralBlock);
  bool skip[2];
  for (size_t sa=0;sa<a.size();sa++) for (size_t sb=0;sb<a.size();sb++)
    for (size_t sc=0;sc<a.size();sc++) for (size_t sd=0;sd<a.size();sd++)
    {
      integrator.Interaction(a[sa].r,a[sb].r,a[sc].r,a[sd].r,
                             a[sa].shell,a[sb].shell,a[sc].shell,a[sd].shell,
                             block->v,TOLNUM,skip,0,0,0);
      for (int i=0;i<a[sa].shell->AOCount();i++) for (int j=0;j<a[sb].shell->AOCount();j++)
        for (int k=0;k<a[sc].shell->AOCount();k++) for (int l=0;l<a[sd].shell->AOCount();l++)
          eri[((size_t(a[sa].offset+i)*n+a[sb].offset+j)*n+a[sc].offset+k)*n+a[sd].offset+l]=
            charge*SphericalERI(*block,a[sa],a[sb],a[sc],a[sd],i,j,k,l);
    }
  return true;
}

double SpinSquaredOf(Species *sp) { return SpinSquared(sp); }
