/*
This file is part of Agave software.
*/
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <ostream>
#include <sstream>
#include <tuple>

#include <PropagatorFock.h>
#include <SpinCSF.h>

using namespace std;

namespace {

string Ket(const SpinDeterminant& d,int norb)
{
  string k="|";
  for (int p=0;p<norb;p++) k+=string((d.alpha>>p)&1u?"\xE2\x86\x91":"0")+((d.beta>>p)&1u?"\xE2\x86\x93":"0");
  return k+"\xE2\x9F\xA9";
}

// Sign of the permutation from SpinCSF's order (all alpha creators, then all beta) to the
// interleaved order of the ket (1a,1b,2a,2b,...): one inversion per beta orbital below an alpha one.
int InterleavedSign(const SpinDeterminant& d,int norb)
{
  int inversions=0;
  for (int q=0;q<norb;q++) if ((d.beta>>q)&1u)
    for (int a=q+1;a<norb;a++) inversions+=(d.alpha>>a)&1u;
  return inversions%2 ? -1 : 1;
}

// C(n,k) capped so it cannot overflow.
double Choose(int n,int k)
{
  if (k<0 || k>n) return 0.0;
  double c=1.0;
  for (int i=1;i<=k;i++) c=c*(n-k+i)/i;
  return c;
}

}

void WritePropagatorFock(ostream& out,const PropagatorSettings& p,const PropagatorPlan& plan)
{
  const int norb=plan.proton_orbitals, np=p.Int("INITIAL_PARTICLES"), cap=p.Int("FOCK_MAX_DETERMINANTS");
  const string process=p.Text("PROCESS");
  out << "n_protons,n_alpha,n_beta,two_ms,multiplet,two_s,csf,ket,coefficient,status\n" << setprecision(12);
  for (int n=max(0,np-1);n<=np+1;n++)
  {
    if (process=="ADDITION" && n<np) continue;
    if (process=="REMOVAL" && n>np) continue;
    for (int na=min(n,norb);na>=0;na--)     // all-alpha first, all-beta last
    {
      const int nb=n-na;
      if (nb<0 || nb>norb) continue;
      const string head=to_string(n)+","+to_string(na)+","+to_string(nb)+","+to_string(na-nb)+",";
      if (norb>SpinCSF::MaxOrbitals || Choose(norb,na)*Choose(norb,nb)>cap)
      { out << head << ",,,,," << (norb>SpinCSF::MaxOrbitals?"TOO_MANY_ORBITALS":"OVER_FOCK_MAX_DETERMINANTS") << "\n"; continue; }
      vector<SpinDeterminant> dets; vector<SpinFunction> csfs; string error;
      if (!SpinCSF::Build(norb,na,nb,1.0e-9,dets,csfs,error))
      { out << head << ",,,,," << "FAILED\n"; continue; }
      if (csfs.empty()) { out << head << ",,,,," << "EMPTY\n"; continue; }
      for (size_t c=0;c<csfs.size();c++)
        for (size_t i=0;i<csfs[c].det.size();i++)
          if (fabs(csfs[c].coef[i])>1.0e-14)
          out << head << SpinCSF::MultipletName(csfs[c].two_s) << "," << csfs[c].two_s << "," << c << ","
              << Ket(dets[csfs[c].det[i]],norb) << ","
              << InterleavedSign(dets[csfs[c].det[i]],norb)*csfs[c].coef[i] << ",OK\n";
    }
  }
}

void WritePropagatorRoutes(ostream& out,const PropagatorPlan& plan)
{
  out << "route,initial_state,process,particle_spin,initial_n_alpha,initial_n_beta,initial_two_s,initial_two_ms,"
         "final_n_alpha,final_n_beta,final_two_s,final_two_ms,selected,equivalent_route,status\n";
  for (size_t i=0;i<plan.routes.size();i++)
  {
    const RouteDefinition& r=plan.routes[i];
    const StateDefinition* s=0;
    for (size_t j=0;j<plan.states.size();j++) if (plan.states[j].id==r.initial_state) s=&plan.states[j];
    if (!s) { out << r.id << "," << r.initial_state << "," << r.process << "," << r.spin << ",,,,,,,,,0," << r.equivalent_route << ",UNKNOWN_INITIAL_STATE\n"; continue; }
    const string head=r.id+","+r.initial_state+","+r.process+","+r.spin+","+to_string(s->nalpha)+","+
                      to_string(s->nbeta)+","+to_string(s->two_s)+","+to_string(s->two_ms)+",";
    const bool blocked=r.status.compare(0,7,"BLOCKED")==0;
    if (blocked) { out << head << ",,,,0," << r.equivalent_route << "," << r.status << "\n"; continue; }
    const int fms=r.final_nalpha-r.final_nbeta;
    vector<SpinDeterminant> dets; vector<SpinFunction> csfs; string error;
    if (plan.proton_orbitals>SpinCSF::MaxOrbitals)
    { out << head << ",,,,0," << r.equivalent_route << ",TOO_MANY_ORBITALS\n"; continue; }
    if (!SpinCSF::Build(plan.proton_orbitals,r.final_nalpha,r.final_nbeta,1.0e-9,dets,csfs,error))
    { out << head << ",,,,0," << r.equivalent_route << ",FAILED\n"; continue; }
    for (int d=-1;d<=1;d+=2)    // S_f = S_i +- 1/2
    {
      const int fs=s->two_s+d;
      if (fs<0 || fs<abs(fms) || !SpinCSF::HasMultiplet(csfs,fs)) continue;
      const bool picked=r.status=="READY" && find(r.final_two_s.begin(),r.final_two_s.end(),fs)!=r.final_two_s.end();
      out << head << r.final_nalpha << "," << r.final_nbeta << "," << fs << "," << fms << "," << (picked?1:0) << ","
          << r.equivalent_route << "," << (picked?"READY":(r.status=="READY"?"NOT_SELECTED":r.status)) << "\n";
    }
  }
}

vector<FockKet> FockColumn(int norb,int n,int max_determinants)
{
  vector<FockKet> column;
  for (int na=min(n,norb);na>=0;na--)
  {
    FockKet k; k.nalpha=na; k.nbeta=n-na;
    if (k.nbeta>norb) continue;
    k.determinants=Choose(norb,na)*Choose(norb,k.nbeta);
    vector<SpinDeterminant> dets; vector<SpinFunction> csfs; string error;
    if (norb>SpinCSF::MaxOrbitals || k.determinants>max_determinants || !SpinCSF::Build(norb,na,k.nbeta,1.0e-9,dets,csfs,error))
    {
      for (int s=abs(na-k.nbeta);s<=n;s+=2) k.two_s.push_back(s);   // not expanded: every S the sector can hold
      column.push_back(k); continue;
    }
    for (size_t d=0;d<dets.size();d++)
    {
      set<int> spins;
      for (size_t c=0;c<csfs.size();c++)
        for (size_t i=0;i<csfs[c].det.size();i++)
          if (csfs[c].det[i]==d && fabs(csfs[c].coef[i])>1.0e-14) spins.insert(csfs[c].two_s);
      k.alpha=dets[d].alpha; k.beta=dets[d].beta; k.ket=Ket(dets[d],norb);
      k.two_s.assign(spins.begin(),spins.end());
      column.push_back(k);
    }
  }
  return column;
}

string FockExpansion(int norb,int nalpha,int nbeta,int two_s)
{
  vector<SpinDeterminant> dets; vector<SpinFunction> csfs; string error;
  if (norb>SpinCSF::MaxOrbitals || !SpinCSF::Build(norb,nalpha,nbeta,1.0e-9,dets,csfs,error)) return "";
  ostringstream out; out << fixed << setprecision(6) << showpos;
  for (size_t c=0;c<csfs.size();c++)
  {
    if (csfs[c].two_s!=two_s) continue;
    if (out.tellp()>0) out << "\n";   // a blank line between CSFs
    for (size_t i=0;i<csfs[c].det.size();i++)
      if (fabs(csfs[c].coef[i])>1.0e-14)
        out << Ket(dets[csfs[c].det[i]],norb) << "  " << InterleavedSign(dets[csfs[c].det[i]],norb)*csfs[c].coef[i] << "\n";
  }
  return out.str();
}

bool FockRoute::operator<(const FockRoute& o) const
{
  return tie(two_s,two_ms,process,spin)<tie(o.two_s,o.two_ms,o.process,o.spin);
}

FockRoute FockKey(const PropagatorPlan& plan,const RouteDefinition& route)
{
  FockRoute k; k.two_s=k.two_ms=-1; k.process=route.process; k.spin=route.spin;
  for (size_t i=0;i<plan.states.size();i++)
    if (plan.states[i].id==route.initial_state) { k.two_s=plan.states[i].two_s; k.two_ms=plan.states[i].two_ms; }
  return k;
}

namespace {

// The settings with every multiplet that fits and no route filter: what the selector offers.
bool Offer(PropagatorSettings& p,PropagatorPlan& all,string& error)
{
  p.routes.clear();
  p.values["INITIAL_MS_COMPONENTS"]="ALL"; p.values["PARTICLE_SPIN"]="BOTH";
  p.values["FINAL_MULTIPLETS"]="AUTO"; p.values["ROUTE_MODE"]="AUTO";
  string fit;
  for (int two_s=0;two_s<4;two_s++)   // the multiplets INITIAL_MULTIPLETS can name
  {
    p.values["INITIAL_MULTIPLETS"]=SpinCSF::MultipletName(two_s);
    if (BuildPropagatorPlan(p,all,error)) fit+=(fit.empty()?"":" ")+SpinCSF::MultipletName(two_s);
  }
  if (fit.empty()) return false;   // error: why the last one did not fit
  p.values["INITIAL_MULTIPLETS"]=fit;
  return BuildPropagatorPlan(p,all,error);
}

}

bool ReadFockSelection(const PropagatorSettings& settings,PropagatorPlan& all,PropagatorPlan& now,
                       FockSelection& chosen,string& error)
{
  chosen.clear(); all=now=PropagatorPlan(); error.clear();
  if (!settings.Flag("ENABLE")) { error="PROPAGATOR: ENABLE is NO"; return false; }
  PropagatorSettings offer=settings;
  if (!Offer(offer,all,error)) return false;
  error.clear();
  if (!BuildPropagatorPlan(settings,now,error)) { now=PropagatorPlan(); return true; }
  for (size_t i=0;i<now.routes.size();i++)
    if (now.routes[i].status=="READY")
      chosen[FockKey(now,now.routes[i])].insert(now.routes[i].final_two_s.begin(),now.routes[i].final_two_s.end());
  return true;
}

bool WriteFockSelection(PropagatorSettings& settings,const FockSelection& chosen,string& error)
{
  PropagatorSettings p=settings; PropagatorPlan all;
  if (!p.Flag("ENABLE")) { error="PROPAGATOR: ENABLE is NO"; return false; }
  if (!Offer(p,all,error)) return false;
  set<int> used;   // multiplets with a route that runs; none: all stay, every route off
  for (FockSelection::const_iterator it=chosen.begin();it!=chosen.end();++it) if (!it->second.empty()) used.insert(it->first.two_s);
  string list;
  for (size_t i=0;i<all.states.size();i++)
    if (used.count(all.states[i].two_s) && all.states[i].two_ms==all.states[i].two_s)   // once per multiplet
      list+=(list.empty()?"":" ")+SpinCSF::MultipletName(all.states[i].two_s);
  if (!list.empty()) { p.values["INITIAL_MULTIPLETS"]=list; if (!BuildPropagatorPlan(p,all,error)) return false; }
  for (size_t i=0;i<all.routes.size();i++)
  {
    RouteDefinition r=all.routes[i];
    if (r.status!="READY") continue;
    const FockSelection::const_iterator it=chosen.find(FockKey(all,r));
    vector<int> keep;
    for (size_t k=0;k<r.final_two_s.size();k++) if (it!=chosen.end() && it->second.count(r.final_two_s[k])) keep.push_back(r.final_two_s[k]);
    if (keep.size()==r.final_two_s.size()) continue;   // what AUTO already does
    for (size_t k=0;k<keep.size();k++)
      if (SpinCSF::MultipletFromName(SpinCSF::MultipletName(keep[k]))<0)   // FINAL_MULTIPLET names up to QUARTET
      { error="PROPAGATOR_ROUTE "+r.id+": FINAL_MULTIPLET cannot name "+SpinCSF::MultipletName(keep[k])+"; keep every exit of this route or drop that one"; return false; }
    r.enabled=!keep.empty(); r.final_two_s=keep;
    p.routes.push_back(r);
  }
  settings=p; error.clear();
  return true;
}
