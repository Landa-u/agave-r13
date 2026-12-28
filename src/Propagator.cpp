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
#include <cctype>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>

#include <Propagator.h>
#include <SpinCSF.h>

using namespace std;

bool RouteDefinition::operator==(const RouteDefinition& o) const
{
  return id==o.id && initial_state==o.initial_state && process==o.process &&
         spin==o.spin && final_two_s==o.final_two_s && enabled==o.enabled;
}

const vector<PropagatorKeyword>& PropagatorKeywords()
{
  typedef KeywordType T;
  static const vector<PropagatorKeyword> k = {
    {"ENABLE",T::Bool,"","NO","","",
     "Builds the proton propagator plan: initial states, raw routes and spin analysis."},
    {"SPECIES",T::Enum,"PROTON","PROTON","","",
     "Particle created or annihilated by the propagator."},
    {"PROCESS",T::Enum,"ADDITION REMOVAL BOTH","ADDITION","","",
     "ADDITION uses b+ (N_p -> N_p+1); REMOVAL uses b (N_p -> N_p-1)."},
    {"METHOD",T::Enum,"EXACT_LEHMANN_ACTIVE_SPACE PROPAGATOR_PP2","EXACT_LEHMANN_ACTIVE_SPACE","","",
     "Propagator engine; exact Lehmann in an active space or second-order PP2."},
    {"REFERENCE_METHOD",T::Enum,"HF ADFT","HF","","",
     "Mean-field reference providing the common orbital space."},
    {"ROUTE_MODE",T::Enum,"AUTO MANUAL","AUTO","","MANUAL requires at least one PROPAGATOR_ROUTE",
     "AUTO generates every (state, process, spin) route; MANUAL uses PROPAGATOR_ROUTE blocks only."},
    {"INITIAL_STATE_SOURCE",T::Enum,"MULTIPLET CHECKPOINT STATE_FILE","MULTIPLET","",
     "only MULTIPLET is available in this build",
     "Origin of the initial N_p states."},
    {"MOLECULE",T::Text,"","MOL","","",
     "Label used to build state identifiers, e.g. H2O_S0_M0."},
    {"INITIAL_PARTICLES",T::Count,"","UNSET","particles","required when ENABLE YES",
     "N_p of the initial states (number of quantum protons)."},
    {"INITIAL_MULTIPLETS",T::EnumList,"SINGLET DOUBLET TRIPLET QUARTET","SINGLET TRIPLET","",
     "parity of 2S must match INITIAL_PARTICLES and 2S <= N_p",
     "Spin multiplets of the initial states, in identifier order."},
    {"INITIAL_MS_COMPONENTS",T::Enum,"ALL MAXIMUM USER_DEFINED","ALL","",
     "USER_DEFINED is not available in this build",
     "ALL builds every M_S component (no 2S+1 factor later); MAXIMUM only M_S=S."},
    {"PARTICLE_SPIN",T::Enum,"ALPHA BETA BOTH","BOTH","","",
     "Spin of the created or annihilated proton."},
    {"FINAL_MULTIPLETS",T::EnumList,"AUTO SINGLET DOUBLET TRIPLET QUARTET","AUTO","",
     "AUTO cannot be combined with explicit multiplets",
     "Final multiplets kept after the S_f = S_i +- 1/2 selection rule."},
    {"SPIN_ADAPTATION",T::Enum,"CSF S2_DIAGONALIZE NONE","CSF","","",
     "Spin adaptation of the CI spaces; NONE cannot produce certified states."},
    {"SPIN_CONTAMINATION_MAX",T::PositiveReal,"","1.0E-6","","",
     "Maximum |<S^2> - S(S+1)| accepted for a spin-pure state."},
    {"CI_LEVEL",T::Enum,"PROTON_CI MC_CASCI MC_CASSCF","PROTON_CI","",
     "MC_CASSCF is not operational",
     "PROTON_CI: one electronic determinant; MC_CASCI: fixed orbitals; MC_CASSCF: future."},
    {"ACTIVE_ELECTRON_ORBITALS",T::AutoPositiveCount,"","AUTO","orbitals","",
     "Active electronic orbitals of the multicomponent CI."},
    {"ACTIVE_PROTON_ORBITALS",T::AutoPositiveCount,"","AUTO","orbitals",
     "must hold every initial and final sector; AUTO = INITIAL_PARTICLES+1",
     "Active protonic orbitals shared by N_p and N_p+-1."},
    {"NROOTS_INITIAL",T::PositiveCount,"","8","roots","","Roots of the N_p sector."},
    {"NROOTS_FINAL",T::PositiveCount,"","32","roots","","Roots of each N_p+-1 sector."},
    {"EIGENSOLVER",T::Enum,"FULL DAVIDSON LANCZOS","DAVIDSON","","",
     "Diagonalizer of the CI sectors."},
    {"ROOT_ENERGY_WINDOW",T::PositiveReal,"","2.0","eV","",
     "Energy window above the lowest root kept per sector."},
    {"ORBITAL_POLICY",T::Enum,"COMMON BIORTHOGONAL","COMMON","","",
     "COMMON orbitals for N_p and N_p+-1, or explicit biorthogonal transformation."},
    {"ORBITAL_SOURCE",T::Enum,"CHECKPOINT SCF","CHECKPOINT","","",
     "Origin of the common orbital space."},
    {"OMEGA_MIN",T::Real,"","-20.0","eV","OMEGA_MIN < OMEGA_MAX","Lower limit of the plotted frequency grid."},
    {"OMEGA_MAX",T::Real,"","20.0","eV","OMEGA_MIN < OMEGA_MAX","Upper limit of the plotted frequency grid."},
    {"OMEGA_POINTS",T::PositiveCount,"","4001","points",">= 2","Points of the frequency grid."},
    {"ETA",T::PositiveReal,"","0.02","eV","",
     "Broadening of the plotted spectrum; must not move certified poles."},
    {"POLE_SOLVER",T::Enum,"DIRECT DYSON_ROOT","DIRECT","",
     "DYSON_ROOT requires METHOD PROPAGATOR_PP2",
     "DIRECT reads poles from sector energies; DYSON_ROOT solves det[w-e-Sigma(w)]=0."},
    {"POLE_TOL",T::PositiveReal,"","1.0E-8","Hartree","","Convergence of pole positions."},
    {"RESIDUE_CUTOFF",T::NonNegativeReal,"","1.0E-6","","","Smallest residue Z reported."},
    {"METRIC_THRESHOLD",T::PositiveReal,"","1.0E-8","","",
     "Smallest proton metric eigenvalue kept by canonical orthogonalization; dropped directions give Warning."},
    {"HERMITICITY_TOL",T::PositiveReal,"","1.0E-12","Hartree","","Maximum asymmetry of H, S^2 and residue matrices."},
    {"SUM_RULE_ABS_TOL",T::PositiveReal,"","1.0E-10","","","Absolute tolerance of the spectral sum rules."},
    {"SUM_RULE_REL_TOL",T::PositiveReal,"","1.0E-8","","","Relative tolerance of the spectral sum rules."},
    {"SELF_ENERGY_CHANNELS",T::EnumList,"PP PE","PP PE","","","Second-order self-energy channels."},
    {"STORE_SELF_ENERGY",T::Bool,"","YES","","","Store Sigma(w)."},
    {"STORE_DYSON_ORBITALS",T::Bool,"","YES","","","Store protonic Dyson orbitals."},
    {"STORE_TRANSITION_DENSITY",T::Bool,"","YES","","","Store transition densities."},
    {"STORE_CI_VECTORS",T::Bool,"","YES","","","Store CI vectors."},
    {"OUTPUT_UNITS",T::EnumList,"EV KCAL_MOL HARTREE","EV KCAL_MOL HARTREE","","","Units of reported energies."},
    {"PRINT_ROUTE_TABLE",T::Bool,"","YES","","","Print initial states and raw routes."},
    {"PRINT_POLE_TABLE",T::Bool,"","YES","","","Print the pole table."},
    {"PRINT_SPECTRA",T::Bool,"","YES","","","Print spectra."},
    {"PRINT_SPIN_ANALYSIS",T::Bool,"","YES","","","Print CSF/S^2 analysis of every sector."},
    {"ETA_SCAN",T::Bool,"","NO","","",
     "Check at ETA/4, ETA and 4*ETA that the broadened lines peak on the certified poles (propagator_eta.csv)."},
    {"ETA_SHIFT_TOL",T::PositiveReal,"","1.0E-4","eV","","Largest allowed peak shift of an isolated pole in the ETA scan."},
    {"ACTIVE_SPACE_SCAN",T::Bool,"","NO","","",
     "Repeat the calculation with up to 3 fewer proton orbitals and report the pole shifts (propagator_active_space.csv)."},
    {"ACTIVE_SPACE_SHIFT_TOL",T::PositiveReal,"","1.0E-3","eV","",
     "Largest pole shift between the last two active-space sizes for the space to count as converged."},
    {"FOCK_MAX_DETERMINANTS",T::PositiveCount,"","20000","determinants","",
     "Sectors with more determinants are listed in propagator_fock.csv without expansion."}
  };
  return k;
}

const vector<PropagatorKeyword>& PropagatorRouteKeywords()
{
  typedef KeywordType T;
  // An empty default marks a required keyword.
  static const vector<PropagatorKeyword> k = {
    {"ID",T::Text,"","","","unique","Route identifier."},
    {"INITIAL_STATE",T::Text,"","","","must name a generated initial state","Initial state identifier."},
    {"PROCESS",T::Enum,"ADDITION REMOVAL","","","allowed by PROPAGATOR PROCESS","Route process."},
    {"PARTICLE_SPIN",T::Enum,"ALPHA BETA","","","allowed by PROPAGATOR PARTICLE_SPIN","Spin of the proton."},
    {"FINAL_MULTIPLET",T::EnumList,"AUTO SINGLET DOUBLET TRIPLET QUARTET","AUTO","",
     "must obey S_f = S_i +- 1/2 and S_f >= |M_f|","Final multiplets of the route."},
    {"ENABLE",T::Bool,"","YES","","cannot enable a blocked route","Route enabled."}
  };
  return k;
}

namespace {

string Upper(string s)
{
  for (size_t i=0;i<s.size();i++) s[i]=char(toupper((unsigned char)s[i]));
  return s;
}

const PropagatorKeyword* Find(const vector<PropagatorKeyword>& reg,const string& key)
{
  for (size_t i=0;i<reg.size();i++) if (key==reg[i].name) return &reg[i];
  return 0;
}

vector<string> Split(const string& s)
{
  istringstream is(s); vector<string> t; string w;
  while (is >> w) t.push_back(w);
  return t;
}

bool Contains(const string& list,const string& word)
{
  const vector<string> w=Split(list);
  for (size_t i=0;i<w.size();i++) if (w[i]==word) return true;
  return false;
}

// Shortest decimal text that reads back as the same double.
string RealText(double v)
{
  char buffer[64];
  for (int p=1;p<=17;p++)
  {
    snprintf(buffer,sizeof(buffer),"%.*g",p,v);
    if (strtod(buffer,0)==v) break;
  }
  return buffer;
}

bool Canonical(const char* block,const PropagatorKeyword& k,const vector<string>& tokens,
               string& value,string& error)
{
  const string where=string(block)+" keyword "+k.name;
  if (tokens.empty()) { error=where+" requires a value"; return false; }
  if (k.type!=KeywordType::EnumList && tokens.size()!=1)
  { error=where+" takes exactly one value"; return false; }
  const string& t=tokens[0];
  const string u=Upper(t);
  switch (k.type)
  {
    case KeywordType::Bool:
      if (u=="YES" || u=="ON" || u=="TRUE") { value="YES"; return true; }
      if (u=="NO" || u=="OFF" || u=="FALSE") { value="NO"; return true; }
      error=where+" expects YES or NO, got '"+t+"'"; return false;
    case KeywordType::Enum:
      if (Contains(k.allowed,u)) { value=u; return true; }
      error=where+" expects one of ["+k.allowed+"], got '"+t+"'"; return false;
    case KeywordType::EnumList:
    {
      set<string> seen; value.clear();
      for (size_t i=0;i<tokens.size();i++)
      {
        const string w=Upper(tokens[i]);
        if (!Contains(k.allowed,w))
        { error=where+" expects values in ["+k.allowed+"], got '"+tokens[i]+"'"; return false; }
        if (!seen.insert(w).second) { error=where+" repeats '"+w+"'"; return false; }
        value+=(i?" ":"")+w;
      }
      if (seen.count("AUTO") && tokens.size()>1)
      { error=where+": AUTO cannot be combined with explicit values"; return false; }
      return true;
    }
    case KeywordType::Text:
      for (size_t i=0;i<t.size();i++)
        if (!isalnum((unsigned char)t[i]) && string("_+-./").find(t[i])==string::npos)
        { error=where+" accepts only letters, digits and _+-./, got '"+t+"'"; return false; }
      value=t; return true;
    case KeywordType::Count:
    case KeywordType::PositiveCount:
    case KeywordType::AutoPositiveCount:
    {
      if (k.type==KeywordType::AutoPositiveCount && u=="AUTO") { value=u; return true; }
      char* end=0; errno=0;
      const long n=strtol(t.c_str(),&end,10);
      const long low=(k.type==KeywordType::Count)?0:1;
      if (t.empty() || *end || errno || n<low || n>INT_MAX)
      {
        error=where+" expects an integer >= "+(low?string("1"):string("0"))+
              (k.type==KeywordType::AutoPositiveCount?" or AUTO":"")+", got '"+t+"'";
        return false;
      }
      value=to_string(n); return true;
    }
    default:
    {
      char* end=0; errno=0;
      const double v=strtod(t.c_str(),&end);
      const bool ok=!t.empty() && !*end && !errno && std::isfinite(v) &&
        (k.type!=KeywordType::PositiveReal || v>0.0) &&
        (k.type!=KeywordType::NonNegativeReal || v>=0.0);
      if (!ok)
      {
        const char* what=(k.type==KeywordType::PositiveReal)?"a positive real":
                         (k.type==KeywordType::NonNegativeReal)?"a non-negative real":"a real";
        error=where+" expects "+what+(k.unit[0]?string(" (")+k.unit+")":string())+
              ", got '"+t+"'";
        return false;
      }
      value=RealText(v); return true;
    }
  }
}

string StripComment(const string& line)
{
  const size_t p=line.find('#');
  return p==string::npos?line:line.substr(0,p);
}

string HalfText(int twice)
{
  if (twice%2==0) return to_string(twice/2);
  return to_string(twice)+"/2";
}

string Sector(int na,int nb)
{
  return to_string(na)+"a"+to_string(nb)+"b";
}

string MultipletList(const vector<int>& two_s)
{
  if (two_s.empty()) return "AUTO";
  string s;
  for (size_t i=0;i<two_s.size();i++) s+=(i?" ":"")+SpinCSF::MultipletName(two_s[i]);
  return s;
}

} // namespace

PropagatorSettings::PropagatorSettings()
{
  const vector<PropagatorKeyword>& reg=PropagatorKeywords();
  for (size_t i=0;i<reg.size();i++)
  {
    string value=reg[i].default_value, error;
    if (value!="UNSET") Canonical("PROPAGATOR",reg[i],Split(reg[i].default_value),value,error);
    values[reg[i].name]=value;
  }
}

const string& PropagatorSettings::Text(const string& key) const { return values.at(key); }
double PropagatorSettings::Real(const string& key) const { return strtod(Text(key).c_str(),0); }
int PropagatorSettings::Int(const string& key) const { return atoi(Text(key).c_str()); }
bool PropagatorSettings::Flag(const string& key) const { return Text(key)=="YES"; }
vector<string> PropagatorSettings::List(const string& key) const { return Split(Text(key)); }

bool PropagatorSettings::Set(const string& key,const vector<string>& tokens,string& error)
{
  const PropagatorKeyword* k=Find(PropagatorKeywords(),Upper(key));
  if (!k) { error="PROPAGATOR: unknown keyword ["+key+"]"; return false; }
  string value;
  if (!Canonical("PROPAGATOR",*k,tokens,value,error)) return false;
  values[k->name]=value;
  return true;
}

bool ReadPropagatorBlock(const string& name,istream& in,PropagatorSettings& settings,
                         string& error)
{
  const bool route=(name=="PROPAGATOR_ROUTE");
  if (!route && name!="PROPAGATOR") { error="unknown block ["+name+"]"; return false; }
  string open,rest;
  if (!(in >> open) || open!="{") { error=name+" must be followed by '{'"; return false; }
  getline(in,rest);
  if (!Split(StripComment(rest)).empty())
  { error=name+": keywords must start on the line after '{'"; return false; }
  if (!route && settings.block_read) { error="PROPAGATOR block appears more than once"; return false; }

  const vector<PropagatorKeyword>& reg=route?PropagatorRouteKeywords():PropagatorKeywords();
  map<string,string> given;
  bool closed=false;
  string line;
  while (getline(in,line))
  {
    const vector<string> t=Split(StripComment(line));
    if (t.empty()) continue;
    if (t[0]=="}")
    {
      if (t.size()>1) { error=name+": '}' must be alone on its line"; return false; }
      closed=true; break;
    }
    const string key=Upper(t[0]);
    const PropagatorKeyword* k=Find(reg,key);
    if (!k) { error=name+": unknown keyword ["+t[0]+"]"; return false; }
    if (given.count(key)) { error=name+": keyword "+key+" appears more than once"; return false; }
    string value;
    if (!Canonical(name.c_str(),*k,vector<string>(t.begin()+1,t.end()),value,error)) return false;
    given[key]=value;
  }
  if (!closed) { error=name+" block is not closed with '}'"; return false; }

  if (!route)
  {
    for (map<string,string>::const_iterator it=given.begin();it!=given.end();++it)
      settings.values[it->first]=it->second;
    settings.block_read=true;
    return true;
  }
  for (size_t i=0;i<reg.size();i++)
    if (!given.count(reg[i].name))
    {
      if (!reg[i].default_value[0])
      { error="PROPAGATOR_ROUTE: required keyword "+string(reg[i].name)+" is missing"; return false; }
      given[reg[i].name]=reg[i].default_value;
    }
  RouteDefinition r;
  r.id=given["ID"]; r.initial_state=given["INITIAL_STATE"];
  r.process=given["PROCESS"]; r.spin=given["PARTICLE_SPIN"];
  r.enabled=(given["ENABLE"]=="YES");
  const vector<string> finals=Split(given["FINAL_MULTIPLET"]);
  if (finals.size()!=1 || finals[0]!="AUTO")
    for (size_t i=0;i<finals.size();i++) r.final_two_s.push_back(SpinCSF::MultipletFromName(finals[i]));
  for (size_t i=0;i<settings.routes.size();i++)
    if (settings.routes[i].id==r.id) { error="PROPAGATOR_ROUTE: duplicated ID "+r.id; return false; }
  settings.routes.push_back(r);
  return true;
}

bool ParsePropagatorInput(istream& in,PropagatorSettings& settings,string& error)
{
  string token;
  while (in >> token)
  {
    if (token[0]=='#') { string skip; getline(in,skip); continue; }
    if (!ReadPropagatorBlock(Upper(token),in,settings,error)) return false;
  }
  return true;
}

void WritePropagatorInput(ostream& out,const PropagatorSettings& settings)
{
  const vector<PropagatorKeyword>& reg=PropagatorKeywords();
  out << "PROPAGATOR {\n";
  for (size_t i=0;i<reg.size();i++)
  {
    const string& v=settings.Text(reg[i].name);
    if (v=="UNSET") continue;   // required keyword without value: nothing to write
    out << "  " << left << setw(26) << reg[i].name << v << "\n";
  }
  out << "}\n";
  for (size_t i=0;i<settings.routes.size();i++)
  {
    const RouteDefinition& r=settings.routes[i];
    out << "PROPAGATOR_ROUTE {\n"
        << "  " << setw(26) << "ID" << r.id << "\n"
        << "  " << setw(26) << "INITIAL_STATE" << r.initial_state << "\n"
        << "  " << setw(26) << "PROCESS" << r.process << "\n"
        << "  " << setw(26) << "PARTICLE_SPIN" << r.spin << "\n"
        << "  " << setw(26) << "FINAL_MULTIPLET" << MultipletList(r.final_two_s) << "\n"
        << "  " << setw(26) << "ENABLE" << (r.enabled?"YES":"NO") << "\n"
        << "}\n";
  }
  out << right;
}

string PropagatorFamily(int two_s_initial,int two_s_final)
{
  const char a=SpinCSF::MultipletLetter(two_s_initial), b=SpinCSF::MultipletLetter(two_s_final);
  const string i=a?string(1,a):SpinCSF::MultipletName(two_s_initial);
  const string f=b?string(1,b):SpinCSF::MultipletName(two_s_final);
  return i+"_TO_"+f;
}

namespace {

typedef map<pair<int,int>,vector<SpinFunction> > SectorCache;

bool Sector(int norb,int na,int nb,double tol,SectorCache& cache,
            const vector<SpinFunction>*& csfs,string& error)
{
  const pair<int,int> key(na,nb);
  if (!cache.count(key))
  {
    vector<SpinDeterminant> dets;
    if (!SpinCSF::Build(norb,na,nb,tol,dets,cache[key],error))
    { cache.erase(key); return false; }
  }
  csfs=&cache[key];
  return true;
}

// Fills final sector, allowed multiplets and READY/BLOCKED_* status.
bool Expand(const StateDefinition& s,RouteDefinition& r,int norb,double tol,
            const vector<string>& final_filter,SectorCache& cache,string& error)
{
  const bool add=(r.process=="ADDITION"), alpha=(r.spin=="ALPHA");
  const int delta=add?1:-1;
  r.final_nalpha=s.nalpha+(alpha?delta:0);
  r.final_nbeta=s.nbeta+(alpha?0:delta);
  const int n_sigma=alpha?s.nalpha:s.nbeta;
  r.final_two_s.clear();
  if (!add && n_sigma==0) { r.status="BLOCKED_N_SIGMA_ZERO"; return true; }
  if (add && n_sigma==norb) { r.status="BLOCKED_ACTIVE_SPACE"; return true; }
  const vector<SpinFunction>* csfs=0;
  if (!Sector(norb,r.final_nalpha,r.final_nbeta,tol,cache,csfs,error)) return false;
  const int two_mf=s.two_ms+(alpha?delta:-delta);
  for (int two_sf=s.two_s-1;two_sf<=s.two_s+1;two_sf+=2)
  {
    if (two_sf<abs(two_mf) || !SpinCSF::HasMultiplet(*csfs,two_sf)) continue;
    if (final_filter.size()==1 && final_filter[0]=="AUTO") r.final_two_s.push_back(two_sf);
    else
      for (size_t i=0;i<final_filter.size();i++)
        if (SpinCSF::MultipletFromName(final_filter[i])==two_sf) r.final_two_s.push_back(two_sf);
  }
  r.status=r.final_two_s.empty()?"BLOCKED_BY_SELECTION":"READY";
  return true;
}

} // namespace

bool BuildPropagatorPlan(const PropagatorSettings& p,PropagatorPlan& plan,string& error)
{
  plan=PropagatorPlan();
  if (!p.Flag("ENABLE")) return true;
  error.clear();
  string& e=error;
  if (p.Text("INITIAL_PARTICLES")=="UNSET") e="INITIAL_PARTICLES is required when ENABLE YES";
  else if (p.Text("INITIAL_STATE_SOURCE")!="MULTIPLET")
    e="INITIAL_STATE_SOURCE "+p.Text("INITIAL_STATE_SOURCE")+
      " is not available in this build (no propagator checkpoint states); use MULTIPLET";
  else if (p.Text("INITIAL_MS_COMPONENTS")=="USER_DEFINED")
    e="INITIAL_MS_COMPONENTS USER_DEFINED is not available in this build; use ALL or MAXIMUM";
  else if (p.Text("CI_LEVEL")=="MC_CASSCF")
    e="CI_LEVEL MC_CASSCF is not operational: joint orbital optimization is not certified";
  else if (!(p.Real("OMEGA_MIN")<p.Real("OMEGA_MAX")))
    e="OMEGA_MIN must be smaller than OMEGA_MAX";
  else if (p.Int("OMEGA_POINTS")<2) e="OMEGA_POINTS must be >= 2";
  else if (p.Text("POLE_SOLVER")=="DYSON_ROOT" && p.Text("METHOD")!="PROPAGATOR_PP2")
    e="POLE_SOLVER DYSON_ROOT requires METHOD PROPAGATOR_PP2";
  else if (p.Text("ROUTE_MODE")=="MANUAL" && p.routes.empty())
    e="ROUTE_MODE MANUAL requires at least one PROPAGATOR_ROUTE block";
  if (!e.empty()) { e="PROPAGATOR: "+e; return false; }

  const int np=p.Int("INITIAL_PARTICLES");
  // shortcut: AUTO = N_p+1 orbitals (enough for the high-spin N_p+1 sector); use checkpoint orbitals when phase C reads them.
  const int norb=(p.Text("ACTIVE_PROTON_ORBITALS")=="AUTO")?np+1:p.Int("ACTIVE_PROTON_ORBITALS");
  if (norb>SpinCSF::MaxOrbitals)
  {
    e="PROPAGATOR: ACTIVE_PROTON_ORBITALS="+to_string(norb)+" exceeds the determinant limit "+
      to_string(SpinCSF::MaxOrbitals);
    return false;
  }
  plan.proton_orbitals=norb;
  const double tol=p.Real("SPIN_CONTAMINATION_MAX");
  SectorCache cache;

  const vector<string> mults=p.List("INITIAL_MULTIPLETS");
  for (size_t m=0;m<mults.size();m++)
  {
    const int two_s=SpinCSF::MultipletFromName(mults[m]);
    if (two_s>np || (np-two_s)%2)
    {
      e="PROPAGATOR: INITIAL_MULTIPLETS "+mults[m]+" is incompatible with INITIAL_PARTICLES "+to_string(np);
      return false;
    }
    const int lowest=(p.Text("INITIAL_MS_COMPONENTS")=="MAXIMUM")?two_s:-two_s;
    for (int two_ms=two_s;two_ms>=lowest;two_ms-=2)
    {
      StateDefinition s;
      s.molecule=p.Text("MOLECULE");
      s.two_s=two_s; s.two_ms=two_ms;
      s.nalpha=(np+two_ms)/2; s.nbeta=np-s.nalpha;
      s.id=s.molecule+"_"+SpinCSF::MultipletLetter(two_s)+to_string(m)+"_M"+HalfText(two_ms);
      const vector<SpinFunction>* csfs=0;
      if (!Sector(norb,s.nalpha,s.nbeta,tol,cache,csfs,e) || !SpinCSF::HasMultiplet(*csfs,two_s))
      {
        e="PROPAGATOR: state "+s.id+" ("+Sector(s.nalpha,s.nbeta)+") has no "+mults[m]+
          " CSF in "+to_string(norb)+" active proton orbitals"+(e.empty()?"":": "+e);
        return false;
      }
      plan.states.push_back(s);
    }
  }
  map<string,size_t> state_index;
  for (size_t i=0;i<plan.states.size();i++) state_index[plan.states[i].id]=i;

  const string process=p.Text("PROCESS"), spin=p.Text("PARTICLE_SPIN");
  const vector<string> filter=p.List("FINAL_MULTIPLETS");
  if (p.Text("ROUTE_MODE")=="AUTO")
  {
    const char* processes[]={"ADDITION","REMOVAL"};
    const char* spins[]={"ALPHA","BETA"};
    for (int ip=0;ip<2;ip++)
    {
      if (process!="BOTH" && process!=processes[ip]) continue;
      for (size_t is=0;is<plan.states.size();is++)
        for (int sp=0;sp<2;sp++)
        {
          if (spin!="BOTH" && spin!=spins[sp]) continue;
          RouteDefinition r;
          r.id="R"+to_string(plan.routes.size()+1);
          r.initial_state=plan.states[is].id;
          r.process=processes[ip]; r.spin=spins[sp];
          if (!Expand(plan.states[is],r,norb,tol,filter,cache,e)) { e="PROPAGATOR: "+e; return false; }
          r.enabled=(r.status=="READY");
          plan.routes.push_back(r);
        }
    }
    // PROPAGATOR_ROUTE in AUTO mode: enable/disable or restrict a generated route by ID.
    for (size_t i=0;i<p.routes.size();i++)
    {
      const RouteDefinition& in=p.routes[i];
      RouteDefinition* g=0;
      for (size_t j=0;j<plan.routes.size();j++) if (plan.routes[j].id==in.id) g=&plan.routes[j];
      if (!g)
      { e="PROPAGATOR_ROUTE "+in.id+" does not match any AUTO route; use ROUTE_MODE MANUAL"; return false; }
      if (g->initial_state!=in.initial_state || g->process!=in.process || g->spin!=in.spin)
      {
        e="PROPAGATOR_ROUTE "+in.id+" differs from AUTO route "+g->id+" ("+g->initial_state+" "+
          g->process+" "+g->spin+")";
        return false;
      }
      if (g->status!="READY" && in.enabled)
      { e="PROPAGATOR_ROUTE "+in.id+" is "+g->status+" and cannot be enabled"; return false; }
      for (size_t k=0;k<in.final_two_s.size();k++)
        if (find(g->final_two_s.begin(),g->final_two_s.end(),in.final_two_s[k])==g->final_two_s.end())
        {
          e="PROPAGATOR_ROUTE "+in.id+": FINAL_MULTIPLET "+SpinCSF::MultipletName(in.final_two_s[k])+
            " is not allowed (allowed: "+MultipletList(g->final_two_s)+")";
          return false;
        }
      if (!in.final_two_s.empty()) g->final_two_s=in.final_two_s;
      g->enabled=in.enabled;
      if (!in.enabled && g->status=="READY") g->status="DISABLED";
    }
  }
  else
  {
    for (size_t i=0;i<p.routes.size();i++)
    {
      RouteDefinition r=p.routes[i];
      const string where="PROPAGATOR_ROUTE "+r.id+": ";
      if (!state_index.count(r.initial_state))
      { e=where+"unknown INITIAL_STATE "+r.initial_state; return false; }
      if (process!="BOTH" && process!=r.process)
      { e=where+r.process+" is excluded by PROPAGATOR PROCESS "+process; return false; }
      if (spin!="BOTH" && spin!=r.spin)
      { e=where+r.spin+" is excluded by PROPAGATOR PARTICLE_SPIN "+spin; return false; }
      const StateDefinition& s=plan.states[state_index[r.initial_state]];
      const vector<int> requested=r.final_two_s;
      if (!Expand(s,r,norb,tol,filter,cache,e)) { e="PROPAGATOR: "+e; return false; }
      if (r.status=="BLOCKED_N_SIGMA_ZERO")
      {
        e=where+"REMOVAL "+r.spin+" from "+s.id+" requires N_"+(r.spin=="ALPHA"?"alpha":"beta")+
          " > 0 (state "+Sector(s.nalpha,s.nbeta)+")";
        return false;
      }
      if (r.status!="READY") { e=where+"route is "+r.status; return false; }
      for (size_t k=0;k<requested.size();k++)
        if (find(r.final_two_s.begin(),r.final_two_s.end(),requested[k])==r.final_two_s.end())
        {
          e=where+"FINAL_MULTIPLET "+SpinCSF::MultipletName(requested[k])+
            " is not allowed (allowed: "+MultipletList(r.final_two_s)+")";
          return false;
        }
      if (!requested.empty()) r.final_two_s=requested;
      r.status=r.enabled?"READY":"DISABLED";
      plan.routes.push_back(r);
    }
  }

  // Global spin inversion: (Na,Nb,S,M) + sigma  <->  (Nb,Na,S,-M) + (-sigma).
  for (size_t i=0;i<plan.routes.size();i++)
  {
    RouteDefinition& r=plan.routes[i];
    const StateDefinition& s=plan.states[state_index[r.initial_state]];
    r.equivalent_route="-";
    for (size_t j=0;j<plan.routes.size();j++)
    {
      const RouteDefinition& q=plan.routes[j];
      const StateDefinition& t=plan.states[state_index[q.initial_state]];
      if (q.process==r.process && q.spin!=r.spin && t.two_s==s.two_s &&
          t.two_ms==-s.two_ms && t.nalpha==s.nbeta && t.nbeta==s.nalpha)
        r.equivalent_route=q.id;
    }
  }
  return true;
}

void WritePropagatorPlan(ostream& out,const PropagatorSettings& p,const PropagatorPlan& plan)
{
  out << "PROPAGATOR PLAN: species=" << p.Text("SPECIES") << " method=" << p.Text("METHOD")
      << " active_proton_orbitals=" << plan.proton_orbitals << "\n"
      << ((p.Text("METHOD")=="EXACT_LEHMANN_ACTIVE_SPACE" && p.Text("CI_LEVEL")=="PROTON_CI")
          ? "PROPAGATOR SOLVER: EXACT_LEHMANN PROTON_CI (phase C, frozen electrons); poles and residues after SCF.\n"
          : "PROPAGATOR SOLVER: NOT_IMPLEMENTED for this METHOD/CI_LEVEL; no poles, residues or affinities computed.\n");
  if (p.Flag("PRINT_ROUTE_TABLE"))
  {
    out << "PROPAGATOR INITIAL STATES\n"
        << left << setw(18) << "  ID" << setw(4) << "Np" << setw(8) << "Nalpha" << setw(7) << "Nbeta"
        << setw(5) << "S" << "Ms\n";
    for (size_t i=0;i<plan.states.size();i++)
    {
      const StateDefinition& s=plan.states[i];
      out << "  " << setw(16) << s.id << setw(4) << s.nalpha+s.nbeta << setw(8) << s.nalpha
          << setw(7) << s.nbeta << setw(5) << HalfText(s.two_s) << HalfText(s.two_ms) << "\n";
    }
    out << "PROPAGATOR ROUTES\n"
        << "  " << setw(8) << "Route" << setw(16) << "Initial" << setw(10) << "Process"
        << setw(7) << "Spin" << setw(10) << "Operator" << setw(8) << "Final" << setw(18) << "Multiplets"
        << setw(14) << "Families" << setw(11) << "Equivalent" << "Status\n";
    map<string,int> state_two_s;
    for (size_t i=0;i<plan.states.size();i++) state_two_s[plan.states[i].id]=plan.states[i].two_s;
    for (size_t i=0;i<plan.routes.size();i++)
    {
      const RouteDefinition& r=plan.routes[i];
      string families, mults;
      for (size_t k=0;k<r.final_two_s.size();k++)
      {
        families+=(k?",":"")+PropagatorFamily(state_two_s[r.initial_state],r.final_two_s[k]);
        mults+=(k?",":"")+SpinCSF::MultipletName(r.final_two_s[k]);
      }
      const string op=string(r.process=="ADDITION"?"b+":"b")+(r.spin=="ALPHA"?"_alpha":"_beta");
      out << "  " << setw(8) << r.id << setw(16) << r.initial_state << setw(10) << r.process
          << setw(7) << r.spin << setw(10) << op << setw(8) << Sector(r.final_nalpha,r.final_nbeta)
          << setw(18) << (mults.empty()?"-":mults) << setw(14) << (families.empty()?"-":families)
          << setw(11) << r.equivalent_route << r.status << "\n";
    }
  }
  if (p.Flag("PRINT_SPIN_ANALYSIS"))
  {
    set<pair<int,int> > sectors;
    for (size_t i=0;i<plan.states.size();i++)
      sectors.insert(make_pair(plan.states[i].nalpha,plan.states[i].nbeta));
    for (size_t i=0;i<plan.routes.size();i++)
      if (plan.routes[i].status.compare(0,7,"BLOCKED")!=0)
        sectors.insert(make_pair(plan.routes[i].final_nalpha,plan.routes[i].final_nbeta));
    out << "PROPAGATOR SPIN ANALYSIS (S^2 diagonalized per spatial configuration)\n";
    for (set<pair<int,int> >::const_iterator it=sectors.begin();it!=sectors.end();++it)
    {
      vector<SpinDeterminant> dets; vector<SpinFunction> csfs; string error;
      if (!SpinCSF::Build(plan.proton_orbitals,it->first,it->second,
                          p.Real("SPIN_CONTAMINATION_MAX"),dets,csfs,error))
      { out << "  " << Sector(it->first,it->second) << ": " << error << "\n"; continue; }
      map<int,int> count; double worst=0.0;
      for (size_t k=0;k<csfs.size();k++)
      {
        count[csfs[k].two_s]++;
        worst=max(worst,fabs(csfs[k].s2-0.25*csfs[k].two_s*(csfs[k].two_s+2)));
      }
      out << "  " << setw(6) << Sector(it->first,it->second) << " determinants=" << dets.size();
      for (map<int,int>::const_iterator c=count.begin();c!=count.end();++c)
        out << " " << SpinCSF::MultipletName(c->first) << "=" << c->second;
      out << " max|S2-S(S+1)|=" << scientific << setprecision(2) << worst
          << defaultfloat << setprecision(6) << "\n";
    }
  }
  out << right;
}
