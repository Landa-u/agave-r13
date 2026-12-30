#include <InputModel.h>

#include <cstdlib>
#include <cstring>
#include <istream>
#include <sstream>
#include <strings.h>

using namespace std;

namespace {

typedef KeywordType T;
// Bool polarity (Keyword::inverted_bool): true = anything but OFF/FALSE/0 is ON (Load's
// DAMPING/DIIS/... family); false = only ON/TRUE/YES/1 is ON (MP2, CERTIFY_SOLVER, ...).
Keyword S(const char* n,const char* al="",const char* sec="SCF")
{ return Keyword(n,T::Text,"","","","","",al,sec); }
Keyword B(const char* n,bool inv,const char* al="",const char* sec="SCF")
{ return Keyword(n,T::Bool,"","","","","",al,sec,"",inv); }

string Up(string s){ for (size_t i=0;i<s.size();i++) s[i]=toupper((unsigned char)s[i]); return s; }

vector<string> Words(const string& s){ istringstream is(s); vector<string> w; string t; while(is>>t) w.push_back(t); return w; }

// Whitespace token cursor over lines (so QUANTUM_HYDROGENS and blocks can see line ends).
struct Reader
{
  vector<string> lines; size_t l=0,p=0;
  bool Next(string& tok,int& line)
  {
    while (l<lines.size())
    {
      const string& s=lines[l];
      while (p<s.size() && isspace((unsigned char)s[p])) p++;
      if (p<s.size())
      {
        size_t e=p; while (e<s.size() && !isspace((unsigned char)s[e])) e++;
        tok=s.substr(p,e-p); p=e; line=int(l)+1; return true;
      }
      l++; p=0;
    }
    return false;
  }
  string RestOfLine(){ string r=l<lines.size()?lines[l].substr(p):""; if (l<lines.size()) { l++; p=0; } return r; }
};

bool IsNumber(const string& t){ char* e; strtod(t.c_str(),&e); return !t.empty() && *e==0; }

} // namespace

const vector<Keyword>& InputKeywords()
{
  static const vector<Keyword> k = {
    S("SCF","METHOD"), S("REFERENCE","HF_REFERENCE MP2_REFERENCE"),
    S("AUX_BASIS","AUXILIARY_BASIS AUXBASIS"),
    S("AUX_METRIC_THRESHOLD","AUXILIARY_METRIC_THRESHOLD AUXMETRICTOLERANCE LINEAR_DEPENDENCE_TOLERANCE"),
    S("SOLVER","G_MATRIX_SOLVER G_SOLVER"), S("G_THRESHOLD","G_MATRIX_THRESHOLD"),
    B("CERTIFY_SOLVER",false,"CERTIFY_G_SOLVER"), S("EPC","EPC_FUNCTIONAL"),
    S("HYDROGEN_WAVEFUNCTION"), S("PROTON_BASIS_PLACEMENT"), S("PROTON_FIXED_TEMPLATE"),
    B("MP2",false,"","MP2"), S("MP2_CORE","MP2_CORE_POLICY","MP2"),
    B("MP2_RUN_AS_DIAGNOSTIC",false,"RUN_AS_DIAGNOSTIC","MP2"), S("MP2_CONTACT","","MP2"),
    S("MP2_DENOMINATOR_ZERO","","MP2"), S("MP2_DENOMINATOR_WARNING","","MP2"),
    S("MP2_AMPLITUDE_WARNING","","MP2"), S("MP2_AMPLITUDE_NONPERTURBATIVE","","MP2"),
    S("MP2_AMPLITUDE_EXPORT","","MP2"), S("MP2_SECTOR_SUM_TOLERANCE","","MP2"),
    S("MP2_COUNTING_TOLERANCE","","MP2"), S("MP2_SPIN_TOLERANCE","","MP2"),
    S("MP2_CONTACT_TOLERANCE","","MP2"), S("MP2_MEMORY_MB","","MP2"),
    S("MP2_MAXIMUM_EXPORT_ROWS","","MP2"),
    S("MIXING"), S("LAYER_EVERY","","SCF"), S("LEVEL_SHIFT"), S("SMEAR"), S("SCF_STABILITY"), S("SCF_STABILITY_EVERY"), S("PROTON_REFERENCE"), B("SCF_RESCUE",true), S("SCF_STREAK"), S("SCF_STAGNATION"), S("ORTHONORMALITY_TOLERANCE"), S("IDEMPOTENCY_TOLERANCE"), S("SYMMETRY_TOLERANCE"), S("SPIN_CONTAMINATION_TOLERANCE"), S("MATRIX_DIAGNOSTICS"), S("TOLERANCE"), S("DENSITY_TOLERANCE","DENSITYTOLERANCE"),
    S("RESIDUAL_TOLERANCE","RESIDUALTOLERANCE"), S("FIT_TOLERANCE","FITTOLERANCE"),
    S("MINMAX_TOLERANCE","M_TOLERANCE MINMAXTOLERANCE"),
    B("DAMPING",true,"FOCK_DAMPING"), B("DIIS",true), S("DIIS_START","DIISSTART"), S("DIIS_SIZE","DIISSIZE"),
    B("SCREENING",true), S("SCREENING_TOLERANCE","SCREENINGTOLERANCE"),
    B("PARALLEL_INTEGRALS",true,"PARALLELINTEGRALS"), B("PROTON_EXACT_EXCHANGE",true,"PROTONEXACTEXCHANGE"),
    S("PROTON_X","PROTON_EXCHANGE"), S("PROTON_C","PROTON_CORRELATION"), S("MAX_CYCLES","MAXCYCLES"),
    B("MERMIN",true,"","MERMIN"), S("TEMPERATURE","","MERMIN"), S("MERMIN_ENSEMBLE","ENSEMBLE","MERMIN"),
    S("SPIN_CONSTRAINT","MAGNETIZATION","MERMIN"), S("CHEMICAL_POTENTIAL","MERMIN_MU","MERMIN"),
    S("MU_TOLERANCE","MERMIN_MU_TOLERANCE","MERMIN"), S("PARTICLE_TOLERANCE","MERMIN_PARTICLE_TOLERANCE","MERMIN"),
    B("RTADFT",true,"REAL_TIME_ADFT","RT"), S("RT_STEPS","RT_NSTEPS","RT"),
    S("RT_TIMESTEP_AS","RT_DT_AS","RT"), S("RT_INNER_MAX","RT_MAX_INNER","RT"),
    S("RT_FOCK_TOLERANCE","RT_MIDPOINT_TOLERANCE","RT"), S("RT_ENERGY_TOLERANCE","","RT"),
    S("RT_PROPAGATOR","","RT"), S("RT_FIELD","","RT"),
    S("GRADIENT","","OPT"), S("NMR","","STATIC"), S("STATIC_ANALYSIS","","STATIC"), S("STATIC_ORIGIN","","STATIC"), S("ANGULAR_LMAX","","STATIC"), S("ANGULAR_DEGENERACY_TOL","","STATIC"),
    S("ANGULAR_CLUSTERS","","STATIC"), S("ANGULAR_CLUSTER_FRACTIONS","","STATIC"), S("ANGULAR_CLUSTER_MESH","","STATIC"),
    S("ANGULAR_CLUSTER_TOL","","STATIC"), S("ANGULAR_GRID_TOL","","STATIC"),
    B("ADPT",false,"","ADPT"), S("ADPT_SPECIES","","ADPT"), S("ADPT_SPIN","","ADPT"), S("ADPT_ORBITALS","","ADPT"), S("ADPT_KERNEL_RHO_MIN","","ADPT"), B("ADPT_POLARIZABILITY",false,"","ADPT"),
    B("TDDFT",false,"","TDDFT"), S("TD_APPROX","","TDDFT"), S("TD_SPIN","","TDDFT"), S("TD_NSTATES","","TDDFT"),
    S("TD_TOLERANCE","","TDDFT"), S("TD_MAX_ITER","","TDDFT"), S("TD_ORTHO_TOL","","TDDFT"), S("TD_ALPHA_TOL","","TDDFT"),
    S("DELTA_SCF","","DELTA"), S("DELTA_SCF_PROCESS","","DELTA"), S("DELTA_SCF_SPIN","","DELTA"),
    S("SAVE_ALL","","OUTPUT"), S("SAVE_ALL_ZIP","","OUTPUT"),
    S("DIAGONAL_G1PP","","DIAGONAL"), S("DIAGONAL_G1PP_METHOD","","DIAGONAL"), S("DIAGONAL_G1PP_SPIN","","DIAGONAL"), S("DIAGONAL_G1PP_ORBITAL","","DIAGONAL"),
    S("FREQUENCY","","FREQ"), S("FREQ_STEP","","FREQ"), S("FREQ_FIX","","FREQ"), S("FREQ_MAX_FORCE","","FREQ"), S("FREQ_RETRY","","FREQ"), S("RAMAN","","FREQ"), S("THERMO","","FREQ"), S("THERMO_T","","FREQ"), S("THERMO_P","","FREQ"), S("THERMO_SIGMA","","FREQ"),
    S("THERMO_TMIN","","FREQ"), S("THERMO_TMAX","","FREQ"), S("THERMO_TSTEP","","FREQ"), S("THERMO_OMEGA0","","FREQ"),
    S("OPT","OPTIMIZE OPTIMIZATION","OPT"), S("OPT_MAX_CYCLES","OPT_MAXCYCLES","OPT"),
    S("OPT_STEP","OPT_INITIAL_STEP","OPT"), S("OPT_MAX_FORCE","","OPT"), S("OPT_RMS_FORCE","","OPT"),
    S("OPT_MAX_DISPLACEMENT","","OPT"), S("OPT_RMS_DISPLACEMENT","","OPT"), S("OPT_METHOD","","OPT"),
    S("OPT_LINESEARCH","","OPT"), S("OPT_ARMIJO","","OPT"), S("OPT_TRUST_MAX","","OPT"), S("OPT_TRUST_RMS","","OPT"), S("CONSTRAINT_TOLERANCE","","OPT"),
    S("OPT_HESSIAN","","OPT"), S("OPT_UPDATE","","OPT"), S("OPT_FOLLOW","","OPT"), S("SCAN_TS","","OPT"), S("DHS_PRODUCT","","OPT"),
    S("IRC","","IRC"), S("IRC_DIRECTION","","IRC"), S("IRC_STEP","","IRC"), S("IRC_MAX","","IRC"), S("IRC_TOL","","IRC"), S("IRC_MASS","","IRC"),
    S("MD","","MD"), S("MD_STEPS","","MD"), S("MD_TIMESTEP","","MD"), S("MD_TEMPERATURE","","MD"), S("MD_SEED","","MD"), S("MD_THERMOSTAT","","MD"), S("MD_NHC_LENGTH","","MD"), S("MD_NHC_FREQUENCY","","MD"), S("MD_VELOCITIES","","MD"), S("MD_TAU","","MD"), S("MD_SCALE_INTERVAL","","MD"), S("MD_RESTART","","MD"), S("MD_WARM_START","","MD"), S("MD_EQUILIBRATION","","MD"), S("MD_RDF","","MD"), S("MD_RDF_MAX","","MD"), S("MD_RDF_WIDTH","","MD"), S("MD_DRIFT_WARNING","","MD"), S("MD_DRIFT_FAIL","","MD"), S("MD_DRIFT_MIN_STEPS","","MD"), S("MD_DRIFT_MIN_PS","","MD"), S("DISPERSION","","MD"), S("DISPERSION_S6","","MD"), S("DISPERSION_S8","","MD"), S("DISPERSION_A1","","MD"), S("DISPERSION_A2","","MD"),
    S("RESTART_CHECKPOINT","RESTART","IO"), S("OUTPUT_DIRECTORY","RESULT_DIRECTORY","IO"), S("OUTPUT","","IO"),
    // structured
    S("GEOMETRY","","GEOMETRY"), S("QUANTUM_HYDROGENS","","GEOMETRY"), S("BASIS","","BASIS"), S("GAS","","BASIS"),
    S("GRID","","SCF"), S("GRID_BLOCK_SIZE","","SCF"), S("GRID_RADIAL","","SCF"), S("SCAN_DISTANCE","","OPT"), S("SCAN_ANGLE","","OPT"),
    S("SCAN_DIHEDRAL","","OPT"), S("PROPAGATOR","","PROPAGATOR"), S("PROPAGATOR_ROUTE","","PROPAGATOR")
  };
  return k;
}

static const Keyword* Find(const string& word)
{
  const vector<Keyword>& r=InputKeywords();
  for (size_t i=0;i<r.size();i++)
  {
    if (strcasecmp(word.c_str(),r[i].name)==0) return &r[i];
    for (const string& a: Words(r[i].aliases)) if (strcasecmp(word.c_str(),a.c_str())==0) return &r[i];
  }
  return 0;
}

bool Lex(istream& in,vector<Statement>& out,string& error)
{
  Reader rd; string ln;
  while (getline(in,ln)) rd.lines.push_back(ln);
  string tok; int line=0;
  while (rd.Next(tok,line))
  {
    if (tok[0]=='#' || tok[0]=='!' || (tok[0]=='/' && tok.size()>1 && tok[1]=='/')) { rd.RestOfLine(); continue; }
    if (strcasecmp(tok.c_str(),"END")==0) break;
    const Keyword* k=Find(tok);
    if (!k) { error="line "+to_string(line)+": unknown keyword ["+tok+"]"; return false; }
    Statement s; s.key=k->name; s.alias=tok; s.line=line;
    int n=1;            // number of value tokens
    bool optional=false;
    if (s.key=="GEOMETRY") n=2;
    else if (s.key=="BASIS") n=2;
    else if (s.key=="GAS") n=3;
    else if (s.key=="SCAN_DISTANCE") n=5;
    else if (s.key=="SCAN_ANGLE") n=6;
    else if (s.key=="SCAN_DIHEDRAL") n=7;
    else if (s.key=="OPT") optional=true;
    string t;
    if (s.key=="QUANTUM_HYDROGENS") s.tokens=Words(rd.RestOfLine());
    else if (s.key=="PROPAGATOR" || s.key=="PROPAGATOR_ROUTE")
    {
      if (!rd.Next(t,line) || t!="{") { error="line "+to_string(s.line)+": "+s.key+" must be followed by '{'"; return false; }
      const string rest=rd.RestOfLine();
      if (!Words(rest.substr(0,rest.find('#'))).empty())
      { error="line "+to_string(s.line)+": keywords must start on the line after '{'"; return false; }
      bool closed=false;
      while (rd.l<rd.lines.size())
      {
        const string raw=rd.lines[rd.l++]; rd.p=0;
        s.block.push_back(raw);
        const vector<string> w=Words(raw.substr(0,raw.find('#')));
        if (!w.empty() && w[0]=="}") { closed=true; break; }
      }
      if (!closed) { error="line "+to_string(s.line)+": "+s.key+" block is not closed with '}'"; return false; }
    }
    else if (s.key=="GRID")
    {
      string joined;            // 75x302, 75 x 302, 75x 302 ...
      for (int i=0;i<3 && rd.Next(t,line);i++) { joined+=t; if (joined.find('x')!=string::npos && joined.back()!='x') break; }
      s.tokens.push_back(joined);
    }
    else if (s.key=="RT_FIELD")
    {
      if (!rd.Next(t,line)) { error="line "+to_string(s.line)+": RT_FIELD needs a type"; return false; }
      s.tokens.push_back(t);
      const int extra=strcasecmp(t.c_str(),"KICK")==0?3:(strcasecmp(t.c_str(),"GAUSSIAN")==0?6:0);
      for (int i=0;i<extra;i++)
      {
        if (!rd.Next(t,line)) { error="line "+to_string(s.line)+": truncated RT_FIELD"; return false; }
        s.tokens.push_back(t);
      }
    }
    else
    {
      for (int i=0;i<n;i++)
      {
        if (!rd.Next(t,line)) { if (optional) break; error="line "+to_string(s.line)+": "+tok+" has no value"; return false; }
        s.tokens.push_back(t);
      }
      // CHEMICAL_POTENTIAL: second value only if the next token is a number on the same input.
      if (s.key=="CHEMICAL_POTENTIAL" && !s.tokens.empty())
      {
        const size_t sl=rd.l, sp=rd.p;
        if (rd.Next(t,line) && IsNumber(t)) s.tokens.push_back(t); else { rd.l=sl; rd.p=sp; }
      }
    }
    out.push_back(s);
  }
  return true;
}

static bool IsOn(const Keyword& k,const string& w)
{
  const char* c=w.c_str();
  if (k.inverted_bool) return !(strcasecmp(c,"OFF")==0 || strcasecmp(c,"FALSE")==0 || strcmp(c,"0")==0);
  return strcasecmp(c,"ON")==0 || strcasecmp(c,"TRUE")==0 || strcasecmp(c,"YES")==0 || strcmp(c,"1")==0;
}

static void Put(vector<pair<string,string> >& v,const string& k,const string& val)
{
  for (size_t i=0;i<v.size();i++) if (v[i].first==k) { v[i].second=val; return; }
  v.push_back(make_pair(k,val));
}

InputModel Fold(const vector<Statement>& st)
{
  InputModel m;
  for (const Statement& s: st)
  {
    const Keyword* k=Find(s.key);
    const string raw=[&]{ string r; for (size_t i=0;i<s.tokens.size();i++) r+=(i?" ":"")+s.tokens[i]; return r; }();
    if (s.key=="GEOMETRY")
    {
      m.has_geometry=true; m.geometry_format=s.tokens[0]; m.geometry_path=s.tokens[1];
      vector<pair<string,string> > keep;       // Load resets electron nalpha/nbeta here
      for (size_t i=0;i<m.gas.size();i++)
      {
        const vector<string> w=Words(m.gas[i].first);
        if (strcasecmp(w[0].c_str(),"ELECTRON")!=0) keep.push_back(m.gas[i]);
      }
      m.gas=keep;
    }
    else if (s.key=="BASIS") Put(m.basis,Up(s.tokens[0]),s.tokens[1]);
    else if (s.key=="GAS") Put(m.gas,Up(s.tokens[0])+" "+Up(s.tokens[1]),s.tokens[2]);
    else if (s.key=="QUANTUM_HYDROGENS") { m.has_quantum_hydrogens=true; m.quantum_hydrogens=s.tokens; }
    else if (s.key=="GRID") m.grid=raw;
    else if (s.key=="GRID_BLOCK_SIZE") m.grid_block=raw;
    else if (s.key.compare(0,5,"SCAN_")==0 && s.key!="SCAN_TS") { m.scans.push_back(s); m.opt=1; }   // a scan switches OPT on
    else if (s.key=="PROPAGATOR" || s.key=="PROPAGATOR_ROUTE") m.propagator.push_back(s);
    else if (s.key=="OPT")
      m.opt=s.tokens.empty() ? 1 : !(strcasecmp(raw.c_str(),"OFF")==0 || strcasecmp(raw.c_str(),"FALSE")==0 || strcasecmp(raw.c_str(),"NO")==0);
    else if (s.key=="RTADFT") m.rt=IsOn(*k,raw);
    else if (s.key=="SCREENING") m.screening=IsOn(*k,raw);
    else if (s.key=="SCREENING_TOLERANCE") { m.values[s.key]=raw; m.screening=1; }
    else
    {
      if (s.key=="RT_STEPS" && strtol(raw.c_str(),0,10)>0) m.rt=1;
      m.values[s.key]= k->type==T::Bool ? (IsOn(*k,raw)?"ON":"OFF") : raw;
    }
  }
  return m;
}

static void WriteStatement(ostream& o,const Statement& s)
{
  o << s.key;
  for (size_t i=0;i<s.tokens.size();i++) o << ' ' << s.tokens[i];
  if (!s.block.empty()) { o << " {\n"; for (size_t i=0;i<s.block.size();i++) o << s.block[i] << '\n'; }
  else o << '\n';
}

string WriteInput(const InputModel& m)
{
  ostringstream o;
  if (m.has_geometry) o << "GEOMETRY " << m.geometry_format << ' ' << m.geometry_path << '\n';
  for (size_t i=0;i<m.basis.size();i++) o << "BASIS " << m.basis[i].first << ' ' << m.basis[i].second << '\n';
  for (size_t i=0;i<m.gas.size();i++) o << "GAS " << m.gas[i].first << ' ' << m.gas[i].second << '\n';
  if (m.has_quantum_hydrogens)
  { o << "QUANTUM_HYDROGENS"; for (size_t i=0;i<m.quantum_hydrogens.size();i++) o << ' ' << m.quantum_hydrogens[i]; o << '\n'; }
  if (!m.grid.empty()) o << "GRID " << m.grid << '\n';
  if (!m.grid_block.empty()) o << "GRID_BLOCK_SIZE " << m.grid_block << '\n';
  for (size_t i=0;i<m.scans.size();i++) WriteStatement(o,m.scans[i]);
  for (const Keyword& k: InputKeywords())     // canonical order
  {
    const map<string,string>::const_iterator v=m.values.find(k.name);
    if (v!=m.values.end()) o << k.name << ' ' << v->second << '\n';
  }
  for (size_t i=0;i<m.propagator.size();i++) WriteStatement(o,m.propagator[i]);
  if (m.screening>=0) o << "SCREENING " << (m.screening?"ON":"OFF") << '\n';
  if (m.opt>=0) o << "OPT " << (m.opt?"ON":"OFF") << '\n';
  if (m.rt>=0) o << "RTADFT " << (m.rt?"ON":"OFF") << '\n';
  o << "END\n";
  return o.str();
}

void RebasePaths(InputModel& m,const string& dir)
{
  if (dir.empty() || dir==".") return;      // Load keeps the path as written in that case
  auto fix=[&](string& p){ if (!p.empty() && p[0]!='/') p=dir+"/"+p; };
  fix(m.geometry_path);
  for (const char* key: {"RESTART_CHECKPOINT","OUTPUT_DIRECTORY"})
  { map<string,string>::iterator v=m.values.find(key); if (v!=m.values.end()) fix(v->second); }
}
