// Phases A/B of the proton propagator: model, parser/serializer, determinants,
// S^2, CSFs and raw H2O -> H3O+ routes.  No poles are computed.
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <Propagator.h>
#include <PropagatorFock.h>
#include <SpinCSF.h>

using namespace std;

static int failures=0;
#define CHECK(c) do { if (!(c)) { cerr << "FAIL " << __LINE__ << ": " #c << endl; failures++; } } while (0)

static bool Parse(const string& text,PropagatorSettings& s,string& error)
{
  istringstream in(text);
  return ParsePropagatorInput(in,s,error);
}

static string Write(const PropagatorSettings& s)
{
  ostringstream out; WritePropagatorInput(out,s); return out.str();
}

static bool Rejects(const string& text,const string& expected)
{
  PropagatorSettings s; PropagatorPlan plan; string error;
  bool ok=Parse(text,s,error) && BuildPropagatorPlan(s,plan,error);
  if (ok) { cerr << "accepted: " << text << endl; return false; }
  if (error.find(expected)==string::npos) { cerr << "error was: " << error << endl; return false; }
  return true;
}

static int CountMultiplet(const vector<SpinFunction>& c,int two_s)
{
  int n=0;
  for (size_t i=0;i<c.size();i++) n+=(c[i].two_s==two_s);
  return n;
}

static double Dot(const SpinFunction& a,const SpinFunction& b)
{
  double s=0;
  for (size_t i=0;i<a.det.size();i++)
    for (size_t j=0;j<b.det.size();j++)
      if (a.det[i]==b.det[j]) s+=a.coef[i]*b.coef[j];
  return s;
}

static void TestDeterminants()
{
  // Unique, canonical (alpha string then beta string), C(k,na)*C(k,nb).
  const vector<SpinDeterminant> d=SpinCSF::Determinants(4,2,1);
  CHECK(d.size()==6*4);
  set<pair<unsigned,unsigned> > unique;
  for (size_t i=0;i<d.size();i++)
  {
    unique.insert(make_pair(d[i].alpha,d[i].beta));
    CHECK(__builtin_popcount(d[i].alpha)==2 && __builtin_popcount(d[i].beta)==1);
    if (i) CHECK(d[i-1].alpha<d[i].alpha || (d[i-1].alpha==d[i].alpha && d[i-1].beta<d[i].beta));
  }
  CHECK(unique.size()==d.size());
  CHECK(SpinCSF::Determinants(3,4,0).empty());

  // Fermionic signs: alpha creators left of beta creators.
  SpinDeterminant v={0u,1u};             // |0b>
  CHECK(SpinCSF::Apply(true,0,0,v)==1);  // a+_{0a}|0b> = |0a 0b>
  SpinDeterminant w={1u,0u};             // |0a>
  CHECK(SpinCSF::Apply(true,0,1,w)==-1); // a+_{0b}|0a> = -|0a 0b>
  SpinDeterminant x={3u,0u};             // |0a 1a>
  CHECK(SpinCSF::Apply(false,1,0,x)==-1 && x.alpha==1u);
  SpinDeterminant y={1u,0u};
  CHECK(SpinCSF::Apply(true,0,0,y)==0);  // Pauli
  SpinDeterminant z={0u,0u};
  CHECK(SpinCSF::Apply(false,2,1,z)==0);
}

static void TestS2()
{
  const int sectors[][3]={{2,1,1},{2,2,0},{3,1,1},{3,2,0},{3,0,2},{3,2,1},{3,1,2},{3,3,0},{3,0,3},{4,2,2}};
  for (size_t i=0;i<sizeof(sectors)/sizeof(sectors[0]);i++)
  {
    const int k=sectors[i][0], na=sectors[i][1], nb=sectors[i][2];
    const vector<SpinDeterminant> d=SpinCSF::Determinants(k,na,nb);
    const vector<double> m=SpinCSF::S2Matrix(d,k);
    CHECK(SpinCSF::MaxAsymmetry(m,d.size())<1.0e-14);
    vector<SpinDeterminant> dets; vector<SpinFunction> c; string error;
    CHECK(SpinCSF::Build(k,na,nb,1.0e-10,dets,c,error));
    CHECK(c.size()==d.size());
    for (size_t a=0;a<c.size();a++)
    {
      CHECK(fabs(c[a].s2-0.25*c[a].two_s*(c[a].two_s+2))<1.0e-10);
      CHECK(c[a].two_s>=abs(na-nb));
      for (size_t b=0;b<c.size();b++)
        CHECK(fabs(Dot(c[a],c[b])-(a==b?1.0:0.0))<1.0e-12);
    }
  }
  vector<SpinDeterminant> d; vector<SpinFunction> c; string error;

  // 1a1b, two open orbitals: singlet and triplet M=0 are different CSFs.
  CHECK(SpinCSF::Build(2,1,1,1.0e-10,d,c,error));
  const SpinFunction *singlet=0, *triplet=0;
  for (size_t i=0;i<c.size();i++)
    if (c[i].singly==3u) { if (c[i].two_s==0) singlet=&c[i]; else if (c[i].two_s==2) triplet=&c[i]; }
  CHECK(singlet && triplet);
  if (singlet && triplet)
  {
    CHECK(fabs(singlet->s2-0.0)<1.0e-12 && fabs(triplet->s2-2.0)<1.0e-12);
    CHECK(fabs(Dot(*singlet,*triplet))<1.0e-12);
    CHECK(singlet->det==triplet->det);
    double diff=0; for (size_t i=0;i<singlet->coef.size();i++) diff+=fabs(singlet->coef[i]-triplet->coef[i]);
    CHECK(diff>1.0);
  }
  CHECK(CountMultiplet(c,0)==3 && CountMultiplet(c,2)==1);   // 0^2, 1^2, (01)S ; (01)T

  // 2a0b: triplet only.
  CHECK(SpinCSF::Build(3,2,0,1.0e-10,d,c,error));
  CHECK(CountMultiplet(c,2)==int(c.size()));

  // Three open orbitals, 2a1b and 1a2b: two doublets + one quartet (S^2 = 3/4, 15/4).
  for (int flip=0;flip<2;flip++)
  {
    CHECK(SpinCSF::Build(3,flip?1:2,flip?2:1,1.0e-10,d,c,error));
    int doublets=0, quartets=0;
    for (size_t i=0;i<c.size();i++)
      if (c[i].singly==7u)
      {
        if (c[i].two_s==1) { doublets++; CHECK(fabs(c[i].s2-0.75)<1.0e-12); }
        if (c[i].two_s==3) { quartets++; CHECK(fabs(c[i].s2-3.75)<1.0e-12); }
      }
    CHECK(doublets==2 && quartets==1);
    CHECK(CountMultiplet(c,1)>0 && CountMultiplet(c,3)==1);
  }
  // 3a0b: quartet only.
  CHECK(SpinCSF::Build(3,3,0,1.0e-10,d,c,error));
  CHECK(c.size()==1 && c[0].two_s==3);
  CHECK(!SpinCSF::Build(17,1,1,1.0e-10,d,c,error));
}

static const char* const h2o=
  "PROPAGATOR {\n"
  "  ENABLE YES\n"
  "  PROCESS ADDITION   # ADDITION | REMOVAL | BOTH\n"
  "  MOLECULE H2O\n"
  "  INITIAL_PARTICLES 2\n"
  "  INITIAL_MULTIPLETS SINGLET TRIPLET\n"
  "  PARTICLE_SPIN BOTH\n"
  "}\n";

static void TestH2ORoutes()
{
  PropagatorSettings s; PropagatorPlan plan; string error;
  CHECK(Parse(h2o,s,error));
  CHECK(BuildPropagatorPlan(s,plan,error));
  if (!error.empty()) cerr << error << endl;
  CHECK(plan.proton_orbitals==3);
  const char* ids[]={"H2O_S0_M0","H2O_T1_M1","H2O_T1_M0","H2O_T1_M-1"};
  const int st[][4]={{1,1,0,0},{2,0,2,2},{1,1,2,0},{0,2,2,-2}};
  CHECK(plan.states.size()==4);
  for (size_t i=0;i<plan.states.size() && i<4;i++)
  {
    const StateDefinition& x=plan.states[i];
    CHECK(x.id==ids[i] && x.nalpha==st[i][0] && x.nbeta==st[i][1] &&
          x.two_s==st[i][2] && x.two_ms==st[i][3]);
  }
  struct Expected { const char* id; const char* state; const char* spin; int na, nb; const char* mult; const char* eq; };
  const Expected ex[]={
    {"R1","H2O_S0_M0","ALPHA",2,1,"D","R2"},  {"R2","H2O_S0_M0","BETA",1,2,"D","R1"},
    {"R3","H2O_T1_M1","ALPHA",3,0,"Q","R8"},  {"R4","H2O_T1_M1","BETA",2,1,"DQ","R7"},
    {"R5","H2O_T1_M0","ALPHA",2,1,"DQ","R6"}, {"R6","H2O_T1_M0","BETA",1,2,"DQ","R5"},
    {"R7","H2O_T1_M-1","ALPHA",1,2,"DQ","R4"},{"R8","H2O_T1_M-1","BETA",0,3,"Q","R3"}};
  CHECK(plan.routes.size()==8);
  for (size_t i=0;i<plan.routes.size() && i<8;i++)
  {
    const RouteDefinition& r=plan.routes[i];
    string m; for (size_t k=0;k<r.final_two_s.size();k++) m+=SpinCSF::MultipletLetter(r.final_two_s[k]);
    CHECK(r.id==ex[i].id && r.initial_state==ex[i].state && r.process=="ADDITION" &&
          r.spin==ex[i].spin && r.final_nalpha==ex[i].na && r.final_nbeta==ex[i].nb &&
          m==ex[i].mult && r.equivalent_route==ex[i].eq && r.status=="READY" && r.enabled);
  }
  CHECK(PropagatorFamily(0,1)=="S_TO_D" && PropagatorFamily(2,1)=="T_TO_D" &&
        PropagatorFamily(2,3)=="T_TO_Q" && PropagatorFamily(1,0)=="D_TO_S" &&
        PropagatorFamily(3,2)=="Q_TO_T");

  // BOTH: R1-R8 unchanged, removals appended; REMOVAL with N_sigma=0 blocked.
  PropagatorSettings b=s; vector<string> both(1,"BOTH");
  CHECK(b.Set("PROCESS",both,error));
  CHECK(BuildPropagatorPlan(b,plan,error));
  CHECK(plan.routes.size()==16);
  if (plan.routes.size()==16)
  {
    CHECK(plan.routes[7].id=="R8" && plan.routes[7].process=="ADDITION");
    CHECK(plan.routes[10].initial_state=="H2O_T1_M1" && plan.routes[10].spin=="ALPHA" &&
          plan.routes[10].status=="READY");
    CHECK(plan.routes[11].initial_state=="H2O_T1_M1" && plan.routes[11].spin=="BETA" &&
          plan.routes[11].status=="BLOCKED_N_SIGMA_ZERO" && !plan.routes[11].enabled);
  }
  // FINAL_MULTIPLETS QUARTET restricts D,Q routes and blocks S_TO_D by selection.
  PropagatorSettings q=s; vector<string> quartet(1,"QUARTET");
  CHECK(q.Set("FINAL_MULTIPLETS",quartet,error) && BuildPropagatorPlan(q,plan,error));
  CHECK(plan.routes[0].status=="BLOCKED_BY_SELECTION" && plan.routes[3].final_two_s==vector<int>(1,3));
}

static void TestRoundTrip()
{
  // Defaults.
  PropagatorSettings d, back; string error;
  CHECK(Parse(Write(d),back,error) && back==d);
  CHECK(Write(d)==Write(back));
  CHECK(d.Text("ETA")=="0.02" && d.Text("SPIN_CONTAMINATION_MAX")=="1e-06" &&
        d.Text("INITIAL_PARTICLES")=="UNSET" && d.Text("ENABLE")=="NO");
  CHECK(Write(d).find("INITIAL_PARTICLES")==string::npos);

  // Non-default values, mixed case, aliases and manual routes.
  const string text=string(
    "propagator {\n"
    "  enable on\n  process both\n  method propagator_pp2\n  reference_method adft\n"
    "  route_mode manual\n  molecule H2O\n  initial_particles 2\n"
    "  initial_multiplets TRIPLET SINGLET\n  initial_ms_components maximum\n"
    "  particle_spin alpha\n  final_multiplets doublet quartet\n  spin_adaptation s2_diagonalize\n"
    "  spin_contamination_max 1e-9\n  ci_level proton_ci\n  active_electron_orbitals 6\n"
    "  active_proton_orbitals 5\n  nroots_initial 3\n  nroots_final 12\n  eigensolver full\n"
    "  root_energy_window 3.5\n  orbital_policy biorthogonal\n  orbital_source scf\n"
    "  omega_min -7.25\n  omega_max 0.1\n  omega_points 101\n  eta 0.1\n  pole_solver dyson_root\n"
    "  pole_tol 3e-11\n  residue_cutoff 0\n  self_energy_channels pe\n  store_self_energy no\n"
    "  store_dyson_orbitals false\n  store_transition_density off\n  store_ci_vectors no\n"
    "  output_units hartree ev\n  print_route_table no\n  print_pole_table no\n"
    "  print_spectra no\n  print_spin_analysis no\n"
    "}\n"
    "PROPAGATOR_ROUTE {\n  ID H2O_T1M1_ADD_A\n  INITIAL_STATE H2O_T0_M1\n  PROCESS ADDITION\n"
    "  PARTICLE_SPIN ALPHA\n  FINAL_MULTIPLET QUARTET\n  ENABLE NO\n}\n"
    "PROPAGATOR_ROUTE {\n  ID H2O_S1M0_REM_A\n  INITIAL_STATE H2O_S1_M0\n  PROCESS REMOVAL\n"
    "  PARTICLE_SPIN ALPHA\n}\n");
  PropagatorSettings n, again;
  CHECK(Parse(text,n,error));
  CHECK(!(n==d));
  CHECK(n.routes.size()==2 && n.routes[0].final_two_s==vector<int>(1,3) && !n.routes[0].enabled &&
        n.routes[1].final_two_s.empty() && n.routes[1].enabled);
  CHECK(n.Text("OMEGA_MIN")=="-7.25" && n.Text("POLE_TOL")=="3e-11" &&
        n.Text("OUTPUT_UNITS")=="HARTREE EV" && n.Text("STORE_DYSON_ORBITALS")=="NO");
  CHECK(Parse(Write(n),again,error) && again==n && Write(again)==Write(n));
  PropagatorPlan plan;
  CHECK(BuildPropagatorPlan(n,plan,error));
  if (!error.empty()) cerr << error << endl;
  CHECK(plan.states.size()==2 && plan.states[0].id=="H2O_T0_M1" && plan.states[1].id=="H2O_S1_M0");
  CHECK(plan.routes.size()==2 && plan.routes[0].status=="DISABLED" && plan.routes[1].status=="READY" &&
        plan.routes[1].final_two_s==vector<int>(1,1));
}

static void TestRejections()
{
  const string head="PROPAGATOR {\n ENABLE YES\n MOLECULE H2O\n INITIAL_PARTICLES 2\n";
  CHECK(Rejects(head+" BOGUS 1\n}\n","unknown keyword [BOGUS]"));
  CHECK(Rejects(head+" PROCESS ADDTION\n}\n","PROCESS expects one of [ADDITION REMOVAL BOTH], got 'ADDTION'"));
  CHECK(Rejects(head+" ETA -0.1\n}\n","ETA expects a positive real (eV), got '-0.1'"));
  CHECK(Rejects(head+" ETA 0.1eV\n}\n","got '0.1eV'"));
  CHECK(Rejects(head+" NROOTS_FINAL 0\n}\n","NROOTS_FINAL expects an integer >= 1"));
  CHECK(Rejects(head+" ENABLE NO\n}\n","ENABLE appears more than once"));
  CHECK(Rejects(head+" FINAL_MULTIPLETS AUTO DOUBLET\n}\n","AUTO cannot be combined"));
  CHECK(Rejects(head+" INITIAL_MULTIPLETS SINGLET SINGLET\n}\n","repeats 'SINGLET'"));
  CHECK(Rejects(head+" ETA 0.1 0.2\n}\n","ETA takes exactly one value"));
  CHECK(Rejects(head,"not closed with '}'"));
  CHECK(Rejects("PROPAGATOR\n ENABLE YES\n}\n","must be followed by '{'"));
  CHECK(Rejects(head+"}\n"+head+"}\n","more than once"));
  CHECK(Rejects(head+" OMEGA_MIN 5\n OMEGA_MAX 5\n}\n","OMEGA_MIN must be smaller than OMEGA_MAX"));
  CHECK(Rejects(head+" OMEGA_POINTS 1\n}\n","OMEGA_POINTS must be >= 2"));
  CHECK(Rejects(head+" CI_LEVEL MC_CASSCF\n}\n","MC_CASSCF is not operational"));
  { PropagatorSettings s; string e; CHECK(Parse(head+"}\n",s,e) && s.Text("CI_LEVEL")=="PROTON_CI"); }   // defecto sin CI_LEVEL
  CHECK(Rejects(head+" POLE_SOLVER DYSON_ROOT\n}\n","DYSON_ROOT requires METHOD PROPAGATOR_PP2"));
  CHECK(Rejects(head+" INITIAL_STATE_SOURCE CHECKPOINT\n}\n","INITIAL_STATE_SOURCE CHECKPOINT is not available"));
  CHECK(Rejects(head+" INITIAL_MS_COMPONENTS USER_DEFINED\n}\n","USER_DEFINED is not available"));
  CHECK(Rejects(head+" INITIAL_MULTIPLETS DOUBLET\n}\n","DOUBLET is incompatible with INITIAL_PARTICLES 2"));
  CHECK(Rejects(head+" ACTIVE_PROTON_ORBITALS 17\n}\n","exceeds the determinant limit"));
  CHECK(Rejects("PROPAGATOR {\n ENABLE YES\n}\n","INITIAL_PARTICLES is required"));
  CHECK(Rejects(head+" ROUTE_MODE MANUAL\n}\n","requires at least one PROPAGATOR_ROUTE"));
  CHECK(Rejects("PROPAGATOR {\n MOLECULE H2O;rm\n}\n","accepts only letters"));

  const string manual=head+" ROUTE_MODE MANUAL\n PROCESS BOTH\n}\n";
  // REMOVAL with N_beta = 0 is rejected before any calculation.
  CHECK(Rejects(manual+"PROPAGATOR_ROUTE {\n ID X\n INITIAL_STATE H2O_T1_M1\n PROCESS REMOVAL\n PARTICLE_SPIN BETA\n}\n",
                "PROPAGATOR_ROUTE X: REMOVAL BETA from H2O_T1_M1 requires N_beta > 0 (state 2a0b)"));
  CHECK(Rejects(manual+"PROPAGATOR_ROUTE {\n ID X\n INITIAL_STATE H2O_T1_M-1\n PROCESS REMOVAL\n PARTICLE_SPIN ALPHA\n ENABLE NO\n}\n",
                "requires N_alpha > 0"));
  CHECK(Rejects(manual+"PROPAGATOR_ROUTE {\n ID X\n INITIAL_STATE H2O_S0_M0\n PROCESS ADDITION\n PARTICLE_SPIN ALPHA\n FINAL_MULTIPLET QUARTET\n}\n",
                "FINAL_MULTIPLET QUARTET is not allowed (allowed: DOUBLET)"));
  CHECK(Rejects(manual+"PROPAGATOR_ROUTE {\n ID X\n INITIAL_STATE H2O_Q9_M0\n PROCESS ADDITION\n PARTICLE_SPIN ALPHA\n}\n",
                "unknown INITIAL_STATE H2O_Q9_M0"));
  CHECK(Rejects(manual+"PROPAGATOR_ROUTE {\n ID X\n INITIAL_STATE H2O_S0_M0\n PROCESS ADDITION\n PARTICLE_SPIN BOTH\n}\n",
                "PARTICLE_SPIN expects one of [ALPHA BETA]"));
  CHECK(Rejects(manual+"PROPAGATOR_ROUTE {\n ID X\n PROCESS ADDITION\n PARTICLE_SPIN BETA\n}\n",
                "required keyword INITIAL_STATE is missing"));
  const string route="PROPAGATOR_ROUTE {\n ID X\n INITIAL_STATE H2O_S0_M0\n PROCESS ADDITION\n PARTICLE_SPIN ALPHA\n}\n";
  CHECK(Rejects(manual+route+route,"duplicated ID X"));
  CHECK(Rejects(head+" ROUTE_MODE MANUAL\n PROCESS REMOVAL\n}\n"+route,"ADDITION is excluded by PROPAGATOR PROCESS REMOVAL"));

  // AUTO overrides keep route identity.
  const string autoh=head+" PROCESS BOTH\n}\n";
  CHECK(Rejects(autoh+"PROPAGATOR_ROUTE {\n ID R12\n INITIAL_STATE H2O_T1_M1\n PROCESS REMOVAL\n PARTICLE_SPIN BETA\n}\n",
                "R12 is BLOCKED_N_SIGMA_ZERO and cannot be enabled"));
  CHECK(Rejects(autoh+"PROPAGATOR_ROUTE {\n ID R1\n INITIAL_STATE H2O_S0_M0\n PROCESS ADDITION\n PARTICLE_SPIN BETA\n}\n",
                "differs from AUTO route R1"));
  CHECK(Rejects(autoh+"PROPAGATOR_ROUTE {\n ID R99\n INITIAL_STATE H2O_S0_M0\n PROCESS ADDITION\n PARTICLE_SPIN BETA\n}\n",
                "does not match any AUTO route"));
  PropagatorSettings s; PropagatorPlan plan; string error;
  CHECK(Parse(autoh+"PROPAGATOR_ROUTE {\n ID R5\n INITIAL_STATE H2O_T1_M0\n PROCESS ADDITION\n PARTICLE_SPIN ALPHA\n ENABLE NO\n}\n",s,error));
  CHECK(BuildPropagatorPlan(s,plan,error) && plan.routes[4].id=="R5" && plan.routes[4].status=="DISABLED" &&
        !plan.routes[4].enabled && plan.routes[4].equivalent_route=="R6");
}

static void TestFockSelection()
{
  // Gate U3b-3d-2b: the selector reads what the settings would run and writes it back as route blocks.
  const string head="PROPAGATOR {\n ENABLE YES\n MOLECULE H2O\n INITIAL_PARTICLES 2\n";
  PropagatorSettings s, w, again; PropagatorPlan all, now, plan; FockSelection chosen, back; string error;
  CHECK(Parse(head+"}\n",s,error));
  CHECK(ReadFockSelection(s,all,now,chosen,error) && error.empty());
  CHECK(all.routes.size()==8 && chosen.size()==8);            // S and T, every Ms, alpha and beta
  w=s;
  CHECK(WriteFockSelection(w,chosen,error) && w.routes.empty() && w==s);   // everything chosen: no block

  // Only the singlet with an alpha proton: the beta route is switched off, the alpha one is what AUTO does.
  FockSelection one; FockRoute k; k.two_s=0; k.two_ms=0; k.process="ADDITION"; k.spin="ALPHA";
  one[k].insert(1);
  w=s;
  CHECK(WriteFockSelection(w,one,error) && w.Text("INITIAL_MULTIPLETS")=="SINGLET");
  CHECK(w.routes.size()==1 && !w.routes[0].enabled && w.routes[0].spin=="BETA");
  CHECK(BuildPropagatorPlan(w,plan,error));
  int ready=0;
  for (size_t i=0;i<plan.routes.size();i++) ready+=(plan.routes[i].status=="READY");
  CHECK(ready==1);
  CHECK(ReadFockSelection(w,all,now,back,error) && back==one && all.routes.size()==8);

  // One exit of two (triplet M=+1 with a beta proton, quartet only), through the .inp text.
  FockSelection q; k.two_s=2; k.two_ms=2; k.spin="BETA"; q[k].insert(3);
  w=s;
  CHECK(WriteFockSelection(w,q,error) && w.Text("INITIAL_MULTIPLETS")=="TRIPLET");
  CHECK(Parse(Write(w),again,error) && ReadFockSelection(again,all,now,back,error) && back==q);

  // Nothing chosen: every multiplet stays and every route is off.
  w=s;
  CHECK(WriteFockSelection(w,FockSelection(),error) && w.routes.size()==8 && w.Text("INITIAL_MULTIPLETS")=="SINGLET TRIPLET");
  CHECK(BuildPropagatorPlan(w,plan,error));                   // batch takes the eight blocks, none runs
  ready=0;
  for (size_t i=0;i<plan.routes.size();i++) ready+=(plan.routes[i].status=="READY");
  CHECK(ready==0 && ReadFockSelection(w,all,now,back,error) && error.empty() && back.empty());

  // A form batch accepts and the selector does not write: read as it runs, rewritten on the first change.
  PropagatorSettings m;
  CHECK(Parse(head+" INITIAL_MS_COMPONENTS MAXIMUM\n PARTICLE_SPIN ALPHA\n}\n",m,error));
  CHECK(ReadFockSelection(m,all,now,chosen,error) && chosen.size()==2 && all.routes.size()==8);
  CHECK(WriteFockSelection(m,chosen,error) && m.Text("PARTICLE_SPIN")=="BOTH" && m.Text("INITIAL_MS_COMPONENTS")=="ALL");
  CHECK(ReadFockSelection(m,all,now,back,error) && back==chosen);

  // A multiplet that does not fit: routes are offered, nothing is chosen and the reason is given.
  PropagatorSettings bad, off;
  CHECK(Parse(head+" INITIAL_MULTIPLETS DOUBLET\n}\n",bad,error));
  CHECK(ReadFockSelection(bad,all,now,chosen,error) && chosen.empty() && all.routes.size()==8 &&
        error.find("incompatible")!=string::npos);
  CHECK(!ReadFockSelection(off,all,now,chosen,error) && !WriteFockSelection(off,chosen,error));   // ENABLE NO

  // A quartet with an alpha proton leaves as triplet or quintet; FINAL_MULTIPLET cannot name the quintet alone.
  PropagatorSettings three;
  CHECK(Parse("PROPAGATOR {\n ENABLE YES\n MOLECULE H2O\n INITIAL_PARTICLES 3\n INITIAL_MULTIPLETS QUARTET\n ACTIVE_PROTON_ORBITALS 4\n}\n",three,error));
  CHECK(ReadFockSelection(three,all,now,chosen,error));
  k.two_s=3; k.two_ms=1; k.process="ADDITION"; k.spin="ALPHA";   // M_f = 1: both fit
  CHECK(chosen.count(k) && chosen[k].count(4));
  FockSelection five=chosen; five[k].clear(); five[k].insert(4);
  w=three;
  CHECK(!WriteFockSelection(w,five,error) && error.find("MULTIPLICITY_5")!=string::npos && w==three);
  five[k].clear(); five[k].insert(2);                         // the triplet alone can be named
  CHECK(WriteFockSelection(w,five,error) && BuildPropagatorPlan(w,plan,error));

  // Kets of the N=2 column in 3 orbitals: 3+9+3, each with the multiplets it takes part in.
  const vector<FockKet> col=FockColumn(3,2,20000);
  CHECK(col.size()==15 && col[0].nalpha==2 && col[0].two_s==vector<int>(1,2));
  for (size_t i=0;i<col.size();i++)
    if (col[i].nalpha==1) CHECK(col[i].two_s.size()==(col[i].alpha==col[i].beta?1u:2u) && col[i].two_s[0]==0);
  const vector<FockKet> capped=FockColumn(3,2,5);             // 1a1b has 9 determinants: one entry for the sector
  CHECK(capped.size()==7 && capped[3].ket.empty() && capped[3].two_s.size()==2 && capped[3].determinants==9);
  CHECK(FockExpansion(3,1,1,2).find("0.707107")!=string::npos && FockExpansion(3,2,0,0).empty());
}

static void TestReferenceInput(const char* path)
{
  // Same text the batch integration test feeds to agave_batch: extract the blocks.
  ifstream f(path);
  CHECK(f.good());
  string line, blocks; bool inside=false;
  while (getline(f,line))
  {
    if (line.compare(0,10,"PROPAGATOR")==0) inside=true;
    if (inside) blocks+=line+"\n";
    if (inside && line=="}") inside=false;
  }
  PropagatorSettings s, again; PropagatorPlan plan; string error;
  CHECK(Parse(blocks,s,error));
  CHECK(BuildPropagatorPlan(s,plan,error));
  CHECK(plan.states.size()==4 && plan.routes.size()==8);
  CHECK(Parse(Write(s),again,error) && again==s);
}

int main(int argc,char** argv)
{
  TestDeterminants();
  TestS2();
  TestH2ORoutes();
  TestRoundTrip();
  TestRejections();
  TestFockSelection();
  if (argc>1) TestReferenceInput(argv[1]);
  if (failures) { cerr << failures << " propagator checks FAILED" << endl; return 1; }
  cout << "Propagator phases A/B (model, parser, serializer, CSF/S^2, H2O routes R1-R8): PASS" << endl;
  return 0;
}
