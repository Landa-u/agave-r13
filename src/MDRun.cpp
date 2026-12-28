#include <algorithm>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <set>
#include <vector>
#include <strings.h>

#include <Atom.h>
#include <DispersionD2.h>
#include <DispersionD3.h>
#include <Element.h>
#include <Engine.h>
#include <MD.h>
#include <MDAnalysis.h>
#include <MDRun.h>
#include <NoseHoover.h>
#include <QM.h>
#include <Structure.h>
#include <System.h>

using namespace std;

bool RunMD(QM* qm,System* sys,const MDSettings& set,const char* base,string& error)
{
  vector<int> z; vector<double> mass; vector<string> labels;
  for (int a=0;a<sys->mol->Natom();a++)
  {
    const int n=sys->mol->atom[a]->atomic_number;
    z.push_back(n); mass.push_back(ELEMENT_MASS[n]); labels.push_back(ELEMENT_SYMBOL[n]);
  }
  QMEngine engine(qm);
  unique_ptr<EnergyTerm> dispersion;
  if (set.dispersion=="D2")
  {
    DispersionD2* d=new DispersionD2(z); dispersion.reset(d); d->s6=set.s6;
    if (!d->error.empty()) { error="dispersion: "+d->error; return false; }
  }
  else if (set.dispersion=="D3BJ")
  {
    DispersionD3* d=new DispersionD3(z); dispersion.reset(d); d->s6=set.s6;
    if (set.s8<0 || set.a1<0 || set.a2<0) { error="D3BJ needs DISPERSION_S8, DISPERSION_A1 and DISPERSION_A2"; return false; }
    d->s8=set.s8; d->a1=set.a1; d->a2=set.a2;
    if (!d->error.empty()) { error="dispersion: "+d->error; return false; }
  }
  if (dispersion) engine.terms.push_back(dispersion.get());
  engine.warm_start=set.warm_start;

  MD md(&engine,mass);
  md.timestep_fs=set.timestep_fs;
  NoseHoover bath(set.temperature,set.frequency,set.chain);
  if (set.thermostat=="NOSE_HOOVER") md.bath=&bath;
  if (set.thermostat=="SCALING") { md.target=set.temperature; md.interval=set.scale_interval; }
  if (set.thermostat=="BERENDSEN")
  {
    if (set.tau_fs<set.timestep_fs) { error="MD_TAU must not be smaller than MD_TIMESTEP"; return false; }
    md.target=set.temperature; md.coupling=set.timestep_fs/set.tau_fs;
  }
  if (!set.restart.empty())
  {
    if (!set.velocities.empty()) { error="MD_RESTART already has the velocities: remove MD_VELOCITIES"; return false; }
    ifstream in(set.restart.c_str());
    if (!md.ReadRestart(in,labels,error)) return false;
  }
  else if (!set.velocities.empty())
  {
    ifstream in(set.velocities.c_str()); vector<double> v; double q;
    while (in>>q) v.push_back(q);
    if (!md.SetVelocities(v)) { error="MD_VELOCITIES needs three values per atom (bohr per a.u. of time)"; return false; }
    if (md.DegreesOfFreedom()==(int)v.size() && v.size()>3)
      cout << "MD WARNING: MD_VELOCITIES carry linear or angular momentum; it is kept and counted in T (3N degrees of freedom)" << endl;
  }
  else md.RandomVelocities(set.temperature,set.seed);

  MDAnalysis an(labels);
  an.first_step=set.equilibration;
  if (!set.rdf.empty())
  {
    const size_t dash=set.rdf.find('-');
    if (dash==string::npos || !an.SetRDF(set.rdf.substr(0,dash),set.rdf.substr(dash+1),set.rdf_max,set.rdf_width,error))
    { error="MD_RDF must be A-B with elements of the molecule "+error; return false; }
  }

  const string name(base);
  if (!md.Start(error)) return false;
  if (set.equilibration>md.rows.back().step+set.steps)
  { error="MD_EQUILIBRATION is after the last step: no statistics"; return false; }
  if (!md.gradient_complete) { error="the gradient of this method omits terms: the forces are not those of the energy"; return false; }
  ofstream table((name+"_md_steps.csv").c_str()),xyz((name+"_md_trajectory.xyz").c_str());
  // se reescribe en cada paso: una corrida cortada se puede continuar
  auto save=[&]
  {
    const string file=name+"_md_restart.txt",tmp=file+".tmp";
    ofstream out(tmp.c_str()); md.WriteRestart(out,labels); out.close();
    return out && rename(tmp.c_str(),file.c_str())==0;
  };
  bool saved=save();
  MD::WriteHeader(table); md.WriteRow(table,md.rows.back()); md.WriteFrame(xyz,labels);
  cout<<"MD: steps="<<set.steps<<" dt_fs="<<set.timestep_fs<<" T_K="<<md.Temperature()<<" dof="<<md.DegreesOfFreedom()
      <<" thermostat="<<set.thermostat<<" dispersion="<<set.dispersion<<endl;
  bool ok=true,stats_ok=true;
  const auto report=[&]   // en cada paso: detener la corrida no pierde estadisticas ni rdf
  {
    ofstream stats((name+"_md_statistics.csv").c_str()); an.WriteStatistics(stats); stats_ok=bool(stats);
    if (!set.rdf.empty()) { ofstream g((name+"_md_rdf.csv").c_str()); an.WriteRDF(g); }
  };
  for (int s=0;s<set.steps && ok;s++)
  {
    const size_t kept=qm->results.blocks.size();
    ok=md.Step(error);
    // las tablas del ultimo scf reemplazan a las anteriores del mismo nombre
    vector<ResultBlock>& blocks=qm->results.blocks;
    std::set<string> fresh;
    for (size_t i=kept;i<blocks.size();i++) fresh.insert(blocks[i].name);
    blocks.erase(remove_if(blocks.begin(),blocks.begin()+kept,[&](const ResultBlock& b){ return fresh.count(b.name)>0; }),
                 blocks.begin()+kept);
    if (!ok) break;
    if (!md.gradient_complete) { error="incomplete gradient during the run"; ok=false; break; }
    const MD::Row& r=md.rows.back();
    saved=save() && saved;
    md.WriteRow(table,r); md.WriteFrame(xyz,labels); table.flush(); xyz.flush();
    an.Add(r.step,r.temperature,r.kinetic,r.potential,r.total,r.conserved,md.x);
    report();
    cout<<"MD: step="<<r.step<<" t_fs="<<r.time_fs<<" T="<<r.temperature<<" E="<<r.potential<<" conserved="<<r.conserved<<endl;
  }
  report();
  if (!table || !xyz || !stats_ok || !saved) { error="could not write the MD files"; return false; }
  return ok;
}
