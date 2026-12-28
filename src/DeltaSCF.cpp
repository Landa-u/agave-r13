/*
This file is part of Agave software.
*/
// Delta-SCF for the quantum proton species: after a converged SCF, one extra SCF per final
// (Nalpha,Nbeta) sector. A single determinant represents only the lowest state of its sector,
// so <S^2> is measured and contamination is flagged, never hidden.
#include <strings.h>
#include <DeltaSCF.h>
#include <Global.h>
#include <QM.h>
#include <SCF.h>
#include <MPPT.h>
#include <Species.h>
#include <System.h>
#include <RunArchive.h>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <GAPP.h>
#include <map>
using namespace std;

namespace {
Species* ProtonSpecies(QM* qm) {
  Species* found=0;
  for(Species* s:qm->sys->species){
    if(s->type!=PROTON||s->hydrogen_hartree_block)continue;
    if(found)return 0;
    found=s;
  }
  return found;
}
string to_string_p(double v){ostringstream o;o<<setprecision(17)<<v;return o.str();}
typedef vector<map<string,string> > Csv;
Csv ReadCsv(const string& name) { // plain comma CSV with a header; none of these files quote fields
  Csv rows;ifstream f(name.c_str());string line;vector<string> h;
  while(getline(f,line)){
    vector<string> v;stringstream ss(line);string c;while(getline(ss,c,','))v.push_back(c);
    if(h.empty()){h=v;continue;}
    map<string,string> r;for(size_t i=0;i<h.size()&&i<v.size();i++)r[h[i]]=v[i];
    rows.push_back(r);
  }
  return rows;
}
void Counts(QM* qm,const int n[2]) {qm->ChangeNumber(n[0],PROTON,ALPHA);qm->ChangeNumber(n[1],PROTON,BETA);}
}

bool DeltaSCF::ElectronEnergies(QM* qm,int spin,double& e0,double& e_minus,double& e_plus,string& error)
{
  if(!qm||!qm->setup||!qm->scf->Converged()){error="a converged SCF reference is required.";return false;}
  if(qm->scf->MerminEnabled()||qm->pbc){error="DeltaSCF supports zero-temperature nonperiodic states.";return false;}
  if(qm->scf->Fractional()){error="DeltaSCF needs integer occupations; SMEAR left fractional ones.";return false;}
  const int ie=qm->sys->FindSpeciesIndex(ELECTRON);
  if(ie<0||spin<0||spin>1){error="no electron species or invalid spin.";return false;}
  if(strcasecmp(qm->scf->ReferenceModeName(),"R")==0){
    error="N-1 and N+1 are open shell and REFERENCE R forces doubly occupied orbitals; use REFERENCE U or ROKS";return false;
  }
  const int n0[2]={qm->sys->species[ie]->npart[ALPHA],qm->sys->species[ie]->npart[BETA]};
  e0=qm->scf->PhysicalEnergy();
  double out[2]={NAN,NAN};
  string why;
  for(int k=0;k<2;k++){ // 0: remove, 1: add
    int n[2]={n0[0],n0[1]};n[spin]+=k==0?-1:1;
    if(n[spin]<0||n[0]+n[1]==0){why=string(k==0?"N-1":"N+1")+" state is empty";continue;}
    qm->ChangeNumber(n[0],ELECTRON,ALPHA);qm->ChangeNumber(n[1],ELECTRON,BETA);
    qm->PrepareForSCF(false);
    if(!qm->setup){why="SCF setup failed";continue;}
    qm->scf->SeekConvergence();
    if(qm->scf->Converged()&&!qm->scf->Fractional())out[k]=qm->scf->PhysicalEnergy();
    else why=string(k==0?"N-1":"N+1")+" SCF did not converge";
  }
  qm->ChangeNumber(n0[0],ELECTRON,ALPHA);qm->ChangeNumber(n0[1],ELECTRON,BETA);
  qm->PrepareForSCF(false);
  if(qm->setup)qm->scf->SeekConvergence();
  if(!qm->setup||!qm->scf->Converged()||fabs(qm->scf->PhysicalEnergy()-e0)>1e-6){
    error="could not restore the initial state.";return false;
  }
  e_minus=out[0];e_plus=out[1];
  if(std::isnan(e_minus)&&std::isnan(e_plus)){error=why;return false;}
  return true;
}

bool DeltaSCF::Run(QM* qm,bool add,int spin,const char* base,vector<DeltaSCFRow>& rows,string& error)
{
  rows.clear();
  if(!qm||!qm->setup||!qm->scf->Converged()){error="DELTA_SCF requires a converged SCF reference.";return false;}
  if(qm->scf->MerminEnabled()||qm->pbc){error="DELTA_SCF supports zero-temperature nonperiodic states.";return false;}
  if(qm->scf->Fractional()){error="DELTA_SCF needs integer occupations; SMEAR left fractional ones.";return false;}
  Species* sp=ProtonSpecies(qm);
  if(!sp){error="DELTA_SCF needs exactly one quantum proton species.";return false;}
  const int n0[2]={sp->npart[ALPHA],sp->npart[BETA]};
  bool mp2=qm->mppt->Enabled();
  const double e0=qm->scf->PhysicalEnergy();
  double m0=e0;string why;
  if(mp2&&!qm->mppt->EvaluateEnergy(m0,why)){mp2=false;cout<<"DELTA_SCF: MP2 energy of the initial state failed ("<<why<<"); HF values only."<<endl;}

  vector<int> spins;
  if(spin==2){spins.push_back(ALPHA);if(n0[0]!=n0[1])spins.push_back(BETA);} // Na==Nb: BETA is the spin inversion of ALPHA
  else spins.push_back(spin);
  for(int s:spins){
    DeltaSCFRow r;r.process=add?"ADD":"REMOVE";r.spin=s==ALPHA?"ALPHA":"BETA";
    for(int k=0;k<2;k++)r.n_initial[k]=r.n_final[k]=n0[k];
    r.n_final[s]+=add?1:-1;
    r.e_initial=e0;r.m_initial=m0;r.mp2=mp2;
    const double ms=0.5*(r.n_final[0]-r.n_final[1]),S=fabs(ms);
    r.s2_expected=S*(S+1);
    if(r.n_final[s]<0||r.n_final[0]+r.n_final[1]==0){r.status="BLOCKED";r.note=r.n_final[s]<0?"no proton of that spin to remove":"removing the last proton leaves none";rows.push_back(r);continue;}
    Counts(qm,r.n_final);
    qm->PrepareForSCF(false); // restarts from the core guess; the initial orbitals are not reused
    if(!qm->setup){r.status="NOT_PREPARED";r.note="SCF setup failed for the final sector; check REFERENCE and proton basis size";}
    else{
      qm->scf->SeekConvergence();
      r.converged=qm->scf->Converged();r.cycles=qm->scf->Cycle();r.e_final=qm->scf->PhysicalEnergy();
      if(r.converged&&qm->scf->Fractional()){r.converged=false;r.note="SMEAR left fractional occupations";}
      if(!r.converged)r.status="NOT_CONVERGED";
      else{
        Species* now=ProtonSpecies(qm); // PrepareForSCF may rebuild the species
        r.s2_actual=now?SpinSquaredOf(now):NAN;
        r.status=fabs(r.s2_actual-r.s2_expected)<=1e-6?"CONVERGED":"CONTAMINATED";
        r.m_final=r.e_final;
        if(mp2&&!qm->mppt->EvaluateEnergy(r.m_final,why)){r.mp2=false;r.note="MP2 energy failed: "+why;}
      }
    }
    rows.push_back(r);
  }
  // Restore the initial state so everything saved afterwards describes it.
  Counts(qm,n0);
  qm->PrepareForSCF(false);
  if(qm->setup)qm->scf->SeekConvergence();
  if(!qm->setup||!qm->scf->Converged()||fabs(qm->scf->PhysicalEnergy()-e0)>1e-6){
    error="DELTA_SCF could not restore the initial state; results of this run are not saved.";return false;
  }
  if(spin==2&&n0[0]==n0[1]&&rows.size()==1){ // BETA is the spin inversion of ALPHA; a failed ALPHA is copied as the same failure
    DeltaSCFRow q=rows[0];q.spin="BETA";swap(q.n_final[0],q.n_final[1]);
    if(rows[0].converged){q.status="EQUIVALENT_TO_ALPHA";q.note="same energy by global spin inversion (Nalpha=Nbeta); alpha status "+rows[0].status;}
    rows.push_back(q);
  }

  ostringstream hf,mp;
  hf<<setprecision(17)<<"particle,spin,process,n_alpha_initial,n_beta_initial,n_alpha_final,n_beta_final,e_initial,e_final,delta_e,named_quantity,named_energy,s2_expected,s2_actual,contamination,converged,cycles,status,note\n";
  mp<<setprecision(17)<<"particle,spin,process,e_mp2_initial,e_mp2_final,delta_e,named_energy,status,note\n";
  auto clean=[](string t){for(char& c:t)if(c==',')c=';';return t;}; // notes must not break the CSV
  for(const DeltaSCFRow& r:rows){
    const bool ok=r.converged||r.status=="EQUIVALENT_TO_ALPHA";
    const double de=r.e_final-r.e_initial,named=add?-de:de;
    const string quantity=add?"affinity(-dE)":"removal(dE)";
    if(ok&&r.status!="NOT_CONVERGED")
      hf<<"PROTON,"<<r.spin<<','<<r.process<<','<<r.n_initial[0]<<','<<r.n_initial[1]<<','<<r.n_final[0]<<','<<r.n_final[1]<<','<<r.e_initial<<','<<r.e_final<<','<<de<<','<<quantity<<','<<named<<','<<r.s2_expected<<','<<r.s2_actual<<','<<r.s2_actual-r.s2_expected<<','<<(r.converged?1:0)<<','<<r.cycles<<','<<r.status<<','<<clean(r.note)<<'\n';
    else // no energy is published for an SCF that did not converge or was not run
      hf<<"PROTON,"<<r.spin<<','<<r.process<<','<<r.n_initial[0]<<','<<r.n_initial[1]<<','<<r.n_final[0]<<','<<r.n_final[1]<<",,,,,,"<<r.s2_expected<<",,,0,"<<r.cycles<<','<<r.status<<','<<clean(r.note)<<'\n';
    if(mp2&&r.mp2&&ok){
      const double dm=r.m_final-r.m_initial;
      mp<<"PROTON,"<<r.spin<<','<<r.process<<','<<r.m_initial<<','<<r.m_final<<','<<dm<<','<<(add?-dm:dm)<<",PARTIAL,HF stability not available; no certification claimed\n";
    }
  }
  {ResultTable t(qm,"delta_scf");t<<hf.str();}
  if(mp2){ResultTable t(qm,"delta_scf_mp2");t<<mp.str();}
  if(base&&*base){
    ofstream f((string(base)+"_delta_scf.csv").c_str());f<<hf.str();
    if(mp2){ofstream g((string(base)+"_delta_scf_mp2.csv").c_str());g<<mp.str();}
  }
  return true;
}

bool DeltaSCF::WriteAffinity(QM* qm,const char* base,bool delta,bool propagator,const char* diag_method,int diag_spin,int diag_orbital)
{
  if(!qm||!base||!*base)return false;
  const string b(base);
  ostringstream o;o<<setprecision(17);
  size_t n=0;
  auto row=[&](const string& method,const string& spin,const string& process,const string& id,const string& e,
               const string& status,const string& cert,const string& s2,const string& src,string note){
    for(char& c:note)if(c==',')c=';';
    string file=src;for(char& c:file)if(c==',')c=';';
    o<<method<<','<<spin<<','<<process<<','<<id<<','<<e<<','<<status<<','<<cert<<','<<s2<<','<<file<<','<<note<<'\n';n++;
  };
  Species* sp=qm->setup&&qm->scf->Converged()&&!qm->scf->MerminEnabled()?ProtonSpecies(qm):0;
  for(int s=0;s<2;s++){
    const char* name=s==ALPHA?"ALPHA":"BETA";
    const int is=sp&&sp->IsRestrictedSpin()?ALPHA:s;   // restricted species keep one set of orbitals
    int homo=-1,lumo=-1;
    if(sp)for(int i=0;i<sp->nmo[is];i++){if(sp->oo[is][i]>0.5)homo=i;else if(lumo<0)lumo=i;}
    for(int add=0;add<2;add++){
      const int k=add?lumo:homo;
      if(!sp||k<0){row("KOOPMANS",name,add?"ADD":"REMOVE","","","NOT_RUN","NOT RUN","","",!sp?"needs a converged SCF with one quantum proton species":(add?"no virtual proton orbital":"no occupied proton orbital of this spin"));continue;}
      row("KOOPMANS",name,add?"ADD":"REMOVE",string(add?"LUMO":"HOMO")+"="+to_string(k+1),to_string_p(-sp->moe[is][k]),"OK","INFO","","","-orbital energy; no relaxation or correlation");
    }
  }
  const string d=b+"_delta_scf.csv";
  Csv hf,mp;   // only files of this run: an older job with the same base must not leak in
  if(delta){hf=ReadCsv(d);mp=ReadCsv(b+"_delta_scf_mp2.csv");}
  for(auto& r:hf){
    const bool ok=r["status"]=="CONVERGED"||r["status"]=="EQUIVALENT_TO_ALPHA";
    row("DELTA_SCF",r["spin"],r["process"],"",r["named_energy"],r["status"],ok?"CERTIFIED":"NOT CERTIFIED",r["contamination"],d,r["note"]);
  }
  for(auto& r:mp){
    string s2;for(auto& h:hf)if(h["spin"]==r["spin"]&&h["process"]==r["process"])s2=h["contamination"];
    row("DELTA_SCF_MP2",r["spin"],r["process"],"",r["named_energy"],r["status"],"PARTIAL",s2,b+"_delta_scf_mp2.csv",r["note"]);
  }
  const string pp=b+"_propagator_poles.csv";
  Csv poles,cert;
  string run_status;   // overall run status ("Failed" also when only an aggregate sum rule fails) caps every route
  if(propagator){
    poles=ReadCsv(pp);cert=ReadCsv(b+"_propagator_certification.csv");
    ifstream sf((b+"_propagator_summary.txt").c_str());string l;
    while(getline(sf,l))if(l.compare(0,15,"CERTIFICATION: ")==0)run_status=l.substr(15);
  }
  if(cert.empty())row("G1PP","","","","","NOT_RUN","NOT RUN","","","propagator not run or no poles");
  else{
    map<string,map<string,string> > best;   // dominant pole (largest residue) per route
    for(auto& p:poles){auto it=best.find(p["route"]);if(it==best.end()||atof(p["residue"].c_str())>atof(it->second["residue"].c_str()))best[p["route"]]=p;}
    for(auto& c:cert){   // every certified route gets a row, also one that produced no poles
      const string status=c["status"];auto it=best.find(c["route"]);
      const bool finite=it!=best.end()&&isfinite(atof(it->second["energy_hartree"].c_str()));
      const string worst=run_status=="Failed"||status=="Failed"||run_status.empty()?"Failed":(run_status=="Warning"||status=="Warning"?"Warning":"Certified");
      const string cc=!finite?"NOT CERTIFIED":(worst=="Certified"?"CERTIFIED":(worst=="Warning"?"PARTIAL":"NOT CERTIFIED"));
      if(!finite)row("G1PP","","",c["route"],"",status,cc,c["s2_error"],pp,it==best.end()?"route has no poles":"non-finite pole");
      else row("G1PP","","",c["route"],to_string_p(-atof(it->second["energy_hartree"].c_str())),status,cc,c["s2_error"],pp,"-(dominant pole); pole "+it->second["pole"]);
    }
  }
  if(diag_method){   // one orbital; the sign convention of the GUI ("Particle binding": value = -omega correction)
    const char* name=diag_spin==ALPHA?"ALPHA":"BETA";
    int sidx=-1;if(qm->sys)for(size_t i=0;i<qm->sys->species.size();i++)if(qm->sys->species[i]->type==PROTON&&!qm->sys->species[i]->hydrogen_hartree_block)sidx=(int)i;
    Species* ps=sidx>=0&&qm->setup&&qm->scf->Converged()?qm->sys->species[sidx]:0;
    const int is=ps&&ps->IsRestrictedSpin()?ALPHA:diag_spin;
    int homo=-1;if(ps)for(int i=0;i<ps->nmo[is];i++)if(ps->oo[is][i]>0.5)homo=i;
    const int orb=diag_orbital>0?diag_orbital-1:homo;
    string note="diagonal approximation, no certification: one orbital, no sum rule or spin check";
    if(string(diag_method)=="G1PP-1") note+="; G1PP-1 has no self-energy: it equals Koopmans";
    const bool smear=qm->setup&&qm->scf->Fractional();
    if(!ps||smear||orb<0||orb>=ps->nmo[is])row("G1PP_DIAGONAL",name,"","","","NOT_RUN","NOT RUN","","",!ps?"needs a converged SCF with one quantum proton species":smear?"needs integer occupations; SMEAR left fractional ones":"orbital out of range");
    else{
      double corr=0;GAPP g(qm->sys);
      const bool ok=g.Diagonal(diag_method,sidx,sidx,is,is,orb,orb,&corr);
      row("G1PP_DIAGONAL",name,ps->oo[is][orb]>0.5?"REMOVE":"ADD",string(diag_method)+" orbital="+to_string(orb+1),ok?to_string_p(-corr):"",ok?"CONVERGED":"NOT_CONVERGED","NOT CERTIFIED","","",ok?note:"Newton iteration did not converge or hit a singular pole; "+note);
    }
  }
  if(!n){remove((b+"_proton_affinity.csv").c_str());return false;}
  const string table=string("method,spin,process,orbital_or_route,energy_Eh,status,certification,s2_error,source_file,note\n")+o.str();
  qm->results.Add("proton_affinity",table);
  ofstream f((b+"_proton_affinity.csv").c_str());
  f<<table;
  return f.good();
}
