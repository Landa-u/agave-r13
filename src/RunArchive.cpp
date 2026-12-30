#include <dirent.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <climits>
#include <cstdlib>
#include <cstring>
#include <RunArchive.h>
#include <AgaveVersion.h>
#include <QM.h>
#include <SCF.h>
#include <OPT.h>
#include <MPPT.h>
#include <Atom.h>
#include <Basis.h>
#include <Species.h>
#include <Global.h>
#include <EPCFunctional.h>
#include <System.h>
#include <Structure.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <set>

using namespace std;
namespace {
string Quote(const string& s)
{
  if (s.find_first_of(",\"\r\n")==string::npos) return s;
  string out="\"";
  for (char c:s) { if (c=='\"') out+='\"'; out+=c; }
  return out+'\"';
}
vector<string> Split(const string& line)
{
  vector<string> out; string item; bool quoted=false;
  for (size_t i=0;i<line.size();++i) {
    char c=line[i];
    if (c=='\"') {
      if (quoted && i+1<line.size() && line[i+1]=='\"') { item+='\"'; ++i; }
      else quoted=!quoted;
    } else if (c==',' && !quoted) { out.push_back(item); item.clear(); }
    else item+=c;
  }
  out.push_back(item); return out;
}
void Blob(ostream& out,const string& s) { out << s.size() << '\n' << s << '\n'; }
bool Blob(istream& in,string& s)
{
  size_t n=0;
  if (!(in>>n) || n>512*1024*1024 || in.get()!='\n') return false;
  s.resize(n);
  if (n && !in.read(&s[0],n)) return false;
  return in.get()=='\n';
}
string Number(double v) { ostringstream s; s.imbue(locale::classic()); s<<setprecision(17)<<v; return s.str(); }
struct Energy {
  int cycle, run, opt, point;
  string stage;
  map<string,string> values;
};

string TeX(const string& value)
{
  string out;
  for (size_t i=0;i<value.size();++i)
  {
    const char c=value[i];
    switch(c)
    {
      case '\\': out+="\\textbackslash{}"; break;
      case '&': out+="\\&"; break;
      case '%': out+="\\%"; break;
      case '$': out+="\\$"; break;
      case '#': out+="\\#"; break;
      case '_': out+="\\_"; break;
      case '{': out+="\\{"; break;
      case '}': out+="\\}"; break;
      case '~': out+="\\textasciitilde{}"; break;
      case '^': out+="\\textasciicircum{}"; break;
      default: out+=c;
    }
  }
  return out;
}

bool Notable(const vector<string>& row)
{
  for (size_t i=0;i<row.size();++i)
  {
    string upper=row[i];
    transform(upper.begin(),upper.end(),upper.begin(),::toupper);
    if (upper.find("CERTIFIED")!=string::npos || upper=="PASS" ||
        upper.find("WARNING")!=string::npos || upper.find("FAIL")!=string::npos ||
        upper.find("NOT_CERTIFIED")!=string::npos || upper.find("NOT_IMPLEMENTED")!=string::npos ||
        upper.find("NOT_CONVERGED")!=string::npos || upper.find("NOT_AVAILABLE")!=string::npos ||
        upper.find("PARTIAL")!=string::npos ||
        upper.find("CONVERGED")!=string::npos)
      return true;
  }
  return false;
}

enum TeXSection { TEX_SCF,TEX_ANGULAR,TEX_PROPERTIES,TEX_OPT,TEX_TIMERS,TEX_CONDITIONS };

bool HasColumn(const string& text,const string& token)
{
  istringstream lines(text); string header;
  return getline(lines,header) && header.find(token)!=string::npos;
}

bool Belongs(const ResultBlock& block,TeXSection section)
{
  const string& n=block.name;
  const bool angular=n.find("static_")==0 || n.find("angular")!=string::npos;
  const bool properties=n.find("mp2")!=string::npos || n.find("prop")!=string::npos || n.find("delta_scf")==0 || n.find("affinity")!=string::npos ||
                        n.find("green")!=string::npos || n.find("response")!=string::npos;
  const bool opt=n.find("opt_")==0 || n.find("scan_")==0 || n.find("gradient")==0;
  const bool timing=n.find("timing")!=string::npos || n.find("timer")!=string::npos ||
                    HasColumn(block.text,"seconds");
  const bool condition=n.find("convergence")!=string::npos || n.find("certif")!=string::npos ||
                       n.find("diagnostic")!=string::npos || n.find("denominator")!=string::npos ||
                       n.find("spin")!=string::npos;
  if (section==TEX_ANGULAR) return angular;
  if (section==TEX_PROPERTIES) return properties;
  if (section==TEX_OPT) return opt;
  if (section==TEX_TIMERS) return timing;
  if (section==TEX_CONDITIONS) return condition;
  return !angular && !properties && !opt && !timing;
}

bool WriteTeXReport(const string& filename,const string& title,const string& model,
                    const string& warning,const vector<ResultBlock>& blocks,TeXSection section)
{
  ofstream out(filename.c_str());
  if (!out.good()) return false;
  out.imbue(locale::classic());
  out << "\\documentclass[9pt]{article}\n"
      << "\\usepackage[utf8]{inputenc}\n\\usepackage[T1]{fontenc}\n"
      << "\\usepackage[margin=1.4cm,landscape]{geometry}\n"
      << "\\usepackage{longtable,booktabs,xcolor,array}\n"
      << "\\setlength{\\LTleft}{0pt}\\setlength{\\LTright}{0pt}\n"
      << "\\begin{document}\\small\n"
      << "\\section*{" << TeX(title) << "}\n"
      << "\\textbf{AGAVE version:} " << AGAVE_VERSION_NAME
      << "\\quad\\textbf{Result schema:} " << TeX(AGAVE_RESULT_SCHEMA)
      << "\\quad\\textbf{Model:} " << TeX(model.empty()?"UNSPECIFIED":model) << "\\par\n"
      << "\\medskip\\textbf{Legend:} \\textbf{***} marks a convergence, certification, warning, failure, or unavailable result.\\par\n";
  if (!warning.empty()) out << "\\medskip\\textbf{*** WARNING:} " << TeX(warning) << "\\par\n";
  bool wrote=false;
  map<string,vector<string> > known_headers;
  for (size_t ib=0;ib<blocks.size();++ib)
  {
    const ResultBlock& block=blocks[ib];
    if (!Belongs(block,section)) continue;
    istringstream lines(block.text); string line;
    vector<vector<string> > rows; vector<string> header;
    while (getline(lines,line)) if (!line.empty())
    { rows.push_back(Split(line)); }
    if (rows.empty()) continue;
    const string first=rows[0].empty()?string():rows[0][0];
    const bool has_header=!known_headers.count(block.name) || rows[0]==known_headers[block.name] || first=="cycle" || first=="schema_version" || first=="atom_index" ||
                          first=="term" || first=="component" || first=="section" ||
                          first=="species" || first=="point" || first=="step";
    if (has_header)
    {
      header=rows[0];known_headers[block.name]=header;rows.erase(rows.begin());
    }
    else if (known_headers.count(block.name)) header=known_headers[block.name];
    else
    {
      header.resize(rows[0].size());
      for (size_t c=0;c<header.size();++c) header[c]="field_"+to_string(c+1);
    }
    size_t columns=header.size();
    for (size_t r=0;r<rows.size();++r) columns=max(columns,rows[r].size());
    if (columns==0) continue;
    if (header.size()<columns)
      for (size_t c=header.size();c<columns;++c) header.push_back("field_"+to_string(c+1));
    wrote=true;
    out << "\\subsection*{" << TeX(block.name) << "}\n"
        << "\\textit{SCF run " << block.scf_run << ", OPT cycle " << block.opt_cycle
        << ", scan point " << block.scan_point << ".}\\par\\scriptsize\n";
    // Wide scientific schemas are easier to read as one compact key/value
    // card per record.  Narrow schemas remain conventional row tables.
    if (columns>9)
    {
      const size_t displayed=min<size_t>(rows.size(),200);
      for (size_t r=0;r<displayed;++r)
      {
        const bool notable=Notable(rows[r]);
        out << "\\textbf{Record " << r+1 << (notable?" ***":"") << "}\\par\n"
            << "\\begin{longtable}{@{}p{0.30\\textwidth}p{0.66\\textwidth}@{}}\\toprule\n"
            << "Field & Value \\\\ \\midrule\\endhead\n";
        for (size_t c=0;c<columns;++c)
        {
          const string cell=c<rows[r].size()?rows[r][c]:string();
          out << TeX(header[c]) << " & " << (notable?"\\textbf{":"")
              << TeX(cell) << (notable?"}":"") << " \\\\ \n";
        }
        out << "\\bottomrule\\end{longtable}\n";
      }
      if (rows.size()>displayed)
        out << "\\textbf{*** Report view truncated:} " << rows.size()-displayed
            << " additional records remain in the checkpoint and compatibility data export.\\par\n";
    }
    else
    {
      out << "\\begin{longtable}{@{}l";
      for (size_t c=0;c<columns;c++) out << "l";
      out << "@{}}\\toprule\nMark";
      for (size_t c=0;c<columns;c++) out << " & " << TeX(header[c]);
      out << " \\\\ \\midrule\\endhead\n";
      for (size_t r=0;r<rows.size();++r)
      {
        const bool notable=Notable(rows[r]);
        out << (notable?"\\textbf{***}":"");
        for (size_t c=0;c<columns;c++)
        {
          const string cell=c<rows[r].size()?rows[r][c]:string();
          out << " & " << (notable?"\\textbf{":"") << TeX(cell) << (notable?"}":"");
        }
        out << " \\\\ \n";
      }
      out << "\\bottomrule\\end{longtable}\n";
    }
    out << "\\normalsize\n";
  }
  if (!wrote) out << "\\medskip No records were produced for this section.\\par\n";
  out << "\\end{document}\n";
  return out.good();
}
}

RunArchive::RunArchive() { Clear(); }
void RunArchive::Clear()
{
  scf_run=opt_cycle=scan_point=0; optimizing=scanning=false; recording=true;
  model.clear(); initial_state.clear(); blocks.clear(); trajectory.clear(); settings.clear();
}
string RunArchive::ModelWarning(QM* qm)
{
  string w=EPCFunctional::Warning(qm->epc_functional);
  for (size_t i=0;i<qm->sys->species.size();i++)
  {
    const Species *sp=qm->sys->species[i];
    if (sp->type!=POSITRON || !sp->basis) continue;
    // regla de arxiv:2105.06959: el menor exponente debe ser <= 2 eps
    const double z=sp->basis->SmallestExponent();
    if (z<=0.01) continue;
    ostringstream t;
    t << (w.empty()?"":" ") << "Positron basis " << sp->basisname << ": its smallest exponent (" << z
      << ") only covers binding energies above " << fixed << setprecision(0) << 0.5*z*27211.386
      << " meV; weaker binding is lost. Use ET-STANDARD or ET-DIFFUSE.";
    w+=t.str();
  }
  return w;
}
void RunArchive::UpdateModel(QM* qm)
{
  model=qm->adft ? "ADFT" : (string(qm->scf->method)=="Hartree-Fock" ? "HF" : "Hartree");
  if (qm->mppt && qm->mppt->Enabled()) model+="+MP2";
  if (optimizing) model+="+OPT";
  if (scanning) model+="+SCAN";
  if (settings.count("rt_mode")) model+="+RT";
  settings["functional"]=qm->scf->method;
  settings["epc_functional"]=qm->epc_functional;
  settings["model_warning"]=ModelWarning(qm);
}
void RunArchive::Add(const string& name,const string& text)
{
  if (text.empty() || !recording) return;
  ResultBlock b; b.name=name; b.text=text;
  b.scf_run=scf_run; b.opt_cycle=opt_cycle; b.scan_point=scan_point;
  blocks.push_back(b);
}
static int BlockCycle(const string& text)
{
  istringstream in(text); string line;
  while (getline(in,line))
    if (!line.empty() && isdigit((unsigned char)line[0])) return atoi(line.c_str());
  return -1;
}
void RunArchive::CompactRun(int run)
{
  int last=0;
  for (const ResultBlock& b:blocks) if (b.scf_run==run && b.name.compare(0,4,"scf_")==0) last=max(last,BlockCycle(b.text));
  vector<ResultBlock> kept; kept.reserve(blocks.size());
  for (ResultBlock& b:blocks)
  {
    const int c=(b.scf_run==run && b.name.compare(0,4,"scf_")==0) ? BlockCycle(b.text) : -1;
    if (c<0 || c==1 || c%10==0 || c==last) kept.push_back(std::move(b));
  }
  blocks.swap(kept);
}
void RunArchive::CaptureGeometry(QM* qm,bool accepted,const string& reason)
{
  GeometryFrame f;
  f.cycle=opt_cycle; f.scan_point=scan_point; f.energy=qm->scf->OptimizationEnergy();
  if(qm->mppt->Enabled()) { double mp2_energy; std::string why; if(qm->mppt->EvaluateEnergy(mp2_energy,why))f.energy=mp2_energy; }
  f.accepted=accepted; f.scf_converged=qm->scf->Converged();
  f.opt_converged=qm->opt->Converged(); f.reason=reason;
  for (Atom* a:qm->sys->mol->atom) { f.xyz.push_back(a->x); f.xyz.push_back(a->y); f.xyz.push_back(a->z); }
  trajectory.push_back(f);
}

bool RunArchive::WriteCSV(const string& base,string* error) const
{
  ofstream energy((base+".energy.csv").c_str());
  ofstream timers((base+".timers.csv").c_str());
  ofstream cert((base+".certification.csv").c_str());
  if (!energy || !timers || !cert) { if(error)*error="Cannot open result CSVs"; return false; }
  energy.imbue(locale::classic()); timers.imbue(locale::classic()); cert.imbue(locale::classic());
  timers<<"model,"<<Quote(model)<<",,,,,,,,,\ncycle,scope,scan_point,opt_cycle,scf_run,section,field,value,unit,record,status\n";
  cert<<"model,"<<Quote(model)<<",,,,,,,,,,\ncycle,scope,scan_point,opt_cycle,scf_run,criterion,value,threshold,status,unit,record,detail\n";
  map<string,vector<string> > headers;
  vector<Energy> rows; map<string,size_t> index;
  set<string> columns;
  for (const ResultBlock& b:blocks) {
    istringstream lines(b.text); string line; int record=0;
    while (getline(lines,line)) {
      if (line.empty()) continue;
      vector<string> fields=Split(line);
      // Producers print their schema at the first cycle and on fresh runs.
      if (fields[0]=="cycle" || fields[0]=="schema_version" || fields[0]=="atom_index" ||
          fields[0]=="term" || fields[0]=="component" || headers[b.name].empty()) {
        headers[b.name]=fields; continue;
      }
      const vector<string>& h=headers[b.name];
      map<string,string> v;
      for(size_t j=0;j<h.size() && j<fields.size();++j) v[h[j]]=fields[j];
      ++record;
      string cyc=v.count("cycle")?v["cycle"]:(v.count("step")?v["step"]:to_string(b.opt_cycle));
      string scope=b.name.find("mp2")!=string::npos || b.name.find("hf_")==0 ? "MP2" :
                   (b.name.find("propagator_")==0 || b.name.find("delta_scf")==0 || b.name=="proton_affinity" ? "PROPERTIES" :
                   (b.name=="rtadft" ? "RT" : (b.name.find("static_")==0 ? "STATIC" : (b.name.find("scan_")==0 ? "SCAN" : (b.name.find("opt_")==0 ? "OPT" : (b.name.find("gradient")==0 ? "GRADIENT" : "SCF"))))));
      string prefix=cyc+","+scope+","+to_string(b.scan_point)+","+to_string(b.opt_cycle)+","+to_string(b.scf_run);
      bool energy_table=(b.name=="scf_energy_components" || b.name=="scf_pair_interactions" || (b.name=="opt_steps" || b.name=="opt_cycles") || b.name=="mp2_summary" || b.name=="rtadft");
      if (energy_table) {
        const string key=prefix;
        if (!index.count(key)) {
          Energy e; e.cycle=atoi(cyc.c_str()); e.run=b.scf_run; e.opt=b.opt_cycle;
          e.point=b.scan_point; e.stage=scope; index[key]=rows.size(); rows.push_back(e);
        }
        Energy& e=rows[index[key]];
        auto put=[&](const string& name,const string& value) { if (!value.empty()) { e.values[name]=value; columns.insert(name); } };
        if (b.name=="scf_energy_components") {
          put("E_total_Eh",v["total_energy"]); put("V_nuclei_Eh",v["nuclear_repulsion"]);
          const string sp=v["species"]+"_"+v["species_index"];
          const char* names[]={"kinetic","external_potential","self_coulomb","exact_exchange","dft_exchange","same_species_correlation","cross_species_correlation_allocated"};
          for(const char* n:names) {
            // Zero terms are retained when the selected theory evaluates them.
            if ((string(n)=="dft_exchange" || string(n)=="same_species_correlation" || string(n)=="cross_species_correlation_allocated") && model.find("ADFT")!=0) continue;
            put(sp+"_"+n+"_Eh",v[n]);
          }
        } else if(b.name=="scf_pair_interactions") {
          put("J_"+v["type_i"]+"_"+v["species_i"]+"__"+v["type_j"]+"_"+v["species_j"]+"_Eh",v["pair_energy"]);
        } else if(b.name=="mp2_summary") {
          put("E_total_Eh",v["mp2_energy_hartree"]);
          put("E_reference_Eh",v["hf_energy_hartree"]);
          put("E_MP2_correlation_Eh",v["total_correlation_hartree"]);
        } else if(b.name=="rtadft") {
          put("E_total_Eh",v["total_energy"]);
          put("E_field_free_Eh",v["field_free_energy"]);
          put("E_field_coupling_Eh",v["field_coupling_energy"]);
        } else put("E_total_Eh",v["new_energy"]);
      }
      const bool timing=b.name.find("timing")!=string::npos || b.name.find("timers")!=string::npos;
      if(timing) {
        string section=v.count("term")?v["term"]:(v.count("stage")?v["stage"]:b.name);
        for(size_t j=0;j<h.size() && j<fields.size();++j) {
          if(h[j].find("seconds")==string::npos) continue;
          timers<<prefix<<','<<Quote(section)<<','<<Quote(h[j])<<','<<Quote(fields[j])<<",s,"<<record<<",MEASURED\n";
        }
        continue;
      }
      if ((b.name=="opt_steps" || b.name=="opt_cycles") && v.count("seconds"))
        timers<<prefix<<",OPT_STEP,wall_seconds,"<<v["seconds"]<<",s,"<<record<<",MEASURED\n";
      // All diagnostics retain their source name and row identity. Descriptive
      // measurements have INFO status; only explicit tests receive PASS/FAIL.
      if (b.name=="scf_energy_components" || b.name=="scf_pair_interactions" || b.name=="mp2_pair_contributions" || b.name=="mp2_amplitudes" || b.name=="mp2_spin_channels" || b.name=="static_operator_matrices" || b.name=="angular_clusters" || b.name=="angular_radial" ||
          b.name=="propagator_fock" || b.name=="propagator_routes" || b.name=="propagator_poles") continue;   // data tables, not criteria
      string detail;
      for(const char* k:{"species_index","species","spin","sector","contact","atom_index","term","origin_atom"})
        if(v.count(k)) detail+=string(k)+"="+v[k]+";";
      for(size_t j=0;j<h.size() && j<fields.size();++j) {
        if(h[j]=="cycle" || h[j]=="schema_version") continue;
        string status="INFO",threshold;
        if(h[j].find("pass")!=string::npos || h[j]=="certified" || h[j]=="converged") status=fields[j]=="1"?"PASS":"FAIL";
        if(h[j]=="status" || h[j]=="classification") status=fields[j];
        if(v.count(h[j]+"_tolerance")) threshold=v[h[j]+"_tolerance"];
        if(v.count("threshold") && h[j]=="value") { threshold=v["threshold"]; status=v["status"]; }
        cert<<prefix<<','<<Quote(b.name+"."+h[j])<<','<<Quote(fields[j])<<','<<Quote(threshold)<<','<<Quote(status)<<','<<Quote(v["unit"])<<','<<record<<','<<Quote(detail)<<'\n';
      }
    }
  }
  vector<string> ordered={"E_total_Eh"};
  for(const string& c:columns) if(c!="E_total_Eh") ordered.push_back(c);
  energy<<"model,"<<Quote(model); for(size_t i=2;i<ordered.size()+5;++i)energy<<','; energy<<'\n';
  energy<<"cycle,scope,scan_point,opt_cycle,scf_run"; for(const string& c:ordered)energy<<','<<Quote(c); energy<<'\n';
  for(const Energy& e:rows) {
    energy<<e.cycle<<','<<e.stage<<','<<e.point<<','<<e.opt<<','<<e.run;
    for(const string& c:ordered) { energy<<','; auto it=e.values.find(c); if(it!=e.values.end())energy<<it->second; }
    energy<<'\n';
  }
  energy.flush(); timers.flush(); cert.flush();
  const bool ok=energy.good()&&timers.good()&&cert.good();
  if(!ok && error)*error="Failed while writing result CSVs";
  return ok;
}

bool RunArchive::WriteTeX(const string& base,string* error) const
{
  struct Report { const char *suffix,*title; TeXSection section; };
  const Report reports[]={
    {".scf.tex","SCF results",TEX_SCF},
    {".angular.tex","Angular and static analysis",TEX_ANGULAR},
    {".properties.tex","Properties and post-SCF results",TEX_PROPERTIES},
    {".opt.tex","Optimization and relaxed scans",TEX_OPT},
    {".timers.tex","Computation timers",TEX_TIMERS},
    {".conditions.tex","Convergence and certification",TEX_CONDITIONS}
  };
  const map<string,string>::const_iterator found=settings.find("model_warning");
  const string warning=found==settings.end() ? string() : found->second;
  bool ok=true;
  for (size_t i=0;i<sizeof(reports)/sizeof(reports[0]);++i)
    ok=WriteTeXReport(base+reports[i].suffix,reports[i].title,model,warning,blocks,reports[i].section) && ok;
  if (!ok && error) *error="Failed while writing one or more LaTeX result reports";
  return ok;
}

void RunArchive::Write(ostream& out) const
{
  out<<"RUN_ARCHIVE " << AGAVE_RUN_ARCHIVE_SCHEMA << "\n";
  Blob(out,AGAVE_VERSION_NAME); Blob(out,model); Blob(out,initial_state);
  out<<scf_run<<' '<<opt_cycle<<' '<<scan_point<<' '<<optimizing<<' '<<scanning<<'\n';
  out<<settings.size()<<'\n'; for(const auto& s:settings) { Blob(out,s.first); Blob(out,s.second); }
  out<<blocks.size()<<'\n'; for(const auto& b:blocks) { Blob(out,b.name); Blob(out,b.text); out<<b.scf_run<<' '<<b.opt_cycle<<' '<<b.scan_point<<'\n'; }
  out<<trajectory.size()<<'\n';
  for(const auto& f:trajectory) {
    out<<f.cycle<<' '<<f.scan_point<<' '<<Number(f.energy)<<' '<<f.scf_converged<<' '<<f.opt_converged<<' '<<f.accepted<<'\n'; Blob(out,f.reason);
    for(const vector<double>* v:{&f.xyz,&f.targets,&f.achieved}) { out<<v->size(); for(double x:*v)out<<' '<<Number(x); out<<'\n'; }
  }
  out<<"END_RUN_ARCHIVE\n";
}
bool RunArchive::Read(istream& in,string* error)
{
  RunArchive next; string tag; int version=0; size_t n=0;
  bool ok=bool(in>>tag>>version) && tag=="RUN_ARCHIVE" && (version==1 || version==2);
  string producer_version;
  if (ok && version>=2) ok=Blob(in,producer_version);
  ok=ok && Blob(in,next.model) && Blob(in,next.initial_state);
  if (version>=2) next.settings["producer_version"]=producer_version;
  ok=ok && bool(in>>next.scf_run>>next.opt_cycle>>next.scan_point>>next.optimizing>>next.scanning);
  auto count=[&]() { return bool(in>>n) && n<=1000000; };
  ok=ok && count();
  for(size_t i=0;ok && i<n;++i) { string k,v; ok=Blob(in,k)&&Blob(in,v); next.settings[k]=v; }
  ok=ok && count();
  for(size_t i=0;ok && i<n;++i) { ResultBlock b; ok=Blob(in,b.name)&&Blob(in,b.text)&&bool(in>>b.scf_run>>b.opt_cycle>>b.scan_point); if(ok)next.blocks.push_back(b); }
  ok=ok && count();
  for(size_t i=0;ok && i<n;++i) {
    GeometryFrame f; ok=bool(in>>f.cycle>>f.scan_point>>f.energy>>f.scf_converged>>f.opt_converged>>f.accepted)&&isfinite(f.energy)&&Blob(in,f.reason);
    for(vector<double>* v:{&f.xyz,&f.targets,&f.achieved}) { size_t m=0; ok=ok && bool(in>>m) && m<=3000000; if(!ok)break; v->resize(m); for(double& x:*v) { ok=bool(in>>x)&&isfinite(x); if(!ok)break; } }
    if(ok)next.trajectory.push_back(f);
  }
  ok=ok && bool(in>>tag) && tag=="END_RUN_ARCHIVE";
  if(!ok) { if(error)*error="Malformed or truncated calculation archive"; return false; }
  *this=next; return true;
}
namespace {
bool CopyFile(const string& from,const string& to)
{
  ifstream in(from.c_str(),ios::binary); if(!in.good()) return false;
  ofstream out(to.c_str(),ios::binary); out<<in.rdbuf(); return out.good();
}
bool Exists(const string& p) { struct stat st; return stat(p.c_str(),&st)==0; }
string Safe(string n) { for(char& c:n) if(!isalnum((unsigned char)c) && c!='_' && c!='-') c='_'; return n; }
}

bool RunArchive::ExportTables(const string& prefix,bool overwrite,string* error,const set<string>* keep) const
{
  vector<string> order; map<string,vector<const ResultBlock*> > by;
  for(const ResultBlock& b:blocks) { if(!by.count(b.name)) order.push_back(b.name); by[b.name].push_back(&b); }
  bool ok=true;
  for(const string& n:order) {
    const vector<const ResultBlock*>& v=by[n];
    // Several SCF runs / OPT cycles / scan points under one name get their context as columns; a single run is the producer's text unchanged.
    bool multi=false;
    for(const ResultBlock* b:v) multi=multi || b->scf_run!=v[0]->scf_run || b->opt_cycle!=v[0]->opt_cycle || b->scan_point!=v[0]->scan_point;
    const string first=v[0]->text, header=first.substr(0,first.find('\n')+1);
    string text;
    for(size_t i=0;i<v.size();++i) {
      const bool repeated=i>0 && v[i]->text.compare(0,header.size(),header)==0;
      istringstream lines(repeated?v[i]->text.substr(header.size()):v[i]->text); string line; bool head=(i==0);
      while(getline(lines,line)) {
        text+=line;
        if(multi) text+=head?string(",scf_run,opt_cycle,scan_point"):","+to_string(v[i]->scf_run)+","+to_string(v[i]->opt_cycle)+","+to_string(v[i]->scan_point);
        text+='\n'; head=false;
      }
    }
    const string file=prefix+"_"+Safe(n)+".csv";
    if(!overwrite && ((keep && keep->count(file)) || (!keep && Exists(file)))) continue;
    ofstream out(file.c_str(),ios::binary); out<<text; ok=out.good() && ok;
  }
  if(!ok && error) *error="Failed while exporting tables to "+prefix+"_*.csv";
  return ok;
}

bool RunArchive::SaveAll(const string& prefix,const string& input_file,bool zip,const string& outdir_in,string* error) const
{
  const size_t slash=prefix.rfind('/');
  const string parent=slash==string::npos?string("."):prefix.substr(0,slash), base=slash==string::npos?prefix:prefix.substr(slash+1);
  string outdir=outdir_in.empty()?prefix+"_resultados":outdir_in;
  while(outdir.size()>1 && outdir[outdir.size()-1]=='/') outdir.erase(outdir.size()-1);
  if(outdir.find('\'')!=string::npos || parent.find('\'')!=string::npos) { if(error)*error="Quote in path"; return false; }
  mkdir(outdir.c_str(),0755);
  if(!Exists(outdir)) { if(error)*error="Cannot create "+outdir; return false; }
  {   // never write into the directory the results are read from: the copy would truncate its own sources
    char a[PATH_MAX],b[PATH_MAX];
    if(realpath(outdir.c_str(),a) && realpath(parent.c_str(),b) && strcmp(a,b)==0) { if(error)*error="Output directory is the results directory; choose another one"; return false; }
  }
  bool ok=true; set<string> copied;
  if(DIR* d=opendir(parent.c_str())) {   // originals first: logs, summaries, .agvchk, .xyz
    while(dirent* e=readdir(d)) {
      const string n=e->d_name;
      if(n.compare(0,base.size(),base)!=0 || n.size()==base.size() || (n[base.size()]!='.' && n[base.size()]!='_')) continue;
      if(n.compare(0,base.size()+11,base+"_resultados")==0) continue;   // an earlier folder or zip of this same export
      const string from=parent+"/"+n; struct stat st;
      if(stat(from.c_str(),&st)!=0 || !S_ISREG(st.st_mode)) continue;
      ok=CopyFile(from,outdir+"/"+n) && ok; copied.insert(outdir+"/"+n);
    }
    closedir(d);
  }
  const string out_prefix=outdir+"/"+base;
  if(!input_file.empty() && !copied.count(out_prefix+".inp")) ok=CopyFile(input_file,out_prefix+".inp") && ok;
  // Regenerate from the archive everything the run did not leave on disk; files of this run are never overwritten, files of an older export are.
  ok=ExportTables(out_prefix,false,error,&copied) && ok;
  if(!copied.count(out_prefix+".certification.csv")) ok=WriteCSV(out_prefix,error) && ok;
  if(!copied.count(out_prefix+".scf.tex")) ok=WriteTeX(out_prefix,error) && ok;
  if(zip) {   // shortcut: the zip binary, no library; upgrade if the GUI must run where zip is missing
    const size_t cut=outdir.rfind('/');
    const string dirname=outdir.substr(cut==string::npos?0:cut+1);
    const string up=cut==string::npos?string("."):(cut==0?string("/"):outdir.substr(0,cut));
    if(outdir.find('\'')!=string::npos || dirname.empty()) { if(error)*error="Bad zip path"; return false; }
    const string cmd="cd '"+up+"' && rm -f './"+dirname+".zip' && zip -qr './"+dirname+".zip' './"+dirname+"'";
    if(system(cmd.c_str())!=0) { if(error)*error="zip failed or is not installed"; ok=false; }
  }
  if(!ok && error && error->empty()) *error="Failed while saving all results to "+outdir;
  return ok;
}

bool RunArchive::ReadFromCheckpoint(const string& path,RunArchive& out,string* error)
{
  ifstream in(path.c_str(),ios::binary);
  if(!in.good()) { if(error)*error="Cannot open "+path; return false; }
  string line; streampos at;
  while(at=in.tellg(),getline(in,line)) if(line.compare(0,12,"RUN_ARCHIVE ")==0) { in.seekg(at); return out.Read(in,error); }
  if(error)*error="No run archive in "+path;
  return false;
}

ResultTable::ResultTable(QM* q,const string& n,ios_base::openmode):qm(q),name(n),closed(false) { imbue(locale::classic()); }
ResultTable::~ResultTable() { close(); }
void ResultTable::close() { if(!closed && qm) { qm->results.Add(name,str()); closed=true; } }
