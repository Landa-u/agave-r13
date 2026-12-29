#include <cmath>
#include <algorithm>
#include <cstdint>
#include <locale>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <set>
#include <sstream>
#include <iostream>
#include <string>
#include <vector>
#include <unistd.h>

#include <Array.h>
#include <AgaveVersion.h>
#include <Atom.h>
#include <Basis.h>
#include <Checkpoint.h>
#include <Element.h>
#include <Global.h>
#include <Matrix.h>
#include <MPPT.h>
#include <OPT.h>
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
void SetError(string *error,const string& text) { if (error) *error=text; }

string Trim(const string& value)
{
  const size_t first=value.find_first_not_of(" \t\r\n");
  if (first==string::npos) return string();
  const size_t last=value.find_last_not_of(" \t\r\n");
  return value.substr(first,last-first+1);
}

string BasisLibraryPath()
{
  const char* candidates[5]={getenv("AGAVE_BASIS"),getenv("AGAVE_BASIS_FILE"),
                             "./BASIS","../BASIS","/usr/local/BASIS"};
  for (int i=0;i<5;i++) if (candidates[i])
  { ifstream test(candidates[i]); if (test.good()) return string(candidates[i]); }
  return string("/usr/local/BASIS");
}

string GeometryFingerprint(const Structure *mol)
{
  ostringstream canonical;
  canonical.imbue(std::locale::classic());
  canonical << setprecision(17) << mol->atom.size() << ' ';
  for (size_t i=0;i<mol->atom.size();i++)
  {
    const Atom *a=mol->atom[i];
    canonical << a->atomic_number << ' ' << a->label << ' ' << a->zeff << ' '
              << a->x << ' ' << a->y << ' ' << a->z << ' ';
  }
  const string bytes=canonical.str();
  uint64_t hash=UINT64_C(14695981039346656037);
  for (size_t i=0;i<bytes.size();i++) { hash^=static_cast<unsigned char>(bytes[i]); hash*=UINT64_C(1099511628211); }
  ostringstream out;
  out << "fnv1a64:" << hex << setw(16) << setfill('0') << hash;
  return out.str();
}

bool LibraryContains(const string& library,const string& element,const string& basis)
{
  ifstream in(library.c_str()); if (!in.good()) return false;
  string line,wanted="-"+element+" "+basis;
  while (getline(in,line))
  {
    if (Trim(line)==wanted) return true;
    if (line.find("-"+element)!=1) continue;
    istringstream tokens(line); string token;
    while (tokens>>token) if (token==basis || token=="("+basis+")") return true;
  }
  return false;
}

void WriteMatrix(ostream& out,const char *name,Matrix *m)
{
  if (!m) { out << "MATRIX " << name << " 0 0\n"; return; }
  out << "MATRIX " << name << " " << m->NRow() << " " << m->NCol() << "\n";
  out << setprecision(17);
  for (int i=0;i<m->NRow();i++)
    for (int j=0;j<m->NCol();j++) out << (*m)(i,j) << (j+1==m->NCol()?'\n':' ');
}

bool ReadMatrix(istream& in,const string& expected,Matrix *target,string *error)
{
  string tag,name; int nr=0,nc=0;
  if (!(in>>tag>>name>>nr>>nc) || tag!="MATRIX" || name!=expected)
  { SetError(error,"Expected MATRIX "+expected); return false; }
  if (!target || nr!=target->NRow() || nc!=target->NCol())
  { SetError(error,"Checkpoint matrix dimension mismatch for "+expected); return false; }
  for (int i=0;i<nr;i++) for (int j=0;j<nc;j++)
  { double value; if (!(in>>value)) { SetError(error,"Truncated matrix "+expected); return false; } (*target)(i,j)=value; }
  return true;
}

struct PrimitiveData { double z,d; };
struct ShellData { int n,l; vector<PrimitiveData> primitive; };
struct BasisRecord { int type,atomic_number; string name; vector<ShellData> shell; };

vector<BasisRecord> CollectBasisRecords(QM *qm)
{
  vector<BasisRecord> records; set<string> seen;
  if (!qm || !qm->sys) return records;
  for (size_t is=0;is<qm->sys->species.size();is++)
  {
    Species *sp=qm->sys->species[is];
    if (!sp || !sp->basis) continue;
    for (size_t ia=0;ia<sp->basis->set.size();ia++)
    {
      Set *bs=sp->basis->set[ia];
      const bool proton_template=!qm->sys->HydrogenModelActive() &&
        qm->sys->QuantumHydrogensAll() &&
        (sp->type==PROTON || sp->type==HYDROGEN);
      if (proton_template && bs->shell.empty()) continue;
      const int z=proton_template ? 7 : sp->basis->mol->atom[ia]->atomic_number;
      ostringstream key; key << sp->type << ':' << z << ':' << sp->basisname;
      if (!seen.insert(key.str()).second) continue;
      BasisRecord r; r.type=(int)sp->type; r.atomic_number=z; r.name=sp->basisname;
      for (size_t ish=0;ish<bs->shell.size();ish++)
      {
        Shell *sh=bs->shell[ish]; ShellData sd; sd.n=sh->n; sd.l=sh->l;
        const double norm=std::pow(2.0,double(sh->l))*std::pow(2.0/M_PI,0.75);
        for (size_t ip=0;ip<sh->z.size();ip++)
        {
          PrimitiveData pd; pd.z=sh->z[ip];
          pd.d=proton_template ? sh->input_d[ip] : sh->d[ip]/(norm*std::pow(sh->z[ip],(2.0*sh->l+3.0)*0.25));
          sd.primitive.push_back(pd);
        }
        r.shell.push_back(sd);
      }
      records.push_back(r);
    }
  }
  return records;
}

bool WriteTemporaryBasis(const vector<BasisRecord>& records,string& path,string *error)
{
  char pattern[]="/tmp/agave_checkpoint_basis_XXXXXX";
  int fd=mkstemp(pattern);
  if (fd<0) { SetError(error,"Cannot create temporary embedded basis library"); return false; }
  close(fd); path=pattern;
  ofstream out(path.c_str());
  if (!out.good()) { unlink(path.c_str()); SetError(error,"Cannot write temporary embedded basis library"); return false; }
  out << setprecision(17);
  for (size_t ir=0;ir<records.size();ir++)
  {
    const BasisRecord& r=records[ir];
    out << " -" << (r.type==POSITRON ? "POSITRON" : ELEMENT_NAME[r.atomic_number]) << " " << r.name << "\n";
    out << r.shell.size() << "\n";
    for (size_t is=0;is<r.shell.size();is++)
    {
      const ShellData& sh=r.shell[is];
      out << sh.n << " " << sh.l << " " << sh.primitive.size() << "\n";
      for (size_t ip=0;ip<sh.primitive.size();ip++)
        out << sh.primitive[ip].z << " " << sh.primitive[ip].d << "\n";
    }
  }
  return out.good();
}

bool EmbeddedContains(const vector<BasisRecord>& records,int type,int z,const string& basis)
{
  for (size_t i=0;i<records.size();i++)
    if (records[i].type==type && records[i].atomic_number==z && records[i].name==basis) return true;
  return false;
}
}

// estados td-dft (bloque opcional): orbitales, amplitudes x,y y dipolo por estado
static void WriteExcited(ostream& out,const ExcitedStates& e)
{
  out << "EXCITED " << e.no << ' ' << e.nv << ' ' << e.nbas << ' ' << e.triplet << ' ' << e.Count() << "\n" << setprecision(17);
  for (double v:e.c) out << v << '\n';
  for (int n=0;n<e.Count();n++)
    for (const vector<double>* list:{&e.x[n],&e.y[n],&e.dipole[n]})
      for (size_t i=0;i<list->size();i++) out << (*list)[i] << (i+1==list->size()?'\n':' ');
  out << "ENDEXCITED\n";
}

static bool ReadExcited(istream& in,ExcitedStates& e,int nbas)
{
  int ns=0; string tag;
  if (!(in>>e.no>>e.nv>>e.nbas>>e.triplet>>ns) || e.no<1 || e.nv<1 || e.nbas!=nbas || e.no+e.nv>nbas
      || ns<1 || ns>(long long)e.no*e.nv) return false;
  e.c.resize(size_t(nbas)*(e.no+e.nv));
  for (double& v:e.c) if (!(in>>v)) return false;
  for (int n=0;n<ns;n++)
  {
    e.x.push_back(vector<double>(size_t(e.no)*e.nv)); e.y.push_back(e.x.back()); e.dipole.push_back(vector<double>(3));
    for (vector<double>* list:{&e.x[n],&e.y[n],&e.dipole[n]}) for (double& v:*list) if (!(in>>v)) return false;
  }
  return bool(in>>tag) && tag=="ENDEXCITED";
}

bool Checkpoint::Save(QM *qm,const char *filename,string *error)
{
  if (!qm || !qm->sys || !qm->sys->mol || !filename)
  { SetError(error,"No calculation is available"); return false; }
  string pattern=string(filename)+".tmp.XXXXXX";
  vector<char> temporary(pattern.begin(),pattern.end()); temporary.push_back('\0');
  int fd=mkstemp(temporary.data());
  if (fd<0) { SetError(error,"Cannot create checkpoint temporary file"); return false; }
  close(fd);
  ofstream out(temporary.data()); out.imbue(locale::classic());
  bool ok=WriteState(qm,out,true,error); out.flush(); ok=ok && out.good(); out.close();
  if (ok && rename(temporary.data(),filename)!=0) { ok=false; SetError(error,"Cannot install completed checkpoint"); }
  if (!ok) unlink(temporary.data());
  return ok;
}

bool Checkpoint::CaptureInitial(QM* qm,string* error)
{
  if (!qm->results.initial_state.empty()) return true;
  ostringstream out; out.imbue(locale::classic());
  if (!WriteState(qm,out,false,error)) return false;
  qm->results.initial_state=out.str();
  return true;
}

bool Checkpoint::RestoreInitial(QM* qm,string* error)
{
  if (qm->results.initial_state.empty()) { SetError(error,"No initial state in this checkpoint"); return false; }
  RunArchive saved=qm->results;
  istringstream in(saved.initial_state); in.imbue(locale::classic());
  bool ok=ReadState(qm,in,error);
  qm->results=saved;
  return ok;
}

bool Checkpoint::WriteState(QM* qm,ostream& out,bool history,string* error)
{
  if (!qm || !qm->setup || !qm->sys || !qm->sys->mol) { SetError(error,"Calculation has no reconstructible field state"); return false; }
  out << "AGAVE_VISUAL_CHECKPOINT " << AGAVE_CHECKPOINT_SCHEMA << "\n";
  out << "AGAVE_VERSION " << AGAVE_VERSION_NAME << "\n";
  out << "FEATURE_SCHEMA 1 SCF MP2_SPIN_CHANNELS ANGULAR OPT TEX_REPORTS\n";
  out << "METHOD " << qm->scf->method << "\n";
  SCF* scf=qm->scf;
  out << setprecision(17) << "SCF_SETTINGS " << scf->Tolerance() << ' ' << scf->DensityTolerance()
      << ' ' << scf->ResidualTolerance() << ' ' << scf->FitTolerance() << ' ' << scf->MinMaxTolerance()
      << ' ' << scf->Mixing() << ' ' << scf->MaxCycles() << ' ' << scf->DIISEnabled()
      << ' ' << scf->DIISStart() << ' ' << scf->DIISSize() << ' ' << scf->FockDampingEnabled()
      << ' ' << scf->ScreeningEnabled() << ' ' << scf->ScreeningTolerance() << ' ' << scf->ParallelIntegrals()
      << ' ' << qm->grid_radial << ' ' << qm->grid_angular << ' ' << qm->grid_block_size << "\n";
  qm->opt->WriteSettings(out);
  if (scf->level_shift>0.0 || scf->smear_width>0.0 || !scf->rescue)
    out << "SCF_OPTIONS " << scf->level_shift << ' ' << scf->smear_width << ' ' << scf->rescue << "\n";
  if (qm->grid_euler) out << "GRID_RADIAL EULER-MACLAURIN\n";
  // The stored Fock may be the DIIS/damped working Fock for the next step;
  // record the physical pre-extrapolation energy reported for this cycle.
  out << setprecision(17) << "ENERGY " << qm->scf->PhysicalEnergy() << "\n";
  out << "CONVERGED " << (qm->scf->Converged()?1:0) << "\n";
  out << "CYCLE " << qm->scf->Cycle() << "\n";
  out << "FAILED " << (qm->scf->Failed()?1:0) << "\n";
  out << "TERMINATION " << (qm->scf->Failed()?qm->scf->FailureReason():(qm->scf->Converged()?"CERTIFIED":"NOT_CERTIFIED")) << "\n";
  out << "EPC " << qm->epc_functional << "\n";
  out << "PROTON_EXACT_EXCHANGE " << (qm->scf->ProtonExactExchange()?1:0) << "\n";
  out << "PROTON_X " << qm->scf->ProtonExchangeModel() << "\n";
  out << "PROTON_C " << qm->scf->ProtonCorrelationModel() << "\n";
  out << "REFERENCE_MODE " << qm->scf->ReferenceModeName() << "\n";
  if (qm->mppt) qm->mppt->WriteCheckpoint(out);
  out << "THERMAL " << (qm->scf->MerminEnabled()?1:0) << " " << qm->scf->MerminEnsembleName()
      << " " << qm->scf->MerminSpinConstraintName() << " " << qm->scf->MerminTemperature()
      << " " << qm->scf->MerminChemicalPotential(ALPHA) << " " << qm->scf->MerminChemicalPotential(BETA)
      << " " << qm->scf->MerminEntropy() << " " << qm->scf->MerminFreeEnergy()
      << " " << qm->scf->MerminGrandPotential() << "\n";
  out << "AUXILIARY " << qm->sys->AuxiliaryBasisName() << " " << qm->sys->auxiliary_metric_threshold << "\n";
  qm->scf->WriteCheckpointTiming(out);
  out << "PROTON_MODEL " << qm->sys->ProtonBasisPlacement() << ' '
      << (qm->sys->HydrogenModelActive()?"NONE":qm->sys->QuantumHydrogensMode())
      << ' ' << qm->sys->ProtonFixedTemplate() << "\n";
  string hydrogen_basis="-";
  for (size_t i=0;i<qm->sys->species.size();i++)
    if (qm->sys->species[i]->type==HYDROGEN)
    { hydrogen_basis=qm->sys->species[i]->basisname; break; }
  out << "HYDROGEN_MODEL " << (qm->sys->HydrogenModelActive()?1:0) << ' '
      << qm->sys->HydrogenWavefunction() << ' ' << hydrogen_basis << ' '
      << (qm->sys->HydrogenModelActive()?1:0) << "\n";
  out << "PROTON_GEOMETRY_HASH " << GeometryFingerprint(qm->sys->mol) << "\n";
  const vector<int> owners=qm->sys->QuantumHydrogenOwners();
  out << "HYDROGEN_SELECTED " << owners.size();
  for (size_t i=0;i<owners.size();i++) out << ' ' << owners[i];
  out << "\n";
  out << "PROTON_OWNERS " << owners.size() << "\n";
  for (size_t i=0;i<owners.size();i++)
  {
    const Atom *a=qm->sys->mol->atom[owners[i]];
    out << "PROTON_OWNER " << owners[i] << ' ' << a->x << ' ' << a->y << ' ' << a->z << "\n";
  }
  int proton_bases=0;
  for (size_t i=0;i<qm->sys->species.size();i++)
    if (qm->sys->species[i]->type==PROTON || qm->sys->species[i]->type==HYDROGEN) proton_bases++;
  out << "PROTON_BASES " << proton_bases << "\n";
  for (size_t i=0;i<qm->sys->species.size();i++)
  {
    const Species *sp=qm->sys->species[i];
    if (sp->type!=PROTON && sp->type!=HYDROGEN) continue;
    const string hash=sp->type==HYDROGEN && qm->sys->HydrogenModelActive()
      ? sp->basis->nuclear_basis_hash : sp->basis->proton_template_hash;
    out << "PROTON_BASIS " << sp->type << ' ' << sp->basis->nco << ' '
        << (hash.empty()?"-":hash) << "\n";
  }
  out << "NATOM " << qm->sys->mol->Natom() << "\n";
  for (int i=0;i<qm->sys->mol->Natom();i++)
  { Atom *a=qm->sys->mol->atom[i]; out << "ATOM " << a->atomic_number << " " << a->x << " " << a->y << " " << a->z << " " << a->label << " " << a->zeff << "\n"; }

  const vector<BasisRecord> records=CollectBasisRecords(qm);
  out << "NBASISRECORDS " << records.size() << "\n";
  for (size_t ir=0;ir<records.size();ir++)
  {
    const BasisRecord& r=records[ir];
    out << "BASISRECORD " << r.type << " " << r.atomic_number << " " << r.name << " " << r.shell.size() << "\n";
    for (size_t is=0;is<r.shell.size();is++)
    {
      const ShellData& sh=r.shell[is];
      out << "SHELL " << sh.n << " " << sh.l << " " << sh.primitive.size() << "\n";
      for (size_t ip=0;ip<sh.primitive.size();ip++) out << sh.primitive[ip].z << " " << sh.primitive[ip].d << "\n";
    }
    out << "ENDBASISRECORD\n";
  }

  out << "NSPECIES " << qm->sys->species.size() << "\n";
  for (size_t is=0;is<qm->sys->species.size();is++)
  {
    Species *sp=qm->sys->species[is]; const int nbas=sp->basis?sp->basis->nco:0;
    out << "SPECIES " << sp->type << " " << sp->basisname << " " << sp->ParticleTarget(0) << " " << sp->ParticleTarget(1) << " " << sp->nspin << " " << nbas << "\n";
    for (int spin=0;spin<sp->nspin;spin++)
    {
      out << "SPIN " << spin << " " << sp->nmo[spin] << "\nMOE";
      for (int i=0;i<sp->nmo[spin];i++) out << " " << sp->moe[spin][i];
      out << "\n";
      out << "OCC";
      for (int i=0;i<sp->nmo[spin];i++) out << " " << sp->oo[spin][i];
      out << "\n";
      const int naux=(sp->auxis ? sp->auxis->nco : 0);
      out << "AUXCOEFF " << naux;
      for (int i=0;i<naux;i++) out << " " << (sp->x[spin]?sp->x[spin]->values[i]:0.0);
      for (int i=0;i<naux;i++) out << " " << (sp->z[spin]?sp->z[spin]->values[i]:0.0);
      out << "\n";
      ostringstream p,c,f; p<<"P"<<spin; c<<"C"<<spin; f<<"F"<<spin;
      WriteMatrix(out,p.str().c_str(),sp->P[spin]); WriteMatrix(out,c.str().c_str(),sp->C[spin]); WriteMatrix(out,f.str().c_str(),sp->F[spin]);
      const Matrix* ft=sp->TrueFock(spin); out << "FTRUE " << (ft?1:0) << "\n";   // Fock real, solo ROKS
      if (ft) WriteMatrix(out,("FT"+to_string(spin)).c_str(),const_cast<Matrix*>(ft));
      out << "ENDSPIN\n";
    }
    const int* st=sp->response_status;
    if (sp->FUKUIL || sp->FUKUIR || st[0] || st[1] || st[2])   // respuesta de adpt: opcional
    {
      const bool l=sp->FUKUIL && st[0]!=2, r=sp->FUKUIR && st[1]!=2, p=st[2]!=2;
      out << "RESPONSEFIELDS " << l << " " << r << " " << p << " " << sp->global_softness
          << " " << st[0] << " " << st[1] << " " << st[2] << "\n";
      if (l) WriteMatrix(out,"FUKUIL",sp->FUKUIL);
      if (r) WriteMatrix(out,"FUKUIR",sp->FUKUIR);
      if (p) for (int spin=0;spin<sp->nspin;spin++) WriteMatrix(out,("RESP"+to_string(spin)).c_str(),sp->P1[spin]);
    }
    if (history && sp->excited.Count() && sp->excited.revision==qm->sys->field_revision) WriteExcited(out,sp->excited);
    out << "ENDSPECIES\n";
  }
  if (!qm->results.settings.count("checkpoint_schema")) qm->results.settings["response_schema"]="1";   // sin la clave: archivo anterior
  if (history) qm->results.Write(out); else RunArchive().Write(out);
  out << "ENDCHECKPOINT\n";
  if (!out.good()) { SetError(error,"Failed while writing checkpoint"); return false; }
  return true;
}

// cabecera de RESPONSEFIELDS: 7 campos, o los 3 del formato sin estados
static bool ResponseHeader(istream& in,int& l,int& r,int& p,double& soft,int* st)
{
  string line,word; getline(in,line);
  istringstream count(line); int n=0; while (count>>word) n++;
  istringstream h(line); h.imbue(locale::classic());
  st[0]=st[1]=st[2]=0; p=1;
  if (n==3) return bool(h>>l>>r>>soft);
  return n==7 && bool(h>>l>>r>>p>>soft>>st[0]>>st[1]>>st[2]);
}

bool Checkpoint::Load(QM *qm,const char *filename,string *error)
{
  if (!qm || !qm->sys || !qm->sys->mol || !filename) { SetError(error,"Invalid checkpoint target"); return false; }
  ifstream in(filename); if (!in.good()) { SetError(error,"Cannot open checkpoint"); return false; }
  in.imbue(locale::classic());
  return ReadState(qm,in,error);
}

bool Checkpoint::ReadState(QM* qm,istream& in,string* error)
{
  string tag; int version=0;
  if (!(in>>tag>>version) || tag!="AGAVE_VISUAL_CHECKPOINT" || version!=AGAVE_CHECKPOINT_SCHEMA)
  { SetError(error,"Unsupported checkpoint format: only schema "+to_string(AGAVE_CHECKPOINT_SCHEMA)); return false; }
  string checkpoint_producer="LEGACY",checkpoint_features;
  int checkpoint_feature_schema=0;
  if (version>=11)
  {
    if (!(in>>tag>>checkpoint_producer) || tag!="AGAVE_VERSION" ||
        !(in>>tag>>checkpoint_feature_schema) || tag!="FEATURE_SCHEMA")
    { SetError(error,"Invalid R10.1 checkpoint identity"); return false; }
    getline(in,checkpoint_features);checkpoint_features=Trim(checkpoint_features);
  }
  if (qm->mppt) qm->mppt->configuration=MP2Configuration();
  string method,auxiliary_basis="AUTO",epc="NONE",ensemble="DISABLED",spin_constraint="FIXED",termination="";
  string proton_x_model="EXACT",proton_c_model="NONE",reference_mode="AUTO";
  double energy=0.0,auxiliary_threshold=1.0e-10,temperature=0.0,mua=0.0,mub=0.0,sentropy=0.0,free_energy=0.0,omega=0.0;
  int converged=0,natom=0,saved_cycle=0,saved_failed=0,proton_x=1,thermal_on=0;
  if (!(in>>tag>>method) || tag!="METHOD") { SetError(error,"Missing checkpoint method"); return false; }
  if (version>=10) {
    double et,dt,rt,ft,mt,mix,screen_tol; int maxc,diis,start,size,damping,screen,parallel,nr,na,nb;
    if (!(in>>tag>>et>>dt>>rt>>ft>>mt>>mix>>maxc>>diis>>start>>size>>damping>>screen>>screen_tol>>parallel>>nr>>na>>nb)
        || tag!="SCF_SETTINGS" || !qm->SetGridConfig(nr,na,nb)) { SetError(error,"Invalid SCF settings"); return false; }
    qm->scf->SetTolerance(et); qm->scf->SetDensityTolerance(dt); qm->scf->SetResidualTolerance(rt);
    qm->scf->SetFitTolerance(ft); qm->scf->SetMinMaxTolerance(mt); qm->scf->SetMixing(mix);
    qm->scf->SetMaxCycles(maxc); qm->scf->SetDIIS(diis); qm->scf->SetDIISStart(start); qm->scf->SetDIISSize(size);
    qm->scf->SetFockDamping(damping); qm->scf->SetScreening(screen,screen_tol); qm->scf->SetParallelIntegrals(parallel);
    if(!qm->opt->ReadSettings(in)) { SetError(error,"Invalid OPT settings"); return false; }
  }
  if (!(in>>tag)) { SetError(error,"Invalid checkpoint header"); return false; }
  qm->scf->level_shift=0.0; qm->scf->smear_width=0.0; qm->scf->rescue=true;
  if (tag=="SCF_OPTIONS" && !(in>>qm->scf->level_shift>>qm->scf->smear_width>>qm->scf->rescue>>tag))
  { SetError(error,"Invalid SCF options"); return false; }
  qm->grid_euler=(tag=="GRID_RADIAL");
  if (qm->grid_euler && (!(in>>tag) || tag!="EULER-MACLAURIN" || !(in>>tag)))
  { SetError(error,"Invalid radial grid"); return false; }
  if (tag!="ENERGY" || !(in>>energy) || !(in>>tag>>converged) || tag!="CONVERGED")
  { SetError(error,"Invalid checkpoint header"); return false; }
  if (version>=4)
  {
    if (!(in>>tag>>saved_cycle) || tag!="CYCLE" || !(in>>tag>>saved_failed) || tag!="FAILED")
    { SetError(error,"Invalid v4 checkpoint status"); return false; }
    if (!(in>>tag) || tag!="TERMINATION") return false;
    getline(in,termination); termination=Trim(termination);
    if (!(in>>tag>>epc) || tag!="EPC" || !(in>>tag>>proton_x) || tag!="PROTON_EXACT_EXCHANGE") return false;
    if (version>=5)
    {
      if (!(in>>tag>>proton_x_model) || tag!="PROTON_X" ||
          !(in>>tag>>proton_c_model) || tag!="PROTON_C") return false;
    }
    else proton_x_model=proton_x ? "EXACT" : "NONE";
    if (version>=9)
    {
      if (!(in>>tag>>reference_mode) || tag!="REFERENCE_MODE" ||
          !qm->scf->SetReferenceMode(reference_mode.c_str()) || !qm->mppt ||
          !qm->mppt->ReadCheckpoint(in,error))
      { SetError(error,"Invalid v9 reference/MP2 checkpoint configuration"); return false; }
    }
    if (!(in>>tag>>thermal_on>>ensemble>>spin_constraint>>temperature>>mua>>mub>>sentropy>>free_energy>>omega) || tag!="THERMAL")
    { SetError(error,"Invalid v4 thermal checkpoint record"); return false; }
  }
  if (version>=2 && (!(in>>tag>>auxiliary_basis>>auxiliary_threshold) || tag!="AUXILIARY"))
  { SetError(error,"Invalid auxiliary-basis checkpoint record"); return false; }
  vector<string> restored_timing_rows;
  if (version>=6)
  {
    string schema; int nrows=0;
    if (!(in>>tag) || tag!="TIMING_CSV_SCHEMA") { SetError(error,"Invalid timing schema in checkpoint"); return false; }
    getline(in,schema);
    if (!(in>>tag>>nrows) || tag!="TIMING_CSV_ROWS" || nrows<0)
    { SetError(error,"Invalid timing rows in checkpoint"); return false; }
    for (int i=0;i<nrows;i++)
    {
      if (!(in>>tag) || tag!="TIMING_CSV") { SetError(error,"Invalid timing row in checkpoint"); return false; }
      getline(in,schema);
      restored_timing_rows.push_back(Trim(schema));
    }
  }
  string placement="LEGACY_PROTON_CENTER",quantum_h="NONE",template_element="N",geometry_hash;
  string hydrogen_wavefunction="HARTREE_PRODUCT",hydrogen_basis="-";
  int hydrogen_active=0,hydrogen_spherical=0;
  vector<int> hydrogen_selected;
  struct Owner { int atom; double x,y,z; }; vector<Owner> owners;
  struct ProtonBasisData { int type,nfunc; string hash; }; vector<ProtonBasisData> proton_bases;
  if (version>=7)
  {
    int count=0;
    if (!(in>>tag>>placement>>quantum_h>>template_element) || tag!="PROTON_MODEL" ||
        (placement!="LEGACY_PROTON_CENTER" && placement!="FIXED_PROTON_H") ||
        (quantum_h!="NONE" && quantum_h!="ALL") || template_element!="N" ||
        (placement=="FIXED_PROTON_H" && quantum_h!="ALL"))
      { SetError(error,"Invalid proton placement/quantum-hydrogen/template policy"); return false; }
    if (version>=8)
    {
      if (!(in>>tag>>hydrogen_active>>hydrogen_wavefunction>>hydrogen_basis>>hydrogen_spherical) ||
          tag!="HYDROGEN_MODEL" || (hydrogen_active!=0 && hydrogen_active!=1) ||
          (hydrogen_wavefunction!="HARTREE_PRODUCT" && hydrogen_wavefunction!="SLATER_LOCAL") ||
          (hydrogen_active && (!hydrogen_spherical || hydrogen_basis=="-")))
      { SetError(error,"Invalid HYDROGEN model checkpoint metadata"); return false; }
    }
    if (!(in>>tag>>geometry_hash) || tag!="PROTON_GEOMETRY_HASH" ||
        (version>=8 && (!(in>>tag>>count) || tag!="HYDROGEN_SELECTED" || count<0 || count>MAXSTO)))
      { SetError(error,"Invalid proton owner metadata"); return false; }
    if (version>=8)
      for (int i=0;i<count;i++) { int owner=-1; if (!(in>>owner)) return false; hydrogen_selected.push_back(owner); }
    if (!(in>>tag>>count) || tag!="PROTON_OWNERS" || count<0 || count>MAXSTO)
      { SetError(error,"Invalid proton owner metadata"); return false; }
    for (int i=0;i<count;i++)
    {
      Owner o;
      if (!(in>>tag>>o.atom>>o.x>>o.y>>o.z) || tag!="PROTON_OWNER")
        { SetError(error,"Invalid proton owner coordinates"); return false; }
      owners.push_back(o);
    }
    if (!(in>>tag>>count) || tag!="PROTON_BASES" || count<0 || count>MAXSTO)
      { SetError(error,"Invalid proton basis metadata"); return false; }
    for (int i=0;i<count;i++)
    {
      ProtonBasisData b;
      if (!(in>>tag>>b.type>>b.nfunc>>b.hash) || tag!="PROTON_BASIS" || b.nfunc<1 || b.nfunc>MAXSTO)
        { SetError(error,"Invalid proton basis dimension/hash"); return false; }
      proton_bases.push_back(b);
    }
  }
  if (!(in>>tag>>natom) || tag!="NATOM" || natom<1) { SetError(error,"Invalid checkpoint geometry header"); return false; }
  struct AtomData { int z; double x,y,zcoord,zeff; string label; }; vector<AtomData> atoms(natom);
  for (int i=0;i<natom;i++)
  {
    AtomData &a=atoms[i];
    if (!(in>>tag>>a.z>>a.x>>a.y>>a.zcoord) || tag!="ATOM" || a.z<1 || a.z>MAXATNUM ||
        !std::isfinite(a.x) || !std::isfinite(a.y) || !std::isfinite(a.zcoord))
      { SetError(error,"Invalid atom record"); return false; }
    a.label=ELEMENT_SYMBOL[a.z]; a.zeff=a.z;
    const bool selected_h=(version>=8 && hydrogen_active &&
      std::find(hydrogen_selected.begin(),hydrogen_selected.end(),i)!=hydrogen_selected.end());
    if (version>=7 && (!(in>>a.label>>a.zeff) || a.label.size()>=MAXSTR ||
        !std::isfinite(a.zeff) || a.zeff!=((selected_h || (quantum_h=="ALL" && a.z==1))?0.0:a.z)))
      { SetError(error,"Incompatible effective nuclear charge/label in checkpoint"); return false; }
  }
  if (version>=7)
  {
    Structure geometry;
    vector<int> expected;
    for (int i=0;i<natom;i++)
    {
      Atom *a=new Atom(const_cast<char*>(atoms[i].label.c_str()),atoms[i].x,atoms[i].y,atoms[i].zcoord);
      geometry.atom.push_back(a); a->zeff=atoms[i].zeff;
      if (a->atomic_number!=atoms[i].z) { SetError(error,"Atom label/element mismatch"); return false; }
      if ((version>=8 && hydrogen_active)
            ? std::find(hydrogen_selected.begin(),hydrogen_selected.end(),i)!=hydrogen_selected.end()
            : (quantum_h=="ALL" && a->atomic_number==1)) expected.push_back(i);
    }
    if (GeometryFingerprint(&geometry)!=geometry_hash || owners.size()!=expected.size())
      { SetError(error,"Incompatible proton geometry hash or H owner list"); return false; }
    for (size_t i=0;i<owners.size();i++)
    {
      if (owners[i].atom!=expected[i]) { SetError(error,"Incompatible proton H owner indices"); return false; }
      const AtomData &a=atoms[expected[i]];
      if (owners[i].x!=a.x || owners[i].y!=a.y || owners[i].z!=a.zcoord)
        { SetError(error,"Incompatible proton H owner coordinates"); return false; }
    }
  }

  vector<BasisRecord> embedded;
  if (version>=3)
  {
    int nr=0; if (!(in>>tag>>nr) || tag!="NBASISRECORDS" || nr<0) { SetError(error,"Invalid embedded basis header"); return false; }
    for (int ir=0;ir<nr;ir++)
    {
      BasisRecord r; int nsh=0;
      if (!(in>>tag>>r.type>>r.atomic_number>>r.name>>nsh) || tag!="BASISRECORD" || nsh<0) { SetError(error,"Invalid embedded basis record"); return false; }
      for (int is=0;is<nsh;is++)
      {
        ShellData sh; int np=0;
        if (!(in>>tag>>sh.n>>sh.l>>np) || tag!="SHELL" || np<1) { SetError(error,"Invalid embedded shell"); return false; }
        for (int ip=0;ip<np;ip++) { PrimitiveData pd; if (!(in>>pd.z>>pd.d)) return false; sh.primitive.push_back(pd); }
        r.shell.push_back(sh);
      }
      if (!(in>>tag) || tag!="ENDBASISRECORD") return false;
      embedded.push_back(r);
    }
  }

  int ns=0; if (!(in>>tag>>ns) || tag!="NSPECIES" || ns<1) { SetError(error,"Invalid species count"); return false; }
  struct SpeciesHeader { int type,nspin,nbas; double na,nb; string basis; }; vector<SpeciesHeader> headers(ns);
  streampos species_position=in.tellg();
  bool proton_roks=false;
  for (int is=0;is<ns;is++)
  {
    SpeciesHeader &h=headers[is];
    if (!(in>>tag>>h.type>>h.basis>>h.na>>h.nb>>h.nspin>>h.nbas) || tag!="SPECIES") { SetError(error,"Invalid species header"); return false; }
    for (int spin=0;spin<h.nspin;spin++)
    {
      int sid,nmo,nr,nc; string name; double dummy;
      if (!(in>>tag>>sid>>nmo) || tag!="SPIN" || !(in>>tag) || tag!="MOE") return false;
      for (int i=0;i<nmo;i++) if (!(in>>dummy)) return false;
      if (version>=4)
      {
        if (!(in>>tag) || tag!="OCC") return false;
        for (int i=0;i<nmo;i++) if (!(in>>dummy)) return false;
        int naux=0; if (!(in>>tag>>naux) || tag!="AUXCOEFF" || naux<0) return false;
        for (int i=0;i<2*naux;i++) if (!(in>>dummy)) return false;
      }
      for (int im=0;im<3;im++) { if (!(in>>tag>>name>>nr>>nc) || tag!="MATRIX") return false; for (int k=0;k<nr*nc;k++) if (!(in>>dummy)) return false; }
      { // FTRUE obligatorio
        int has=0;
        if (in>>tag && tag=="FTRUE") { if (!(in>>has) || (has && (!(in>>tag>>name>>nr>>nc) || tag!="MATRIX"))) return false; if (has) for (int k=0;k<nr*nc;k++) if (!(in>>dummy)) return false; if (has && h.type==PROTON) proton_roks=true; }
        else { SetError(error,"Checkpoint schema 12: missing FTRUE"); return false; }
      }
      if (!(in>>tag) || tag!="ENDSPIN") return false;
    }
    if (!(in>>tag)) return false;
    if (tag=="RESPONSEFIELDS")
    {
      int l=0,r=0,p=0,st[3]; double soft=0.0;
      if (!ResponseHeader(in,l,r,p,soft,st)) { SetError(error,"Checkpoint: bad RESPONSEFIELDS line"); return false; }
      for (int im=0;im<l+r+p*headers[is].nspin;im++)
      {
        int nr,nc; string name; double dummy;
        if (!(in>>tag>>name>>nr>>nc) || tag!="MATRIX") return false;
        for (int k=0;k<nr*nc;k++) if (!(in>>dummy)) return false;
      }
      if (!(in>>tag)) return false;
    }
    if (tag=="EXCITED")
    {
      ExcitedStates e;
      if (!ReadExcited(in,e,headers[is].nbas) || !(in>>tag)) { SetError(error,"Checkpoint: bad EXCITED block"); return false; }
    }
    if (tag!="ENDSPECIES") return false;
  }

  if (version>=7)
  {
    size_t count=0;
    for (int is=0;is<ns;is++) if (headers[is].type==PROTON || headers[is].type==HYDROGEN)
    {
      if (count>=proton_bases.size() || proton_bases[count].type!=headers[is].type ||
          proton_bases[count].nfunc!=headers[is].nbas)
        { SetError(error,"Proton basis/species dimension metadata mismatch"); return false; }
      count++;
    }
    if (count!=proton_bases.size()) { SetError(error,"Proton basis count mismatch"); return false; }
  }
  string library=BasisLibraryPath(),temporary;
  bool external_ok=true;
  for (int is=0;is<ns;is++) for (int ia=0;ia<natom;ia++)
  {
    if (version>=8 && hydrogen_active && headers[is].type==HYDROGEN) continue;
    if (!LibraryContains(library,headers[is].type==POSITRON ? "POSITRON" : ELEMENT_NAME[(quantum_h=="ALL" &&
        (headers[is].type==PROTON || headers[is].type==HYDROGEN)) ? 7 : atoms[ia].z],headers[is].basis)) external_ok=false;
  }
  if (!external_ok)
  {
    bool embedded_ok=(version>=3 && !embedded.empty());
    for (int is=0;is<ns && embedded_ok;is++) for (int ia=0;ia<natom;ia++)
      if (!EmbeddedContains(embedded,headers[is].type,(quantum_h=="ALL" &&
          (headers[is].type==PROTON || headers[is].type==HYDROGEN)) ? 7 : atoms[ia].z,headers[is].basis)) embedded_ok=false;
    if (!embedded_ok)
    { SetError(error,"The primary basis library is missing and this legacy checkpoint has no embedded basis. Set AGAVE_BASIS to the calculation BASIS file."); return false; }
    if (!WriteTemporaryBasis(embedded,temporary,error)) return false;
    library=temporary;
  }

  const char *oldenv=getenv("AGAVE_BASIS"); const bool hadenv=(oldenv!=0); const string oldvalue=hadenv?oldenv:"";
  setenv("AGAVE_BASIS",library.c_str(),1);
  qm->setup=false; qm->sys->ClearSCFData(); qm->sys->mol->Clear();
  qm->sys->SetProtonBasisPlacement(placement.c_str());
  qm->sys->SetQuantumHydrogens(quantum_h.c_str());
  qm->sys->SetProtonFixedTemplate(template_element.c_str());
  if (version>=8 && hydrogen_active)
  {
    vector<string> selectors;
    for (size_t i=0;i<hydrogen_selected.size();i++)
    { ostringstream value; value << hydrogen_selected[i]+1; selectors.push_back(value.str()); }
    qm->sys->SetQuantumHydrogens(selectors);
    qm->sys->SetHydrogenWavefunction(hydrogen_wavefunction.c_str());
  }
  for (int i=0;i<natom;i++)
  {
    Atom *a=new Atom(const_cast<char*>(atoms[i].label.c_str()),atoms[i].x,atoms[i].y,atoms[i].zcoord);
    a->zeff=atoms[i].zeff; qm->sys->mol->atom.push_back(a);
  }
  for (size_t i=0;i<qm->species.size();i++) { qm->species[i]->ChangeNumber(0,0); qm->species[i]->ChangeNumber(0,1); }
  bool hydrogen_configuration_set=false;
  for (int is=0;is<ns;is++)
  {
    if (version>=8 && hydrogen_active && headers[is].type==HYDROGEN)
    {
      if (!hydrogen_configuration_set)
      {
        qm->ChangeBasis(const_cast<char*>(hydrogen_basis.c_str()),HYDROGEN);
        if (hydrogen_wavefunction=="SLATER_LOCAL")
        {
          qm->ChangeNumber(headers[is].na,HYDROGEN,ALPHA);
          qm->ChangeNumber(headers[is].nb,HYDROGEN,BETA);
        }
        hydrogen_configuration_set=true;
      }
      continue;
    }
    bool found=false;
    for (size_t i=0;i<qm->species.size();i++) if ((int)qm->species[i]->type==headers[is].type)
    { qm->species[i]->ChangeBasis(const_cast<char*>(headers[is].basis.c_str())); qm->species[i]->ChangeNumber(headers[is].na,0); qm->species[i]->ChangeNumber(headers[is].nb,1); found=true; break; }
    if (!found) { if (hadenv) setenv("AGAVE_BASIS",oldvalue.c_str(),1); else unsetenv("AGAVE_BASIS"); if (!temporary.empty()) unlink(temporary.c_str()); SetError(error,"Unsupported species type in checkpoint"); return false; }
  }
  qm->scf->ChangeMethod(method.c_str()); qm->sys->SetAuxiliaryBasis(auxiliary_basis.c_str()); qm->sys->SetAuxiliaryMetricThreshold(auxiliary_threshold);
  qm->scf->proton_roks=proton_roks;
  if (!qm->scf->SetReferenceMode(reference_mode.c_str()))
  { SetError(error,"Unsupported HF reference mode in checkpoint"); return false; }
  if (version>=4)
  {
    qm->SetEPCFunctional(epc.c_str());
    if (!qm->scf->SetProtonExchangeModel(proton_x_model.c_str()) ||
        !qm->scf->SetProtonCorrelationModel(proton_c_model.c_str()))
    { SetError(error,"Unsupported proton functional in checkpoint"); return false; }
    qm->scf->SetMerminEnsemble(ensemble.c_str());
    qm->scf->SetMerminSpinConstraint(spin_constraint.c_str());
    qm->scf->SetMerminTemperature(temperature);
    qm->scf->SetMerminChemicalPotential(mua,mub);
    qm->scf->SetMermin(thermal_on!=0);
    qm->PrepareForSCF(false);
  }
  else
  {
    // Legacy visualization avoids requiring an auxiliary library.
    qm->setup=qm->sys->PrepareForSCF(qm->species,false,false);
  }
  const bool prepared=qm->setup;
  if (hadenv) setenv("AGAVE_BASIS",oldvalue.c_str(),1); else unsetenv("AGAVE_BASIS");
  if (!temporary.empty()) unlink(temporary.c_str());
  if (!prepared || (int)qm->sys->species.size()!=ns) { SetError(error,"Could not rebuild bases for checkpoint visualization"); return false; }

  if (version>=7)
  {
    size_t count=0;
    for (int is=0;is<ns;is++)
    {
      Species *sp=qm->sys->species[is];
      if (sp->type!=PROTON && sp->type!=HYDROGEN) continue;
      const string stored=(sp->type==HYDROGEN && hydrogen_active)
        ? sp->basis->nuclear_basis_hash : sp->basis->proton_template_hash;
      const string actual=stored.empty()?"-":stored;
      if (count>=proton_bases.size() || sp->basis->nco!=proton_bases[count].nfunc || actual!=proton_bases[count].hash)
      {
        qm->setup=false;
        SetError(error,"Proton template hash or rebuilt basis dimension mismatch; matrices rejected");
        return false;
      }
      count++;
    }
    if (GeometryFingerprint(qm->sys->mol)!=geometry_hash)
    { qm->setup=false; SetError(error,"Rebuilt effective charges/geometry mismatch; matrices rejected"); return false; }
  }
  in.clear(); in.seekg(species_position);
  for (int is=0;is<ns;is++)
  {
    SpeciesHeader h; string basis;
    if (!(in>>tag>>h.type>>basis>>h.na>>h.nb>>h.nspin>>h.nbas) || tag!="SPECIES") return false;
    Species *sp=qm->sys->species[is];
    if (!sp->basis || sp->basis->nco!=h.nbas || (int)sp->type!=h.type) { SetError(error,"Basis/species mismatch while loading checkpoint"); return false; }
    for (int spin=0;spin<h.nspin;spin++)
    {
      int sid,nmo; if (!(in>>tag>>sid>>nmo) || tag!="SPIN" || sid!=spin || !(in>>tag) || tag!="MOE") return false;
      sp->nmo[spin]=nmo; for (int i=0;i<nmo;i++) if (!(in>>sp->moe[spin][i])) return false;
      if (version>=4)
      {
        if (!(in>>tag) || tag!="OCC") return false;
        for (int i=0;i<nmo;i++) if (!(in>>sp->oo[spin][i])) return false;
        if (!qm->scf->MerminEnabled() && sp->type==ELECTRON) sp->DetectSmeared();
        int naux=0; if (!(in>>tag>>naux) || tag!="AUXCOEFF") return false;
        const int expected=(sp->auxis ? sp->auxis->nco : 0);
        for (int i=0;i<naux;i++) { double v; if (!(in>>v)) return false; if (i<expected && sp->x[spin]) sp->x[spin]->values[i]=v; }
        for (int i=0;i<naux;i++) { double v; if (!(in>>v)) return false; if (i<expected && sp->z[spin]) sp->z[spin]->values[i]=v; }
      }
      ostringstream pp,cc,ff; pp<<"P"<<spin; cc<<"C"<<spin; ff<<"F"<<spin;
      if (!ReadMatrix(in,pp.str(),sp->P[spin],error) || !ReadMatrix(in,cc.str(),sp->C[spin],error) || !ReadMatrix(in,ff.str(),sp->F[spin],error)) return false;
      {
        int has=0;
        if (in>>tag && tag=="FTRUE") { if (!(in>>has) || (has && !ReadMatrix(in,"FT"+to_string(spin),sp->EnsureTrueFock(spin),error))) return false; }
        else { SetError(error,"Checkpoint schema 12: missing FTRUE"); return false; }
      }
      if (!(in>>tag) || tag!="ENDSPIN") return false;
    }
    delete sp->FUKUIL; delete sp->FUKUIR; sp->FUKUIL=sp->FUKUIR=0; sp->global_softness=0.0;
    int* st=sp->response_status; st[0]=st[1]=st[2]=0;
    if (!(in>>tag)) return false;
    if (tag=="RESPONSEFIELDS")
    {
      int l=0,r=0,p=0;
      if (!ResponseHeader(in,l,r,p,sp->global_softness,st)) { SetError(error,"Checkpoint: bad RESPONSEFIELDS line"); return false; }
      const int n=sp->basis->nco;
      if (l && !ReadMatrix(in,"FUKUIL",sp->FUKUIL=new Matrix(n,n),error)) return false;
      if (r && !ReadMatrix(in,"FUKUIR",sp->FUKUIR=new Matrix(n,n),error)) return false;
      for (int spin=0;p && spin<sp->nspin;spin++)
      {
        if (!sp->P1[spin]) sp->P1[spin]=new Matrix(n,n);
        if (!ReadMatrix(in,"RESP"+to_string(spin),sp->P1[spin],error)) return false;
      }
      if (!(in>>tag)) return false;
    }
    sp->excited=ExcitedStates();
    if (tag=="EXCITED")
    {
      static int loads=0;   // run negativo: no choca con las corridas de la sesion
      sp->excited.run=--loads;
      if (!ReadExcited(in,sp->excited,sp->basis->nco) || !(in>>tag)) { SetError(error,"Checkpoint: bad EXCITED block"); return false; }
    }
    if (tag!="ENDSPECIES") return false;
  }
  for (int is=0;is<ns;is++)
  {
    const Species *sp=qm->sys->species[is];
    if (sp->IsROKS() && sp->nspin>1 && !sp->TrueFock(ALPHA))
    {
      SetError(error,"ROKS checkpoint without true Fock (FTRUE)"); return false;
    }
  }
  if (version>=10) {
    if (!qm->results.Read(in,error)) return false;
  } else qm->results.Clear();
  qm->results.settings["checkpoint_producer_version"]=checkpoint_producer;
  qm->results.settings["checkpoint_schema"]=to_string(version);
  if (version>=11)
  {
    qm->results.settings["checkpoint_feature_schema"]=to_string(checkpoint_feature_schema);
    qm->results.settings["checkpoint_features"]=checkpoint_features;
  }
  if (!(in>>tag) || tag!="ENDCHECKPOINT") { SetError(error,"Truncated checkpoint"); return false; }
  qm->scf->RestoreVisualizationState(energy,converged!=0,saved_cycle,
                                     saved_failed!=0,termination.c_str());
  qm->scf->RestoreThermodynamicState(sentropy,free_energy,omega);
  qm->scf->RestoreCheckpointTiming(restored_timing_rows);
  qm->sys->TouchFieldData();
  for (Species* sp:qm->sys->species) sp->excited.revision=qm->sys->field_revision;
  delete qm->adpt; qm->adpt=0;
  return true;
}
