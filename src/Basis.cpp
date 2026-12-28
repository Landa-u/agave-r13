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
#include <string.h>
#include <unistd.h>
#include <stdlib.h>

#include <iostream>
#include <fstream>
#include <vector>

#include <Atom.h>
#include <Basis.h>
#include <Element.h>
#include <Global.h>
#include <Matrix.h>
#include <Set.h>
#include <Shell.h>
#include <Structure.h>

using namespace std;

namespace
{
string FindNuclearBasisLibrary()
{
  const char *env=getenv("AGAVE_NUCLEAR_BASIS");
  const char *candidates[]={env,"data/NUCLEAR_BASIS/PB45_AGAVE",
    "../data/NUCLEAR_BASIS/PB45_AGAVE","../../data/NUCLEAR_BASIS/PB45_AGAVE",
    "/usr/local/share/agave/NUCLEAR_BASIS/PB45_AGAVE"};
  for (size_t i=0;i<sizeof(candidates)/sizeof(candidates[0]);i++)
    if (candidates[i]) { ifstream in(candidates[i]); if (in.good()) return candidates[i]; }
  return string();
}

}

// data/ junto al ejecutable, al directorio actual o instalado
std::string AgavePositronBasisPath()
{
  const string tail="data/POSITRON_BASIS/ET_AGAVE";
  vector<string> places;
  if (getenv("AGAVE_POSITRON_BASIS")) places.push_back(getenv("AGAVE_POSITRON_BASIS"));
  char exe[4096]; const ssize_t n=readlink("/proc/self/exe",exe,sizeof(exe));
  string dir=n>0 ? string(exe,n) : string();
  for (int up=0;up<3 && dir.rfind('/')!=string::npos;up++)
  { dir.erase(dir.rfind('/')); places.push_back(dir+"/"+tail); }
  places.push_back(tail); places.push_back("../"+tail); places.push_back("../../"+tail);
  places.push_back("/usr/local/share/agave/POSITRON_BASIS/ET_AGAVE");
  for (size_t i=0;i<places.size();i++) { ifstream in(places[i].c_str()); if (in.good()) return places[i]; }
  return string();
}

namespace
{
struct PB45Identity
{
  const char *name,*primitive_fingerprint,*record_sha256;
};

const PB45Identity PB45_IDENTITIES[]=
{
  {"PB4-D", "fnv1a64:e038eefe4f1430b5", "219a8475718a38bc8c6d14ab7fba6bc5ba469b80b68771fb734edff7ff91e9ad"},
  {"PB4-F1","fnv1a64:3dc2c3f212c538d7", "028d7b0ce847ebc2f769ad83d9d765edd93674d1fe0c67b579a09372068d5db0"},
  {"PB4-F2","fnv1a64:a668b0c6142023a4", "ecd323325efb6035d605ed05d51a0288ffe394d589c6324fd39006f67b9fa9d5"},
  {"PB5-D", "fnv1a64:06c84f9c53a43dc9", "0a066fcf784dd499ee32ad8e38e1ca053f590758b0e85868bfc036f62471d877"},
  {"PB5-F", "fnv1a64:5bcc89c9b1b42503", "36f9dbdb86b437ca4160c6b9b785aa1a8dd4a94f0cce559b1f14ea51e4e9db7f"},
  {"PB5-G", "fnv1a64:63bd4c1fe4c085fa", "c888217117e210d00b29a976a77729e6ad70c74aa1a4ac0570abcf02dc84d7c0"}
};

const PB45Identity* FindPB45Identity(const char *name)
{
  for (size_t i=0;i<sizeof(PB45_IDENTITIES)/sizeof(PB45_IDENTITIES[0]);i++)
    if (strcasecmp(name,PB45_IDENTITIES[i].name)==0) return &PB45_IDENTITIES[i];
  return 0;
}
}

Basis::Basis(Structure* is)
{
  mol = is;
  nco = 0;
  spherical_primary=false;
  set.clear();
};

Basis::~Basis()
{
  Clear();
}

void Basis::Clear()
{
  for (size_t i=0;i<set.size();i++) delete set[i];
  set.clear();
  nco=0;
  proton_template_hash.clear();
  nuclear_basis_hash.clear();
  spherical_primary=false;
}

bool Basis::ReadNuclearBasis(const char *name,const vector<int>& owners,string& error)
{
  Clear();
  if (!name || owners.empty())
  {
    error="HYDROGEN requires a PB4/PB5 basis and selected centers";
    return false;
  }
  const string library=FindNuclearBasisLibrary();
  if (library.empty())
  {
    error="PB4/PB5 nuclear library not found; set AGAVE_NUCLEAR_BASIS";
    return false;
  }
  const PB45Identity *identity=FindPB45Identity(name);
  if (!identity)
  {
    error="HYDROGEN nuclear basis must be PB4-D, PB4-F1, PB4-F2, PB5-D, PB5-F or PB5-G; PB6 is outside this branch";
    return false;
  }
  Set prototype("HYDROGEN",name);
  if (!prototype.ReadFile(library.c_str(),"D2K",true))
  {
    error=string("Missing or invalid nuclear basis '")+name+"' in "+library;
    return false;
  }
  const string fingerprint=prototype.PrimitiveFingerprint();
  if (fingerprint!=identity->primitive_fingerprint)
  {
    error=string("Nuclear basis '")+name+"' failed its certified primitive fingerprint";
    return false;
  }
  for (size_t s=0;s<prototype.shell.size();s++)
  {
    if (prototype.shell[s]->l>4)
    {
      error="PB6/h shells are not supported";
      return false;
    }
    prototype.shell[s]->EnableSpherical();
  }
  vector<bool> selected(mol->Natom(),false);
  for (size_t i=0;i<owners.size();i++)
  {
    if (owners[i]<0 || owners[i]>=mol->Natom() || selected[owners[i]])
    {
      error="Invalid or duplicated HYDROGEN basis owner";
      return false;
    }
    selected[owners[i]]=true;
  }
  nco=0;
  for (int ia=0;ia<mol->Natom();ia++)
  {
    Set *target=new Set(ELEMENT_NAME[mol->atom[ia]->atomic_number],name);
    set.push_back(target);
    if (selected[ia])
    {
      for (size_t s=0;s<prototype.shell.size();s++)
      {
        Shell *copy=new Shell(*prototype.shell[s]);
        copy->ll=target->nco;
        copy->ul=copy->ll+copy->AOCount()-1;
        target->shell.push_back(copy);
        target->nco+=copy->AOCount();
      }
    }
    target->ll=nco;
    nco+=target->nco;
    target->ul=nco-1;
  }
  if (nco<1 || nco>MAXSTO)
  {
    error="Nuclear basis dimension is zero or exceeds MAXSTO";
    Clear();
    return false;
  }
  spherical_primary=true;
  nuclear_basis_hash=string("sha256:")+identity->record_sha256;
  return true;
}

bool Basis::ReadProtonTemplate(const char* library,const char* name,bool fixed,
                              std::string& error)
{
  Clear();
  Set prototype("NITROGEN",name);
  if (!prototype.ReadFile(library,"D2K",true))
  {
    error=std::string("Missing or invalid N proton template '")+name+"' in "+library;
    return false;
  }
  proton_template_hash=prototype.PrimitiveFingerprint();
  for (int i=0;i<mol->Natom();i++)
  {
    Set *target=new Set(ELEMENT_NAME[mol->atom[i]->atomic_number],name);
    set.push_back(target);
    if (mol->atom[i]->atomic_number==(fixed ? 1 : 7))
    {
      for (size_t j=0;j<prototype.shell.size();j++)
        target->shell.push_back(new Shell(*prototype.shell[j]));
      target->nco=prototype.nco;
      // Copy includes ncsto and the normalization flag. Never normalize twice.
    }
    target->ll=nco;
    nco+=target->nco;
    target->ul=nco-1;
  }
  if (nco<1 || nco>MAXSTO)
  { error="Proton basis dimension is zero or exceeds MAXSTO"; Clear(); return false; }
  return true;
}

// The proton remains a +1, massive particle. Only its spatial orbital basis
// is copied from each element's electronic DZVP record. Empty H Sets preserve
// the atom-to-set indexing used by populations, grids and checkpoints.
bool Basis::ReadProtonDZVP(const char* library,std::string& error)
{
  Clear();
  if (!library || !*library)
  { error="PROTON-DZVP requires an electronic basis library"; return false; }
  for (int ia=0;ia<mol->Natom();ia++)
  {
    const int z=mol->atom[ia]->atomic_number;
    Set *center=new Set(ELEMENT_NAME[z],"DZVP");
    set.push_back(center);
    if (z!=1 && (!center->ReadFile(library,"D2K",true) || center->nco==0))
    {
      error=std::string("PROTON-DZVP: missing electronic DZVP for ")+
            ELEMENT_NAME[z]+" at atom "+std::to_string(ia+1);
      Clear();
      return false;
    }
    center->ll=nco;
    nco+=center->nco;
    center->ul=nco-1;
  }
  if (nco==0 || nco>MAXSTO)
  {
    error="PROTON-DZVP has no non-H functions or exceeds MAXSTO";
    Clear();
    return false;
  }
  return true;
}


void Basis::WriteFile(const char* filename)
{
  ofstream f(filename,ios::app);
  f << endl << " BASIS "<<endl;
  f.close();
  for (size_t i=0;i<set.size();i++)
    set[i]->WriteFile(filename);
};

void Basis::PrintOut()
{
  cout << endl << " BASIS "<<endl;
  for (size_t i=0;i<set.size();i++)
    set[i]->PrintOut();
};

int Basis::LMax()
{
  int l,lmax;

  lmax = 0;
  for (size_t ib=0;ib<set.size();ib++)
  {
    l = set[ib]->LMax();
    if (l>lmax) lmax = l;
  }
  return lmax;
}

// Load primary basis
void Basis::ReadFile(const char* filename,const char* fmt,int qp)
{
  int iatom,natom;
  char line[MAXSTR];

  natom = mol->Natom();

  if (natom<1)
    cout << "WARNING: Loading basis for ZERO atoms"<<endl;

  int iqp = -1;
  if ( strcasecmp( fmt , "D2K" ) == 0 )
  {
    ifstream f(filename);
    if ( f.fail() )
    {
      cout <<__FILE__<<__LINE__<<"Error opening file"<<endl;
      return;
    };
    while(f.getline(line,MAXSTR))
    {
      string stringLine=line;
      int sindex=stringLine.find(" GENERAL BASIS SET");
      if((sindex>=0)&&(sindex<(signed)stringLine.size()))
      {
	iqp++;
	if (iqp!=qp) continue;
        int natom = mol->Natom();
        for (iatom = 0 ; iatom < natom ; iatom++)
          if (qp==0) set.push_back( new Set(ELEMENT_NAME[mol->atom[iatom]->atomic_number],&line[20]));
	  else set.push_back( new Set(ELEMENT_NAME[mol->atom[iatom]->atomic_number],&line[37]));
        f.getline(line,MAXSTR);
        stringLine=line;
        sindex=stringLine.find("BASIS");
        while((sindex>=0)&&(sindex<(signed)stringLine.size()))
        {
          int n;
          char str[3];
          n = 0;
          str[n++] = line[1];
          if (line[2]!=' ') str[n++] = line[2];
          str[n++] = '\0';
          n = SymbolToAtomicNumber(str);
          for (iatom = 0 ; iatom < natom ; iatom++)
          {
            if (mol->atom[iatom]->atomic_number==n)
            {
              if (line[12]==':')
                set[iatom]->SetName(&line[14]);
              else
                set[iatom]->SetName(&line[15]);
            }
          }
          f.getline(line,MAXSTR);
          stringLine=line;
          sindex=stringLine.find("BASIS");
        }
        break;
      }
    }
    f.close();
  }
  LoadFromLibrary("/usr/local/BASIS",fmt,ELECTRON);
}

void Basis::LoadFromLibrary(const char* libfile,const char* fmt,int type)
{
  int natom = mol->Natom();
  nco = 0;
  for (int iatom=0;iatom<natom;iatom++)
  {
    if (type==HYDROGEN)
    {
      if (mol->atom[iatom]->atomic_number==1)
        set[iatom]->ReadFile(libfile,fmt);
    }
    else set[iatom]->ReadFile(libfile,fmt);
    if (iatom==0) set[iatom]->ll = 0;
    else set[iatom]->ll = set[iatom-1]->ul + 1;
    set[iatom]->ul = set[iatom]->ll + set[iatom]->nco - 1;
    nco += set[iatom]->nco;
  }
};


/*
int Basis::NumberOfSphericalOrbitals()
{
  int is;

  int nso = 0;
  for (is=0;is<(signed)set.size();is++)
  {
    nso = nso + set[is]->NumberOfSphericalOrbitals();
  }
  return nso;
}
*/

size_t Basis::NumberOfShells()
{
  size_t nshl = 0;
  for (size_t is=0;is<set.size();is++)
  {
    nshl += set[is]->NumberOfShells();
  }
  return nshl;
}

// H cuantico: 2*zmin a 2*zmax, razon 2, l=0..4 (con l<=2 epc17-2 falla 2 mEh)
void Basis::AppendNuclearAuxiliary(Basis* nuclear, Integrator* gi)
{
  nco=0;
  for (size_t ia=0;ia<set.size();ia++)
  {
    double zmin=0.0,zmax=0.0;
    for (size_t is=0;is<nuclear->set[ia]->shell.size();is++)
      for (size_t k=0;k<nuclear->set[ia]->shell[is]->z.size();k++)
      {
        const double z=nuclear->set[ia]->shell[is]->z[k];
        if (zmin==0.0 || z<zmin) zmin=z;
        if (z>zmax) zmax=z;
      }
    if (zmin>0.0)
      for (double z=2.0*zmax;z>1.4*zmin;z*=0.5)
        for (int l=0;l<=4;l++)
        {
          Shell *sb=new Shell();
          sb->d.push_back(1.0);
          sb->z.push_back(z);
          sb->n=0;
          sb->l=l;
          sb->NormalizeInteraction(gi);
          sb->EvaluateRadius();
          sb->ll=set[ia]->nco;
          sb->ul=sb->ll+sb->nco-1;
          set[ia]->nco+=sb->nco;
          set[ia]->shell.push_back(sb);
        }
    set[ia]->ll=nco;
    nco+=set[ia]->nco;
    set[ia]->ul=nco-1;
  }
}

int Basis::CartesianCount(void)
{
  int n=0;
  for (size_t ib=0;ib<set.size();ib++)
    for (size_t is=0;is<set[ib]->shell.size();is++) n+=set[ib]->shell[is]->nco;
  return n;
}

void Basis::CartesianTransform(Matrix* in, Matrix* out, bool back)
{
  int c0=0;
  out->SetZero();
  for (size_t ib=0;ib<set.size();ib++)
    for (size_t is=0;is<set[ib]->shell.size();is++)
    {
      Shell *s=set[ib]->shell[is];
      for (int a=0;a<s->AOCount();a++)
        for (int c=0;c<s->nco;c++)
        {
          const double t=s->AOExpansion(a,c);
          if (t==0.0) continue;
          const int ao=set[ib]->ll+s->ll+a,ca=c0+c;
          for (int m=0;m<in->NCol();m++)
            out->ShiftValue(back ? ao : ca,m,t*(*in)(back ? ca : ao,m));
        }
      c0+=s->nco;
    }
}

// GENERATED = GEN-A2* de deMon (genaux.f): mismos exponentes y capas, tambien para H
void Basis::GenerateAuxiliary(Basis* basis, Integrator* gi)
{
  int iatom,natom;

  nco = 0;
  natom = mol->Natom();
  Clear();
  for (iatom = 0 ; iatom < natom ; iatom++)
  {
    set.push_back( new Set(ELEMENT_NAME[mol->atom[iatom]->atomic_number],"GEN"));
    set[iatom]->GenerateAuxiliary(basis->set[iatom],gi);

    if (iatom==0) set[iatom]->ll = 0;
    else set[iatom]->ll = set[iatom-1]->ul + 1;
    set[iatom]->ul = set[iatom]->ll + set[iatom]->nco - 1;
    nco += set[iatom]->nco;
  }
}

// Load primary basis
void Basis::ReadLibrary(const char* libfile,const char* basname, int type)
{
  int iatom,natom;
  char line[MAXSTR];

  natom = mol->Natom();

  if (natom<1)
  {
    cout << "WARNING: Loading basis for ZERO atoms"<<endl;
    return;
  }

  Clear();
  for (iatom = 0 ; iatom < natom ; iatom++)
    set.push_back( new Set(type==POSITRON ? "POSITRON" : ELEMENT_NAME[mol->atom[iatom]->atomic_number],basname));  // la libreria etiqueta el positron como POSITRON
  LoadFromLibrary(libfile,"D2K",type);
  const string own=type==POSITRON && nco<1 ? AgavePositronBasisPath() : string();
  if (!own.empty()) LoadFromLibrary(own.c_str(),"D2K",type);
}

double Basis::SmallestExponent(void) const
{
  double z=1.0e99;
  for (size_t i=0;i<set.size();i++)
    for (size_t j=0;j<set[i]->shell.size();j++)
      for (size_t k=0;k<set[i]->shell[j]->z.size();k++) z=min(z,set[i]->shell[j]->z[k]);
  return z;
}
