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
#include <stdlib.h>
#include <string.h>

#include <vector>
#include <string>
#include <iostream>
#include <fstream>

#include <Parameter.h>
#include <Math.h>
#include <Set.h>
#include <Shell.h>
#include <sstream>
#include <iomanip>
#include <cmath>
#include <cstdint>
#include <locale>

using namespace std;

Set::Set(const char* ielname,const char* ibasname)
{
  shell.clear();
  nco = 0;
  is_neighbor = true;
  strcpy(elname,ielname);
  strcpy(basname,ibasname);
};

Set::~Set()
{
  Clear();
}

void Set::Clear()
{
  for (size_t i=0;i<shell.size();i++) delete shell[i];
  shell.clear();
  nco=0;
}

void Set::SetName(const char* ibasname)
{
  strcpy(basname,ibasname);
}

bool Set::ReadFile(const char* basisfile,const char* fmt,bool checked)
{
  char line[MAXSTR];

  bool labelecps;
  string stringLine=basisfile;
  int sindex=stringLine.find("ECPS");
  if(sindex>=0) labelecps = true;
  else labelecps = false;

  if ( strcasecmp( fmt , "D2K" ) == 0 )
  {
    ifstream f(basisfile);
    if ( f.fail() )
    {
      cout << "Error opening file [" << basisfile<< "]"<<endl;
      return false;
    };
    string basisname = basname;
    string flag;
    flag = "-";
    flag += elname;
    while(f.getline(line,MAXSTR))
    {
      stringLine=line;
      sindex=stringLine.find(flag);
      if(sindex==1)
      {
        int tindex=stringLine.find(basisname);
        if (checked)
        {
          std::istringstream header(stringLine);
          std::string token;
          bool exact=false;
          while (header>>token)
            if (token==basisname || token=="("+basisname+")") exact=true;
          if (!exact) continue;
        }
        if (tindex>=0)
        {
          Clear();
          int k,n,iblk,nblk;
          double d,z;
          char jump[MAXSTR];
          f >> jump;
          if ( jump[0]=='#')
          {
            f.getline(line,MAXSTR);
            f >> nblk;
          }
          else nblk = atoi(jump);
          if (checked && (!f || nblk<1 || nblk>MAXSTO)) return false;
          int cp;
          for (iblk=0;iblk<nblk;iblk++)
          {
            Shell sb = Shell();
            f >> sb.n;
            f >> sb.l;
            f >> k;
            if (checked && (!f || sb.l<0 || sb.l>MAXLBAS || k<1 || k>MAXSTO))
              { Clear(); return false; }
            for (n=0;n<k;n++)
            {
              f >> z;
              f >> d;
              if (checked && (!f || !std::isfinite(z) || z<=0 || !std::isfinite(d)))
                { Clear(); return false; }
              sb.z.push_back(z);
              sb.d.push_back(d);
            }
            sb.input_d=sb.d;
            if (checked)
            {
              bool nonzero=false;
              for (size_t ip=0;ip<sb.d.size();ip++) nonzero=nonzero || sb.d[ip]!=0.0;
              if (!nonzero) { Clear(); return false; }
            }
	    if (labelecps)
	    {
	      if (iblk+1==nblk) sb.type = LOCAL_PPS;
	      else sb.type = SEMILOCAL;
	    }
            shell.push_back( new Shell( sb ) );
	    shell[shell.size()-1]->Normalize();
            if (checked)
              for (size_t ic=0;ic<shell.back()->ncsto.size();ic++)
                if (!std::isfinite(shell.back()->ncsto[ic])) { Clear(); return false; }
            cp = shell.size() - 1;
            if (cp==0) shell[cp]->ll = 0;
            else shell[cp]->ll = shell[cp-1]->ul + 1;
            shell[cp]->ul = shell[cp]->ll + shell[cp]->nco - 1;
          }
          nco = shell[cp]->ul + 1;
          if (checked && nco>MAXSTO) { Clear(); return false; }
          break;
        }
      }
    }
    f.close();
  }
  return nco>0;
}

std::string Set::PrimitiveFingerprint() const
{
  // Stable FNV-1a-64 over canonical library data, not implementation-defined std::hash.
  std::ostringstream text;
  text.imbue(std::locale::classic());
  text << std::setprecision(17) << "cartesian-v1 " << shell.size() << ' ';
  for (size_t i=0;i<shell.size();i++)
  {
    const Shell *s=shell[i];
    text << s->n << ' ' << s->l << ' ' << s->nco << ' ' << s->z.size() << ' ';
    if (s->input_d.size()!=s->z.size()) return "";
    for (size_t j=0;j<s->z.size();j++) text << s->z[j] << ' ' << s->input_d[j] << ' ';
  }
  const std::string bytes=text.str();
  uint64_t hash=UINT64_C(14695981039346656037);
  for (size_t i=0;i<bytes.size();i++) { hash^=static_cast<unsigned char>(bytes[i]); hash*=UINT64_C(1099511628211); }
  std::ostringstream out;
  out << "fnv1a64:" << std::hex << std::setw(16) << std::setfill('0') << hash;
  return out.str();
}

void Set::WriteFile(const char* filename)
{
  ofstream f(filename,ios::app);
  f <<endl;
  f << "Atom type: "<<elname<<endl;
  f << "Basis name: "<<basname<<endl;
  f << "Number of shells: "<<shell.size()<<endl;
  f.close();
  for (size_t is=0;is<shell.size();is++)
    shell[is]->WriteFile(filename);
}

void Set::PrintOut()
{
  cout <<endl;
  cout << "Atom type: "<<elname<<endl;
  cout << "Basis name: "<<basname<<endl;
  cout << "Number of shells: "<<shell.size()<<endl;
  for (size_t is=0;is<shell.size();is++)
  {
    if (shell[is]->type==SEMILOCAL) cout << "SEMILOCAL "<<endl;
    shell[is]->PrintOut();
  }
}


int Set::LMax()
{
  int is,l,lmax;

  lmax = 0;
  for (is=0;is<(signed)shell.size();is++)
  {
    l = shell[is]->l;
    if (l>lmax) lmax = l;
  }
  return lmax;
}

/*
int Set::NumberOfSphericalOrbitals()
{
  int is,l;

  int nso = 0;
  for (is=0;is<(signed)shell.size();is++)
  {
    l = shell[is]->l;
    nso += 2*l + 1;
  }
  return nso;
}
*/

size_t Set::NumberOfShells()
{
  return shell.size();
}


// GENERATED = GEN-A2* de deMon (genaux.f): mismos exponentes y capas, tambien para H
void Set::GenerateAuxiliary(Set *bas, Integrator* gi)
{
  int cp,i,iblock,is,l,lbmax,n,nauxis,nblock;
  double r,zbmax,zbmin,zmax,zmin;
  Shell *sa;

  // Max Z for basis
  lbmax = 0;
  zbmax = 0.0;
  for (is=0;is<(signed)bas->shell.size();is++)
  {
    sa = bas->shell[is];
    if (sa->l>lbmax) lbmax = sa->l;
    for (i=0;i<(signed)sa->z.size();i++)
      zbmax = MAX(zbmax,sa->z[i]);
  }
  zbmin = zbmax;
  for (is=0;is<(signed)bas->shell.size();is++)
  {
    sa = bas->shell[is];
    for (i=0;i<(signed)sa->z.size();i++)
      zbmin = MIN(zbmin,sa->z[i]);
  }

  r = 4.0;
  nblock = 3;
  if ( strncmp(bas->elname,"HYDROGEN",8) == 0 )
  {
    r = 5.0;
    nblock = 2;
  }

  // How many z?
  n = int(log(zbmax/zbmin)/log(r) + 0.5);

  // Largest z
  zmin = zbmin;
  zmax= zmin*pow(r,double(n-1));
  zmax= 2.0*zmax;

  double z = zmax*r;
  Shell *sb;

  Clear();

  for (iblock=0;iblock<nblock;iblock++)
  {
    if (iblock==0) nauxis = MAX(1,n/nblock + MOD(n,nblock));
    else nauxis = MAX(1,n/nblock);
    for (i=0;i<nauxis;i++)
    {
      z = z/r;
      if (i==0) z *= (r+1.0)/r;
      for (l=0;l<=2*iblock;l++)
      {
        sb = new Shell();
        sb->d.push_back( 1.0 );
        sb->z.push_back( z );
        sb->n = 0;
        sb->l = l;
        sb->NormalizeInteraction(gi);
        sb->EvaluateRadius();
        shell.push_back ( sb );
        cp = shell.size() - 1;
        if (cp==0) shell[cp]->ll = 0;
        else shell[cp]->ll = shell[cp-1]->ul + 1;
        shell[cp]->ul = shell[cp]->ll + shell[cp]->nco - 1;
      }
      if (i==0) z *= r/(r+1.0);
    }
  }
  nco = shell[cp]->ul + 1;

  // Labeling
  // for (i=0;i<(signed)shell.size();i++)
  //  shell[i]->type = AUXILIARY_BASIS_SHELL;
}
