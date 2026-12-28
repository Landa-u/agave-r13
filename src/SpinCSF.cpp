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
#include <cmath>
#include <map>
#include <sstream>
#include <utility>
#include <lapacke.h>

#include <SpinCSF.h>

using namespace std;

namespace {

vector<unsigned> Strings(int norb,int n)
{
  vector<unsigned> s;
  for (unsigned m=0;m<(1u<<norb);m++)
    if (__builtin_popcount(m)==n) s.push_back(m);
  return s;
}

typedef map<pair<unsigned,unsigned>,double> Expansion;

// Applies sum_p a+_{p,to} a_{p,from} to every term of e.
Expansion SpinShift(const Expansion& e,int from,int to,int norb)
{
  Expansion out;
  for (Expansion::const_iterator it=e.begin();it!=e.end();++it)
    for (int p=0;p<norb;p++)
    {
      SpinDeterminant d={it->first.first,it->first.second};
      int sign=SpinCSF::Apply(false,p,from,d);
      if (sign) sign*=SpinCSF::Apply(true,p,to,d);
      if (sign) out[make_pair(d.alpha,d.beta)]+=sign*it->second;
    }
  return out;
}

} // namespace

vector<SpinDeterminant> SpinCSF::Determinants(int norb,int nalpha,int nbeta)
{
  vector<SpinDeterminant> dets;
  if (norb<0 || norb>MaxOrbitals || nalpha<0 || nbeta<0 ||
      nalpha>norb || nbeta>norb) return dets;
  const vector<unsigned> a=Strings(norb,nalpha), b=Strings(norb,nbeta);
  for (size_t i=0;i<a.size();i++)
    for (size_t j=0;j<b.size();j++)
    {
      SpinDeterminant d={a[i],b[j]};
      dets.push_back(d);
    }
  return dets;
}

int SpinCSF::Apply(bool create,int orb,int spin,SpinDeterminant& d)
{
  unsigned& s=(spin==0)?d.alpha:d.beta;
  const unsigned bit=1u<<orb;
  if (bool(s&bit)==create) return 0;
  // Spin-orbitals before (orb,spin): all lower alpha, plus every alpha for beta.
  int before=__builtin_popcount(s&(bit-1));
  if (spin==1) before+=__builtin_popcount(d.alpha);
  s^=bit;
  return (before%2)?-1:1;
}

vector<double> SpinCSF::S2Matrix(const vector<SpinDeterminant>& dets,int norb)
{
  const size_t n=dets.size();
  map<pair<unsigned,unsigned>,size_t> index;
  for (size_t i=0;i<n;i++) index[make_pair(dets[i].alpha,dets[i].beta)]=i;
  vector<double> m(n*n,0.0);
  for (size_t j=0;j<n;j++)
  {
    const double sz=0.5*(__builtin_popcount(dets[j].alpha)-
                         __builtin_popcount(dets[j].beta));
    Expansion e;
    e[make_pair(dets[j].alpha,dets[j].beta)]=1.0;
    // S+ = sum_p a+_{p alpha} a_{p beta}; S- = sum_p a+_{p beta} a_{p alpha}
    const Expansion r=SpinShift(SpinShift(e,1,0,norb),0,1,norb);
    m[j*n+j]+=sz*sz+sz;
    for (Expansion::const_iterator it=r.begin();it!=r.end();++it)
      m[index.at(it->first)*n+j]+=it->second;
  }
  return m;
}

double SpinCSF::MaxAsymmetry(const vector<double>& m,size_t n)
{
  double worst=0.0;
  for (size_t i=0;i<n;i++)
    for (size_t j=0;j<i;j++)
      worst=max(worst,fabs(m[i*n+j]-m[j*n+i]));
  return worst;
}

bool SpinCSF::Build(int norb,int nalpha,int nbeta,double tol,
                    vector<SpinDeterminant>& dets,
                    vector<SpinFunction>& csfs,string& error)
{
  csfs.clear();
  if (norb<1 || norb>MaxOrbitals)
  {
    ostringstream os;
    os << "spin space requires 1.." << MaxOrbitals << " active orbitals, got " << norb;
    error=os.str(); return false;
  }
  if (nalpha<0 || nbeta<0 || nalpha>norb || nbeta>norb)
  {
    ostringstream os;
    os << "sector " << nalpha << "alpha/" << nbeta << "beta does not fit in "
       << norb << " active orbitals";
    error=os.str(); return false;
  }
  dets=Determinants(norb,nalpha,nbeta);
  const size_t n=dets.size();

  // S^2 conserves the spatial configuration: build and diagonalize each block.
  map<pair<unsigned,unsigned>,vector<size_t> > blocks;
  for (size_t i=0;i<n;i++)
    blocks[make_pair(dets[i].alpha&dets[i].beta,dets[i].alpha^dets[i].beta)].push_back(i);
  for (map<pair<unsigned,unsigned>,vector<size_t> >::const_iterator b=blocks.begin();
       b!=blocks.end();++b)
  {
    const vector<size_t>& idx=b->second;
    const int m=int(idx.size());
    vector<SpinDeterminant> block;
    for (int i=0;i<m;i++) block.push_back(dets[idx[i]]);
    vector<double> a=S2Matrix(block,norb), w(m);
    if (MaxAsymmetry(a,m)>tol)
    { error="S^2 matrix is not Hermitian within tolerance"; return false; }
    if (LAPACKE_dsyev(LAPACK_ROW_MAJOR,'V','U',m,&a[0],m,&w[0])!=0)
    { error="LAPACKE_dsyev failed on an S^2 configuration block"; return false; }
    for (int k=0;k<m;k++)
    {
      SpinFunction f;
      f.s2=w[k];
      f.two_s=int(floor(sqrt(1.0+4.0*max(0.0,w[k]))-1.0+0.5));
      f.doubly=b->first.first; f.singly=b->first.second;
      const double exact=0.25*f.two_s*(f.two_s+2);
      if (fabs(w[k]-exact)>tol)
      {
        ostringstream os;
        os << "S^2 eigenvalue " << w[k] << " is not S(S+1) within " << tol;
        error=os.str(); return false;
      }
      f.det=idx;
      f.coef.resize(m);
      // Phase: largest-magnitude coefficient (first on ties) positive.
      int big=0;
      for (int i=1;i<m;i++) if (fabs(a[i*m+k])>fabs(a[big*m+k])+1.0e-12) big=i;
      const double phase=(a[big*m+k]<0.0)?-1.0:1.0;
      for (int i=0;i<m;i++) f.coef[i]=phase*a[i*m+k];
      csfs.push_back(f);
    }
  }
  return true;
}

bool SpinCSF::HasMultiplet(const vector<SpinFunction>& csfs,int two_s)
{
  for (size_t i=0;i<csfs.size();i++) if (csfs[i].two_s==two_s) return true;
  return false;
}

namespace {
const char* const multiplet_names[]={"SINGLET","DOUBLET","TRIPLET","QUARTET"};
}

string SpinCSF::MultipletName(int two_s)
{
  if (two_s>=0 && two_s<4) return multiplet_names[two_s];
  ostringstream os; os << "MULTIPLICITY_" << two_s+1;
  return os.str();
}

int SpinCSF::MultipletFromName(const string& name)
{
  for (int i=0;i<4;i++) if (name==multiplet_names[i]) return i;
  return -1;
}

char SpinCSF::MultipletLetter(int two_s)
{
  return (two_s>=0 && two_s<4) ? "SDTQ"[two_s] : 0;
}
