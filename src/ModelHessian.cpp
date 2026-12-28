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
#include <cmath>

#include <Element.h>
#include <ModelHessian.h>

using namespace std;

namespace {

double Distance(const vector<double>& x,int a,int b)
{
  double s=0.0;
  for (int k=0;k<3;k++) s+=(x[3*a+k]-x[3*b+k])*(x[3*a+k]-x[3*b+k]);
  return sqrt(s);
}

// B8.  The lower bound of 1 is deMon2k's (hlindh.f), not Lindh's formula.
double Rho(const vector<int>& z,const vector<double>& x,int a,int b)
{
  static const double alpha[3][3]={{1.0000,0.3949,0.3949},{0.3949,0.2800,0.2800},{0.3949,0.2800,0.2800}};
  static const double rref[3][3]={{1.35,2.10,2.53},{2.10,2.87,3.40},{2.53,3.40,3.40}};
  const int p=z[a]<=2?0:(z[a]<=10?1:2),q=z[b]<=2?0:(z[b]<=10?1:2);
  const double r=Distance(x,a,b);
  return max(1.0,exp(alpha[p][q]*(rref[p][q]*rref[p][q]-r*r)));
}

}   // namespace

void ModelForceConstants(HessianModel model,const Internals& ic,const vector<double>& x,vector<double>& k)
{
  const vector<int>& z=ic.z;
  k.assign(ic.prim.size(),1.0);   // B3
  if (model==HessianModel::Unity) return;
  for (size_t i=0;i<ic.prim.size();i++)
  {
    const Primitive& p=ic.prim[i];
    const int* a=p.atom;
    const bool stretch=p.kind==Primitive::Stretch,dihedral=p.kind==Primitive::Dihedral;
    if (model==HessianModel::Baker) k[i]=stretch?0.5:(dihedral?0.1:0.2);   // B4
    else if (model==HessianModel::Lindh)   // B9
      k[i]=stretch?0.45*Rho(z,x,a[0],a[1]):(dihedral?0.005*Rho(z,x,a[0],a[1])*Rho(z,x,a[1],a[2])*Rho(z,x,a[2],a[3])
                                                     :0.15*Rho(z,x,a[0],a[1])*Rho(z,x,a[1],a[2]));
    else if (stretch)   // B5; the clamps of B5-B7 are deMon2k's (hfischer.f)
      k[i]=0.3601*exp(-1.944*min(1.0,max(0.0,Distance(x,a[0],a[1])-ELEMENT_COV_R[z[a[0]]]-ELEMENT_COV_R[z[a[1]]])));
    else if (!dihedral)   // B6
    {
      const double c12=ELEMENT_COV_R[z[a[0]]]+ELEMENT_COV_R[z[a[1]]],c23=ELEMENT_COV_R[z[a[1]]]+ELEMENT_COV_R[z[a[2]]];
      k[i]=0.089+0.110*pow(c12*c23,0.42)*exp(max(0.0,-0.440*(Distance(x,a[0],a[1])+Distance(x,a[1],a[2])-c12-c23)));
    }
    else   // B7
    {
      int links=0;
      for (int o=0;o<ic.Natom();o++) if (o!=a[1] && o!=a[2]) links+=Internals::Linked(z,x,a[1],o)+Internals::Linked(z,x,a[2],o);
      const double c23=ELEMENT_COV_R[z[a[1]]]+ELEMENT_COV_R[z[a[2]]],r23=Distance(x,a[1],a[2]);
      k[i]=0.0015+14.0*pow(double(links),0.57)*exp(max(0.0,-2.85*(r23-c23)))/pow(r23*c23,4.0);
    }
  }
}

void ModelHessian(HessianModel model,const Internals& ic,const vector<double>& x,vector<double>& hs)
{
  const int np=ic.prim.size(),nd=3*ic.Natom();
  vector<double> k,B,hx(nd*nd,0.0);
  ModelForceConstants(model,ic,x,k);
  ic.Wilson(x,B);
  for (int p=0;p<np;p++) for (int i=0;i<nd;i++)
  {
    if (B[p*nd+i]==0.0) continue;
    for (int j=0;j<nd;j++) hx[i*nd+j]+=B[p*nd+i]*k[p]*B[p*nd+j];
  }
  ic.Hessian(x,hx,hs);
}

bool UpdateBFGS(vector<double>& h,const vector<double>& delta,const vector<double>& gamma)
{
  const int n=delta.size();
  vector<double> hd(n,0.0);
  double gd=0.0,dhd=0.0;
  for (int i=0;i<n;i++) { for (int j=0;j<n;j++) hd[i]+=h[i*n+j]*delta[j]; gd+=gamma[i]*delta[i]; }
  for (int i=0;i<n;i++) dhd+=delta[i]*hd[i];
  if (gd<1.0e-13 || dhd<1.0e-13) return false;   // deMon2k checks only the first
  for (int i=0;i<n;i++) for (int j=0;j<n;j++) h[i*n+j]+=gamma[i]*gamma[j]/gd-hd[i]*hd[j]/dhd;
  return true;
}
