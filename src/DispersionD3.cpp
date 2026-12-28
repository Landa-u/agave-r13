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

#include <DispersionD3.h>
#include <DispersionD3Data.h>
#include <Units.h>

using namespace std;

static const double D3_K1=16.0,D3_K2=4.0/3.0,D3_K3=4.0;
// Where the block of the pair a <= b starts in D3_C6REF
struct D3Offset
{
  int at[D3_MAXZ+1][D3_MAXZ+1];
  D3Offset()
  {
    int next=0;
    for (int a=1;a<=D3_MAXZ;a++)
      for (int b=a;b<=D3_MAXZ;b++) { at[a][b]=next; next+=D3_NREF[a]*D3_NREF[b]; }
  }
};
static const D3Offset d3_offset;

DispersionD3::DispersionD3(const vector<int>& atomic_number) : z(atomic_number)
{
  for (size_t a=0;a<z.size();a++) if (z[a]<0 || z[a]>D3_MAXZ) error="no_d3_parameters";
}

static double D3Distance(const vector<double>& x,size_t a,size_t b)
{
  const double d[3]={x[3*a]-x[3*b],x[3*a+1]-x[3*b+1],x[3*a+2]-x[3*b+2]};
  return sqrt(d[0]*d[0]+d[1]*d[1]+d[2]*d[2]);
}

// Counting function of one neighbour at distance R, rc the sum of covalent radii, and its derivative with R
static double D3Count(double R,double rc,double* dR)
{
  const double w=exp(-D3_K1*(D3_K2*rc/R-1.0)),f=1.0/(1.0+w);
  *dR=-D3_K1*D3_K2*rc/(R*R)*w*f*f;
  return f;
}

// C6 of the pair and its derivatives with the two coordination numbers; false if the pair has no reference C6
static bool D3C6(int za,int zb,double cna,double cnb,double* c6,double* da,double* db)
{
  const int na=D3_NREF[za],nb=D3_NREF[zb];
  double W=0.0,Z=0.0,Wa=0.0,Za=0.0,Wb=0.0,Zb=0.0,nearest=INFINITY;
  // The weights are taken relative to the largest one: far from every reference they would all underflow to 0/0
  for (int pass=0;pass<2;pass++)
    for (int i=0;i<na;i++)
      for (int j=0;j<nb;j++)
      {
        const double ref=za<=zb?D3_C6REF[d3_offset.at[za][zb]+i*nb+j]:D3_C6REF[d3_offset.at[zb][za]+j*na+i];
        if (ref<=0.0) continue;
        const double ua=cna-D3_CNREF[za][i],ub=cnb-D3_CNREF[zb][j],u=ua*ua+ub*ub;
        if (pass==0) { nearest=min(nearest,u); continue; }
        const double L=exp(-D3_K3*(u-nearest));
        W+=L; Z+=L*ref;
        Wa-=2.0*D3_K3*ua*L; Za-=2.0*D3_K3*ua*L*ref;
        Wb-=2.0*D3_K3*ub*L; Zb-=2.0*D3_K3*ub*L*ref;
      }
  if (!(W>0.0)) return false;
  *c6=Z/W; *da=(Za*W-Wa*Z)/(W*W); *db=(Zb*W-Wb*Z)/(W*W);
  return true;
}

double DispersionD3::Add(const vector<double>& x,vector<double>* g)
{
  const size_t N=z.size();
  // Not a number makes Engine fail with non_finite_result instead of publishing a term that is not the one asked for
  if (!error.empty() || x.size()!=3*N || !std::isfinite(s6+s8+a1+a2)) return NAN;
  coordination.assign(N,0.0);
  for (size_t a=0;a<N;a++)
    for (size_t b=a+1;b<N;b++)
    {
      if (z[a]==0 || z[b]==0) continue;
      const double R=D3Distance(x,a,b);
      if (R==0.0) return NAN;   // two atoms at one point have no coordination number
      double dR;
      const double c=D3Count(R,AngstromToBohr(D3_RCOV[z[a]]+D3_RCOV[z[b]]),&dR);
      coordination[a]+=c; coordination[b]+=c;
    }
  double energy=0.0;
  vector<double> dEdCN(N,0.0);
  for (size_t a=0;a<N;a++)
    for (size_t b=a+1;b<N;b++)
    {
      if (z[a]==0 || z[b]==0) continue;
      double c6,da,db;
      if (!D3C6(z[a],z[b],coordination[a],coordination[b],&c6,&da,&db)) return NAN;
      const double q=1.5*sqrt(sqrt((double)z[a])*D3_R2R4[z[a]]*sqrt((double)z[b])*D3_R2R4[z[b]]),f=a1*sqrt(q)+a2;
      const double R=D3Distance(x,a,b),D6=pow(R,6)+pow(f,6),D8=pow(R,8)+pow(f,8),F=s6/D6+s8*q/D8;
      energy-=c6*F;
      dEdCN[a]-=da*F; dEdCN[b]-=db*F;
      if (!g) continue;
      const double t=c6*(6.0*s6*pow(R,5)/(D6*D6)+8.0*s8*q*pow(R,7)/(D8*D8))/R;
      for (int k=0;k<3;k++) { const double v=t*(x[3*a+k]-x[3*b+k]); (*g)[3*a+k]+=v; (*g)[3*b+k]-=v; }
    }
  if (!g) return energy;
  // The coordination numbers move with every distance: dE/dCN of both atoms of the pair
  for (size_t a=0;a<N;a++)
    for (size_t b=a+1;b<N;b++)
    {
      if (z[a]==0 || z[b]==0) continue;
      double dR;
      const double R=D3Distance(x,a,b);
      D3Count(R,AngstromToBohr(D3_RCOV[z[a]]+D3_RCOV[z[b]]),&dR);
      const double t=(dEdCN[a]+dEdCN[b])*dR/R;
      for (int k=0;k<3;k++) { const double v=t*(x[3*a+k]-x[3*b+k]); (*g)[3*a+k]+=v; (*g)[3*b+k]-=v; }
    }
  return energy;
}
