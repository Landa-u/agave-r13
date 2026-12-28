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

#include <NoseHoover.h>

using namespace std;

static const double KBOLTZ=3.166811563e-6;     // hartree per kelvin
static const double WAVENUM=219474.6313632;    // cm-1 per hartree

NoseHoover::NoseHoover(double temperature,double wavenumber,int n)
{
  kT=KBOLTZ*temperature;
  omega=wavenumber/WAVENUM;
  length=n;
  dof=0;
  heat=0.0;
}

bool NoseHoover::Setup(int n)
{
  dof=n;
  if (length<1 || dof<1 || !(omega>0.0) || !(kT>0.0)) return false;
  // the first link carries all the dof, so it oscillates at omega (deMon2k halves)
  Q.assign(length,kT/(omega*omega));
  Q[0]*=dof;
  xi.assign(length,0.0);
  vxi.assign(length,0.0);
  heat=0.0;
  return true;
}

double NoseHoover::Energy() const
{
  double e=0.0;
  for (int k=0;k<(int)Q.size();k++) e+=0.5*Q[k]*vxi[k]*vxi[k]+(k==0?dof:1)*kT*xi[k];
  return e;
}

void NoseHoover::HalfStep(vector<double>& v,const vector<double>& mass,double dt)
{
  // Suzuki-Yoshida, sixth order, repeated NC times
  static const double W[7]={0.784513610477560,0.235573213359357,-1.177679984178870,1.315186320683906,
                            -1.177679984178870,0.235573213359357,0.784513610477560};
  const int NC=10,M=(int)Q.size();
  if (M==0) return;
  double k2=0.0,scale=1.0;   // twice the kinetic energy on entry; factor on the velocities so far
  for (size_t i=0;i<v.size();i++) k2+=mass[i]*v[i]*v[i];
  vector<double> G(M);
  for (int c=0;c<NC;c++) for (int j=0;j<7;j++)
  {
    const double d=W[j]*dt/NC;
    G[0]=k2*scale*scale-dof*kT;
    for (int k=1;k<M;k++) G[k]=Q[k-1]*vxi[k-1]*vxi[k-1]-kT;
    vxi[M-1]+=0.25*d*G[M-1]/Q[M-1];
    for (int k=M-2;k>=0;k--) { const double e=exp(-0.125*d*vxi[k+1]); vxi[k]=vxi[k]*e*e+0.25*d*G[k]/Q[k]*e; }
    for (int k=0;k<M;k++) xi[k]+=0.5*d*vxi[k];
    scale*=exp(-0.5*d*vxi[0]);
    G[0]=k2*scale*scale-dof*kT;
    for (int k=0;k<M-1;k++)
    {
      const double e=exp(-0.125*d*vxi[k+1]);
      vxi[k]=vxi[k]*e*e+0.25*d*G[k]/Q[k]*e;
      G[k+1]=Q[k]*vxi[k]*vxi[k]-kT;
    }
    vxi[M-1]+=0.25*d*G[M-1]/Q[M-1];
  }
  for (size_t i=0;i<v.size();i++) v[i]*=scale;
  heat+=0.5*k2*(scale*scale-1.0);
}
