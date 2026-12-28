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

#include <DispersionD2.h>
#include <Units.h>

using namespace std;

static const int D2_MAXZ=103;
// Q. Wu, W. Yang, J. Chem. Phys. 116, 515 (2002) for H, C, N, O; A. Rappe et al., J. Am. Chem. Soc. 114, 10024 (1992) for the rest.  Hartree bohr^6.
static const double D2_C6[D2_MAXZ+1]={
  0.000, 2.845, 1.109, 0.787, 5.278, 121.048, 26.360, 19.480, 12.415, 10.518,
  7.092, 3.068, 12.247, 607.850, 366.281, 225.171, 171.641, 124.577, 89.929, 15.588,
  53.271, 3.529, 2.528, 2.243, 1.662, 1.272, 1.151, 1.140, 1.128, 1.323,
  8.008, 427.057, 338.151, 256.927, 233.506, 196.854, 161.014, 28.148, 79.470, 14.639,
  9.309, 8.608, 6.569, 5.059, 5.500, 4.857, 4.136, 5.085, 17.660, 687.064,
  590.699, 485.947, 460.826, 408.586, 351.585, 55.478, 136.217, 4.710, 3.815, 3.191,
  3.030, 2.610, 2.209, 2.109, 1.907, 1.716, 1.649, 1.595, 1.545, 1.285,
  47.195, 13.842, 10.036, 11.930, 8.126, 6.365, 4.954, 5.560, 5.066, 7.218,
  21.891, 665.972, 605.780, 523.633, 514.357, 473.466, 421.345, 100.451, 144.928, 8.478,
  5.789, 5.146, 4.890, 4.444, 3.742, 3.035, 2.554, 2.615, 2.495, 2.245,
  2.193, 1.966, 1.875, 1.833};
// A. Bondi, J. Phys. Chem. 68, 441 (1964), with 2.00 where Bondi gives none.  Angstrom.
// deMon2k never sets Zn (physcon.f:339 assigns element 41 in its place), Fr, Ra, Ac and Pa: here Zn is Bondi's 1.39 and the other four 2.00.
static const double D2_RADIUS[D2_MAXZ+1]={
  0.00, 1.20, 1.40, 1.82, 2.00, 2.00, 1.70, 1.55, 1.52, 1.47,
  1.54, 2.27, 1.73, 2.00, 2.10, 1.80, 1.80, 1.75, 1.88, 2.75,
  2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 1.63, 1.40,
  1.39, 1.87, 2.00, 1.85, 1.90, 1.85, 2.02, 2.00, 2.00, 2.00,
  2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 1.63, 1.72, 1.58, 1.93,
  2.17, 2.00, 2.06, 1.98, 2.16, 2.00, 2.00, 2.00, 2.00, 2.00,
  2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00,
  2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 1.72, 1.66,
  1.55, 1.96, 2.02, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00,
  2.00, 2.00, 1.86, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00,
  2.00, 2.00, 2.00, 2.00};
static const double D2_ALPHA=23.0;

DispersionD2::DispersionD2(const vector<int>& atomic_number)
{
  for (size_t a=0;a<atomic_number.size();a++)
  {
    const int z=atomic_number[a];
    if (z<0 || z>D2_MAXZ) { error="no_d2_parameters"; c6.push_back(0.0); radius.push_back(0.0); continue; }
    c6.push_back(D2_C6[z]); radius.push_back(AngstromToBohr(D2_RADIUS[z]));
  }
}

double DispersionD2::Add(const vector<double>& x,vector<double>* g)
{
  const size_t N=c6.size();
  // Not a number makes Engine fail with non_finite_result instead of publishing a term without its pairs
  if (!error.empty() || x.size()!=3*N || radius.size()!=N) return NAN;
  for (size_t a=0;a<N;a++) if (c6[a]<0.0) return NAN;
  double energy=0.0;
  for (size_t a=0;a<N;a++)
    for (size_t b=a+1;b<N;b++)
    {
      if (c6[a]==0.0 || c6[b]==0.0) continue;
      const double d[3]={x[3*a]-x[3*b],x[3*a+1]-x[3*b+1],x[3*a+2]-x[3*b+2]};
      const double R=sqrt(d[0]*d[0]+d[1]*d[1]+d[2]*d[2]);
      if (R==0.0) continue;
      const double c=2.0*c6[a]*c6[b]/(c6[a]+c6[b]),R0=radius[a]+radius[b];
      const double w=exp(-D2_ALPHA*(R/R0-1.0)),f=1.0/(1.0+w),R6=pow(R,6);
      energy-=s6*c*f/R6;
      if (!g) continue;
      const double dEdR=-s6*c*(D2_ALPHA/R0*w*f*f-6.0*f/R)/R6;
      for (int k=0;k<3;k++) { (*g)[3*a+k]+=dEdR*d[k]/R; (*g)[3*b+k]-=dEdR*d[k]/R; }
    }
  return energy;
}
