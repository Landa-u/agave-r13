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
#include <math.h>
#include <string.h>

#include <algorithm>
#include <iostream>
#include <vector>

#include <Becke.h>
#include <Element.h>
#include <Lebedev.h>
#include <Structure.h>
#include <Atom.h>
#include <Math.h>

using namespace std;

Becke::Becke()
{
  derivative_workspace_atoms=0;
}

void Becke::BuildAtomicGrid(int nradp, int nangp, double *gxref, double *gyref,
double *gzref, double *gwref, double scale)
{
  int irad,iang,igp;
  double solida;

  // Get radial points
  double r[nradp];
  double wr[nradp];
  if (scale>0.0) EulerMaclaurin(r,wr,nradp,scale);
  else RadialQuadratures(r,wr,nradp);

  // Generate angular distributions
  igp = 0;
  for (irad=0;irad<nradp;irad++)
  {
    solida = 4.0*M_PI*pow(r[irad],2.0);
    double x[nangp];
    double y[nangp];
    double z[nangp];
    double wa[nangp];
    ld_by_order(nangp,x,y,z,wa);
    for (iang=0;iang<nangp;iang++)
    {
      gxref[igp] = x[iang]*r[irad];
      gyref[igp] = y[iang]*r[irad];
      gzref[igp] = z[iang]*r[irad];
      gwref[igp] = wr[irad]*wa[iang]*solida;
      igp++;
    }
  }
}

// P.M.W. Gill, B.G. Johnson, J.A. Pople, Chem. Phys. Lett. 209, 506 (1993)
// tabla G98RAD de deMon2k (grdini.f): H-Ar, redondeada a 0.01 angstrom
double Becke::RadialScale(int z)
{
  static const double r[19]={0.0,0.0,0.31,
    1.63,1.08,0.81,0.65,0.54,0.47,0.40,0.36,
    2.16,1.67,1.36,1.15,0.99,0.87,0.78,0.70};
  if (z==1) return 1.0;
  return (z<1 || z>18) ? 0.0 : r[z]*1.8897261349309467;
}

// r=R(u/(1-u))^2, u=i/(n+1)
// C.W. Murray, N.C. Handy, G.J. Laming, Mol. Phys. 78, 997 (1993)
void Becke::EulerMaclaurin(double *r,double *w,int n,double scale)
{
  for (int i=0;i<n;i++)
  {
    const double u=double(i+1)/double(n+1);
    r[i] = scale*pow(u/(1.0-u),2.0);
    w[i] = 2.0*scale*u/pow(1.0-u,3.0)/double(n+1);
  }
}

// Radial quadrature
// Transformed Gauss-Chebyshev quadratures
void Becke::RadialQuadratures(double *r,double *w,int n)
{
  int i;

  TSKGC(r,w,n);

  for (i=0;i<n;i++)
  {
    w[i] = (w[i]/(1.0-r[i]))/log(2.0);
    r[i] = 1.0 - log(1.0-r[i])/log(2.0);
  }
}

// Transformed second kind Gauss-Chebyshev quadratures
// J. M. Perez-Jorda, E. San-Fabian, F. Moscardo,
// Comput. Phys. Commun. 70, 271 (1992).
//
// J. M. Perez-Jorda, A. Becke, E. San-Fabian,
// J. Chem. Phys. 100, 6520 (1994).
void Becke::TSKGC(double *x,double *w,int n)
{
  int i;
  double ct,st,st2,t;

  for (i=0;i<int((n+1)/2);i++)
  {
    t = M_PI*double(i+1)/double(n+1);
    ct = cos(t);
    st = sin(t);
    st2 = st*st;
    x[i] = double(2*i-n+1)/double(n+1)-2.0*(1.0+2.0*st2/3.0)*ct*st/M_PI;
    w[i] = 16.0*st2*st2/double(3*(n+1));
    x[n-i-1] = -x[i];
    w[n-i-1] = w[i];
  }
}

double BeckeCutoff3(double mu)
{
  mu = 0.5 * mu * (3.0 - mu * mu);
  mu = 0.5 * mu * (3.0 - mu * mu);
  mu = 0.5 * mu * (3.0 - mu * mu);
  return mu;
}

void CalculateBeckeWeights(const double* gx, const double* gy, const double* gz,
                           std::size_t npts,
                           const double* coord, const double* dist,
                           std::size_t natoms, std::size_t target,
                           double* w)
{
  const std::size_t B = 256;
  std::vector<double> rbuf(natoms * B), pbuf(natoms * B);

  for (std::size_t g0 = 0; g0 < npts; g0 += B) {
    const std::size_t nb = std::min(B, npts - g0);

    for (std::size_t a = 0; a < natoms; ++a) {
      const double ax = coord[3*a], ay = coord[3*a + 1], az = coord[3*a + 2];
      double* __restrict r = &rbuf[a * B];
      double* __restrict p = &pbuf[a * B];
      const double* __restrict x = gx + g0;
      const double* __restrict y = gy + g0;
      const double* __restrict z = gz + g0;
      for (std::size_t g = 0; g < nb; ++g) {
        const double dx = x[g] - ax, dy = y[g] - ay, dz = z[g] - az;
        r[g] = __builtin_sqrt(dx*dx + dy*dy + dz*dz);
        p[g] = 1.0;
      }
    }

    for (std::size_t i = 1; i < natoms; ++i) {
      const double* __restrict ri = &rbuf[i * B];
      double* __restrict pi = &pbuf[i * B];
      for (std::size_t j = 0; j < i; ++j) {
        const double inv = 1.0 / dist[i * natoms + j];
        const double* __restrict rj = &rbuf[j * B];
        double* __restrict pj = &pbuf[j * B];
        for (std::size_t g = 0; g < nb; ++g) {
          const double f = BeckeCutoff3((ri[g] - rj[g]) * inv);
          pi[g] *= (1.0 - f);
          pj[g] *= (1.0 + f);
        }
      }
    }

    const double* __restrict pt = &pbuf[target * B];
    for (std::size_t g = 0; g < nb; ++g) {
      double zsum = 0.0;
      for (std::size_t a = 0; a < natoms; ++a) zsum += pbuf[a * B + g];
      w[g0 + g] = pt[g] / zsum;
    }
  }
}

// Build and apply Becke weights
// Lit.: A.D. Becke, J. Chem. Phys. 88, 2547 (1988)
void Becke::Weights(Structure *mol, int id, double *gx,double *gy,double *gz,double *gw, int n)
{
  if (!mol || n <= 0) return;
  const int natom = mol->Natom();
  if (natom <= 1 || id < 0 || id >= natom) return;

  std::vector<double> coord(3 * natom);
  std::vector<double> dist(static_cast<std::size_t>(natom) * natom, 0.0);
  for (int iatom = 0; iatom < natom; ++iatom)
  {
    coord[3*iatom]     = mol->atom[iatom]->x;
    coord[3*iatom + 1] = mol->atom[iatom]->y;
    coord[3*iatom + 2] = mol->atom[iatom]->z;
  }
  for (int iatom = 1; iatom < natom; ++iatom)
  {
    for (int jatom = 0; jatom < iatom; ++jatom)
    {
      const double dx = coord[3*iatom]     - coord[3*jatom];
      const double dy = coord[3*iatom + 1] - coord[3*jatom + 1];
      const double dz = coord[3*iatom + 2] - coord[3*jatom + 2];
      const double rij = std::sqrt(dx*dx + dy*dy + dz*dz);
      dist[iatom * natom + jatom] = rij;
      dist[jatom * natom + iatom] = rij;
    }
  }

  std::vector<double> w(static_cast<std::size_t>(n));
  CalculateBeckeWeights(gx, gy, gz, static_cast<std::size_t>(n),
                        &coord[0], &dist[0],
                        static_cast<std::size_t>(natom),
                        static_cast<std::size_t>(id), &w[0]);
  for (int i = 0; i < n; ++i)
    gw[i] *= w[i];
}

// Becke partition p_id/sum_A p_A and its analytical derivatives with respect
// to every nuclear Cartesian coordinate.  The quadrature point belongs to the
// atomic grid id, so it translates together with that atom.
double Becke::PartitionWeightAndDerivatives(Structure *mol,int id,
 double x,double y,double z,double *dwx,double *dwy,double *dwz)
{
  const int natom=mol ? mol->Natom() : 0;
  if (natom<1 || id<0 || id>=natom) return 0.0;
  const int nd=3*natom;
  if (derivative_workspace_atoms!=natom)
  {
    derivative_workspace_atoms=natom;
    derivative_radius.resize(natom);
    derivative_partition_product.resize(natom);
    derivative_radius_jacobian.resize(natom*nd);
    derivative_product_jacobian.resize(natom*nd);
    derivative_sum_jacobian.resize(nd);
  }
  std::fill(derivative_radius.begin(),derivative_radius.end(),0.0);
  std::fill(derivative_partition_product.begin(),derivative_partition_product.end(),1.0);
  std::fill(derivative_radius_jacobian.begin(),derivative_radius_jacobian.end(),0.0);
  std::fill(derivative_product_jacobian.begin(),derivative_product_jacobian.end(),0.0);
  std::fill(derivative_sum_jacobian.begin(),derivative_sum_jacobian.end(),0.0);
  vector<double>& radius=derivative_radius;
  vector<double>& p=derivative_partition_product;
  vector<double>& dr=derivative_radius_jacobian;
  vector<double>& dp=derivative_product_jacobian;

  for (int i=0;i<natom;i++)
  {
    const double u[3]={mol->atom[i]->x-x,
                       mol->atom[i]->y-y,
                       mol->atom[i]->z-z};
    radius[i]=sqrt(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]);
    const double inv=(radius[i]>1.0e-14 ? 1.0/radius[i] : 0.0);
    for (int a=0;a<natom;a++) for (int q=0;q<3;q++)
      dr[i*nd+3*a+q]=u[q]*inv*((i==a?1.0:0.0)-(id==a?1.0:0.0));
  }

  for (int i=1;i<natom;i++) for (int j=0;j<i;j++)
  {
    const double rij[3]={mol->atom[i]->x-mol->atom[j]->x,
                         mol->atom[i]->y-mol->atom[j]->y,
                         mol->atom[i]->z-mol->atom[j]->z};
    const double distance=sqrt(rij[0]*rij[0]+rij[1]*rij[1]+rij[2]*rij[2]);
    if (distance<=1.0e-14) continue;
    const double mu=(radius[i]-radius[j])/distance;
    const double f1=Function(mu);
    const double f2=Function(f1);
    const double f3=Function(f2);
    const double chain=1.5*(1.0-mu*mu)*
                       1.5*(1.0-f1*f1)*
                       1.5*(1.0-f2*f2);
    const double fi=1.0-f3,fj=1.0+f3;
    const double oldpi=p[i],oldpj=p[j];
    p[i]*=fi; p[j]*=fj;
    for (int a=0;a<natom;a++) for (int q=0;q<3;q++)
    {
      const int aq=3*a+q;
      const double ddistance=(rij[q]/distance)*
                             ((i==a?1.0:0.0)-(j==a?1.0:0.0));
      const double dmu=(dr[i*nd+aq]-dr[j*nd+aq])/distance
                      -mu*ddistance/distance;
      const double df=chain*dmu;
      const double olddpi=dp[i*nd+aq],olddpj=dp[j*nd+aq];
      dp[i*nd+aq]=olddpi*fi-oldpi*df;
      dp[j*nd+aq]=olddpj*fj+oldpj*df;
    }
  }

  double sum=0.0;
  vector<double>& dsum=derivative_sum_jacobian;
  for (int i=0;i<natom;i++)
  {
    sum+=p[i];
    for (int aq=0;aq<nd;aq++) dsum[aq]+=dp[i*nd+aq];
  }
  if (sum<=1.0e-300) return 0.0;
  const double partition=p[id]/sum;
  for (int a=0;a<natom;a++)
  {
    dwx[a]=(dp[id*nd+3*a]*sum-p[id]*dsum[3*a])/(sum*sum);
    dwy[a]=(dp[id*nd+3*a+1]*sum-p[id]*dsum[3*a+1])/(sum*sum);
    dwz[a]=(dp[id*nd+3*a+2]*sum-p[id]*dsum[3*a+2])/(sum*sum);
  }
  return partition;
}



// Single Becke soft-step; PartitionWeightAndDerivatives chains three calls.
double Becke::Function(double mu)
{
  return 0.5*mu*(3.0 - mu*mu);
}

 
