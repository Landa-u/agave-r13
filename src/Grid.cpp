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

#include <iostream> 
#include <vector>
#include <cmath>

#include <Atom.h>
#include <Becke.h>
#include <Grid.h>
#include <Structure.h>
#include <Vector.h>

using namespace std;

Grid::Grid()
{
  revision=0;
  double lat[12] = {-5.0,-5.0,-5.0,5.0,-5.0,-5.0,-5.0,5.0,-5.0,-5.0,-5.0,5.0};
  SetLattice(lat,0.5);
}



void Grid::GetCubePoints(int i,int j,int k, Vector r[8])
{
  r[0] = Vector(vertex[0]+dstep[1]*(i-1)+dstep[2]*j    +dstep[3]*(k-1));
  r[1] = Vector(vertex[0]+dstep[1]*i    +dstep[2]*j    +dstep[3]*(k-1));
  r[2] = Vector(vertex[0]+dstep[1]*i    +dstep[2]*(j-1)+dstep[3]*(k-1));
  r[3] = Vector(vertex[0]+dstep[1]*(i-1)+dstep[2]*(j-1)+dstep[3]*(k-1));
  r[4] = Vector(vertex[0]+dstep[1]*(i-1)+dstep[2]*j    +dstep[3]*k);
  r[5] = Vector(vertex[0]+dstep[1]*i    +dstep[2]*j    +dstep[3]*k);
  r[6] = Vector(vertex[0]+dstep[1]*i    +dstep[2]*(j-1)+dstep[3]*k);
  r[7] = Vector(vertex[0]+dstep[1]*(i-1)+dstep[2]*(j-1)+dstep[3]*k);
}


void Grid::GetLattice(double* lat)
{
  lat[0] = vertex[0].x;
  lat[1] = vertex[0].y;
  lat[2] = vertex[0].z;
  for (int i=1;i<4;i++)
  {
    lat[3*i] = vertex[i].x;
    lat[3*i+1] = vertex[i].y;
    lat[3*i+2] = vertex[i].z;
  }
}


void Grid::SetLattice(double* lat, double boxmesh)
{
  for (int i=0;i<4;i++)
  {
    vertex[i] = Vector(&lat[3*i]);
    if (i>0) 
    {
      dstep[i] = vertex[i]-vertex[0];
      double norm = dstep[i].Norm();
      npoint[i] = int(norm/boxmesh) + 1;
      dstep[i] ^= boxmesh;
    }
  }
  npoint[0] = npoint[1]*npoint[2]*npoint[3];
  revision++;
}

void Grid::GetRowOfPoints(int indx, int b,int c, double* x,double *y, double *z)
{
  int i,n;

  n = npoint[indx];

  Vector v = vertex[0];

  if (indx==1)
  {
    v += dstep[2]*b;
    v += dstep[3]*c;
    for (i=0;i<n;i++)
    {
      x[i] = v.x;
      y[i] = v.y;
      z[i] = v.z; 
      v += dstep[1];
    }
  }
  else if (indx==2)
  {
    v += dstep[3]*b;
    v += dstep[1]*c;
    for (i=0;i<n;i++)
    {
      x[i] = v.x;
      y[i] = v.y;
      z[i] = v.z; 
      v += dstep[2];
    }
  }
  else if (indx==3)
  {
    v += dstep[1]*b;
    v += dstep[2]*c;
    for (i=0;i<n;i++)
    {
      x[i] = v.x;
      y[i] = v.y;
      z[i] = v.z; 
      v += dstep[3];
    }
  }
}


int Grid::Index(int i,int j,int k) const
{
  return k*npoint[1]*npoint[2]+j*npoint[1]+i;
}

bool Grid::FractionalCoordinates(double x,double y,double z,
                                 double *fi,double *fj,double *fk) const
{
  const Vector a=dstep[1],b=dstep[2],c=dstep[3];
  const double det=a.x*(b.y*c.z-b.z*c.y)
                  -a.y*(b.x*c.z-b.z*c.x)
                  +a.z*(b.x*c.y-b.y*c.x);
  if (std::fabs(det)<1.0e-18) return false;

  const double rx=x-vertex[0].x;
  const double ry=y-vertex[0].y;
  const double rz=z-vertex[0].z;

  if (fi) *fi=(rx*(b.y*c.z-b.z*c.y)
              -ry*(b.x*c.z-b.z*c.x)
              +rz*(b.x*c.y-b.y*c.x))/det;
  if (fj) *fj=(a.x*(ry*c.z-rz*c.y)
              -a.y*(rx*c.z-rz*c.x)
              +a.z*(rx*c.y-ry*c.x))/det;
  if (fk) *fk=(a.x*(b.y*rz-b.z*ry)
              -a.y*(b.x*rz-b.z*rx)
              +a.z*(b.x*ry-b.y*rx))/det;
  return true;
}

void Grid::ApplyBeckeWeights(Structure* mol, int target,
                             double* gx, double* gy, double* gz,
                             double* gw, int npts) const
{
  if (!mol || npts <= 0 || !gx || !gy || !gz || !gw) return;
  const int natom = mol->Natom();
  if (natom <= 1 || target < 0 || target >= natom) return;

  std::vector<double> coord(3 * natom);
  std::vector<double> dist(static_cast<std::size_t>(natom) * natom, 0.0);
  for (int i = 0; i < natom; ++i)
  {
    coord[3*i]     = mol->atom[i]->x;
    coord[3*i + 1] = mol->atom[i]->y;
    coord[3*i + 2] = mol->atom[i]->z;
  }
  for (int i = 1; i < natom; ++i)
  {
    for (int j = 0; j < i; ++j)
    {
      const double dx = coord[3*i]     - coord[3*j];
      const double dy = coord[3*i + 1] - coord[3*j + 1];
      const double dz = coord[3*i + 2] - coord[3*j + 2];
      const double rij = std::sqrt(dx*dx + dy*dy + dz*dz);
      dist[i * natom + j] = rij;
      dist[j * natom + i] = rij;
    }
  }

  std::vector<double> w(static_cast<std::size_t>(npts));
  CalculateBeckeWeights(gx, gy, gz, static_cast<std::size_t>(npts),
                        &coord[0], &dist[0],
                        static_cast<std::size_t>(natom),
                        static_cast<std::size_t>(target), &w[0]);
  for (int i = 0; i < npts; ++i)
    gw[i] *= w[i];
}
