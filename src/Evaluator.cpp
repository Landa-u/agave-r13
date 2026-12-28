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
#include <strings.h>
#include <vector>


#include <Atom.h>
#include <Basis.h>
#include <Evaluator.h>
#include <Global.h>
#include <Integrator.h>
#include <Math.h>
#include <Matrix.h>
#include <System.h>
#include <Structure.h>
#include <Species.h>
#include <Set.h>
#include <Shell.h>

using namespace std;

void GetGTODerivatives(Basis *basis, int id, double* x, double *y, double *z, double *dx, double *dy, double *dz, int n)
{
  int i,ib,is,io;

  std::vector<double> wx(n),wy(n),wz(n);

  i = 0;
  for (ib=0;ib<(signed)basis->set.size();ib++)
  {
    for (is=0;is<(signed)basis->set[ib]->shell.size();is++)
    {
      Shell *shell = basis->set[ib]->shell[is];
      for (io=0;io<shell->AOCount();io++)
      {
        if (i==id)
        {
          double x0,y0,z0;

          x0 = basis->mol->atom[ib]->x;
          y0 = basis->mol->atom[ib]->y;
          z0 = basis->mol->atom[ib]->z;
          for (int ii=0;ii<n;ii++)
          {
            wx[ii] = x[ii] - x0;
            wy[ii] = y[ii] - y0;
            wz[ii] = z[ii] - z0;
          }
          shell->EvaluateAODerivative(&wx[0],&wy[0],&wz[0],dx,dy,dz,io,n);
          return;
        }
        i++;
      }
    }
  }
};

void GetBasisDerivatives(Basis *basis, double x, double y, double z,
 double *dx, double *dy, double *dz)
{
  int i,ib,is,io,lla;
  Shell *shell;

  double xx[1];
  double yy[1];
  double zz[1];
  double dxx[1];
  double dyy[1];
  double dzz[1];

  for (ib=0;ib<(signed)basis->set.size();ib++)
  {
    xx[0] = x - basis->mol->atom[ib]->x;
    yy[0] = y - basis->mol->atom[ib]->y;
    zz[0] = z - basis->mol->atom[ib]->z;
    for (is=0;is<(signed)basis->set[ib]->shell.size();is++)
    {
      shell = basis->set[ib]->shell[is];
      lla = shell->ll + basis->set[ib]->ll;
      for (io=0;io<shell->AOCount();io++)
      {
        i = lla + io;
        shell->EvaluateAODerivative(xx,yy,zz,dxx,dyy,dzz,io,1);
        dx[i] = dxx[0];
        dy[i] = dyy[0];
        dz[i] = dzz[0];
      }
    }
  }
};


void GetOrbitalDerivatives(Species* spec, int spin,int id, double* x, double *y, double *z, double *dx, double *dy, double *dz, int n)
{
  int i,io;

  if (!spec->C[spin]) return; // No result for null MO matrix

  int nco = spec->basis->nco;
  std::vector<double> moc(nco),gto_dx(nco),gto_dy(nco),gto_dz(nco);
  spec->C[spin]->GetColValues(id,&moc[0]);

  for (i=0;i<n;i++)
  {
    GetBasisDerivatives(spec->basis,x[i],y[i],z[i],&gto_dx[0],&gto_dy[0],&gto_dz[0]);
    dx[i] = 0.0;
    dy[i] = 0.0;
    dz[i] = 0.0;
    for (io=0;io<nco;io++)
    {
      dx[i] += gto_dx[io]*moc[io];
      dy[i] += gto_dy[io]*moc[io];
      dz[i] += gto_dz[io]*moc[io];
    }
  }
};

void GetChargeDensityDerivatives(System* sys,double* x, double *y, double *z, double *dx, double *dy, double *dz, int n, bool response)
{
  int i,ispec,ispin;

  std::vector<double> dxbuf(n),dybuf(n),dzbuf(n);
  for (i=0;i<n;i++)
  {
    dx[i] = 0.0;
    dy[i] = 0.0;
    dz[i] = 0.0;
  }
  for (ispec=0;ispec<sys->species.size();ispec++)
  {
    double charge = sys->species[ispec]->Charge();

    for (ispin=0;ispin<sys->species[ispec]->nspin;ispin++)
    {
      if (response)
	GetDensityLikeDerivatives(sys->species[ispec]->P1[ispin],
	                          sys->species[ispec]->P1[ispin],
                                  sys->species[ispec]->basis,
				  x,y,z,&dxbuf[0],&dybuf[0],&dzbuf[0],n,"None");
      else
	GetDensityLikeDerivatives(sys->species[ispec]->P[ispin],
	                          sys->species[ispec]->P[ispin],
		                  sys->species[ispec]->basis,
				  x,y,z,&dxbuf[0],&dybuf[0],&dzbuf[0],n,"None");
      for (i=0;i<n;i++)
      {
        dx[i] += dxbuf[i]*charge;
        dy[i] += dybuf[i]*charge;
        dz[i] += dzbuf[i]*charge;
      }
    }
  }
}

void GetParticleDensityDerivatives(Species* species,double* x, double *y, double *z, double *dx, double *dy, double *dz, int n, double sf, bool response)
{
  int i,ispin;

  std::vector<double> dxbuf(n),dybuf(n),dzbuf(n);
  for (i=0;i<n;i++)
  {
    dx[i] = 0.0;
    dy[i] = 0.0;
    dz[i] = 0.0;
  }
  for (ispin=0;ispin<species->nspin;ispin++)
  {
    if (response)
      GetDensityLikeDerivatives(species->P1[ispin],species->P1[ispin],
                                species->basis,
				x,y,z,&dxbuf[0],&dybuf[0],&dzbuf[0],n,"None");
    else
      GetDensityLikeDerivatives(species->P[ispin],species->P[ispin],
		                species->basis,
				x,y,z,&dxbuf[0],&dybuf[0],&dzbuf[0],n,"None");
    if (ispin==ALPHA)
      for (i=0;i<n;i++)
      {
        dx[i] += dxbuf[i];
        dy[i] += dybuf[i];
        dz[i] += dzbuf[i];
      }
    else if (ispin==BETA)
      for (i=0;i<n;i++)
      {
        dx[i] += sf*dxbuf[i];
        dy[i] += sf*dybuf[i];
        dz[i] += sf*dzbuf[i];
      }
  }
}

void GetFukuiDerivatives(System* sys,double* x, double *y, double *z, double *dx, double *dy, double *dz, int n,char* name)
{
  int ispec;

  ispec = 0; // Electrons
  if ( strncasecmp(name,"FUKUI REMOVAL",13) == 0 )
  {
    GetDensityLikeDerivatives(sys->species[ispec]->FUKUIL,
                              sys->species[ispec]->FUKUIR,
                              sys->species[ispec]->basis,
			      x,y,z,dx,dy,dz,n,"None");
  }
  else if ( strncasecmp(name,"FUKUI ADDITION",14) == 0 )
  {
    GetDensityLikeDerivatives(sys->species[ispec]->FUKUIR,
                              sys->species[ispec]->FUKUIL,
                              sys->species[ispec]->basis,
			      x,y,z,dx,dy,dz,n,"None");
  }
  else if ( strncasecmp(name,"FUKUI AVERAGE",13) == 0 )
  {
    GetDensityLikeDerivatives(sys->species[ispec]->FUKUIL,
                              sys->species[ispec]->FUKUIR,
                              sys->species[ispec]->basis,
			      x,y,z,dx,dy,dz,n,"Average");
  }
  else if ( strncasecmp(name,"FUKUI DUAL",10) == 0 )
  {
    GetDensityLikeDerivatives(sys->species[ispec]->FUKUIR,
                              sys->species[ispec]->FUKUIL,
                              sys->species[ispec]->basis,
			      x,y,z,dx,dy,dz,n,"Substract");
  }
}


void GetGTO(Basis *basis, int id, double* x, double *y, double *z, double *v, int n)
{
  int i,ib,is,io;

  std::vector<double> wx(n),wy(n),wz(n);

  i = 0;
  for (ib=0;ib<(signed)basis->set.size();ib++)
  {
    for (is=0;is<(signed)basis->set[ib]->shell.size();is++)
    {
      Shell *shell = basis->set[ib]->shell[is];
      for (io=0;io<shell->AOCount();io++)
      {
        if (i==id)
        {
          double x0,y0,z0;

          x0 = basis->mol->atom[ib]->x;
          y0 = basis->mol->atom[ib]->y;
          z0 = basis->mol->atom[ib]->z;
          for (int ii=0;ii<n;ii++)
          {
            wx[ii] = x[ii] - x0;
            wy[ii] = y[ii] - y0;
            wz[ii] = z[ii] - z0;
          }
          shell->EvaluateAO(&wx[0],&wy[0],&wz[0],v,io,n);
          return;
        }
        i++;
      }
    }
  }
};

void GetBasis(Basis* basis, double x, double y, double z,double *v)
{
  int i,ib,io,is,lla;
  double xx[1];
  double yy[1];
  double zz[1];

  for (ib=0;ib<(signed)basis->set.size();ib++)
  {
    for (is=0;is<(signed)basis->set[ib]->shell.size();is++)
    {
      Shell *shell = basis->set[ib]->shell[is];
      lla = shell->ll + basis->set[ib]->ll;
      for (io=0;io<shell->AOCount();io++)
      {
        i = lla + io;
        if (basis->set[ib]->is_neighbor)
        {
          xx[0] = x - basis->mol->atom[ib]->x;
          yy[0] = y - basis->mol->atom[ib]->y;
          zz[0] = z - basis->mol->atom[ib]->z;
          shell->EvaluateAO(xx,yy,zz,&v[i],io,1);
        }
        else v[i] = 0.0;
      }
    }
  }
};



void GetBasisBatch(Basis* basis,double *x,double *y,double *z,double *values,int n)
{
  if (!basis || !values || n<=0) return;
  const int nco=basis->nco;
  std::fill(values,values+(size_t)n*nco,0.0);
  std::vector<double> wx(n),wy(n),wz(n),out(n);

  for (int ib=0;ib<(int)basis->set.size();ib++)
  {
    if (!basis->set[ib]->is_neighbor) continue;
    const double x0=basis->mol->atom[ib]->x;
    const double y0=basis->mol->atom[ib]->y;
    const double z0=basis->mol->atom[ib]->z;
    for (int ip=0;ip<n;ip++)
    {
      wx[ip]=x[ip]-x0;
      wy[ip]=y[ip]-y0;
      wz[ip]=z[ip]-z0;
    }
    for (int is=0;is<(int)basis->set[ib]->shell.size();is++)
    {
      Shell *shell=basis->set[ib]->shell[is];
      const int lla=shell->ll+basis->set[ib]->ll;
      for (int io=0;io<shell->AOCount();io++)
      {
        shell->EvaluateAO(&wx[0],&wy[0],&wz[0],&out[0],io,n);
        const int mu=lla+io;
        for (int ip=0;ip<n;ip++) values[(size_t)ip*nco+mu]=out[ip];
      }
    }
  }
}

void GetOrbital(Species* spec, int ispin, int id, double* x, double *y, double *z, double *v, int n)
{
  int i,io;

  if (!spec->C[ispin]) return; // No result for null MO matrix

  int nco = spec->basis->nco;
  std::vector<double> gto(nco),moc(nco);
  spec->C[ispin]->GetColValues(id,&moc[0]);


  for (i=0;i<n;i++)
  {
    GetBasis(spec->basis,x[i],y[i],z[i],&gto[0]);
    v[i] = 0.0;
    for (io=0;io<nco;io++)
      v[i] += gto[io]*moc[io];
  }
};


void GetChargeDensity(System* sys,double* x, double *y, double *z, double *v, int n, bool response)
{
  int i,ispec,ispin;

  std::vector<double> buf(n,0.0);

  for (i=0;i<n;i++)
    v[i] = 0.0;
  for (ispec=0;ispec<sys->species.size();ispec++)
  {
    double charge = sys->species[ispec]->Charge();
    for (ispin=0;ispin<sys->species[ispec]->nspin;ispin++)
    {
      if (response) GetDensityLike(sys->species[ispec]->P1[ispin],
                                   sys->species[ispec]->P1[ispin],
                                   sys->species[ispec]->basis,x,y,z,&buf[0],n,"None");
      else GetDensityLike(sys->species[ispec]->P[ispin],
                          sys->species[ispec]->P[ispin],
		          sys->species[ispec]->basis,x,y,z,&buf[0],n,"None");
      for (i=0;i<n;i++)
        v[i] += buf[i]*charge;
    }
  }
}

void GetParticleDensity(Species* species,double* x, double *y, double *z, double *v, int n, double sf, bool response)
{
  int i,ispin;

  std::vector<double> buf(n,0.0);

  for (i=0;i<n;i++)
    v[i] = 0.0;
  for (ispin=0;ispin<species->nspin;ispin++)
  {
    if (response) GetDensityLike(species->P1[ispin],
                                 species->P1[ispin],
                                 species->basis,x,y,z,&buf[0],n,"None");
    else GetDensityLike(species->P[ispin],species->P[ispin],
		        species->basis,x,y,z,&buf[0],n,"None");
    if (ispin==ALPHA)
      for (i=0;i<n;i++)
        v[i] += buf[i];
    else if (ispin==BETA)
      for (i=0;i<n;i++)
        v[i] += sf*buf[i];
  }
}

void GetFukui(System* sys,double* x, double *y, double *z, double *v, int n,char* name)
{
  int ispec;

  ispec = 0; // Electrons
  if ( strncasecmp(name,"FUKUI REMOVAL",13) == 0 )
  {
    GetDensityLike(sys->species[ispec]->FUKUIL,
                   sys->species[ispec]->FUKUIR,
		   sys->species[ispec]->basis,x,y,z,v,n,"None");
  }
  else if ( strncasecmp(name,"FUKUI ADDITION",14) == 0 )
  {
    GetDensityLike(sys->species[ispec]->FUKUIR,
                   sys->species[ispec]->FUKUIL,
		   sys->species[ispec]->basis,x,y,z,v,n,"None");
  }
  else if ( strncasecmp(name,"FUKUI AVERAGE",13) == 0 )
  {
    GetDensityLike(sys->species[ispec]->FUKUIL,
                   sys->species[ispec]->FUKUIR,
		   sys->species[ispec]->basis,x,y,z,v,n,"Average");
  }
  else if ( strncasecmp(name,"FUKUI DUAL",10) == 0 )
  {
    GetDensityLike(sys->species[ispec]->FUKUIR,
                   sys->species[ispec]->FUKUIL,
		   sys->species[ispec]->basis,x,y,z,v,n,"Substract");
  }
}

/*
void GetASC(System* sys,double* x, double *y, double *z, double *v, int n)
{
  double ax,ay,az;
  double dx,dy,dz;
  double px,py,pz;
  double d2,d2min;

  cout << "N points: "<<n<<endl;
  */
/*
}
*/

// Functions

// ==========================
// Density like functions
void GetDensityLike(Matrix *P, Matrix *Q, Basis* basis,
double* x, double *y, double *z, double *v, int n,const char* option)
{
  int i,io,jo;

  int nco = basis->nco;
  double s;
  std::vector<double> row(nco),row2(nco),gto(nco);

  for (int i=0;i<n;i++)
  {
    GetBasis(basis,x[i],y[i],z[i],&gto[0]);
    v[i] = 0.0;
    for (io=0;io<nco;io++)
    {
      P->GetRowValues(io,&row[0]);
      if ( strncasecmp(option,"Average",7) == 0 )
      {
        Q->GetRowValues(io,&row2[0]);
        for (jo=0;jo<nco;jo++)
        {
          row[jo] += row2[jo];
          row[jo] *= 0.5;
        }
      }
      else if ( strncasecmp(option,"Substract",9) == 0 )
      {
        Q->GetRowValues(io,&row2[0]);
        for (jo=0;jo<nco;jo++)
          row[jo] -= row2[jo];
      }
      s = row[io]*gto[io];
      for (jo=0;jo<io;jo++)
        s += 2.0*row[jo]*gto[jo];
      v[i] += s*gto[io];
    }
  }
};

void GetDensityLikeDerivatives(Matrix *P,Matrix* Q,Basis* basis,
double* x, double *y, double *z, double *dx, double *dy, double *dz,
int n, const char* option)
{
  int io,jo;

  int nco = basis->nco;
  std::vector<double> row(nco),row2(nco),gto(nco);
  std::vector<double> gto_dx(nco),gto_dy(nco),gto_dz(nco);

  for (int i=0;i<n;i++)
  {
    GetBasis(basis,x[i],y[i],z[i],&gto[0]);
    GetBasisDerivatives(basis,x[i],y[i],z[i],&gto_dx[0],&gto_dy[0],&gto_dz[0]);
    dx[i] = 0.0;
    dy[i] = 0.0;
    dz[i] = 0.0;
    for (io=0;io<nco;io++)
    {
      P->GetRowValues(io,&row[0]);
      if ( strncasecmp(option,"Average",7) == 0 )
      {
        Q->GetRowValues(io,&row2[0]);
        for (jo=0;jo<nco;jo++)
        {
          row[jo] += row2[jo];
          row[jo] *= 0.5;
        }
      }
      else if ( strncasecmp(option,"Substract",9) == 0 )
      {
        Q->GetRowValues(io,&row2[0]);
        for (jo=0;jo<nco;jo++)
          row[jo] -= row2[jo];
      }
      for (jo=0;jo<nco;jo++)
      {
        dx[i] += row[jo]*(gto_dx[io]*gto[jo]+gto[io]*gto_dx[jo]);
        dy[i] += row[jo]*(gto_dy[io]*gto[jo]+gto[io]*gto_dy[jo]);
        dz[i] += row[jo]*(gto_dz[io]*gto[jo]+gto[io]*gto_dz[jo]);
      }
    }
  }
};

