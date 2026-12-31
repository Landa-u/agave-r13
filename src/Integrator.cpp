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
//
// Evaluation of gaussian AO integrals 
//
// Lit: S. Obara and A. Saika, J. Chem. Phys. 84, 3963 (1986)
//      M. Head-Gordon and J. A. Pople, J. Chem. Phys. 89, 5777 (1988)

#include <stdlib.h>

#include <iostream>

#include <Global.h>
#include <Integrator.h>
#include <Shell.h>
#include <Set.h>
#include <Math.h>

using namespace std;

int gaop[MAXLI+3][MAXLI+3][MAXLI+3];
int raop[MAXLI+3][MAXLI+3][MAXLI+3];
double ftab[2*MAXLI+6+1][MAXTABGAM+1];

// Calculation of the incomplete gamma function F(t)
// for multicenter integrals over Gaussian functions.
//
// L. E. McMurchie and E.R. Davidson, 
// J. Comp. Phys. 26, 218 (1978).
//
// Original version from Andreas M. Koester, 1996
#define GAMMA_EPS 1.0e-13
void GammaCoulomb(int m,double t,double rho,double* f)
{
  int i,k,ttab;
  double a,b,c,d,expterm;

  if (t<0.0) t = GAMMA_EPS;
  if (t<=GAMMA_EPS) 
  {
    f[m] = 1.0/(2.0*m + 1.0);
    for (i=1;i<=m;i++)
      f[m-i] = 1.0/(2.0*(m-i) + 1.0);
    return;
  }
  else if (t<=12.0)
  {
    ttab = int(10*t+0.5);
    f[m] = ftab[m][ttab];
    for (k=1;k<=6;k++)
      f[m] += ftab[m+k][ttab]*(pow(double(ttab)/10.0 - t,k))/Factorial(k);
    if (m>0) expterm = exp(-t);
    for (i=1;i<=m;i++)
      f[m-i] = 1.0/(2*(m-i)+1) * (2*t*f[m+1-i] + expterm);
    return;
  }
  else if (t<=15.0)
  {
    a = 0.4999489092;
    b = 0.2473631686;
    c = 0.3211809090;
    d = 0.3811559346;
    f[0] = 0.5*sqrt(M_PI/t) - (exp(-t)/t)*(a - b/t + c/(t*t) - d/(t*t*t));
  }
  else if (t<=18.0)
  {
    a = 0.4998436875;
    b = 0.2424943800;
    c = 0.2464284500;
    f[0] = 0.5*sqrt(M_PI/t) - (exp(-t)/t)*(a - b/t + c/(t*t));
  }
  else if (t<=24.0)
  {
    a = 0.4990931620;
    b = 0.2152832000;
    f[0] = 0.5*sqrt(M_PI/t) - (exp(-t)/t)*(a - b/t);
  }
  else if (t<=30.0)
  {
    a = 0.49000000;
    f[0] = 0.5*sqrt(M_PI/t) - (exp(-t)/t)*a;
  }
  else
  {
    f[0] = 0.5*sqrt(M_PI/t);
  }
  if (t>(2.0*m+36)) 
  {
    for (i=1;i<=m;i++)
      f[i] = (2*i-1)/(2*t)*f[i-1];
  }
  else
  {
    expterm = exp(-t);
    for (i=1;i<=m;i++)
      f[i] = 1/(2*t) * ((2*i-1)*f[i-1] - expterm);
  }
}

// Initialize integration routines
Integrator::Integrator()
{
  int gcount,l,lx,ly,lz,rcount;

  gcount = 0;
  for (l=0;l<=MAXLI+2;l++)
  {
    rcount = 0;
    for (lx=l;lx>=0;lx--)
    {
      for (ly=l-lx;ly>=0;ly--)
      {
        lz = l - lx - ly;
        raop[lx][ly][lz] = rcount;
        gaop[lx][ly][lz] = gcount;
        rcount++;
        gcount++;
      }
    }
  }
  // Initialize Gamma Function
  int i,j,k;
  int nitermax = 30;
  int nmax = 2*MAXLI+6;
  double eps = 1.0e-15;
  double bessel,expterm,prefak,preterm,produkt,serie,sumterm,term,ttab;
  double r[nitermax+11];

  for (i=0;i<=nmax;i++)
    ftab[i][0] = 1.0/(2*i+1);
  for (i=1;i<=MAXTABGAM;i++)
  {
    ttab = double(i)/10.0;
    r[nitermax+10] = 0.0;
    for (j=1;j<=nitermax+9;j++)
      r[nitermax+10-j] = -ttab/(4*(nitermax+10-j) + 2.0- ttab*r[nitermax+11-j]);
    bessel = (2*sinh(ttab/2))/ttab;
    prefak = exp(-ttab/2)*bessel;
    term = 1.0;
    serie = prefak*(1.0/(2.0*nmax + 1.0));
    for (k=1;k<=nitermax;k++)
    {
      preterm = (2.0*k + 1.0)/(2.0*nmax + 1.0);
      term = term*(2.0*nmax - 2.0*k + 1.0)/(2.0*nmax + 2.0*k + 1.0);
      produkt = 1.0;
      for (l=1;l<=k;l++)
        produkt = produkt*r[l];
      sumterm = prefak*preterm*term*produkt;
      if (ABS(sumterm)<=eps) goto TABOK;
      else serie = serie + sumterm;
    }
    cout << "Fatal integrals_initialize, contact support" << endl;
    exit(EXIT_FAILURE);
TABOK:
    ftab[nmax][i] = serie;
    expterm = exp(-ttab);
    for (j=1;j<=nmax;j++)
      ftab[nmax-j][i] = 1.0/(2*(nmax-j)+1)*(2*ttab*ftab[nmax+1-j][i] + expterm);
  }

  // Set Coulomb as default interaction
  SetInteraction(&GammaCoulomb);
}

// Evaluate overlap integrals
void Integrator::Overlap(double *ra,double *rb,Shell *sa,
 Shell *sb, double **ib,int nsd, bool apply_normalization)
{
  int ax,ay,az,daop,i,j,k,lab;
  double zp,zp2,xi,r2;
  double r[3],rr[3];

  // Initialize
  lab = sa->l + sb->l;
  r[0] = rb[0]-ra[0];
  r[1] = rb[1]-ra[1];
  r[2] = rb[2]-ra[2];
  r2 = r[0]*r[0]+r[1]*r[1]+r[2]*r[2];

  daop = PSDAOPointer(lab);
  double v[daop];
  double **h;

  h = new double*[daop];
  for (i=0;i<daop;i++)
    h[i] = new double[daop];
  for (i=0;i<daop;i++)
    for (j=0;j<daop;j++)
      h[i][j] = 0.0;

  // Main loop on primitives
  for (i=0;i<(signed)sa->z.size();i++)
  {
    for (j=0;j<(signed)sb->z.size();j++)
    {
      zp = sa->z[i] + sb->z[j];
      zp2 = 2.0*zp;
      xi = sa->z[i]*sb->z[j]/zp;
      rr[0] = sb->z[j]/zp*r[0];
      rr[1] = sb->z[j]/zp*r[1];
      rr[2] = sb->z[j]/zp*r[2];
      // s-s type
      v[gaop[0][0][0]] = pow(M_PI/zp,1.5)*exp(-xi*r2);
      // vertical recurrence relation x
      if (lab>0) v[gaop[1][0][0]] = rr[0]*v[gaop[0][0][0]];
      for (ax=2;ax<=lab;ax++)
      {
        v[gaop[ax][0][0]] = rr[0]*v[gaop[ax-1][0][0]] +             
                    (double(ax-1)/zp2)*v[gaop[ax-2][0][0]];
      }
      // vertical recurrence relation y
      for (ax=0;ax<=lab;ax++)
      {
        if (lab-ax>0) v[gaop[ax][1][0]] = rr[1]*v[gaop[ax][0][0]];
        for (ay=2;ay<=lab-ax;ay++)
        {
          v[gaop[ax][ay][0]] = rr[1]*v[gaop[ax][ay-1][0]] +               
                            (double(ay-1)/zp2)*v[gaop[ax][ay-2][0]];
        }
      }
      // vertical recurrence relation z
      for (ax=0;ax<=lab;ax++)
      {
        for (ay=0;ay<=lab-ax;ay++)
        {
          if (lab-ax-ay>0) v[gaop[ax][ay][1]] = rr[2]*v[gaop[ax][ay][0]];
          for (az=2;az<=lab-ax-ay;az++)
          {
            v[gaop[ax][ay][az]] = rr[2]*v[gaop[ax][ay][az-1]] +  
                               (double(az-1)/zp2)*v[gaop[ax][ay][az-2]];
          }
        }
      }
      // contraction
      double factor = (pow(sa->z[i],nsd))*sa->d[i]*sb->d[j];
      for (k=0;k<daop;k++)
        h[k][0] += factor*v[k];
    }
  }
  // horizontal recurrence relation
  HRR(sa->l,sb->l,r,h);
  NormalizeTwoIndex(sa,sb,ib,h,apply_normalization);
  

  for (i=0;i<daop;i++)
    delete[] h[i];
  delete[] h;
}

// save and normalize
void Integrator::NormalizeTwoIndex(Shell *sa, Shell *sb, 
double **ib,double **h,bool apply_normalization)
{
  int ax,ay,az,bx,by,bz,i,ii,j;

  for (ax=0;ax<=sa->l;ax++)
  {
    for (ay=0;ay<=sa->l-ax;ay++)
    {
      az = sa->l - ax - ay;
      i = raop[ax][ay][az];
      ii = gaop[ax][ay][az];
      for (bx=0;bx<=sb->l;bx++)
      {
        for (by=0;by<=sb->l-bx;by++)
        {
          bz = sb->l-bx-by;
          j = raop[bx][by][bz];
          if (apply_normalization)
            ib[i][j] = sa->ncsto[i]*sb->ncsto[j]*h[ii][gaop[bx][by][bz]];
          else ib[i][j] = h[ii][gaop[bx][by][bz]];
        }
      }
    }
  }
}

// Calculation of integrals over horizontal recurrence relation.
void Integrator::HRR(int la,int lb,double* r,double **h)
{
  int ax,ay,az,bx,by,bz,lab,l1,l2;

  lab = la + lb;
  for (l1=1;l1<=lb;l1++)
  {
    for (l2=la;l2<=lab-l1;l2++)
    {
      for (ax=0;ax<=l2;ax++)
      {
        for (ay=0;ay<=l2-ax;ay++)
        {
          az = l2 - ax - ay;
          // bz up
          h[gaop[ax][ay][az]][gaop[0][0][l1]] =  
          h[gaop[ax][ay][az+1]][gaop[0][0][l1-1]] - 
          r[2]*h[gaop[ax][ay][az]][gaop[0][0][l1-1]];
          // by up
          for (by=1;by<=l1;by++)
          {
            bz = l1 - by;
            h[gaop[ax][ay][az]][gaop[0][by][bz]] =
            h[gaop[ax][ay+1][az]][gaop[0][by-1][bz]] - 
            r[1]*h[gaop[ax][ay][az]][gaop[0][by-1][bz]];
          }
          // bx up
          for (bx=1;bx<=l1;bx++)
          {
            for (by=0;by<=l1-bx;by++)
            {
              bz = l1 - bx - by;
              h[gaop[ax][ay][az]][gaop[bx][by][bz]] = 
              h[gaop[ax+1][ay][az]][gaop[bx-1][by][bz]] -
              r[0]*h[gaop[ax][ay][az]][gaop[bx-1][by][bz]];
            }
          }
        } 
      }
    }
  }
}

// Evaluate kinetic energy integrals
void Integrator::Kinetic(double *ra,double *rb,Shell *sa,
 Shell *sb, double **ib,int nsd, bool apply_normalization)
{
  int ap,ax,ay,az,i,j,na,nb;
  double **ob;
  Shell *wsa;

  int l = MAX(sa->l,sb->l) + nsd + 2;
  int dover = ((l+1)*(l+2))/2;
  na = ((sa->l+1)*(sa->l+2))/2;
  nb = ((sb->l+1)*(sb->l+2))/2;

  ob = new double*[dover];
  for(i=0;i<dover;i++)
    ob[i] = new double[dover];
  
  wsa = new Shell();
  for (size_t i=0;i<sa->z.size();i++)
  {
    wsa->z.push_back( sa->z[i] );
    wsa->d.push_back( sa->d[i] );
  }

  wsa->l = sa->l;
  Overlap(ra,rb,wsa,sb,ob,1+nsd,false);

  for (i=0;i<na;i++)
    for (j=0;j<nb;j++)
      ib[i][j] = (2*sa->l+3)*ob[i][j];

  wsa->l = sa->l + 2;
  Overlap(ra,rb,wsa,sb,ob,2+nsd,false);

  for (ax=0;ax<=sa->l;ax++)
  {
    for (ay=0;ay<=sa->l-ax;ay++)
    {
      az = sa->l - ax - ay;
      ap = raop[ax][ay][az];
      for (j=0;j<nb;j++)
      {
        ib[ap][j] += - 2.0*ob[raop[ax+2][ay][az]][j]       
                     - 2.0*ob[raop[ax][ay+2][az]][j]      
                     - 2.0*ob[raop[ax][ay][az+2]][j];              
      }
    }
  }
  if (sa->l>1)
  {
    wsa->l = sa->l - 2;
    Overlap(ra,rb,wsa,sb,ob,0+nsd,false);

    for (ax=0;ax<=sa->l;ax++)
    {
      for (ay=0;ay<=sa->l-ax;ay++)
      {
        az = sa->l - ax - ay;
        ap = raop[ax][ay][az];
        for (j=0;j<nb;j++)
        {
          if (ax>1) ib[ap][j] += -(ax*(ax-1)/2.0)*ob[raop[ax-2][ay][az]][j];
          if (ay>1) ib[ap][j] += -(ay*(ay-1)/2.0)*ob[raop[ax][ay-2][az]][j]; 
          if (az>1) ib[ap][j] += -(az*(az-1)/2.0)*ob[raop[ax][ay][az-2]][j]; 
        }
      }
    }
  }
  for(i=0;i<dover;i++)
    delete[] ob[i];
  delete[] ob;

  delete wsa;

  if (apply_normalization)
  {
    for (i=0;i<na;i++)
      for (j=0;j<nb;j++)
        ib[i][j] *= sa->ncsto[i]*sb->ncsto[j];
  }
}

// Evaluate nuclear atraction integrals
void Integrator::Core(double *ra,double *rb,double *rc,Shell *sa,
 Shell *sb, double **ib,int nsda,int nsdb,bool apply_normalization)
{
  int ax,ay,az,daop,i,j,k,lab,mm,ma;
  double factor,zp,xi,sf,r2,t;
  double r[3],p[3],q[3],f[MAXLI+1];
  double **v,**h;

  lab = sa->l + sb->l;
  daop = PSDAOPointer(lab);

  v = new double*[daop];
  for (i=0;i<daop;i++)
    v[i] = new double[lab+1];

  h = new double*[daop];
  for (i=0;i<daop;i++)
    h[i] = new double[daop];
  for (i=0;i<daop;i++)
    for (j=0;j<daop;j++)
      h[i][j] = 0.0;

  // Initialize
  r[0] = rb[0]-ra[0];
  r[1] = rb[1]-ra[1];
  r[2] = rb[2]-ra[2];
  r2 = r[0]*r[0]+r[1]*r[1]+r[2]*r[2];

  for (i=0;i<(signed)sa->z.size();i++)
  {
    for (j=0;j<(signed)sb->z.size();j++)
    {
      zp = sa->z[i] + sb->z[j];
      xi = sa->z[i]*sb->z[j]/zp;
      sf = sb->z[j]/zp;
      p[0] = (ra[0]*(sa->z[i]) + rb[0]*(sb->z[j]))/zp;
      p[1] = (ra[1]*(sa->z[i]) + rb[1]*(sb->z[j]))/zp;
      p[2] = (ra[2]*(sa->z[i]) + rb[2]*(sb->z[j]))/zp;
      factor = 2.0*M_PI/zp*exp(-xi*r2)*sa->d[i]*sb->d[j];
      q[0] = p[0] - rc[0];
      q[1] = p[1] - rc[1];
      q[2] = p[2] - rc[2];
      t = zp*(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]);
      // s-s type
      GammaCoulomb(lab,t,t,f);
      for (k=0;k<=lab;k++)
        v[gaop[0][0][0]][k] = factor*f[k];
      // ax up
      mm = lab;
      for (k=0;k<mm;k++)
        v[gaop[1][0][0]][k] = sf*r[0]*v[gaop[0][0][0]][k] 
                              - q[0]*v[gaop[0][0][0]][k+1];
      for (ax=2;ax<=mm;ax++)
      {
        ma = mm - ax;
        for (k=0;k<=ma;k++)
          v[gaop[ax][0][0]][k] = sf*r[0]*v[gaop[ax-1][0][0]][k] 
          -q[0]*v[gaop[ax-1][0][0]][k+1] + (ax-1)/(2.0*zp)*   
          (v[gaop[ax-2][0][0]][k]-v[gaop[ax-2][0][0]][k+1]);
      }
      // ay up
      for (ax=0;ax<=lab;ax++)
      {
        mm = lab - ax;
        for (k=0;k<mm;k++)
          v[gaop[ax][1][0]][k] = sf*r[1]*v[gaop[ax][0][0]][k]      
                               - q[1]*v[gaop[ax][0][0]][k+1];
        for (ay=2;ay<=mm;ay++)
        {
          ma = mm - ay;
          for (k=0;k<=ma;k++)
            v[gaop[ax][ay][0]][k] = sf*r[1]*v[gaop[ax][ay-1][0]][k]      
            -q[1]*v[gaop[ax][ay-1][0]][k+1] + (ay-1)/(2.0*zp)*           
            (v[gaop[ax][ay-2][0]][k]-v[gaop[ax][ay-2][0]][k+1]);
        }
      }
      // az up
      for (ax=0;ax<=lab;ax++)
      {
        for (ay=0;ay<=lab-ax;ay++)
        {
          mm = lab - ax - ay;
          for (k=0;k<mm;k++)
            v[gaop[ax][ay][1]][k] = sf*r[2]*v[gaop[ax][ay][0]][k]  
                                  - q[2]*v[gaop[ax][ay][0]][k+1];
          for (az=2;az<=mm;az++)
          {
            ma = mm - az;
            for (k=0;k<=ma;k++)
              v[gaop[ax][ay][az]][k] = sf*r[2]*v[gaop[ax][ay][az-1]][k]  
              -q[2]*v[gaop[ax][ay][az-1]][k+1] + (az-1)/(2.0*zp)*        
              (v[gaop[ax][ay][az-2]][k]-v[gaop[ax][ay][az-2]][k+1]);
          }
        }
      }
      // contraction
      factor = 1.0;
      if (nsda>0) factor *= pow(sa->z[i],nsda);
      if (nsdb>0) factor *= pow(sb->z[j],nsdb);
      for (k=0;k<daop;k++)
        h[k][0] += factor*v[k][0];
    }
  }
  for (i=0;i<daop;i++)
    delete[] v[i];
  delete[] v;
  HRR(sa->l,sb->l,r,h);
  NormalizeTwoIndex(sa,sb,ib,h,apply_normalization);
  for (i=0;i<daop;i++)
    delete[] h[i];
  delete[] h;
}


void Integrator::Interaction(double *ra,double *rb,double *rc,double *rd,
Shell *sa, Shell *sb, Shell *sc,Shell *sd, double blk[MAXNCO][MAXNCO][MAXNCO][MAXNCO],
double eps, bool *skip, int nsda,int nsdb,int nsdc)
{
  int ax,ay,az,bm1,bx,by,bz,cx,cy,cz,dc,dd,dleft,dright,dx,dy,dz;
  int i,id,ii,im,im1,im2,j,jd,jj,jm1,k,l,lab,lcd,ll,lm1,lm2,lt,lx,ly,lz,m;
  double ab2,cd2,f1,f2,f3,zp,zp2,zq,zq2,zw,zw2;
  double xip,xiq,xiw,ecd,ep,eq,ew,pa,qc,wp,wq;
  double p[3],q[3],rab[3],rcd[3],w[3];
  double f[2*MAXLI+1];
  double **h;
  double ***v;

  lab = sa->l + sb->l;
  lcd = sc->l + sd->l;
  lt = lab + lcd;

  rab[0] = rb[0] - ra[0];
  rab[1] = rb[1] - ra[1];
  rab[2] = rb[2] - ra[2];
  ab2 = rab[0]*rab[0]+rab[1]*rab[1]+rab[2]*rab[2];

  rcd[0] = rd[0] - rc[0];
  rcd[1] = rd[1] - rc[1];
  rcd[2] = rd[2] - rc[2];
  cd2 = rcd[0]*rcd[0]+rcd[1]*rcd[1]+rcd[2]*rcd[2];

  dc = ((sc->l+1)*(sc->l+2))/2;
  dd = ((sd->l+1)*(sd->l+2))/2;

  dleft = PSDAOPointer(lab);
  dright = PSDAOPointer(lcd);

  h = new double*[dleft];
  for (i=0;i<dleft;i++)
    h[i] = new double[dright];
  for (i=0;i<dleft;i++)
    for (j=0;j<dright;j++)
       h[i][j] = 0.0;

  v = new double**[dleft];
  for (i=0;i<dleft;i++) 
  {
    v[i] = new double*[dright];
    for (j=0;j<dright;j++)
      v[i][j] = new double[lt+1];
  }

  skip[0] = true;
  skip[1] = true;
  for (i=0;i<(signed)sa->z.size();i++)
  {
    for (j=0;j<(signed)sb->z.size();j++)
    {
      zp = sa->z[i] + sb->z[j];
      zp2 = 2.0*zp;
      xip = sa->z[i]*sb->z[j]/zp;
      ep = xip*ab2;
      p[0] = (ra[0]*(sa->z[i]) + rb[0]*(sb->z[j]))/zp;
      p[1] = (ra[1]*(sa->z[i]) + rb[1]*(sb->z[j]))/zp;
      p[2] = (ra[2]*(sa->z[i]) + rb[2]*(sb->z[j]))/zp;
      f1 = 2.0*exp(-ep)*sa->d[i]*sb->d[j];
      if (ABS(2.0*M_PI*f1/zp)<eps) goto DOSMIL;
      f1 = f1*(pow(sa->z[i],nsda))*(pow(sb->z[j],nsdb));
      skip[0] = false;
      for (k=0;k<(signed)sc->z.size();k++)
      {
        for (l=0;l<(signed)sd->z.size();l++)
        {
          zq = sc->z[k] + sd->z[l];
          zq2 = 2.0*zq;
          xiq = sc->z[k]*sd->z[l]/zq;
          eq = xiq*cd2;
          q[0] = (rc[0]*(sc->z[k]) + rd[0]*(sd->z[l]))/zq;
          q[1] = (rc[1]*(sc->z[k]) + rd[1]*(sd->z[l]))/zq;
          q[2] = (rc[2]*(sc->z[k]) + rd[2]*(sd->z[l]))/zq;
          zw = zp + zq;
          zw2 = 2*zw;
          xiw = zp*zq/zw;
          w[0] = p[0] - q[0];
          w[1] = p[1] - q[1];
          w[2] = p[2] - q[2];
          ew = xiw*(w[0]*w[0]+w[1]*w[1]+w[2]*w[2]);
          w[0] = (p[0]*zp + q[0]*zq)/zw;
          w[1] = (p[1]*zp + q[1]*zq)/zw;
          w[2] = (p[2]*zp + q[2]*zq)/zw;
          ecd = exp(-eq)*sc->d[k]*sd->d[l];
          if (ABS(2.0*M_PI*ecd/zq)<eps) goto MIL;
          f2 = f1*ecd*sqrt(xiw/M_PI)*(pow(M_PI*M_PI/(zp*zq),1.5))*
               (pow(sc->z[k],nsdc));
          skip[1] = false;
          Gamma(lt,ew,xiw,f);  // ==================
          for (im=0;im<=lt;im++)
            f[im] = f2*f[im];
          // s-s-s-s type
          for (im=0;im<=lt;im++)
            v[0][0][im] = f[im];
          // vrr right side
          for (ll=1;ll<=lcd;ll++)
          {
            lm1 = ll - 1;
            lm2 = MAX(0,ll-2);
            m = lt - ll;
            qc = q[2] - rc[2];
            wq = w[2] - q[2];
            ii = gaop[0][0][ll];
            im1 = gaop[0][0][lm1];
            im2 = gaop[0][0][lm2];
            for (im=0;im<=m;im++)
              v[0][ii][im] = qc*v[0][im1][im] + wq*v[0][im1][im+1] +        
              (double(lm1)/zq2)*(v[0][im2][im]-zp/zw*v[0][im2][im+1]);
            qc = q[1] - rc[1];
            wq = w[1] - q[1];
            for (ly=1;ly<=ll;ly++)
            {
              lm1 = ly - 1;
              lm2 = MAX(0,ly-2);
              lz = ll - ly;
              ii = gaop[0][ly][lz];
              im1 = gaop[0][lm1][lz];
              im2 = gaop[0][lm2][lz];
              for (im=0;im<=m;im++)
                v[0][ii][im] = qc*v[0][im1][im] + wq*v[0][im1][im+1] +      
                (double(lm1)/zq2)*(v[0][im2][im]-zp/zw*v[0][im2][im+1]);
            }
            qc = q[0] - rc[0];
            wq = w[0] - q[0];
            for (lx=1;lx<=ll;lx++)
            {
              lm1 = lx - 1;
              lm2 = MAX(0,lx-2);
              for (ly=0;ly<=ll-lx;ly++)
              {
                lz = ll - lx - ly;
                ii = gaop[lx][ly][lz];
                im1 = gaop[lm1][ly][lz];
                im2 = gaop[lm2][ly][lz];
                for (im=0;im<=m;im++)
                  v[0][ii][im] = qc*v[0][im1][im] + wq*v[0][im1][im+1] +    
                  (double(lm1)/zq2)*(v[0][im2][im]-zp/zw*v[0][im2][im+1]);
              }
            }
          }
          // vrr left side
          for (ll=1;ll<=lab;ll++)
          {
            lm1 = ll - 1;
            lm2 = MAX(0,ll-2);
            m = lab - ll;
            pa = p[2]-ra[2];
            wp = w[2]-p[2];
            ii = gaop[0][0][ll];
            im1 = gaop[0][0][lm1];
            im2 = gaop[0][0][lm2];
            for (im=0;im<=m;im++)
              for (id=0;id<dright;id++)
                v[ii][id][im] = pa*v[im1][id][im] + wp*v[im1][id][im+1] + 
                (double(lm1)/zp2)*(v[im2][id][im]-zq/zw*v[im2][id][im+1]);
            for (bz=1;bz<=lcd;bz++)
            {
              f3 = double(bz)/zw2;
              bm1 = bz - 1;
              for (bx=0;bx<=lcd-bz;bx++)
              {
                for (by=0;by<=lcd-bx-bz;by++)
                {
                  jj = gaop[bx][by][bz];
                  jm1 = gaop[bx][by][bm1];
                  for (im=0;im<=m;im++)
                    v[ii][jj][im] = v[ii][jj][im]+ f3*v[im1][jm1][im+1];
                }
              }
            }
            pa = p[1]-ra[1];
            wp = w[1]-p[1];
            for (ly=1;ly<=ll;ly++)
            {
              lm1 = ly - 1;
              lm2 = MAX(0,ly-2);
              lz = ll - ly;
              ii = gaop[0][ly][lz];
              im1 = gaop[0][lm1][lz];
              im2 = gaop[0][lm2][lz];
              for (im=0;im<=m;im++)
                for (id=0;id<dright;id++)
                  v[ii][id][im] = pa*v[im1][id][im] + wp*v[im1][id][im+1] + 
                  (double(lm1)/zp2)*(v[im2][id][im]-zq/zw*v[im2][id][im+1]);
              for (by=1;by<=lcd;by++)
              {
                f3 = double(by)/zw2;
                bm1 = by - 1;
                for (bx=0;bx<=lcd-by;bx++)
                {
                  for (bz=0;bz<=lcd-bx-by;bz++)
                  {
                    jj = gaop[bx][by][bz];
                    jm1 = gaop[bx][bm1][bz];
                    for (im=0;im<=m;im++)
                      v[ii][jj][im] += f3*v[im1][jm1][im+1];
                  }
                }
              }
            }
            pa = p[0]-ra[0];
            wp = w[0]-p[0];
            for (lx=1;lx<=ll;lx++)
            {
              lm1 = lx - 1;
              lm2 = MAX(0,lx-2);
              for (ly=0;ly<=ll-lx;ly++)
              {
                lz = ll - lx - ly;
                ii = gaop[lx][ly][lz];
                im1 = gaop[lm1][ly][lz];
                im2 = gaop[lm2][ly][lz];
                for (im=0;im<=m;im++)
                  for (id=0;id<dright;id++)
                    v[ii][id][im] = pa*v[im1][id][im] + wp*v[im1][id][im+1] + 
                    (double(lm1)/zp2)*(v[im2][id][im]-zq/zw*v[im2][id][im+1]);
                for (bx=1;bx<=lcd;bx++)
                {
                  f3 = double(bx)/zw2;
                  bm1 = bx - 1;
                  for (by=0;by<=lcd-bx;by++)
                  {
                    for (bz=0;bz<=lcd-bx-by;bz++)
                    {
                      jj = gaop[bx][by][bz];
                      jm1 = gaop[bm1][by][bz];
                      for (im=0;im<=m;im++)
                        v[ii][jj][im] += f3*v[im1][jm1][im+1];
                    }
                  }
                }
              }
            }
          }
          // Contraction
          for (id=0;id<dleft;id++)
            for (jd=0;jd<dright;jd++)
              h[id][jd] += v[id][jd][0];
MIL:
          continue;
        }
      }
DOSMIL:
      continue;
    }
  }
  for (i=0;i<dleft;i++) 
  {
    for (j=0;j<dright;j++)
      delete[] v[i][j];
    delete[] v[i];
  }
  delete[] v;

  if (skip[1]) 
  {
    for (i=0;i<dleft;i++)
      delete[] h[i];
    delete[] h;

    for (k=0;k<sc->nco;k++)
      for (l=0;l<sd->nco;l++)
        for (i=0;i<sa->nco;i++)
          for (j=0;j<sb->nco;j++)
            blk[i][j][k][l] = 0.0;
    return;
  }
  double **hr;
  hr = new double*[dright];
  for (i=0;i<dright;i++)
    hr[i] = new double[dright];

  double hh[dleft][dc][dd];
  for (i=0;i<dleft;i++)
  {
    for (id=0;id<dright;id++)
      hr[id][0] = h[i][id];
    HRR(sc->l,sd->l,rcd,hr);
    for (cx=0;cx<=sc->l;cx++)
    {
      for (cy=0;cy<=sc->l-cx;cy++)
      {
        cz = sc->l - cx - cy;
        k = raop[cx][cy][cz];
        for (dx=0;dx<=sd->l;dx++)
        {
          for (dy=0;dy<=sd->l-dx;dy++)
          {
            dz = sd->l-dx-dy;
            l = raop[dx][dy][dz];
            hh[i][k][l] = hr[gaop[cx][cy][cz]][gaop[dx][dy][dz]];
          }
        }
      }
    }
  }
  for (i=0;i<dleft;i++)
    delete[] h[i];
  delete[] h;

  for (i=0;i<dright;i++)
    delete[] hr[i];
  delete[] hr;

  double **hl;
  hl = new double*[dleft];
  for (i=0;i<dleft;i++)
    hl[i] = new double[dleft];
  for (k=0;k<dc;k++)
  {
    for (l=0;l<dd;l++)
    {
      for (id=0;id<dleft;id++)
        hl[id][0] = hh[id][k][l];
      HRR(sa->l,sb->l,rab,hl);
      for (ax=sa->l;ax>=0;ax--)
      {
        for (ay=sa->l-ax;ay>=0;ay--)
        {
          az = sa->l - ax - ay;
          i = raop[ax][ay][az];
          for (bx=sb->l;bx>=0;bx--)
          {
            for (by=sb->l-bx;by>=0;by--)
            {
              bz = sb->l-bx-by;
              j = raop[bx][by][bz];
              blk[i][j][k][l] = hl[gaop[ax][ay][az]][gaop[bx][by][bz]]*     
              sa->ncsto[i]*sb->ncsto[j]*sc->ncsto[k]*sd->ncsto[l];
            }
          }
        }
      }
    }
  }
  for (i=0;i<dleft;i++)
    delete[] hl[i];
  delete[] hl;
}




void Integrator::SetInteraction( void(*f)(int,double,double,double*) )
{
  Gamma = f;
}

double (*Integrator::Work(void))[MAXNCO][MAXNCO][MAXNCO]
{
  if (work.empty()) work.resize(size_t(MAXNCO)*MAXNCO*MAXNCO*MAXNCO);
  return reinterpret_cast<double (*)[MAXNCO][MAXNCO][MAXNCO]>(work.data());
}

// Evaluate coulomb integrals
void Integrator::Interaction2(double *ra,double *rc,Shell *sa,Shell *sc,double blk[MAXNCO][MAXNCO], int nsda)
{
  int i,k;
  double (*oblk)[MAXNCO][MAXNCO][MAXNCO]=Work();
  bool skipd[2];
  Shell *sb,*sd;

  sb = new Shell();
  sb->l = 0;
  sb->nco = 1;
  sb->z.push_back( 0.0 );
  sb->d.push_back( 1.0 );
  sb->ncsto.push_back( 1.0 );

  sd = new Shell( *sb );

  Interaction(ra,ra,rc,rc,sa,sb,sc,sd,oblk,TOLNUM,skipd,nsda,0,0);
  delete sb;
  delete sd;

  for (i=0;i<sa->nco;i++)
    for (k=0;k<sc->nco;k++)
      blk[i][k] = oblk[i][0][k][0];

}

void Integrator::Interaction3(double *ra,double *rb,double *rc,Shell *sa, Shell *sb, Shell *sc, double blk[MAXNCO][MAXNCO][MAXNCO],bool skip, int nsda,int nsdb)
{
  int i,j,k;
  double (*oblk)[MAXNCO][MAXNCO][MAXNCO]=Work();
  bool skipd[2];
  Shell *sd;

  sd = new Shell();
  sd->l = 0;
  sd->nco = 1;
  sd->z.push_back( 0.0 );
  sd->d.push_back( 1.0 );
  sd->ncsto.push_back( 1.0 );
  Interaction(ra,rb,rc,rc,sa,sb,sc,sd,oblk,TOLNUM,skipd,nsda,nsdb,0);
  delete sd;
  skip = skipd[0];
  for (i=0;i<sa->nco;i++)
    for (j=0;j<sb->nco;j++)
      for (k=0;k<sc->nco;k++)
        blk[i][j][k] = oblk[i][j][k][0];
}

void Integrator::Interaction3DerivativeAB(
  double *ra,double *rb,double *rc,Shell *sa,Shell *sb,Shell *sc,
  double dax[MAXNCO][MAXNCO][MAXNCO],
  double day[MAXNCO][MAXNCO][MAXNCO],
  double daz[MAXNCO][MAXNCO][MAXNCO],
  double dbx[MAXNCO][MAXNCO][MAXNCO],
  double dby[MAXNCO][MAXNCO][MAXNCO],
  double dbz[MAXNCO][MAXNCO][MAXNCO])
{
  const int na=sa->nco,nb=sb->nco,nc=sc->nco;
  for (int i=0;i<na;i++) for (int j=0;j<nb;j++) for (int k=0;k<nc;k++)
    dax[i][j][k]=day[i][j][k]=daz[i][j][k]=
    dbx[i][j][k]=dby[i][j][k]=dbz[i][j][k]=0.0;

  // Temporary shells preserve primitive exponents/contraction coefficients,
  // but remove Cartesian normalization. Original component normalization is
  // restored after the raising/lowering relation is assembled.
  const auto make_shell=[](const Shell *src,int l)->Shell
  {
    Shell out;
    out.n=src->n;
    out.l=l;
    out.type=src->type;
    out.z=src->z;
    out.d=src->d;
    out.nco=((l+1)*(l+2))/2;
    out.ncsto.assign(out.nco,1.0);
    return out;
  };

  Shell a0=make_shell(sa,sa->l),b0=make_shell(sb,sb->l),c0=make_shell(sc,sc->l);
  double up[MAXNCO][MAXNCO][MAXNCO];
  double down[MAXNCO][MAXNCO][MAXNCO];
  bool skip=false;

  // A-centre derivative: 2 alpha (a+1) - l_a (a-1).
  if (sa->l+1<=MAXL)
  {
    Shell ap=make_shell(sa,sa->l+1);
    Interaction3(ra,rb,rc,&ap,&b0,&c0,up,skip,1,0);
    for (int ax=0;ax<=sa->l;ax++)
      for (int ay=0;ay<=sa->l-ax;ay++)
      {
        const int az=sa->l-ax-ay;
        const int ia=raop[ax][ay][az];
        for (int j=0;j<nb;j++) for (int k=0;k<nc;k++)
        {
          const double norm=sa->ncsto[ia]*sb->ncsto[j]*sc->ncsto[k];
          dax[ia][j][k]+=2.0*norm*up[raop[ax+1][ay][az]][j][k];
          day[ia][j][k]+=2.0*norm*up[raop[ax][ay+1][az]][j][k];
          daz[ia][j][k]+=2.0*norm*up[raop[ax][ay][az+1]][j][k];
        }
      }
  }
  if (sa->l>0)
  {
    Shell am=make_shell(sa,sa->l-1);
    Interaction3(ra,rb,rc,&am,&b0,&c0,down,skip,0,0);
    for (int ax=0;ax<=sa->l;ax++)
      for (int ay=0;ay<=sa->l-ax;ay++)
      {
        const int az=sa->l-ax-ay;
        const int ia=raop[ax][ay][az];
        for (int j=0;j<nb;j++) for (int k=0;k<nc;k++)
        {
          const double norm=sa->ncsto[ia]*sb->ncsto[j]*sc->ncsto[k];
          if (ax>0) dax[ia][j][k]-=double(ax)*norm*down[raop[ax-1][ay][az]][j][k];
          if (ay>0) day[ia][j][k]-=double(ay)*norm*down[raop[ax][ay-1][az]][j][k];
          if (az>0) daz[ia][j][k]-=double(az)*norm*down[raop[ax][ay][az-1]][j][k];
        }
      }
  }

  // B-centre derivative: 2 beta (b+1) - l_b (b-1).
  if (sb->l+1<=MAXL)
  {
    Shell bp=make_shell(sb,sb->l+1);
    Interaction3(ra,rb,rc,&a0,&bp,&c0,up,skip,0,1);
    for (int bx=0;bx<=sb->l;bx++)
      for (int by=0;by<=sb->l-bx;by++)
      {
        const int bz=sb->l-bx-by;
        const int ib=raop[bx][by][bz];
        for (int i=0;i<na;i++) for (int k=0;k<nc;k++)
        {
          const double norm=sa->ncsto[i]*sb->ncsto[ib]*sc->ncsto[k];
          dbx[i][ib][k]+=2.0*norm*up[i][raop[bx+1][by][bz]][k];
          dby[i][ib][k]+=2.0*norm*up[i][raop[bx][by+1][bz]][k];
          dbz[i][ib][k]+=2.0*norm*up[i][raop[bx][by][bz+1]][k];
        }
      }
  }
  if (sb->l>0)
  {
    Shell bm=make_shell(sb,sb->l-1);
    Interaction3(ra,rb,rc,&a0,&bm,&c0,down,skip,0,0);
    for (int bx=0;bx<=sb->l;bx++)
      for (int by=0;by<=sb->l-bx;by++)
      {
        const int bz=sb->l-bx-by;
        const int ib=raop[bx][by][bz];
        for (int i=0;i<na;i++) for (int k=0;k<nc;k++)
        {
          const double norm=sa->ncsto[i]*sb->ncsto[ib]*sc->ncsto[k];
          if (bx>0) dbx[i][ib][k]-=double(bx)*norm*down[i][raop[bx-1][by][bz]][k];
          if (by>0) dby[i][ib][k]-=double(by)*norm*down[i][raop[bx][by-1][bz]][k];
          if (bz>0) dbz[i][ib][k]-=double(bz)*norm*down[i][raop[bx][by][bz-1]][k];
        }
      }
  }
}

void Integrator::Interaction4DerivativeCenter(
  const double *ra,const double *rb,const double *rc,const double *rd,
  Shell *sa,Shell *sb,Shell *sc,Shell *sd,int center,
  double dx[MAXNCO][MAXNCO][MAXNCO][MAXNCO],
  double dy[MAXNCO][MAXNCO][MAXNCO][MAXNCO],
  double dz[MAXNCO][MAXNCO][MAXNCO][MAXNCO])
{
  const int n[4]={sa->nco,sb->nco,sc->nco,sd->nco};
  for(int i=0;i<n[0];i++)for(int j=0;j<n[1];j++)
    for(int k=0;k<n[2];k++)for(int l=0;l<n[3];l++)
      dx[i][j][k][l]=dy[i][j][k][l]=dz[i][j][k][l]=0.0;
  if(center<0||center>2)return;

  const auto make_shell=[](const Shell *src,int angular)->Shell {
    Shell out;out.n=src->n;out.l=angular;out.type=src->type;
    out.z=src->z;out.d=src->d;out.nco=((angular+1)*(angular+2))/2;
    out.ncsto.assign(out.nco,1.0);return out;
  };
  Shell originals[4]={make_shell(sa,sa->l),make_shell(sb,sb->l),
                      make_shell(sc,sc->l),make_shell(sd,sd->l)};
  Shell *source[4]={sa,sb,sc,sd};
  const double *position[4]={ra,rb,rc,rd};
  struct Block { double v[MAXNCO][MAXNCO][MAXNCO][MAXNCO]; };
  Block *up=new Block,*down=new Block;
  bool skip[2];
  const int angular=source[center]->l;

  auto evaluate=[&](Shell *replacement,Block *target,int raised) {
    Shell *shells[4]={&originals[0],&originals[1],&originals[2],&originals[3]};
    shells[center]=replacement;
    Interaction(const_cast<double*>(position[0]),const_cast<double*>(position[1]),
                const_cast<double*>(position[2]),const_cast<double*>(position[3]),
                shells[0],shells[1],shells[2],shells[3],target->v,TOLNUM,skip,
                raised&&center==0,raised&&center==1,raised&&center==2);
  };
  if(angular+1<=MAXL){Shell raised=make_shell(source[center],angular+1);evaluate(&raised,up,1);}
  if(angular>0){Shell lowered=make_shell(source[center],angular-1);evaluate(&lowered,down,0);}

  for(int lx=0;lx<=angular;lx++)for(int ly=0;ly<=angular-lx;ly++) {
    const int lz=angular-lx-ly,index=raop[lx][ly][lz];
    for(int i=0;i<n[0];i++)for(int j=0;j<n[1];j++)for(int k=0;k<n[2];k++)for(int l=0;l<n[3];l++) {
      int index4[4]={i,j,k,l};
      if(index4[center]!=index)continue;
      double norm=sa->ncsto[i]*sb->ncsto[j]*sc->ncsto[k]*sd->ncsto[l];
      if(angular+1<=MAXL) {
        int raised4[4]={index4[0],index4[1],index4[2],index4[3]};
        raised4[center]=raop[lx+1][ly][lz];
        dx[index4[0]][index4[1]][index4[2]][index4[3]]+=2.0*norm*up->v[raised4[0]][raised4[1]][raised4[2]][raised4[3]];
        raised4[center]=raop[lx][ly+1][lz];
        dy[index4[0]][index4[1]][index4[2]][index4[3]]+=2.0*norm*up->v[raised4[0]][raised4[1]][raised4[2]][raised4[3]];
        raised4[center]=raop[lx][ly][lz+1];
        dz[index4[0]][index4[1]][index4[2]][index4[3]]+=2.0*norm*up->v[raised4[0]][raised4[1]][raised4[2]][raised4[3]];
      }
      if(angular>0) {
        int lowered4[4]={index4[0],index4[1],index4[2],index4[3]};
        if(lx>0){lowered4[center]=raop[lx-1][ly][lz];dx[index4[0]][index4[1]][index4[2]][index4[3]]-=lx*norm*down->v[lowered4[0]][lowered4[1]][lowered4[2]][lowered4[3]];}
        if(ly>0){lowered4[center]=raop[lx][ly-1][lz];dy[index4[0]][index4[1]][index4[2]][index4[3]]-=ly*norm*down->v[lowered4[0]][lowered4[1]][lowered4[2]][lowered4[3]];}
        if(lz>0){lowered4[center]=raop[lx][ly][lz-1];dz[index4[0]][index4[1]][index4[2]][index4[3]]-=lz*norm*down->v[lowered4[0]][lowered4[1]][lowered4[2]][lowered4[3]];}
      }
    }
  }
  delete up;delete down;
}

void Integrator::Interaction3DerivativeABK(
  double *ra,double *rb,double *rc,Shell *sa,Shell *sb,Shell *sc,
  double dax[MAXNCO][MAXNCO][MAXNCO],
  double day[MAXNCO][MAXNCO][MAXNCO],
  double daz[MAXNCO][MAXNCO][MAXNCO],
  double dbx[MAXNCO][MAXNCO][MAXNCO],
  double dby[MAXNCO][MAXNCO][MAXNCO],
  double dbz[MAXNCO][MAXNCO][MAXNCO],
  double dcx[MAXNCO][MAXNCO][MAXNCO],
  double dcy[MAXNCO][MAXNCO][MAXNCO],
  double dcz[MAXNCO][MAXNCO][MAXNCO])
{
  Interaction3DerivativeAB(ra,rb,rc,sa,sb,sc,
                           dax,day,daz,dbx,dby,dbz);

  // Coulomb three-centre integrals are invariant under a rigid translation of
  // all three centres, so dK=-(dA+dB).  This gives the exact auxiliary-centre
  // derivative while reusing the tested A/B recurrences.
  for (int i=0;i<sa->nco;i++)
    for (int j=0;j<sb->nco;j++)
      for (int k=0;k<sc->nco;k++)
      {
        dcx[i][j][k]=-(dax[i][j][k]+dbx[i][j][k]);
        dcy[i][j][k]=-(day[i][j][k]+dby[i][j][k]);
        dcz[i][j][k]=-(daz[i][j][k]+dbz[i][j][k]);
      }
}

void Integrator::Interaction2DerivativeAB(
  double *ra,double *rb,Shell *sa,Shell *sb,
  double dax[MAXNCO][MAXNCO],
  double day[MAXNCO][MAXNCO],
  double daz[MAXNCO][MAXNCO],
  double dbx[MAXNCO][MAXNCO],
  double dby[MAXNCO][MAXNCO],
  double dbz[MAXNCO][MAXNCO])
{
  const int na=sa->nco,nb=sb->nco;
  for (int i=0;i<na;i++) for (int j=0;j<nb;j++)
    dax[i][j]=day[i][j]=daz[i][j]=dbx[i][j]=dby[i][j]=dbz[i][j]=0.0;

  const auto make_shell=[](const Shell *src,int l)->Shell
  {
    Shell out;
    out.n=src->n;
    out.l=l;
    out.type=src->type;
    out.z=src->z;
    out.d=src->d;
    out.nco=((l+1)*(l+2))/2;
    out.ncsto.assign(out.nco,1.0);
    return out;
  };

  Shell b0=make_shell(sb,sb->l);
  double up[MAXNCO][MAXNCO];
  double down[MAXNCO][MAXNCO];

  if (sa->l+1<=MAXL)
  {
    Shell ap=make_shell(sa,sa->l+1);
    Interaction2(ra,rb,&ap,&b0,up,1);
    for (int ax=0;ax<=sa->l;ax++)
      for (int ay=0;ay<=sa->l-ax;ay++)
      {
        const int az=sa->l-ax-ay;
        const int ia=raop[ax][ay][az];
        for (int j=0;j<nb;j++)
        {
          const double norm=sa->ncsto[ia]*sb->ncsto[j];
          dax[ia][j]+=2.0*norm*up[raop[ax+1][ay][az]][j];
          day[ia][j]+=2.0*norm*up[raop[ax][ay+1][az]][j];
          daz[ia][j]+=2.0*norm*up[raop[ax][ay][az+1]][j];
        }
      }
  }
  if (sa->l>0)
  {
    Shell am=make_shell(sa,sa->l-1);
    Interaction2(ra,rb,&am,&b0,down,0);
    for (int ax=0;ax<=sa->l;ax++)
      for (int ay=0;ay<=sa->l-ax;ay++)
      {
        const int az=sa->l-ax-ay;
        const int ia=raop[ax][ay][az];
        for (int j=0;j<nb;j++)
        {
          const double norm=sa->ncsto[ia]*sb->ncsto[j];
          if (ax>0) dax[ia][j]-=double(ax)*norm*down[raop[ax-1][ay][az]][j];
          if (ay>0) day[ia][j]-=double(ay)*norm*down[raop[ax][ay-1][az]][j];
          if (az>0) daz[ia][j]-=double(az)*norm*down[raop[ax][ay][az-1]][j];
        }
      }
  }

  for (int i=0;i<na;i++)
    for (int j=0;j<nb;j++)
    {
      dbx[i][j]=-dax[i][j];
      dby[i][j]=-day[i][j];
      dbz[i][j]=-daz[i][j];
    }
}


// Dipole integrals: <a|r|b>
void Integrator::Dipole(double *ra,double *rb,Shell *sa,
 Shell *sb, double **ib,int indx)
{
  int ap,ap1,ax,ay,az,i,j,na,nb;
  double **ob;
  Shell *wsa;

  int l = MAX(sa->l,sb->l) + 1;
  int dover = ((l+1)*(l+2))/2;
  na = ((sa->l+1)*(sa->l+2))/2;
  nb = ((sb->l+1)*(sb->l+2))/2;

  ob = new double*[dover];
  for(i=0;i<dover;i++)
    ob[i] = new double[dover];
  
  wsa = new Shell();
  wsa->z.clear();
  wsa->d.clear();
  for (i=0;i<(signed)sa->z.size();i++)
  {
    wsa->z.push_back( sa->z[i] );
    wsa->d.push_back( sa->d[i] );
  }
  wsa->l = sa->l + 1;

  Overlap(ra,rb,wsa,sb,ob,0,false);

  for (ax=0;ax<=sa->l;ax++)
  {
    for (ay=0;ay<=sa->l-ax;ay++)
    {
      az = sa->l - ax - ay;
      ap = raop[ax][ay][az];
      if (indx==0) ap1 = raop[ax+1][ay][az];
      else if (indx==1) ap1 = raop[ax][ay+1][az];
      else ap1 = raop[ax][ay][az+1];
      for (j=0;j<nb;j++)
        ib[ap][j] = ob[ap1][j];       
    }
  }
  delete wsa;

  Overlap(ra,rb,sa,sb,ob,0,false);

  for (i=0;i<na;i++)
    for (j=0;j<nb;j++)
      ib[i][j] += ra[indx]*ob[i][j];

  for(i=0;i<dover;i++)
    delete[] ob[i];
  delete[] ob;

  for (i=0;i<na;i++)
    for (j=0;j<nb;j++)
      ib[i][j] *= sa->ncsto[i]*sb->ncsto[j];
}

// Cartesian second moment <a|r_axis^2|b>.  The operator is expanded about
// centre A: r^2=(r-A)^2+2 A(r-A)+A^2.  Raised angular momenta are recurrence
// intermediates only; accepted primary basis shells remain limited to g.
void Integrator::SecondMoment(double *ra,double *rb,Shell *sa,
 Shell *sb,double **ib,int axis)
{
  const int na=sa->nco,nb=sb->nco;
  const int ltop=MAX(sa->l+2,sb->l);
  const int dim=((ltop+1)*(ltop+2))/2;
  vector< vector<double> > raised2(dim,vector<double>(dim,0.0));
  vector< vector<double> > raised1(dim,vector<double>(dim,0.0));
  vector< vector<double> > base(dim,vector<double>(dim,0.0));
  vector<double*> p2(dim),p1(dim),p0(dim);
  for (int i=0;i<dim;i++)
  { p2[i]=&raised2[i][0]; p1[i]=&raised1[i][0]; p0[i]=&base[i][0]; }

  Shell a2;
  a2.n=sa->n; a2.l=sa->l+2; a2.type=sa->type;
  a2.z=sa->z; a2.d=sa->d; a2.nco=((a2.l+1)*(a2.l+2))/2;
  a2.ncsto.assign(a2.nco,1.0);
  Shell a1;
  a1.n=sa->n; a1.l=sa->l+1; a1.type=sa->type;
  a1.z=sa->z; a1.d=sa->d; a1.nco=((a1.l+1)*(a1.l+2))/2;
  a1.ncsto.assign(a1.nco,1.0);

  Overlap(ra,rb,&a2,sb,&p2[0],0,false);
  Overlap(ra,rb,&a1,sb,&p1[0],0,false);
  Overlap(ra,rb,sa,sb,&p0[0],0,false);
  for (int ax=0;ax<=sa->l;ax++)
    for (int ay=0;ay<=sa->l-ax;ay++)
    {
      const int az=sa->l-ax-ay;
      const int a=raop[ax][ay][az];
      int ax1=ax,ay1=ay,az1=az,ax2=ax,ay2=ay,az2=az;
      if (axis==0) { ax1++; ax2+=2; }
      else if (axis==1) { ay1++; ay2+=2; }
      else { az1++; az2+=2; }
      const int i1=raop[ax1][ay1][az1];
      const int i2=raop[ax2][ay2][az2];
      for (int b=0;b<nb;b++)
        ib[a][b]=sa->ncsto[a]*sb->ncsto[b]*
          (raised2[i2][b]+2.0*ra[axis]*raised1[i1][b]
           +ra[axis]*ra[axis]*base[a][b]);
    }
}
