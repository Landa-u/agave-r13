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
#include <string.h>
#include <algorithm>

#include <iostream>

#include <CFunctional.h>
#include <Global.h>
#include <Math.h>
#include <Parameter.h>


using namespace std;

CFunctional::CFunctional(const char* c)
{
  strcpy(name,c);
};

bool CFunctional::ProtonModelSupported(const char *model)
{
  // Deliberately conservative interface: electronic VWN is not a proton-gas
  // correlation functional and must never be selected by aliasing it here.
  return model && (strcasecmp(model,"NONE")==0 || strcasecmp(model,"OFF")==0);
}

// espin con rho<MINRHO (la ajustada puede ser <0): cuenta como cero, con
// potencial y nucleo nulos, asi E es continua y consistente con ellos
static bool DropEmptySpin(double &rhoa,double &rhob)
{
  if (rhoa<MINRHO) rhoa = 0.0;
  if (rhob<MINRHO) rhob = 0.0;
  return rhoa+rhob>0.0;
}

// electronic correlation
double CFunctional::Energy(double rhoa,double rhob)
{
  if ( strncasecmp(name,"VWN",3) == 0 ) 
  {
    if (!DropEmptySpin(rhoa,rhob)) return 0.0;
    return VWN_energy(rhoa,rhob);
  }
  if ((rhoa<MINRHO)||(rhob<MINRHO)) return 0.0;
  if ( strncmp(name,"none",4) == 0 ) return 0.0;
  else cout << "Unknown correlation energy functional: "<<name<<endl;
  return 0.0;
}

double CFunctional::Potential(double rhoa,double rhob, int side)
{
  // VWN is pure functional
  if ( strncasecmp(name,"VWN",3) == 0 ) 
  {
    if (!DropEmptySpin(rhoa,rhob)) return 0.0;
    if ((side==ALPHA ? rhoa : rhob)<=0.0) return 0.0;
    return VWN_potential(rhoa,rhob,side);
  }
  if ((rhoa<MINRHO)||(rhob<MINRHO)) return 0.0;
  if ( strncmp(name,"none",4) == 0 ) return 0.0;
  else cout << "Unknown correlation potential functional: "<<name<<endl;
  return 0.0;
}

double CFunctional::Kernel(double rhoa,double rhob,int side1, int side2)
{
  if ( strncasecmp(name,"VWN",3) == 0 ) 
  {
    if (!DropEmptySpin(rhoa,rhob)) return 0.0;
    if ((side1==ALPHA ? rhoa : rhob)<=0.0) return 0.0;
    if ((side2==ALPHA ? rhoa : rhob)<=0.0) return 0.0;
    return VWN_kernel(rhoa,rhob,side1,side2);
  }
  if ((rhoa<MINRHO)||(rhob<MINRHO)) return 0.0;
  if ( strncasecmp(name,"none",4) == 0 ) return 0.0;
  else cout << "Unknown correlation kernel functional: "<<name<<endl;
  return 0.0;
}

// ====================================
// VWN e-e correlation functional
// S. Vosko, L. Wilk, M. Nusair, Can. J. Phys. 58, 1200 (1980)

static const double VWNA1 = 0.0621814;
static const double VWNA2 = 0.0310907;
static const double VWNA3 =-0.0337737;
static const double VWNB1 = 3.7274400;
static const double VWNB2 = 7.0604200;
static const double VWNB3 = 1.1310710;
static const double VWNC1 =12.9352000; 
static const double VWNC2 =18.0578000;
static const double VWNC3 =13.0045000;
static const double VWNX01=-0.1049800;
static const double VWNX02=-0.3250000;
static const double VWNX03=-0.0047584;
static double VWNS = 2.0*(pow(2.0,1.0/3.0) - 1.0);
static double VWNF2Z = 4.0/(9.0*(pow(2.0,1.0/3.0) - 1.0));

double CFunctional::SRS(double rhot)
{
  return sqrt(pow(0.75/(M_PI*rhot),1.0/3.0));
}

double CFunctional::VWN_Pade(double x,double a,double b,double c,double x0)
{
  double den,q,x0s,xs;

  q = sqrt(4.0*c-b*b);
  xs = x*x;
  x0s = x0*x0;
  den = x - x0;
  den = den*den;
  return a*(log(xs/den) - ((x0s + c)*log((xs+b*x+c)/den) +    
              2.0*b*(x0s-c)*atan(q/(2.0*x+b))/q)/(x0s+b*x0+c));
}

// VWN_PadeDerivative1(x) = -(x/6) p'(x) 
double CFunctional::VWN_PadeDerivative1(double x,double a,double b,double c,double x0)
{
  double xs;

  xs = x*x;
  return (1.0/3.0)*a*((1.0+b/(x-x0))*(xs/(xs+b*x+c))-1.0);
}

// VWN_PadeDerivative2(x) = (x/6)^2 p''(x)
double CFunctional::VWN_PadeDerivative2(double x,double a,double b,double c,double x0)
{
  double xs,dx,px;

  xs = x*x;
  dx = x-x0;
  px = xs+b*x+c;
  return -2.0*a*(1.0/xs-1.0/px*(b*x/(dx*dx)-(1.0+b/dx)*((c-xs)/px)))*xs/36.0;
}


// Evaluates VWN correlation energy functional
double CFunctional::VWN_energy(double rhoa,double rhob)
{
  double ec;
  double rhot,s,ep,ef,ez,sp,zs,zs4;

  rhot = rhoa + rhob;
  if (rhot>1.0e-10) 
  {
    s = SRS(rhot);
    ep = VWN_Pade(s,VWNA1,VWNB1,VWNC1,VWNX01);
    zs = (rhoa - rhob)/rhot;
    ec = ep;
  }
  else
  {
    zs = 0.0;
    ec = 0.0;
  }
  if (ABS(zs)>TOLNUM)
  {
    sp = (pow(1.0+zs,4.0/3.0)+pow(1.0-zs,4.0/3.0) - 2.0)/VWNS;
    ef = VWN_Pade(s,VWNA2,VWNB2,VWNC2,VWNX02);
    ez = VWN_Pade(s,VWNA3,VWNB3,VWNC3,VWNX03);
    zs4 = pow(zs,4.0);
    ec += sp*((ef-ep)*zs4 + ez*(1.0-zs4)/VWNF2Z);
  }
  ec *= 0.5*rhot;

  return ec;
}

// Evaluates VWN correlation potential
double CFunctional::VWN_potential(double rhoa,double rhob,int spin)
{
  double vc;
  double def,defpz,dep,dez,dsp,ef,efpz,ep,ez,rhot;
  double s,sp,vcfp,vcpol,zs,zs3;

  rhot = rhoa + rhob;
  if (rhot>1.0e-10)
  {
    s = SRS(rhot);
    ep = VWN_Pade(s,VWNA1,VWNB1,VWNC1,VWNX01);
    dep = VWN_PadeDerivative1(s,VWNA1,VWNB1,VWNC1,VWNX01);
    vc = ep + dep;
    zs = (rhoa - rhob)/rhot;
  }
  else
  {
    vc = 0.0;
    zs = 0.0;
  }
  if (ABS(zs)>TOLNUM)
  {
    sp = (pow(1.0+zs,4.0/3.0)+pow(1.0-zs,4.0/3.0) - 2.0)/VWNS;
    dsp = (4.0/3.0)*(pow(1.0+zs,1.0/3.0)-pow(1.0-zs,1.0/3.0))/VWNS;
    zs3 = pow(zs,3.0);
    ef = VWN_Pade(s,VWNA2,VWNB2,VWNC2,VWNX02);
    ez = VWN_Pade(s,VWNA3,VWNB3,VWNC3,VWNX03)/VWNF2Z;
    efpz = zs3*(ef - ep - ez);
    def = VWN_PadeDerivative1(s,VWNA2,VWNB2,VWNC2,VWNX02);
    dez = VWN_PadeDerivative1(s,VWNA3,VWNB3,VWNC3,VWNX03)/VWNF2Z;
    defpz = zs3*(def - dep - dez);
    vcfp = sp*(zs*(efpz + defpz) + ez + dez);
    vcpol = dsp*(zs*efpz + ez) + 4.0*sp*efpz;
    if (spin==ALPHA) vc += vcfp + (1.0 - zs)*vcpol;
    else if (spin==BETA) vc += vcfp - (1.0 + zs)*vcpol;
  }
  vc *= 0.5;

  return vc;
}

// Evaluates VWN correlation kernel
double CFunctional::VWN_kernel(double rhoa,double rhob,int spin1, int spin2)
{
  double kernel;
  double r13;
  double czs,zs,zs3,s,rhot;
  double ep,ef,efpz,ez,sp;
  double dep,def,defpz,dez,dsp;
  double d2ep,d2ef,d2efpz,d2ez,d2sp;

  // nucleo cruzado alfa-beta: la forma cerrada de abajo falla con polarizacion (zeta != 0);
  // se deriva el potencial analitico respecto a rho_beta (coincide con la derivada numerica del potencial)
  if (spin1!=spin2)
  {
    const double h=std::min(1.0e-5*std::max(rhoa,rhob),0.1*rhob);
    return (VWN_potential(rhoa,rhob+h,ALPHA)-VWN_potential(rhoa,rhob-h,ALPHA))/(2.0*h);
  }

  r13 = 1.0/3.0;
  rhot = rhoa + rhob;
  if (rhot>1.0e-10) 
  {
    zs = (rhoa - rhob)/rhot;
    s = SRS(rhot);

    d2sp = 0.0;
    if (ABS(1.0+zs)>TOLNUM) d2sp += pow(1.0 + zs,-2.0/3.0);
    if (ABS(1.0-zs)>TOLNUM) d2sp += pow(1.0 - zs,-2.0/3.0);
    d2sp *= (4.0/9.0)/VWNS;

    ez = VWN_Pade(s,VWNA3,VWNB3,VWNC3,VWNX03)/VWNF2Z;
    dep = VWN_PadeDerivative1(s,VWNA1,VWNB1,VWNC1,VWNX01);
    d2ep = VWN_PadeDerivative2(s,VWNA1,VWNB1,VWNC1,VWNX01);

    if (spin1==spin2) kernel = d2ep + (5.0/6.0)*dep + d2sp*ez;
    else kernel = d2ep + (5.0/6.0)*dep - d2sp*ez;
  }
  else
  {
    zs = 0.0;
    kernel = 0.0;
  }

  if (ABS(zs)>TOLNUM)
  {
    sp = (pow(1.0+zs,4.0/3.0)+pow(1.0-zs,4.0/3.0) - 2.0)/VWNS;
    dsp = (4.0/3.0)*(pow(1.0+zs,1.0/3.0)-pow(1.0-zs,1.0/3.0))/VWNS;
    ep = VWN_Pade(s,VWNA1,VWNB1,VWNC1,VWNX01);
    ef = VWN_Pade(s,VWNA2,VWNB2,VWNC2,VWNX02);
    def = VWN_PadeDerivative1(s,VWNA2,VWNB2,VWNC2,VWNX02);
    dez = VWN_PadeDerivative1(s,VWNA3,VWNB3,VWNC3,VWNX03)/VWNF2Z;
    d2ef = VWN_PadeDerivative2(s,VWNA2,VWNB2,VWNC2,VWNX02);
    d2ez = VWN_PadeDerivative2(s,VWNA3,VWNB3,VWNC3,VWNX03)/VWNF2Z;
    zs3 = pow(zs,3.0);
    czs = 1.0 - zs;
    efpz = zs3*(ef - ep - ez);
    defpz = zs3*(def - dep - dez);
    d2efpz = zs3*(d2ef - d2ep - d2ez);
    if ((spin1==ALPHA&&spin2==ALPHA)||(spin1==BETA&&spin2==BETA)||spin1+spin2==1)
    {
      kernel += sp*(12.0*efpz/zs*czs*czs - defpz*(zs*(7.0+0.5*r13)-8.0) + 
            (5.0/6.0)*dez+zs*d2efpz+d2ez) + 2.0*dsp*czs*(zs*defpz + dez + 4.0* 
            czs*efpz)+ d2sp*((ez + zs*efpz)*czs*czs-ez);
    }
    if (spin1==BETA&&spin2==BETA)
    {
      kernel += 16.0*sp*(3.0*efpz - defpz) + 
            4.0*dsp*(zs*(8.0*efpz-defpz) - dez) + 4.0*d2sp*zs*(ez+zs*efpz);
    }
    else if (spin1+spin2==1)
    {
      kernel = d2ep + (5.0/6.0)*dep + d2sp*ez;
      kernel += - 8.0*sp*(3.0*czs*efpz/zs + defpz) - 2.0*dsp*
            (8.0*efpz*czs + zs*defpz + dez) - 2.0*d2sp*czs*(ez + zs*efpz);
    }
  }
  kernel *= 0.5/rhot;

  return kernel;
}

