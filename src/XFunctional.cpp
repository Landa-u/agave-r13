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

#include <iostream>

#include <Global.h>
#include <Math.h>
#include <XFunctional.h>

using namespace std;

XFunctional::XFunctional(const char* x)
{
  strcpy(name,x);
};

double XFunctional::Energy(double rho)
{
  if (rho<MINRHO) return 0.0;

  if ( strncmp(name,"dirac",5) == 0 ) 
  {
    return dirac_energy(rho);
  }
  else if ( strncmp(name,"none",4) == 0 ) return 0.0;
  else cout << "Unknown exchange energy functional: " <<name<<endl;
  return 0.0;
}

double XFunctional::Potential(double rho)
{
  if (rho<MINRHO) return 0.0;

  if ( strncmp(name,"dirac",5) == 0 ) 
  {
    return dirac_potential(rho);
  }
  else if ( strncmp(name,"none",4) == 0 ) return 0.0;
  else cout << "Unknown exchange potential functional: " <<name<<endl;
  return 0.0;
}

double XFunctional::Kernel(double rho)
{
  if (rho<MINRHO) return 0.0;

  if ( strncmp(name,"dirac",5) == 0 ) 
  {
    return dirac_kernel(rho);
  }
  else if ( strncmp(name,"none",4) == 0 ) return 0.0;
  else cout << "Unknown exchange kernel functional: " <<name<<endl;
  return 0.0;
}

// ===============================================
// Dirac electronic exchange functional
// P. A. M. Dirac, Proc. Cambridge Phil. Soc. 26, 376 (1930).
double XFunctional::dirac_energy(double rho)
{
  double factor;
  double ex;

  factor = 4.0/3.0;
  ex = pow(2.0*rho,factor);
  factor = -0.75*pow(3.0/M_PI,(1.0/3.0));
  ex *= factor;
  return ex;
}

double XFunctional::dirac_potential(double rho)
{
 return -(pow(3.0/M_PI,1.0/3.0))*pow(2.0*rho,1.0/3.0);
}

double XFunctional::dirac_kernel(double rho)
{
  double r13;

  r13 = 1.0/3.0;
  return -r13*pow(6.0/M_PI,r13)*pow(rho,-2.0*r13);
}

