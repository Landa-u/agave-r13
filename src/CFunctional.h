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
#ifndef AGV_CFUNCTIONAL_H
#define AGV_CFUNCTIONAL_H

#include <Parameter.h>

class CFunctional
{
  public:
    CFunctional(const char*);
    static bool ProtonModelSupported(const char*);

    char name[MAXSTR];

    double Energy(double,double);
    double Kernel(double,double,int,int);
    double Potential(double,double,int);

  protected:

    // VWN e-e correlation functional
    double VWN_energy(double,double);
    double VWN_potential(double,double,int);
    double VWN_kernel(double,double,int,int);

    double SRS(double);
    double VWN_Pade(double,double,double,double,double);
    double VWN_PadeDerivative1(double,double,double,double,double);
    double VWN_PadeDerivative2(double,double,double,double,double);
};

#endif // AGV_CFUNCTIONAL_H
