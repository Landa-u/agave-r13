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
#ifndef AGV_XFUNCTIONAL_H
#define AGV_XFUNCTIONAL_H

#include <Parameter.h>

class XFunctional
{
  public:
    XFunctional(const char*);

    char name[MAXSTR];

    double Energy(double);
    double Kernel(double);
    double Potential(double);

  protected:

    // Exchange e-e LDA Dirac
    double dirac_energy(double);
    double dirac_potential(double);
    double dirac_kernel(double);
};

#endif // AGV_XFUNCTIONAL_H
