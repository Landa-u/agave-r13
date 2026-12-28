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
#ifndef AGV_NOSEHOOVER_H
#define AGV_NOSEHOOVER_H

#include <vector>

// Nose-Hoover chain around velocity Verlet (Martyna et al., JCP 97, 2635 (1992)).
// One call advances the chain half a step and scales v.  Atomic units.
class NoseHoover
{
  public:
    NoseHoover(double temperature,double wavenumber=1500.0,int length=3);   // K, cm-1, links

    std::vector<double> xi,vxi,Q;   // positions (no units), velocities (1/a.u. of time), masses (hartree a.u.^2)
    double heat;                    // kinetic energy given to the particles so far (negative: taken by the bath)

    // Masses for these dof, chain at rest.  False: no links, omega or T not positive.
    bool Setup(int dof);
    void HalfStep(std::vector<double>& v,const std::vector<double>& mass,double dt);   // dt is the whole time step
    // Energy of the chain; plus kinetic + potential it gives the conserved quantity.
    double Energy(void) const;

  protected:
    double kT,omega;   // hartree, 1/a.u. of time
    int length,dof;
};

#endif // AGV_NOSEHOOVER_H
