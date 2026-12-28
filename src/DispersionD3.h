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
#ifndef AGV_DISPERSIOND3_H
#define AGV_DISPERSIOND3_H

#include <cmath>
#include <string>
#include <vector>

#include <Engine.h>

// D3 pair dispersion with Becke-Johnson damping as an additive term of the energy + gradient contract:
//   E = -sum_{A<B} C6_AB [ s6 / (R^6 + f^6) + s8 q_AB / (R^8 + f^8) ],  q_AB = C8_AB / C6_AB = (3/2) sqrt(Q_A Q_B),  f = a1 sqrt(q_AB) + a2
// with C6_AB interpolated between reference systems by the coordination numbers of A and B, so the gradient carries dC6/dCN.
// S. Grimme, J. Antony, S. Ehrlich, H. Krieg, J. Chem. Phys. 132, 154104 (2010); S. Grimme, S. Ehrlich, L. Goerigk, J. Comput. Chem. 32, 1456 (2011).
// Two-body only (no three-body term), as in deMon2k.  An atom with atomic number 0 has no pairs and coordinates nobody, in the energy and in the gradient.
class DispersionD3 : public EnergyTerm
{
  public:
    DispersionD3(const std::vector<int>& atomic_number);

    // They depend on the functional and have no default: until s8, a1 and a2 (bohr) are set Add returns not a number
    double s6=1.0,s8=NAN,a1=NAN,a2=NAN;
    std::string error;                    // not empty: an atomic number has no parameters (above 94); Add then returns not a number
    std::vector<double> coordination;     // of the last Add, per atom

    const char* Name(void) const { return "dispersion_d3bj"; }
    double Add(const std::vector<double>& x,std::vector<double>* g);

  protected:
    std::vector<int> z;
};

#endif // AGV_DISPERSIOND3_H
