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
#ifndef AGV_DISPERSIOND2_H
#define AGV_DISPERSIOND2_H

#include <string>
#include <vector>

#include <Engine.h>

// Empirical pair dispersion as an additive term of the energy + gradient contract:
//   E = -s6 sum_{A<B} C6_AB f(R_AB) / R_AB^6,  C6_AB = 2 C6_A C6_B / (C6_A + C6_B),  f(R) = 1 / (1 + exp(-23 (R/R0_AB - 1)))
// with R0_AB the sum of the Bondi van der Waals radii.  Atomic C6 of Wu and Yang (H, C, N, O) and of UFF (the rest),
// the tables of deMon2k.  It is the D2 of deMon2k, not Grimme's 2006 D2 (other combination rule and damping).
// The same pairs enter the energy and the gradient: an atom with atomic number 0 or C6 = 0 has no pairs.
class DispersionD2 : public EnergyTerm
{
  public:
    DispersionD2(const std::vector<int>& atomic_number);

    double s6=1.0;
    std::vector<double> c6;   // per atom, hartree bohr^6; from the table, the caller may replace them
    std::string error;        // not empty: an atomic number has no parameters; Add then returns not a number, as with a c6 of another size or negative

    const char* Name(void) const { return "dispersion_d2"; }
    double Add(const std::vector<double>& x,std::vector<double>* g);

  protected:
    std::vector<double> radius;   // bohr
};

#endif // AGV_DISPERSIOND2_H
