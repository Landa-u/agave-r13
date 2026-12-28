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
#ifndef AGV_MODELHESSIAN_H
#define AGV_MODELHESSIAN_H

#include <Internals.h>
#include <vector>

// deMon2k initial Hessian models (B3-B9), diagonal in the primitives.
// A linear bend takes a bend constant; an improper dihedral, a dihedral one.
enum class HessianModel { Fischer, Lindh, Baker, Unity };

// Force constants at x: hartree/bohr^2 (stretches), hartree/rad^2 (the rest).
void ModelForceConstants(HessianModel,const Internals&,const std::vector<double>& x,std::vector<double>& k);
// B1, A17: H_x = B^T diag(k) B in the active coordinates, Nvar x Nvar row-major.
void ModelHessian(HessianModel,const Internals&,const std::vector<double>& x,std::vector<double>& hs);
// B12 on the direct Hessian h (n x n), delta = step, gamma = gradient change.
// False: nothing done, the curvature condition fails or a denominator vanishes.
bool UpdateBFGS(std::vector<double>& h,const std::vector<double>& delta,const std::vector<double>& gamma);

#endif // AGV_MODELHESSIAN_H
