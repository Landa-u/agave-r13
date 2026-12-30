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

#ifndef AGV_HESSIAN_H
#define AGV_HESSIAN_H

#include <functional>
#include <string>
#include <vector>

class Engine;

// Nuclear Hessian: central differences of the analytic gradient (deMon numde2qm).
// Eh/bohr^2, 3N x 3N row-major, atom-major coordinates.
class Hessian
{
  public:
    Hessian(Engine*);

    double step=0.005;          // angstrom
    bool dipole_derivatives=false;   // also fill dmu (a.u.: e/bohr), from the same displacements
    int polarizability=0;       // >0: also fill dalpha (Engine::want_polar)
    double residual=0.0;        // RESIDUAL_TOLERANCE used while differentiating dipole/polarizability; 0 = the input's
    bool warm_start=true;       // each displaced SCF starts from the previous Fock
    std::vector<int> fixed;     // 0-based atoms that stay put: their rows and columns are zero

    bool Compute(void);
    std::function<bool(int,int)> progress;   // hechos, total; false: detener
    int N(void) const { return int(x0.size()); }
    bool Write(const char*) const;

    std::vector<double> h,x0,g0;
    std::vector<double> mu0;    // dipole at the reference geometry (a.u.)
    std::vector<double> dmu;    // 3N x 3, row i = d(mu)/d(x_i)
    std::vector<double> dalpha; // 3N x 9, row i = d(alpha)/d(x_i)
    double e0=0.0;
    double asymmetry=0.0;       // max |Hij-Hji| before symmetrizing: finite-difference and SCF noise
    int evaluations=0;
    double max_force=0.0;       // Eh/bohr; >0: refuse a reference with a larger force on a free atom
    double gmax=0.0;            // largest force found on a free atom
    bool not_stationary=false;
    std::string failure;

  protected:
    Engine* engine;
};

#endif // AGV_HESSIAN_H
