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
#ifndef AGV_INTERNALS_H
#define AGV_INTERNALS_H

#include <string>
#include <vector>

// One primitive internal coordinate.  Atoms 0-based; bend vertex is atom[1].
struct Primitive
{
  enum Kind { Stretch, Bend, LinearBend, Dihedral };
  Kind kind;
  int atom[4];
  double axis[3];   // LinearBend only: fixed axis; angle from 1->0 to 1->2 about it, pi if collinear
};

// Redundant internals (deMon2k A1-A13, A16-A23; docs/INVESTIGACION_internas.md).
// Bohr, radians; x is 3*Natom atom-major; matrices row-major.
class Internals
{
  public:
    // Builds the primitives at x and the active space U; both stay fixed afterwards.
    Internals(const std::vector<int>& z,const std::vector<double>& x);

    std::string error;             // not empty: the set does not describe the molecule, do not use it
    std::vector<int> z;
    std::vector<Primitive> prim;   // stretches, then bends (ordinary, linear), then dihedrals (proper, improper)
    int joined;                    // stretches added between fragments
    int pruned;                    // primitives removed by the PCA pruning (A12)
    bool prune_undone;             // the pruned set lost rank and the full set is used
    std::vector<double> U;         // Nprim x Nvar, A10
    double step_tolerance=5.0e-5;  // A20
    int step_iterations=50;

    int Natom(void) const { return (int)z.size(); }
    int Nvar(void) const { return nvar; }
    static bool Linked(const std::vector<int>& z,const std::vector<double>& x,int i,int j);   // A1

    double Value(const Primitive&,const std::vector<double>& x) const;                        // A2-A4
    void Wilson(const std::vector<double>& x,std::vector<double>& B) const;                   // A5-A8, Nprim x 3N
    // U^T (q(xa) - q(xb)), angles taken on the shortest arc (A22)
    void Difference(const std::vector<double>& xa,const std::vector<double>& xb,std::vector<double>& ds) const;
    // A11, Nvar x 3N: U^T B without rigid translations and rotations
    void Active(const std::vector<double>& x,std::vector<double>& Bs) const;
    void Projector(const std::vector<double>& x,std::vector<double>& Bt) const;               // A13, Nvar x 3N
    void Gradient(const std::vector<double>& x,const std::vector<double>& gx,std::vector<double>& gs) const;   // A16
    // A17 without the second-derivative terms K_i: Hx is 3N x 3N, Hs is Nvar x Nvar
    void Hessian(const std::vector<double>& x,const std::vector<double>& Hx,std::vector<double>& Hs) const;
    // False: a bend, or a bend inside a dihedral, is within 1 degree of 0 or 180 at x;
    // its derivative diverges: build a new Internals before Gradient, Hessian, Step.
    bool Valid(const std::vector<double>& x) const;
    // A19-A23: geometry with active coordinates x0 + scale*ds; max_rms>0 shrinks it
    // (A23), halved if not converged; scale is the total.  False: no step, x is x0.
    bool Step(const std::vector<double>& x0,const std::vector<double>& ds,double max_rms,std::vector<double>& x,double& scale) const;

  private:
    int nvar;
    void Build(const std::vector<double>& x,bool prune);
    int Prune(const std::vector<double>& x,size_t limit);
};

#endif // AGV_INTERNALS_H
