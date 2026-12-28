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
#ifndef AGV_SPINCSF_H
#define AGV_SPINCSF_H

#include <string>
#include <vector>

// Determinants and spin eigenfunctions of one (Nalpha,Nbeta) sector of
// norb active spatial orbitals.
//
// Conventions (single source, used by every caller):
// - bit p of alpha/beta is spatial orbital p (0-based);
// - spin-orbital index: alpha p -> p, beta p -> norb+p;
// - |D> = prod_{i ascending spin-orbital index} a+_i |vac>, i.e. all alpha
//   creators (ascending orbital) to the left of all beta creators;
// - canonical order: ascending alpha string, then ascending beta string;
// - spin values are stored doubled (two_s = 2S, two_ms = 2Ms).
struct SpinDeterminant
{
  unsigned alpha;
  unsigned beta;
};

// One CSF: an S^2 eigenvector inside one spatial configuration
// (fixed doubly/singly occupied orbitals) of a fixed (Nalpha,Nbeta) block.
struct SpinFunction
{
  int two_s;
  double s2;                   // eigenvalue of S^2
  unsigned doubly, singly;     // spatial configuration masks
  std::vector<size_t> det;     // indices into the sector determinants
  std::vector<double> coef;    // coefficient of each det[i]
};

namespace SpinCSF
{
  const int MaxOrbitals=16;

  std::vector<SpinDeterminant> Determinants(int norb,int nalpha,int nbeta);
  // Applies a+ (create=true) or a to spin-orbital (orb,spin: 0 alpha, 1 beta).
  // Returns the fermionic sign, or 0 when the result vanishes.
  int Apply(bool create,int orb,int spin,SpinDeterminant& d);
  // Dense row-major S^2 matrix over dets, built as Sz^2+Sz+S-S+.
  std::vector<double> S2Matrix(const std::vector<SpinDeterminant>& dets,int norb);
  double MaxAsymmetry(const std::vector<double>& m,size_t n);
  // Diagonalizes S^2 configuration by configuration and classifies each root.
  // Fails if a root deviates from S(S+1) by more than tol.
  bool Build(int norb,int nalpha,int nbeta,double tol,
             std::vector<SpinDeterminant>& dets,
             std::vector<SpinFunction>& csfs,std::string& error);
  bool HasMultiplet(const std::vector<SpinFunction>& csfs,int two_s);
  std::string MultipletName(int two_s);   // SINGLET, DOUBLET, ...
  int MultipletFromName(const std::string& name);   // -1 if unknown
  char MultipletLetter(int two_s);        // S, D, T, Q, or 0 above quartet
}

#endif // AGV_SPINCSF_H
