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
#ifndef AGV_VIBRATIONS_H
#define AGV_VIBRATIONS_H

#include <string>
#include <vector>

// analisis armonico del Hessiano (Eh/bohr^2, 3N x 3N por filas):
// proyecta traslaciones y rotaciones; con atomos fijos, solo el bloque libre
class Vibrations
{
  public:
    Vibrations() {}

    // dmu: 3N x 3 dipole derivatives (a.u.); fills intensity (km/mol)
    // z: atomic numbers; x: bohr, atom-major; fixed: 0-based atoms
    bool Compute(const std::vector<int>& z,const std::vector<double>& x,const std::vector<double>& h,
                 const std::vector<int>& fixed=std::vector<int>(),const std::vector<double>* dmu=0,
                 const std::vector<double>* dalpha=0);   // 3N x 9, fills raman
    bool Write(const char* frequencies,const char* modes) const;
    // Lorentzian IR spectrum (area = sum of intensities): w in cm-1, a in km/mol per cm-1; imaginary modes are left out
    void Spectrum(double fwhm,double wmin,double wmax,int n,std::vector<double>& w,std::vector<double>& a) const;
    bool WriteSpectrum(const char* file,double fwhm=20.0) const;

    int ntr=0;                        // projected translations and rotations
    std::vector<double> frequency;    // cm-1, ascending, imaginary as negative
    std::vector<double> projected;    // every eigenvalue of the projected mass-weighted Hessian
    std::vector<double> mode;         // Cartesian displacements, unit norm, row k = mode k
    std::vector<double> intensity;    // km/mol, one per frequency; empty without dmu
    std::vector<double> raman;        // activity 45a'^2+7g'^2, A^4/amu
    std::vector<double> depol_p,depol_u;  // depolarization: polarized, natural light
    std::vector<double> mass;         // amu, one per atom
    double zpe=0.0;                   // Eh, real modes only
    int nimaginary=0;
    double tr_residual=0.0;           // max |Hmw v| over the projected vectors, Eh/(bohr^2 amu)
    std::string failure;
};

#endif // AGV_VIBRATIONS_H
