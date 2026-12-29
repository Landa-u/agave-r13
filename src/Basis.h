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

#ifndef AGV_BASIS_H
#define AGV_BASIS_H

#include <vector>
#include <string>

using namespace std;

class Integrator;
class Matrix;
class Set;
class Structure;

class Basis
{
  public:

    Basis(Structure*);
    ~Basis();
    void Clear(void);

    Structure *mol;
    vector<Set*> set;           // One-center basis set
    int nco;
    // Coordinates remain mol->atom[i], including empty Sets.
    std::string proton_template_hash;
    std::string nuclear_basis_hash;
    bool spherical_primary;
    bool ReadProtonTemplate(const char*,const char*,bool,std::string&);
    bool ReadProtonDZVP(const char*,std::string&);
    bool ReadNuclearBasis(const char*,const std::vector<int>&,std::string&);

    size_t NumberOfShells(void);
    void GenerateAuxiliary(Basis*,Integrator*);
    void AppendNuclearAuxiliary(Basis*,Integrator*);
    int CartesianCount(void);
    // (nao x m) -> (ncart x m) con T^t; back: (ncart x m) -> (nao x m) con T
    void CartesianTransform(Matrix*,Matrix*,bool back=false);
    void PrintOut(void);
    void ReadFile(const char*,const char*,int);
    void WriteFile(const char*);
    void LoadFromLibrary(const char*,const char*,int);
    void ReadLibrary(const char*,const char*,int);
    double SmallestExponent(void) const;
    int LMax(void);
    //int NumberOfSphericalOrbitals(void);
};

// biblioteca de bases de positron del proyecto; vacia si no se encuentra
std::string AgavePositronBasisPath();
std::string AgavePackagedBasisPath();   // data/BASIS del paquete

#endif // AGV_BASIS_H
