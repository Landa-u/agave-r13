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
// Master object for Quantum Chemistry calculations
#ifndef AGV_PBC_H
#define AGV_PBC_H

#include <vector>

#include <Vector.h>

using namespace std;

class ComplexMatrix;
class Species;
class System;

class PBC
{
  public:

    PBC(System*);

    System* sys;
    int N,NK,N1,N2,N3;
    int M,M1,M2,M3;
    double A1[3],A2[3],A3[3];
    double B1[3],B2[3],B3[3];
    vector<Vector> K;
    vector<double> BZW;
    vector<double> NBLOCH;

    double NuclearRepulsionEnergy(void);

    void FockFromCore(void);
    void Map(int*,int*,double*,const char*,const char*);
    void NewDensity(double);
    void NewMOs(void);
    void Normalize(Species*);
    void OneParticleMatrix(Species*,ComplexMatrix*,Vector,const char*);
    void Set(int,int,int,int,int,int,int,double*,double*,double*);
    void TransformMatrixBasis(ComplexMatrix*,ComplexMatrix*,ComplexMatrix*,bool,bool);
};

#endif // AGV_PBC_H
