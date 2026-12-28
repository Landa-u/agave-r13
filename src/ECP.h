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
#ifndef AGV_ECP_H
#define AGV_ECP_H

#include <vector>

#include <CFP.h>
#include <Matrix.h>
#include <Vector.h>

using namespace std;

class Species;

class ECP : CFP
{
  public:
    ECP(Species*);
 
    void BuildMatrix(Matrix*);

  protected:

    vector<Matrix> angint;
    vector<Matrix> bastab;
    vector<Matrix> slaa;
    vector<Matrix> slab;
    vector<Matrix> rint;

    void Angular(int);
    void GeometryDependent(int,int,Vector,double*,vector<Matrix>); 
    void TabulateRadialPotential(double**);
    void TabulateBasis(int,bool);
    void Block(Shell*,Shell*,Matrix,Matrix,double**,double**,int,int);
    void SemilocalOneCenter(int,int,int,double**);
    bool SemilocalRadial(int,int,int,Matrix,Matrix,double**);
    bool RadialQuadrature(double*,double*,double*,int,double*);
    void SemilocalOverPrimitives(Shell*,Shell*,int,int,int); 
    double SemilocalPotential(double,int);
};

#endif // AGV_ECP_H
