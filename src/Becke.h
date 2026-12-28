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
#ifndef AGV_BECKE_H 
#define AGV_BECKE_H

#include <cstddef>
#include <vector>

class Structure;

double BeckeCutoff3(double mu);
void CalculateBeckeWeights(const double* gx, const double* gy, const double* gz,
                           std::size_t npts,
                           const double* coord, const double* dist,
                           std::size_t natoms, std::size_t target,
                           double* w);

class Becke
{
  public:
    Becke(void);

    void BuildAtomicGrid(int,int,double*,double*,double*,double*,double=0.0);
    // escala radial (bohr) para EULER-MACLAURIN; 0 si no hay valor con fuente
    static double RadialScale(int);
    void EulerMaclaurin(double*,double*,int,double);
    void Weights(Structure*,int,double*,double*,double*,double*,int);
    double PartitionWeightAndDerivatives(Structure*,int,double,double,double,
                                         double*,double*,double*);
    //void HeteronuclearWeights(Structure*,int,double*,double*,double*,double*,int);
    void RadialQuadratures(double*,double*,int);
    void TSKGC(double*,double*,int);
    //void PrepareGrid(int);

  protected:

    double Function(double);
    int derivative_workspace_atoms;
    std::vector<double> derivative_radius;
    std::vector<double> derivative_partition_product;
    std::vector<double> derivative_radius_jacobian;
    std::vector<double> derivative_product_jacobian;
    std::vector<double> derivative_sum_jacobian;
};

#endif // AGV_BECKE_H
