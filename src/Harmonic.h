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
#ifndef AGV_HARMONIC_H
#define AGV_HARMONIC_H

#define SHP(l,m) ((l)*((l) + 1) + (m))

class Harmonic
{
  public: 
    Harmonic(void);

    double **ctostm; //Cartesian TO Spherical Transformation Matrices.
    double **stoctm; //Spherical TO Cartesian Transformation Matrices.
    double **ptostm; //Polynom TO Spherical harmonics Transformation Matrices.

    void CartesianToSphericalCoefficients(int,double**);
    void SphericalToCartesian(int,double**);
    void SphericalToPolynomial(int,int,int,double**);
    void RSH(int,double,double,double*);
    double SSXYZ(int,int,int,int,int,int,int);
    double SSS(int,int,int,int,int,int);
};

#endif // AGV_HARMONIC_H
