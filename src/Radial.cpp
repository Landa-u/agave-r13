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
#include <math.h>
#include <string.h>

#include <iostream>

#include <Lebedev.h>
#include <Radial.h>
#include <System.h>
#include <Atom.h>
#include <Math.h>
#include <Evaluator.h>
#include <Becke.h>

using namespace std;

Radial::Radial(System *is)
{
  sys = is;
}


/*
void Radial::ApplyInvertedTridiagonal(int lwork,double *rhov, double *potential)
{
*/
/*----------------------------------------------------------------------------------
 List of variables
 step          Discrete points "size"
 nradp         Number of radial discrete points
 div	       Gauss-Jordan divider/multiplier placeholder
 ----------------------------------------------------------------------------------
 List of arrays
 rhov          Vector that contains densities
 tridiag       Matrix that contains numerical second order derivative operator
 unity	       Unity matrix that will become the inversed tridiagonal matrix
 potential     Vector that contains electrostatic potential
 ----------------------------------------------------------------------------------*/

