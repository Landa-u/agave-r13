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
// Particle interaction integrals
#ifndef AGV_PII_H 
#define AGV_PII_H

#include <Parameter.h>
#include <Matrix.h>

class Basis;
class Matrix;
class Species;
class System;
//class File;
class Integrator;

class PII 
{
  public:
    PII(System*);

    System* sys;
    //bool use_ri;
    //File *MOERI3File[MAXNSPIN];

    //void Setup(bool);
    void GetII(int,int,int,int,Matrix&);
    void EvaluateMOERI3(int,Basis*,Basis*,Matrix*,Matrix&);
    void EvaluateERI4Batch(Species*,Species*,size_t,size_t,int,int,Matrix&);

  protected:
    //Integrator *gi;

    //void SaveMOERI3OnDisk(void);
    //void EvaluateERI4BatchRI(int,int,int,int,Matrix);
};

#endif // AGV_PII_H
