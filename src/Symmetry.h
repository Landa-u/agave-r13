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
#ifndef AGV_SYMMETRY_H
#define AGV_SYMMETRY_H

#include <vector>

using namespace std;

class Basis;
class Structure;
class System;
class Matrix;
class Vector;
class LOLOI;

class Symmetry
{
  public:

    Symmetry(System*);

    System* sys;
    Structure* mol;
    char point_group[MAXSTR];   // Molecular point group

    void BuildSALCs(Basis*,Matrix*,Matrix*);
    void PointGroup(void);

  protected:

    // Internal parameters
    //rfm static const int SYMMAXGEN = 5; 
    double SYMDOT;   // Tolerance on dot products.
    double SYMTOL;   // Another tolerance.
    double SYMPHI;   // Magic number.
    double SYMGEO;   // Geometry tolerance.

    double ival[3];
    int number_of_classes;
    vector<char*> genname;
    vector<char*> mulliken;
    vector<int> llclas;
    vector<int> llirrep;
    vector<Vector*> gen;
    LOLOI *grp;
    Vector *ivx,*ivy,*ivz;
    Matrix *distanceMatrix;
    Matrix *inerce_matrix;

    void AddGenerator(const char*,Vector* );
    void CCM(Matrix*,Matrix*,int);
    void Classes(const char*,vector<Matrix*>,vector<char*>,int);
    void GASE( void );
    void InerceMatrix( void );
    void Euler( Vector*, Vector* );
    void GetMatrix3DName(Matrix*,char*);
    void GroupOrder(const char*,int*);
    void Matrix3D(const char*,Vector*,Matrix*);
    void Mulliken(vector<char*>,Matrix*);
    void Reducible3D(vector<Matrix*>,vector<char*>,int);
    void ReducibleAO(Basis*,Matrix*,Matrix*);

    bool HasC2( Vector*, bool );
    bool HasC3( Vector*, bool );
    bool HasC4( Vector*, bool );
    bool HasC5( Vector* );
    bool HasI( void );
    bool HasSigmaH( Vector* );
    bool HasSigmaV( Vector*, bool );
    bool HasSN(Vector*,int);
    bool PrepareCAxis(int,Vector*,Vector*,Vector*,bool);
    bool SigmaIsV(Vector*,Vector*,bool);

    int Match( int, Vector );
    int NofC( Vector* );
    
    /*
C     NIRREP  : Number of irreducible representations.
C     NAIRREP : Number of auxiliary irreducible representations.
      INTEGER SYMMAXCLAS,SYMMAXGEN
      PARAMETER (SYMMAXCLAS = 15,
      CHARACTER*(5) MLKIRREP(SYMMAXCLAS)
      CHARACTER*(5) MLKAIRREP(SYMMAXCLAS)
      COMMON /GDLSYMC/ MLKIRREP,MLKAIRREP
      INTEGER NCLAS,NIRREP,NAIRREP
      INTEGER LLCLAS(SYMMAXCLAS),LLIRREP(SYMMAXCLAS),
     $        LLAIRREP(SYMMAXCLAS)
      COMMON /GDLSYMI/ NIRREP,NAIRREP,LLCLAS,LLIRREP,LLAIRREP
      REAL IRREPVEC(SYMMAXCLAS,SYMMAXCLAS)
      REAL AIRREPVEC(SYMMAXCLAS,SYMMAXCLAS)
      COMMON /GDLSYMR/ IRREPVEC,AIRREPVEC
*/

};

#endif // AGV_SYMMETRY_H
