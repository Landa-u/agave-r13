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
#ifndef AGV_COMPLEXMATRIX_H
#define AGV_COMPLEXMATRIX_H

class Matrix;

class ComplexMatrix
{
  public:
    ComplexMatrix(int,int);
    ComplexMatrix(const ComplexMatrix&);
    ComplexMatrix& operator=(const ComplexMatrix&);
    ~ComplexMatrix();

    double *rvalues;
    double *ivalues;

    int NCol(void);
    int NRow(void);

    void Conjugate(void);
    void Copy(ComplexMatrix*);
    void CopyRealMatrix(Matrix*,bool,bool);
    void Diagonalize(double*,double*);
    void Exponential(ComplexMatrix*,const char*);
    void Fill(double,double);
    void GetValue(int,int,double*,double*);
    void GetColValues(int,double*,double*);
    void GetRowValues(int,double*,double*);
    void Multiply(ComplexMatrix*,ComplexMatrix*,bool);
    void MultiplyReal(Matrix*,ComplexMatrix*,bool);
    void PrintOut(const char*,int,int);
    void ScaleReal(double);
    void ScaleImaginary(double);
    void SetValue(int,int,double,double);
    void SetZero(void);
    void ShiftedAdd(ComplexMatrix*,int,int);
    void ShiftValue(int,int,double,double );
    void SVDPower(double*,double*,double,double);
    void Transpose(void);

  protected:

    int dim_col;
    int dim_row;
};

#endif // AGV_COMPLEXMATRIX_H
