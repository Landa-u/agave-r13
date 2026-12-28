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
#include <stdlib.h>
#include <string.h>
#include <algorithm>
#include <cstring>
#include <lapacke.h>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>

#include <ComplexMatrix.h>
#include <Matrix.h>
#include <Math.h>

using namespace std;
namespace
{

lapack_complex_double MakeLapackComplex(double real_part,double imag_part)
{
  lapack_complex_double value;
  const double components[2] = {real_part,imag_part};
  static_assert(sizeof(lapack_complex_double)==2*sizeof(double),
                "Unexpected LAPACK complex-double representation");
  ::memcpy(&value,components,sizeof(value));
  return value;
}

double LapackComplexReal(const lapack_complex_double& value)
{
    double components[2] = {0.0, 0.0};

    static_assert(
        sizeof(lapack_complex_double) == 2*sizeof(double),
        "Unexpected LAPACK complex-double representation"
    );

    ::memcpy(components, &value, sizeof(value));
    return components[0];
}

double LapackComplexImag(const lapack_complex_double& value)
{
    double components[2] = {0.0, 0.0};

    static_assert(
        sizeof(lapack_complex_double) == 2*sizeof(double),
        "Unexpected LAPACK complex-double representation"
    );

    ::memcpy(components, &value, sizeof(value));
    return components[1];
}

}

ComplexMatrix::ComplexMatrix(int n,int m)
{
  dim_row = n;
  dim_col = m;
  rvalues = new double[dim_row*dim_col];
  ivalues = new double[dim_row*dim_col];
  SetZero();
}

ComplexMatrix::ComplexMatrix(const ComplexMatrix& other)
{
  dim_row=other.dim_row;
  dim_col=other.dim_col;
  rvalues=new double[dim_row*dim_col];
  ivalues=new double[dim_row*dim_col];
  std::copy(other.rvalues,other.rvalues+dim_row*dim_col,rvalues);
  std::copy(other.ivalues,other.ivalues+dim_row*dim_col,ivalues);
}

ComplexMatrix& ComplexMatrix::operator=(const ComplexMatrix& other)
{
  if (this==&other) return *this;
  if (dim_row!=other.dim_row || dim_col!=other.dim_col)
  {
    delete[] rvalues; delete[] ivalues;
    dim_row=other.dim_row; dim_col=other.dim_col;
    rvalues=new double[dim_row*dim_col];
    ivalues=new double[dim_row*dim_col];
  }
  std::copy(other.rvalues,other.rvalues+dim_row*dim_col,rvalues);
  std::copy(other.ivalues,other.ivalues+dim_row*dim_col,ivalues);
  return *this;
}

ComplexMatrix::~ComplexMatrix()
{
  delete[] rvalues; delete[] ivalues;
  rvalues=0; ivalues=0;
}

int ComplexMatrix::NRow()
{
  return dim_row;
}
int ComplexMatrix::NCol()
{
  return dim_col;
}

void ComplexMatrix::Fill(double rval,double ival)
{
  int i,j,k;

  k = 0;
  for (i=0;i<dim_row;i++)
  {
    for (j=0;j<dim_col;j++)
    {
      rvalues[k] = rval;
      ivalues[k] = ival;
      k++;
    }
  }
}

void ComplexMatrix::SetZero() { Fill(0.0,0.0); }

/*
void ComplexMatrix::Symmetrize(void)
{
  int i,j;

  for (i=0;i<dim_row;i++)
    for (j=i+1;j<dim_col;j++)
    {
      rvalues[j*dim_col+i] = rvalues[i*dim_col+j];
      ivalues[j*dim_col+i] = ivalues[i*dim_col+j];
    }
}

*/

void ComplexMatrix::GetRowValues( int id, double *rval, double *ival )
{
  int ll = id*dim_col;
  for (int j=0;j<dim_col;j++)
  {
    rval[j] = rvalues[ll+j];
    ival[j] = ivalues[ll+j];
  }
}
void ComplexMatrix::GetColValues( int id, double *rval,double *ival )
{
  for (int j=0;j<dim_row;j++)
  {
    rval[j] = rvalues[j*dim_col+id];
    ival[j] = ivalues[j*dim_col+id];
  }
}

void ComplexMatrix::Copy(ComplexMatrix *other)
{
  int i,j,ll;
  std::vector<double> rothers(dim_col);
  std::vector<double> iothers(dim_col);

  for (i=0;i<dim_row;i++)
  {
    other->GetRowValues(i,&rothers[0],&iothers[0]);
    ll = i*dim_col;
    for (j=0;j<dim_col;j++)
    {
      rvalues[ll+j] = rothers[j];
      ivalues[ll+j] = iothers[j];
    }
  }
}

void ComplexMatrix::CopyRealMatrix(Matrix *other,bool input,bool realside)
{
  int i,j,ll;
  std::vector<double> others(dim_col);

  for (i=0;i<dim_row;i++)
  {
    other->GetRowValues(i,&others[0]);
    ll = i*dim_col;
    for (j=0;j<dim_col;j++)
    {
      if (input)
      {
	if (realside) rvalues[ll+j] = others[j];
	else ivalues[ll+j] = others[j];
      }
      else
      {
	if (realside) other->SetValue(i,j,rvalues[ll+j]);
	else other->SetValue(i,j,ivalues[ll+j]);
      }
    }
  }
}

void ComplexMatrix::MultiplyReal(Matrix *other,ComplexMatrix *res,bool right)
{
  int i,j,k;
  double sr,si;

  if (right)
  {
    if (dim_col != other->NRow() )
    {
      cout << "WARNING: Matrix dimensions are diferent" <<endl;
    }
    std::vector<double> others(dim_col);
    for (i=0;i<dim_row;i++)
    {
      for (j=0;j<other->NCol();j++)
      {
        other->GetColValues(j,&others[0]);
        sr = 0.0;
        si = 0.0;
        for (k=0;k<dim_col;k++)
        {
          sr += rvalues[i*dim_col+k]*others[k];
          si += ivalues[i*dim_col+k]*others[k];
        }
        res->SetValue(i,j,sr,si);
      }
    }
  }
  else
  {
    if (other->NCol() != dim_row )
    {
      cout << "WARNING: Matrix dimensions are diferent" <<endl;
    }
    std::vector<double> others(dim_row);
    for (i=0;i<other->NRow();i++)
    {
      other->GetRowValues(i,&others[0]);
      for (j=0;j<dim_col;j++)
      {
        sr = 0.0;
        si = 0.0;
        for (k=0;k<dim_row;k++)
        {
          sr += others[k]*rvalues[k*dim_col+j];
          si += others[k]*ivalues[k*dim_col+j];
        }
        res->SetValue(i,j,sr,si);
      }
    }
  }
}

void ComplexMatrix::GetValue( int i, int j, double *rval,double *ival)
{
  *rval = rvalues[i*dim_col+j];
  *ival = ivalues[i*dim_col+j];
}

void ComplexMatrix::SetValue( int i, int j, double rval,double ival)
{
  rvalues[i*dim_col+j] = rval;
  ivalues[i*dim_col+j] = ival;
}

void ComplexMatrix::ShiftValue(int i,int j,double rval,double ival)
{
  rvalues[i*dim_col+j] += rval;
  ivalues[i*dim_col+j] += ival;
}

void ComplexMatrix::ScaleReal(double s)
{
  int i,j,ll;

  for (i=0;i<dim_row;i++)
  {
    ll = i*dim_col;
    for (j=0;j<dim_col;j++)
    {
      rvalues[ll+j] *= s;
      ivalues[ll+j] *= s;
    }
  }
}

void ComplexMatrix::ScaleImaginary(double s)
{
  int i,j,ll;
  double hold;

  for (i=0;i<dim_row;i++)
  {
    ll = i*dim_col;
    for (j=0;j<dim_col;j++)
    {
      hold = rvalues[ll+j];
      rvalues[ll+j] = -s*ivalues[ll+j];
      ivalues[ll+j] = s*hold;
    }
  }
}

void ComplexMatrix::ShiftedAdd(ComplexMatrix *other, int llrow, int llcol)
{
  int i,j,ll;
  std::vector<double> rothers(other->NCol());
  std::vector<double> iothers(other->NCol());

  for (i=llrow;i<llrow+other->NRow();i++)
  {
    other->GetRowValues(i-llrow,&rothers[0],&iothers[0]);
    ll = i*dim_col;
    for (j=llcol;j<llcol+other->NCol();j++)
    {
      rvalues[ll+j] += rothers[j-llcol];
      ivalues[ll+j] += iothers[j-llcol];
    }
  }
}

void ComplexMatrix::PrintOut(const char* header, int w, int nd)
{

  cout << "=== "<<header<<" ==="<<endl;

  int nblk = 75/(2*w);
  int ll,ul;
  ll = 0;
  while (ll<dim_col)
  {
    ul = MIN(dim_col-1,ll+nblk-1);
    cout << "     ";
    for (int j=ll;j<=ul;j++)
      cout << setw(w) << setprecision(nd) << fixed << j;
    cout << endl;
    for (int i=0;i<dim_row;i++)
    {
      cout << setw(4) << i << " ";
      for (int j=ll;j<=ul;j++)
      {
        cout << setw(w) << setprecision(nd) << fixed << rvalues[i*dim_col+j]<<"+i(";
        cout << setw(w) << setprecision(nd) << fixed << ivalues[i*dim_col+j]<<")";
      }
      cout << endl;
    }
    cout << endl;
    ll = ul + 1;
  }
}

// res = exp(this)
void ComplexMatrix::Exponential(ComplexMatrix* res,const char* option)
{
  ComplexMatrix tmp(dim_row,dim_col);
  ComplexMatrix tmp2(dim_row,dim_col);

  PrintOut("MATRIX TO EXPONENTIATE",15,2);
  if ( strncmp(option,"taylor",6) == 0 )
  {
    res->SetZero();
    for (int i=0;i<dim_row;i++)
      res->SetValue(i,i,1.0,0.0);

    tmp.Copy(res);
    for (int k=1;k<=50;k++) // FIXME: Order of Taylor series
    {
      tmp.Multiply(this,&tmp2,true);
      tmp.Copy(&tmp2);
      tmp.ScaleReal(1.0/double(k));
      res->ShiftedAdd(&tmp,0,0);
    }
    res->PrintOut("EXPONENTIAL",15,2);
  }
  else cout << "Matrix::Exponential - Unknown option"<<endl;
}

void ComplexMatrix::Multiply(ComplexMatrix *other,ComplexMatrix *res,bool right)
{
  int i,j,k;
  double sr,si;

  if (right)
  {
    if (dim_col != other->NRow() )
    {
      cout << "WARNING: Matrix dimensions are diferent" <<endl;
    }
    std::vector<double> rothers(dim_col);
    std::vector<double> iothers(dim_col);
    for (i=0;i<dim_row;i++)
    {
      for (j=0;j<other->NCol();j++)
      {
        other->GetColValues(j,&rothers[0],&iothers[0]);
        sr = 0.0;
        si = 0.0;
        for (k=0;k<dim_col;k++)
        {
          sr += rvalues[i*dim_col+k]*rothers[k]-
                ivalues[i*dim_col+k]*iothers[k];
          si += ivalues[i*dim_col+k]*rothers[k]+
                rvalues[i*dim_col+k]*iothers[k];
        }
        res->SetValue(i,j,sr,si);
      }
    }
  }
  else
  {
    if (other->NCol() != dim_row )
    {
      cout << "WARNING: Matrix dimensions are diferent" <<endl;
    }
    std::vector<double> rothers(dim_row);
    std::vector<double> iothers(dim_row);
    for (i=0;i<other->NRow();i++)
    {
      other->GetRowValues(i,&rothers[0],&iothers[0]);
      for (j=0;j<dim_col;j++)
      {
        sr = 0.0;
        si = 0.0;
        for (k=0;k<dim_row;k++)
        {
          sr += rothers[k]*rvalues[k*dim_col+j]-
                iothers[k]*ivalues[k*dim_col+j];
          si += rothers[k]*ivalues[k*dim_col+j]+
                iothers[k]*rvalues[k*dim_col+j];
        }
        res->SetValue(i,j,sr,si);
      }
    }
  }
}

void ComplexMatrix::Conjugate()
{
  int i,j,ll;

  for (i=0;i<dim_row;i++)
  {
    ll = i*dim_col;
    for (j=0;j<dim_col;j++)
    {
      ivalues[ll+j] = -ivalues[ll+j];
    }
  }
}

void ComplexMatrix::Diagonalize(double* reig,double *ieig)
{
  if (dim_row != dim_col)
  {
    cerr << "ComplexMatrix::Diagonalize requires a square matrix" << endl;
    exit(EXIT_FAILURE);
  }

  const lapack_int n = dim_row;
  const lapack_int lda = n;
  const lapack_int ldvr = n;
  std::vector<lapack_complex_double> a(n*n);
  std::vector<lapack_complex_double> vr(n*n);
  std::vector<lapack_complex_double> eig(n);

  // Agave stores matrices row-major.  LAPACKE is called in column-major
  // mode, so copy explicitly instead of relying on an implicit transpose.
  for (lapack_int i=0;i<n;i++)
    for (lapack_int j=0;j<n;j++)
      a[j*n+i] = MakeLapackComplex(rvalues[i*dim_col+j],
                                      ivalues[i*dim_col+j]);

  const lapack_int info = LAPACKE_zgeev(LAPACK_COL_MAJOR,'N','V',n,
                                        &a[0],lda,&eig[0],0,1,
                                        &vr[0],ldvr);
  if (info != 0)
  {
    cerr << "ComplexMatrix::Diagonalize failed, LAPACK info=" << info << endl;
    exit(EXIT_FAILURE);
  }

  for (lapack_int i=0;i<n;i++)
  {
    reig[i] = LapackComplexReal(eig[i]);
    ieig[i] = LapackComplexImag(eig[i]);
  }

  // Store the right eigenvectors as columns in Agave's row-major layout.
  for (lapack_int i=0;i<n;i++)
    for (lapack_int j=0;j<n;j++)
    {
      const lapack_complex_double value = vr[i+j*n];
      rvalues[i*dim_col+j] = LapackComplexReal(value);
      ivalues[i*dim_col+j] = LapackComplexImag(value);
    }
}

// Get negative power using singular value decomposition
void ComplexMatrix::SVDPower(double *reig,double *ieig,double x,double tol)
{
  int i,j;
  double ival,rval,w;

  ComplexMatrix tmp(dim_row,dim_col);
  tmp.Copy(this);

  tmp.Diagonalize(reig,ieig);

  for (i=0;i<dim_col;i++)
  {
    if (reig[i]<=tol)
    {
      reig[i] = 0.0;
      for (j=0;j<dim_row;j++)
        tmp.SetValue(j,i,0.0,0.0);
    }
    else
    {
      w = pow(sqrt(reig[i]),ABS(x));
      if (x<0) w = 1.0/w;
      for (j=0;j<dim_row;j++)
      {
        tmp.GetValue(j,i,&rval,&ival);
	rval *= w;
	ival *= w;
        tmp.SetValue(j,i,rval,ival);
      }
    }
  }
  ComplexMatrix tmp2(dim_row,dim_col);
  tmp2.Copy(&tmp);
  tmp2.Transpose();
  tmp.Multiply(&tmp2,this,true);
}

void ComplexMatrix::Transpose(void)
{
  int i,j;
  int dim_row_h,dim_col_h;
  double *rh,*ih;

  dim_row_h = dim_col;
  dim_col_h = dim_row;
  rh = new double[dim_col_h*dim_row_h];
  ih = new double[dim_col_h*dim_row_h];

  for (i=0;i<dim_row;i++)
    for (j=0;j<dim_col;j++)
    {
      rh[j*dim_col_h+i] = rvalues[i*dim_col+j];
      ih[j*dim_col_h+i] = ivalues[i*dim_col+j];
    }

  dim_row = dim_row_h;
  dim_col = dim_col_h;
  for (i=0;i<dim_row;i++)
    for (j=0;j<dim_col;j++)
    {
      rvalues[i*dim_col+j] = rh[i*dim_col+j];
      ivalues[i*dim_col+j] = ih[i*dim_col+j];
    }

  delete[] rh;
  delete[] ih;
}
