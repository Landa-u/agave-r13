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
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>
#include <lapacke.h>

#include <iostream>
#include <iomanip>
#include <fstream>

#include <Matrix.h>
#include <Math.h>

using namespace std;

Matrix::Matrix(int n,int m)
{
  dim_row = n;
  dim_col = m;
  values = new double[dim_row*dim_col];
  SetZero();
}

Matrix::Matrix(const Matrix& other)
{
  dim_row = other.dim_row;
  dim_col = other.dim_col;
  values = new double[dim_row*dim_col];
  std::copy(other.values,other.values+dim_row*dim_col,values);
}

Matrix& Matrix::operator=(const Matrix& other)
{
  if (this==&other) return *this;
  if (dim_row!=other.dim_row || dim_col!=other.dim_col)
  {
    delete[] values;
    dim_row=other.dim_row;
    dim_col=other.dim_col;
    values=new double[dim_row*dim_col];
  }
  std::copy(other.values,other.values+dim_row*dim_col,values);
  return *this;
}

Matrix::~Matrix()
{
  delete[] values;
  values=0;
}

double & Matrix::operator () ( int i, int j )
{
  return values[i*dim_col+j];
}

double Matrix::operator () ( int i, int j ) const
{
  return values[i*dim_col+j];
}

void Matrix::operator += ( const Matrix& other )
{
  int i,j,k;

  k = 0;
  for (i=0;i<dim_row;i++)
  {
    for (j=0;j<dim_col;j++)
    {
      values[k] += other(i,j);
      k++;
    }
  }
}


void Matrix::Print(const char* filename, const char* header, int w, int nd)
{

  ofstream f(filename,ios::app);
  f << "=== "<<header<<" ==="<<endl;

  int nblk = 75/w;
  int ll,ul;
  ll = 0;
  while (ll<dim_col)
  {
    ul = MIN(dim_col-1,ll+nblk-1);
    f << "     ";
    for (int j=ll;j<=ul;j++)
      f << setw(w) << setprecision(nd) << fixed << j;
    f << endl;
    for (int i=0;i<dim_row;i++)
    {
      f << setw(4) << i << " ";
      for (int j=ll;j<=ul;j++)
        f << setw(w) << setprecision(nd) << fixed << values[i*dim_col+j];
      f << endl;
    }
    f << endl;
    ll = ul + 1;
  }
  f.close();
}
void Matrix::PrintOut(const char* header, int w, int nd)
{

  cout << "=== "<<header<<" ==="<<endl;

  int nblk = 75/w;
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
        cout << setw(w) << setprecision(nd) << fixed << values[i*dim_col+j];
      cout << endl;
    }
    cout << endl;
    ll = ul + 1;
  }
}

// Note: Eigenvectors are stored as rows to facilitate C handling
void Matrix::Diagonalize(double* eig)
{
  lapack_int info;

  info = LAPACKE_dsyev(LAPACK_COL_MAJOR,'V','U',dim_row,values,dim_col,eig);
  if (info>0) exit(EXIT_FAILURE);

  Transpose();
}

namespace {

Matrix InverseEVD(Matrix a, double threshold)
{
  const int n = a.NRow();
  std::vector<double> eig(n);
  a.Diagonalize(&eig[0]);

  for (int i = 0; i < n; ++i)
  {
    if (eig[i] <= threshold)
    {
      for (int j = 0; j < n; ++j)
        a(j, i) = 0.0;
    }
    else
    {
      const double w = 1.0 / std::sqrt(eig[i]);   // a*a^T = sum v v^T / eig: G^-1, no G^-2
      for (int j = 0; j < n; ++j)
        a(j, i) *= w;
    }
  }

  Matrix at(a);
  at.Transpose();
  Matrix result(n, n);
  a.Multiply(&at, &result, true);
  return result;
}

Matrix InverseSVD(Matrix a, double threshold)
{
  std::vector<double> eig(a.NRow());
  a.SVDPower(&eig[0], -1.0, threshold);   // SVDPower(x) da A^x
  return a;
}

Matrix InverseCholesky(const Matrix& original, double threshold)
{
  Matrix a(original);
  const lapack_int n = a.NRow();
  lapack_int info = LAPACKE_dpotrf(LAPACK_ROW_MAJOR, 'U', n, a.values, n);
  if (info != 0)
  {
    cerr << "WARNING: Cholesky failed (info=" << info
         << "), falling back to EVD" << endl;
    return InverseEVD(Matrix(original), threshold);
  }

  info = LAPACKE_dpotri(LAPACK_ROW_MAJOR, 'U', n, a.values, n);
  if (info != 0)
  {
    cerr << "WARNING: Cholesky inverse failed (info=" << info
         << "), falling back to EVD" << endl;
    return InverseEVD(Matrix(original), threshold);
  }
  a.Symmetrize();
  return a;
}

Matrix InverseLU(Matrix a)
{
  const lapack_int n = a.NRow();
  std::vector<lapack_int> ipiv(n);
  lapack_int info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, n, n, a.values, n, &ipiv[0]);
  if (info != 0)
  {
    throw std::runtime_error("Matrix::Inverse LU failed, singular pivot "+std::to_string(info));   // exit() cerraba la GUI
  }
  info = LAPACKE_dgetri(LAPACK_ROW_MAJOR, n, a.values, n, &ipiv[0]);
  if (info != 0)
  {
    throw std::runtime_error("Matrix::Inverse LU triangular inverse failed, info="+std::to_string(info));
  }
  return a;
}

Matrix InverseQR(Matrix a)
{
  const lapack_int n = a.NRow();
  Matrix x(n, n);
  x.SetZero();
  for (int i = 0; i < n; ++i)
    x(i, i) = 1.0;

  const lapack_int info = LAPACKE_dgels(LAPACK_ROW_MAJOR, 'N', n, n, n,
                                        a.values, n, x.values, n);
  if (info != 0)
  {
    cerr << "Matrix::Inverse QR failed, info=" << info << endl;
    exit(EXIT_FAILURE);
  }
  return x;
}

Matrix SolveEVD(Matrix a, Matrix b, double threshold)
{
  const int n = a.NRow();
  const int nrhs = b.NCol();
  std::vector<double> eig(n);
  a.Diagonalize(&eig[0]);

  Matrix at(a);
  at.Transpose();
  Matrix y(n, nrhs);
  at.Multiply(&b, &y, true);

  for (int i = 0; i < n; ++i)
  {
    const double s = (eig[i] > threshold) ? 1.0 / eig[i] : 0.0;
    for (int j = 0; j < nrhs; ++j)
      y(i, j) *= s;
  }

  Matrix x(n, nrhs);
  a.Multiply(&y, &x, true);
  return x;
}

Matrix SolveCholesky(const Matrix& original, const Matrix& rhs, double threshold)
{
  Matrix a(original);
  Matrix b(rhs);
  const lapack_int n = a.NRow();
  const lapack_int nrhs = b.NCol();
  const lapack_int info = LAPACKE_dposv(LAPACK_ROW_MAJOR, 'U', n, nrhs,
                                        a.values, n, b.values, nrhs);
  if (info != 0)
  {
    cerr << "WARNING: Cholesky Solve failed (info=" << info
         << "), falling back to EVD" << endl;
    return SolveEVD(Matrix(original), Matrix(rhs), threshold);
  }
  return b;
}

Matrix SolveLU(Matrix a, Matrix b)
{
  const lapack_int n = a.NRow();
  const lapack_int nrhs = b.NCol();
  std::vector<lapack_int> ipiv(n);
  const lapack_int info = LAPACKE_dgesv(LAPACK_ROW_MAJOR, n, nrhs,
                                        a.values, n, &ipiv[0], b.values, nrhs);
  if (info != 0)
  {
    throw std::runtime_error("Matrix::Solve LU failed, info="+std::to_string(info));
  }
  return b;
}

Matrix SolveQR(Matrix a, Matrix b)
{
  const lapack_int n = a.NRow();
  const lapack_int nrhs = b.NCol();
  const lapack_int info = LAPACKE_dgels(LAPACK_ROW_MAJOR, 'N', n, n, nrhs,
                                        a.values, n, b.values, nrhs);
  if (info != 0)
  {
    cerr << "Matrix::Solve QR failed, info=" << info << endl;
    exit(EXIT_FAILURE);
  }
  return b;
}

} // namespace

Matrix Matrix::Inverse(InversionSolver solver, double threshold) const
{
  if (dim_row != dim_col)
  {
    cerr << "Matrix::Inverse requires a square matrix" << endl;
    exit(EXIT_FAILURE);
  }

  switch (solver)
  {
    case InversionSolver::Cholesky:
      return InverseCholesky(*this, threshold);
    case InversionSolver::EVD:
      return InverseEVD(Matrix(*this), threshold);
    case InversionSolver::SVD:
      return InverseSVD(Matrix(*this), threshold);
    case InversionSolver::LU:
      return InverseLU(Matrix(*this));
    case InversionSolver::QR:
      return InverseQR(Matrix(*this));
  }
  cerr << "Matrix::Inverse: unknown solver" << endl;
  exit(EXIT_FAILURE);
}

Matrix Matrix::Solve(const Matrix& B, InversionSolver solver) const
{
  if (dim_row != dim_col)
  {
    cerr << "Matrix::Solve requires a square matrix" << endl;
    exit(EXIT_FAILURE);
  }
  if (B.dim_row != dim_row)
  {
    cerr << "Matrix::Solve: incompatible RHS dimensions" << endl;
    exit(EXIT_FAILURE);
  }

  const double threshold = 1e-12;
  switch (solver)
  {
    case InversionSolver::Cholesky:
      return SolveCholesky(*this, B, threshold);
    case InversionSolver::EVD:
      return SolveEVD(Matrix(*this), Matrix(B), threshold);
    case InversionSolver::SVD:
      // Current SVD path is spectral (SVDPower/Diagonalize); same solve as EVD.
      return SolveEVD(Matrix(*this), Matrix(B), threshold);
    case InversionSolver::LU:
      return SolveLU(Matrix(*this), Matrix(B));
    case InversionSolver::QR:
      return SolveQR(Matrix(*this), Matrix(B));
  }
  cerr << "Matrix::Solve: unknown solver" << endl;
  exit(EXIT_FAILURE);
}

int Matrix::NRow()
{
  return dim_row;
}
int Matrix::NCol()
{
  return dim_col;
}

void Matrix::GetRowValues( int id, double *val )
{
  int ll = id*dim_col;
  for (int j=0;j<dim_col;j++)
    val[j] = values[ll+j];
}
void Matrix::GetColValues( int id, double *val )
{
  for (int j=0;j<dim_row;j++)
    val[j] = values[j*dim_col+id];
}

void Matrix::SetValue( int i, int j, double val)
{
  values[i*dim_col+j] = val;
}

void Matrix::ShiftValue( int i, int j, double val)
{
  values[i*dim_col+j] += val;
}

// Notice that transposition switches dimensionality
// Roberto Flores-Moreno, Ago 2015
void Matrix::Transpose(void)
{
  int i,j;
  int dim_row_h,dim_col_h;
  double *h;

  dim_row_h = dim_col;
  dim_col_h = dim_row;
  h = new double[dim_col_h*dim_row_h];

  for (i=0;i<dim_row;i++)
    for (j=0;j<dim_col;j++)
      h[j*dim_col_h+i] = values[i*dim_col+j];

  dim_row = dim_row_h;
  dim_col = dim_col_h;
  for (i=0;i<dim_row;i++)
    for (j=0;j<dim_col;j++)
      values[i*dim_col+j] = h[i*dim_col+j];

  delete[] h;
}

void Matrix::Multiply(Matrix *other,Matrix *res,bool right)
{
  int i,j,k;
  double s;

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
        s = 0.0;
        for (k=0;k<dim_col;k++)
        {
          s += values[i*dim_col+k]*others[k];
        }
        res->SetValue(i,j,s);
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
        s = 0.0;
        for (k=0;k<dim_row;k++)
        {
          s += others[k]*values[k*dim_col+j];
        }
        res->SetValue(i,j,s);
      }
    }
  }
}

void Matrix::Fill(double val)
{
  int i,j,k;

  k = 0;
  for (i=0;i<dim_row;i++)
  {
    for (j=0;j<dim_col;j++)
    {
      values[k] = val;
      k++;
    }
  }
}
void Matrix::FillRange(double val,int llrow,int llcol,int ulrow,int ulcol)
{
  int i,j,k;

  k = 0;
  for (i=0;i<dim_row;i++)
  {
    for (j=0;j<dim_col;j++)
    {
      if ((i>=llrow)&&(i<=ulrow)&&(j>=llcol)&&(j<=ulcol))
        values[k] = val;
      k++;
    }
  }
}

void Matrix::SetZero() { Fill(0.0); }

void Matrix::Symmetrize(void)
{
  int i,j;

  for (i=0;i<dim_row;i++)
    for (j=i+1;j<dim_col;j++)
      values[j*dim_col+i] = values[i*dim_col+j];
}

double Matrix::QTrace(Matrix *other)
{
  int i,j,ll;
  double t;
  std::vector<double> others(dim_col);

  if ((other->NRow()!=dim_row)||(other->NCol()!=dim_col))
  {
    cout << "Attemp to trace matrices of different dimensions "<<endl;
    exit(EXIT_FAILURE);
  }

  t = 0.0;
  for (i=0;i<dim_row;i++)
  {
    other->GetRowValues(i,&others[0]);
    ll = i*dim_col;
    for (j=0;j<dim_col;j++)
    {
      t += others[j]*values[ll+j];
    }
  }
  return t;
}

void Matrix::Copy(Matrix *other)
{
  int i,j,ll;
  std::vector<double> others(dim_col);

  for (i=0;i<dim_row;i++)
  {
    other->GetRowValues(i,&others[0]);
    ll = i*dim_col;
    for (j=0;j<dim_col;j++)
    {
      values[ll+j] = others[j];
    }
  }
}

void Matrix::Copy(double **other)
{
  int i,j,ll;

  for (i=0;i<dim_row;i++)
  {
    ll = i*dim_col;
    for (j=0;j<dim_col;j++)
    {
      values[ll+j] = other[i][j];
    }
  }
}

// Get negative power using singular value decomposition
void Matrix::SVDPower(double *eig,double x,double tol)
{
  int i,j;
  double w;

  Matrix tmp(dim_row,dim_col);
  tmp.Copy(this);

  tmp.Diagonalize(eig);

  for (i=0;i<dim_col;i++)
  {
    if (eig[i]<=tol)
    {
      eig[i] = 0.0;
      for (j=0;j<dim_row;j++)
        tmp(j,i) = 0.0;
    }
    else
    {
      w = pow(sqrt(eig[i]),ABS(x));
      if (x<0) w = 1.0/w;
      for (j=0;j<dim_row;j++)
        tmp(j,i) *= w;
    }
  }
  Matrix tmp2(dim_row,dim_col);
  tmp2.Copy(&tmp);
  tmp2.Transpose();
  tmp.Multiply(&tmp2,this,true);
}

void Matrix::VectorMultiply(double *in,double *out)
{
  int i,ii,k;
  double s;

  for (i=0;i<dim_row;i++)
  {
    ii = i*dim_col;
    s = 0.0;
    for (k=0;k<dim_col;k++)
      s += values[ii+k]*in[k];
    out[i] = s;
  }
}

void Matrix::Add(Matrix *other)
{
  int i,j,ll;
  std::vector<double> others(other->NCol());

  for (i=0;i<other->NRow();i++)
  {
    other->GetRowValues(i,&others[0]);
    ll = i*dim_col;
    for (j=0;j<other->NCol();j++)
    {
      values[ll+j] += others[j];
    }
  }
}

void Matrix::ExtractFrom(Matrix *other, int llrow, int llcol)
{
  int i,j,k,ll,llo;

  int odc = other->NCol();

  std::vector<double> others(odc);

  k = 0;
  for (i=0;i<dim_row;i++)
  {
    other->GetRowValues(i+llrow,&others[0]);
    for (j=0;j<dim_col;j++)
    {
      values[k] = others[j+llcol];
      k++;
    }
  }
}
void Matrix::InsertTo(Matrix *other, int llrow, int llcol)
{
  int i,j,k,ll,llo;

  int odc = other->NCol();

  std::vector<double> others(odc);

  k = 0;
  for (i=0;i<dim_row;i++)
  {
    other->GetRowValues(i+llrow,&others[0]);
    for (j=0;j<dim_col;j++)
    {
      other->SetValue(i+llrow,j+llcol,values[k]);
      k++;
    }
  }
}


void Matrix::Scale(double s)
{
  int i,j,ll;

  for (i=0;i<dim_row;i++)
  {
    ll = i*dim_col;
    for (j=0;j<dim_col;j++)
    {
      values[ll+j] *= s;
    }
  }
}


double Matrix::Trace()
{
  int i;
  double t;

  t = 0.0;
  for (i=0;i<dim_row;i++)
    t += values[i*dim_col+i];
  return t;
}

double Matrix::Sum()
{
  int i,j,ll;
  double suma;

  suma = 0.0;
  for (i=0;i<dim_row;i++)
  {
    ll = i*dim_col;
    for (j=0;j<dim_col;j++)
    {
      suma += values[ll+j];
    }
  }
  return suma;
}

double Matrix::AbsoluteSum()
{
  int i,j,ll;
  double suma;

  suma = 0.0;
  for (i=0;i<dim_row;i++)
  {
    ll = i*dim_col;
    for (j=0;j<dim_col;j++)
    {
      suma += ABS(values[ll+j]);
    }
  }
  return suma;
}

double Matrix::MaxAbs()
{
  double value=0.0;
  for (int i=0;i<dim_row*dim_col;i++) value=std::max(value,std::fabs(values[i]));
  return value;
}

double Matrix::MaxAsymmetry()
{
  if (dim_row!=dim_col) return 1.0e100;
  double value=0.0;
  for (int i=0;i<dim_row;i++)
    for (int j=i+1;j<dim_col;j++)
      value=std::max(value,std::fabs(values[i*dim_col+j]-values[j*dim_col+i]));
  return value;
}

bool Matrix::IsFinite()
{
  for (int i=0;i<dim_row*dim_col;i++)
    if (!std::isfinite(values[i])) return false;
  return true;
}

void Matrix::ShiftedAdd(Matrix *other, int llrow, int llcol)
{
  int i,j,ll;
  std::vector<double> others(other->NCol());

  for (i=llrow;i<llrow+other->NRow();i++)
  {
    other->GetRowValues(i-llrow,&others[0]);
    ll = i*dim_col;
    for (j=llcol;j<llcol+other->NCol();j++)
    {
      values[ll+j] += others[j-llcol];
    }
  }
}

void Matrix::Transform(Matrix *U)
{
  Matrix tmp(dim_row,dim_col);
  Matrix tmp2(dim_row,dim_col);

  Multiply(U,&tmp,true);

  tmp2.Copy(U);
  tmp2.Transpose();
  tmp.Multiply(&tmp2,this,false);
}

void Matrix::SwitchRows(int a,int b)
{
  int j,lla,llb;
  double hold;

  lla = a*dim_col;
  llb = b*dim_col;

  for (j=0;j<dim_col;j++)
  {
    hold = values[lla+j];
    values[lla+j] = values[llb+j];
    values[llb+j] = hold;
  }
}

void Matrix::SwitchColumns(int a,int b)
{
  int i,ll;
  double hold;

  for (i=0;i<dim_row;i++)
  {
    ll = i*dim_col;
    hold = values[ll+a];
    values[ll+a] = values[ll+b];
    values[ll+b] = hold;
  }
}
