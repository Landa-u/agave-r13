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
#include <stdlib.h>
#include <string.h>

#include <iostream>
#include <fstream>

#include <Basis.h>
#include <ComplexMatrix.h>
#include <Global.h>
#include <Math.h>
#include <Matrix.h>
#include <PBC.h>
#include <Species.h>
#include <Structure.h>
#include <System.h>

PBC::PBC(System *isys)
{
  sys = isys;

  // Default setup
  double d1[3],d2[3],d3[3];

  d1[0] = 1.0; d1[1] = 0.0; d1[2] = 0.0;
  d2[0] = 0.0; d2[1] = 1.0; d2[2] = 0.0;
  d3[0] = 0.0; d3[1] = 0.0; d3[2] = 1.0;

  Set(1,0,0,0,0,0,0,d1,d2,d3);
}

void PBC::Set(int nk,int n1,int n2,int n3,int m1,int m2,int m3,double *d1,double *d2,double *d3)
{ 
  N1 = n1;
  N2 = n2;
  N3 = n3;

  M1 = m1;
  M2 = m2;
  M3 = m3;

  for (int ispec=0;ispec<sys->species.size();ispec++)
  {
    int dbas = sys->species[ispec]->basis->nco;
    sys->species[ispec]->Xk.clear();
    sys->species[ispec]->Hk.clear();
    for (int ik=0;ik<NK;ik++)
    {
      sys->species[ispec]->Xk.push_back( new ComplexMatrix(dbas,dbas) ); 
      sys->species[ispec]->Hk.push_back( new ComplexMatrix(dbas,dbas) ); 
    }
    for (int ispin=0;ispin<sys->species[ispec]->nspin;ispin++)
    {
      sys->species[ispec]->Fk[ispin].clear();
      sys->species[ispec]->Ck[ispin].clear();
      sys->species[ispec]->Pk[ispin].clear();
      for (int ik=0;ik<NK;ik++)
      {
        sys->species[ispec]->Fk[ispin].push_back( new ComplexMatrix(dbas,dbas) ); 
        sys->species[ispec]->Ck[ispin].push_back( new ComplexMatrix(dbas,dbas) ); 
        sys->species[ispec]->Pk[ispin].push_back( new ComplexMatrix(dbas,dbas) ); 
      }
    }
  }

  Vector a1(d1);
  Vector a2(d2);
  Vector a3(d3);

  N = (2*N1+1)*(2*N2+1)*(2*N3+1);
  M = (2*M1+1)*(2*M2+1)*(2*M3+1);
  
  Vector a = a1 > a2;
  double vol = a.Dot(a3);
  vol = 2.0*M_PI/vol;

  Vector b1 = a2 > a3; 
  Vector b2 = a3 > a1; 
  Vector b3 = a1 > a2; 

  b1 *= vol;
  b2 *= vol;
  b3 *= vol;

  for (int i=0;i<3;i++)
  {
    A1[i] = a1[i];
    A2[i] = a2[i];
    A3[i] = a3[i];
    B1[i] = b1[i];
    B2[i] = b2[i];
    B3[i] = b3[i];
  }

  int ik;

  NK = 2*nk+1;
  K.clear();
  BZW.clear();
  for (ik=0;ik<NK;ik++)
  {
    K.push_back( Vector( B1 ) );
    BZW.push_back( 1.0/double(NK) );
  }

  for (ik=0;ik<nk;ik++)
    K[nk-ik] *= -double(ik+1)/double(2*nk-1);
  K[nk] *= 0.0;
  for (ik=0;ik<nk;ik++)
    K[nk+ik] *= double(ik+1)/double(2*nk-1);

}

// MAPing of crystallographic positions.
// Creation (20.05.21, RFM)
void PBC::Map(int* cell, int* ptr, double* shift, const char* option,const char* range)
{
  int i,kcell,k1,k2,k3,l1,l2,l3;

  // Determine range to consider
  if ( strncmp(range,"small",5) == 0 )
  {
    l1 = N1;
    l2 = N2;
    l3 = N3;
  }
  else
  {
    l1 = M1;
    l2 = M2;
    l3 = M3;
  }

  // Determine cell position from id 
  if ( strncmp(option,"decode",6) == 0 )
  {
    kcell = -1;
    for (k1=-l1;k1<=l1;k1++)
      for (k2=-l2;k2<=l2;k2++)
        for (k3=-l3;k3<=l3;k3++)
	{
	  kcell++;
	  if (kcell==*cell)
	  {
            ptr[0] = k1; 
	    ptr[1] = k2; 
	    ptr[2] = k3;
            for (i=0;i<3;i++)
              shift[i] = double(k1)*A1[i] + 
		         double(k2)*A2[i] + 
                         double(k3)*A3[i];
	    return;
	  }
	}
  }
  // Determine cell id from position 
  else if ( strncmp(option,"pointer",7) == 0 )
  {
    kcell = -1;
    for (k1=-l1;k1<=l1;k1++)
      for (k2=-l2;k2<=l2;k2++)
        for (k3=-l3;k3<=l3;k3++)
	{
	  kcell++;
          if ((k1==ptr[0])&&(k2==ptr[1])&&(k3==ptr[2])) 
	  {
            *cell = kcell;
            for (i=0;i<3;i++)
              shift[i] = double(k1)*A1[i] + 
		         double(k2)*A2[i] + 
                         double(k3)*A3[i];
	    return;
	  }
	}
  }
  else 
  {
    exit(EXIT_FAILURE);
  }
}

double PBC::NuclearRepulsionEnergy()
{
  double nr;

  int icell,rcell;
  int ptr[3];
  double shift[3];

  // Same cell
  nr = sys->mol->NuclearRepulsionEnergy();

  if (N==1) return nr;

  Structure other(sys->mol);

  // Identify reference cell number
  ptr[0] = 0; ptr[1] = 0; ptr[2] = 0;
  Map(&rcell,ptr,shift,"pointer","large");

  // Other cells
  for (icell = 0 ; icell < M ; icell++ )
  {
    Map(&icell,ptr,shift,"decode","large");
    if (icell!=rcell)
      nr += 0.5*sys->mol->NuclearRepulsionEnergyOther(&other);
  }

  return nr;
}

void PBC::OneParticleMatrix(Species* spec,ComplexMatrix *Sk, Vector kpoint, const char* option)
{
  int dbas,i,ibas,icell,jbas;
  int ptr[3];
  double cosk,ival,kr,rval,sink,tcell;
  double shift[3];

  dbas = spec->basis->nco;
  Matrix S(dbas,dbas);

  Sk->SetZero();

  for (icell=0;icell<N;icell++)
  {
    Map(&icell,ptr,shift,"decode","small");
    spec->OneParticleMatrix(spec->basis,&S,shift,option);
    kr = 0.0;
    for (i=0;i<3;i++ )
      kr += kpoint[i]*shift[i];
    cosk = cos(kr);
    sink = sin(kr);
    for (ibas=0;ibas<dbas;ibas++ )
    {
      for (jbas=0;jbas<dbas;jbas++ )
      {
        tcell = double(N)*NBLOCH[ibas]*NBLOCH[jbas]*
		S(ibas,jbas);
	rval = cosk*tcell;
	ival = sink*tcell;
        Sk->ShiftValue(ibas,jbas,rval,ival);
      }
    }
  }
}

void PBC::Normalize(Species* spec)
{
  int dbas,i,ibas,icell,jbas;
  int ptr[3];
  double tcell;
  double shift[3];

  dbas = spec->basis->nco;
  Matrix S(dbas,dbas);
  Matrix Sk0(dbas,dbas);

  Sk0.SetZero();

  for (icell=0;icell<N;icell++)
  {
    Map(&icell,ptr,shift,"decode","small");
    spec->OneParticleMatrix(spec->basis,&S,shift,"overlap");
    for (ibas=0;ibas<dbas;ibas++ )
      for (jbas=0;jbas<dbas;jbas++ )
        Sk0.ShiftValue(ibas,jbas,S(ibas,jbas));
  }
  Sk0.Scale( double(N) );

  NBLOCH.clear();
  for (ibas=0;ibas<dbas;ibas++ )
    NBLOCH.push_back( 1.0/sqrt(Sk0(ibas,ibas)) );
}

void PBC::FockFromCore()
{
  int ispec,ispin,ik;

  for (ispec=0;ispec<sys->species.size();ispec++)
  {
    for (ik=0;ik<NK;ik++)
    {
      OneParticleMatrix(sys->species[ispec],
		        sys->species[ispec]->Hk[ik],
			K[ik],"kinetic");
      for (ispin=0;ispin<sys->species[ispec]->nspin;ispin++)
        sys->species[ispec]->Fk[ispin][ik]->Copy( 
	  sys->species[ispec]->Hk[ik] );
    }
  }
}

void PBC::NewMOs()
{
  int dbas,ispec,ispin,ik;
  double *reig,*ieig;
  ComplexMatrix *S,*X,*T;

  for (ispec=0;ispec<sys->species.size();ispec++)
  {
    dbas = sys->species[ispec]->basis->nco;
    reig = new double[dbas];
    ieig = new double[dbas];
    X = new ComplexMatrix(dbas,dbas);
    T = new ComplexMatrix(dbas,dbas);

    for (ik=0;ik<NK;ik++)
    {
      OneParticleMatrix(sys->species[ispec],
		        S,K[ik],"overlap");
      X->Copy(S);
      X->SVDPower(reig,ieig,-0.5,1.0e-8);
      for (ispin=0;ispin<sys->species[ispec]->nspin;ispin++)
      {
        // F' = X F X
        T->Copy( sys->species[ispec]->Fk[ispin][ik] );
        TransformMatrixBasis(T,X,S,true,false);

        // Diagonalization
        T->Diagonalize(reig,ieig); 
        // T->Diagonalize(&moe[ispin][0],ieig);  BANDAS

        // Back transformation of coefficients
        X->Transpose();
        T->Multiply(X,sys->species[ispec]->Fk[ispin][ik],
                    false);
        X->Transpose();

        //C[ispin]->PrintOut("ORBITALS",15,5);
      }
    }
    delete S;
    delete X;
    delete T;
    delete reig;
    delete ieig;
  }
}

void PBC::TransformMatrixBasis(ComplexMatrix* M,ComplexMatrix* X,ComplexMatrix* S,bool ortho,bool density)
{
  int drow = M->NCol();
  int dcol = M->NRow();

  ComplexMatrix T(drow,dcol);
  ComplexMatrix W(drow,dcol);

  // Select transformation matrix
  if (ortho!=density)
  {
    W.Copy(X);
  }
  else
  {
    T.Copy(S);
    T.Multiply(X,&W,true);
  }

  // Apply transformation
  W.Transpose();
  M->Multiply(&W,&T,true);
  W.Transpose();
  T.Multiply(&W,M,false);
}

void PBC::NewDensity(double s)
{
  bool ele;
  int i,ik,mu,nu,dbas;
  size_t ispec,ispin;
  double ival,occn,rval,sf;
  double *rmoc,*imoc;
  
  for (ispec=0;ispec<sys->species.size();ispec++)
  {
    dbas = sys->species[ispec]->basis->nco;
    rmoc = new double[dbas];
    imoc = new double[dbas];
    if (sys->species[ispec]->type==ELECTRON) ele = true;
    else ele = false;
    if (ele) sf = 1.0 - s;
    else sf = 0.0;
    for (ik=0;ik<NK;ik++)
    {
      for (ispin=0;ispin<sys->species[ispec]->nspin;ispin++)
      {
        sys->species[ispec]->Pk[ispin][ik]->ScaleReal(sf);

        for (i=0;i<=sys->species[ispec]->npart[ispin];i++)
        {
          sys->species[ispec]->Ck[ispin][ik]->GetColValues(i,rmoc,imoc);
          occn = sys->species[ispec]->oo[ispin][i];
          for (mu=0;mu<dbas;mu++)
	  {
            for (nu=0;nu<dbas;nu++)
	    {
              rval = rmoc[mu]*rmoc[nu];
                   - imoc[mu]*imoc[nu];
              ival = rmoc[mu]*imoc[nu];
                   + imoc[mu]*rmoc[nu];
              rval *= occn;
              ival *= occn;
              if (ele) 
	      {
		rval *= s;
		ival *= s;
	      }
	      sys->species[ispec]->Pk[ispin][ik]->ShiftValue(mu,nu,rval,ival);
	    }
	  }
        }
        // P[ispin]->PrintOut("DENSITY",15,5);
      }
    }
    delete rmoc;
    delete imoc;
  }
}
