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
#include <stdio.h>

#include <iostream>

#include <Atom.h>
#include <Basis.h>
#include <PII.h>
#include <Set.h>
#include <Shell.h>
#include <Structure.h>
#include <System.h>
#include <Integrator.h>
#include <Matrix.h>
//#include <File.h>

using namespace std;

PII::PII(System* isys)
{
  sys = isys;
}

/*
void PII::Setup(bool uri)
{
  use_ri = uri;

  if (use_ri) 
  {
    for (int ig=0;ig<sys->ngas;ig++)
      MOERI3File[ig]=0;
    SaveMOERI3OnDisk();
  }
}
*/


void PII::EvaluateERI4Batch(Species* spec1,Species* spec2,size_t spin1,size_t spin2,int p,int q, Matrix& eri)
{

  // Initialize
  eri.SetZero();

}

void PII::EvaluateMOERI3(int p, Basis* basis, Basis* auxis, Matrix* C, Matrix& eri)
{
  bool skip;
  double ra[3],rb[3],rc[3];
  double tblk[MAXNCO][MAXNCO];
  double blk[MAXNCO][MAXNCO][MAXNCO];
  int dmos,i,j,k,lla,llb,llc,q;
  size_t ib,is,jb,js,kb,ks;
  Shell *sa,*sb,*sc;

  dmos = C->NCol();

  eri.SetZero();
  Matrix cart(1,1);
  if (basis->spherical_primary)
  {
    cart=Matrix(basis->CartesianCount(),dmos);
    basis->CartesianTransform(C,&cart);
    C=&cart;
  }
  int lca,lcb;
  for (kb=0;kb<auxis->set.size();kb++)
  {
    rc[0] = auxis->mol->atom[kb]->x; 
    rc[1] = auxis->mol->atom[kb]->y; 
    rc[2] = auxis->mol->atom[kb]->z; 
    for (ks=0;ks<auxis->set[kb]->shell.size();ks++)
    {
      sc = auxis->set[kb]->shell[ks];
      llc = auxis->set[kb]->ll+sc->ll;
      // Build AO-ERIs
      lca = 0;
      for (ib=0;ib<basis->set.size();ib++)
      {
        ra[0] = basis->mol->atom[ib]->x; 
        ra[1] = basis->mol->atom[ib]->y; 
        ra[2] = basis->mol->atom[ib]->z; 
        for (is=0;is<basis->set[ib]->shell.size();is++)
        {
          sa = basis->set[ib]->shell[is];
          lla = lca;
          lca += sa->nco;
          lcb = 0;

          for (i=0;i<sa->nco;i++)
            for (k=0;k<sc->nco;k++)
              tblk[i][k] = 0.0;

          for (jb=0;jb<basis->set.size();jb++)
          {
            rb[0] = basis->mol->atom[jb]->x; 
            rb[1] = basis->mol->atom[jb]->y; 
            rb[2] = basis->mol->atom[jb]->z; 
            for (js=0;js<basis->set[jb]->shell.size();js++)
            {
              sb = basis->set[jb]->shell[js];
              llb = lcb;
              lcb += sb->nco;

              sys->gaussi->Interaction3(ra,rb,rc,sa,sb,sc,blk,skip,0,0);
              for (i=0;i<sa->nco;i++)
                for (k=0;k<sc->nco;k++)
                  for (j=0;j<sb->nco;j++)
                    tblk[i][k] += blk[i][j][k]*(*C)(llb+j,p);
            }
          }
          for (q=0;q<dmos;q++)
            for (i=0;i<sa->nco;i++)
              for (k=0;k<sc->nco;k++)
                eri(llc+k,q) += tblk[i][k]*(*C)(lla+i,q);
        }
      }
    }
  }
}




