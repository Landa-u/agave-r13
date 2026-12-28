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
#include <string.h>
#include <math.h>

#include <iostream>

#include <GM.h>
#include <LCGM.h>
#include <LCSQC.h>
#include <LCSumKDC.h>
#include <PLCGM.h>
#include <SE.h>
#include <SSQ.h>
//#include <SumKDC.h>
#include <SQC.h>
#include <SQEO.h>

using namespace std;

PLCGM::PLCGM(size_t ikind)
{
  kind = ikind;

  Clear();
}

PLCGM::PLCGM(PLCGM* other)
{
  //Copy(other);
}

PLCGM::~PLCGM()
{
  Clear();
}

void PLCGM::Clear()
{
  for (size_t i=0;i<lcgm.size();i++)
    delete lcgm[i];
  lcgm.clear();
}

void PLCGM::AddLCGM(LCGM* m)
{
  lcgm.push_back( new LCGM(m) );
}


// Currently restricted to diagonal blocks
void PLCGM::GetSum(LCSumKDC* lcskdc,size_t nexmax)
{
  if (lcgm.size()<1) return;

  size_t start;

  LCSQC llcsqc = LCSQC();
  LCSQC rlcsqc = LCSQC();

  LCSumKDC cumulant[12];  // Assuming maximum tripples
  LCSumKDC current[12][12];
  LCSumKDC previous[12];

  for (size_t j=0;j<12;j++)
  {
    cumulant[j] = LCSumKDC();
    previous[j] = LCSumKDC();
    for (size_t k=0;k<12;k++)
      current[j][k] = LCSumKDC();
  }

  size_t nrow,ncol,nrow_prev,ncol_prev;

  start = size_t(4); // 0-3 for Hamiltonian
  for (size_t i=0;i<lcgm.size();i++)
  {
    //SQChains(nexmax,lcgm[i]->gm[0],&llcsqc,&rlcsqc,&start,true);
    if (i==lcgm.size()-1)
    { 
      size_t oldstar;

      oldstar = start;
      start = size_t(4); 
      SQChainsRight(nexmax,lcgm[i]->gm[0],&rlcsqc,&start,true);
      start = oldstar;
      SQChainsLeft(nexmax,lcgm[i]->gm[0],&llcsqc,&start,true);
    }
    else 
    {
      SQChainsLeft(nexmax,lcgm[i]->gm[0],&llcsqc,&start,true);
      SQChainsRight(nexmax,lcgm[i]->gm[0],&rlcsqc,&start,true);
    }
    nrow = llcsqc.Size();
    ncol = rlcsqc.Size();
    cout <<endl << "====================================="<<endl;
    llcsqc.Print();
    cout <<endl << "-------------------------------------"<<endl;
    rlcsqc.Print();
    cout <<endl << "====================================="<<endl;
    for (size_t j=0;j<nrow;j++)
      for (size_t k=0;k<ncol;k++)
        lcgm[i]->GetSum(llcsqc.sqc[j],rlcsqc.sqc[k],&current[j][k]);
    if (i==0)
      for (size_t k=0;k<ncol;k++)
        cumulant[k].Copy( &current[HP][k] );
    // Multiply matrices
    else
    {
      for (size_t k=0;k<ncol_prev;k++)
        previous[k].Copy( &cumulant[k] );

      for (size_t k=0;k<ncol;k++)
      {
        cumulant[k].Clear();
        for (size_t l=0;l<ncol_prev;l++)
        {
          if ((previous[l].Size()>0)&&(current[l][k].Size()>0))
          {
            LCSumKDC product = LCSumKDC();
            product.Copy( &previous[l] );
            product.MultiplyLCSumKDC( &current[l][k] );
            product.AddSQCIndex( llcsqc.sqc[l] );
            product.Simplify(false);
            cumulant[k].AddLCSumKDC( &product );
          }
        }
      }
    }
    ncol_prev = ncol;
  }


  cumulant[HP].Simplify(false);
  lcskdc->AddLCSumKDC( &cumulant[HP] ); 
}

void PLCGM::PrepareSQChains(LCSQC* lcsqc, size_t nt, size_t nc,size_t start,size_t qp)
{
  char tc;
  size_t id;
  LCSQC local = LCSQC();

  for (size_t i=0;i<nt;i++)
  {
    local.Clear();
    if (i<nc) tc = '+';
    else tc = '-';
    if (kind==SE_1PP) 
    {
      if ((i==nt-1)&&(HP==1)) tc = '+';

      if (i==nt-1) id = ATQP[0];
      else id = qp;
    }
    else if (kind==SE_2PP) 
    {
      if (i==nt-2) id = ATQP[0];
      else if (i==nt-1) id = ATQP[1];
      else id = qp;
    }
    else if (kind==SE_EP) 
    {
      if (i>nt-3) id = ATQP[0];
      else id = qp;
    }
    SQC ch = SQC();
    SQEO cho(tc,'h',i+start,id);  
    ch.AddSQEO( &cho );  
    local.AddSQC( &ch , 1.0);
    SQC cp = SQC();
    SQEO cpo(tc,'p',i+start,id);  
    cp.AddSQEO( &cpo );  
    local.AddSQC( &cp , 1.0);
    if (i==0) // Just add
    {
      lcsqc->Copy( &local );
    }
    else // Multiply
    {
      lcsqc->MultiplyLCSQC( &local , true );   // Right multiplication
    }
  }
  // Eliminate 2ph for P3
  if(strncasecmp(bias,"P3",2)==0) 
  {
    size_t i=0;
    while(i<lcsqc->sqc.size())
    {
      if (lcsqc->sqc[i]->NumberOfParticles()>1) lcsqc->Delete(i);
      else i++;
    }
  }
}

void PLCGM::GetSQChain(LCSQC *lcsqc, size_t nex, size_t *start,bool shift,
		       size_t qp)
{
  size_t n,top;

  if (kind==SE_1PP) 
  {
    n = 2*nex+1;
    top = nex;
  }
  else if (kind==SE_2PP) 
  {
    n = 2*nex+2;
    top = nex;
  }
  else if (kind==SE_EP) 
  {
    n = 2*nex+2;
    top = nex+1;
  }
  PrepareSQChains(lcsqc,n,top,*start,qp); 
  if (shift) (*start) +=n; 
}


void PLCGM::Print()
{
  cout << endl << "[";
  for (size_t i=0;i<lcgm.size();i++)
  {
    lcgm[i]->Print();
    cout << endl;
  }
  cout << "]"<<endl;
}

/*
void PLCGM::GetMatrices(size_t nexmax, LCGM* cgm, LCSumKDC* mat[4][4])
{
}

void PLCGM::GetCode(size_t nexmax,std::ofstream &h,std::ofstream &c)
{
}
*/

void PLCGM::SQChainsLeft(size_t nexmax, GM* m, LCSQC* llcsqc, 
		     size_t* start, bool left_shift)
{
  size_t n;

  size_t oldstart = *start;

  LCSQC lcsqc_level = LCSQC();

  // Left side
  llcsqc->Clear();
  
  // Principal space
  if ((m->type==GM_AVA)||(m->type==GM_AFA)||(m->type==GM_AVF))
  { 
    GetSQChain(llcsqc,0,start,true,0);
  }
  // Complementary space
  else if ((m->type==GM_FVA)||(m->type==GM_FVF)||(m->type==GM_FFF)) 
  {
    for (size_t level=1;level<=nexmax;level++)
    {
      for (size_t itqp=0;itqp<NTQP;itqp++)
      {
        GetSQChain(&lcsqc_level,level,start,true,itqp);
        llcsqc->AddLCSQC(&lcsqc_level);
      }
    }
  }
  else cout << "GM::GetSum Unknown type"<<endl;

  if (!left_shift) *start = oldstart;

  size_t i;
  i=0;
  while(i<llcsqc->Size())
  {
    GM mat(kind,GM_FFF,0,0);
    LCSumKDC res = LCSumKDC();
    mat.GetSum(llcsqc->sqc[i],llcsqc->sqc[i],&res);
    if (res.Size()>0) i++;
    else llcsqc->Delete(i);
  }
}


void PLCGM::SQChainsRight(size_t nexmax, GM* m, LCSQC* rlcsqc, 
		     size_t* start, bool left_shift)
{
  size_t n;

  size_t oldstart = *start;

  LCSQC lcsqc_level = LCSQC();

  // Right side
  rlcsqc->Clear();

  bool right_shift;
  if (left_shift) right_shift = false;
  else right_shift = true;

  // Principal space
  if ((m->type==GM_AFA)||(m->type==GM_AVA)||(m->type==GM_FVA)) 
  {
    GetSQChain(rlcsqc,0,start,true,0);
  }
  // Complementary space
  else if ((m->type==GM_AVF)||(m->type==GM_FVF)||(m->type==GM_FFF)) 
  {
    for (size_t level=1;level<=nexmax;level++)
    {
      for (size_t itqp=0;itqp<NTQP;itqp++)
      {
        GetSQChain(&lcsqc_level,level,start,true,itqp);
        rlcsqc->AddLCSQC(&lcsqc_level);
      }
    }
  }
  else cout << "GM::GetSum Unknown type"<<endl;

  if (!right_shift) *start = oldstart;

  // Check that they are normalizable
  size_t i;
  i=0;
  while(i<rlcsqc->Size())
  {
    GM mat(kind,GM_FFF,0,0);
    LCSumKDC res = LCSumKDC();
    mat.GetSum(rlcsqc->sqc[i],rlcsqc->sqc[i],&res);
    if (res.Size()>0) i++;
    else rlcsqc->Delete(i);
  }
}



