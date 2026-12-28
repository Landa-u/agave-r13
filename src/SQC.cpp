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
#include <iostream>

#include <SQC.h>
#include <SQEO.h>
#include <KD.h>
#include <KDC.h>
#include <LCKDC.h>
#include <LOLOI.h>
#include <LOI.h>

using namespace std;

SQC::SQC()
{
  Clear();
}

SQC::~SQC()
{
  Clear();
}

SQC::SQC(SQC* other)
{
  Copy(other);
}

void SQC::Clear()
{
  for (size_t i=0;i<a.size();i++)
    delete a[i];
  a.clear();
}

void SQC::AddSQEO(SQEO* o)
{
  a.push_back( new SQEO(o) );
}

void SQC::MultiplySQEO(SQEO* sqeo,bool right)
{
  if (right) AddSQEO(sqeo);
  else
  {
    std::vector<SQEO*>::iterator it;
    it = a.begin();
    it = a.insert(it,new SQEO(sqeo));
  }
}


// Take advantage of Wick's theorem and Fermi vacuum to 
// evaluate Hartree-Fock expectation values
void SQC::HFExpectationValue(LCKDC* lckdc, double weight)
{
  // No operators: <HF|HF> = 1 
  int nop = a.size();
  if (nop<1) 
  {
    return;
  }
  // One operator: <HF|a_p|HF> = 0, <HF|a_p^+|HF> = 0
  else if (nop==1)
  {
    return;
  }
  else
  {
    int nc = NumberOfCreators();
    int na = NumberOfAnihilators();
    int nfc = NumberOfFermiCreators();
    int nfa = NumberOfFermiAnihilators();
    if (nfa!=nfc)
    {
      return;
    }
    else
    {
      // Listas
      vector<size_t> fc;
      vector<size_t> fa;
      fc.clear();
      fa.clear();
      for (size_t i=0;i<a.size();i++)
      {
        if (a[i]->FermiCreator()) 
          fc.push_back( i );
        if (a[i]->FermiAnihilator()) 
          fa.push_back( i );
      }

      LOLOI loloi = LOLOI();
      LOLOI loloip = LOLOI();
      loloi.BuildLOLOIFromPermutations(&loloip,nfc);
      size_t i,j,k,p1,p2,pp1,pp2,q1,q2,qq1,qq2;
      for (i=0;i<loloip.Size();i++)
      {
        // Construct KDC for each permutation
        KDC kdc = KDC();
        bool killer = false;
        for (j=0;j<loloip.loi[i]->Size();j++)
        {
          p1 = fc[j];
          p2 = fa[loloip.loi[i]->number[j]-1]; // Shift 1 for index use

          // Null contractions
          if ((p1<p2)||(a[p1]->set!=a[p2]->set)||(a[p1]->tqp!=a[p2]->tqp)) { killer = true; break; }

          KD kd = KD(a[p1]->Label(),a[p2]->Label());
          kdc.AddKD( &kd );
        }
        if (killer) continue;
        // Determine sign
        bool flaga,flagb;
        double w = 1.0;
        for (j=0;j<loloip.loi[i]->Size();j++)
        {
          p1 = fc[j];
          p2 = fa[loloip.loi[i]->number[j]-1];
          if ( p1 < p2) 
          {
            pp1 = p1;
            pp2 = p2;
          }
          else
          {
            pp2 = p1;
            pp1 = p2;
          }
          for (k=0;k<j;k++)
          {
            q1 = fc[k];
            if (a[p1]->tqp==a[q1]->tqp) 
	    {
              q2 = fa[loloip.loi[i]->number[k]-1];
              if ( q1 < q2) 
              {
                qq1 = q1;
                qq2 = q2;
              }
              else
              {
                qq2 = q1;
                qq1 = q2;
              }
              if ((qq1>pp1)&&(qq1<pp2)) flaga = true;
              else flaga = false;
              if ((qq2>pp1)&&(qq2<pp2)) flagb = true;
              else flagb = false;
              if (flaga!=flagb) w *= -1.0;
	    }
          }
        }
        w *= weight;
        // Save
        lckdc->AddKDC( &kdc , w ); 
      }
    }
  }
}

int SQC::NumberOfCreators()
{
  int n = 0;
  for (size_t i= 0; i< a.size() ; i++)
    if (a[i]->type == CREATOR ) n++;
  return n;
}
int SQC::NumberOfFermiCreators()
{
  int n = 0;
  for (size_t i= 0; i< a.size() ; i++)
    if (a[i]->FermiCreator()) n++;
  return n;
}

int SQC::NumberOfAnihilators()
{
  int n = 0;
  for (size_t i= 0; i< a.size() ; i++)
    if (a[i]->type == ANIHILATOR ) n++;
  return n;
}
int SQC::NumberOfFermiAnihilators()
{
  int n = 0;
  for (size_t i= 0; i< a.size() ; i++)
    if (a[i]->FermiAnihilator()) n++;
  return n;
}


size_t SQC::Size()
{
  return a.size();
}

void SQC::Print()
{
  for (size_t i=0;i<a.size();i++)
    a[i]->Print();
}
/*
void SQC::PrintKind()
{
  for (size_t i=0;i<a.size();i++)
    cout << a[i]->set;
}
*/

void SQC::Copy(SQC* other)
{
  a.clear();
  for (size_t i=0;i<other->Size();i++)
    a.push_back( new SQEO( other->a[i] ) );
}

void SQC::Adjoint()
{
  vector<SQEO*> b;
  b.clear();
  for (size_t i=0;i<a.size();i++)
    b.push_back( new SQEO(a[i]) );

  Clear();
  size_t n = b.size();
  for (size_t i=0;i<n;i++)
  {
    b[n-1-i]->Adjoint();
    a.push_back( new SQEO(b[n-1-i]) );
  }

  b.clear();
}

void SQC::MultiplySQC(SQC* c, bool right)
{
  size_t i;
  size_t n = c->Size();

  if (right)
  {
    for (i=0;i<n;i++)
      MultiplySQEO(c->a[i],right);
  }
  else
  {
    for (i=0;i<n;i++)
      MultiplySQEO(c->a[n-1-i],right);
  }
}

size_t SQC::SizeQP(size_t qp)
{
  size_t i,n,top;

  n=0;
  top = a.size();
  for (i=0;i<top;i++)
    if (a[i]->tqp==qp) n++;

  return n;
}

size_t SQC::NumberOfCreatorsQP(size_t qp)
{
  size_t i,n,top;

  n=0;
  top = a.size();
  for (i=0;i<top;i++)
    if (a[i]->tqp==qp) 
      if (a[i]->IsCreator()) n++;

  return n;
}

size_t SQC::NumberOfParticles(void)
{
  size_t i,n,top;

  n=0;
  top = a.size();
  for (i=0;i<top;i++)
    if (a[i]->set=='p') n++; 

  return n;
}

