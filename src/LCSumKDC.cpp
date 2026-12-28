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
// Linear combination of sums of Kroenecker delta chains
#include <math.h>

#include <iostream>

#include <SSQ.h>
#include <LCSumKDC.h>
#include <SumKDC.h>
#include <SQC.h>
//#include <KDC.h>
#include <SQEO.h>

using namespace std;

LCSumKDC::LCSumKDC()
{
  Clear();
}
LCSumKDC::~LCSumKDC()
{
  Clear();
}

void LCSumKDC::Clear()
{
  for (size_t i=0;i<sumkdc.size();i++)
    delete sumkdc[i];
  sumkdc.clear();
  weight.clear();
}

void LCSumKDC::AddSumKDC(SumKDC* c,double w)
{
  sumkdc.push_back( new SumKDC() );
  sumkdc[sumkdc.size()-1]->Copy( c );
  weight.push_back( w );
}

void LCSumKDC::Print()
{
  vector<bool> printed;
  printed.clear();
  for (size_t i=0;i<sumkdc.size();i++)
    printed.push_back( false );

  for (size_t i=0;i<sumkdc.size();i++)
  {
    if (!printed[i])
    {
      for (size_t j=i+1;j<sumkdc.size();j++)
      {
        if (sumkdc[i]->SimilarKind(sumkdc[j]))
        {
          if ((weight[j]>1)||(weight[j]<-1))
            cout << "("<< weight[j] << ")";
          else
            cout << "(1/"<<1.0/weight[j] << ")";
          sumkdc[j]->Print(true);
          printed[j] = true;
        }
      }
      if ((weight[i]>1)||(weight[i]<-1))
        cout << "("<< weight[i] << ")";
      else
        cout << "(1/"<<1.0/weight[i] << ")";
      sumkdc[i]->Print(true);
      cout <<endl<<endl;
      printed[i] = true;
    }
  }
}

size_t LCSumKDC::Size()
{
  return sumkdc.size();
}

void LCSumKDC::Simplify(bool fully)
{
  SimplifySingles();
  SimplifyPairs(false);
  if (fully) SimplifyPairs(true);
}

void LCSumKDC::SimplifySingles()
{
  size_t i;

  //Simplify individual sums
  for (i=0;i<sumkdc.size();i++)
  {
    sumkdc[i]->Simplify();
    // Check for null tags
    //rfm if ((sumkdc[i]->kdc->Size()==0)&&(sumkdc[i]->tag.size()==0)) weight[i] = 0.0; 
    if (sumkdc[i]->AnyNullTag()) weight[i] = 0.0; 
  }
  // Remove sums with null factor
  i=0;
  while(i<sumkdc.size())
  {
    if (weight[i]==0.0) 
    {
      sumkdc.erase(sumkdc.begin()+i);
      weight.erase(weight.begin()+i);
    }
    else i++;
  }
}

void LCSumKDC::SimplifyPairs(bool use_permutations)
{
  size_t i,j,ns;
  double factor,w1,w2;

  ns = sumkdc.size();

  // Search for similar sums
  i=1;
  while (i<sumkdc.size())
  {
    for (j=0;j<i;j++)
    {
      if (sumkdc[i]->SameKind(sumkdc[j],&factor,use_permutations))
      {
        w1 = weight[j];
        w2 = weight[i];
        w1 += factor*w2;
        weight[j] = w1;
        sumkdc.erase(sumkdc.begin()+i);
        weight.erase(weight.begin()+i);
        i--;
        break;
      }
    }
    i++;
  }

  // Remove sums with null factor
  i=0;
  while(i<sumkdc.size())
  {
    if (weight[i]==0.0) 
    {
      sumkdc.erase(sumkdc.begin()+i);
      weight.erase(weight.begin()+i);
    }
    else i++;
  }
}

void LCSumKDC::Copy(LCSumKDC* other)
{
  Clear();
  for (size_t i=0;i<other->Size();i++)
  {
    sumkdc.push_back( new SumKDC() );
    sumkdc[i]->Copy( other->sumkdc[i] );
    weight.push_back( other->weight[i] );
  }
}

void LCSumKDC::MultiplyLCSumKDC(LCSumKDC* other)
{
  if (other->Size()<1) return;
  if (Size()<1) return;

  // For the others make copies
  size_t top = sumkdc.size();
  for (size_t j=1;j<other->Size();j++)
  {
    for (size_t i=0;i<top;i++)
    {
      sumkdc.push_back( new SumKDC() );  
      sumkdc[sumkdc.size()-1]->Copy( sumkdc[i] );
      sumkdc[sumkdc.size()-1]->MultiplySumKDC( other->sumkdc[j] );
      weight.push_back( weight[i]*other->weight[j] );
    }
  }

  // First term is applied directly
  for (size_t i=0;i<top;i++)
  {
    sumkdc[i]->MultiplySumKDC( other->sumkdc[0] );
    weight[i] *= other->weight[0];
  }
}
void LCSumKDC::AddSQCIndex(SQC* sqc)
{
  for (size_t i=0;i<Size();i++)
  {
    for (size_t j=0;j<sqc->Size();j++)
    {
      sumkdc[i]->AddIndex(sqc->a[j]->Label() );
    }
  }
}

void LCSumKDC::AddLCSumKDC(LCSumKDC* other)
{
  for (size_t j=0;j<other->Size();j++)
    AddSumKDC(other->sumkdc[j], other->weight[j] );
}

void LCSumKDC::NullifyDelta(string a, string b)
{
  size_t j=0;
  size_t top =sumkdc.size();
  for (size_t i=0;i<top;i++)
  {
    if (sumkdc[j]->ContainsDelta(a,b))
    {
      sumkdc.erase(sumkdc.begin()+j);
      weight.erase(weight.begin()+j);
    } else j++;
  }
}

void LCSumKDC::NullifyDeltaPair(string a1, string b1, string a2, string b2)
{
  size_t j=0;
  size_t top =sumkdc.size();
  for (size_t i=0;i<top;i++)
  {
    if ((sumkdc[j]->ContainsDelta(a1,b1)&&sumkdc[j]->ContainsDelta(a2,b2)))
    {
      sumkdc.erase(sumkdc.begin()+j);
      weight.erase(weight.begin()+j);
    } else j++;
  }
}
/*

void LCSumKDC::Scale(double s)
{
  for (size_t i=0;i<sumkdc.size();i++)
    weight[i] *= s;
}
*/

void LCSumKDC::SQCScaleWeight(SQC* sqc)
{
  size_t i,itqp,no,nc,na,n;

  n = 0;
  for (itqp=0;itqp<NTQP;itqp++)
  {
    no = sqc->SizeQP(itqp);
    nc = sqc->NumberOfCreatorsQP(itqp);
    na = no - nc;
    if (na>1) n = n + na - 1;
    if (nc>1) n = n + nc - 1;
  }
  if (n>0)
  {
    double factor = pow(0.5,0.5*double(n));
    for (size_t i=0;i<sumkdc.size();i++)
      weight[i] *= factor;
  }
}
