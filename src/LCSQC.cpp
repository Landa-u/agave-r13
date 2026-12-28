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
// Linear combination of second quantization chains
#include <iostream>

#include <LCSQC.h>
#include <SQC.h>

using namespace std;

LCSQC::LCSQC()
{
  Clear();
}
LCSQC::~LCSQC()
{
  Clear();
}

void LCSQC::Clear()
{
  for (size_t i=0;i<sqc.size();i++)
    delete sqc[i];
  sqc.clear();
  weight.clear();
}

void LCSQC::Print()
{
  for (size_t i=0;i<sqc.size();i++)
  {
    cout << " + "<<weight[i]<<" ";
    sqc[i]->Print();
  }
  cout <<endl;
}

void LCSQC::AddSQC(SQC* c, double w)
{
  sqc.push_back( new SQC(c) );
  weight.push_back( w );
}

size_t LCSQC::Size()
{
  return sqc.size();
}

void LCSQC::MultiplyLCSQC(LCSQC *other, bool right)
{
  if (other->Size()<1) return;
  if (Size()<1) return;

  // For the others make copies
  size_t top = sqc.size();
  for (size_t j=1;j<other->Size();j++)
  {
    for (size_t i=0;i<top;i++)
    {
      SQC c = SQC();  
      c.Copy( sqc[i] );
      c.MultiplySQC( other->sqc[j] , right );
      sqc.push_back( new SQC(&c) );
      weight.push_back( weight[i]*other->weight[j] );
    }
  }

  // First term is applied directly
  for (size_t i=0;i<top;i++)
  {
    sqc[i]->MultiplySQC( other->sqc[0] , right );
    weight[i] *= other->weight[0];
  }
}

void LCSQC::Copy(LCSQC* other)
{
  Clear();

  for (size_t i=0;i<other->sqc.size();i++)
  {
    SQC c = SQC();
    c.Copy( other->sqc[i] );
    sqc.push_back( new SQC(&c) );
  }
  for (size_t i=0;i<other->weight.size();i++)
    weight.push_back( other->weight[i] );
}

void LCSQC::Delete(size_t pos)
{
  delete sqc[pos];
  sqc.erase(sqc.begin()+pos);
  weight.erase(weight.begin()+pos);
}

void LCSQC::AddLCSQC(LCSQC* other)
{
  for (size_t i=0;i<other->sqc.size();i++)
    AddSQC( other->sqc[i], other->weight[i]);
}


