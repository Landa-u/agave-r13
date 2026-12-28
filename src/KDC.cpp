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
// Kronecker delta chain
#include <fstream>
#include <iostream>

#include <KDC.h>
#include <KD.h>

using namespace std;

KDC::KDC()
{
  Clear();
}
KDC::KDC(KDC* other)
{
  Copy(other);
}
KDC::~KDC()
{
  Clear();
}

void KDC::Clear()
{
  for (size_t i=0;i<kd.size();i++)
    delete kd[i];
  kd.clear();
}

void KDC::Print()
{
  if (kd.size()==0) cout << " 0.0 " <<endl;
  for (size_t i=0;i<kd.size();i++)
    kd[i]->Print();
}

void KDC::AddKD(KD* k)
{
  kd.push_back( new KD(k->a,k->b) );
}

// Simplify by evaluating assessable deltas
void KDC::Simplify()
{
  size_t top = kd.size();
  size_t j = 0;
  for (size_t i=0;i<top;i++)
  {
    if (kd[j]->IsAssessable())
    {
      if (kd[j]->Value()==0)
      {
        kd[j]->Print();
        kd.clear();
        break;
      }
      Delete(j);
    } else j++;
  }
}

void KDC::Delete(size_t pos)
{
  kd.erase(kd.begin()+pos);
}

size_t KDC::Size()
{
  return kd.size();
}

void KDC::Copy(KDC* other)
{
  Clear();
  MultiplyKDC(other);
}

void KDC::MultiplyKDC(KDC* other)
{
  for (size_t i=0;i<other->Size();i++)
  {
    kd.push_back( new KD( other->kd[i]->a, other->kd[i]->b) );
  }
}

bool KDC::ContainsDelta(string a,string b)
{
  for (size_t i=0;i<kd.size();i++)
  {
    if (((a==kd[i]->a)&&(b==kd[i]->b))||
        ((a==kd[i]->b)&&(b==kd[i]->a))) return true;
  }
  return false;
}


void KDC::Permute(vector<string> a, vector<string> b)
{
  for (size_t i=0;i<kd.size();i++)
  {
    string newa = "x";
    string newb = "x";
    for (size_t j=0;j<a.size();j++)
    {
      if (kd[i]->a==a[j]) newa = b[j];
      if (kd[i]->b==a[j]) newb = b[j];
    }
    if (newa!="x") kd[i]->a = newa;
    if (newb!="x") kd[i]->b = newb;
  }
}

