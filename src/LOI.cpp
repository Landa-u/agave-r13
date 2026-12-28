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

#include <LOI.h>

using namespace std;

LOI::LOI()
{
  Clear();
}
LOI::~LOI()
{
  Clear();
}
LOI::LOI(LOI *other)
{
  Copy(other);
}

void LOI::Clear()
{
  number.clear();
}

// Access
size_t LOI::GetNumber( size_t n )
{
  if ( n < number.size() )
  {
    return number[n];
  }
  else
  {
    cout << "Asking for non existing element, returning size"<<endl;
    return number.size();
  };
};

void LOI::AppendNumber(size_t n)
{
  number.push_back( n );
}

void LOI::InsertNumber(size_t n, size_t pos)
{
  std::vector<size_t>::iterator it;
  it = number.begin();
  it = number.insert(it+pos,n);
}

void LOI::Copy(LOI* src)
{
  Clear();
  for (size_t i=0;i<src->Size();i++)
  {
    number.push_back( src->GetNumber(i) );
  }
}

size_t LOI::Size()
{
  return number.size();
}

void LOI::Print()
{
  for (size_t i=0;i<number.size();i++)
    cout << number[i] << ",";
  cout <<endl;
}

double LOI::PermutationSign()
{
  double sign = 1.0;
  for (size_t i=0;i<number.size();i++)
  {
    if (number[i]!=i+1)
    {
      for (size_t j=i+1;j<number.size();j++)
      {
        if (number[j] == i+1)
        {
          size_t hold = number[i];
          number[i] = number[j];
          number[j] = hold;
          sign *= -1.0;
          break;
        }
      }
    }
  }
  return sign;
}

bool LOI::Contains(size_t t)
{
  for (size_t i=0;i<number.size();i++)
  {
    if (t==number[i]) return true;
  }
  return false;
}
bool LOI::Ascending()
{
  for (size_t i=1;i<number.size();i++)
  {
    if (number[i]<=number[i-1]) return false;
  }
  return true;
}

void LOI::ShiftAll(size_t shift)
{
  for (size_t i=0;i<number.size();i++)
    (number[i]) += shift;
}
