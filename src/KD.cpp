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
#include <string>
#include <fstream>
#include <iostream>

#include <KD.h>

using namespace std;

KD::KD(string i, string j)
{
  a = i;
  b = j;
}

void KD::Print()
{
  cout<<"\\delta_{"<<a<<","<<b<<"}";
}

bool KD::IsAssessable()
{
  // Same index or different type
  if ((a==b)||(a[0]!=b[0])) return true;
  else return false;
}

size_t KD::Value()
{
  if (IsAssessable()) 
  {
    if (a==b) return size_t(1);
    else if (a[0]!=b[0]) return size_t(0);
  }
  else 
  {
    cout << "WARNING: Asked value of non assessable delta" <<endl;
    return size_t(999);
  }
  return size_t(999);
}

bool KD::IsEqual(KD* other)
{
  bool is_equal;

  is_equal = false;
  if ((a==other->a)&&(b==other->b)) is_equal = true;
  if ((b==other->a)&&(a==other->b)) is_equal = true;
  return is_equal;
}


void KD::SubstituteIndex(string prev,string current)
{
  if (a==prev) a = current;
  if (b==prev) b = current;
}

