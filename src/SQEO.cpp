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
#include <string.h>

#include <string>
#include <iostream>

#include <SSQ.h>
#include <SQEO.h>

using namespace std;

SQEO::SQEO(char itype, char iset, size_t iid,size_t qp)
{
  if (itype == '+') type = CREATOR;
  else type = ANIHILATOR;
  set = iset;
  tqp = qp;
  id = iid + tqp*SHIFT_QP;
  if (!IsVirtual()&&!IsOccupied())
    cout << "WARNING: Unable to handle generic labels: p q r s" << endl;
}

SQEO::SQEO(SQEO* other)
{
  type = other->type;
  id = other->id;
  tqp = other->tqp;
  set = other->set;
}

/*
size_t SQEO::Id()
{
  return id;
}
*/

bool SQEO::IsCreator()
{
  return (type==CREATOR);
}
bool SQEO::IsVirtual()
{
  return (set=='p');
}

bool SQEO::IsOccupied()
{
  return (set=='h');
}

bool SQEO::FermiCreator()
{
  return ( (IsVirtual() && type == CREATOR )||
           (IsOccupied() && type == ANIHILATOR) );
};

bool SQEO::FermiAnihilator()
{
  return ( (IsVirtual() && type == ANIHILATOR )||
           (IsOccupied() && type == CREATOR) );
};

string SQEO::Label()
{
  char cstr[200];
  sprintf(cstr,"%c%d",set,id);
  string str = cstr;
  return str;
}

void SQEO::Print()
{
  cout << "a";
  if ( type == CREATOR ) cout << "^{+}";
  cout << "_{" << Label()<<"}";
}

void SQEO::Adjoint()
{
  if (type==CREATOR) type = ANIHILATOR; 
  else if (type==ANIHILATOR) type = CREATOR; 
  else cout << "SQEO::Adjoint, unknown type"<<endl;
}


