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
// Linear combination of Kroenecker delta chains
#include <iostream>

#include <LCKDC.h>
#include <KDC.h>

using namespace std;

LCKDC::LCKDC()
{
  Clear();
}

LCKDC::~LCKDC()
{
  Clear();
}

void LCKDC::Clear()
{
  for (size_t i=0;i<kdc.size();i++)
    delete kdc[i];
  kdc.clear();
  weight.clear();
}

void LCKDC::Print()
{
  for (size_t i=0;i<kdc.size();i++)
    kdc[i]->Print();
}

void LCKDC::AddKDC(KDC* c, double w)
{
  kdc.push_back( new KDC(c) );
  weight.push_back( w );
}

size_t LCKDC::Size()
{
  return kdc.size();
}
