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
// Linear combination of Green matrices
#include <iostream>
#include <fstream>

#include <LCGM.h>
#include <SE.h>
#include <SQC.h>
#include <GM.h>
#include <LCSumKDC.h>

using namespace std;

LCGM::LCGM()
{
  Clear();
}

LCGM::LCGM(LCGM* other)
{
  Copy(other);
}

LCGM::~LCGM()
{
  Clear();
}

void LCGM::Clear()
{
  for (size_t i=0;i<gm.size();i++)
    delete gm[i];
  gm.clear();
  weight.clear();
}
void LCGM::Print()
{
  cout << "(";
  for (size_t i=0;i<gm.size();i++)
  {
    if (i>0) cout << " + ";
    gm[i]->Print();
  }
  cout << ")";
}

void LCGM::AddGM(GM* g, double w)
{
  gm.push_back( new GM(g) );
  weight.push_back( w );
}

void LCGM::Copy(LCGM* other)
{
  Clear();
  for (size_t i=0;i<other->Size();i++)
    AddGM( other->gm[i] , other->weight[i] );
}

size_t LCGM::Size()
{
  return gm.size();
}


void LCGM::GetSum(SQC* lsqc,SQC* rsqc,LCSumKDC *lcskdc)
{
  lcskdc->Clear();
  for (size_t i=0;i<Size();i++)
    gm[i]->GetSum(lsqc,rsqc,lcskdc);
  lcskdc->Simplify(false);
}


