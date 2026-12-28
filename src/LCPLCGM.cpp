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
// Linear combination of products of linear combinations of Green matrices
#include <iostream>
#include <fstream>

#include <LCPLCGM.h>
#include <SE.h>
#include <PLCGM.h>
//#include <LCGM.h>
#include <LCSumKDC.h>

using namespace std;

LCPLCGM::LCPLCGM()
{
  Clear();
}

LCPLCGM::~LCPLCGM()
{
  Clear();
}

void LCPLCGM::Clear()
{
  for (size_t i=0;i<plcgm.size();i++)
    delete plcgm[i];
  plcgm.clear();
  weight.clear();
}

void LCPLCGM::Print()
{
  for (size_t i=0;i<plcgm.size();i++)
  {
    if (i>0) cout << " + ";
    plcgm[i]->Print();
  }
}

void LCPLCGM::AddPLCGM(PLCGM* g, double w)
{
  plcgm.push_back( new PLCGM(g) );
  weight.push_back( w );
}



void LCPLCGM::GetSums(size_t nexmax)
{
  cout << "=== 1 ==="<<endl;
  Print();
  cout << "=== 2 ==="<<endl;
  LCSumKDC slcskdc = LCSumKDC();
  cout << "=== 3 ==="<<endl;
  for (size_t i=0;i<plcgm.size();i++)
  {
    cout << "Working "<<plcgm.size()-1-i<<" of "<<plcgm.size()<<endl;
    plcgm[plcgm.size()-i-1]->Print();
    cout << endl;
    LCSumKDC lcskdc = LCSumKDC();
    plcgm[plcgm.size()-i-1]->GetSum(&lcskdc,nexmax);
    lcskdc.Simplify(true);
    slcskdc.AddLCSumKDC( &lcskdc ); 
  }
  cout << "=== 4 ==="<<endl;
  slcskdc.Simplify(true);
  cout << "=== 5 ==="<<endl;
  slcskdc.Print();
  cout << "=== 6 ==="<<endl;
}

