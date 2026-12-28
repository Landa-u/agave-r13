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
#include <string.h>

#include <iostream>
#include <fstream>

#include <SSQ.h>
#include <SE.h>
#include <LCPLCGM.h>
#include <GM.h>
#include <LCGM.h>
#include <PLCGM.h>
/*
#include <LCSumKDC.h>
#include <LCSQC.h>
*/

using namespace std;

SE::SE(size_t ikind)
{
  kind = ikind;
  order = 0;
  lcplcgm = new LCPLCGM();
  cout << "CONSTRUCTOR OF SE READY"<<endl;
}

SE::~SE()
{
  delete lcplcgm;
}

void SE::SetOrder(size_t n,const char* ibias)
{
  order = n;
  strcpy(bias,ibias);
  BuildPLCGMs();
  cout << "ORDER SET TO "<<order<<endl;
}

void SE::GetSums(size_t nexmax)
{
  cout << "GetSums for order "<<order<<endl;
  //rfm if (order<1) return;
  lcplcgm->GetSums(nexmax);
  cout << "GetSums OK"<<endl;
}

/*
void SE::GetMatrices(size_t nexmax)
{
  lcplcgm->GetMatrices(kind,nexmax);
}
*/

void SE::BuildPLCGMs()
{
  cout << "BUILDING "<<endl;
  lcplcgm->Clear();

  // AVA + AFA
  if(strncasecmp(bias,"P3",2)!=0) 
  {
    LCGM lcgm = LCGM();
    cout << "AFA"<<endl;
    for (size_t i=0;i<=order;i++)
    {
      cout << "AFA TERM "<<i<<endl;
      GM gm = GM(kind,GM_AFA,size_t(order)-i,i);
      lcgm.AddGM( &gm , 1.0 );
    }
    /*
    cout << "AVA"<<endl;
    for (size_t i=0;i<order;i++)
    {
      cout << "AVA TERM "<<i<<endl;
      GM gm = GM(kind,GM_AVA,order-i-1,i);
      lcgm.AddGM( &gm , 1.0 );
    }
    */
    if (lcgm.Size()>0)
    {
      PLCGM p = PLCGM( kind );
      p.AddLCGM( &lcgm );
      lcplcgm->AddPLCGM( &p , 1.0 );
    }
    lcplcgm->Print();
  }
  return; 

}

/*
void SE::GetCode(size_t nexmax)
{

}
*/
