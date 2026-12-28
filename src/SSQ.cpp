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
#include <fstream>
#include <iomanip>

#include <Parameter.h>   
#include <SSQ.h>   
#include <QM.h>   
#include <SE.h>   

using namespace std;

size_t SHIFT_QP=10000;
size_t SHIFT_WF=1000;
size_t SHIFT_EXT=100;

size_t HP=0;

size_t NTQP = 3;
size_t ATQP[2] = {0,0};

char bias[256];

SSQ::SSQ(QM* iqm)
{
  qm = iqm;
}

SSQ::~SSQ()
{
}


void SSQ::Run()
{

    cout << "Symbolic Second Quantization"<<endl;
    SE se(SE_1PP);
    se.SetOrder(size_t(2),"NONE");
    se.GetSums(1); // ! excitation coupled to ionization
    //if (strncasecmp(option,"SUMS",4)==0) se.GetSums(nexmax);
    //else if (strncasecmp(option,"CODE",4)==0) se.GetCode(nexmax);
    //else se.GetMatrices(nexmax);
    /*
  }
  */
}


