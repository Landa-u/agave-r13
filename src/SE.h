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
// Self energy 
#ifndef AGV_SE_H
#define AGV_SE_H

#define SE_1PP    0
#define SE_2PP    1
#define SE_EP     2
#define SE_NTYPES 3

#include <vector>

using namespace std;

class LCPLCGM;
//class PLCGM;

class SE
{
  public:
    SE(size_t);
   ~SE(void);

    size_t kind;
    LCPLCGM* lcplcgm;

    //void Print(void);
    void SetOrder(size_t,const char*);
    void GetSums(size_t);
    /*
    void GetCode(size_t);
    void GetMatrices(size_t);
    */
    void BuildPLCGMs(void);

  protected:

    size_t order;
    /*
    void Kernel(LCPLCGM*,size_t);
    void B(LCPLCGM*,size_t);
    void CodeD(std::ofstream&);
    */
};

#endif // AGV_SE_H
