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
// Green matrix
#ifndef AGV_GM_H
#define AGV_GM_H

#define GM_AFA 0
#define GM_AVA 1
#define GM_AVF 2
#define GM_FVA 3
#define GM_FFF 4
#define GM_FVF 5
#define GM_NTYPES 6

#include <iostream>

using namespace std;

class SQC;
class LCSumKDC;

class GM
{
  public:

    GM(size_t,size_t,size_t,size_t);
    GM(GM*);

    size_t Kind(void);
    size_t Type(void);
    size_t Order(void);
    size_t LeftOrder(void);
    size_t RightOrder(void);
    void GetSum(SQC*,SQC*,LCSumKDC*);
    void Copy(GM*);
    void Print(void);
    //bool IsEqual(GM*);

    size_t kind;
    size_t type;
    size_t order_left;
    size_t order_right;
};

#endif // AGV_GM_H
