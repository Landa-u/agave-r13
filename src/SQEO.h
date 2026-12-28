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
// Second quantization elementary operator
#ifndef AGV_SQEO_H
#define AGV_SQEO_H

#define ANIHILATOR 0
#define CREATOR    1

#include <string>

using namespace std;

class SQEO
{
  public:
    SQEO(char,char,size_t,size_t);
    SQEO(SQEO*);

    int type;   // Anihilator or creator
    size_t id;     // Number identificator
    size_t tqp;     // Number identificator
    char set;  // Hole (occupied) or particle (virtual)

    //size_t Id(void);
    bool IsCreator(void);
    bool IsVirtual(void);
    bool IsOccupied(void);
    bool FermiCreator(void);
    bool FermiAnihilator(void);
    string Label(void);
    void Print(void);
    void Adjoint(void);
};

#endif // AGV_SQEO_H
