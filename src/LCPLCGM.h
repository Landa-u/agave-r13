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
#ifndef C_LCPLCGM_H
#define C_LCPLCGM_H

#include <vector>

using namespace std;

//class LCGM;
class PLCGM;

class LCPLCGM
{
  public:
    LCPLCGM(void);
   ~LCPLCGM(void);

    vector<PLCGM*> plcgm;
    vector<double> weight;

    void Clear(void);
    void Print(void);
    void AddPLCGM(PLCGM*,double);
    /*
    void AddLCPLCGM(LCPLCGM*);
    void MultiplyLCPLCGM(LCPLCGM*,bool);
    void MultiplyLCGM(LCGM*,bool);
    void Scale(double);
    */
    void GetSums(size_t);
    /*
    void GetMatrices(size_t,size_t);
    void GetUnique(PLCGM*);
    size_t Size(void);
    */
};

#endif
