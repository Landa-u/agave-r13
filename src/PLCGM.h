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
// Product of linear combinations of Green matrices
#ifndef AGV_PLCGM_H
#define AGV_PLCGM_H

#include <vector>

using namespace std;

class GM;
class LCGM;
class LCSQC;
class LCSumKDC;

class PLCGM
{
  public:
    PLCGM(size_t);
    PLCGM(PLCGM*);
   ~PLCGM(void);

    size_t kind;
    vector<LCGM*> lcgm;

    void Clear(void);
    void Print(void);
    /*
    void Copy(PLCGM*);
    */
    void AddLCGM(LCGM*);
    /*
    void MultiplyPLCGM(PLCGM*,bool);
    void MultiplyLCGM(LCGM*,bool);
    */
    void GetSum(LCSumKDC*,size_t);
    /*
    void GetMatrices(size_t,LCGM*,LCSumKDC*[4][4] );
    size_t Size(void);
    size_t Order(void);
    void GetCode(size_t,std::ofstream&,std::ofstream&);
    */
    void PrepareSQChains(LCSQC*,size_t,size_t,size_t,size_t);
    void GetSQChain(LCSQC*,size_t,size_t*,bool,size_t);
    void SQChainsLeft(size_t,GM*,LCSQC*,size_t*,bool);
    void SQChainsRight(size_t,GM*,LCSQC*,size_t*,bool);
};

#endif // AGV_PLCGM_H
