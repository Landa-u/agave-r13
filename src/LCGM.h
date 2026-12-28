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
#ifndef AGV_LCGM_H
#define AGV_LCGM_H

#include <vector>

using namespace std;

class GM;
class SQC;
class LCSumKDC;

class LCGM
{
  public:
    LCGM(void);
    LCGM(LCGM*);
   ~LCGM(void);

    vector<GM*> gm;
    vector<double> weight;

    void Clear(void);
    void Print(void);
    void Copy(LCGM*);
    void AddGM(GM*,double);
    /*
    void AddLCGM(LCGM*);
    void Scale(double);
    */
    void GetSum(SQC*,SQC*,LCSumKDC*);
    //bool IsEqual(LCGM*);
    size_t Size(void);
    //size_t Order(void);
};

#endif // AGV_LCGM_H
