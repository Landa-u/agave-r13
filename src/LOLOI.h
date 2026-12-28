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
// List of lists of integers
#ifndef AGV_LOLOI_H
#define AGV_LOLOI_H

#include <vector>

using namespace std;

class LOI;

class LOLOI
{
  public:
    LOLOI(void);
   ~LOLOI(void);

    vector<LOI*> loi;

    void Clear(void);
    void Print(void);
    void Copy(LOLOI*);
    void AddLOI(LOI*);
    void BuildLOLOIFromCombinations(LOLOI*,size_t,size_t);
    void BuildLOLOIFromPermutations(LOLOI*,size_t);
    void BuildFromOptions(LOLOI*,size_t,size_t);
    void ShiftAll(size_t);
    size_t Size(void);
};

#endif // AGV_LOLOI_H
