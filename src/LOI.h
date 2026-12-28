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
// List of integers
#ifndef AGV_LOI_H
#define AGV_LOI_H

#include <vector>

using namespace std;

class LOI
{
  public:
    LOI(void);
   ~LOI(void);
    LOI(LOI*);

    vector<size_t> number;

    bool Contains(size_t);
    bool Ascending(void);

    void Clear(void);
    void AppendNumber(size_t);
    void InsertNumber(size_t,size_t);
    size_t GetNumber(size_t);
    void Copy(LOI*);
    void Print(void);
    void ShiftAll(size_t);
    size_t Size(void);
    double PermutationSign(void);
};

#endif // AGV_LOI_H
