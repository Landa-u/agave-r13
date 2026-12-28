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
// Kroenecker delta chain
#ifndef AGV_KDC_H
#define AGV_KDC_H

#include <vector>

using namespace std;

class KD;

class KDC
{
  public:
    KDC(void);
    KDC(KDC*);
    ~KDC(void);

    vector<KD*> kd;

    void Clear(void);
    void AddKD(KD*);
    void Print(void);
    void Delete(size_t);
    void Copy(KDC*);
    void MultiplyKDC(KDC*);
    size_t Size(void);
    void Simplify(void);
    void Permute(vector<string>,vector<string>);
    bool ContainsDelta(string,string);
};

#endif // AGV_KDC_H
