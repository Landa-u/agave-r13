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
// Linear combination of Kroenecker delta chains
#ifndef AGV_LCKDC_H
#define AGV_LCKDC_H

#include <vector>

using namespace std;

class KDC;

class LCKDC
{
  public:
    LCKDC(void);
   ~LCKDC(void);

    vector<KDC*> kdc;
    vector<double> weight;

    void Clear(void);
    void Print(void);
    void AddKDC(KDC*,double);
    size_t Size(void);
};

#endif // AGV_LCKDC_H
