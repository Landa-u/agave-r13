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
// Linear combination of sums of Kroenecker delta chains
#ifndef AGV_LCSUMKDC_H
#define AGV_LCSUMKDC_H

#include <vector>
#include <string>

using namespace std;

class SumKDC;
class SQC;

class LCSumKDC
{
  public:
    LCSumKDC(void);
   ~LCSumKDC(void);

    vector<SumKDC*> sumkdc;
    vector<double> weight;

    void Clear(void);
    void AddSumKDC(SumKDC*,double);
    void AddSQCIndex(SQC*);
    void Print(void);
    size_t Size(void);
    void Simplify(bool);
    //void Scale(double);
    void Copy(LCSumKDC*);
    void MultiplyLCSumKDC(LCSumKDC*);
    void SQCScaleWeight(SQC*);
    void AddLCSumKDC(LCSumKDC*);
    void NullifyDelta( string, string );
    void NullifyDeltaPair( string, string , string, string);

  protected:

    void SimplifySingles(void);
    void SimplifyPairs(bool);
};

#endif // AGV_LCSUMKDC_H
