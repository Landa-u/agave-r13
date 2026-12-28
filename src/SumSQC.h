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
// Sum of second quatization chains
#ifndef AGV_SUMSQC_H
#define AGV_SUMSQC_H

#include <vector>
#include <string>

using namespace std;

class SQC;
class KDC;
class LCKDC;
class SumKDC;
class LCSumKDC;
class SQEO;
class Tag;

class SumSQC
{
  public:
    SumSQC(void);
   ~SumSQC(void);

    SQC* sqc;
    vector<string> index;
    vector<Tag*> tag;

    void AddIndex(char,size_t,size_t);
    void AddOperator(char,char,size_t,size_t);
    void AddTag(Tag*);
    void Print(void);
    void HFExpectationValue(LCSumKDC*,double);
    void GenerateLCSumKDC(LCKDC*,LCSumKDC*);
    void MultiplySQEO(SQEO*,bool);
    void Copy(SumSQC*);
    void GenerateSumKDC(KDC*,SumKDC*);

  protected:
};

#endif // AGV_SUMSQC_H
