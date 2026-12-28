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
// Second quantization chain
#ifndef AGV_SQC_H
#define AGV_SQC_H

#include <vector>

using namespace std;

class SQEO;
class LCKDC;

class SQC
{
  public:
    SQC(void);
    SQC(SQC*);
   ~SQC(void);

    vector<SQEO*> a;

    void Clear(void);
    void AddSQEO(SQEO*);
    void MultiplySQEO(SQEO*,bool);
    void MultiplySQC(SQC*,bool);
    void HFExpectationValue(LCKDC*,double);
    int NumberOfCreators(void);
    int NumberOfAnihilators(void);
    int NumberOfFermiCreators(void);
    int NumberOfFermiAnihilators(void);
    size_t Size(void);
    size_t SizeQP(size_t);
    size_t NumberOfCreatorsQP(size_t);
    size_t NumberOfParticles(void);
    void Print(void);
    //void PrintKind(void);
    void Copy(SQC*);
    void Adjoint(void);

};

#endif // AGV_SQC_H
