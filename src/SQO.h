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
// Second quantization operator (generic case: Hamiltonian and others)
#ifndef AGV_SQO_H
#define AGV_SQO_H

#include <vector>

using namespace std;

class SumSQC;
class SQC;
class SQEO;
class LCSumKDC;
class Tag;

class SQO
{
  public:
    SQO(void);
   ~SQO(void);

    vector<SumSQC*> sumsqc;
    vector<double> weight;

    void Clear(void);
   /*
    void Nullify(void);
    void SetAsHamiltonian(void);                 // Hamiltonian operator 
    void SetAsHamiltonianAlt(void);   
    void SetAsFock(void);                        // Fock operator
    */
    void SetAsMPV(void);                         // Moller-Plesset fluctuation
    void AddMPV(void);    
    void SetAsSuperFockSQC(SQC*); 
    /*
    void MultiplySQEO(SQEO*,bool);
    void Print(void);
    */
    void HFExpectationValue(LCSumKDC*);
    //void AddTag(Tag*);
    void Copy(SQO*);
    void AddSQO(SQO*);
    void MultiplySQC(SQC*,bool);
    void Conmute(SQC*,bool,bool);
    void Anticonmute(SQC*,bool);
    //void Scale(double);
    size_t Size(void);
    void ApplyOrderWaveFunction(size_t,size_t,size_t,bool,bool);
};

#endif // AGV_SQO_H
