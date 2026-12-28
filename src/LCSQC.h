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
// Linear combination of second quantization chains
#ifndef C_LCSQC_H
#define C_LCSQC_H

#include <vector>
#include <fstream>

using namespace std;

class SQC;

class LCSQC
{
  public:
    LCSQC(void);
   ~LCSQC(void);

    vector<SQC*> sqc;
    vector<double> weight;

    void Clear(void);
    void Print(void);
    void AddSQC(SQC*,double);
    void AddLCSQC(LCSQC*);
    void MultiplyLCSQC(LCSQC*,bool);
    size_t Size(void);
    void Copy(LCSQC*);
    void Delete(size_t);
};

#endif
