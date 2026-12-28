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
#ifndef AGV_SUMKDC_H
#define AGV_SUMKDC_H

#include <vector>
#include <string>

using namespace std;

class KDC;
class Tag;
//class LCSumKDC;

class SumKDC
{
  public:
    SumKDC(void);
    SumKDC(SumKDC*);
   ~SumKDC(void);

    KDC* kdc;
    vector<string> index;
    vector<Tag*> tag;

    void Clear(void);
    void SetKDC(KDC*);
    void AddIndex(string);
    void AddTag(Tag*);
    void Print(bool);
    void Simplify(void);
    //void Spining(LCSumKDC*,size_t);
    void ShiftIndex(size_t,int);
    void ShiftDown(void);
    bool SameKind(SumKDC*,double*,bool);
    bool SimilarKind(SumKDC*);
    bool ContainsDelta(string,string);
    bool AnyNullTag(void);
    void Copy(SumKDC*);
    void MultiplySumKDC(SumKDC*);
    void SubstituteIndex(string,string);
    //void Code(std::ofstream&,string);
    size_t IndexToQP(size_t);

  protected:

    bool SameKDC(SumKDC*);
    bool SameIndexSet(SumKDC*);
    bool SameTag(SumKDC*,double*);
    bool SimilarTag(SumKDC*);
    int IndexInList(string,vector<string>);
    void Beautify(void);
    void Permute(vector<string>);
    void BuildPermutations(LCSumKDC*);
};

#endif // AGV_SUMKDC_H
