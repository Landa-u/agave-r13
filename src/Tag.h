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
// Tags for individual terms in sums: integral, coefficient or other
#ifndef AGV_TAG_H
#define AGV_TAG_H

#define VERI_TAG  0
#define UERI_TAG  1
#define H_INTEGRAL_TAG  2
#define COEFFICIENT_TAG 3
#define EPSILON_TAG     4
#define NTAG            5

#include <string>
#include <vector>

using namespace std;

class Tag
{
  public:
    Tag(size_t,vector<string>,size_t iorder, size_t nex);
    Tag(Tag*);

    size_t type;
    size_t order;
    size_t number_of_excitations;
    vector<string> label;

    void Print(void);
    //void Code(std::ofstream&);
    void Copy(Tag*);
    bool IsEqual(Tag*,double*);
    bool IsSimilar(Tag*);
    bool NullTag(void);
    //bool SpinOK(void);
    void SubstituteIndex(string,string);
    void Permute(vector<string>,vector<string>);
    bool IsEqualCoefficient(Tag*,double*);
    bool IsSimilarCoefficient(Tag*);
    bool IsEqualEpsilon(Tag*);
    bool IsSimilarEpsilon(Tag*);
};

#endif // AGV_TAG_H
