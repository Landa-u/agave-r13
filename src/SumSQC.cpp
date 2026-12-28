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
#include <stdio.h>

#include <iostream>

#include <SSQ.h>
#include <SumSQC.h>
#include <SQC.h>
#include <SQEO.h>
#include <KDC.h>
#include <SumKDC.h>
#include <LCKDC.h>
#include <LCSumKDC.h>
#include <Tag.h>

using namespace std;

SumSQC::SumSQC()
{
  sqc = new SQC();
  index.clear();
  tag.clear();
}
SumSQC::~SumSQC()
{
  delete sqc;
  index.clear();
  tag.clear();
}

void SumSQC::AddIndex(char iset, size_t id,size_t qp)
{
  char cstr[200];
  sprintf(cstr,"%c%d",iset,id+qp*SHIFT_QP);
  string str = cstr;
  index.push_back( str );
}

void SumSQC::AddOperator(char itype, char iset, size_t id, size_t qp)
{
  SQEO o(itype,iset,id,qp);
  sqc->AddSQEO(&o);
}

void SumSQC::Print()
{
  if (index.size()>0)
  {
    cout << " Sum_{";
    for (size_t i=0;i<index.size();i++)
    {
      cout << index[i];
      if (i<index.size()-1) cout << ",";
    }
    cout << "} ";
  }
  for (size_t i=0;i<tag.size();i++)
    tag[i]->Print();
  sqc->Print();
  cout << endl;
}

void SumSQC::HFExpectationValue(LCSumKDC* lcskdc,double w)
{
  LCKDC lckdc = LCKDC();
  sqc->HFExpectationValue(&lckdc,w);
  GenerateLCSumKDC(&lckdc,lcskdc);
}

void SumSQC::GenerateLCSumKDC(LCKDC *lckdc,LCSumKDC* lcskdc)
{
  for (size_t i=0;i<lckdc->Size();i++)
  {
    SumKDC skdc = SumKDC();
    GenerateSumKDC(lckdc->kdc[i],&skdc);
    lcskdc->AddSumKDC( &skdc, lckdc->weight[i] );
  }
}

void SumSQC::GenerateSumKDC(KDC *kdc, SumKDC* skdc)
{
  for (size_t i=0;i<tag.size();i++)
  {
    Tag t1 = Tag(tag[i]->type,tag[i]->label,
                 tag[i]->order,tag[i]->number_of_excitations);
    skdc->AddTag( &t1 );
  }
  skdc->SetKDC(kdc);
  for (size_t i=0;i<index.size();i++)
    skdc->AddIndex(index[i]);
}

void SumSQC::MultiplySQEO( SQEO* o, bool right )
{
  sqc->MultiplySQEO( o ,right);
}

void SumSQC::AddTag(Tag *t)
{
  tag.push_back ( new Tag(t) );
}

void SumSQC::Copy(SumSQC* other)
{
  size_t i;

  sqc->Copy( other->sqc );
  index.clear();
  for (i=0;i<other->index.size();i++) 
    index.push_back( other->index[i] );
  tag.clear();
  for (i=0;i<other->tag.size();i++) 
  {
    tag.push_back( new Tag(other->tag[i]->type, 
                           other->tag[i]->label, 
                           other->tag[i]->order,
                           other->tag[i]->number_of_excitations
                           ));
  }
}

