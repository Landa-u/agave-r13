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
#include <math.h>

#include <iostream>

#include <SSQ.h>
#include <SQO.h>
#include <SumSQC.h>
#include <SumKDC.h>
#include <LCSumKDC.h>
#include <SQEO.h>
#include <SQC.h>
#include <Tag.h>

SQO::SQO()
{
  Clear();
}
SQO::~SQO()
{
  Clear();
}

void SQO::Clear()
{
  for (size_t i=0;i<sumsqc.size();i++)
    delete sumsqc[i];
  sumsqc.clear();
  weight.clear();
}



void SQO::SetAsMPV()
{
  Clear();
  AddMPV();
}

void SQO::AddMPV()
{
  char t[3] = "hp";

  // Bielectronic terms
  int m = 0;
  for (int itqp=0;itqp<NTQP;itqp++)
  {
    for (int jtqp=0;jtqp<NTQP;jtqp++)
    {
      for (int i=0;i<2;i++)
      {
        for (int j=0;j<2;j++)
        {
          for (int k=0;k<2;k++)
          {
            for (int l=0;l<2;l++)
            {
              sumsqc.push_back( new SumSQC() );
              if (itqp==jtqp) weight.push_back( 0.25 );
	      else weight.push_back( 0.5 );
              sumsqc[m]->AddOperator('+',t[i],size_t(0),itqp);  // p
              sumsqc[m]->AddOperator('+',t[j],size_t(1),jtqp);  // q
              sumsqc[m]->AddOperator('-',t[k],size_t(2),jtqp);  // r 
              sumsqc[m]->AddOperator('-',t[l],size_t(3),itqp);  // s
              sumsqc[m]->AddIndex(t[i],size_t(0),itqp); 
              sumsqc[m]->AddIndex(t[j],size_t(1),jtqp); 
              sumsqc[m]->AddIndex(t[k],size_t(2),jtqp); 
              sumsqc[m]->AddIndex(t[l],size_t(3),itqp); 
              vector<string> lab;
              lab.clear();
              lab.push_back( sumsqc[m]->index[0] ); //p
              lab.push_back( sumsqc[m]->index[1] ); //q
              lab.push_back( sumsqc[m]->index[3] ); //r
              lab.push_back( sumsqc[m]->index[2] ); //s
              if (itqp==jtqp) 
		sumsqc[m]->AddTag( new Tag( VERI_TAG,lab,0,0) );
	      else sumsqc[m]->AddTag( new Tag( UERI_TAG,lab,0,0) );
              m++;
            }
          }
        }
      }

      // Remove Hartree-Fock interaction
      for (int i=0;i<2;i++)
      {
        for (int j=0;j<2;j++)
        {
          sumsqc.push_back( new SumSQC() );
          weight.push_back( -1.0 );
          sumsqc[m]->AddOperator('+',t[i],size_t(0),itqp);  // p
          sumsqc[m]->AddOperator('-',t[j],size_t(2),itqp);  // r
          sumsqc[m]->AddIndex(t[i],size_t(0),itqp); 
          sumsqc[m]->AddIndex('h' ,size_t(1),jtqp); 
          sumsqc[m]->AddIndex(t[j],size_t(2),itqp); 
          vector<string> lab;
          lab.push_back( sumsqc[m]->index[0] ); // p
          lab.push_back( sumsqc[m]->index[1] ); // q
          lab.push_back( sumsqc[m]->index[2] ); // r
          lab.push_back( sumsqc[m]->index[1] ); // s=q
          if (itqp==jtqp) 
	    sumsqc[m]->AddTag( new Tag( VERI_TAG,lab,0,0) );
          else sumsqc[m]->AddTag( new Tag( UERI_TAG,lab,0,0) );
          m++;
        }
      }
    }
  }
}

void SQO::SetAsSuperFockSQC(SQC* sqc)
{
  sumsqc.push_back( new SumSQC() );
  weight.push_back( 1.0 );
  vector<string> lab;
  for (size_t i=0;i<sqc->Size();i++)
    lab.push_back( sqc->a[i]->Label() );
  Tag t1( EPSILON_TAG,lab,sqc->Size(),1);
  sumsqc[0]->AddTag( &t1 );
  for (size_t j=0;j<sqc->Size();j++)
    sumsqc[0]->MultiplySQEO(sqc->a[j],true);
}



void SQO::HFExpectationValue(LCSumKDC* lcskdc)
{
  for (size_t i=0;i<sumsqc.size();i++)
    sumsqc[i]->HFExpectationValue(lcskdc,weight[i]);
}


void SQO::Copy(SQO* other)
{
  Clear();
  AddSQO(other);
}

void SQO::AddSQO(SQO* other)
{
  for (size_t i=0;i<other->Size();i++)
  {
    sumsqc.push_back( new SumSQC() );
    sumsqc[sumsqc.size()-1]->Copy( other->sumsqc[i] );
    weight.push_back( other->weight[i] );
  }
}

void SQO::MultiplySQC(SQC* sqc,bool right)
{
  size_t i,j,n;

  n = sqc->a.size();

  if (right)
  {
    for (i=0;i<sumsqc.size();i++)
      for (j=0;j<n;j++)
        sumsqc[i]->sqc->MultiplySQEO(sqc->a[j],true);
  }
  else
  {
    for (i=0;i<sumsqc.size();i++)
      for (j=0;j<n;j++)
        sumsqc[i]->sqc->MultiplySQEO(sqc->a[n-1-j],false);
  }
}

// (sqc)(this)-(this)(sqc)
void SQO::Conmute(SQC* sqc, bool other_first, bool use_adjoint)
{
  SQC adj = SQC();
  adj.Copy( sqc );
  if (use_adjoint) adj.Adjoint();

  SQO other = SQO();
  other.Copy(this);
  other.MultiplySQC( &adj , false );

  for (size_t i=0;i<weight.size();i++)
    weight[i] *= -1.0;
  MultiplySQC(&adj,true);

  AddSQO(&other);

  if (!other_first)
  {
    for (size_t i=0;i<weight.size();i++)
      weight[i] *= -1.0;
  }
}

// (sqc)+(this)+(this)(sqc)+
void SQO::Anticonmute(SQC* sqc, bool use_adjoint)
{
  SQC adj = SQC();
  adj.Copy( sqc );
  if (use_adjoint) adj.Adjoint();

  SQO other = SQO();
  other.Copy(this);
  other.MultiplySQC( &adj , false );
  MultiplySQC(&adj,true);
  AddSQO(&other);
}

size_t SQO::Size()
{
  return sumsqc.size();
}

void SQO::ApplyOrderWaveFunction(size_t floor, size_t order, size_t nex, 
		                 bool right, bool dosum)
{
  if ((order<1)||(nex<1)) return;
  size_t i;
  SQO *other = new SQO();
  SQO *ref = new SQO();
  ref->Copy( this );
  Clear();

  // Pure terms to any number of excitations
  for (size_t itqp=0;itqp<NTQP;itqp++)
  {
    other->Copy( ref );
    //other->Scale( pow(0.5,2*nex-2) );
    for (size_t m=0;m<other->sumsqc.size();m++)
    {
      if (dosum)
      {
        if (nex==2) other->weight[m] *= 0.25; //FIXME, the other exc levels
        for (i=0;i<nex;i++)
        {
          other->sumsqc[m]->AddIndex('p',size_t(floor+nex+i),itqp); 
          other->sumsqc[m]->AddIndex('h',size_t(floor+i),itqp); 
        }
        size_t n = other->sumsqc[m]->index.size() - 2*nex;
        vector<string> lab;
        lab.clear();
        for (i=0;i<nex;i++)
          lab.push_back( other->sumsqc[m]->index[n+2*i+1] );
        for (i=0;i<nex;i++)
          lab.push_back( other->sumsqc[m]->index[n+2*i] );
        Tag t1( COEFFICIENT_TAG,lab,order,nex);
        other->sumsqc[m]->AddTag( &t1 );
        lab.clear();
      }
      if (right)
      {
        for (i=0;i<nex;i++)
        {
          SQEO o1('+','p',size_t(floor+nex+i),itqp);
          other->sumsqc[m]->MultiplySQEO( &o1, true); 
          SQEO o2('-','h',size_t(floor+i),itqp);
          other->sumsqc[m]->MultiplySQEO( &o2 , true); 
        }
      }
      else
      {
        for (i=0;i<nex;i++)
        {
          SQEO o1('-','p',size_t(floor+nex+i),itqp);
          other->sumsqc[m]->MultiplySQEO( &o1, false); 
          SQEO o2('+','h',size_t(floor+i),itqp);
          other->sumsqc[m]->MultiplySQEO( &o2, false); 
        }
      }
    }
    AddSQO( other );
  }

  // Mixed doubles
  if (nex==2)
  {
    for (size_t itqp=0;itqp<NTQP;itqp++)
    {
      for (size_t jtqp=0;jtqp<NTQP;jtqp++)
      {
	if (jtqp==itqp) continue;
        other->Copy( ref );
        for (size_t m=0;m<other->sumsqc.size();m++)
        {
          if (dosum)
          {
            other->sumsqc[m]->AddIndex('p',size_t(floor+2),itqp); 
            other->sumsqc[m]->AddIndex('h',size_t(floor+0),itqp); 
            other->sumsqc[m]->AddIndex('p',size_t(floor+3),jtqp); 
            other->sumsqc[m]->AddIndex('h',size_t(floor+1),jtqp); 
            size_t n = other->sumsqc[m]->index.size() - 4;
            vector<string> lab;
            lab.clear();
            lab.push_back( other->sumsqc[m]->index[n+1] );
            lab.push_back( other->sumsqc[m]->index[n+3] );
            lab.push_back( other->sumsqc[m]->index[n+0] );
            lab.push_back( other->sumsqc[m]->index[n+2] );
            Tag t1( COEFFICIENT_TAG,lab,order,2);
            other->sumsqc[m]->AddTag( &t1 );
            lab.clear();
          }
          if (right)
          {
            SQEO o1('+','p',size_t(floor+2),itqp);
            other->sumsqc[m]->MultiplySQEO( &o1, true); 
            SQEO o2('-','h',size_t(floor+0),itqp);
            other->sumsqc[m]->MultiplySQEO( &o2 , true); 
            SQEO o3('+','p',size_t(floor+3),jtqp);
            other->sumsqc[m]->MultiplySQEO( &o3, true); 
            SQEO o4('-','h',size_t(floor+1),jtqp);
            other->sumsqc[m]->MultiplySQEO( &o4 , true); 
          }
          else
          {
            SQEO o1('-','p',size_t(floor+2),itqp);
            other->sumsqc[m]->MultiplySQEO( &o1, false); 
            SQEO o2('+','h',size_t(floor+0),itqp);
            other->sumsqc[m]->MultiplySQEO( &o2, false); 
            SQEO o3('-','p',size_t(floor+3),jtqp);
            other->sumsqc[m]->MultiplySQEO( &o3, false); 
            SQEO o4('+','h',size_t(floor+1),jtqp);
            other->sumsqc[m]->MultiplySQEO( &o4, false); 
	  }
        }
        AddSQO( other );
      }
    }
  }
}

