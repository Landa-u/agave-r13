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
#include <iostream>

#include <LOLOI.h>
#include <LOI.h>
#include <Math.h>

using namespace std;

LOLOI::LOLOI()
{
  Clear();
}
LOLOI::~LOLOI()
{
  Clear();
}

void LOLOI::Clear()
{
  for (size_t i=0;i<loi.size();i++)
    delete loi[i];
  loi.clear();
}

void LOLOI::Print()
{
  cout << "LOLOI::Print "<<endl;
  cout << "No. terminos "<<loi.size()<<endl;
  for (size_t i=0;i<loi.size();i++)
    loi[i]->Print();
}

void LOLOI::Copy(LOLOI* src)
{
  loi.clear();
  for (size_t i=0;i<src->Size();i++)
  {
    LOI item = LOI();
    item.Copy( src->loi[i] );
    loi.push_back( new LOI(&item) );
  }
}

void LOLOI::AddLOI(LOI* l)
{
  loi.push_back( new LOI(l) );
}

size_t LOLOI::Size()
{
  return loi.size();
}

void LOLOI::BuildLOLOIFromPermutations(LOLOI* loloi, size_t n)
{
  loloi->Clear();
  if (n<1) return;

  if (n==1)
  {
    LOI item = LOI();
    item.AppendNumber( 1 );
    loloi->AddLOI( &item );
  }
  else
  {
    // Build minor permutations
    LOLOI minor = LOLOI();
    BuildLOLOIFromPermutations(&minor,n-1);
    loloi->Copy( &minor );
    // Extend with n
    size_t nref = loloi->Size();
    for (size_t i=0;i<nref;i++) 
    {
      // Insertions on original to create news
      for (size_t j=0;j<n-1;j++)
      {
        LOI item = LOI();
        item.Copy( loloi->loi[i] );
        item.InsertNumber( n , j );
        loloi->AddLOI( &item );
      }
      // Extend original
      loloi->loi[i]->AppendNumber( n );
    }
  }
}

void LOLOI::BuildFromOptions(LOLOI* loloi, size_t n, size_t m)
{
  loloi->Clear();
  if (m<=1)
  {
    for (size_t i=0;i<n;i++)
    {
      LOI item = LOI();
      item.AppendNumber( i );
      loloi->AddLOI( &item );
    }
  }
  else
  {
    // Build minor permutations
    LOLOI minor = LOLOI();
    BuildFromOptions(&minor,n,m-1);
    // Extend with n
    size_t nref = minor.Size();
    for (size_t i=0;i<nref;i++) 
    {
      // Insertions on original to create news
      for (size_t j=0;j<n;j++)
      {
        LOI item = LOI();
        item.Copy( minor.loi[i] );
        item.AppendNumber( j );
        loloi->AddLOI( &item );
      }
    }
  }
}

void LOLOI::BuildLOLOIFromCombinations(LOLOI* loloi, size_t n, size_t m)
{
  loloi->Clear();
  if (m==1)
  {
    for (size_t i=0;i<n;i++)
    {
      LOI item = LOI();
      item.AppendNumber( i );
      loloi->AddLOI( &item );
    }
  }
  else
  {
    // Build minor permutations
    LOLOI minor = LOLOI();
    BuildFromOptions(&minor,n,m-1);
    // Extend with n
    size_t nref = minor.Size();
    for (size_t i=0;i<nref;i++) 
    {
      // Insertions on original to create news
      for (size_t j=0;j<n;j++)
      {
        LOI item = LOI();
        item.Copy( minor.loi[i] );
        if (item.Ascending())
	{
	  if (!item.Contains(j)) 
	  {
            item.AppendNumber( j );
            if (item.Ascending())
	    {
              loloi->AddLOI( &item );
	    }
	  }
	}
      }
    }
  }
}

void LOLOI::ShiftAll(size_t shift)
{
  for (size_t i=0;i<loi.size();i++)
    loi[i]->ShiftAll(shift);
}
