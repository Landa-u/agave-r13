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

#include <string>
#include <vector>
#include <iostream>
#include <fstream>

#include <SSQ.h>
#include <Tag.h>
#include <LOI.h>
#include <LOLOI.h>

using namespace std;

Tag::Tag(size_t itype,vector<string> ilabel,size_t iorder, size_t nex)
{
  type = itype;
  order = iorder;
  number_of_excitations = nex;

  label.clear();
  for (size_t i=0;i<ilabel.size();i++)
    label.push_back( ilabel[i] );
}

Tag::Tag(Tag* other)
{
  Copy(other);
}

void Tag::Copy(Tag* other)
{
  type = other->type;
  order = other->order;
  number_of_excitations = other->number_of_excitations;

  label.clear();
  for (size_t i=0;i<other->label.size();i++)
    label.push_back( other->label[i] );
}

void Tag::Print()
{
  if (type==H_INTEGRAL_TAG)
  {
    cout << "h_{";
    for (size_t i=0;i<label.size();i++)
      cout << label[i]<<" ";
    cout << "} ";
  }
  else if (type==VERI_TAG)
  {
    cout << "\\langle ";
    for (size_t i=0;i<label.size();i++)
    {
      cout << label[i];
      if (i==1) cout << "||";
      //else cout << " ";
    }
    cout << "\\rangle ";
  }
  else if (type==UERI_TAG)
  {
    cout << "\\langle ";
    for (size_t i=0;i<label.size();i++)
    {
      cout << label[i];
      if (i==1) cout << "|";
    }
    cout << "\\rangle ";
  }
  else if (type==COEFFICIENT_TAG)
  {
    cout << "c_{";
    for (size_t i=0;i<number_of_excitations;i++)
      cout << label[i];//<<" ";
    cout << "}^{";
    for (size_t i=0;i<number_of_excitations;i++)
      cout << label[number_of_excitations+i];//<<" ";
    cout << "}("<<order<<")";
  }
  else if (type==EPSILON_TAG)
  {
    int side = 1;
    cout << "\\omega+";
    if (HP>0) cout <<label[order-1]; 
    for (size_t i=0;i<order-HP;i++)
    {
      cout <<"\\epsilon_{"<<label[i]<<"}"; 
      if (i<number_of_excitations-1) cout << "+";
      else if (i<order-HP-1) cout << "-";
    }
  }
  else
  {  
    cout << " UNKNOWN TAG TYPE "<<type;
  }
}
 
bool Tag::IsEqual(Tag* other,double *factor)
{
  bool is_equal;

  *factor = 1.0;
  is_equal = false;
  if (other->type==type)
  {
    if (type==H_INTEGRAL_TAG)
    {
      if ((other->label[0]==label[1])&&(other->label[1]==label[0])) is_equal = true;
      if ((other->label[1]==label[1])&&(other->label[0]==label[0])) is_equal = true;
    }
    else if ((type==VERI_TAG)||(type==UERI_TAG))
    {
      vector<bool> used;
      used.clear();
      for (size_t i=0;i<4;i++)
      {
        is_equal = false;
        for (size_t k=0;k<4;k++)
          used.push_back( false );
        for (size_t j=0;j<4;j++)
        {
          if ((label[i]==other->label[j])&&(!used[j]))
          {
            is_equal = true;
            used[j] = true;
            break;
          }
        }
        if (!is_equal) break;
      }
      // Same set = ok, but same absolute integral value?
      if (is_equal)
      { 
        is_equal = false;
        // Check for same partner
        vector<size_t> pos;
        vector<bool> used;
        used.clear();
        pos.clear();
        for (size_t i=0;i<4;i++)
          used.push_back( false );

        for (size_t i=0;i<4;i++)
        {
          for (size_t j=0;j<4;j++)
          {
            if ((label[i]==other->label[j])&&(!used[j]))
            {
              pos.push_back( j );
              used[j] = true;
              break;
            }
          }
        }
        if (((pos[0]<2)&&(pos[1]<2))||((pos[0]>1)&&(pos[1]>1))) 
        {
          is_equal = true;
          if (type==VERI_TAG)
            if ((pos[2]==pos[0]+2)||(pos[2]==pos[0]-2)) *factor = 1.0;
            else *factor = -1.0;
	  else *factor = 1.0;
        }
        else is_equal = false;
      }
    }
    else if (type==COEFFICIENT_TAG)
    {
      is_equal = IsEqualCoefficient(other,factor);
    }
    else if (type==EPSILON_TAG)
    {
      is_equal = IsEqualEpsilon(other);
      *factor = 1.0;
    }
    else
    {  
      cout << " UNKNOWN TAG TYPE ";
    }
  }
  return is_equal;
}

void Tag::SubstituteIndex(string oldstr,string newstr)
{
  for (size_t i=0;i<label.size();i++)
    if (oldstr==label[i]) label[i] = newstr;
}

bool Tag::NullTag()
{
  // FIXME: Only good for V and C_doubles(1)
  bool ret = false;
  if (type==VERI_TAG)
  {
    if ((label[0]==label[1])||(label[2]==label[3])) ret = true;
  } 
  else if (type==COEFFICIENT_TAG)
  {
    if (number_of_excitations==2)
      if ((label[0]==label[1])||(label[2]==label[3])) ret = true;
  } 
  return ret;
}


void Tag::Permute(vector<string> a,vector<string> b)
{
  for (size_t i=0;i<label.size();i++)
  {
    string news = "x";
    for (size_t j=0;j<a.size();j++)
      if (label[i]==a[j]) news = b[j];
    if (news!="x") label[i]=news;
  }
}

bool Tag::IsEqualCoefficient(Tag* other,double *factor)
{
  *factor = 1.0;

  bool is_equal = false;
  if ((order==other->order)&&
      (number_of_excitations==other->number_of_excitations))
  {
    size_t i,j,k;
    LOLOI loloi = LOLOI();
    LOLOI loloip = LOLOI();

    // Occupied
    loloi.BuildLOLOIFromPermutations(&loloip,number_of_excitations);
    bool oko = false;
    for (i=0;i<loloip.Size();i++)
    {
      bool found = true;
      for (j=0;j<loloip.loi[i]->Size();j++)
      {
        k = loloip.loi[i]->number[j]-1;
        if (other->label[k]!=label[j]) found = false;
      }
      if (found) 
      {
        oko = true;
        *factor *= loloip.loi[i]->PermutationSign();
        break;
      }
    }

    // Virtual
    loloi.BuildLOLOIFromPermutations(&loloip,number_of_excitations);
    bool okv = false;
    for (i=0;i<loloip.Size();i++)
    {
      bool found = true;
      for (j=0;j<loloip.loi[i]->Size();j++)
      {
        k = loloip.loi[i]->number[j]-1;
        if (other->label[k+number_of_excitations]!=
            label[j+number_of_excitations]) found = false;
      }
      if (found) 
      {
        okv = true;
        *factor *= loloip.loi[i]->PermutationSign();
        break;
      }
    }
    if (oko&&okv) is_equal = true;
  }

  return is_equal;
}

bool Tag::IsEqualEpsilon(Tag* other)
{
  bool is_equal = false;
  if ((order==other->order)&&
      (number_of_excitations==other->number_of_excitations))
  {
    size_t i,j,k;
    LOLOI loloi = LOLOI();
    LOLOI loloip = LOLOI();

    // Occupied
    loloi.BuildLOLOIFromPermutations(&loloip,number_of_excitations);
    bool oko = false;
    for (i=0;i<loloip.Size();i++)
    {
      bool found = true;
      for (j=0;j<loloip.loi[i]->Size();j++)
      {
        k = loloip.loi[i]->number[j]-1;
        if (other->label[k]!=label[j]) found = false;
      }
      if (found) 
      {
        oko = true;
        break;
      }
    }

    // Virtual
    bool okv = false;
    loloi.BuildLOLOIFromPermutations(&loloip,label.size()-number_of_excitations);
    for (i=0;i<loloip.Size();i++)
    {
      bool found = true;
      for (j=0;j<loloip.loi[i]->Size();j++)
      {
        k = loloip.loi[i]->number[j]-1;
        if (other->label[k+number_of_excitations]!=
            label[j+number_of_excitations]) found = false;
      }
      if (found) 
      {
        okv = true;
        break;
      }
    }
    if (oko&&okv) is_equal = true;
  }

  return is_equal;
}

bool Tag::IsSimilar(Tag* other)
{
  bool is_similar;

  is_similar = false;
  if ((other->type==type)||
      ((type==VERI_TAG)&&(other->type==UERI_TAG))||
      ((other->type==VERI_TAG)&&(type==UERI_TAG)))
  {
    if ((type==VERI_TAG)||(type==UERI_TAG))
    {
      vector<bool> used;
      used.clear();
      for (size_t i=0;i<4;i++)
      {
        is_similar = false;
        for (size_t k=0;k<4;k++)
          used.push_back( false );
        for (size_t j=0;j<4;j++)
        {
          if ((label[i][0]==other->label[j][0])&&(!used[j]))
          {
            is_similar = true;
            used[j] = true;
            break;
          }
        }
        if (!is_similar) break;
      }
      if (is_similar)
      { 
        is_similar = false;
        // Check for same partner
        vector<size_t> pos;
        vector<bool> used;
        used.clear();
        pos.clear();
        for (size_t i=0;i<4;i++)
          used.push_back( false );

        for (size_t i=0;i<4;i++)
        {
          for (size_t j=0;j<4;j++)
          {
            if ((label[i][0]==other->label[j][0])&&(!used[j]))
            {
              pos.push_back( j );
              used[j] = true;
              break;
            }
          }
        }
        if (((pos[0]<2)&&(pos[1]<2))||((pos[0]>1)&&(pos[1]>1))) 
        {
          is_similar = true;
        }
        else is_similar = false;
      }
    }
    else if (type==COEFFICIENT_TAG)
    {
      is_similar = IsSimilarCoefficient(other);
    }
    else if (type==EPSILON_TAG)
    {
      is_similar = IsSimilarEpsilon(other);
    }
    else
    {  
      cout << " UNKNOWN TAG TYPE ";
    }
  }
  return is_similar;
}

bool Tag::IsSimilarCoefficient(Tag* other)
{
  bool is_similar = false;
  if ((order==other->order)&&
      (number_of_excitations==other->number_of_excitations))
    is_similar = true;

  return is_similar;
}

bool Tag::IsSimilarEpsilon(Tag* other)
{
  bool is_similar = false;
  if ((order==other->order)&&
      (number_of_excitations==other->number_of_excitations))
  {
    size_t n = 0;
    size_t m = 0;
    for (size_t j=0;j<number_of_excitations;j++)
    {
      if (label[j][0]=='p') n++;
      if (other->label[j][0]=='p') m++;
    }
    if (n==m) 
    {
      size_t n2 = 0;
      size_t m2 = 0;
      for (size_t j=number_of_excitations;j<label.size();j++)
      {
        if (label[j][0]=='p') n2++;
        if (other->label[j][0]=='p') m2++;
      }
      if (n2==m2) is_similar = true;
    }
  }
  return is_similar;
}


