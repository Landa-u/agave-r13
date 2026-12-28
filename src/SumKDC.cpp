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
#include <math.h>

#include <iostream>
#include <fstream>

#include <SSQ.h>
#include <LCSumKDC.h>
#include <SumKDC.h>
#include <KDC.h>
#include <KD.h>
#include <Tag.h>
#include <LOLOI.h>
#include <LOI.h>

using namespace std;

SumKDC::SumKDC()
{
  kdc = new KDC();
  Clear();
}
SumKDC::SumKDC(SumKDC* other)
{
  Copy(other);
}
SumKDC::~SumKDC()
{
  Clear();
  delete kdc;
}

void SumKDC::Clear()
{
  kdc->Clear();

  for (size_t i=0;i<tag.size();i++)
    delete tag[i];
  tag.clear();

  index.clear();
}

void SumKDC::AddTag(Tag* t)
{
  tag.push_back( new Tag(t) );
}

void SumKDC::SetKDC(KDC *ikdc)
{
  kdc->Copy( ikdc );
}

void SumKDC::AddIndex(string iindex)
{
  if (IndexInList(iindex,index)<0) index.push_back( iindex );
}

void SumKDC::Simplify()
{
  // Firs assessable deltas
  kdc->Simplify();

  // Now ckeck each delta against sum and tag labels
  size_t n = kdc->Size();
  size_t j = 0;
  int posa,posb,posi;
  for (size_t i=0;i<n;i++)
  {
    if (index.size()==0) return;
    string stra = kdc->kd[j]->a;
    string strb = kdc->kd[j]->b;
    posa = IndexInList(stra,index);
    posb = IndexInList(strb,index);
    // Both delta indices are summation dummies
    if (posa>=0&&posb>=0)
    {
      index.erase(index.begin()+posb);
      SubstituteIndex(strb,stra);
    }
    // Only one of delta indices is summation dummy
    else if (posa<0&&posb>=0)
    {
      index.erase(index.begin()+posb);
      SubstituteIndex(strb,stra);
    }
    else if (posa>=0&&posb<0)
    {
      index.erase(index.begin()+posa);
      SubstituteIndex(stra,strb);
    }
    else j++;
  }
}

int SumKDC::IndexInList(string index, vector<string> list)
{
  int found = -1;
  for (size_t i=0;i<list.size();i++)
  {
    if (index==list[i]) 
    {
      found = i;
      break;
    }
  }
  return found;
}

void SumKDC::Print(bool nice)
{
  if (nice) Beautify();
  if (index.size()>0)
  {
    cout <<" \\sum_{";
    for (size_t i=0;i<index.size();i++)
    {
      cout << index[i];
      if (i<index.size()-1) cout << ",";
    }
    cout << "} ";
  } 
  else
  {
    cout << " ";
  }

  int ne = 0;
  for (size_t i=0;i<tag.size();i++)
    if (tag[i]->type==EPSILON_TAG) ne++;

  if (ne>0) 
  {
    cout << "\\frac{";
    for (size_t i=0;i<tag.size();i++)
      if (tag[i]->type!=EPSILON_TAG)
        tag[i]->Print();
    cout << "}{";
    for (size_t i=0;i<tag.size();i++)
    {
      if (tag[i]->type==EPSILON_TAG)
      {
        if (ne>1) cout << "(";
        tag[i]->Print();
        if (ne>1) cout << ")";
      }
    }
    cout << "}";
  }
  else
  {
    for (size_t i=0;i<tag.size();i++)
      tag[i]->Print();
  }
  if (kdc->kd.size()>0) 
    kdc->Print();
  cout << endl;
}


bool SumKDC::SameKind(SumKDC* other, double *factor, bool use_permutations)
{
  bool same;
  
  if (kdc->Size()!=other->kdc->Size()) return false;
  if (index.size()!=other->index.size()) return false;
  if (tag.size()!=other->tag.size()) return false;

  same = false;
  
  SumKDC oc = SumKDC();
  SumKDC tc = SumKDC();

  oc.Copy( other );
  oc.kdc->Clear();
  oc.ShiftDown();

  if (!use_permutations)
  {
    same = false;
    if (SameKDC(other))
    {
      tc.Copy( this );
      tc.kdc->Clear();
      tc.ShiftDown();
      if (tc.SameIndexSet(&oc))
        if (tc.SameTag(&oc,factor))
          same = true;
    } 
    return same;
  }

  LCSumKDC lcskdc = LCSumKDC();
  BuildPermutations(&lcskdc);

  return same;
}

bool SumKDC::SameTag(SumKDC* other,double *factor)
{
  bool same_tag;
  double local_factor;

  *factor = 1.0;
  same_tag = false;
  if (other->tag.size()==tag.size())
  {
    size_t is = tag.size();

    if (is==0) same_tag = true;
    else
    {
      vector<bool> used;
      used.clear();
      for (size_t i=0;i<is;i++)
      {
        same_tag = false;
        for (size_t k=0;k<is;k++)
          used.push_back( false );
        for (size_t j=0;j<is;j++)
        {
          if ((tag[i]->IsEqual(other->tag[j],&local_factor))&&(!used[j]))
          {
            *factor *= local_factor;
            same_tag = true;
            used[j] = true;
            break;
          }
        }
        if (!same_tag) break;
      }
    }
  }
  return same_tag;
}

bool SumKDC::SameKDC(SumKDC* other)
{
  bool same_kdc;

  same_kdc = false;
  if (other->kdc->kd.size()==kdc->kd.size())
  {
    size_t is = kdc->kd.size();
    vector<bool> used;
    used.clear();

    if (is==0) same_kdc = true;
    else
    {
      for (size_t i=0;i<is;i++)
      {
        same_kdc = false;
        for (size_t k=0;k<is;k++)
          used.push_back( false );
        for (size_t j=0;j<is;j++)
        {
          if ((kdc->kd[i]->IsEqual(other->kdc->kd[j]))&&(!used[j]))
          {
            same_kdc = true;
            used[j] = true;
            break;
          }
        }
        if (!same_kdc) break;
      }
    }
  }
  return same_kdc;
}

bool SumKDC::SameIndexSet(SumKDC* other)
{
  bool same_set;
  size_t is = index.size();

  same_set = false;
  if (other->index.size()==is)
  {
    vector<string> oindex;
    oindex.clear();
    for (size_t i=0;i<is;i++)
      oindex.push_back( other->index[i] );

    if (is==0) same_set = true;
    else
    {
      for (size_t i=0;i<is;i++)
      {
        same_set = false;
        for (size_t j=0;j<is;j++)
        {
          if (index[i]==oindex[j])
          {
            oindex.erase(oindex.begin()+j);
            same_set = true;
            break;
          }
        }
        if (!same_set) break;
      }
    }
    oindex.clear();
  }
  return same_set;
}

void SumKDC::ShiftDown()
{
  // Assumed with no deltas
  char c;
  size_t i,itqp,qp,top;
  int m,nh,np;
  string str;

  top = index.size();

  // Shift up all to avoid confussion
  for (i=0;i<top;i++)
    ShiftIndex(i,(int)SHIFT_EXT);

  for (itqp=0;itqp<NTQP;itqp++)
  {
    nh = SHIFT_EXT + SHIFT_QP*itqp; // SHIFT_EXT avoid crossing to external
    np = SHIFT_EXT + SHIFT_QP*itqp;
    for (i=0;i<top;i++)
    {
      str = index[i];
      c = str[0];
      str[0] = ' ';
      m = stoi(str);
      qp = m/SHIFT_QP;
      if (qp==itqp)
      {
        if (c=='h') { ShiftIndex(i,nh-m); nh++; }
        else { ShiftIndex(i,np-m); np++; }
      }
    }
  }

  for (i=0;i<top;i++)
    ShiftIndex(i,-(int)SHIFT_EXT);
}

void SumKDC::Copy(SumKDC* other)
{
  Clear();
  MultiplySumKDC(other);
}

void SumKDC::MultiplySumKDC(SumKDC* other)
{
  kdc->MultiplyKDC( other->kdc );
  for (size_t i=0;i<other->index.size();i++)
    AddIndex( other->index[i] );
  for (size_t i=0;i<other->tag.size();i++)
    tag.push_back( new Tag(other->tag[i]->type,
                           other->tag[i]->label,
                           other->tag[i]->order,
                           other->tag[i]->number_of_excitations
                             ) );
}

bool SumKDC::AnyNullTag()
{
  size_t is = tag.size();
  if (is==0) return true;
  else
  {
    for (size_t i=0;i<is;i++)
      if (tag[i]->NullTag()) return true;
    return false;
  }
}

bool SumKDC::ContainsDelta(string a,string b)
{
  return kdc->ContainsDelta(a,b);
}

void SumKDC::Beautify()
{
  vector<string> alt_index;
  alt_index.clear();

  char occ[] = "ijklmn&&&&&&&&&&&&&&";
  char vir[] = "abcdef&&&&&&&&&&&&&&";
  char OCC[] = "IJKLMN&&&&&&&&&&&&&&";
  char VIR[] = "ABCDEF&&&&&&&&&&&&&&";
  char OCC2[] = "uvwxyz&&&&&&&&&&&&&&";
  char VIR2[] = "UVWXYZ&&&&&&&&&&&&&&";

  size_t nh = 0;
  size_t np = 0;
  //size_t NH = 0;
  //size_t NP = 0;
  //size_t NH2 = 0;
  //size_t NP2 = 0;
  for (size_t i=0;i<index.size();i++)
  {
    string current;
    char str[256];
    size_t qp = IndexToQP(i);
    if (qp==0)
    {
      current = index[i];
      if (current[0]=='h') 
      {
	sprintf(str,"%c",occ[nh]);
	nh++;
      }
      else
      {
        sprintf(str,"%c",vir[np]);
        np++;
      }
    }
    else if (qp==1)
    {
      current = index[i];
      if (current[0]=='h') sprintf(str,"%c",OCC[nh]);
      else sprintf(str,"%c",VIR[np]);
      if (current[0]=='h') nh++;
      else np++;
    }
    else if (qp==2)
    {
      current = index[i];
      if (current[0]=='h') sprintf(str,"%c",OCC2[nh]);
      else sprintf(str,"%c",VIR2[np]);
      if (current[0]=='h') nh++;
      else np++;
    }
    alt_index.push_back( str);
    for (size_t j=0;j<tag.size();j++)
      tag[j]->SubstituteIndex(current,string(str));
  }

  // Sum index list
  index.clear();
  for (size_t i=0;i<alt_index.size();i++)
    index.push_back( alt_index[i] );

  // ionized orbital index
  string current;
  string news;
  if (HP==0) 
  {
    current = "h4";
    news = "p";
  }
  else
  {
    current = "p4";
    news = "q";
  }
  for (size_t j=0;j<tag.size();j++)
    tag[j]->SubstituteIndex(current,news);
  if (HP==0) 
  {
    current = "h5";
    news = "P";
  }
  else
  {
    current = "p5";
    news = "Q";
  }
  for (size_t j=0;j<tag.size();j++)
    tag[j]->SubstituteIndex(current,news);

}

void SumKDC::Permute(vector<string> modindex)
{
  kdc->Permute(index,modindex);
  for (size_t j=0;j<tag.size();j++)
    tag[j]->Permute(index,modindex);
}

void SumKDC::BuildPermutations(LCSumKDC* lcskdc)
{
  size_t i,j,pos,ppos,ref;
  vector<string> modindex;
  vector<string> hindex;
  vector<string> pindex;

  lcskdc->Clear();
  SumKDC sum = SumKDC();
  lcskdc->AddSumKDC( &sum , 1.0 );
  lcskdc->sumkdc[0]->Copy( this );

  hindex.clear();
  pindex.clear();
  for (j=0;j<index.size();j++)
  {
    if (index[j][0]=='h') hindex.push_back( index[j] );
    else pindex.push_back( index[j] );
  }
  if ((hindex.size()<2)&&(pindex.size()<2)) return;

  // Flush left
  index.clear();
  for (j=0;j<hindex.size();j++)
    index.push_back( hindex[j] );
  for (j=0;j<pindex.size();j++)
    index.push_back( pindex[j] );


  bool ok;
  size_t k;
  // Permute occupied
  LOLOI loloi = LOLOI();
  LOLOI loloip = LOLOI();
  loloi.BuildLOLOIFromPermutations(&loloip,index.size());
  for (i=0;i<loloip.Size();i++)
  {
    // Check 
    ok = true;
    for (j=0;j<loloip.loi[i]->Size();j++)
    {
      k = loloip.loi[i]->number[j]-1;
      if ((j<hindex.size())&&(k>=hindex.size())) ok = false;
      if ((j>=hindex.size())&&(k<hindex.size())) ok = false;
    }
    if (ok)
    {
      SumKDC sum = SumKDC();
      lcskdc->AddSumKDC( &sum, 1.0 );
      lcskdc->sumkdc[lcskdc->Size()-1]->Copy( this );
      modindex.clear();
      for (j=0;j<loloip.loi[i]->Size();j++)
      {
        pos = loloip.loi[i]->number[j]-1; // Shift 1 for index use
        modindex.push_back( index[pos] );
      }
      lcskdc->sumkdc[lcskdc->Size()-1]->Permute(modindex);
    }
  }
}


void SumKDC::SubstituteIndex(string src, string dst)
{
  int pos = IndexInList( src, index );
  if (pos>=0) index[pos] = dst;
 
  for (size_t k=0;k<tag.size();k++)
    tag[k]->SubstituteIndex(src,dst);

  for (size_t k=0;k<kdc->Size();k++)
    kdc->kd[k]->SubstituteIndex(src,dst);
  kdc->Simplify();
}

/*
void SumKDC::Code(std::ofstream& f, string idents)
{
}
*/

size_t SumKDC::IndexToQP(size_t indx)
{
  string str = index[indx];
  str[0] = ' ';
  int m = stoi(str);
  size_t qp = m/SHIFT_QP;
  return qp;
}

void SumKDC::ShiftIndex(size_t indx,int n)
{
  // Assumed with no deltas
  char c;
  char newstr[252];
  size_t m;
  string str;

  str = index[indx];
  c = str[0];
  str[0] = ' ';
  m = stoi(str);
  str[0] = c;
  m += n;
  sprintf(newstr,"%c%d",c,m);
  index[indx] = newstr;
  for (size_t j=0;j<tag.size();j++)
    tag[j]->SubstituteIndex(str,newstr);
}

bool SumKDC::SimilarKind(SumKDC* other)
{
  bool similar = false;
  
  if (kdc->Size()>0) return false;
  if (other->kdc->Size()>0) return false;
  if (kdc->Size()!=other->kdc->Size()) return false;
  if (index.size()!=other->index.size()) return false;
  if (tag.size()!=other->tag.size()) return false;

  similar = false;
  if (SameKDC(other))
  {
    size_t n = 0;
    size_t m = 0;
    for (size_t i=0;i<index.size();i++)
    {
      if (index[i][0]=='p') n++;
      if (other->index[i][0]=='p') m++;
    }
    if (n==m)
    {
      if (SimilarTag(other))
        similar = true;
    }
  }

  return similar;
}

bool SumKDC::SimilarTag(SumKDC* other)
{
  bool similar_tag;

  similar_tag = false;
  if (other->tag.size()==tag.size())
  {
    size_t is = tag.size();

    if (is==0) similar_tag = true;
    else
    {
      vector<bool> used;

      for (size_t i=0;i<is;i++)
      {
        similar_tag = false;

        used.clear();
        for (size_t k=0;k<is;k++)
          used.push_back( false );

        for (size_t j=0;j<is;j++)
        {
          if ((tag[i]->IsSimilar(other->tag[j]))&&(!used[j]))
          {
            similar_tag = true;
            used[j] = true;
            break;
          }
        }
        if (!similar_tag) break;
      }
    }
  }
  return similar_tag;
}
