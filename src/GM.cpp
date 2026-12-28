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
#include <math.h>

#include <iostream>

#include <SSQ.h>
#include <GM.h>
#include <SQO.h>
#include <SQEO.h>
//#include <LCSQC.h>
#include <SQC.h>
#include <LCSumKDC.h>
#include <SE.h>

using namespace std;

GM::GM(size_t ikind,size_t itype,size_t lorder, size_t rorder)
{
  kind = ikind;
  type = itype;
  order_left = lorder;
  order_right = rorder;
}
GM::GM(GM* other)
{
  Copy(other);
}

void GM::Copy(GM* other)
{
  kind = other->Kind();
  type = other->Type();
  order_left = other->LeftOrder();
  order_right = other->RightOrder();
}

size_t GM::Kind()
{
  return kind;
}
size_t GM::Type()
{
  return type;
}

size_t GM::Order()
{
  size_t order;

  order = order_left + order_right;
  if ((type==GM_AVA)||(type==GM_AVF)||
      (type==GM_FVA)||(type==GM_FVF)) order++;

  return order;
}

size_t GM::LeftOrder()
{
  return order_left;
}

size_t GM::RightOrder()
{
  return order_right;
}

void GM::GetSum(SQC* ilsqc, SQC* irsqc, LCSumKDC* lcskdc)
{
  SQC *lsqc;
  SQC *rsqc;
  if (irsqc->Size()>ilsqc->Size())
  {
    lsqc = new SQC( irsqc );
    rsqc = new SQC( ilsqc );
  }
  else
  {
    lsqc = new SQC( ilsqc );
    rsqc = new SQC( irsqc );
  }

  SQO o = SQO();
  for (size_t nex_right=0;nex_right<=2*order_right;nex_right++)
  {
    for (size_t nex_left=0;nex_left<=2*order_left;nex_left++)
    {
      if (!(((nex_right==1)&&(order_right==1))||
            ((nex_left==1)&&(order_left==1))||
            ((nex_right==0)&&(order_right>0))||
            ((nex_left==0)&&(order_left>0)))) 
      {
        LCSumKDC local_lcskdc = LCSumKDC();
        // Central operator
        if ((type==GM_AVA)||
	    (type==GM_AVF)||
	    (type==GM_FVA)||
	    (type==GM_FVF)) 
          o.SetAsMPV();
        else if ((type==GM_FFF)||
		 (type==GM_AFA)) 
	  o.SetAsSuperFockSQC(rsqc); 
        else cout << "GM::GetSum unknown type: "<<type<<endl;

        // Conmutator for superoperator
        if (type!=GM_FFF) o.Conmute(rsqc,true,false);

        // Anticonmutator for metric
        if (kind==SE_1PP) o.Anticonmute(lsqc,true);
        else if (kind==SE_EP) o.Conmute(lsqc,true,true);
        else o.Conmute(lsqc,true,true);

        // Wavefunctions
        o.ApplyOrderWaveFunction(SHIFT_WF,order_right,nex_right,true,true);
        o.ApplyOrderWaveFunction(2*SHIFT_WF,order_left,nex_left,false,true);

        // Evaluate expectation values with respect to Hartree-Fock wavefunction
        o.HFExpectationValue(&local_lcskdc);

        // Garantizando <, lado por lado
        size_t i,j,n;

        n = lsqc->Size();
        for (i=0;i<n;i++)
          for (j=i+1;j<n;j++)
            local_lcskdc.NullifyDelta( lsqc->a[i]->Label(), lsqc->a[j]->Label() );
        n = rsqc->Size();
        for (i=0;i<n;i++)
          for (j=i+1;j<n;j++)
            local_lcskdc.NullifyDelta( rsqc->a[i]->Label(), rsqc->a[j]->Label() );
        // Garantizando <, cruzado
        if ((type==GM_FFF)||(type==GM_FVF)) 
        {
          for (size_t i=0;i<lsqc->Size();i++) 
            for (size_t j=i+1;j<lsqc->Size();j++)
              if ( lsqc->a[i]->type == lsqc->a[j]->type )
               if ( lsqc->a[i]->tqp == lsqc->a[j]->tqp )
                for (size_t k=0;k<rsqc->Size();k++) 
                  for (size_t l=k+1;l<rsqc->Size();l++)
                    if ( rsqc->a[k]->type == rsqc->a[l]->type )
                     if ( rsqc->a[k]->tqp == rsqc->a[l]->tqp )
                      if ( lsqc->a[i]->tqp == rsqc->a[l]->tqp )
                       if ( lsqc->a[j]->tqp == rsqc->a[k]->tqp )
                      local_lcskdc.NullifyDeltaPair(lsqc->a[i]->Label(),
                                                    rsqc->a[l]->Label(),
                                                    lsqc->a[j]->Label(), 
                                                    rsqc->a[k]->Label() );
        }


        local_lcskdc.Simplify(true);
        //local_lcskdc.Print();
        // Correct weights to avoid oversampling of operator space
        if (type!=GM_FFF)
	{
          local_lcskdc.SQCScaleWeight( lsqc );
          local_lcskdc.SQCScaleWeight( rsqc );
	}
        lcskdc->AddLCSumKDC(&local_lcskdc);
      }
    }
  }
  delete lsqc;
  delete rsqc;

}

void GM::Print()
{
  if ((type==GM_FFF)&&(Order()==0)) cout << "[";
  cout << " (";
  if ((type==GM_AFA)||
      (type==GM_AVA)||
      (type==GM_AVF)) cout << "r|";
  if ((type==GM_FVA)||
      (type==GM_FFF)||
      (type==GM_FVF)) cout << "f|";
  if ((type==GM_AVA)||
      (type==GM_AVF)||
      (type==GM_FVA)||
      (type==GM_FVF)) cout << "V|";
  if (type==GM_AFA) cout << "F|";
  else if (type==GM_FFF) cout << "E-F|";
  if ((type==GM_AFA)||
      (type==GM_AVA)||
      (type==GM_FVA)) cout << "r)^{";
  if ((type==GM_AVF)||
      (type==GM_FFF)||
      (type==GM_FVF)) cout << "f)^{";
  cout<<order_left<<","<<order_right<<"} ";
  if ((type==GM_FFF)&&(Order()==0)) cout << "]^{-1}";
}

/*
bool GM::IsEqual(GM* other)
{
  if ((other->Kind()==kind)&&
      (other->Type()==type)&&
      (other->LeftOrder()==order_left)&&
      (other->RightOrder()==order_right)) return true;
  else return false;
}
*/
