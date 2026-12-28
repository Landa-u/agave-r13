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
#include <string.h>

#include <iostream>
#include <iomanip>

#include <Array.h>
#include <Atom.h>
#include <Basis.h>
#include <Element.h>
#include <Global.h>
#include <Harmonic.h>
#include <Integrator.h>
#include <LOI.h>
#include <LOLOI.h>
#include <Matrix.h>
#include <Math.h>
#include <Parameter.h>
#include <Set.h>
#include <Shell.h>
#include <Structure.h>
#include <Symmetry.h>
#include <System.h>
#include <Vector.h>

using namespace std;

Symmetry::Symmetry(System* isys)
{
  // Constants
  SYMDOT = 0.001; 
  SYMTOL = 0.1; 
  SYMGEO = 0.001;
  SYMPHI = 1.61803398875;

  sys = isys;
  mol = sys->mol;
  inerce_matrix = new Matrix(3,3);
};

void Symmetry::InerceMatrix()
{
  inerce_matrix->SetZero();

  int an,i,natom;
  double mass,x,x2,y,y2,z,z2;

  natom = mol->Natom();
  for (i=0;i<natom;i++)
  {
    an = mol->atom[i]->atomic_number;
    mass = sqrt(ELEMENT_MASS[an]);
    x = mass*(*mol->atom[i])[0];
    y = mass*(*mol->atom[i])[1];
    z = mass*(*mol->atom[i])[2];
    x2 = x*x;
    y2 = y*y;
    z2 = z*z;
    inerce_matrix->ShiftValue(0,0,y2+z2);
    inerce_matrix->ShiftValue(0,1,-x*y);
    inerce_matrix->ShiftValue(0,2,-x*z);
    inerce_matrix->ShiftValue(1,0,-y*x);
    inerce_matrix->ShiftValue(1,1,x2+z2); 
    inerce_matrix->ShiftValue(1,2,-y*z);
    inerce_matrix->ShiftValue(2,0,-z*x);
    inerce_matrix->ShiftValue(2,1,-z*y);
    inerce_matrix->ShiftValue(2,2,x2+y2);
   }
}


void Symmetry::PointGroup()
{
  char str[MAXSTR];
  Vector origin,x,y,z;

  // Groups of atoms symmetrically equivalent
  GASE();

  strcpy(point_group,"UNKNOWN");

  // Inerce moments
  InerceMatrix();
  inerce_matrix->PrintOut("INERCE TENSOR",10,4);
  inerce_matrix->Diagonalize(ival); 
  inerce_matrix->Transpose(); // Eigenvectors in rows 
  inerce_matrix->PrintOut("INERCE TENSOR EIGENVECTORS",10,4);

  ivx = new Vector( (*inerce_matrix)(0,0),
		    (*inerce_matrix)(0,1),
		    (*inerce_matrix)(0,2));
  ivy = new Vector( (*inerce_matrix)(1,0),
		    (*inerce_matrix)(1,1),
		    (*inerce_matrix)(1,2));
  ivz = new Vector( (*inerce_matrix)(2,0),
		    (*inerce_matrix)(2,1),
		    (*inerce_matrix)(2,2));

  // Clean values
  for (int i=0;i<3;i++)
  {
    if (ABS(ival[i])<SYMGEO) ival[i] = 0.0;
    cout << "INERCE TENSOR EIGENVALUE "<<i<<" "<<ival[i]<<endl;
  }


  origin = Vector( 0.0, 0.0, 0.0 );
  x = Vector( 1.0, 0.0, 0.0 );
  y = Vector( 0.0, 1.0, 0.0 );
  z = Vector( 0.0, 0.0, 1.0 );

  gen.clear();
  genname.clear();

  // Spherical
  if ((ABS(ival[0])<SYMGEO)&&
      (ABS(ival[1])<SYMGEO)&&
      (ABS(ival[2])<SYMGEO))
  {
    strcpy(point_group,"K*"); // Asterisk indicates infinite order
  } 
  // Linear
  else if ((ABS(ival[0])<SYMGEO)||
           (ABS(ival[1])<SYMGEO)||
           (ABS(ival[2])<SYMGEO))
  {
    if (ival[0]==0.0) Euler(ivx,&origin);
    else if (ival[1]==0.0) Euler(ivy,&origin);
    else Euler(ivz,&origin);
    if (HasI()) 
    {
      strcpy(point_group,"D*h");// Asterisk indicates infinite order
      AddGenerator("C2,1",&z);
      AddGenerator("I   ",&z);
      AddGenerator("GH  ",&x);
    }
    else
    {
      strcpy(point_group,"C*v");// Asterisk indicates infinite order
      AddGenerator("C2,1",&z);
      AddGenerator("GV  ",&x);
    }
  } 
  // Cubic
  else if ((ABS(ival[0]-ival[2])<SYMTOL)&&
           (ABS(ival[0]-ival[1])<SYMTOL)&&
           (ABS(ival[1]-ival[2])<SYMTOL))
  {
    Vector c4(0.0,0.0,0.0);
    Vector c5(0.0,0.0,0.0);
    // I Ih
    if (HasC5(&c5)) 
    {
      Vector c2t( &c5 );
      if (HasC2(&c2t,true)) 
      {
	Vector c2 = c2t > c5;
        Euler(&c5,&c2);
      }
      else cout << "NO C2 IN I-GROUP" << endl;
      Vector c3(0.0,0.0,0.0);
      if (!HasC3(&c3,false)) 
        cout << "NO C3 IN I-GROUP" << endl;
      c2t = Vector( &y );
      if (!HasC2(&c2t,true)) 
        cout << "NO C2 IN I-GROUP" << endl;
      AddGenerator("C5,1",&z);
      AddGenerator("C2,1",&y);
      AddGenerator("C2,1",&c2t);
      // Ih
      if (HasI())  
      {
        AddGenerator("I   ",&origin);
        strcpy(point_group,"Ih");
      }
      //I
      else strcpy(point_group,"I");
    }
    // O Oh 
    else if (HasC4(&c4,false)) 
    {
      Vector c4t(&c4);
      if (HasC4(&c4t,true)) Euler(&c4,&c4t);
      else cout <<"NO C4 IN O-GROUP"<<endl;

      Vector c3(0.0,0.0,0.0);
      if (!HasC3(&c3,false)) 
        cout <<"NO C3 IN O-GROUP"<<endl;
      Vector c2 = x + y;
      c2 ^= 1.0;
      int orderz = NofC(&c2);
      if (!(orderz==2)) 
        cout <<"NO C2 IN O-GROUP"<<endl;

      AddGenerator("C3,1",&c3);
      AddGenerator("C2,1",&x);
      AddGenerator("C2,1",&y);
      AddGenerator("C2,1",&c2);

      // Oh
      if (HasI())  
      {
        AddGenerator("I   ",&origin);
        strcpy(point_group,"Oh");
      }
      //O
      else strcpy(point_group,"O");
    }
    // T Th Td
    else 
    {
      cout << "T GROUP"<<endl;
      Vector c2(0.0,0.0,0.0);
      if (HasC2(&c2,false)) 
      {
        Vector c2t(&c2);
        if (HasC2(&c2t,true)) Euler(&c2,&c2t);
        else cout << "NO C2 IN T-GROUP"<<endl;
      }
      else cout << "NO C2 IN T-GROUP"<<endl;
      Vector c3(0.0,0.0,0.0);
      if (!HasC3(&c3,false)) 
	cout << "NO C3 IN T-GROUP"<<endl;
      Vector sigd(&z);
      AddGenerator("C3,1",&c3);
      AddGenerator("C2,1",&x);
      AddGenerator("C2,1",&y);
      // Th
      if (HasI()) 
      {
        AddGenerator("I   ",&origin);
        strcpy(point_group,"Th");
      }
      // Td
      else if (HasSigmaV(&sigd,true)) 
      {
        AddGenerator("G   ",&sigd);
        strcpy(point_group,"Td");
      }
      // T
      else strcpy(point_group,"T");
    }
  }
  // Ix=Iy/=Iz SYMMETRIC
  else if ((ABS(ival[0]-ival[2])<SYMTOL)||
           (ABS(ival[0]-ival[1])<SYMTOL)||
           (ABS(ival[1]-ival[2])<SYMTOL))
  {
    if (ABS(ival[0]-ival[1])<SYMTOL) Euler(ivz,&origin);
    else if (ABS(ival[0]-ival[2])<SYMTOL) Euler(ivy,&origin);
    else Euler(ivx,&origin);
    int orderz = NofC(&z);
    cout << "ORDER Z "<<orderz<<endl;
    Vector c2t(z.x,z.y,z.z);
    if (HasC2(&c2t,true)) // Dnh Dnd Dn
    {
      cout << "Found C2 perpendicular "<<endl;
      if (MOD(orderz,2)==0)
      {
        if (!SigmaIsV(&c2t,&z,false))
        {
          double angle = 360.0/double(2*orderz);
          c2t.Rotate(&z,angle);
	}
      }
      Euler(&z,&c2t); // Cn -->z, C2 -->x
      if (HasSigmaH(&z))
      {
        sprintf(point_group,"D%dh",orderz);
        sprintf(str,"C%d,1",orderz);
        AddGenerator(str,&z);
        AddGenerator("C2,1",&x);
        AddGenerator("GH  ",&z);
      }
      else
      {
        Vector sigd(&x);
        if (!HasSigmaV(&sigd,true))
        {
	  if (MOD(orderz,2)==0)
	  {
            if (!SigmaIsV(&sigd,&z,true))
            {
              double angle = 360.0/double(2*orderz);
              sigd.Rotate(&z,angle);
	    }
	  }
          sprintf(point_group,"D%dd",orderz);
          sprintf(str,"C%d,1",orderz);
          AddGenerator(str,&z);
          AddGenerator("C2,1",&x);
          AddGenerator("GD  ",&sigd);
        }
	else
        {
          sprintf(point_group,"D%d",orderz);
          sprintf(str,"C%d,1",orderz);
          AddGenerator(str,&z);
          AddGenerator("C2,1",&x);
        }
      }
    }
    else // Cnh Cnv Cn
    {
      if (HasSigmaH(&z)) 
      {
        sprintf(point_group,"C%dh",orderz);
        sprintf(str,"C%d,1",orderz);
        AddGenerator(str,&z);
        AddGenerator("GH  ",&z);
      }
      else 
      {
        Vector sigv(&z);
        if (HasSigmaV(&sigv,true)) 
	{
	  if (MOD(orderz,2)==0)
	  {
            if (!SigmaIsV(&sigv,&z,true)) 
	    {
              double angle = 360.0/double(2*orderz);
              sigv.Rotate(&z,angle);
	    }
	  }
	  else 
	  {
            if (!SigmaIsV(&sigv,&z,true)) 
	    {
              double angle = 180.0;
              sigv.Rotate(&z,angle);
	    }
	  }
          Euler(&z,&sigv);
          sprintf(str,"C%d,1",orderz);
          AddGenerator(str,&z);
          AddGenerator("GV  ",&x);
          sprintf(point_group,"C%dv",orderz);
	}
	else
	{
          if (HasSN(&z,orderz)) 
	  {
            sprintf(str,"S%d,1",2*orderz);
            AddGenerator(str,&z);
            sprintf(point_group,"S%d",2*orderz);
	  }
	  else
	  {
            sprintf(str,"C%d,1",orderz);
            AddGenerator(str,&z);
            sprintf(point_group,"C%d",orderz);
	  }
	}
      }
    }
  }
  // Ix/=Iy/=Iz ASIMETRICA
  else 
  {
    Vector c2(&origin);
    if (HasC2(&c2,false))
    {
      Euler(&c2,&origin);
      Vector c2t(&z);
      if (HasC2(&c2t,true)) //D2h D2d D2
      {
        Euler(&z,&c2t);
	if (HasSigmaH(&c2))
	{
          strcpy(point_group,"D2h");
          AddGenerator("C2,1",&z);
          AddGenerator("C2,1",&x);
          AddGenerator("GH  ",&z);
	}
	else
	{
	  Vector sigd(&z);
	  if (HasSigmaV(&sigd,true))
	  {
            strcpy(point_group,"D2d");
            AddGenerator("C2,1",&z);
            AddGenerator("C2,1",&x);
            AddGenerator("GD  ",&sigd);
	  }
	  else
	  {
            strcpy(point_group,"D2");
            AddGenerator("C2,1",&z);
            AddGenerator("C2,1",&x);
	  }
	}
      // C2h C2v Sn C2
      }
      else
      {
	if (HasSigmaH(&z))
	{
          strcpy(point_group,"C2h");
          AddGenerator("C2,1",&z);
          AddGenerator("GH  ",&z);
	}
	else
	{
	  Vector sigv(&z);
	  if (HasSigmaV(&sigv,true))
	  {
            Euler(&z,&sigv);
            strcpy(point_group,"C2v");
            AddGenerator("C2,1",&z);
            AddGenerator("GV  ",&x);
	  }
	  else
	  {
            if (HasSN(&z,2)) 
	    {
              strcpy(point_group,"S4");
              AddGenerator("S4,1",&z);
	    }
	    else
	    {
              strcpy(point_group,"C2");
              AddGenerator("C2,1",&z);
	    }
	  }
	}
      }
    // Cs Ci C1
    }
    else
    {
      int n = (signed)grp->loi.size();
      int natom = mol->Natom();
      if (n==natom)
      {
        if (ABS(ival[2]-(ival[0]+ival[1]))<SYMTOL) 
	{
	  Vector sigh(ivz);
          Euler(&sigh,&origin);
          strcpy(point_group,"Cs");
          AddGenerator("G   ",&z);
	}
	else
	{
          strcpy(point_group,"C1");
          AddGenerator("E   ",&z);
	}
      }
      else
      {
	Vector sigh(&z);
	if (HasSigmaV(&sigh,false))
	{
          Euler(&sigh,&origin);
          strcpy(point_group,"Cs");
          AddGenerator("G   ",&z);
	}
	else
	{
          if (HasI()) 
	  {
            strcpy(point_group,"Ci");
            AddGenerator("I   ",&z);
	  }
	  else
	  {
            strcpy(point_group,"C1");
            AddGenerator("E   ",&z);
	  }
        }
      }
    }
  }
};

// Determine axis order
void Symmetry::Euler( Vector* zz, Vector* xx)
{
  int iatom;
  double norm,phi,theta,tmp;
  Vector n;
  Vector x(1.0,0.0,0.0);
  Vector z(0.0,0.0,1.0);
  Vector xaxis = Vector( (*xx)[0], (*xx)[1], (*xx)[2] );
  Vector zaxis = Vector( (*zz)[0], (*zz)[1], (*zz)[2] );

  if (zaxis[2]<0.0) zaxis *= -1.0;
  if (xaxis[0]<0.0) xaxis *= -1.0;

  n = z > zaxis;

  // Angle between zaxis and z 
  if (n.Norm()<TOLNUM) theta = 0.0;
  else    
  {
    norm = zaxis.Norm();
    tmp = zaxis[2]/norm;
    theta = (180.0/M_PI)*acos(tmp);
    zaxis.Rotate(n,theta);
    tmp = zaxis[2]/norm;
    if (tmp<0.99999999) theta = -theta;
    if (xaxis.Norm()>TOLNUM) xaxis.Rotate(n,theta);
  }
  if (xaxis.Norm()<TOLNUM) phi = 0.0;
  else
  {
    norm = xaxis.Norm();
    tmp = xaxis[0]/norm;
    phi = (180.0/M_PI)*acos(tmp);
    xaxis.Rotate(z,phi);
    tmp = xaxis[0]/norm;
    if (tmp<0.99999999) phi = -phi;
  }
  if (ABS(theta)!=0.0) 
    for (iatom=0;iatom<mol->Natom();iatom++)
      mol->atom[iatom]->Rotate(n,theta);
  if (ABS(phi)!=0.0)
    for (iatom=0;iatom<mol->Natom();iatom++)
      mol->atom[iatom]->Rotate(z,phi);
}


// Build Groups of Atoms Symmetrically Equivalent (GASE)
void Symmetry::GASE()
{
  int ana,anb,iatom,jatom,natom;
  double norma,normb;

  natom = mol->Natom();
  bool grouped[natom];

  grp = new LOLOI();

  // Center molecular structure
  mol->CenterMass();

  for (iatom=0;iatom<natom;iatom++)
    grouped[iatom] = false;

  for (iatom=0;iatom<natom;iatom++)
  {
    if (grouped[iatom]) continue;
    LOI *gase = new LOI();
    gase->AppendNumber((size_t)iatom);
    grouped[iatom] = true;
    ana = mol->atom[iatom]->atomic_number;
    norma = mol->atom[iatom]->Norm();
    for (jatom=iatom+1;jatom<natom;jatom++)
    {
      anb = mol->atom[jatom]->atomic_number;
      if (anb==ana)
      {
        normb = mol->atom[iatom]->Norm();
        if (ABS(normb-norma)<SYMGEO) 
        {
          gase->AppendNumber((size_t)jatom);
          grouped[jatom] = true;
	}
      }
    }
    grp->AddLOI( gase );
    delete gase;
  }
}

// Check if the given atom position matches one in group
int Symmetry::Match(int igrp,Vector point)
{
  int an,i,iatom,n;
  Vector v;

  iatom = grp->loi[igrp]->number[0];
  an = mol->atom[iatom]->atomic_number;
  if (an==0) return iatom; // Ignoring dummies

  n = grp->loi[igrp]->Size();
  for (i=0;i<n;i++)
  {
    iatom = grp->loi[igrp]->number[i];
    v = Vector(mol->atom[iatom]->x, 
	       mol->atom[iatom]->y, 
	       mol->atom[iatom]->z);
    v -= point;
    if (v.Norm()<SYMGEO) return iatom;
  }
  return -1;
}

void Symmetry::AddGenerator(const char* str,Vector* v)
{
  int n = genname.size();
  genname.push_back( new char[10] ); 
  strcpy(genname[n],str);
  gen.push_back( new Vector(v) );
}

// Determine if molecule has inversion center
bool Symmetry::HasI()
{
  size_t igrp;
  int ana,i,jatom,n,nt;

  nt = 0;
  for (igrp=0;igrp<grp->Size();igrp++)
  {
    n = grp->loi[igrp]->Size();
    if (n==1) nt++;
  }
  if (nt>1) return false;

  for (igrp=0;igrp<grp->Size();igrp++)
  {
    n = grp->loi[igrp]->Size();
    for (i=0;i<n;i++)
    {
      jatom = grp->loi[igrp]->number[i];
      ana = mol->atom[jatom]->atomic_number;
      if (ana==0) continue;
      Vector v( - mol->atom[jatom]->x,
                - mol->atom[jatom]->y,
                - mol->atom[jatom]->z);
      if (-1==Match(igrp,v)) return false;
    }
  }
  return true;
}

// Determine if molecule has C2
bool Symmetry::HasC2(Vector* axis, bool ortho)
{
  int i,j;

  Vector r(axis);
  if (ortho) r ^= 1.0;
  for (i=0;i<3;i++)
  {
    Vector xyz( 0.0, 0.0, 0.0 );
    xyz.SetValue( i, 1.0 );
    if (PrepareCAxis(2,&xyz,&r,axis,ortho)) return true;
  }
  size_t igrp;
  int ana,anb,iatom,jatom,n;
  Vector c2,t;

  int nt = 0;
  for (igrp=0;igrp<grp->Size();igrp++)
  {
    n = grp->loi[igrp]->Size();
    for (i=0;i<n;i++)
    {
      iatom = grp->loi[igrp]->number[i];
      ana = mol->atom[iatom]->atomic_number;
      if (ana==0) continue; 
      Vector a( mol->atom[iatom]->x,
                mol->atom[iatom]->y,
                mol->atom[iatom]->z);
      if (a.Norm()<TOLNUM) continue;
      if (PrepareCAxis(2,&a,&r,axis,ortho)) return true;
      for (j=i+1;j<n;j++)
      {
        jatom = grp->loi[igrp]->number[j];
        anb = mol->atom[jatom]->atomic_number;
        if (anb==0) continue; 
        Vector b( mol->atom[jatom]->x,
                  mol->atom[jatom]->y,
                  mol->atom[jatom]->z);
        c2 = a > b;
        if ((a.Norm()<TOLNUM)&&(n==2))
	{
	  nt++;
	  if (nt==2)
	  {
	    c2 = a > t;
            if (c2.Norm()<TOLNUM) continue;
            if (PrepareCAxis(2,&c2,&r,axis,ortho)) return true;
	  } else t.Copy( &a );
	}
	c2 = a + t;
	c2 *= 0.5;
        if (c2.Norm()<TOLNUM) continue;
        if (PrepareCAxis(2,&c2,&r,axis,ortho)) return true;
      }
    }
  }
  axis->SetZero();
  return false;
}

// Determine if molecule has C3
bool Symmetry::HasC3(Vector* axis, bool ortho)
{
  Vector r( axis );
  if (ortho) r ^= 1.0;
  for (int i=0;i<3;i++)
  {
    Vector xyz( 0.0, 0.0, 0.0 );
    xyz.SetValue( i, 1.0 );
    if (PrepareCAxis(3,&xyz,&r,axis,ortho)) return true;
  }

  size_t igrp;
  int ana,i,iatom,j,jatom,k,katom,n;
  double normab,normbc,normca;
  Vector ab,bc,ca,c3;
  for (igrp=0;igrp<grp->Size();igrp++)
  {
    n = (int)grp->loi[igrp]->Size();
    if (n==1)
    {
      iatom = grp->loi[igrp]->number[0];
      Vector c3( mol->atom[iatom]->x,
                 mol->atom[iatom]->y,
                 mol->atom[iatom]->z);
      if (c3.Norm()<TOLNUM) continue;
      if (PrepareCAxis(3,&c3,&r,axis,ortho)) return true;
    }
    else if (n>2)
    {
      for (i=0;i<n-2;i++)
      {
        iatom = grp->loi[igrp]->number[i];
        ana = mol->atom[iatom]->atomic_number;
        if (ana==0) continue; 
        Vector a( mol->atom[iatom]->x,
                  mol->atom[iatom]->y,
                  mol->atom[iatom]->z);
        if (a.Norm()<TOLNUM) continue;
        if (PrepareCAxis(3,&a,&r,axis,ortho)) return true;
        for (j=i+1;j<n-1;j++)
        {
          jatom = grp->loi[igrp]->number[j];
          Vector b( mol->atom[jatom]->x,
                    mol->atom[jatom]->y,
                    mol->atom[jatom]->z);
          ab = a - b;
	  normab = ab.Norm();
          for (k=j+1;k<n;k++)
          {
            katom = grp->loi[igrp]->number[k];
            Vector c( mol->atom[katom]->x,
                      mol->atom[katom]->y,
                      mol->atom[katom]->z);
            bc = b - c;
	    normbc = bc.Norm();
            if (ABS(normab-normbc)>SYMGEO) continue;
            ca = c - a;
	    normca = ca.Norm();
            if (ABS(normab-normca)>SYMGEO) continue;
	    c3 = a + b;
	    c3 += c;
	    c3 /= 3.0;
            if (c3.Norm()<TOLNUM) c3 = a > b;
            if (PrepareCAxis(3,&c3,&r,axis,ortho)) return true;
          }
        }
      }
    }
  }
  axis->SetZero();
  return false;
}

// Determine if molecule has C4
bool Symmetry::HasC4(Vector* axis, bool ortho)
{
  int i,j,k,l;

  Vector r( axis );
  if (ortho) r ^= 1.0;
  for (i=0;i<3;i++)
  {
    Vector xyz( 0.0, 0.0, 0.0 );
    xyz.SetValue( i, 1.0 );
    if (PrepareCAxis(4,&xyz,&r,axis,ortho)) return true;
  }
  for (size_t igrp=0;igrp<grp->Size();igrp++)
  {
    int n = (int)grp->loi[igrp]->Size();
    int iatom = grp->loi[igrp]->number[0];
    int ana = mol->atom[iatom]->atomic_number;
    if (ana==0) continue; 
    if (n==1)
    {
      iatom = grp->loi[igrp]->number[0];
      Vector c4( mol->atom[iatom]->x,
                 mol->atom[iatom]->y,
                 mol->atom[iatom]->z);
      if (c4.Norm()<TOLNUM) continue;
      if (PrepareCAxis(4,&c4,&r,axis,ortho)) return true;
    }
    else if (n>3)
    {
      for (i=0;i<n-3;i++)
      {
        iatom = grp->loi[igrp]->number[i];
        Vector a( mol->atom[iatom]->x,
                  mol->atom[iatom]->y,
                  mol->atom[iatom]->z);
        if (a.Norm()<TOLNUM) continue;
        if (PrepareCAxis(4,&a,&r,axis,ortho)) return true;
        for (j=i+1;j<n-2;j++)
        {
          int jatom = grp->loi[igrp]->number[j];
          Vector b( mol->atom[jatom]->x,
                    mol->atom[jatom]->y,
                    mol->atom[jatom]->z);
          Vector ab = a - b;
	  double normab = ab.Norm();
          for (k=j+1;k<n-1;k++)
          {
            int katom = grp->loi[igrp]->number[k];
            Vector c( mol->atom[katom]->x,
                      mol->atom[katom]->y,
                      mol->atom[katom]->z);
            Vector bc = b - c;
	    double normbc = bc.Norm();
            if (ABS(normab-normbc)>SYMGEO) continue;
            for (l=k+1;l<n;l++)
            {
              int latom = grp->loi[igrp]->number[l];
              Vector d( mol->atom[latom]->x,
                        mol->atom[latom]->y,
                        mol->atom[latom]->z);
              Vector cd = c - d;
	      double normcd = cd.Norm();
              if (ABS(normab-normcd)>SYMGEO) continue;
              Vector da = d - a;
	      double normda = da.Norm();
              if (ABS(normab-normda)>SYMGEO) continue;
	      Vector c4 = a + b;
	      c4 += c;
	      c4 += d;
	      c4 /= 4.0;
              if (c4.Norm()<TOLNUM) c4 = a > b;
              if (PrepareCAxis(4,&c4,&r,axis,ortho)) return true;
            }
          }
        }
      }
    }
  }
  axis->SetZero();
  return false;
}

// Determine if molecule has C5
bool Symmetry::HasC5(Vector* axis)
{
  Vector r( axis );
  for (int i=0;i<3;i++)
  {
    Vector xyz( 0.0, 0.0, 0.0 );
    xyz.SetValue(i,1.0);
    if (PrepareCAxis(5,&xyz,&r,axis,false)) return true;
  }

  int datom,iatom,jatom;
  double normu,normv;
  vector<Vector*> vset;
  vset.clear();

  datom = mol->Natom();
  bool checked[datom];

  for (iatom=0;iatom<datom;iatom++)
    checked[iatom] = false;

  for (iatom=0;iatom<datom;iatom++)
  {
    if (checked[iatom]) continue;
    int an1 = mol->atom[iatom]->atomic_number;
    Vector u( mol->atom[iatom]->x,
              mol->atom[iatom]->y,
              mol->atom[iatom]->z);
    normu = u.Norm();
    for (jatom=iatom+1;jatom<datom;jatom++)
    {
      int an2 = mol->atom[jatom]->atomic_number;
      Vector v( mol->atom[jatom]->x,
                mol->atom[jatom]->y,
                mol->atom[jatom]->z);
      normv = v.Norm();
      if ((an1==an2)&&(ABS(normv-normu)<0.01))
        vset.push_back( new Vector( v.x, v.y, v.z ) );
    }
    if (vset.size()>3)  //1.6180339887
    {
      for (size_t i=0;i<vset.size();i++)
      {
        Vector a( vset[i]->x, vset[i]->y, vset[i]->z );
        for (size_t k=0;k<vset.size();k++)
        {
          Vector b( vset[k]->x, vset[k]->y, vset[k]->z );
	  r = a - b;
          double normr = r.Norm();
          if (normr>0.01) 
	  {
            for (size_t j=0;j<vset.size();j++)
            {
              Vector c( vset[j]->x, vset[j]->y, vset[j]->z );
	      Vector d = a - c;
	      Vector s = c - b;
              double normd = d.Norm();
              double norms = s.Norm();
              if ((ABS(normr*SYMPHI-normd)<0.01)&& 
                  (ABS(normd-norms)<0.01)) 
	      {
                for (size_t l=0;l<vset.size();l++)
                {
                  Vector d( vset[l]->x, vset[l]->y, vset[l]->z );
		  Vector tmp = d - c;
                  double normtmp = tmp.Norm();
		  Vector p(0.0,0.0,0.0);
                  if (normtmp>0.01) p = a - d;
		  Vector w = b - d;
		  Vector t = c - d;
                  double normp = p.Norm();
                  double normw = w.Norm();
                  double normt = t.Norm();
                  if ((ABS(normr*SYMPHI-normp)<0.01)&&
                      (ABS(normw-normr)<0.01)&&
                      (ABS(normr-normt)<0.01)) 
	          {
                    for (size_t m=0;m<vset.size();m++)
                    {
                      Vector e( vset[m]->x, vset[m]->y, vset[m]->z );
		      Vector q = b - e;
		      Vector o = a - e;
		      Vector f = e - c;
                      double normq = q.Norm();
                      double normo = o.Norm();
                      double normf = f.Norm();
                      if ((ABS(normr*SYMPHI-normq)<0.01)&&
                          (ABS(normo-normr)<0.01)&&
                          (ABS(normf-normr)<0.01)) 
		      {
                        Vector p = a + b + c + d + e;
                        p *= 0.2;
                        if (PrepareCAxis(5,&p,&r,axis,false)) return true;
		      }
		    }
	          }
                }
	      }
            }
	  }
        }
      }
    }
    for (jatom=0;jatom<datom;jatom++)
    {
      int an2 = mol->atom[jatom]->atomic_number;
      if (an1==an2) checked[jatom] = true;
    }
  }
  axis->SetZero();
  return false;
}

// Purpose: Determine axis order
int Symmetry::NofC(Vector* axis)
{
  bool all_groups,all_atoms;
  int i,jatom,n,order;
  double phi;

  Vector r(axis->x,axis->y,axis->z); 
  r ^= 1.0;
  order = 10;
  while (order>1)
  {
    phi = 360.0/double(order);
    all_groups = true;
    for (size_t igrp=0;igrp<grp->Size();igrp++)
    {
      n = grp->loi[igrp]->Size();
      all_atoms = true;
      for (i=0;i<n;i++)
      {
        jatom = grp->loi[igrp]->number[i];
        Vector v( mol->atom[jatom]->x,
                  mol->atom[jatom]->y,
                  mol->atom[jatom]->z);
	v.Rotate( r, phi );
        if (-1==Match(igrp,v)) { all_atoms = false; break; }
      }
      if (!all_atoms) { all_groups = false; break; }
    }
    if (all_groups) break;
    order--; 
  }
  return order;
}

// Determine if molecule has horizontal reflection plane
bool Symmetry::HasSigmaH(Vector* axis)
{
  if (axis->Norm()<TOLNUM) return false;
  Vector u(axis);
  u ^= 1.0;
  for (size_t igrp=0;igrp<grp->Size();igrp++)
  {
    size_t n = grp->loi[igrp]->Size();
    int iatom = grp->loi[igrp]->number[0];
    int ana = mol->atom[iatom]->atomic_number;
    if (ana==0) continue; 
    for (size_t i=0;i<n;i++)
    {
      iatom = grp->loi[igrp]->number[i];
      Vector v( mol->atom[iatom]->x,
                mol->atom[iatom]->y,
                mol->atom[iatom]->z);
      double s = v.Dot( u );
      Vector t( u );
      t *= 2.0*s;
      v -= t;
      if (-1==Match(igrp,v)) return false;
    }
  }
  return true;
}


// Determine if molecule has vertical reflection plane
bool Symmetry::HasSigmaV(Vector* axis,bool ortho)
{
  int jatom;
  double alpha;
  Vector a,b,c,normal,s;


  Vector r( axis );
  if (ortho) r ^= 1.0;

  int q;
  q = 0;
  for (size_t igrp=0;igrp<grp->Size();igrp++)
  {
    size_t n = grp->loi[igrp]->Size();
    int iatom = grp->loi[igrp]->number[0];
    int ana = mol->atom[iatom]->atomic_number;
    bool ok;
    ok = false;
    if (ana==0) continue; 
    if (n==1)
    {
      q++;
      if (q>1) 
      {
        iatom = grp->loi[igrp]->number[0];
        Vector ss( mol->atom[iatom]->x,
                   mol->atom[iatom]->y,
                   mol->atom[iatom]->z);
	if (ss.Colineal(s)) continue;
	Vector normal(&ss);
        normal = ss > s;
        if (HasSigmaH(&normal))
	{
	  normal ^= 1.0;
          if ((!ortho)||(ortho&&(ABS(normal.Dot(r))<SYMDOT))) 
          {
            axis->Copy( &normal );
	    ok = true;
	  }
	}
      }
      else 
      {
	s = Vector( mol->atom[iatom]->x,
                    mol->atom[iatom]->y,
                    mol->atom[iatom]->z);
	ok = true;
      }
    }
    else
    {
      for (size_t i=0;i<n;i++)
      {
        iatom = grp->loi[igrp]->number[i];
        Vector a( mol->atom[iatom]->x,
                  mol->atom[iatom]->y,
                  mol->atom[iatom]->z);
        for (size_t j=i+1;j<n;j++)
        {
          jatom = grp->loi[igrp]->number[j];
          Vector b( mol->atom[jatom]->x,
                    mol->atom[jatom]->y,
                    mol->atom[jatom]->z);
	  c = a > b;
          if (c.Norm()<TOLNUM) continue; // In same line
	  c = a + b;
	  c *= 0.5; // Average
	  alpha = c.Dot(&a)/c.Dot(&c);
	  c *= alpha;
	  normal = a - c; // Remove projection on c
	  if (HasSigmaH(&normal))
	  {
	    normal ^= 1.0;
            if ((!ortho)||(ortho&&(ABS(normal.Dot(r))<SYMDOT))) 
            {
              axis->Copy( &normal );
	      ok = true;
	    }
	  }
	  else
	  {
	    normal = a > c;
	    if (HasSigmaH(&normal))
	    {
	      normal ^= 1.0;
              if ((!ortho)||(ortho&&(ABS(normal.Dot(r))<SYMDOT))) 
              {
                axis->Copy( &normal );
	        ok = true;
	      }
	    }
	  }
	}
      }
    }
    if (!ok) return false;
  }
  return true;
}

bool Symmetry::PrepareCAxis(int n,Vector* v,Vector *r, Vector *axis,bool ortho)
{
  int order = NofC(v);
  if (order==n)
  {
    *v ^= 1.0;
    if ((!ortho)||(ortho&&(ABS(v->Dot(*r))<SYMDOT))) 
    {
      axis->Copy( v );
      return true;
    }
  }
  return false;
}

// Determine if C2 or Gv is C2' or Gd
bool Symmetry::SigmaIsV(Vector *axis1,Vector *axis2,bool sigma)
{
  bool isv;
  int iatom,natom;
  Vector r1( axis1 );
  Vector r2( axis2 );
  Vector r3( axis2 );
  Vector r4( axis2 );
  r1 ^= 1.0;
  r2 ^= 1.0;
  natom = mol->Natom();
  isv = true;
  if (sigma) // Gv
  {
    r3 = r1 > r2;
    for (iatom=0;iatom<natom;iatom++)
    {
      r1 = Vector( mol->atom[iatom]->x,
                   mol->atom[iatom]->y,
                   mol->atom[iatom]->z);
      r1 ^= 1.0;
      r4 = r3 > r1;
      if (r4.Norm()<TOLNUM) return isv;
    }
  }
  // C2
  else
  {
    for (iatom=0;iatom<natom;iatom++)
    {
      r3 = Vector( mol->atom[iatom]->x,
                   mol->atom[iatom]->y,
                   mol->atom[iatom]->z);
      r2 = r1 > r3;
      if (r2.Norm()<TOLNUM) return isv;
    }
  }
  isv = false;
  return isv;
}

// Determine if molecule has Sn2
bool Symmetry::HasSN(Vector *axis,int order)
{
  Vector r(axis);
  r ^= 1.0;

  size_t i,igrp,n;
  int ana,iatom;
  double s;
  double angle = 360.0/double(2*order);

  for (igrp=0;igrp<grp->Size();igrp++)
  {
    n = grp->loi[igrp]->Size();
    iatom = grp->loi[igrp]->number[0];
    ana = mol->atom[iatom]->atomic_number;
    if (ana==0) continue;
    for (i=0;i<n;i++)
    {
      iatom = grp->loi[igrp]->number[i];
      Vector a( mol->atom[iatom]->x,
                mol->atom[iatom]->y,
                mol->atom[iatom]->z);
      a.Rotate(&r,angle);
      s = a.Dot(&r);
      Vector b(&r);
      b *= 2.0*s;
      a -= b;
      if (-1==Match(igrp,a)) return false;
    }
  }
  return true;
}

// Purpose: Determine number of operations in the group
void Symmetry::GroupOrder(const char* pg,int* order)
{
  char c;

  *order = 0;
  c = pg[1];
  if ((c=='s')||(c=='i')) *order = 2;
  else if ( strncmp(pg,"Td",2) == 0 ) *order = 24;
  else if ( strncmp(pg,"Oh",2) == 0 ) *order = 48;
  else if ( strncmp(pg,"Ih",2) == 0 ) *order = 120;
  else
  {
    int n;

    if (c=='*') 
    {
      n = 2;
      cout << "In D* and C*, * is replaced by 2 for analysis"<<endl;
    }
    else
    {
      char str[MAXSTR];
      strcpy(str,pg);
      str[2] = '\0';
      n = atoi(&str[1]);
    }
    c = pg[0];

    if (c=='C') 
    {
      if (n==1) *order = 1;
      else if ((pg[2]=='h')||(pg[2]=='v')) *order = 2*n;
      else *order = n;
    }
    else if (c=='S') *order = n;
    else if (c=='D') 
    {
      if ((pg[2]=='h')||(pg[2]=='d')) *order = 4*n;
      else *order = 2*n;
    }
    else if (c=='K') *order = MAXL+1;
    else cout << "Unknown group"<<endl;
  }
}

// Build 3D matrix representation of the group.
void Symmetry::Reducible3D(vector<Matrix*> matrix,
		           vector<char*> name,int h)
{
  int hh,i;
  char pg[MAXSTR];

  Matrix mat1(3,3);
  Matrix mat2(3,3);
  Matrix mat3(3,3);
  Matrix mat4(3,3);
  Matrix mat5(3,3);
  Matrix mat6(3,3);
  Matrix matI(3,3);
  Matrix tmp(3,3);

  strcpy(pg,point_group);

  Vector zero(0.0,0.0,0.0);
  Matrix3D("E",&zero,&matI);
  if (pg[0]=='I')
  {
    Matrix3D(genname[0],gen[0],&mat1);
    Matrix3D(genname[2],gen[2],&mat3);
    Matrix3D(genname[3],gen[3],&mat6);
    mat2.SetValue(0,0,-1.0);
    mat2.SetValue(1,1, 1.0);
    mat2.SetValue(2,2,-1.0);
    mat4.Copy(&matI);
    mat3.Multiply(&mat2,&mat5,true);

    matrix[0]->Copy(&matI);
    for (i=1;i<h;i++)
    {
      if (i<5) 
      {
	mat4.Multiply(&mat1,matrix[i],true);
      }
      else if (i<10)
      {
	mat2.Multiply(matrix[i-5],matrix[i],true);
      }
      else if (i<15)
      {
	mat3.Multiply(matrix[i-10],matrix[i],true);
      }
      else if (i<20)
      {
	mat5.Multiply(matrix[i-15],matrix[i],true);
      }
      else if (i<25)
      {
	mat3.Multiply(matrix[i-20],&tmp,true);
	tmp.Multiply(matrix[1],matrix[i],false);
      }
      else if (i<30)
      {
	mat5.Multiply(matrix[i-25],&tmp,true);
	tmp.Multiply(matrix[1],matrix[i],false);
      }
      else if (i<35)
      {
	mat3.Multiply(matrix[i-30],&tmp,true);
	tmp.Multiply(matrix[2],matrix[i],false);
      }
      else if (i<40)
      {
	mat5.Multiply(matrix[i-35],&tmp,true);
	tmp.Multiply(matrix[2],matrix[i],false);
      }
      else if (i<45)
      {
	mat3.Multiply(matrix[i-40],&tmp,true);
	tmp.Multiply(matrix[3],matrix[i],false);
      }
      else if (i<50)
      {
	mat5.Multiply(matrix[i-45],&tmp,true);
	tmp.Multiply(matrix[3],matrix[i],false);
      }
      else if (i<55)
      {
	mat3.Multiply(matrix[i-50],&tmp,true);
	tmp.Multiply(matrix[4],matrix[i],false);
      }
      else if (i<60)
      {
	mat5.Multiply(matrix[i-55],&tmp,true);
	tmp.Multiply(matrix[4],matrix[i],false);
      }
      else 
      {
	mat6.Multiply(matrix[i-60],matrix[i],true);
      }
    }
  }
  else if ((pg[0]=='T')||(pg[0]=='O')) 
  {
    mat3.SetZero();
    mat4.SetZero();
    mat5.SetZero();
    mat1.SetZero();
    mat1.SetValue(0,0, 1.0); // C2(x)
    mat1.SetValue(1,1,-1.0); 
    mat1.SetValue(2,2,-1.0); 
    mat2.SetZero();
    mat2.SetValue(0,0,-1.0); // C2(y)
    mat2.SetValue(1,1, 1.0); 
    mat2.SetValue(2,2,-1.0); 
    mat1.Multiply(&mat2,&mat3,true); // C2(z)
    Matrix3D(genname[0],gen[0],&mat4); // C3

    matrix[0]->Copy(&matI);
    matrix[1]->Copy(&mat1);
    matrix[2]->Copy(&mat2);
    matrix[3]->Copy(&mat3);
    for (i=4;i<12;i++)
    {
      mat3.Multiply(matrix[i-4],matrix[i],true); // T
    }
    if (pg[0]=='T') 
    {
      Matrix3D(genname[3],gen[3],&mat5); // Gd
      for (i=12;i<h;i++)
      {
        mat5.Multiply(matrix[i-12],matrix[i],true); // Td
      }
    }
    else
    {
      mat6.SetZero();
      Matrix3D(genname[3],gen[3],&mat5); // C2(xy)
      Matrix3D(genname[4],gen[4],&mat6); // I
      for (i=12;i<h;i++)
      {
	if (i<24)
          mat5.Multiply(matrix[i-12],matrix[i],true);// O
        else
          mat6.Multiply(matrix[i-24],matrix[i],true);// Oh
      }
    }
  }
  else if (gen.size()==1) 
  {
    Matrix3D(genname[0],gen[0],&mat1); 
    mat2.Copy(&matI);

    matrix[0]->Copy(&matI);
    for (i=1;i<h;i++)
    {
      mat1.Multiply(&mat2,matrix[i],true);
    }
  }
  else if (gen.size()==2) 
  {
    mat3.SetZero();
    mat4.SetZero();
    hh = h/2;
    mat3.Copy(&matI);
    Matrix3D(genname[0],gen[0],&mat1); 
    Matrix3D(genname[1],gen[1],&mat2); 

    matrix[0]->Copy(&matI);
    for (i=1;i<h;i++)
    {
      if (i<hh) mat1.Multiply(matrix[i-1],matrix[i],true);
      else mat2.Multiply(matrix[i-hh],matrix[i],true);
    }
  }
  else if (gen.size()==3) 
  {
    Matrix3D(genname[0],gen[0],&mat1); 
    Matrix3D(genname[1],gen[1],&mat2); 
    Matrix3D(genname[2],gen[2],&mat3); 
    hh = h/4;
    mat4.Copy(&matI);
    mat2.Multiply(&mat3,&mat5,true);

    matrix[0]->Copy(&matI);
    for (i=1;i<h;i++)
    {
      if (i<hh) mat1.Multiply(matrix[i-1],matrix[i],true);
      else if (i<2*hh) 
	mat2.Multiply(matrix[i-hh],matrix[i],true);
      else if (i<3*hh) 
	mat3.Multiply(matrix[i-2*hh],matrix[i],true);
      else mat5.Multiply(matrix[i-3*hh],matrix[i],true);
    }
  }

  // Get names for all matrices
  for (i=0;i<h;i++)
  {
    GetMatrix3DName(matrix[i],name[i]);
  }
}

// Build 3D matrix representation for a single operation
void Symmetry::Matrix3D(const char* opname,Vector* opvector,Matrix* opmatrix)
{
  char str[MAXSTR];
  double angle;
  Matrix rmat(3,3);
  int m,n;

  // Default element is zero 
  opmatrix->SetZero();

  // Identity, E
  if (opname[0]=='E') 
  {
    opmatrix->SetValue(0,0,1.0);
    opmatrix->SetValue(1,1,1.0);
    opmatrix->SetValue(2,2,1.0);
  }
  // Inversion, i
  else if (opname[0]=='I') 
  {
    opmatrix->SetValue(0,0,-1.0);
    opmatrix->SetValue(1,1,-1.0);
    opmatrix->SetValue(2,2,-1.0);
  }
  // Reflection Gv, Gh and Gd 
  else if (opname[0]=='G') 
  {
    opvector->GetReflectionMatrix(opmatrix);
  }
  // Rotation Cn,m 
  else if (opname[0]=='C') 
  {
    strcpy(str,opname);
    str[4] = '\0';
    m = atoi(&str[3]);
    str[2] = '\0';
    n = atoi(&str[1]);
    angle = 360.0/double(n);
    if (m!=0) angle *= double(m);
    opvector->GetRotationMatrix(angle,opmatrix);
  }
  // Improper rotation Sn,m 
  else if (opname[0]=='S') 
  {
    Matrix mat(3,3);

    strcpy(str,opname);
    str[5] = '\0';
    m = atoi(&str[3]);
    str[2] = '\0';
    n = atoi(&str[1]);
    angle = 360.0/double(n);

    opvector->GetRotationMatrix(angle,&rmat);

    Matrix refmat(3,3);
    opvector->GetReflectionMatrix(&refmat);

    refmat.Multiply(&rmat,opmatrix,false);
  }
  else cout << "Unknown matrix"<<endl;
}

// Get NAME of 3D matrix for operation
void Symmetry::GetMatrix3DName(Matrix* mat,char* mtype)
{
  double det,rtrace;
  int angle,side,trace;

  // Determinant
  det = (*mat)(0,0)*(*mat)(1,1)*(*mat)(2,2) + 
        (*mat)(0,1)*(*mat)(1,2)*(*mat)(2,0) + 
	(*mat)(0,2)*(*mat)(1,0)*(*mat)(2,1) - 
	(*mat)(0,2)*(*mat)(1,1)*(*mat)(2,0) - 
	(*mat)(0,1)*(*mat)(1,0)*(*mat)(2,2) - 
	(*mat)(0,0)*(*mat)(1,2)*(*mat)(2,1);

  // Characterization
  if (ABS(det)-1.0>SYMTOL)
  {
    cout << "Symmetry::GetMatrix3DName, not orthogonal"<<endl;
    cout << "Determinant: "<<det<<endl;
  }
  if (det>0) side = 1;
  else side = -1;

  rtrace = (*mat)(0,0)+(*mat)(1,1)+(*mat)(2,2);
  if (ABS(rtrace-3)<SYMTOL) trace = 3;
  else if (ABS(rtrace+3)<SYMTOL) trace = -3;
  else if (ABS(rtrace-1)<SYMTOL) trace = 1;
  else if (ABS(rtrace+1)<SYMTOL) trace = -1;
  else trace = 0;

  // Naming 
  angle = 0;
  if (side==1) 
  {
    if (trace==3) strcpy(mtype,"E");
    else if (-1==trace) strcpy(mtype,"C2,1");
    else 
    {
      strcpy(mtype,"C");
      angle = int(round(180.0*acos(0.5*(rtrace-1.0))/M_PI));
    }
  }
  else if (-1==side) 
  {
    if (-3==trace) strcpy(mtype,"I");
    else if (1==trace)
    {
      if (int(round((*mat)(2,2)))==1) 
      {
        if (int(round(ABS((*mat)(0,0))))==0) strcpy(mtype,"GD  ");
        else strcpy(mtype,"GV  ");
      }
      else strcpy(mtype,"GH  ");
    }
    else 
    {
      strcpy(mtype,"S");
      angle = int(round(180.0*acos(0.5*(rtrace+1.0))/M_PI));
    }
  }
  else 
  {
    cout << "Symmetry, 3D MATRIX IS NOT ORTHOGONAL"<<endl;
    cout << "DETRMINANT: "<<det<<endl;
  }
  
  if (angle!=0)
  {
    if (angle==120) strcpy(&mtype[1],"3,1");
    else if (angle==240) strcpy(&mtype[1],"3,2");
    else if (angle==90) strcpy(&mtype[1],"4,1");
    else if (angle==270) strcpy(&mtype[1],"4,3");
    else if (angle==72) strcpy(&mtype[1],"5,1");
    else if (angle==144) strcpy(&mtype[1],"5,2");
    else if (angle==216) strcpy(&mtype[1],"5,3");
    else if (angle==288) strcpy(&mtype[1],"5,4");
    else if (angle==60) strcpy(&mtype[1],"6,1");
    else if (angle==300) strcpy(&mtype[1],"6,5");
    else if (angle==36) strcpy(&mtype[1],"10,1");
    else if (angle==108) strcpy(&mtype[1],"10,3");
    else 
    {
      cout << "Symmetry, incomplete programming"<<endl;
      cout << "Angle: "<<angle<<endl;
    }
  }
}

// Build Symmetry Adapted Linear Combinations
void Symmetry::BuildSALCs(Basis* basis,Matrix* U, Matrix* X)
{
  int i,h;
  int iclas,iop,imo,jmo;

  cout << endl;
  cout << " === Symmetry adapted linear combinations ==="<<endl;
  cout << endl;

  cout << " Point group: "<<point_group<<endl;

  // Dimensions
  GroupOrder(point_group,&h);
  cout << " Group order: "<<h<<endl;

  // Memory allocation
  vector<Matrix*> op3dm;
  vector<char*> opname;

  op3dm.clear();
  opname.clear();
  for (i=0;i<h;i++)
  {
    opname.push_back( new char[10] );
    op3dm.push_back( new Matrix(3,3) );
  }

  // 3D reducible representation
  char spdf[10] = "spdfghijk";
  if (point_group[0]=='K') 
  {
    for (i=0;i<h;i++)
      sprintf(opname[i],"%c",spdf[i]);
  }
  else Reducible3D(op3dm,opname,h);

  for (i=0;i<h;i++)
    op3dm[i]->PrintOut(opname[i],10,3); // Print 3D rep

  // Classes 
  Classes(point_group,op3dm,opname,h);

  cout << "ORDENADAS "<<endl;
  for (i=0;i<h;i++)
    op3dm[i]->PrintOut(opname[i],10,3); // Print 3D rep

  // Get SALCs 
  int dbas = basis->nco;
  int lbasmax = basis->LMax();
  Matrix o(dbas,dbas);
  Matrix coup(dbas,dbas);
  Matrix pchi(dbas,number_of_classes);
  Matrix chi(dbas,number_of_classes);

  o.Copy(X);

  U->Transform(&o);

  double *eig;
  eig = new double[dbas];
  U->Diagonalize(eig); 
  U->PrintOut("U",10,3);

  for (i=0;i<dbas;i++)
    cout << "EIG: "<<i<<" "<<fixed<<setprecision(10)<<eig[i]<<endl;

  U->Multiply(&o,&coup,false);
  U->Copy(&coup);

  int d,llmo,llop,no,ulmo;
  double s;

  // Prepare characters 
  //coup.SetZero();
  for (iclas=0;iclas<number_of_classes;iclas++)
  {
    iop = llclas[iclas];
    if (point_group[0]!='K')
    {
      op3dm[iop]->PrintOut(opname[iop],10,4); // Print 3D rep
      // AO representation for this operation
      ReducibleAO(basis,op3dm[iop],&o);
      //o.PrintOut(opname[iop],5,2);
      // Diagonal elements in MO representation 
      o.Transform(U);
      //o.PrintOut(opname[iop],5,2);
    }
    for (imo=0;imo<dbas;imo++)
    {
      if (point_group[0]=='K')
      {
	if (iclas<=lbasmax) pchi.SetValue(imo,iclas,1.0);
	else pchi.SetValue(imo,iclas,0.0);
      }
      else
      {
        pchi.SetValue(imo,iclas,o(imo,imo));
      }
    }
  }
  pchi.PrintOut("PCHI",10,3);

  // Get IRREP for each SALC 
  chi.SetZero();
  ulmo = -1;
  llmo = -1;
  while (ulmo<dbas-1)
  {
    llmo = ulmo + 1;
    //if (point_group[1]=='*') 
    {
      ulmo = llmo;
      while (ulmo<dbas-1)
      {
        if (ABS(eig[ulmo+1]-eig[llmo])<0.00001) ulmo++;
        else break;
      }
    }
    if (point_group[0]=='K') 
    {
      int theclas = (ulmo-llmo)/2;
      for (imo=llmo;imo<=ulmo;imo++)
        chi.SetValue(imo,theclas,1.0);
    }
    else
    {
      for (iclas=0;iclas<number_of_classes;iclas++)
      {
        s = 0.0;
        for (imo=llmo;imo<=ulmo;imo++)
          s += pchi(imo,iclas);
        for (imo=llmo;imo<=ulmo;imo++)
          chi.SetValue(imo,iclas,s);
      }
    }
  }
  chi.PrintOut("CHI",10,3);

  // Group according to IRREP 
  llirrep.clear();
  imo = 0;
  while (imo<dbas)
  {
    llirrep.push_back(imo);
    jmo = imo + 1;
    while (jmo<dbas)
    {
      // Check they are the same
      bool same = true;
      for (iclas=0;iclas<number_of_classes;iclas++)
      {
        int dimo = int(round(chi(imo,iclas)));
        int djmo = int(round(chi(jmo,iclas)));
	if (dimo!=djmo) same = false;
      }
      if (same)
      {
        imo++;
	U->SwitchColumns(imo,jmo);
        chi.SwitchRows(imo,jmo);
      }
      jmo++;
    }
    imo++;
  }
  chi.PrintOut("ACHI",10,3);

  delete eig;

  size_t irrep,nirrep;

  // Mulliken symbols for IRREPs 
  nirrep = llirrep.size();
  mulliken.clear();
  for (irrep=0;irrep<llirrep.size();irrep++)
    mulliken.push_back( new char[10] );

  if (point_group[0]=='K') 
  {
    for (irrep=0;irrep<nirrep;irrep++)
    {
      imo = llirrep[irrep];
      for (iclas=0;iclas<number_of_classes;iclas++)
      {
        llop = llclas[iclas];
	if (chi(imo,iclas)==1.0)
	  sprintf(mulliken[irrep],"%c",spdf[iclas]);
      }
    }
  }
  else
  {
    Mulliken(opname,&chi);
  }


  cout << endl;
  cout << " Computed table of characters (pseudo-Mulliken labels)"<<endl;
  cout <<setw(5)<<" ";
  for (iclas=0;iclas<number_of_classes;iclas++)
  {
    llop = llclas[iclas];
    cout <<setw(5)<<opname[llop];
  }
  cout <<endl; 
  for (irrep=0;irrep<nirrep;irrep++)
  {
    imo = llirrep[irrep];
    cout <<setw(5)<<mulliken[irrep];
    for (iclas=0;iclas<number_of_classes;iclas++)
    {
      cout << setw(5) << fixed << setprecision(0) << chi(imo,iclas);
    }
    cout <<endl; 
  }
  cout << endl;

  cout << endl;
  cout << " Distribution of SALCs:"<<endl;
  for (irrep=0;irrep<nirrep;irrep++)
  {
    llmo = llirrep[irrep];
    if (irrep==nirrep-1) ulmo = dbas - 1;
    else ulmo = llirrep[irrep+1]-1;
    cout <<setw(5) <<ulmo-llmo+1 
	 <<" From "<<setw(5)<<llmo 
	 <<" to   "<<setw(5)<<ulmo
	 <<" in   "<<mulliken[irrep]<<endl; 
  }
  cout << endl;

  // Free memory
  op3dm.clear();
  opname.clear();

}

// Identify classes.
void Symmetry::Classes(const char* pg,vector<Matrix*> matrix,vector<char*> name,int h)
{
  char holdname[10];
  int i,iclas,j,k,nop;

  // Atom
  if (pg[0]=='K')
  {
    llclas.clear();
    for (i=0;i<h;i++)
      llclas.push_back(i);
    number_of_classes = h;
    return;
  }

  int conjug[h];
  Matrix a(3,3);
  Matrix b(3,3);
  Matrix c(3,3);
  Matrix x(3,3);
  Matrix tmp(3,3);
  Matrix tmp2(3,3);

  for (i=0;i<h;i++)
    conjug[i] = -1;

  number_of_classes = 0;
  for (i=0;i<h;i++)
  {
    if (-1<conjug[i]) continue;
    a.Copy( matrix[i] );
    for (j=0;j<h;j++)
    {
      x.Copy( matrix[j] );

      // b = x a x^t
      tmp.Copy(&a);
      x.Transpose();
      tmp.Multiply(&x,&tmp2,true);
      x.Transpose();
      tmp2.Multiply(&x,&b,false);
    
      for (k=0;k<h;k++)
      {
	if (-1<conjug[k]) continue;
        c.Copy( matrix[k] );
	c.Scale(-1.0);
	c.Add(&b);
	if (c.AbsoluteSum()<=0.01)
	{
	  conjug[k] = number_of_classes;
	  break;
	}
	else if (k==h)
	{
          cout << "Symmetry::Classes, unbound group"<<endl;
	}
      }
    }
    number_of_classes++;
  }

  llclas.clear();
  nop = 0;
  for (iclas=0;iclas<number_of_classes;iclas++)
  {
    llclas.push_back(nop);
    for (i=0;i<h;i++)
    {
      if (iclas==conjug[i])
      {
        a.Copy( matrix[nop] );
        matrix[nop]->Copy( matrix[i] );
        matrix[i]->Copy( &a );
	strcpy(holdname,name[nop]);
	strcpy(name[nop],name[i]);
	strcpy(name[i],holdname);
	k = conjug[nop];
	conjug[nop] = conjug[i];
	conjug[i] = k;
	nop++;
      }
    }
  }

  if (nop!=h) cout << "Symmetry::Classes, wrong number of operations"<<endl;
}

// Build AO basis matrix based on 3D representation.
void Symmetry::ReducibleAO(Basis* basis,Matrix* m3d,Matrix* mao)
{
  size_t iset,ishl,jset,jshl;
  int ana,dao,i,iatom,j,k,katom,lla,llb,lmax;
  double s;
  double ra[3],rb[3];
  double **intblk;
  Shell *sa,*sb;

  lmax = basis->LMax();

  vector<Matrix*> ccm;
  ccm.clear();
  for (i=0;i<=lmax;i++)
  {
    dao = ((i+1)*(i+2))/2;
    ccm.push_back( new Matrix( dao, dao ) );
    CCM(ccm[i],m3d,i);
    ccm[i]->PrintOut("CCM",20,10);
  }

  dao = ((lmax+1)*(lmax+2))/2;
  intblk = new double*[dao];
  for (i=0;i<dao;i++)
    intblk[i] = new double[dao];

  mao->SetZero();
  for (size_t igrp=0;igrp<grp->Size();igrp++)
  {
    iatom = grp->loi[igrp]->number[0];
    ana = mol->atom[iatom]->atomic_number;
    if (ana==0) continue;
    size_t n = grp->loi[igrp]->Size();
    for (size_t id=0;id<n;id++)
    {
      iatom = grp->loi[igrp]->number[id];
      basis->mol->atom[iatom]->Double(rb); 
      m3d->VectorMultiply(rb,ra);
      /* // Do not move to katom to avoid moving MO coefficients
      cout << "ATOM: "<<iatom<<endl;
      katom = Match(igrp,rb);
      cout << "TRANSFORMS TO: "<<iatom<<endl;
      basis->mol->atom[iatom]->Double(ra); 
      */
      iset = (unsigned)iatom;
      for (ishl=0;ishl<basis->set[iset]->shell.size();ishl++)
      {
        sa = basis->set[iset]->shell[ishl];
        lla = basis->set[iset]->ll + sa->ll;
        for (jset=0;jset<basis->set.size();jset++)
        {
          basis->mol->atom[jset]->Double(rb); 
          for (jshl=0;jshl<basis->set[jset]->shell.size();jshl++)
          {
            sb = basis->set[jset]->shell[jshl];
            llb = basis->set[jset]->ll + sb->ll;
            sys->gaussi->Overlap(ra,rb,sa,sb,intblk,0,true);
            for (i=0;i<sa->nco;i++)
	    {
              for (j=0;j<sb->nco;j++)
	      {
		s = 0.0;
                for (k=0;k<sa->nco;k++)
		{
		  s += (*ccm[sa->l])(i,k)*intblk[k][j];
		}
                mao->ShiftValue(llb+j,lla+i,s);
	      }
	    }
          }
        }
      }
    }
  }

  ccm.clear();
  for (i=0;i<dao;i++)
    delete[] intblk[i];
  delete[] intblk;
}


// Get Mulliken type symbols
void Symmetry::Mulliken(vector<char*> opname,Matrix* chi)
{
  char pmlk[MAXSTR];
  int ch,iclas,imo,iop;


  size_t irrep;
  size_t nirrep = mulliken.size();
  char dimstr[7] = "BAETGH";

  for (irrep=0;irrep<nirrep;irrep++)
  {
    imo = llirrep[irrep];

    // First character
    for (iclas=0;iclas<number_of_classes;iclas++)
    {
      iop = llclas[iclas];
      if ( strncmp(opname[iop],"E",1)==0) 
      {
        ch = int(round((*chi)(imo,iclas)));
        sprintf(mulliken[irrep],"%d-%c",irrep,dimstr[ch]);
      }
      break;
    }
    if ((mulliken[irrep][2]=='A')||
	(mulliken[irrep][3]=='A'))
    {
      strcpy(pmlk,point_group);
      if (pmlk[0]=='D') pmlk[0] = 'C';
      pmlk[2] = '\0';
      for (iclas=0;iclas<number_of_classes;iclas++)
      {
        iop = llclas[iclas];
        if (strncmp(opname[iop],pmlk,2)==0)
        {
          ch = int(round((*chi)(imo,iclas)));
          if (ch<0)
	  {
	    sprintf(mulliken[irrep],"%zu-B",irrep);
	  }
          break;
        }
      }
    }
  
    // g/u (Universal)
    for (iclas=0;iclas<number_of_classes;iclas++)
    {
      iop = llclas[iclas];
      if ( strncmp(opname[iop],"I",1)==0) 
      {
        ch = int(round((*chi)(imo,iclas)));
        strcpy(pmlk,mulliken[irrep]);
        if (ch>0) sprintf(mulliken[irrep],"%sg",pmlk);
        else sprintf(mulliken[irrep],"%su",pmlk);
        break;
      }
    }
  }
}

// AO transformation by an operation.
void Symmetry::CCM(Matrix* ccm,Matrix* t,int l)
{
  int ac,ax,ay,az,bc,bx,by,bz,ix,iy,iz,jx,jy,jz;
  double wxi,wxj,wyi,wyj,wzi,wzj;

  ccm->SetZero();
  for (ax=0;ax<=l;ax++)
  {
    for (ay=0;ay<=l-ax;ay++)
    {
      az = l - ax - ay;
      ac = raop[ax][ay][az];
      for (ix=0;ix<=ax;ix++)
      {
	wxi = Noverk(ax,ix)*
	      pow((*t)(0,0),ax-ix);
        for (jx=0;jx<=ix;jx++)
        {
	  wxj = wxi*Noverk(ix,jx)*
		    pow((*t)(0,1),ix-jx)*
		    pow((*t)(0,2),jx);
          for (iy=0;iy<=ay;iy++)
          {
	    wyi = wxj*Noverk(ay,iy)*
		      pow((*t)(1,0),ay-iy);
            for (jy=0;jy<=iy;jy++)
            {
	      wyj = wyi*Noverk(iy,jy)*
		        pow((*t)(1,1),iy-jy)*
		        pow((*t)(1,2),jy);
              for (iz=0;iz<=az;iz++)
              {
	        wzi = wyj*Noverk(az,iz)*
			  pow((*t)(2,0),az-iz);
                bx = ax - ix + ay - iy + az - iz;
                for (jz=0;jz<=iz;jz++)
                {
	          wzj = wzi*Noverk(iz,jz)*
			    pow((*t)(2,1),iz-jz)*
		            pow((*t)(2,2),jz);
                  bz = jx + jy + jz;
                  by = ix - jx + iy - jy + iz - jz;
                  bc = raop[bx][by][bz];
                  ccm->ShiftValue(ac,bc,wzj);
		}
	      }
	    }
	  }
        }
      }
    }
  }
  ccm->Transpose();
}


