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
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

#include <Element.h>
#include <Internals.h>
#include <Matrix.h>

using namespace std;

namespace {

typedef vector<double> Vec;
const double PI=3.14159265358979323846;
const double LINEAR=170.0*PI/180.0,FOLDED=10.0*PI/180.0;   // bends outside (10,170) degrees are not ordinary bends
const double ACTIVE=1.0e-7;                                // A10, A13

void Sub(const Vec& x,int a,int b,double* d) { for (int k=0;k<3;k++) d[k]=x[3*a+k]-x[3*b+k]; }
double Dot(const double* a,const double* b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
double Norm(const double* a) { return sqrt(Dot(a,a)); }
void Cross(const double* a,const double* b,double* c)
{
  c[0]=a[1]*b[2]-a[2]*b[1]; c[1]=a[2]*b[0]-a[0]*b[2]; c[2]=a[0]*b[1]-a[1]*b[0];
}
double Angle(const Vec& x,int a,int b,int c)   // A3, vertex b
{
  double u[3],v[3]; Sub(x,a,b,u); Sub(x,c,b,v);
  return acos(max(-1.0,min(1.0,Dot(u,v)/(Norm(u)*Norm(v)))));
}

// Symmetric eigenproblem: ascending eigenvalues w, eigenvector k in column k of v.
void Eigen(const Vec& a,int n,Vec& w,Vec& v)
{
  w.assign(n,0.0); v=a;
  if (n==0) return;
  Matrix m(n,n);
  copy(a.begin(),a.end(),m.values);
  m.Diagonalize(&w[0]);
  copy(m.values,m.values+n*n,v.begin());
}

// c = a b^T, a is n x k and b is m x k
void MulT(const Vec& a,const Vec& b,int n,int m,int k,Vec& c)
{
  c.assign(n*m,0.0);
  for (int i=0;i<n;i++) for (int j=0;j<m;j++)
  {
    double s=0.0;
    for (int l=0;l<k;l++) s+=a[i*k+l]*b[j*k+l];
    c[i*m+j]=s;
  }
}

// Derivatives of one primitive with respect to its atoms (A6-A8).
void Row(const Primitive& p,const Vec& x,double d[4][3])
{
  const int* a=p.atom;
  if (p.kind==Primitive::Stretch)
  {
    double e[3]; Sub(x,a[1],a[0],e); const double r=Norm(e);
    for (int k=0;k<3;k++) { d[0][k]=-e[k]/r; d[1][k]=e[k]/r; }
  }
  else if (p.kind==Primitive::Bend)
  {
    double u[3],v[3]; Sub(x,a[0],a[1],u); Sub(x,a[2],a[1],v);
    const double ru=Norm(u),rv=Norm(v),c=max(-1.0,min(1.0,Dot(u,v)/(ru*rv))),s=sqrt(1.0-c*c);
    for (int k=0;k<3;k++)
    {
      d[0][k]=(c*u[k]/ru-v[k]/rv)/(ru*s);
      d[2][k]=(c*v[k]/rv-u[k]/ru)/(rv*s);
      d[1][k]=-d[0][k]-d[2][k];
    }
  }
  else if (p.kind==Primitive::LinearBend)
  {
    // each arm turns about the fixed axis: d(azimuth)/dr = axis x r / |r projected|^2
    double u[3],v[3],wu[3],wv[3]; Sub(x,a[0],a[1],u); Sub(x,a[2],a[1],v);
    Cross(p.axis,u,wu); Cross(p.axis,v,wv);
    const double pu=Dot(u,u)-Dot(u,p.axis)*Dot(u,p.axis),pv=Dot(v,v)-Dot(v,p.axis)*Dot(v,p.axis);
    for (int k=0;k<3;k++) { d[0][k]=-wu[k]/pu; d[2][k]=wv[k]/pv; d[1][k]=-d[0][k]-d[2][k]; }
  }
  else
  {
    double e12[3],e23[3],e34[3],n1[3],n2[3];
    Sub(x,a[1],a[0],e12); Sub(x,a[2],a[1],e23); Sub(x,a[3],a[2],e34);
    const double r12=Norm(e12),r23=Norm(e23),r34=Norm(e34);
    for (int k=0;k<3;k++) { e12[k]/=r12; e23[k]/=r23; e34[k]/=r34; }
    const double c2=-Dot(e12,e23),c3=-Dot(e23,e34);   // cosines of the bends at atoms 1 and 2
    Cross(e12,e23,n1); Cross(e34,e23,n2);
    for (int k=0;k<3;k++) { d[0][k]=-n1[k]/(r12*(1.0-c2*c2)); d[3][k]=-n2[k]/(r34*(1.0-c3*c3)); }
    for (int k=0;k<3;k++)
    {
      d[1][k]=(r12*c2/r23-1.0)*d[0][k]-r34*c3/r23*d[3][k];
      d[2][k]=(r34*c3/r23-1.0)*d[3][k]-r12*c2/r23*d[0][k];
    }
  }
}

int Size(Primitive::Kind kind) { return kind==Primitive::Stretch?2:(kind==Primitive::Dihedral?4:3); }

Primitive Make(Primitive::Kind kind,int a,int b,int c=-1,int d=-1)
{
  Primitive p; p.kind=kind; p.atom[0]=a; p.atom[1]=b; p.atom[2]=c; p.atom[3]=d;
  p.axis[0]=p.axis[1]=p.axis[2]=0.0;
  return p;
}

// Removes from every row of B its rigid translation and rotation: a linear bend
// about a fixed axis would let rotations of a non-collinear molecule in.
void RemoveRigid(const Vec& x,Vec& B,int np)
{
  const int n=x.size()/3,nd=3*n;
  double c[3]={0.0,0.0,0.0};
  for (int a=0;a<n;a++) for (int k=0;k<3;k++) c[k]+=x[3*a+k]/n;
  vector<Vec> rigid;
  for (int m=0;m<6;m++)
  {
    Vec t(nd,0.0);
    for (int a=0;a<n;a++)
    {
      if (m<3) t[3*a+m]=1.0;
      else { const int k1=(m-2)%3,k2=(m-1)%3; t[3*a+k1]=-(x[3*a+k2]-c[k2]); t[3*a+k2]=x[3*a+k1]-c[k1]; }
    }
    for (const Vec& u:rigid) { double d=0.0; for (int j=0;j<nd;j++) d+=t[j]*u[j]; for (int j=0;j<nd;j++) t[j]-=d*u[j]; }
    double norm=0.0;
    for (int j=0;j<nd;j++) norm+=t[j]*t[j];
    norm=sqrt(norm);
    if (norm<1.0e-8) continue;   // the rotation about the axis of a linear molecule
    for (int j=0;j<nd;j++) t[j]/=norm;
    rigid.push_back(t);
  }
  for (int i=0;i<np;i++) for (const Vec& u:rigid)
  {
    double d=0.0;
    for (int j=0;j<nd;j++) d+=B[i*nd+j]*u[j];
    for (int j=0;j<nd;j++) B[i*nd+j]-=d*u[j];
  }
}

// Eigenvalues and eigenvectors of G = B B^T (A10) for the primitives of ic.
void GMatrix(const Internals& ic,const Vec& x,Vec& w,Vec& v)
{
  Vec B,G; const int np=ic.prim.size();
  ic.Wilson(x,B);
  RemoveRigid(x,B,np);
  MulT(B,B,np,np,3*ic.Natom(),G);
  Eigen(G,np,w,v);
}

}   // namespace

bool Internals::Linked(const vector<int>& z,const Vec& x,int i,int j)
{
  double d[3]; Sub(x,i,j,d);
  return Norm(d)<=1.3*(ELEMENT_COV_R[z[i]]+ELEMENT_COV_R[z[j]]);
}

Internals::Internals(const vector<int>& iz,const Vec& x) : z(iz),joined(0),pruned(0),prune_undone(false),nvar(0)
{
  const int n=z.size();
  if (n<2 || (int)x.size()!=3*n) { error="needs_two_atoms_and_three_coordinates_each"; return; }
  for (int i=0;i<n;i++)
  {
    if (z[i]<1 || z[i]>MAXATNUM) { error="unknown_element"; return; }
    for (int j=0;j<i;j++) { double d[3]; Sub(x,i,j,d); if (!(Norm(d)>1.0e-6)) { error="coincident_atoms"; return; } }
  }
  Build(x,true);
  if (!error.empty() && pruned>0) { prune_undone=true; Build(x,false); }   // the pruning took a coordinate the molecule needs
}

void Internals::Build(const Vec& x,bool prune)
{
  const int n=z.size();
  prim.clear(); error.clear(); joined=pruned=nvar=0;

  // Stretches: A1, then the closest pair between fragments until one piece.
  vector<int> fragment(n);
  for (int i=0;i<n;i++) fragment[i]=i;
  const auto add_bond=[&](int i,int j)
  {
    prim.push_back(Make(Primitive::Stretch,i,j));
    const int old=fragment[j];
    for (int k=0;k<n;k++) if (fragment[k]==old) fragment[k]=fragment[i];
  };
  for (int i=0;i<n;i++) for (int j=i+1;j<n;j++) if (Linked(z,x,i,j)) add_bond(i,j);
  for (;;)
  {
    int bi=-1,bj=-1; double best=0.0;
    for (int i=0;i<n;i++) for (int j=i+1;j<n;j++) if (fragment[i]!=fragment[j])
    {
      double d[3]; Sub(x,i,j,d);
      if (bi<0 || Norm(d)<best) { best=Norm(d); bi=i; bj=j; }
    }
    if (bi<0) break;
    add_bond(bi,bj); joined++;
  }
  if (prune) pruned+=Prune(x,2*n);
  // what survives pruning: stretches, neighbours, ordinary bends, every bend
  vector<Primitive> stretch; vector< vector<int> > neighbour; set< pair<int,int> > bond; set< vector<int> > bend,angle;
  const auto index=[&]()
  {
    stretch.clear(); bond.clear(); bend.clear(); angle.clear(); neighbour.assign(n,vector<int>());
    for (const Primitive& p:prim)
    {
      const int* a=p.atom;
      if (p.kind==Primitive::Stretch)
      {
        stretch.push_back(p); neighbour[a[0]].push_back(a[1]); neighbour[a[1]].push_back(a[0]);
        bond.insert(make_pair(a[0],a[1])); bond.insert(make_pair(a[1],a[0]));
      }
      else if (p.kind!=Primitive::Dihedral)
      {
        const int key[3]={min(a[0],a[2]),a[1],max(a[0],a[2])};
        angle.insert(vector<int>(key,key+3));
        if (p.kind==Primitive::Bend) bend.insert(vector<int>(key,key+3));
      }
    }
  };
  index();
  const int nstretch=stretch.size();

  // Bends: one per pair of stretches sharing an atom.  At 170 degrees or more it
  // becomes two linear bends about perpendicular fixed axes; deMon2k drops it.
  for (int s=0;s<nstretch;s++) for (int t=s+1;t<nstretch;t++) for (int i=0;i<2;i++) for (int j=0;j<2;j++)
  {
    if (stretch[s].atom[i]!=stretch[t].atom[j]) continue;
    const int a=stretch[t].atom[1-j],b=stretch[s].atom[i],c=stretch[s].atom[1-i];
    if (bond.count(make_pair(a,c))) continue;   // three-membered ring
    const double theta=Angle(x,a,b,c);
    if (theta<=FOLDED) continue;
    if (theta<LINEAR) { prim.push_back(Make(Primitive::Bend,a,b,c)); continue; }
    double e[3],t0[3]={0.0,0.0,0.0}; Sub(x,c,a,e);
    int least=0;
    for (int k=1;k<3;k++) if (fabs(e[k])<fabs(e[least])) least=k;
    t0[least]=1.0;   // the Cartesian axis least parallel to the molecular axis
    Primitive first=Make(Primitive::LinearBend,a,b,c),second=first;
    Cross(e,t0,first.axis); Cross(e,first.axis,second.axis);
    const double n1=Norm(first.axis),n2=Norm(second.axis);
    for (int k=0;k<3;k++) { first.axis[k]/=n1; second.axis[k]/=n2; }
    prim.push_back(first); prim.push_back(second);
  }
  if (prune) pruned+=Prune(x,4*n);
  index();

  // Proper dihedrals a-b-c-d over stretches b-c with ordinary bends, deMon2k rules.
  const auto has=[&](const set< vector<int> >& s,int a,int b,int c) { const int key[3]={min(a,c),b,max(a,c)}; return s.count(vector<int>(key,key+3))>0; };
  vector<bool> central(n,false);
  for (const Primitive& s:stretch)
  {
    const int b=s.atom[0],c=s.atom[1];
    for (int a:neighbour[b]) for (int d:neighbour[c])
    {
      if (a==c || d==b || a==d || !has(bend,a,b,c) || !has(bend,b,c,d)) continue;
      if (bond.count(make_pair(a,d)) || has(angle,a,b,d) || has(angle,a,c,d)) continue;
      prim.push_back(Make(Primitive::Dihedral,a,b,c,d)); central[b]=central[c]=true;
    }
  }
  // Improper dihedral at a 3-neighbour centre no proper dihedral turns about.
  for (int c=0;c<n;c++)
  {
    if (central[c] || neighbour[c].size()!=3) continue;
    vector<int> m=neighbour[c]; sort(m.begin(),m.end());
    for (int r=0;r<3;r++)
    {
      const int a=m[(r+2)%3],b=m[r],d=m[(r+1)%3];
      const double t1=Angle(x,a,c,b),t2=Angle(x,c,b,d);
      if (t1<=FOLDED || t1>=LINEAR || t2<=FOLDED || t2>=LINEAR) continue;
      prim.push_back(Make(Primitive::Dihedral,a,c,b,d)); break;
    }
  }
  if (prune) pruned+=Prune(x,6*n);

  // Active space (A10)
  Vec w,v; const int np=prim.size();
  GMatrix(*this,x,w,v);
  for (int k=0;k<np;k++) if (w[k]>ACTIVE) nvar++;
  U.assign(np*nvar,0.0);
  for (int k=0,col=0;k<np;k++) if (w[k]>ACTIVE) { for (int i=0;i<np;i++) U[i*nvar+col]=v[i*np+k]; col++; }
  bool collinear=true;
  double e[3]; Sub(x,1,0,e);
  for (int i=2;i<n;i++) { double d[3],c[3]; Sub(x,i,0,d); Cross(e,d,c); if (Norm(c)>1.0e-8*Norm(e)*Norm(d)) collinear=false; }
  const int expected=3*n-(collinear?5:6);
  if (nvar<expected) error="rank_deficient: "+to_string(nvar)+" active coordinates, "+to_string(expected)+" needed";
}

// A12.  A spanning tree of stretches is protected; the constructor rebuilds the
// set without pruning if the pruned one loses rank.
int Internals::Prune(const Vec& x,size_t limit)
{
  if (prim.size()<=limit) return 0;
  const int np=prim.size(),n=Natom();
  Vec w,v;
  GMatrix(*this,x,w,v);
  int active=0;
  Vec weight(np,0.0);
  for (int k=0;k<np;k++)
  {
    if (w[k]<=1.0e-2) continue;
    active++;
    for (int i=0;i<np;i++) weight[i]+=v[i*np+k]*v[i*np+k];
  }
  if (active==np) return 0;
  vector<bool> keep(np,false); vector<int> tree(n);
  for (int i=0;i<n;i++) tree[i]=i;
  for (int i=0;i<np;i++) if (prim[i].kind==Primitive::Stretch && tree[prim[i].atom[0]]!=tree[prim[i].atom[1]])
  {
    keep[i]=true;
    const int old=tree[prim[i].atom[1]];
    for (int k=0;k<n;k++) if (tree[k]==old) tree[k]=tree[prim[i].atom[0]];
  }
  vector<int> order(np);
  for (int i=0;i<np;i++) order[i]=i;
  stable_sort(order.begin(),order.end(),[&](int a,int b) { return weight[a]<weight[b]; });
  vector<bool> gone(np,false); int deleted=0;
  for (int o=0;o<np;o++)
  {
    const int i=order[o];
    if (weight[i]>=0.3 && np-deleted<=(int)limit) break;
    if (keep[i]) continue;
    gone[i]=true; deleted++;
    if (np-deleted==active) break;
  }
  const vector<Primitive> before=prim;
  prim.clear();
  for (int i=0;i<np;i++) if (!gone[i]) prim.push_back(before[i]);
  return deleted;
}

double Internals::Value(const Primitive& p,const Vec& x) const
{
  const int* a=p.atom;
  double u[3],v[3],w[3];
  if (p.kind==Primitive::Stretch) { Sub(x,a[1],a[0],u); return Norm(u); }
  if (p.kind==Primitive::Bend) return Angle(x,a[0],a[1],a[2]);
  if (p.kind==Primitive::LinearBend)
  {
    Sub(x,a[0],a[1],u); Sub(x,a[2],a[1],v); Cross(u,v,w);
    const double q=atan2(Dot(w,p.axis),Dot(u,v)-Dot(u,p.axis)*Dot(v,p.axis));
    return q<0.0?q+2.0*PI:q;
  }
  double b1[3],b2[3],b3[3],n1[3],n2[3];   // A4
  Sub(x,a[1],a[0],b1); Sub(x,a[2],a[1],b2); Sub(x,a[3],a[2],b3);
  Cross(b1,b2,n1); Cross(b2,b3,n2);
  return atan2(Norm(b2)*Dot(b1,n2),Dot(n1,n2));
}

void Internals::Wilson(const Vec& x,Vec& B) const
{
  const int np=prim.size(),nd=3*Natom();
  B.assign(np*nd,0.0);
  for (int i=0;i<np;i++)
  {
    double d[4][3]; Row(prim[i],x,d);
    for (int a=0;a<Size(prim[i].kind);a++) for (int k=0;k<3;k++) B[i*nd+3*prim[i].atom[a]+k]=d[a][k];
  }
}

void Internals::Difference(const Vec& xa,const Vec& xb,Vec& ds) const
{
  const int np=prim.size();
  ds.assign(nvar,0.0);
  for (int i=0;i<np;i++)
  {
    double dq=Value(prim[i],xa)-Value(prim[i],xb);
    if (prim[i].kind==Primitive::Dihedral || prim[i].kind==Primitive::LinearBend) dq-=2.0*PI*floor(dq/(2.0*PI)+0.5);
    for (int k=0;k<nvar;k++) ds[k]+=U[i*nvar+k]*dq;
  }
}

void Internals::Active(const Vec& x,Vec& Bs) const
{
  const int np=prim.size(),nd=3*Natom();
  Vec B;
  Wilson(x,B);
  RemoveRigid(x,B,np);
  Bs.assign(nvar*nd,0.0);
  for (int k=0;k<nvar;k++) for (int i=0;i<np;i++) for (int j=0;j<nd;j++) Bs[k*nd+j]+=U[i*nvar+k]*B[i*nd+j];
}

void Internals::Projector(const Vec& x,Vec& Bt) const
{
  const int nd=3*Natom();
  Vec Bs,Gs,w,v;
  Active(x,Bs);
  for (double b:Bs) if (!std::isfinite(b)) { Bt.assign(nvar*nd,numeric_limits<double>::quiet_NaN()); return; }   // see Valid
  MulT(Bs,Bs,nvar,nvar,nd,Gs);
  Eigen(Gs,nvar,w,v);
  Bt.assign(nvar*nd,0.0);
  for (int m=0;m<nvar;m++)
  {
    if (w[m]<=ACTIVE) continue;
    for (int j=0;j<nd;j++)
    {
      double s=0.0;
      for (int k=0;k<nvar;k++) s+=v[k*nvar+m]*Bs[k*nd+j];
      for (int k=0;k<nvar;k++) Bt[k*nd+j]+=v[k*nvar+m]*s/w[m];
    }
  }
}

void Internals::Gradient(const Vec& x,const Vec& gx,Vec& gs) const
{
  const int nd=3*Natom();
  Vec Bt; Projector(x,Bt);
  gs.assign(nvar,0.0);
  for (int k=0;k<nvar;k++) for (int j=0;j<nd;j++) gs[k]+=Bt[k*nd+j]*gx[j];
}

void Internals::Hessian(const Vec& x,const Vec& Hx,Vec& Hs) const
{
  const int nd=3*Natom();
  Vec Bt,half; Projector(x,Bt);
  MulT(Bt,Hx,nvar,nd,nd,half);   // B~ Hx^T
  MulT(half,Bt,nvar,nvar,nd,Hs);
}

bool Internals::Step(const Vec& x0,const Vec& ds,double max_rms,Vec& x,double& scale) const
{
  const int nd=3*Natom();
  scale=1.0;
  for (int restart=0;restart<20;restart++)
  {
    x=x0;
    Vec delta(nvar),Bt,dx(nd),done;
    for (int k=0;k<nvar;k++) delta[k]=scale*ds[k];
    double t=1.0,previous=0.0; bool shrunk=false;
    for (int it=0;it<step_iterations && !shrunk;it++)
    {
      Projector(x,Bt);
      double d2=0.0,x2=0.0;
      for (int j=0;j<nd;j++) { dx[j]=0.0; for (int k=0;k<nvar;k++) dx[j]+=Bt[k*nd+j]*delta[k]; x2+=dx[j]*dx[j]; }
      for (int k=0;k<nvar;k++) d2+=delta[k]*delta[k];
      if (!std::isfinite(x2)) { x=x0; return false; }
      const double residual=sqrt(d2/max(1,nvar));
      if (it>0 && (residual<=step_tolerance || sqrt(x2/nd)<=step_tolerance)) return true;   // A20
      if (it>1) t=residual<previous?min(1.0,1.25*t):max(0.125,0.5*t);   // A21, the 1.25 once
      previous=residual;
      double moved=0.0;
      for (int j=0;j<nd;j++) { x[j]+=t*dx[j]; moved+=(x[j]-x0[j])*(x[j]-x0[j]); }
      moved=sqrt(moved/nd);
      if (max_rms>0.0 && moved-max_rms>1.0e-3) { scale*=max_rms/moved; shrunk=true; break; }   // A23
      Difference(x,x0,done);
      for (int k=0;k<nvar;k++) delta[k]=scale*ds[k]-done[k];
    }
    if (!shrunk) scale*=0.5;   // no convergence: half the step, as deMon2k does (backxyz.f)
  }
  x=x0;
  return false;
}

bool Internals::Valid(const Vec& x) const
{
  const double limit=PI/180.0;
  for (const Primitive& p:prim)
  {
    if (p.kind==Primitive::Stretch || p.kind==Primitive::LinearBend) continue;
    for (int i=0;i<(p.kind==Primitive::Dihedral?2:1);i++)
    {
      const double theta=Angle(x,p.atom[i],p.atom[i+1],p.atom[i+2]);
      if (!(theta>limit && theta<PI-limit)) return false;
    }
  }
  return true;
}
