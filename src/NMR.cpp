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
// chi_mu(B)=exp(-i/2 (B x R_mu).r) chi_mu, p+A con carga -1
#include <cmath>
#include <cstring>
#include <iomanip>
#include <iostream>

#include <ADFT.h>
#include <Array.h>
#include <Atom.h>
#include <Basis.h>
#include <Global.h>
#include <Integrator.h>
#include <Matrix.h>
#include <NMR.h>
#include <QM.h>
#include <SCF.h>
#include <Set.h>
#include <Shell.h>
#include <Species.h>
#include <Structure.h>
#include <System.h>

using namespace std;

namespace
{
typedef vector<double> Vec;
const double ALPHA_FS=1.0/137.035999084;
const int NCART_MAX=150;   // limite por las eri en memoria

// funcion = suma de capas sin normalizar; t[k*n0+o] lleva la componente k a la o
struct Term { Shell s; Vec t; };
typedef vector<Term> Fn;

Shell Primitive(const Shell& a,int l)
{
  Shell s;
  s.l=l; s.z=a.z; s.d=a.d; s.nco=(l+1)*(l+2)/2;
  s.ncsto.assign(s.nco,1.0);
  return s;
}

Fn Base(const Shell& a)
{
  Term t;
  t.s=Primitive(a,a.l);
  t.t.assign(t.s.nco*t.s.nco,0.0);
  for (int k=0;k<t.s.nco;k++) t.t[k*t.s.nco+k]=1.0;
  return Fn(1,t);
}

// agrega a out la capa l desplazada en el eje c, con peso w(n_c)
void Shift(Fn& out,const Term& a,int n0,int c,int dl,double con,double lin,
           bool expo)
{
  const int l=a.s.l+dl;
  if (l<0) return;
  Term b;
  b.s=Primitive(a.s,l);
  if (expo) for (size_t i=0;i<b.s.d.size();i++) b.s.d[i]*=-2.0*b.s.z[i];
  b.t.assign(b.s.nco*n0,0.0);
  for (int x=a.s.l;x>=0;x--)
    for (int y=a.s.l-x;y>=0;y--)
    {
      int n[3]={x,y,a.s.l-x-y};
      const int k=raop[n[0]][n[1]][n[2]];
      const double w=con+lin*n[c];
      n[c]+=dl;
      if (n[c]<0 || w==0.0) continue;
      const int j=raop[n[0]][n[1]][n[2]];
      for (int o=0;o<n0;o++) b.t[j*n0+o]+=w*a.t[k*n0+o];
    }
  out.push_back(b);
}

// (r_c - x) f, con f centrada en a
Fn Times(const Fn& f,int n0,int c,const double* a,double x)
{
  Fn out;
  for (size_t i=0;i<f.size();i++)
  {
    Shift(out,f[i],n0,c,1,1.0,0.0,false);
    if (a[c]!=x) Shift(out,f[i],n0,c,0,a[c]-x,0.0,false);
  }
  return out;
}

Fn Deriv(const Fn& f,int n0,int c)
{
  Fn out;
  for (size_t i=0;i<f.size();i++)
  {
    Shift(out,f[i],n0,c,-1,0.0,1.0,false);
    Shift(out,f[i],n0,c,1,1.0,0.0,true);
  }
  return out;
}

enum Op { OVERLAP, KINETIC, CORE };

struct Pair
{
  Integrator gi;
  double ra[3],rb[3];
  int na,nb;   // componentes originales

  // out += w <a|op|b>
  void Add(Vec& out,double w,const Fn& a,const Fn& b,Op op,const double* c=0)
  {
    for (size_t i=0;i<a.size();i++)
      for (size_t j=0;j<b.size();j++)
      {
        Shell sa=a[i].s,sb=b[j].s;
        const int m=sa.nco,n=sb.nco;
        const int big=(sa.l+sb.l+3)*(sa.l+sb.l+4)/2;
        Vec buf(big*big,0.0);
        vector<double*> p(big);
        for (int k=0;k<big;k++) p[k]=&buf[k*big];
        double r[3];
        if (c) memcpy(r,c,sizeof r);
        if (op==OVERLAP) gi.Overlap(ra,rb,&sa,&sb,&p[0],0,false);
        else if (op==KINETIC) gi.Kinetic(ra,rb,&sa,&sb,&p[0],0,false);
        else gi.Core(ra,rb,r,&sa,&sb,&p[0],0,0,false);
        for (int k=0;k<m;k++)
          for (int l=0;l<n;l++)
            for (int u=0;u<na;u++)
              for (int v=0;v<nb;v++)
                out[u*nb+v]+=w*a[i].t[k*na+u]*p[k][l]*b[j].t[l*nb+v];
      }
  }

  // <a|(rN x grad)_b / rN^3|b> = e_bcd <d_c a|1/rN|d_d b>
  void PSO(Vec& out,double w,const Fn& a,const Fn& b,int k,const double* c)
  {
    const int i=(k+1)%3,j=(k+2)%3;
    Add(out,w,Deriv(a,na,i),Deriv(b,nb,j),CORE,c);
    Add(out,-w,Deriv(a,na,j),Deriv(b,nb,i),CORE,c);
  }
};

void Store(Vec& m,int n,const NMRShell& a,const NMRShell& b,const Vec& blk)
{
  for (int i=0;i<a.s->nco;i++)
    for (int j=0;j<b.s->nco;j++)
      m[(a.off+i)*n+b.off+j]=a.s->ncsto[i]*b.s->ncsto[j]*blk[i*b.s->nco+j];
}

// g_a=((AB x r)_a ...) desde v (capa normal) y up (capa 0 subida), AB=A-B
void Rotate(const NMRShell& q0,const double* R,size_t rest,const Vec& v,
            const Vec& up,Vec (&g)[3])
{
  const int l0=q0.s->l;
  for (int a=0;a<3;a++)
  {
    const int b=(a+1)%3,c=(a+2)%3;
    const double shift=R[b]*q0.r[c]-R[c]*q0.r[b];
    g[a].resize(v.size());
    for (int x=l0;x>=0;x--) for (int y=l0-x;y>=0;y--)
    {
      const int i=raop[x][y][l0-x-y];
      int nb[3]={x,y,l0-x-y},nc[3]={x,y,l0-x-y};
      nb[b]++; nc[c]++;
      const size_t ib=raop[nb[0]][nb[1]][nb[2]],ic=raop[nc[0]][nc[1]][nc[2]];
      for (size_t e=0;e<rest;e++)
        g[a][i*rest+e]=q0.s->ncsto[i]*(R[b]*up[ic*rest+e]-R[c]*up[ib*rest+e])
                       +shift*v[i*rest+e];
    }
  }
}

int PairIndex(int i,int j)
{
  return i>=j ? i*(i+1)/2+j : j*(j+1)/2+i;
}
}

void NMROneElectron(const vector<NMRShell>& shell,const vector<NMRNucleus>& charge,
                    const vector<NMRNucleus>& probe,NMRData& d)
{
  const int n=d.n;
  const Vec zero(size_t(n)*n,0.0);
  for (int a=0;a<3;a++) { d.s[a]=zero; d.f[a]=zero; }
  d.pso_n.assign(3*probe.size(),zero);
  d.dia_n.assign(9*probe.size(),zero);
  Pair p;
  for (size_t I=0;I<shell.size();I++)
    for (size_t J=0;J<shell.size();J++)
    {
      const NMRShell &A=shell[I],&B=shell[J];
      p.na=A.s->nco; p.nb=B.s->nco;
      memcpy(p.ra,A.r,sizeof p.ra);
      memcpy(p.rb,B.r,sizeof p.rb);
      const Fn mu=Base(*A.s),nu=Base(*B.s);
      const double R[3]={A.r[0]-B.r[0],A.r[1]-B.r[1],A.r[2]-B.r[2]};
      const Vec blank(p.na*p.nb,0.0);
      Fn x[3];   // ((R_mu - R_nu) x r)_a mu
      for (int a=0;a<3;a++)
      {
        const int b=(a+1)%3,c=(a+2)%3;
        const Fn rb=Times(mu,p.na,b,A.r,0.0),rc=Times(mu,p.na,c,A.r,0.0);
        for (size_t k=0;k<rc.size();k++)
        { x[a].push_back(rc[k]); for (double& t:x[a].back().t) t*=R[b]; }
        for (size_t k=0;k<rb.size();k++)
        { x[a].push_back(rb[k]); for (double& t:x[a].back().t) t*=-R[c]; }
      }
      for (int a=0;a<3;a++)
      {
        const int b=(a+1)%3,c=(a+2)%3;
        Vec s=blank,f=blank;
        p.Add(s,0.5,x[a],nu,OVERLAP);
        p.Add(f,0.5,x[a],nu,KINETIC);
        for (size_t k=0;k<charge.size();k++)
          p.Add(f,-0.5*charge[k].z,x[a],nu,CORE,charge[k].r);
        // -1/2 <mu|((r - R_nu) x grad)_a nu>
        p.Add(f,-0.5,Times(mu,p.na,b,A.r,B.r[b]),Deriv(nu,p.nb,c),OVERLAP);
        p.Add(f,0.5,Times(mu,p.na,c,A.r,B.r[c]),Deriv(nu,p.nb,b),OVERLAP);
        Store(d.s[a],n,A,B,s);
        Store(d.f[a],n,A,B,f);
      }
      for (size_t N=0;N<probe.size();N++)
      {
        const double* rn=probe[N].r;
        for (int b=0;b<3;b++)
        {
          Vec v=blank;
          p.PSO(v,-1.0,mu,nu,b,rn);
          Store(d.pso_n[3*N+b],n,A,B,v);
        }
        // <mu| rN_c (r-R_nu)_b / rN^3 |nu>
        Vec g[3][3];
        for (int b=0;b<3;b++)
        {
          const Fn rnu=Times(nu,p.nb,b,B.r,B.r[b]);
          for (int c=0;c<3;c++)
          {
            g[c][b]=blank;
            p.Add(g[c][b],1.0,Deriv(mu,p.na,c),rnu,CORE,rn);
            p.Add(g[c][b],1.0,mu,Deriv(rnu,p.nb,c),CORE,rn);
          }
        }
        for (int a=0;a<3;a++)
          for (int b=0;b<3;b++)
          {
            Vec v=blank;
            p.PSO(v,0.5,x[a],nu,b,rn);
            for (size_t k=0;k<v.size();k++)
            {
              if (a==b) v[k]+=0.5*(g[0][0][k]+g[1][1][k]+g[2][2][k]);
              v[k]-=0.5*g[a][b][k];
            }
            Store(d.dia_n[9*N+3*a+b],n,A,B,v);
          }
      }
    }
}

void NMRTwoElectron(const vector<NMRShell>& shell,int n,const Vec& D,
                    Vec (&J)[3],Vec (&X)[3],Vec& eri)
{
  const int np=n*(n+1)/2;
  eri.assign(size_t(np)*np,0.0);
  for (int a=0;a<3;a++) { J[a].assign(size_t(n)*n,0.0); X[a]=J[a]; }
  Integrator gi;
  gi.SetInteraction(&GammaCoulomb);
  Vec buf(size_t(MAXNCO)*MAXNCO*MAXNCO*MAXNCO);
  typedef double Quad[MAXNCO][MAXNCO][MAXNCO];
  Quad* blk=reinterpret_cast<Quad*>(&buf[0]);
  for (size_t I=0;I<shell.size();I++)
  for (size_t Jj=0;Jj<=I;Jj++)
  for (size_t K=0;K<shell.size();K++)
  for (size_t L=0;L<=K;L++)
  {
    const NMRShell* q[4]={&shell[I],&shell[Jj],&shell[K],&shell[L]};
    Shell s[4];
    double r[4][3];
    int m[4];
    for (int k=0;k<4;k++)
    {
      s[k]=Primitive(*q[k]->s,q[k]->s->l);
      memcpy(r[k],q[k]->r,sizeof r[k]);
      m[k]=s[k].nco;
    }
    const size_t size=size_t(m[0])*m[1]*m[2]*m[3];
    Vec v(size,0.0),g[3];
    bool skip[2];
    auto Norm=[&](int i,int j,int k,int l)
    { return q[0]->s->ncsto[i]*q[1]->s->ncsto[j]*
             q[2]->s->ncsto[k]*q[3]->s->ncsto[l]; };
    gi.Interaction(r[0],r[1],r[2],r[3],&s[0],&s[1],&s[2],&s[3],blk,TOLNUM,skip,
                   0,0,0);
    size_t e=0;
    for (int i=0;i<m[0];i++) for (int j=0;j<m[1];j++)
    for (int k=0;k<m[2];k++) for (int l=0;l<m[3];l++)
    {
      v[e]=Norm(i,j,k,l)*blk[i][j][k][l];
      eri[size_t(PairIndex(q[0]->off+i,q[1]->off+j))*np+
          PairIndex(q[2]->off+k,q[3]->off+l)]=v[e++];
    }
    const double R[3]={r[0][0]-r[1][0],r[0][1]-r[1][1],r[0][2]-r[1][2]};
    if (R[0]==0.0 && R[1]==0.0 && R[2]==0.0) continue;
    // (((R_mu - R_nu) x r)_a mu nu|kappa lambda)
    Shell up=Primitive(s[0],s[0].l+1);
    gi.Interaction(r[0],r[1],r[2],r[3],&up,&s[1],&s[2],&s[3],blk,TOLNUM,skip,
                   0,0,0);
    const size_t rest=size_t(m[1])*m[2]*m[3];
    Vec w(up.nco*rest);
    e=0;
    for (int i=0;i<up.nco;i++) for (int j=0;j<m[1];j++)
    for (int k=0;k<m[2];k++) for (int l=0;l<m[3];l++,e++)
      w[e]=q[1]->s->ncsto[j]*q[2]->s->ncsto[k]*q[3]->s->ncsto[l]*blk[i][j][k][l];
    Rotate(*q[0],R,rest,v,w,g);
    // M_{nu mu}=-M_{mu nu}; simetrico en kappa lambda
    for (int a=0;a<3;a++)
    {
      e=0;
      for (int i=0;i<m[0];i++) for (int j=0;j<m[1];j++)
      for (int k=0;k<m[2];k++) for (int l=0;l<m[3];l++,e++)
        for (int u=0;u<(I!=Jj?2:1);u++)
          for (int w=0;w<(K!=L?2:1);w++)
          {
            const int mu=q[0]->off+i,nu=q[1]->off+j;
            const int ka=q[2]->off+k,la=q[3]->off+l;
            const int p1=u?nu:mu,p2=u?mu:nu,p3=w?la:ka,p4=w?ka:la;
            const double val=u?-g[a][e]:g[a][e];
            J[a][size_t(p1)*n+p2]+=D[size_t(p3)*n+p4]*val;
            X[a][size_t(p1)*n+p4]+=D[size_t(p2)*n+p3]*val;
          }
    }
  }
}

void NMRThreeCenter(const vector<NMRShell>& shell,int n,
                    const vector<NMRShell>& aux,const Vec& coef,Vec (&J)[3])
{
  for (int a=0;a<3;a++) J[a].assign(size_t(n)*n,0.0);
  Integrator gi;
  gi.SetInteraction(&GammaCoulomb);
  Vec buf(size_t(MAXNCO)*MAXNCO*MAXNCO);
  typedef double Triple[MAXNCO][MAXNCO];
  Triple* blk=reinterpret_cast<Triple*>(&buf[0]);
  for (size_t I=0;I<shell.size();I++)
  for (size_t Jj=0;Jj<I;Jj++)
  {
    const NMRShell &A=shell[I],&B=shell[Jj];
    double ra[3],rb[3],rc[3];
    memcpy(ra,A.r,sizeof ra);
    memcpy(rb,B.r,sizeof rb);
    const double R[3]={ra[0]-rb[0],ra[1]-rb[1],ra[2]-rb[2]};
    if (R[0]==0.0 && R[1]==0.0 && R[2]==0.0) continue;
    Shell sa=Primitive(*A.s,A.s->l),sb=Primitive(*B.s,B.s->l);
    Shell up=Primitive(*A.s,A.s->l+1);
    for (size_t K=0;K<aux.size();K++)
    {
      Shell sc=Primitive(*aux[K].s,aux[K].s->l);
      memcpy(rc,aux[K].r,sizeof rc);
      const size_t rest=size_t(sb.nco)*sc.nco;
      Vec v(sa.nco*rest),w(up.nco*rest),g[3];
      bool skip=false;
      gi.Interaction3(ra,rb,rc,&sa,&sb,&sc,blk,skip,0,0);
      size_t e=0;
      for (int i=0;i<sa.nco;i++) for (int j=0;j<sb.nco;j++)
      for (int k=0;k<sc.nco;k++,e++)
        v[e]=A.s->ncsto[i]*B.s->ncsto[j]*aux[K].s->ncsto[k]*blk[i][j][k];
      gi.Interaction3(ra,rb,rc,&up,&sb,&sc,blk,skip,0,0);
      e=0;
      for (int i=0;i<up.nco;i++) for (int j=0;j<sb.nco;j++)
      for (int k=0;k<sc.nco;k++,e++)
        w[e]=B.s->ncsto[j]*aux[K].s->ncsto[k]*blk[i][j][k];
      Rotate(A,R,rest,v,w,g);
      for (int a=0;a<3;a++)
      {
        e=0;
        for (int i=0;i<sa.nco;i++) for (int j=0;j<sb.nco;j++)
        for (int k=0;k<sc.nco;k++,e++)
        {
          const double val=coef[aux[K].off+k]*g[a][e];
          J[a][size_t(A.off+i)*n+B.off+j]+=val;
          J[a][size_t(B.off+j)*n+A.off+i]-=val;
        }
      }
    }
  }
}

namespace
{
// K_mn = sum d_ls (ml|sn)
Vec Exchange(const Vec& eri,int n,const Vec& d)
{
  const size_t np=size_t(n)*(n+1)/2;
  Vec k(size_t(n)*n,0.0);
  for (int m=0;m<n;m++)
    for (int l=0;l<n;l++)
    {
      const double* row=&eri[size_t(PairIndex(m,l))*np];
      for (int s=0;s<n;s++)
      {
        const double x=d[size_t(l)*n+s];
        if (x==0.0) continue;
        for (int v=0;v<n;v++) k[size_t(m)*n+v]+=x*row[PairIndex(s,v)];
      }
    }
  return k;
}

// c = a^T m b, con a(n x na) y b(n x nb) por filas
Vec Transform(const Vec& a,int na,const Vec& m,const Vec& b,int nb,int n)
{
  Vec t(size_t(n)*nb,0.0),c(size_t(na)*nb,0.0);
  for (int i=0;i<n;i++) for (int k=0;k<n;k++)
    for (int j=0;j<nb;j++) t[i*nb+j]+=m[i*n+k]*b[k*nb+j];
  for (int i=0;i<n;i++) for (int u=0;u<na;u++)
    for (int j=0;j<nb;j++) c[u*nb+j]+=a[i*na+u]*t[i*nb+j];
  return c;
}

// d = 2 (Cv u Co^T - Co u^T Cv^T)
Vec Density(const Vec& co,int no,const Vec& cv,int nv,const Vec& u,int n)
{
  Vec half(size_t(n)*no,0.0),d(size_t(n)*n,0.0);
  for (int m=0;m<n;m++) for (int a=0;a<nv;a++)
    for (int i=0;i<no;i++) half[m*no+i]+=cv[m*nv+a]*u[a*no+i];
  for (int m=0;m<n;m++) for (int v=0;v<n;v++)
    for (int i=0;i<no;i++)
      d[m*n+v]+=2.0*(half[m*no+i]*co[v*no+i]-co[m*no+i]*half[v*no+i]);
  return d;
}

double Dot(const Vec& a,const Vec& b)
{
  double s=0.0;
  for (size_t i=0;i<a.size();i++) s+=a[i]*b[i];
  return s;
}
}

bool RunNMR(QM* qm,System* sys,string& why)
{
  Species* sp=sys->species.empty() ? 0 : sys->species[0];
  const bool hf=strcasecmp(qm->scf->method,"Hartree-Fock")==0;
  // los funcionales adft disponibles son locales, sin intercambio exacto
  if (!hf && !qm->adft) { why="needs SCF Hartree-Fock or ADFT"; return false; }
  if (sys->species.size()!=1 || sp->type!=ELECTRON || qm->pbc)
  { why="only electrons, without periodicity"; return false; }
  if (!sp->IsRestrictedSpin() || sp->IsROKS() || qm->scf->MerminEnabled() || qm->scf->Fractional() ||
      sp->npart[0]!=sp->npart[1])
  { why="only closed shell restricted references"; return false; }
  Structure* mol=sys->mol;
  vector<NMRNucleus> charge,probe;
  for (int i=0;i<mol->Natom();i++)
  {
    const Atom* at=mol->atom[i];
    NMRNucleus nu={at->zeff,{at->x,at->y,at->z}};
    if (strcasecmp(sp->ppname,"NONE")!=0 ||
        (at->zeff!=0.0 && at->zeff!=at->atomic_number))
    { why="effective core potentials are not supported"; return false; }
    if (nu.z!=0.0) charge.push_back(nu);
    probe.push_back(nu);
  }

  Basis* bas=sp->basis;
  vector<NMRShell> shell;
  int n=0;
  for (size_t i=0;i<bas->set.size();i++)
    for (Shell* s:bas->set[i]->shell)
    {
      const Atom* at=bas->mol->atom[i];
      NMRShell q={s,{at->x,at->y,at->z},n};
      shell.push_back(q);
      n+=s->nco;
    }
  if (hf && n>NCART_MAX) { why="too many basis functions (in-core limit)"; return false; }

  // orbitales en funciones cartesianas
  const int nbas=bas->nco,nmo=sp->nmo[0]>0 ? sp->nmo[0] : sp->C[0]->NCol();
  const int no=sp->npart[0],nv=nmo-no;
  Vec co(size_t(n)*no,0.0),cv(size_t(n)*nv,0.0);
  size_t q=0;
  for (size_t i=0;i<bas->set.size();i++)
    for (Shell* s:bas->set[i]->shell)
    {
      const int off=shell[q++].off,ao=bas->set[i]->ll+s->ll;
      for (int c=0;c<s->nco;c++)
        for (int k=0;k<s->AOCount();k++)
        {
          const double w=s->AOExpansion(k,c);
          if (w==0.0) continue;
          for (int m=0;m<nmo;m++)
          {
            const double x=w*(*sp->C[0])(ao+k,m);
            if (m<no) co[(off+c)*no+m]+=x;
            else cv[(off+c)*nv+m-no]+=x;
          }
        }
    }
  if (nbas<1 || no<1 || nv<0) { why="no occupied orbitals"; return false; }
  Vec D(size_t(n)*n,0.0);
  for (int i=0;i<n;i++) for (int j=0;j<n;j++)
    for (int k=0;k<no;k++) D[i*n+j]+=2.0*co[i*no+k]*co[j*no+k];

  NMRData d;
  d.n=n;
  NMROneElectron(shell,charge,probe,d);
  Vec J[3],X[3],eri;
  if (hf) NMRTwoElectron(shell,n,D,J,X,eri);
  else
  {
    // ks = suma (mu nu|k)(x_k+z_k); x y z no responden a B
    Basis* aux=sp->auxis;
    vector<NMRShell> fit;
    for (size_t i=0;i<aux->set.size();i++)
      for (Shell* s:aux->set[i]->shell)
      {
        const Atom* at=aux->mol->atom[i];
        NMRShell q={s,{at->x,at->y,at->z},aux->set[i]->ll+s->ll};
        fit.push_back(q);
      }
    Vec coef(aux->nco);
    Array x(aux->nco);
    sp->GetAuxiliaryDensityVector(&x,1.0,false);
    for (int k=0;k<aux->nco;k++) coef[k]=x.Value(k)+sp->z[0]->Value(k);
    NMRThreeCenter(shell,n,fit,coef,J);
  }

  Vec resp[3];
  for (int a=0;a<3;a++)
  {
    Vec f=d.f[a];
    for (int i=0;i<n;i++) for (int j=0;j<n;j++)
      f[i*n+j]+=0.5*J[a][i*n+j];
    if (hf) for (int i=0;i<n;i++) for (int j=0;j<n;j++)
      f[i*n+j]-=0.25*(X[a][i*n+j]-X[a][j*n+i]);
    const Vec soo=Transform(co,no,d.s[a],co,no,n);
    // parte ocupada-ocupada: -2 Co s Co^T
    Vec doo(size_t(n)*n,0.0);
    for (int m=0;m<n;m++) for (int v=0;v<n;v++)
      for (int i=0;i<no;i++) for (int j=0;j<no;j++)
        doo[m*n+v]-=2.0*co[m*no+i]*soo[i*no+j]*co[v*no+j];
    if (hf)
    {
      const Vec k=Exchange(eri,n,doo);
      for (size_t i=0;i<f.size();i++) f[i]-=0.5*k[i];
    }
    const Vec fvo=Transform(cv,nv,f,co,no,n);
    const Vec svo=Transform(cv,nv,d.s[a],co,no,n);
    const size_t dim=size_t(nv)*no;
    Vec gap(dim),r(dim),u(dim,0.0),z(dim),p(dim);
    for (int v=0;v<nv;v++) for (int i=0;i<no;i++)
    {
      const size_t e=v*no+i;
      gap[e]=sp->moe[0][no+v]-sp->moe[0][i];
      r[e]=-(fvo[e]-sp->moe[0][i]*svo[e]);
      z[e]=r[e]/gap[e];
    }
    if (!hf) for (size_t e=0;e<dim;e++) { u[e]=z[e]; r[e]=0.0; }
    // gradiente conjugado: (gap + g) u = r
    p=z;
    double rz=Dot(r,z);
    int it=0;
    for (;it<100 && sqrt(Dot(r,r))>1.0e-9;it++)
    {
      const Vec kp=Exchange(eri,n,Density(co,no,cv,nv,p,n));
      Vec ap=Transform(cv,nv,kp,co,no,n);
      for (size_t e=0;e<dim;e++) ap[e]=gap[e]*p[e]-0.5*ap[e];
      const double step=rz/Dot(p,ap);
      for (size_t e=0;e<dim;e++)
      { u[e]+=step*p[e]; r[e]-=step*ap[e]; z[e]=r[e]/gap[e]; }
      const double next=Dot(r,z);
      for (size_t e=0;e<dim;e++) p[e]=z[e]+next/rz*p[e];
      rz=next;
    }
    if (sqrt(Dot(r,r))>1.0e-9) { why="response equations did not converge"; return false; }
    if (hf) cout << "NMR CPHF: direction=" << "xyz"[a] << " iterations=" << it << endl;
    resp[a]=Density(co,no,cv,nv,u,n);
    for (size_t i=0;i<doo.size();i++) resp[a][i]+=doo[i];
  }

  const double ppm=ALPHA_FS*ALPHA_FS*1.0e6;
  cout << "NMR SHIELDING (ppm) method=" << (hf ? "HF" : "ADFT") << " gauge=GIAO" << endl << fixed;
  for (size_t N=0;N<probe.size();N++)
  {
    double dia[3][3],para[3][3],iso=0.0,isod=0.0;
    for (int a=0;a<3;a++) for (int b=0;b<3;b++)
    {
      dia[a][b]=ppm*Dot(D,d.dia_n[9*N+3*a+b]);
      para[a][b]=ppm*Dot(resp[a],d.pso_n[3*N+b]);
    }
    for (int a=0;a<3;a++)
    { isod+=dia[a][a]/3.0; iso+=(dia[a][a]+para[a][a])/3.0; }
    // anisotropia: mayor valor propio de la parte simetrica menos iso
    Matrix sym(3,3);
    for (int a=0;a<3;a++) for (int b=0;b<3;b++)
      sym.SetValue(a,b,0.5*(dia[a][b]+dia[b][a]+para[a][b]+para[b][a]));
    double w[3];
    sym.Diagonalize(w);
    const double top=max(w[0],max(w[1],w[2]));
    cout << "NMR: atom=" << N+1 << " " << mol->atom[N]->label << setprecision(4)
         << " iso=" << iso << " dia=" << isod << " para=" << iso-isod
         << " aniso=" << 1.5*(top-iso) << endl;
    cout << "NMR TENSOR " << N+1 << ":";
    for (int a=0;a<3;a++) for (int b=0;b<3;b++) cout << " " << dia[a][b]+para[a][b];
    cout << endl;
  }
  cout << defaultfloat;
  return true;
}
