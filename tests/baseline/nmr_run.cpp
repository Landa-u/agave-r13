// integrales giao (3 y 4 centros incluidos) de NMR.cpp contra cuadratura y diferencias finitas en B
#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>

#include <Integrator.h>
#include <NMR.h>
#include <Shell.h>

using namespace std;
typedef vector<double> Vec;
typedef complex<double> C;

static void GaussLegendre(int n,Vec& x,Vec& w)
{
  x.resize(n); w.resize(n);
  for (int i=0;i<n;i++)
  {
    double t=cos(M_PI*(i+0.75)/(n+0.5)),p0=1,p1=t,dp=1;
    for (int it=0;it<100;it++)
    {
      p0=1; p1=t;
      for (int k=2;k<=n;k++)
      { const double p2=((2*k-1)*t*p1-(k-1)*p0)/k; p0=p1; p1=p2; }
      dp=n*(t*p1-p0)/(t*t-1);
      t-=p1/dp;
    }
    x[i]=t; w[i]=2/((1-t*t)*dp*dp);
  }
}

static double Dist(const double* a,const double* b)
{
  return sqrt(pow(a[0]-b[0],2)+pow(a[1]-b[1],2)+pow(a[2]-b[2],2));
}

int main()
{
  const double center[3][3]={{0.1,-0.2,0.05},{1.3,0.4,-0.3},{-0.5,1.1,0.8}};
  const double Z[3]={3.0,2.0,1.0},O[3]={0.3,-0.2,0.5};
  struct Def { int l,c; Vec z,d; };
  const Def def[]={{0,0,{2.0,0.5},{0.6,0.5}},{1,0,{0.8},{1.0}},
                   {2,1,{1.1},{1.0}},{0,2,{0.9,0.35},{0.4,0.7}},
                   {1,2,{0.6},{1.0}}};
  Integrator gi;
  gi.SetInteraction(&GammaCoulomb);
  vector<Shell> sh(5);
  vector<NMRShell> shell(5);
  int n=0;
  for (int k=0;k<5;k++)
  {
    sh[k].l=def[k].l; sh[k].z=def[k].z; sh[k].d=def[k].d;
    sh[k].nco=(def[k].l+1)*(def[k].l+2)/2;
    sh[k].ncsto.assign(sh[k].nco,1.0);
    const double* r=center[def[k].c];
    shell[k]={&sh[k],{r[0],r[1],r[2]},n};
    n+=sh[k].nco;
  }
  vector<NMRNucleus> nuc;
  for (int a=0;a<3;a++)
    nuc.push_back({Z[a],{center[a][0],center[a][1],center[a][2]}});

  NMRData d;
  d.n=n;
  NMROneElectron(shell,nuc,nuc,d);
  Vec D(n*n),J[3],X[3],eri;
  for (int i=0;i<n;i++) for (int j=0;j<n;j++)
    D[i*n+j]=cos(1.0+i+j)+0.3*cos(2.0*i*j);
  NMRTwoElectron(shell,n,D,J,X,eri);

  Vec coef(n),J3[3],J32[3];
  for (int k=0;k<n;k++) coef[k]=sin(1.0+2.0*k);
  NMRThreeCenter(shell,n,shell,coef,J3);
  Shell dummy;   // exponente cero: integral de una sola funcion
  dummy.l=0; dummy.nco=1; dummy.z={0.0}; dummy.d={1.0}; dummy.ncsto={1.0};

  const int nn=n*n;
  const double h=1.0e-4;
  Vec s[3],f[3],pso[9],dia[27],J2[3],X2[3];
  for (auto& v:s) v.assign(nn,0); for (auto& v:f) v.assign(nn,0);
  for (auto& v:pso) v.assign(nn,0); for (auto& v:dia) v.assign(nn,0);
  for (auto& v:J2) v.assign(nn,0); for (auto& v:J32) v.assign(nn,0); for (auto& v:X2) v.assign(nn,0);

  Vec xr,wr,xt,wt;
  GaussLegendre(48,xr,wr);
  GaussLegendre(16,xt,wt);
  const int nphi=32;
  for (int atom=0;atom<3;atom++)
  for (size_t ir=0;ir<xr.size();ir++)
  for (size_t it=0;it<xt.size();it++)
  for (int ip=0;ip<nphi;ip++)
  {
    const double rad=(1+xr[ir])/(1-xr[ir]);
    const double phi=2*M_PI*(ip+0.5)/nphi,st=sqrt(1-xt[it]*xt[it]);
    const double r[3]={center[atom][0]+rad*st*cos(phi),
                       center[atom][1]+rad*st*sin(phi),
                       center[atom][2]+rad*xt[it]};
    double w=wr[ir]*2/pow(1-xr[ir],2)*rad*rad*wt[it]*2*M_PI/nphi;
    // particion de becke
    double cell[3]={1,1,1};
    for (int a=0;a<3;a++) for (int b=0;b<3;b++) if (a!=b)
    {
      double mu=(Dist(r,center[a])-Dist(r,center[b]))/Dist(center[a],center[b]);
      for (int k=0;k<3;k++) mu=1.5*mu-0.5*mu*mu*mu;
      cell[a]*=0.5*(1-mu);
    }
    w*=cell[atom]/(cell[0]+cell[1]+cell[2]);
    if (!(w>1.0e-13)) continue;

    Vec chi(n),grad(3*n);
    double reach=0;
    for (int k=0;k<5;k++)
    {
      const Shell& a=sh[k];
      const double q[3]={r[0]-shell[k].r[0],r[1]-shell[k].r[1],
                         r[2]-shell[k].r[2]};
      const double r2=q[0]*q[0]+q[1]*q[1]+q[2]*q[2];
      double g=0,dg=0;
      for (size_t i=0;i<a.z.size();i++)
      {
        const double e=a.d[i]*exp(-a.z[i]*r2);
        g+=e; dg-=2*a.z[i]*e;
      }
      reach+=fabs(g);
      int c=0;
      for (int x=a.l;x>=0;x--) for (int y=a.l-x;y>=0;y--,c++)
      {
        const int m[3]={x,y,a.l-x-y},i=shell[k].off+c;
        double pw[3];
        for (int u=0;u<3;u++) pw[u]=pow(q[u],m[u]);
        chi[i]=pw[0]*pw[1]*pw[2]*g;
        for (int u=0;u<3;u++)
        {
          double t=chi[i]/g*dg*q[u];
          if (m[u]) t+=m[u]*pow(q[u],m[u]-1)*pw[(u+1)%3]*pw[(u+2)%3]*g;
          grad[3*i+u]=t;
        }
      }
    }
    if (reach<1.0e-12) continue;

    double pot=0,am[3][3][3];   // am[N][b]=e_b x rN/rN^3
    for (int N=0;N<3;N++)
    {
      const double q[3]={r[0]-center[N][0],r[1]-center[N][1],
                         r[2]-center[N][2]};
      const double rn=Dist(r,center[N]);
      pot-=Z[N]/rn;
      for (int b=0;b<3;b++)
      {
        am[N][b][b]=0;
        am[N][b][(b+1)%3]=-q[(b+2)%3]/(rn*rn*rn);
        am[N][b][(b+2)%3]=q[(b+1)%3]/(rn*rn*rn);
      }
    }
    // 0: B=0; 1+2a: +h e_a; 2+2a: -h e_a
    for (int k=0;k<7;k++)
    {
      double B[3]={0,0,0};
      if (k) B[(k-1)/2]=(k%2) ? h : -h;
      const double A[3]={0.5*(B[1]*(r[2]-O[2])-B[2]*(r[1]-O[1])),
                         0.5*(B[2]*(r[0]-O[0])-B[0]*(r[2]-O[2])),
                         0.5*(B[0]*(r[1]-O[1])-B[1]*(r[0]-O[0]))};
      vector<C> om(n),pi(3*n);
      for (int sk=0;sk<5;sk++)
      {
        double R[3];
        for (int u=0;u<3;u++) R[u]=shell[sk].r[u]-O[u];
        const double v[3]={B[1]*R[2]-B[2]*R[1],B[2]*R[0]-B[0]*R[2],
                           B[0]*R[1]-B[1]*R[0]};
        const C ph=exp(C(0,-0.5*(v[0]*r[0]+v[1]*r[1]+v[2]*r[2])));
        for (int c=0;c<sh[sk].nco;c++)
        {
          const int i=shell[sk].off+c;
          om[i]=ph*chi[i];
          for (int u=0;u<3;u++)
          {
            const C g=ph*(grad[3*i+u]-C(0,0.5*v[u])*chi[i]);
            pi[3*i+u]=C(0,-1)*g+A[u]*om[i];
          }
        }
      }
      const int a=k ? (k-1)/2 : 0;
      const double sign=(k%2) ? 0.5/h : -0.5/h;
      for (int i=0;i<n;i++) for (int j=0;j<n;j++)
      {
        const int e=i*n+j;
        const C ov=conj(om[i])*om[j];
        if (k)
        {
          C t=pot*ov;
          for (int u=0;u<3;u++) t+=0.5*conj(pi[3*i+u])*pi[3*j+u];
          s[a][e]+=w*sign*ov.imag();
          f[a][e]+=w*sign*t.imag();
        }
        for (int m=0;m<9;m++)
        {
          const double* v=am[m/3][m%3];
          C t=0;
          for (int u=0;u<3;u++)
            t+=0.5*v[u]*(conj(om[i])*pi[3*j+u]+conj(pi[3*i+u])*om[j]);
          if (k) dia[9*(m/3)+3*a+m%3][e]+=w*sign*t.real();
          else pso[m][e]+=w*t.imag();
        }
      }
    }

    // potencial de cada par kappa lambda en r
    Vec V(nn),buf(36*36);
    double* p[36];
    for (int i=0;i<36;i++) p[i]=&buf[36*i];
    for (int a=0;a<5;a++) for (int b=0;b<5;b++)
    {
      double rc[3]={r[0],r[1],r[2]};
      gi.Core(shell[a].r,shell[b].r,rc,&sh[a],&sh[b],p,0,0,false);
      for (int i=0;i<sh[a].nco;i++) for (int j=0;j<sh[b].nco;j++)
        V[(shell[a].off+i)*n+shell[b].off+j]=p[i][j];
    }
    double vd=0,v3=0;
    for (int a=0;a<5;a++)
    {
      double rc[3]={r[0],r[1],r[2]};
      gi.Core(shell[a].r,shell[a].r,rc,&sh[a],&dummy,p,0,0,false);
      for (int i=0;i<sh[a].nco;i++) v3+=coef[shell[a].off+i]*p[i][0];
    }
    for (int i=0;i<nn;i++) vd+=D[i]*V[i];
    Vec atomr(3*n),dv(nn,0.0);
    for (int k=0;k<5;k++) for (int c=0;c<sh[k].nco;c++)
      for (int u=0;u<3;u++) atomr[3*(shell[k].off+c)+u]=shell[k].r[u];
    for (int l=0;l<n;l++) for (int q=0;q<n;q++) for (int v=0;v<n;v++)
      dv[l*n+v]+=D[l*n+q]*V[q*n+v];
    for (int a=0;a<3;a++)
      for (int i=0;i<n;i++) for (int j=0;j<n;j++)
      {
        const int b=(a+1)%3,c=(a+2)%3;
        const double x=(atomr[3*i+b]-atomr[3*j+b])*r[c]
                      -(atomr[3*i+c]-atomr[3*j+c])*r[b];
        const double t=w*x*chi[i]*chi[j];
        J2[a][i*n+j]+=t*vd;
        J32[a][i*n+j]+=t*v3;
        for (int v=0;v<n;v++) X2[a][i*n+v]+=t*dv[j*n+v];
      }
  }

  auto Worst=[](const Vec& a,const Vec& b,double& big)
  {
    double m=0;
    for (size_t i=0;i<a.size();i++)
    { m=max(m,fabs(a[i]-b[i])); big=max(big,fabs(a[i])); }
    return m;
  };
  double e[7]={0},big[7]={0};
  for (int a=0;a<3;a++)
  {
    e[0]=max(e[0],Worst(d.s[a],s[a],big[0]));
    e[1]=max(e[1],Worst(d.f[a],f[a],big[1]));
    e[4]=max(e[4],Worst(J[a],J2[a],big[4]));
    e[5]=max(e[5],Worst(X[a],X2[a],big[5]));
    e[6]=max(e[6],Worst(J3[a],J32[a],big[6]));
  }
  for (int m=0;m<9;m++) e[2]=max(e[2],Worst(d.pso_n[m],pso[m],big[2]));
  for (int m=0;m<27;m++) e[3]=max(e[3],Worst(d.dia_n[m],dia[m],big[3]));
  const char* name[7]={"S10","H10","H01","H11","J10","K10","J10_3C"};
  for (int k=0;k<7;k++) printf("%s %.3e %.3e\n",name[k],e[k],big[k]);
  return 0;
}
