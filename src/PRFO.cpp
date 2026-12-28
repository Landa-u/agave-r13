#include <algorithm>
#include <cmath>
#include <PRFO.h>

using namespace std;

void SymmetricEigen(vector<double> a,int n,vector<double>& w,vector<double>& v)
{
  vector<double> q(n*n,0.0);
  for (int i=0;i<n;i++) q[i*n+i]=1.0;
  for (int sweep=0;sweep<100;sweep++)
  {
    double off=0; for (int i=0;i<n;i++) for (int k=i+1;k<n;k++) off+=a[i*n+k]*a[i*n+k];
    if (off<1.0e-24) break;
    for (int p=0;p<n;p++) for (int r=p+1;r<n;r++)
    {
      const double apr=a[p*n+r]; if (fabs(apr)<1.0e-300) continue;
      const double theta=(a[r*n+r]-a[p*n+p])/(2.0*apr);
      const double t=(theta>=0?1.0:-1.0)/(fabs(theta)+sqrt(theta*theta+1.0));
      const double c=1.0/sqrt(t*t+1.0),s=t*c;
      for (int k=0;k<n;k++) { const double x=a[k*n+p],y=a[k*n+r]; a[k*n+p]=c*x-s*y; a[k*n+r]=s*x+c*y; }
      for (int k=0;k<n;k++) { const double x=a[p*n+k],y=a[r*n+k]; a[p*n+k]=c*x-s*y; a[r*n+k]=s*x+c*y; }
      for (int k=0;k<n;k++) { const double x=q[k*n+p],y=q[k*n+r]; q[k*n+p]=c*x-s*y; q[k*n+r]=s*x+c*y; }
    }
  }
  vector<pair<double,int> > order;
  for (int i=0;i<n;i++) order.push_back(make_pair(a[i*n+i],i));
  sort(order.begin(),order.end());
  w.resize(n); v.resize(n*n);
  for (int k=0;k<n;k++) { w[k]=order[k].first; for (int i=0;i<n;i++) v[i*n+k]=q[i*n+order[k].second]; }
}

void PRFO::Step(const vector<double>& h,const vector<double>& g,double trust,vector<double>& s,double& predicted)
{
  const int n=g.size();
  vector<double> w,v,f(n,0.0),c(n,0.0);
  SymmetricEigen(h,n,w,v);
  negative=0;
  for (int k=0;k<n;k++) { if (w[k]<-1.0e-8) negative++; for (int i=0;i<n;i++) f[k]+=v[i*n+k]*g[i]; }

  int up=-1;
  if (follow>=0 && n>0)
  {
    up=min(follow,n-1);
    if ((int)direction.size()==n)
    {
      double best=-1.0;
      for (int k=0;k<n;k++)
      {
        double o=0; for (int i=0;i<n;i++) o+=v[i*n+k]*direction[i];
        if (fabs(o)>best) { best=fabs(o); up=k; }
      }
    }
    direction.resize(n);
    for (int i=0;i<n;i++) direction[i]=v[i*n+up];
    followed_eigenvalue=w[up];
    const double den=w[up]-0.5*(w[up]+sqrt(w[up]*w[up]+4.0*f[up]*f[up]));
    if (fabs(den)>1.0e-12) c[up]=-f[up]/den;
  }

  // lambda del subespacio que se minimiza: raiz menor de l = sum f^2/(l-w), por biseccion
  double wmin=0.0,f2=0.0;
  for (int k=0;k<n;k++) if (k!=up) { wmin=min(wmin,w[k]); f2+=f[k]*f[k]; }
  double lo=wmin-sqrt(f2)-1.0,hi=wmin;
  for (int it=0;it<200;it++)
  {
    const double l=0.5*(lo+hi);
    double r=l;
    for (int k=0;k<n;k++) if (k!=up) r-=f[k]*f[k]/(l-w[k]);
    if (r>0.0) hi=l; else lo=l;
  }
  for (int k=0;k<n;k++) if (k!=up && fabs(w[k])>1.0e-8 && fabs(w[k]-lo)>1.0e-12) c[k]=-f[k]/(w[k]-lo);

  double length=0; for (int k=0;k<n;k++) length+=c[k]*c[k];
  length=sqrt(length);
  if (length>trust) for (int k=0;k<n;k++) c[k]*=trust/length;
  s.assign(n,0.0); predicted=0.0;
  for (int k=0;k<n;k++)
  {
    predicted+=f[k]*c[k]+0.5*w[k]*c[k]*c[k];
    for (int i=0;i<n;i++) s[i]+=v[i*n+k]*c[k];
  }
}

bool UpdateMSP(vector<double>& h,const vector<double>& delta,const vector<double>& gamma,bool sr1)
{
  const int n=delta.size();
  vector<double> r(gamma);
  double dd=0,rd=0,rr=0;
  for (int i=0;i<n;i++) for (int k=0;k<n;k++) r[i]-=h[i*n+k]*delta[k];
  for (int i=0;i<n;i++) { dd+=delta[i]*delta[i]; rd+=r[i]*delta[i]; rr+=r[i]*r[i]; }
  if (dd<1.0e-14 || rr<1.0e-20) return false;
  const bool small=fabs(rd)<1.0e-8*sqrt(rr*dd);
  if (sr1 && small) return false;
  const double phi=sr1?0.0:1.0-rd*rd/(rr*dd);
  for (int i=0;i<n;i++) for (int k=0;k<n;k++)
  {
    if (!small) h[i*n+k]+=(1.0-phi)*r[i]*r[k]/rd;
    h[i*n+k]+=phi*(r[i]*delta[k]+delta[i]*r[k]-rd*delta[i]*delta[k]/dd)/dd;
  }
  return true;
}

void UpdateTrust(double& trust,double ratio,double length,bool ts,double maximum)
{
  const bool full=length>0.8*trust;
  if (ts)
  {
    if (ratio<0.05 || ratio>1.95) trust*=0.5;
    else if (full) trust*=2.0;
  }
  else
  {
    if (ratio>0.95) { if (full) trust*=2.0; }
    else if (ratio<0.05) trust*=0.5;
  }
  trust=max(0.01,min(trust,maximum));
}
