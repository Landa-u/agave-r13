#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

#include <Atom.h>
#include <Element.h>
#include <Engine.h>
#include <Hessian.h>
#include <IRC.h>
#include <PRFO.h>
#include <Structure.h>
#include <System.h>
#include <Units.h>

using namespace std;

namespace
{
typedef vector<double> Vec;

double dot(const Vec& a,const Vec& b) { double s=0; for (size_t i=0;i<a.size();i++) s+=a[i]*b[i]; return s; }
double norm(const Vec& a) { return sqrt(dot(a,a)); }
double cosine(const Vec& a,const Vec& b) { const double d=norm(a)*norm(b); return d>0 ? dot(a,b)/d : 1.0; }
double maxabs(const Vec& a) { double m=0; for (double x:a) m=max(m,fabs(x)); return m; }
Vec sum(Vec a,const Vec& b,double s=1.0) { for (size_t i=0;i<a.size();i++) a[i]+=s*b[i]; return a; }

void orthogonalize(Vec& v,const vector<Vec>& q)
{
  for (int pass=0;pass<2;pass++) for (const Vec& u:q) v=sum(v,u,-dot(u,v));
}

// completa q (ortonormal) hasta dim vectores y devuelve los agregados
vector<Vec> Complement(vector<Vec> q,int dim)
{
  vector<Vec> added;
  while ((int)q.size()<dim)
  {
    Vec best; double top=0;
    for (int i=0;i<dim;i++)
    {
      Vec v(dim,0.0); v[i]=1.0; orthogonalize(v,q);
      if (norm(v)>top) { top=norm(v); best=v; }
    }
    for (double& x:best) x/=top;
    q.push_back(best); added.push_back(best);
  }
  return added;
}

// base de los movimientos internos en coordenadas ponderadas (deMon bldtr)
vector<Vec> Internal(const Vec& q,const Vec& sm)
{
  const int n=q.size();
  double total=0,c[3]={0,0,0};
  for (int i=0;i<n;i++) { c[i%3]+=sm[i]*q[i]; if (i%3==0) total+=sm[i]*sm[i]; }
  vector<Vec> ext;
  for (int m=0;m<6;m++)
  {
    Vec v(n,0.0);
    for (int i=0;i<n;i+=3)
    {
      if (m<3) { v[i+m]=sm[i]; continue; }
      const int a=(m-2)%3,b=(m-1)%3;
      v[i+a]=-(q[i+b]-sm[i]*c[b]/total);
      v[i+b]=q[i+a]-sm[i]*c[a]/total;
    }
    const double before=norm(v);
    orthogonalize(v,ext);
    const double len=norm(v);
    if (len>1.0e-6*max(before,1.0)) { for (double& x:v) x/=len; ext.push_back(v); }
  }
  return Complement(ext,n);
}

Vec Apply(const Vec& h,const Vec& v)
{
  const int n=v.size(); Vec r(n,0.0);
  for (int i=0;i<n;i++) for (int k=0;k<n;k++) r[i]+=h[i*n+k]*v[k];
  return r;
}
Vec Down(const vector<Vec>& b,const Vec& v) { Vec r; for (const Vec& u:b) r.push_back(dot(u,v)); return r; }
Vec Up(const vector<Vec>& b,const Vec& a,int n) { Vec r(n,0.0); for (size_t k=0;k<b.size();k++) r=sum(r,b[k],a[k]); return r; }
Vec Block(const vector<Vec>& b,const Vec& h)
{
  const int m=b.size(); Vec r(m*m);
  for (int k=0;k<m;k++) { const Vec hb=Apply(h,b[k]); for (int i=0;i<m;i++) r[i*m+k]=dot(b[i],hb); }
  return r;
}

// deMon bfgs.f: sin curvatura positiva el hessiano se conserva
void UpdateBFGS(Vec& h,const Vec& d,const Vec& y)
{
  const int n=d.size();
  const Vec w=Apply(h,d);
  const double yd=dot(y,d),dw=dot(d,w);
  if (yd<1.0e-13 || fabs(dw)<1.0e-13) return;
  for (int i=0;i<n;i++) for (int k=0;k<n;k++) h[i*n+k]+=y[i]*y[k]/yd-w[i]*w[k]/dw;
}

// paso levenberg-marquardt restringido al radio trust (deMon lmstp.f)
Vec LevenbergStep(const Vec& h,const Vec& g,double trust,int& negative)
{
  const int n=g.size();
  Vec w,v,f(n,0.0),s(n,0.0);
  negative=0;
  if (!n) return s;
  SymmetricEigen(h,n,w,v);
  for (int k=0;k<n;k++) { if (w[k]<-1.0e-10) negative++; for (int i=0;i<n;i++) f[k]+=v[i*n+k]*g[i]; }
  auto coefficients=[&](double l)
  {
    Vec c(n,0.0);
    for (int k=0;k<n;k++) if (fabs(w[k])>1.0e-10) c[k]=-f[k]/(w[k]+l+1.0e-30);
    return c;
  };
  Vec c=coefficients(0.0);
  if (negative || norm(c)>trust)
  {
    double lo=max(0.0,-w[0]),hi=lo+norm(f)/trust+1.0;
    for (int it=0;it<100;it++)
    {
      const double l=0.5*(lo+hi);
      if (norm(coefficients(l))>trust) lo=l; else hi=l;
    }
    c=coefficients(hi);
  }
  for (int k=0;k<n;k++) for (int i=0;i<n;i++) s[i]+=v[i*n+k]*c[k];
  return s;
}

struct Point
{
  Vec q,g;          // ponderadas por masa
  double e=0.0,s=0.0,rmsg=0.0,maxg=0.0;
  int cycles=0;
};

struct Path
{
  Engine* engine;
  Vec sm;           // raiz de la masa por coordenada
  Vec h;            // hessiano ponderado
  string error;

  bool Evaluate(const Vec& q,Point& p)
  {
    Vec x(q.size());
    for (size_t i=0;i<q.size();i++) x[i]=q[i]/sm[i];
    EnergyGradient r;
    if (!engine->Evaluate(x,true,r)) { error=r.failure; return false; }
    p.q=q; p.e=r.energy; p.g=r.gradient;
    for (size_t i=0;i<q.size();i++) p.g[i]/=sm[i];
    return true;
  }
  void Update(const Point& from,const Point& to) { UpdateBFGS(h,sum(to.q,from.q,-1.0),sum(to.g,from.g,-1.0)); }

  // minimiza en la hiperesfera centrada en el punto anterior (deMon ircmin.f)
  bool Sphere(const Vec& center,double stride,Point& p,bool& broke)
  {
    const int n=p.q.size();
    double trust=0,maxdr=0,derms_old=0,esphere=p.e;
    Vec old_tangent,last,rms_past(5,5.0),max_past(5,5.0);
    broke=false;
    for (int cycle=1;;cycle++)
    {
      p.cycles=cycle-1;
      const vector<Vec> u=Internal(p.q,sm);
      const int m=u.size();
      const Vec ga=Down(u,p.g),ha=Block(u,h),r=Down(u,sum(p.q,center,-1.0));
      const double radius=norm(r);
      if (cycle==1) { trust=0.5*radius; maxdr=min(0.5*stride,trust); }
      Vec rh=r; for (double& v:rh) v/=radius;
      const vector<Vec> t=Complement(vector<Vec>(1,rh),m);
      Vec gt=Down(t,ga);
      const Vec ht=Block(t,ha);
      const int nt=gt.size();
      const double derms=nt?norm(gt)/sqrt(double(nt)):0.0,demax=maxabs(gt);
      const double drrms=last.empty()?0.0:norm(last)/sqrt(double(m)),drmax=maxabs(last);
      double six_rms=0,six_max=0;
      for (int i=0;i<5;i++) { six_rms+=pow(rms_past[i]-derms,2); six_max+=pow(max_past[i]-demax,2); }
      rms_past.pop_back(); rms_past.insert(rms_past.begin(),derms);
      max_past.pop_back(); max_past.insert(max_past.begin(),demax);
      // tolerancias fijas de deMon (OPTTOL=3e-4), chksph.f
      const double tol=3.0e-4;
      const Vec tangent=Up(u,Up(t,gt,m),n);
      if (!old_tangent.empty() && cosine(old_tangent,tangent)<-0.5 && derms>derms_old) for (double& v:gt) v*=0.5;
      old_tangent=tangent; derms_old=derms;
      const bool small=derms<=tol && demax<=1.5*tol;
      const bool done=(small && ((drrms<=4*tol && drmax<=6*tol) || (derms<=0.1*tol && demax<=0.3*tol) || fabs(p.e-esphere)<5.0e-6))
                      || (!small && sqrt(0.2*six_rms)<=tol && sqrt(0.2*six_max)<=1.5*tol);
      if (cycle>1 && done) return true;
      if (cycle>50) { broke=true; return true; }

      Point trial; Vec sa; double predicted=0;
      for (;;)
      {
        int negative;
        const Vec st=LevenbergStep(ht,gt,trust,negative);
        const double along=radius*radius-dot(st,st);
        if (along<0) { trust*=0.5; continue; }
        sa=sum(Up(t,st,m),rh,sqrt(along));
        sa=sum(sa,r,-1.0);
        if (!Evaluate(sum(p.q,Up(u,sa,n)),trial)) return false;
        predicted=dot(ga,sa)+0.5*dot(sa,Apply(ha,sa));
        const double change=trial.e-p.e;
        const double ratio=(predicted<0?-1.0:1.0)*change/max(fabs(predicted),1.0e-30);
        if (predicted>0 && change>0 && trust>1.0e-5) { trust=max(1.0e-5,0.5*trust); continue; }
        if (change>0 && change<1.0e-4) { if (trust>1.0e-3 && !negative) trust*=0.8; }
        else if (ratio>0.75) { if (norm(st)>0.8*trust) trust*=2.0; }
        else if (ratio<0.25) trust*=0.5;
        trust=max(1.0e-5,min(trust,maxdr));
        break;
      }
      Update(p,trial);
      esphere=p.e; last=sa;
      p=trial;
    }
  }

  // un sentido desde el TS; path recibe los puntos aceptados
  bool Follow(const Point& ts,const Vec& mode,double sign,const IRCSettings& set,const char* name,vector<Point>& path,string& reason)
  {
    const double minimum=0.005;
    double stride=set.step,length=0;
    int bounded=0;
    bool flip=false;
    const int n=ts.q.size();
    Point prev=ts;
    for (int k=0;k<set.max_steps+1;)
    {
      Point p;
      if (!Evaluate(sum(prev.q,k?prev.g:mode,k?-stride/norm(prev.g):sign*stride),p)) return false;
      // el gradiente se invierte: se paso del minimo, se acorta el paso
      while (flip && cosine(prev.g,p.g)<=-0.7)
      {
        if (stride<=minimum) { reason="step_size"; return true; }
        stride=max(0.5*stride,minimum);
        if (!Evaluate(sum(prev.q,prev.g,-stride/norm(prev.g)),p)) return false;
      }
      Update(prev,p);
      bool broke;
      if (!Sphere(prev.q,stride,p,broke)) return false;

      Vec gc=p.g,old=prev.g;
      for (int i=0;i<n;i++) { gc[i]*=sm[i]; old[i]*=sm[i]; }
      const double rms=norm(gc)/sqrt(double(n)),drop=rms-norm(old)/sqrt(double(n));
      const double cosang=cosine(prev.g,p.g),de=p.e-prev.e;
      const double done_length=length+stride;
      flip=drop<0 && done_length>1.0;
      const vector<Vec> u=Internal(p.q,sm);
      Vec gp=Up(u,Down(u,p.g),n);
      for (int i=0;i<n;i++) gp[i]*=sm[i];
      p.rmsg=norm(gp)/sqrt(double(n)); p.maxg=maxabs(gc);

      reason.clear();
      if (flip && p.rmsg<=set.tolerance && done_length>1.0)
      {
        if (p.maxg<=1.5*set.tolerance) reason="gradient";
        else if (stride<=minimum) reason="gradient_and_step_size";
        else if (cosang>-0.7 && fabs(de)<1.0e-4) reason="energy";
      }
      else if (k>=set.max_steps) reason="max_steps";
      else if (stride<=minimum) reason="step_size";
      else if (bounded>5) reason="step_bounding";

      // punto rechazado (chkirc): paso mas corto desde el punto anterior
      if (reason.empty() && ((flip && (de>0 || cosang<=-0.7)) || broke))
      {
        bounded++;
        if (stride<=minimum) { reason="step_size"; return true; }
        stride=max(0.5*stride,minimum);
        continue;
      }
      length=done_length; p.s=sign*length;
      path.push_back(p); prev=p; k++;
      cout<<"IRC "<<name<<": step="<<k<<" s="<<fixed<<setprecision(4)<<p.s<<" E="<<setprecision(10)<<p.e
          <<scientific<<setprecision(2)<<" rmsg="<<p.rmsg<<" maxg="<<p.maxg<<defaultfloat<<" cycles="<<p.cycles<<endl;
      if (!reason.empty()) return true;
    }
    return true;
  }
};
}

bool RunIRC(QM* qm,System* sys,const IRCSettings& set,const char* base,string& error)
{
  QMEngine engine(qm);
  engine.warm_start=true;
  vector<int> z; vector<string> labels;
  Path path; path.engine=&engine;
  for (int a=0;a<sys->mol->Natom();a++)
  {
    const int k=sys->mol->atom[a]->atomic_number;
    z.push_back(k); labels.push_back(ELEMENT_SYMBOL[k]);
    for (int c=0;c<3;c++) path.sm.push_back(set.mass_weighted ? sqrt(ELEMENT_MASS[k]) : 1.0);
  }
  Hessian hessian(&engine);
  hessian.step=set.hessian_step;
  if (!hessian.Compute()) { error="hessian: "+hessian.failure; return false; }
  const int n=hessian.N();
  Point ts;
  ts.q=hessian.x0; ts.g=hessian.g0; ts.e=hessian.e0;
  for (int i=0;i<n;i++) { ts.q[i]*=path.sm[i]; ts.g[i]/=path.sm[i]; }
  ts.maxg=hessian.gmax; ts.rmsg=norm(hessian.g0)/sqrt(double(n));
  path.h=hessian.h;
  for (int i=0;i<n;i++) for (int k=0;k<n;k++) path.h[i*n+k]/=path.sm[i]*path.sm[k];

  // modo imaginario sin traslaciones ni rotaciones (getoff, modephase)
  const vector<Vec> u=Internal(ts.q,path.sm);
  Vec w,v;
  SymmetricEigen(Block(u,path.h),u.size(),w,v);
  if (w.empty() || w[0]>=0 || (w.size()>1 && w[1]<0))
  { error="the geometry is not a transition state: the hessian needs exactly one negative eigenvalue"; return false; }
  Vec a; for (size_t i=0;i<w.size();i++) a.push_back(v[i*w.size()]);
  Vec mode=Up(u,a,n);
  int top=0; for (int i=1;i<n;i++) if (fabs(mode[i])>fabs(mode[top])) top=i;
  if (mode[top]<0) for (double& x:mode) x=-x;
  cout<<"IRC: TS E="<<setprecision(10)<<ts.e<<" maxg="<<ts.maxg<<" eigenvalue="<<w[0]<<" step="<<set.step
      <<" mass_weighted="<<(set.mass_weighted?"yes":"no")<<endl;

  const Vec h0=path.h;
  vector<Point> side[2];
  const char* names[2]={"FORWARD","BACKWARD"};
  bool ok=true;
  for (int d=0;d<2 && ok;d++)
  {
    if (set.direction!="BOTH" && set.direction!=names[d]) continue;
    path.h=h0;
    string reason;
    ok=path.Follow(ts,mode,d?-1.0:1.0,set,names[d],side[d],reason);
    if (ok) cout<<"IRC "<<names[d]<<": finished reason="<<reason<<" points="<<side[d].size()<<endl;
  }
  if (!ok) error=path.error;

  // del extremo de reversa al de avance, con el TS en medio
  vector<Point> all(side[1].rbegin(),side[1].rend());
  all.push_back(ts);
  all.insert(all.end(),side[0].begin(),side[0].end());
  const string name(base);
  ofstream table((name+"_irc_path.csv").c_str()),xyz((name+"_irc_path.xyz").c_str());
  table<<"s,energy_Eh,rms_gradient,max_gradient,cycles\n"<<setprecision(12);
  xyz<<setprecision(10);
  for (const Point& p:all)
  {
    table<<p.s<<','<<p.e<<','<<p.rmsg<<','<<p.maxg<<','<<p.cycles<<'\n';
    xyz<<z.size()<<"\ns="<<p.s<<" E="<<p.e<<'\n';
    for (size_t i=0;i<z.size();i++)
    {
      xyz<<labels[i];
      for (int c=0;c<3;c++) xyz<<' '<<BohrToAngstrom(p.q[3*i+c]/path.sm[3*i+c]);
      xyz<<'\n';
    }
  }
  EnergyGradient back;   // atomos y SCF quedan en el TS
  if (!engine.Evaluate(hessian.x0,false,back) && ok) { error=back.failure; ok=false; }
  return ok;
}
