#include <algorithm>
#include <cmath>
#include <DHS.h>
#include <Engine.h>
#include <PRFO.h>

using namespace std;

namespace {
double Norm(const vector<double>& v) { double s=0; for (double x:v) s+=x*x; return sqrt(s); }
vector<double> Minus(const vector<double>& a,const vector<double>& b) { vector<double> c(a); for (size_t i=0;i<c.size();i++) c[i]-=b[i]; return c; }
}

// rotacion optima por cuaterniones (Horn); sin pesos de masa
void DHS::Align(const vector<double>& ref,vector<double>& x)
{
  const int n=x.size()/3;
  double cr[3]={0,0,0},cx[3]={0,0,0},m[3][3]={{0,0,0},{0,0,0},{0,0,0}};
  for (int a=0;a<n;a++) for (int k=0;k<3;k++) { cr[k]+=ref[3*a+k]/n; cx[k]+=x[3*a+k]/n; }
  for (int a=0;a<n;a++) for (int i=0;i<3;i++) for (int j=0;j<3;j++) m[i][j]+=(x[3*a+i]-cx[i])*(ref[3*a+j]-cr[j]);
  const vector<double> k={
    m[0][0]+m[1][1]+m[2][2], m[1][2]-m[2][1], m[2][0]-m[0][2], m[0][1]-m[1][0],
    m[1][2]-m[2][1], m[0][0]-m[1][1]-m[2][2], m[0][1]+m[1][0], m[2][0]+m[0][2],
    m[2][0]-m[0][2], m[0][1]+m[1][0], -m[0][0]+m[1][1]-m[2][2], m[1][2]+m[2][1],
    m[0][1]-m[1][0], m[2][0]+m[0][2], m[1][2]+m[2][1], -m[0][0]-m[1][1]+m[2][2]};
  vector<double> w,v;
  SymmetricEigen(k,4,w,v);
  const double q0=v[0*4+3],q1=v[1*4+3],q2=v[2*4+3],q3=v[3*4+3];
  const double r[3][3]={
    {q0*q0+q1*q1-q2*q2-q3*q3, 2*(q1*q2-q0*q3), 2*(q1*q3+q0*q2)},
    {2*(q1*q2+q0*q3), q0*q0-q1*q1+q2*q2-q3*q3, 2*(q2*q3-q0*q1)},
    {2*(q1*q3-q0*q2), 2*(q2*q3+q0*q1), q0*q0-q1*q1-q2*q2+q3*q3}};
  const vector<double> old=x;
  for (int a=0;a<n;a++) for (int i=0;i<3;i++)
  {
    x[3*a+i]=cr[i];
    for (int j=0;j<3;j++) x[3*a+i]+=r[i][j]*(old[3*a+j]-cx[j]);
  }
}

bool DHS::Run(vector<double> a,vector<double> b,ostream& table)
{
  if (a.size()!=b.size() || a.empty()) { failure="size_mismatch"; return false; }
  Align(a,b);
  EnergyGradient ea,eb;
  if (!engine->Evaluate(a,true,ea) || !engine->Evaluate(b,true,eb)) { failure=ea.ok?eb.failure:ea.failure; return false; }
  table<<"cycle,moved,distance_bohr,energy_a,energy_b,micro,max_tangent_gradient\n";
  for (int cycle=1;cycle<=max_cycles;cycle++)
  {
    distance=Norm(Minus(a,b));
    if (distance<distance_tolerance) break;
    const bool first=ea.energy<=eb.energy;
    vector<double>& x=first?a:b;
    const vector<double>& other=first?b:a;
    EnergyGradient& ex=first?ea:eb;
    const double radius=(1.0-shrink)*distance;
    vector<double> r=Minus(x,other);
    for (size_t i=0;i<x.size();i++) x[i]=other[i]+r[i]*radius/distance;
    if (!engine->Evaluate(x,true,ex)) { failure=ex.failure; return false; }

    // descenso sobre la esfera con paso de Barzilai-Borwein
    vector<double> px,pg;
    double gmax=0; int micro=0;
    for (;micro<8;micro++)
    {
      r=Minus(x,other);
      double gr=0; for (size_t i=0;i<x.size();i++) gr+=ex.gradient[i]*r[i];
      vector<double> gt(ex.gradient);
      gmax=0;
      for (size_t i=0;i<x.size();i++) { gt[i]-=gr*r[i]/(radius*radius); gmax=max(gmax,fabs(gt[i])); }
      if (gmax<3.0e-3) break;
      double step=1.0;
      if (!px.empty())
      {
        const vector<double> s=Minus(x,px),y=Minus(gt,pg);
        double sy=0,ss=0; for (size_t i=0;i<s.size();i++) { sy+=s[i]*y[i]; ss+=s[i]*s[i]; }
        if (sy>1.0e-12) step=ss/sy;
      }
      px=x; pg=gt;
      const double length=step*Norm(gt);
      if (length>0.15) step*=0.15/length;
      for (size_t i=0;i<x.size();i++) x[i]-=step*gt[i];
      r=Minus(x,other);
      const double d=Norm(r);
      for (size_t i=0;i<x.size();i++) x[i]=other[i]+r[i]*radius/d;
      if (!engine->Evaluate(x,true,ex)) { failure=ex.failure; return false; }
    }
    distance=radius;
    table<<cycle<<','<<(first?"a":"b")<<','<<distance<<','<<ea.energy<<','<<eb.energy<<','<<micro<<','<<gmax<<std::endl;
  }
  guess.resize(a.size()); direction=Minus(b,a);
  for (size_t i=0;i<a.size();i++) guess[i]=0.5*(a[i]+b[i]);
  if (distance>=distance_tolerance) { failure="maximum_cycles"; return false; }
  return true;
}
