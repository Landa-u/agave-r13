#ifndef AGV_GEOMETRY_CONSTRAINTS_H
#define AGV_GEOMETRY_CONSTRAINTS_H

#include <algorithm>
#include <cmath>
#include <set>
#include <string>
#include <vector>

// Coordinates use bohr and radians internally; atom indices are zero based.
struct ScanAxis
{
  enum Kind { Distance=2, Angle=3, Dihedral=4 };
  Kind kind=Distance;
  std::vector<int> atoms;
  double first=0, last=0;
  int points=1;
  double Target(int i) const { return points==1 ? first : first+(last-first)*double(i)/(points-1); }
  const char* Name() const { return kind==Distance?"DISTANCE":kind==Angle?"ANGLE":"DIHEDRAL"; }
  bool Valid(int n,std::string& error) const
  {
    std::set<int> unique(atoms.begin(),atoms.end());
    bool ok=int(atoms.size())==int(kind) && unique.size()==atoms.size() && points>=1 && points<=10000 &&
      std::isfinite(first) && std::isfinite(last);
    for(int a:atoms) ok=ok && a>=0 && a<n;
    if(kind==Distance) ok=ok && first>1e-8 && last>1e-8;
    if(kind==Angle) ok=ok && first>1e-6 && last>1e-6 && first<3.141592653589793-1e-6 && last<3.141592653589793-1e-6;
    if(!ok)error="Invalid scan atoms, range or point count (linear angles are singular).";
    return ok;
  }
  double Difference(double a,double b) const
  {
    return kind==Dihedral ? std::remainder(a-b,2*3.141592653589793) : a-b;
  }
  bool Value(const std::vector<double>& x,double& value) const
  {
    std::vector<double> u(3),v(3),w(3);
    for(int k=0;k<3;++k) { u[k]=x[3*atoms[0]+k]-x[3*atoms[1]+k]; if(kind!=Distance)v[k]=x[3*atoms[2]+k]-x[3*atoms[1]+k]; }
    auto dot=[](const std::vector<double>& a,const std::vector<double>& b){ double s=0; for(int k=0;k<3;++k)s+=a[k]*b[k]; return s; };
    double un=std::sqrt(dot(u,u)); if(un<1e-10)return false;
    if(kind==Distance) { value=un; return true; }
    double vn=std::sqrt(dot(v,v)); if(vn<1e-10)return false;
    if(kind==Angle) { value=std::acos(std::max(-1.0,std::min(1.0,dot(u,v)/(un*vn)))); return true; }
    for(int k=0;k<3;++k) { v[k]/=vn; w[k]=x[3*atoms[3]+k]-x[3*atoms[2]+k]; }
    const double du=dot(u,v),dw=dot(w,v);
    for(int k=0;k<3;++k) { u[k]-=du*v[k]; w[k]-=dw*v[k]; }
    if(dot(u,u)<1e-16 || dot(w,w)<1e-16)return false;
    std::vector<double> cross={v[1]*u[2]-v[2]*u[1],v[2]*u[0]-v[0]*u[2],v[0]*u[1]-v[1]*u[0]};
    value=std::atan2(dot(cross,w),dot(u,w)); return true;
  }
  bool Jacobian(const std::vector<double>& x,std::vector<double>& j) const
  {
    j.assign(x.size(),0);
    double value; if(!Value(x,value))return false;
    if(kind==Distance) {
      for(int k=0;k<3;++k) { double d=(x[3*atoms[0]+k]-x[3*atoms[1]+k])/value; j[3*atoms[0]+k]=d; j[3*atoms[1]+k]=-d; }
      return true;
    }
    if(kind==Angle) {
      const double sn=std::sin(value),cs=std::cos(value); if(std::fabs(sn)<1e-8)return false;
      double a2=0,b2=0; std::vector<double> a(3),b(3);
      for(int k=0;k<3;++k) { a[k]=x[3*atoms[0]+k]-x[3*atoms[1]+k]; b[k]=x[3*atoms[2]+k]-x[3*atoms[1]+k]; a2+=a[k]*a[k]; b2+=b[k]*b[k]; }
      for(int k=0;k<3;++k) {
        j[3*atoms[0]+k]=(cs*a[k]/a2-b[k]/std::sqrt(a2*b2))/sn;
        j[3*atoms[2]+k]=(cs*b[k]/b2-a[k]/std::sqrt(a2*b2))/sn;
        j[3*atoms[1]+k]=-j[3*atoms[0]+k]-j[3*atoms[2]+k];
      }
      return true;
    }
    // First geometric derivatives only; no finite differences of SCF energies.
    const double h=1e-5; std::vector<double> y=x;
    for(int a:atoms) for(int k=0;k<3;++k) {
      int i=3*a+k; double p,m;
      y[i]=x[i]+h; if(!Value(y,p))return false;
      y[i]=x[i]-h; if(!Value(y,m))return false; y[i]=x[i];
      j[i]=Difference(p,m)/(2*h);
    }
    return true;
  }
};

class GeometryConstraints
{
public:
  std::vector<ScanAxis> axes;
  std::vector<double> targets;
  double tolerance=1e-7;
  bool Project(const std::vector<double>& x,std::vector<double>& v,std::string& error) const
  {
    std::vector<std::vector<double> > j; if(!Jacobian(x,j,error))return false;
    std::vector<double> rhs(axes.size(),0),lambda;
    for(size_t i=0;i<j.size();++i)for(size_t k=0;k<x.size();++k)rhs[i]+=j[i][k]*v[k];
    if(!Solve(j,rhs,lambda,error))return false;
    for(size_t i=0;i<j.size();++i)for(size_t k=0;k<x.size();++k)v[k]-=lambda[i]*j[i][k];
    return true;
  }
  bool Retract(std::vector<double>& x,std::string& error) const
  {
    if(axes.empty())return true;
    if(axes.size()!=targets.size()) { error="Constraint target count mismatch"; return false; }
    for(int step=0;step<200;++step) {
      std::vector<double> rhs(axes.size()),lambda; double maximum=0;
      for(size_t i=0;i<axes.size();++i) {
        double value; if(!axes[i].Value(x,value)) { error="Undefined internal coordinate"; return false; }
        rhs[i]=axes[i].Difference(targets[i],value); maximum=std::max(maximum,std::fabs(rhs[i]));
      }
      if(maximum<tolerance)return true;
      std::vector<std::vector<double> > j; if(!Jacobian(x,j,error) || !Solve(j,rhs,lambda,error))return false;
      std::vector<double> dx(x.size(),0); double largest=0;
      for(size_t i=0;i<j.size();++i)for(size_t k=0;k<x.size();++k)dx[k]+=lambda[i]*j[i][k];
      for(double d:dx)largest=std::max(largest,std::fabs(d));
      double scale=largest>0.3?0.3/largest:1;
      for(size_t k=0;k<x.size();++k)x[k]+=scale*dx[k];
    }
    error="Constraint restoration did not converge"; return false;
  }
private:
  bool Jacobian(const std::vector<double>& x,std::vector<std::vector<double> >& j,std::string& error) const
  {
    if(axes.size()>2) { error="At most two scan coordinates are supported"; return false; }
    j.resize(axes.size());
    for(size_t i=0;i<axes.size();++i)if(!axes[i].Jacobian(x,j[i])) { error="Singular internal coordinate"; return false; }
    return true;
  }
  bool Solve(const std::vector<std::vector<double> >& j,const std::vector<double>& rhs,std::vector<double>& result,std::string& error) const
  {
    result.assign(j.size(),0); if(j.empty())return true;
    double a=0,b=0,c=0;
    for(size_t k=0;k<j[0].size();++k) { a+=j[0][k]*j[0][k]; if(j.size()==2) { b+=j[0][k]*j[1][k]; c+=j[1][k]*j[1][k]; } }
    if(a<1e-20 || (j.size()==2 && a*c-b*b<1e-12*a*c)) { error="Redundant or singular scan coordinates"; return false; }
    if(j.size()==1)result[0]=rhs[0]/a;
    else { double det=a*c-b*b; result[0]=(c*rhs[0]-b*rhs[1])/det; result[1]=(a*rhs[1]-b*rhs[0])/det; }
    return true;
  }
};
#endif
