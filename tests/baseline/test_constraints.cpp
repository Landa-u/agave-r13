#include <GeometryConstraints.h>
#include <cassert>
#include <iostream>
using namespace std;
int main()
{
  vector<double> x={0,0,0, 1.4,0,0, 1.8,1.1,0, 2.6,1.5,1.0};
  string error;
  for(int kind=2;kind<=4;++kind) {
    ScanAxis a; a.kind=static_cast<ScanAxis::Kind>(kind);
    for(int i=0;i<kind;++i)a.atoms.push_back(i);
    vector<double> j; assert(a.Jacobian(x,j));
    for(size_t k=0;k<x.size();++k) {
      auto y=x; double p,m; y[k]+=2e-6; assert(a.Value(y,p)); y[k]-=4e-6; assert(a.Value(y,m));
      assert(abs(j[k]-a.Difference(p,m)/4e-6)<1e-7);
    }
    GeometryConstraints c; c.axes={a}; double v; assert(a.Value(x,v)); c.targets={v+0.15};
    auto y=x; assert(c.Retract(y,error)); assert(a.Value(y,v)); assert(abs(a.Difference(v,c.targets[0]))<c.tolerance);
    vector<double> g(y.size(),0.3); g[2]=1.2; assert(c.Project(y,g,error)); assert(a.Jacobian(y,j));
    double dot=0; for(size_t i=0;i<g.size();++i)dot+=g[i]*j[i]; assert(abs(dot)<1e-10);
  }
  ScanAxis a,b; a.atoms={0,1}; b.atoms={1,2};
  GeometryConstraints c; c.axes={a,b}; c.targets={1.9,1.7};
  assert(c.Retract(x,error));
  double r; assert(a.Value(x,r)&&abs(r-1.9)<1e-7); assert(b.Value(x,r)&&abs(r-1.7)<1e-7);
  c.axes={a,a}; vector<double> g(x.size(),1); assert(!c.Project(x,g,error));
  cout<<"distance/angle/dihedral Jacobians, retraction, tangent projection and redundant constraints: PASS\n";
}
