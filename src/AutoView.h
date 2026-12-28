#ifndef AGV_AUTO_VIEW_H
#define AGV_AUTO_VIEW_H
#include <vector>
#include <algorithm>
#include <cmath>
struct AutoViewRange {
  double positive=0,negative=0,low=0,high=0;
  bool valid=false;
};
// Equal-volume samples. Enclose 85% of |field| (density) or field^2
// (wavefunction) inside the box; both signs share one level.
inline AutoViewRange SuggestView(const std::vector<double>& data,bool squared) {
  AutoViewRange out; std::vector<double> pos,neg,active;
  double peak=0;
  for(double x:data) if(std::isfinite(x))peak=std::max(peak,std::fabs(x));
  if(peak<=1e-30)return out;
  for(double x:data) if(std::isfinite(x)&&std::fabs(x)>peak*1e-9) {
    active.push_back(x); if(x>0)pos.push_back(x); else neg.push_back(-x);
  }
  auto level=[&](std::vector<double>& v) {
    if(v.empty())return 0.0;
    std::sort(v.begin(),v.end(),std::greater<double>());
    double total=0,cumulative=0; for(double x:v)total+=squared?x*x:x;
    for(double x:v){cumulative+=squared?x*x:x; if(cumulative>=0.85*total)return std::min(x,0.95*v.front());}
    return v.back();
  };
  std::vector<double> both(pos);both.insert(both.end(),neg.begin(),neg.end());
  const double one=level(both);out.positive=pos.empty()?0:one;out.negative=neg.empty()?0:one;
  std::sort(active.begin(),active.end());
  out.low=active[size_t(0.02*(active.size()-1))];out.high=active[size_t(0.98*(active.size()-1))];
  if(out.low==out.high) {out.low-=0.01*peak;out.high+=0.01*peak;}
  out.valid=true; return out;
}
#endif
