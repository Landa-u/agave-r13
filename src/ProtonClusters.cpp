/*
This file is part of Agave software.
*/
#include <ProtonClusters.h>
#include <Global.h>
#include <QM.h>
#include <Species.h>
#include <System.h>
#include <Structure.h>
#include <Atom.h>
#include <Basis.h>
#include <Set.h>
#include <Matrix.h>
#include <Evaluator.h>
#include <algorithm>
#include <array>
#include <set>
#include <cmath>
#include <iomanip>
#include <memory>
using namespace std;

namespace {
// Same trick as StaticAnalysis: evaluate every function of the basis, not only the neighbours.
struct AllBasisScope {
  vector<pair<Set*,bool> > saved;
  AllBasisScope(Basis* b) {for(Set* s:b->set){saved.push_back({s,s->is_neighbor});s->is_neighbor=true;}}
  ~AllBasisScope(){for(auto p:saved)p.first->is_neighbor=p.second;}
};

struct Field {
  vector<Species*> species;
  vector<unique_ptr<AllBasisScope> > scopes;
  vector<double> g;
  double operator()(double x,double y,double z) {
    double rho=0;
    for(Species* sp:species){
      const int n=sp->basis->nco;g.resize(n);
      GetBasis(sp->basis,x,y,z,g.data());
      for(int spin=0;spin<sp->nspin;spin++)if(sp->P[spin])
        for(int mu=0;mu<n;mu++)for(int nu=0;nu<n;nu++)rho+=(*sp->P[spin])(mu,nu)*g[mu]*g[nu];
    }
    return rho;
  }
};

struct Acc { // moments of rho about the nucleus
  double q=0,r[3]={0,0,0},rr[6]={0,0,0,0,0,0},peak=0;int peak_index=-1;
  void Add(double rho,const double p[3],int index){
    q+=rho;for(int k=0;k<3;k++)r[k]+=rho*p[k];
    rr[0]+=rho*p[0]*p[0];rr[1]+=rho*p[1]*p[1];rr[2]+=rho*p[2]*p[2];
    rr[3]+=rho*p[0]*p[1];rr[4]+=rho*p[0]*p[2];rr[5]+=rho*p[1]*p[2];
    if(rho>peak){peak=rho;peak_index=index;}
  }
};

ClusterRegion Region(const Acc& a,double volume,double mass) {
  ClusterRegion c;c.charge=a.q*volume;c.peak=a.peak;
  if(a.q<=0)return c;
  double mean[3];for(int k=0;k<3;k++){mean[k]=a.r[k]/a.q;c.centroid[k]=mean[k];}
  c.distance=sqrt(mean[0]*mean[0]+mean[1]*mean[1]+mean[2]*mean[2]);
  // central second moments
  const double cov[6]={a.rr[0]/a.q-mean[0]*mean[0],a.rr[1]/a.q-mean[1]*mean[1],a.rr[2]/a.q-mean[2]*mean[2],
                       a.rr[3]/a.q-mean[0]*mean[1],a.rr[4]/a.q-mean[0]*mean[2],a.rr[5]/a.q-mean[1]*mean[2]};
  const double tr=cov[0]+cov[1]+cov[2];
  if(c.distance>1e-12){
    const double u[3]={mean[0]/c.distance,mean[1]/c.distance,mean[2]/c.distance};
    const double along=u[0]*u[0]*cov[0]+u[1]*u[1]*cov[1]+u[2]*u[2]*cov[2]+2*(u[0]*u[1]*cov[3]+u[0]*u[2]*cov[4]+u[1]*u[2]*cov[5]);
    c.sigma_radial=sqrt(max(0.0,along));c.sigma_perp=sqrt(max(0.0,(tr-along)/2));
  } else {c.sigma_radial=0;c.sigma_perp=sqrt(max(0.0,tr/3));}
  for(int k=0;k<3;k++)c.dipole[k]=a.r[k]*volume;
  const double r2=a.rr[0]+a.rr[1]+a.rr[2];
  c.quadrupole[0]=(3*a.rr[0]-r2)*volume;c.quadrupole[1]=(3*a.rr[1]-r2)*volume;c.quadrupole[2]=(3*a.rr[2]-r2)*volume;
  c.quadrupole[3]=3*a.rr[3]*volume;c.quadrupole[4]=3*a.rr[4]*volume;c.quadrupole[5]=3*a.rr[5]*volume;
  (void)mass;
  return c;
}
} // namespace

bool ProtonClusters::Analyze(QM* qm,int origin,double h,const vector<double>& fractions,ClusterResult& out,
                             const atomic<bool>* cancel)
{
  out=ClusterResult();out.origin=origin;out.mesh=h;
  Field field;
  for(Species* sp:qm->sys->species){
    if(sp->type!=PROTON&&sp->type!=HYDROGEN)continue;
    field.species.push_back(sp);field.scopes.emplace_back(new AllBasisScope(sp->basis));
    out.nprotons+=sp->npart[ALPHA]+sp->npart[BETA];
  }
  if(field.species.empty()){out.error="no quantum proton species";return false;}
  if(fractions.empty()||!(h>0)){out.error="invalid cluster settings";return false;}
  out.mass=field.species[0]->Mass();
  Atom* c=qm->sys->mol->atom[origin];
  const double o[3]={c->x,c->y,c->z};

  // Box: coarse pass, then the smallest box holding 99.9 % of the density along each axis (+0.5 bohr).
  const double hc=0.4,half=8.0;const int nc=int(2*half/hc)+1;
  vector<double> marg[3];for(int k=0;k<3;k++)marg[k].assign(nc,0);
  double total=0;
  for(int i=0;i<nc;i++){
    if(cancel&&cancel->load()){out.error="cancelled";return false;}
    for(int j=0;j<nc;j++)for(int k=0;k<nc;k++){
      const double rho=field(o[0]-half+i*hc,o[1]-half+j*hc,o[2]-half+k*hc);
      marg[0][i]+=rho;marg[1][j]+=rho;marg[2][k]+=rho;total+=rho;
    }
  }
  if(!(total>0)){out.error="proton density is zero";return false;}
  double lo[3],hi[3];
  for(int a=0;a<3;a++){
    double run=0;int l=0,u=nc-1;
    for(int i=0;i<nc;i++){run+=marg[a][i];if(run>=0.0005*total){l=i;break;}}
    run=0;for(int i=nc-1;i>=0;i--){run+=marg[a][i];if(run>=0.0005*total){u=i;break;}}
    lo[a]=o[a]-half+l*hc-0.5;hi[a]=o[a]-half+u*hc+0.5;
    if(hi[a]-lo[a]<2.0){const double m=0.5*(lo[a]+hi[a]);lo[a]=m-1.0;hi[a]=m+1.0;}
    out.box[2*a]=lo[a]-o[a];out.box[2*a+1]=hi[a]-o[a];
  }
  // Symmetric about the nucleus, which is a grid node, so symmetric lobes are sampled identically.
  int n[3];for(int a=0;a<3;a++){const double ext=max(fabs(lo[a]-o[a]),fabs(hi[a]-o[a]));n[a]=2*int(ceil(ext/h))+1;lo[a]=o[a]-h*((n[a]-1)/2);}
  const size_t N=size_t(n[0])*n[1]*n[2];
  if(N>60000000u){out.error="mesh too fine for the density box";return false;}
  vector<double> rho(N);double rmax=0,xm[3]={0,0,0};
  for(int i=0;i<n[0];i++){
    if(cancel&&cancel->load()){out.error="cancelled";return false;}
    for(int j=0;j<n[1];j++)for(int k=0;k<n[2];k++){
      const double v=field(lo[0]+i*h,lo[1]+j*h,lo[2]+k*h);
      rho[(size_t(i)*n[1]+j)*n[2]+k]=v;
      if(v>rmax){rmax=v;xm[0]=lo[0]+i*h;xm[1]=lo[1]+j*h;xm[2]=lo[2]+k*h;}
    }
  }
  if(!(rmax>1e-30)){out.error="proton density is zero";return false;}
  // The node maximum depends on the mesh, which would shift every absolute isovalue; climb to the true maximum.
  for(double s=h;s>1e-4;s*=0.5)for(bool moved=true;moved;){
    moved=false;
    for(int a=0;a<3;a++)for(int sg=-1;sg<=1;sg+=2){
      double y[3]={xm[0],xm[1],xm[2]};y[a]+=sg*s;
      const double fy=field(y[0],y[1],y[2]);
      if(fy>rmax){rmax=fy;xm[a]=y[a];moved=true;}
    }
  }
  out.rho_max=rmax;
  const double volume=h*h*h;
  auto position=[&](size_t idx,double p[3]){
    const int k=int(idx%n[2]),j=int((idx/n[2])%n[1]),i=int(idx/(size_t(n[2])*n[1]));
    p[0]=lo[0]+i*h-o[0];p[1]=lo[1]+j*h-o[1];p[2]=lo[2]+k*h-o[2];
  };

  // Basins: every point climbs to its steepest neighbour; the local maximum it reaches names its basin.
  vector<size_t> up(N);
  for(size_t idx=0;idx<N;idx++){
    up[idx]=idx;if(rho[idx]<1e-3*rmax)continue;
    const int k=int(idx%n[2]),j=int((idx/n[2])%n[1]),i=int(idx/(size_t(n[2])*n[1]));
    double best=rho[idx];
    for(int di=-1;di<=1;di++)for(int dj=-1;dj<=1;dj++)for(int dk=-1;dk<=1;dk++){
      const int a=i+di,b=j+dj,d=k+dk;
      if((!di&&!dj&&!dk)||a<0||b<0||d<0||a>=n[0]||b>=n[1]||d>=n[2])continue;
      const size_t q=(size_t(a)*n[1]+b)*n[2]+d;
      if(rho[q]>best){best=rho[q];up[idx]=q;}
    }
  }
  auto root=[&](size_t idx){while(up[idx]!=idx){up[idx]=up[up[idx]];idx=up[idx];}return idx;};
  map<size_t,Acc> basin;
  for(size_t idx=0;idx<N;idx++){
    if(rho[idx]<1e-3*rmax)continue;
    double p[3];position(idx,p);basin[root(idx)].Add(rho[idx],p,int(idx));
  }

  // Isovalue sweep: connected regions (6-neighbours) of rho >= fraction*rmax.
  for(double f:fractions){
    if(cancel&&cancel->load()){out.error="cancelled";return false;}
    ClusterSweep sw;sw.fraction=f;sw.threshold=f*rmax;
    vector<char> seen(N,0);vector<size_t> stack;
    for(size_t start=0;start<N;start++){
      if(seen[start]||rho[start]<sw.threshold)continue;
      Acc acc;set<size_t> roots;stack.assign(1,start);seen[start]=1;
      while(!stack.empty()){
        const size_t idx=stack.back();stack.pop_back();
        double p[3];position(idx,p);acc.Add(rho[idx],p,int(idx));roots.insert(root(idx));
        const int k=int(idx%n[2]),j=int((idx/n[2])%n[1]),i=int(idx/(size_t(n[2])*n[1]));
        const int d[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
        for(int m=0;m<6;m++){
          const int a=i+d[m][0],b=j+d[m][1],e=k+d[m][2];
          if(a<0||b<0||e<0||a>=n[0]||b>=n[1]||e>=n[2])continue;
          const size_t q=(size_t(a)*n[1]+b)*n[2]+e;
          if(!seen[q]&&rho[q]>=sw.threshold){seen[q]=1;stack.push_back(q);}
        }
      }
      ClusterRegion r=Region(acc,volume,out.mass);
      // Every ascent from a point above the threshold stays above it, so the roots found here are exactly the maxima inside the region.
      double bq=0,br[3]={0,0,0};
      for(size_t rt:roots){auto it=basin.find(rt);if(it==basin.end())continue;bq+=it->second.q;for(int m=0;m<3;m++)br[m]+=it->second.r[m];}
      r.basin_charge=bq*volume;
      if(bq>0)r.basin_distance=sqrt(br[0]*br[0]+br[1]*br[1]+br[2]*br[2])/bq;
      sw.clusters.push_back(r);
    }
    // Symmetric lobes tie in distance; quantise to half a mesh step and break ties by centroid so the mesh and half-mesh runs pair the same lobes.
    const double q=h/2;
    auto key=[q](const ClusterRegion& x){return array<long long,4>{{llround(x.distance/q),llround(x.centroid[2]/q),llround(x.centroid[1]/q),llround(x.centroid[0]/q)}};};
    sort(sw.clusters.begin(),sw.clusters.end(),[&](const ClusterRegion& a,const ClusterRegion& b){return key(a)<key(b);});
    out.sweep.push_back(sw);
  }

  // Stable range: same number of clusters at consecutive isovalues, with centroids moving less than 0.1 bohr.
  // shortcut: fixed 0.1 bohr stability shift, make it a key if users need to tune it.
  auto stable=[&](const ClusterSweep& a,const ClusterSweep& b){
    if(a.clusters.size()!=b.clusters.size()||a.clusters.empty())return false;
    for(const ClusterRegion& x:a.clusters){
      double best=1e30;
      for(const ClusterRegion& y:b.clusters)
        best=min(best,sqrt(pow(x.centroid[0]-y.centroid[0],2)+pow(x.centroid[1]-y.centroid[1],2)+pow(x.centroid[2]-y.centroid[2],2)));
      if(best>=0.1)return false;
    }
    return true;
  };
  for(size_t k=0;k+1<out.sweep.size();k++)if(stable(out.sweep[k],out.sweep[k+1])){out.main=int(k);break;}
  if(out.main<0)out.status="NO_STABLE_RANGE";
  else{
    out.status=int(out.sweep[out.main].clusters.size())==out.nprotons?"STABLE":"COUNT_DIFFERS_FROM_N";
    const vector<ClusterRegion>& cl=out.sweep[out.main].clusters;
    for(size_t a=0;a<cl.size();a++)for(size_t b=a+1;b<cl.size();b++){
      ClusterPair pr;pr.i=int(a)+1;pr.j=int(b)+1;
      const double dot=cl[a].centroid[0]*cl[b].centroid[0]+cl[a].centroid[1]*cl[b].centroid[1]+cl[a].centroid[2]*cl[b].centroid[2];
      const double ra=cl[a].distance,rb=cl[b].distance;
      if(ra<1e-9||rb<1e-9)continue;
      pr.angle=acos(max(-1.0,min(1.0,dot/(ra*rb))))*180.0/M_PI;
      pr.uncertainty=sqrt(pow(cl[a].sigma_perp/ra,2)+pow(cl[b].sigma_perp/rb,2))*180.0/M_PI;
      pr.eligible=fabs(cl[a].basin_charge-1)<=0.3&&fabs(cl[b].basin_charge-1)<=0.3; // charge near one proton
      out.pairs.push_back(pr);
    }
  }
  return true;
}

void ProtonClusters::Report(const ClusterResult& r,ostream& os)
{
  os<<setprecision(10)<<"property,value,unit\n";
  os<<"classical_nucleus_atom,"<<r.origin+1<<",\n"<<"protons,"<<r.nprotons<<",\n"
    <<"mesh_step,"<<r.mesh<<",bohr\n"<<"proton_density_max,"<<r.rho_max<<",bohr^-3\n"
    <<"box_x,"<<r.box[0]<<" to "<<r.box[1]<<",bohr\n"<<"box_y,"<<r.box[2]<<" to "<<r.box[3]<<",bohr\n"
    <<"box_z,"<<r.box[4]<<" to "<<r.box[5]<<",bohr\n";
  os<<"note,the number of clusters and their distances and angles depend on the isovalue and on the number of density lobes,\n";
  for(const ClusterSweep& s:r.sweep){
    const string p="isovalue_"+to_string(int(s.fraction*100+0.5))+"pct.";
    os<<p<<"density_threshold,"<<s.threshold<<",bohr^-3\n"<<p<<"clusters,"<<s.clusters.size()<<",\n";
    for(size_t k=0;k<s.clusters.size();k++){
      const ClusterRegion& c=s.clusters[k];const string q=p+"cluster"+to_string(k+1)+".";
      os<<q<<"charge_inside,"<<c.charge<<",particles\n"<<q<<"distance,"<<c.distance<<",bohr\n"
        <<q<<"centroid,"<<c.centroid[0]<<" "<<c.centroid[1]<<" "<<c.centroid[2]<<",bohr\n"
        <<q<<"width_radial,"<<c.sigma_radial<<",bohr\n"<<q<<"width_perpendicular,"<<c.sigma_perp<<",bohr\n"
        <<q<<"basin_charge,"<<c.basin_charge<<",particles\n"<<q<<"basin_distance,"<<c.basin_distance<<",bohr\n";
    }
  }
  os<<"summary.status,"<<r.status<<",\n";
  if(r.main<0)return;
  const ClusterSweep& m=r.sweep[r.main];
  os<<"summary.main_isovalue,"<<int(m.fraction*100+0.5)<<",% of the maximum\n"
    <<"summary.clusters_found,"<<m.clusters.size()<<" of "<<r.nprotons<<" protons,\n";
  for(size_t k=0;k<m.clusters.size();k++){
    const ClusterRegion& c=m.clusters[k];const string q="main.cluster"+to_string(k+1)+".";
    os<<q<<"dipole,"<<c.dipole[0]<<" "<<c.dipole[1]<<" "<<c.dipole[2]<<",particles*bohr\n"
      <<q<<"dipole_mass_weighted,"<<c.dipole[0]*r.mass<<" "<<c.dipole[1]*r.mass<<" "<<c.dipole[2]*r.mass<<",me*bohr\n"
      <<q<<"quadrupole,"<<c.quadrupole[0]<<" "<<c.quadrupole[1]<<" "<<c.quadrupole[2]<<" "<<c.quadrupole[3]<<" "<<c.quadrupole[4]<<" "<<c.quadrupole[5]<<",particles*bohr^2 (xx yy zz xy xz yz)\n"
      <<q<<"quadrupole_mass_weighted,"<<c.quadrupole[0]*r.mass<<" "<<c.quadrupole[1]*r.mass<<" "<<c.quadrupole[2]*r.mass<<" "<<c.quadrupole[3]*r.mass<<" "<<c.quadrupole[4]*r.mass<<" "<<c.quadrupole[5]*r.mass<<",me*bohr^2\n";
  }
  for(const ClusterPair& p:r.pairs)
    os<<"main.angle_"<<p.i<<"_"<<p.j<<","<<p.angle<<" +- "<<p.uncertainty<<",degrees\n"
      <<"main.angle_"<<p.i<<"_"<<p.j<<".basin_charges_near_one,"<<(p.eligible?"yes":"no")<<",\n";
}

void ProtonClusters::Observables(const ClusterResult& r,map<string,double>& value,map<string,string>& unit)
{
  const string P="PROTON_CLUSTERS.";
  value[P+"stable_range_found"]=r.main>=0?1:0;unit[P+"stable_range_found"]="";
  if(r.main<0)return;
  const ClusterSweep& m=r.sweep[r.main];
  value[P+"main_isovalue"]=m.fraction;unit[P+"main_isovalue"]="fraction of max";
  value[P+"clusters"]=double(m.clusters.size());unit[P+"clusters"]="";
  for(size_t k=0;k<m.clusters.size();k++){
    const string q=P+"cluster"+to_string(k+1)+".";
    value[q+"distance"]=m.clusters[k].distance;unit[q+"distance"]="bohr";
    value[q+"basin_charge"]=m.clusters[k].basin_charge;unit[q+"basin_charge"]="particles";
  }
  for(const ClusterPair& p:r.pairs){
    const string q=P+"angle_"+to_string(p.i)+"_"+to_string(p.j);
    value[q]=p.angle;unit[q]="degrees";
  }
}
