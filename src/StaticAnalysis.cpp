#include <StaticAnalysis.h>
#include <QM.h>
#include <SCF.h>
#include <Species.h>
#include <System.h>
#include <Structure.h>
#include <Atom.h>
#include <Basis.h>
#include <Set.h>
#include <Matrix.h>
#include <Evaluator.h>
#include <DFT.h>
#include <Harmonic.h>
#include <RunArchive.h>
#include <cmath>
#include <iostream>
#include <algorithm>
#include <map>
#include <chrono>
#include <iomanip>
#include <sstream>
#include <memory>
#include <array>
using namespace std;
namespace {
struct AllBasisScope {
  vector<pair<Set*,bool> > saved;
  AllBasisScope(Basis* b) {for(Set* s:b->set){saved.push_back({s,s->is_neighbor});s->is_neighbor=true;}}
  ~AllBasisScope(){for(auto p:saved)p.first->is_neighbor=p.second;}
};
}

LocalDescriptors StaticAnalysis::Sample(Species* sp,double x,double y,double z,bool derivatives)
{
  LocalDescriptors v;if(!sp||!sp->basis)return v;
  AllBasisScope all(sp->basis);
  int n=sp->basis->nco;vector<double> g(n),dx(n),dy(n),dz(n);
  GetBasis(sp->basis,x,y,z,g.data());
  if(derivatives)GetBasisDerivatives(sp->basis,x,y,z,dx.data(),dy.data(),dz.data());
  for(int spin=0;spin<sp->nspin;spin++)if(sp->P[spin])
    for(int mu=0;mu<n;mu++)for(int nu=0;nu<n;nu++){
      double p=(*sp->P[spin])(mu,nu);
      v.rho[spin]+=p*g[mu]*g[nu];
      if(!derivatives)continue;
      v.gradient[0]+=p*(dx[mu]*g[nu]+g[mu]*dx[nu]);
      v.gradient[1]+=p*(dy[mu]*g[nu]+g[mu]*dy[nu]);
      v.gradient[2]+=p*(dz[mu]*g[nu]+g[mu]*dz[nu]);
      v.tau+=p*(dx[mu]*dx[nu]+dy[mu]*dy[nu]+dz[mu]*dz[nu])/(2*sp->Mass());
    }
  double rho=v.rho[0]+v.rho[1];
  if(rho>1e-30)v.weizsaecker=(v.gradient[0]*v.gradient[0]+v.gradient[1]*v.gradient[1]+v.gradient[2]*v.gradient[2])/(8*sp->Mass()*rho);
  v.pauli=v.tau-v.weizsaecker;return v;
}
namespace {
struct GridResults {
  bool cancelled=false;
  map<string,double> value;
  map<string,string> unit;
  map<string,double> tol;   // terms whose grid check cannot be tighter than this (a position read off the radial mesh)
  string radial;            // rows of the angular_radial table
  vector<vector<double> > l2,tang,trad,angular[3];
  vector<StaticOrbitalRow> orbitals;
};
class AnalysisGrid:public DFT {
public:
  AnalysisGrid(QM* q):DFT(q){}
  // Ylm weights about the origin atom, on its own radial x Lebedev grid: f_lm(r)=int f Y_lm dOmega and
  // w_l=sum_m int |f_lm|^2 r^2 dr, for f = rho (Parseval: sum_l w_l = int rho^2)
  // and for the orbitals up to the LUMO (sum_l w_l = 1). Degenerate orbitals (energy gap <= degtol) form one
  // row whose weights are averaged, so the result does not depend on the rotation inside the subspace.
  // The l>lmax remainder is reported, not hidden. shortcut: with a light origin in a heavy-atom molecule this
  // grid cannot resolve tight functions on other centers and the grid check flags the terms (GRID_NOT_CONVERGED);
  // the real fix is an exact translation of the basis to the origin (ANALYTIC method, not built yet).
  void YlmWeights(int origin,int lmax,double degtol,GridResults& out,const atomic<bool>* cancel) {
    ReferenceGrid(origin);
    Atom* c=sys->mol->atom[origin];Harmonic harmonic;const int nl=(lmax+1)*(lmax+1),L=lmax+1;
    for(size_t s=0;s<sys->species.size();s++){
      Species* sp=sys->species[s];int n=sp->basis->nco;
      const int nc=sp->nspin==2?3:1; // total, then alpha and beta
      const char* tag[3]={"","_alpha","_beta"};
      string prefix=string(qm->scf->SpeciesLabel(sp->type))+"_"+to_string(s)+".";
      vector<StaticOrbitalRow> rows;vector<pair<int,int> > orb;vector<vector<double> > col;
      for(int b=0;b<sp->ActiveSpinBlocks();b++){
        const int nmo=sp->nmo[b];int lumo=nmo;for(int i=0;i<nmo;i++)if(sp->oo[b][i]<1e-8){lumo=i;break;}
        for(int i=0;i<nmo&&i<=lumo;){ // occupied orbitals plus the LUMO, each group closed under degeneracy
          int j=i;while(j+1<nmo&&fabs(sp->moe[b][j+1]-sp->moe[b][j])<=degtol)j++;
          StaticOrbitalRow r;r.species=prefix;r.block=b;r.spin=sp->ActiveSpinBlocks()==2?(b==0?"alpha":"beta"):"";r.energy=sp->moe[b][i];
          for(int q=i;q<=j;q++){r.members.push_back(orb.size());r.occupation+=sp->oo[b][q]*sp->SpinWeight(b);orb.push_back({b,q});}
          const bool homo=lumo>0&&i<=lumo-1&&lumo-1<=j,lu=lumo<nmo&&i<=lumo&&lumo<=j;
          r.role=homo&&lu?"HOMO/LUMO":homo?"HOMO":lu?"LUMO":"occupied";
          r.first=i;rows.push_back(r);i=j+1;
        }
      }
      for(auto& o:orb){vector<double> v(n);for(int mu=0;mu<n;mu++)v[mu]=(*sp->C[o.first])(mu,o.second);col.push_back(v);}
      vector<double> g(n),y(nl),w(nc*L,0),ow(orb.size()*L,0),onorm(orb.size(),0),rho2(nc,0);
      vector<array<double,4> > shells;double norm=0;   // r, spherical average of rho (total, alpha, beta); norm = int rho on this one-center grid
      for(int ir=0;ir<nradp;ir++){
        if(cancel && cancel->load()){out.cancelled=true;return;}
        vector<double> acc(nc*nl,0),oacc(orb.size()*nl,0);double wsum=0,dsum[3]={0,0,0},shell_r=0;
        for(int ia=0;ia<nangp;ia++){
          const int p=ir*nangp+ia;const double r=sqrt(gxref[p]*gxref[p]+gyref[p]*gyref[p]+gzref[p]*gzref[p]);
          GetBasis(sp->basis,gxref[p]+c->x,gyref[p]+c->y,gzref[p]+c->z,g.data());
          double rs[2]={0,0};
          for(int spin=0;spin<sp->nspin;spin++)if(sp->P[spin])
            for(int mu=0;mu<n;mu++)for(int nu=0;nu<n;nu++)rs[spin]+=(*sp->P[spin])(mu,nu)*g[mu]*g[nu];
          const double d[3]={rs[0]+rs[1],rs[0],rs[1]};
          harmonic.RSH(lmax,acos(max(-1.0,min(1.0,gzref[p]/r))),atan2(gyref[p],gxref[p]),y.data());
          wsum+=gwref[p];shell_r=r;for(int k=0;k<nc;k++)dsum[k]+=gwref[p]*d[k];
          for(int k=0;k<nc;k++){rho2[k]+=gwref[p]*d[k]*d[k];for(int lm=0;lm<nl;lm++)acc[k*nl+lm]+=gwref[p]*d[k]*y[lm];}
          for(size_t o=0;o<orb.size();o++){
            double phi=0;for(int mu=0;mu<n;mu++)phi+=col[o][mu]*g[mu];
            onorm[o]+=gwref[p]*phi*phi;
            for(int lm=0;lm<nl;lm++)oacc[o*nl+lm]+=gwref[p]*phi*y[lm];
          }
        }
        // acc/wsum is the angular average of f*Y; 4 pi times it is f_lm; wsum/(4 pi)=w_r r^2.
        shells.push_back({shell_r,dsum[0]/wsum,nc==3?dsum[1]/wsum:0,nc==3?dsum[2]/wsum:0});norm+=dsum[0];
        for(int k=0;k<nc;k++)for(int l=0;l<=lmax;l++)for(int m=-l;m<=l;m++){
          const double flm=acc[k*nl+SHP(l,m)]/wsum*4*M_PI;w[k*L+l]+=wsum/(4*M_PI)*flm*flm;
        }
        for(size_t o=0;o<orb.size();o++)for(int l=0;l<=lmax;l++)for(int m=-l;m<=l;m++){
          const double flm=oacc[o*nl+SHP(l,m)]/wsum*4*M_PI;ow[o*L+l]+=wsum/(4*M_PI)*flm*flm;
        }
      }
      auto put=[&](const string& key,double v,const char* unit){out.value[key]=v;out.unit[key]=unit;};
      { // radial profile: rho_bar(r) and 4 pi r^2 rho_bar(r); the one-center integral must give the particle count
        sort(shells.begin(),shells.end());
        double particles=0;   // Tr(P S): the count the density itself carries, whatever the occupation convention of the species
        for(int spin=0;spin<sp->nspin;spin++)if(sp->P[spin])for(int mu=0;mu<n;mu++)for(int nu=0;nu<n;nu++)particles+=(*sp->P[spin])(mu,nu)*(*sp->S)(mu,nu);
        put(prefix+"radial_norm_residual",fabs(norm-particles),"particles");
        // position of a maximum: vertex of the parabola through the mesh point and its neighbours; the mesh step bounds its error
        auto peak=[&](const string& key,bool distribution){
          auto f=[&](size_t i){return shells[i][1]*(distribution?4*M_PI*shells[i][0]*shells[i][0]:1.0);};
          size_t m=0;for(size_t i=1;i<shells.size();i++)if(f(i)>f(m))m=i;
          double x=shells[m][0],step=shells.size()>1?(m>0?x-shells[m-1][0]:shells[1][0]-x):0;
          if(m>0&&m+1<shells.size()){
            const double a=x-shells[m-1][0],b=x-shells[m+1][0],fa=f(m)-f(m-1),fb=f(m)-f(m+1),den=a*fb-b*fa;
            step=max(a,-b);if(fabs(den)>1e-300)x-=0.5*(a*a*fb-b*b*fa)/den;
          }
          put(key,x,"bohr");out.tol[key]=step;
        };
        peak(prefix+"r_rho_max",false);peak(prefix+"r_radial_max",true);
        ostringstream rows;rows<<setprecision(12);
        for(const auto& sh:shells){
          rows<<prefix.substr(0,prefix.size()-1)<<','<<sh[0]<<','<<sh[1]<<',';
          if(nc==3)rows<<sh[2]<<','<<sh[3];else rows<<',';   // no spin blocks: the alpha and beta cells stay empty
          rows<<','<<4*M_PI*sh[0]*sh[0]*sh[1]<<'\n';
        }
        out.radial+=rows.str();
      }
      for(int k=0;k<nc;k++){
        double sum=0;
        for(int l=0;l<=lmax;l++){put(prefix+"Ylm_weight_l"+to_string(l)+tag[k],w[k*L+l],"bohr^-3");sum+=w[k*L+l];}
        put(prefix+"rho2_total"+tag[k],rho2[k],"bohr^-3");
        put(prefix+"Ylm_weight_beyond_lmax"+tag[k],rho2[k]-sum,"bohr^-3");
      }
      for(StaticOrbitalRow& r:rows){
        r.weight.assign(L,0);double sum=0;
        for(int l=0;l<=lmax;l++){for(int o:r.members)r.weight[l]+=ow[o*L+l]/r.members.size();sum+=r.weight[l];}
        double norm=0;for(int o:r.members)norm+=onorm[o]/r.members.size();
        r.beyond=norm-sum; // grid norm minus the weights kept: the l>lmax remainder (Parseval on the same grid)
        const string base=prefix+"orbital_"+to_string(r.first+1)+(r.spin.empty()?"":"_"+r.spin);r.base=base;
        for(int l=0;l<=lmax;l++)put(base+"_Ylm_weight_l"+to_string(l),r.weight[l],"fraction");
        put(base+"_Ylm_weight_beyond_lmax",r.beyond,"fraction");
        out.orbitals.push_back(r);
      }
    }
  }
  GridResults Integrate(int origin,int radial,int angular_points,bool matrices,
                        const atomic<bool>* cancel,int lmax,double degtol) {
    vector<unique_ptr<AllBasisScope> > guards;for(Species* s:sys->species)guards.emplace_back(new AllBasisScope(s->basis));
    GridResults out;SetGrid(GridConfig(radial,angular_points,qm->grid_block_size,qm->grid_euler && qm->adft));
    Atom* center=sys->mol->atom[origin];
    const int ns=sys->species.size();out.l2.resize(ns);out.tang.resize(ns);out.trad.resize(ns);
    for(int k=0;k<3;k++)out.angular[k].resize(ns);
    vector<vector<pair<double,double> > > radialMass(ns);
    for(int s=0;s<ns;s++){
      int n=sys->species[s]->basis->nco;
      out.l2[s].assign(n*n,0);out.tang[s].assign(n*n,0);out.trad[s].assign(n*n,0);
      for(int k=0;k<3;k++)out.angular[k][s].assign(n*n,0);
    }
    for(int atom=0;atom<sys->mol->Natom();atom++){
      if(cancel && cancel->load()){out.cancelled=true;return out;}
      PrepareGrid(atom);
      for(int ip=0;ip<ngp;ip++){
        if(cancel && cancel->load()){out.cancelled=true;return out;}
        double r[3]={gx[ip]-center->x,gy[ip]-center->y,gz[ip]-center->z};
        double r2=r[0]*r[0]+r[1]*r[1]+r[2]*r[2],radius=sqrt(r2),w=gw[ip];
        vector<double> densities(ns);
        for(int s=0;s<ns;s++){
          Species* sp=sys->species[s];int n=sp->basis->nco;
          vector<double> g(n),d[3];for(auto& a:d)a.resize(n);
          GetBasis(sp->basis,gx[ip],gy[ip],gz[ip],g.data());
          GetBasisDerivatives(sp->basis,gx[ip],gy[ip],gz[ip],d[0].data(),d[1].data(),d[2].data());
          double rho[2]={0,0},gradient[3]={0,0,0},tau=0;
          vector<double> cross[3];for(auto& a:cross)a.resize(n);
          vector<double> radiald(n);
          for(int mu=0;mu<n;mu++){
            cross[0][mu]=r[1]*d[2][mu]-r[2]*d[1][mu];
            cross[1][mu]=r[2]*d[0][mu]-r[0]*d[2][mu];
            cross[2][mu]=r[0]*d[1][mu]-r[1]*d[0][mu];
            radiald[mu]=radius>1e-15?(r[0]*d[0][mu]+r[1]*d[1][mu]+r[2]*d[2][mu])/radius:0;
          }
          for(int mu=0;mu<n;mu++)for(int nu=0;nu<n;nu++){
            size_t j=mu*n+nu;
            double l=0,dd=0;for(int k=0;k<3;k++){l+=cross[k][mu]*cross[k][nu];dd+=d[k][mu]*d[k][nu];out.angular[k][s][j]+=w*g[mu]*cross[k][nu];}
            out.l2[s][j]+=w*l;
            out.tang[s][j]+=r2>1e-30?w*l/(2*sp->Mass()*r2):0;
            out.trad[s][j]+=w*radiald[mu]*radiald[nu]/(2*sp->Mass());
            for(int spin=0;spin<sp->nspin;spin++)if(sp->P[spin]){
              double p=(*sp->P[spin])(mu,nu);
              rho[spin]+=p*g[mu]*g[nu];tau+=p*dd/(2*sp->Mass());
              for(int k=0;k<3;k++)gradient[k]+=p*(g[mu]*d[k][nu]+d[k][mu]*g[nu]);
            }
          }
          string prefix=string(qm->scf->SpeciesLabel(sp->type))+"_"+to_string(s);
          double density=rho[0]+rho[1];densities[s]=density;
          auto add=[&](string key,double value,string unit){out.value[prefix+"."+key]+=w*value;out.unit[prefix+"."+key]=unit;};
          add("N",density,"particles");add("r_mean",density*radius,"bohr");add("r2",density*r2,"bohr2");
          for(int k=0;k<3;k++)add("dipole_"+to_string(k),density*r[k],"bohr");
          for(int k=0;k<3;k++)for(int l=0;l<3;l++)add("quadrupole_"+to_string(k)+to_string(l),density*(3*r[k]*r[l]-(k==l?r2:0)),"bohr2");
          add("T_grid",tau,"Eh");
          double tw=density>1e-30?(gradient[0]*gradient[0]+gradient[1]*gradient[1]+gradient[2]*gradient[2])/(8*sp->Mass()*density):0;
          add("T_Weizsaecker",tw,"Eh");
          if(!sp->hydrogen_hartree_block)add("contact_alpha_beta",rho[0]*rho[1],"bohr^-3");
          if(w*density>1e-25)radialMass[s].push_back({radius,w*density});
        }
        for(int s=0;s<ns;s++)for(int t=s+1;t<ns;t++){
          string key="contact_species_"+to_string(s)+"_"+to_string(t);
          out.value[key]+=w*densities[s]*densities[t];out.unit[key]="bohr^-3";
        }
      }
    }
    for(int s=0;s<ns;s++){
      Species *sp=sys->species[s];int n=sp->basis->nco;
      string prefix=string(qm->scf->SpeciesLabel(sp->type))+"_"+to_string(s)+".";
      double N=out.value[prefix+"N"];
      double one=0,ang=0,rad=0,total=0;
      for(int spin=0;spin<sp->nspin;spin++)if(sp->P[spin]){
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
          double p=(*sp->P[spin])(i,j);
          one+=p*out.l2[s][i*n+j];ang+=p*out.tang[s][i*n+j];rad+=p*out.trad[s][i*n+j];
        }
        if(!sp->hydrogen_hartree_block)for(int k=0;k<3;k++){
          vector<double> pa(n*n,0);
          for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int h=0;h<n;h++)
            pa[i*n+j]+=(*sp->P[spin])(i,h)*out.angular[k][s][h*n+j];
          for(int i=0;i<n;i++)for(int j=0;j<n;j++)total+=pa[i*n+j]*pa[j*n+i];
        }
      }
      total+=one; // <L>=0 for the real stationary determinants supported here.
      out.value[prefix+"sum_l_i_squared"]=one;out.unit[prefix+"sum_l_i_squared"]="hbar2";
      if(!sp->hydrogen_hartree_block){out.value[prefix+"L_total_squared"]=total;out.unit[prefix+"L_total_squared"]="hbar2";}
      out.value[prefix+"T_analytic"]=sp->KineticEnergy();out.unit[prefix+"T_analytic"]="Eh";
      out.value[prefix+"T_angular"]=ang;out.unit[prefix+"T_angular"]="Eh";
      out.value[prefix+"T_radial"]=sp->KineticEnergy()-ang;out.unit[prefix+"T_radial"]="Eh";
      out.value[prefix+"T_radial_independent_grid"]=rad;out.unit[prefix+"T_radial_independent_grid"]="Eh";
      out.value[prefix+"partition_residual"]=fabs(rad+ang-sp->KineticEnergy());out.unit[prefix+"partition_residual"]="Eh";
      if(!sp->hydrogen_hartree_block){out.value[prefix+"T_Pauli"]=sp->KineticEnergy()-out.value[prefix+"T_Weizsaecker"];out.unit[prefix+"T_Pauli"]="Eh";}
      if(N>1e-20){
        out.value[prefix+"r_mean"]/=N;out.value[prefix+"r2"]/=N;
        out.value[prefix+"radial_sigma"]=sqrt(max(0.0,out.value[prefix+"r2"]-pow(out.value[prefix+"r_mean"],2)));
        out.unit[prefix+"radial_sigma"]="bohr";
        double qnorm=0;for(int k=0;k<3;k++)for(int l=0;l<3;l++){
          double q=out.value[prefix+"quadrupole_"+to_string(k)+to_string(l)]/N;
          qnorm+=q*q;
        }
        out.value[prefix+"quadrupolar_anisotropy"]=sqrt(qnorm)/max(1e-30,out.value[prefix+"r2"]);
        out.unit[prefix+"quadrupolar_anisotropy"]="dimensionless";
        sort(radialMass[s].begin(),radialMass[s].end());
        // se interpola en la masa acumulada, no en el punto de malla
        double sum=0,r0=0,m0=0;const vector<pair<double,double> >& pm=radialMass[s];
        for(size_t i=0;i<pm.size();){
          const double r=pm[i].first;double shell=0;
          for(;i<pm.size()&&pm[i].first-r<=1e-9*(1+r);i++)shell+=pm[i].second;
          const double mid=sum+0.5*shell;sum+=shell;
          if(mid>=0.999*N){
            // la cola decae exponencialmente: se interpola ln de la masa restante
            const double t0=max(1e-300,N-m0),t1=max(1e-300,N-mid);
            out.value[prefix+"r_99.9_percent"]=r0+(r-r0)*log(t0/(0.001*N))/max(1e-300,log(t0/t1));
            out.tol[prefix+"r_99.9_percent"]=r-r0;break;
          }
          r0=r;m0=mid;
        }
        out.unit[prefix+"r_99.9_percent"]="bohr";
      }
      if(matrices) {
        ResultTable table(qm,"static_operator_matrices");table<<setprecision(17)<<"species,mu,nu,T_Eh,L2_hbar2,Tangular_Eh,Tradial_grid_Eh\n";
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)table<<s<<','<<i<<','<<j<<','<<(*sp->T)(i,j)<<','<<out.l2[s][i*n+j]<<','<<out.tang[s][i*n+j]<<','<<out.trad[s][i*n+j]<<'\n';
      }
    }
    YlmWeights(origin,lmax,degtol,out,cancel);
    return out;
  }
};
}
bool StaticAnalysis::Run(QM* qm,int origin,StaticReport& report,double tolerance,
                         const atomic<bool>* cancel,int lmax,double degeneracy_tol,atomic<int>* stage,const ClusterOptions* clusters)
{
  report=StaticReport();
  if(!(degeneracy_tol>=0)||degeneracy_tol>1){report.error="ANGULAR_DEGENERACY_TOL must be between 0 and 1 Eh.";return false;}
  if(lmax<0||lmax>4){report.error="ANGULAR_LMAX must be between 0 and 4 (highest l of the spherical basis).";return false;}
  if(!qm||!qm->setup||!qm->scf->Converged()){report.error="A converged SCF reference is required; MP2 is not required.";return false;}
  if(qm->scf->Fractional()){report.error="This static determinant analysis needs integer occupations; SMEAR left fractional ones.";return false;}
  if(qm->scf->MerminEnabled()||qm->pbc){report.error="This static determinant analysis supports zero-temperature nonperiodic states.";return false;}
  { // Angular supports one classical nucleus (the origin) plus quantum protons; owners of quantum H are not classical.
    const vector<int> owners=qm->sys->QuantumHydrogenOwners();vector<int> classical;
    for(int a=0;a<qm->sys->mol->Natom();a++)if(find(owners.begin(),owners.end(),a)==owners.end())classical.push_back(a);
    if(classical.size()!=1){report.error="Angular analysis supports exactly one classical nucleus plus quantum protons; found "+to_string(classical.size())+" classical atoms.";return false;}
    if(origin!=classical[0])cout<<"ANGULAR: STATIC_ORIGIN "<<origin+1<<" replaced by the classical nucleus, atom "<<classical[0]+1<<endl;
    origin=classical[0];
  }
  auto start=chrono::steady_clock::now();
  AnalysisGrid grid(qm);
  if(stage)stage->store(1);
  GridResults primary=grid.Integrate(origin,qm->grid_radial,qm->grid_angular,true,cancel,lmax,degeneracy_tol);
  if(primary.cancelled){report.error="CANCELLED_BY_USER: no partial angular table was certified.";return false;}
  int radial=qm->grid_radial==150?99:150,angular=radial==150?974:590;
  if(stage)stage->store(2);
  GridResults check=grid.Integrate(origin,radial,angular,false,cancel,lmax,degeneracy_tol);
  if(check.cancelled){report.error="CANCELLED_BY_USER: the independent grid check did not finish.";return false;}
  if(clusters&&clusters->enabled){ // proton density clumps, with the same mesh-vs-half-mesh check as the other observables
    ClusterResult a,b;
    if(!ProtonClusters::Analyze(qm,origin,clusters->mesh,clusters->fractions,a,cancel)){
      if(a.error=="cancelled"){report.error="CANCELLED_BY_USER: the proton cluster analysis did not finish.";return false;}
      cout<<"ANGULAR CLUSTERS: skipped ("<<a.error<<")"<<endl;
    } else if(ProtonClusters::Analyze(qm,origin,clusters->mesh/2,clusters->fractions,b,cancel)){
      ProtonClusters::Observables(a,primary.value,primary.unit);
      ProtonClusters::Observables(b,check.value,check.unit);
      ostringstream text;ProtonClusters::Report(a,text);report.cluster_report=text.str();
      ResultTable t(qm,"angular_clusters");t<<report.cluster_report;
      cout<<"ANGULAR CLUSTERS: "<<a.status<<" clusters="<<(a.main>=0?a.sweep[a.main].clusters.size():0)<<" protons="<<a.nprotons<<endl;
    } else if(b.error=="cancelled"){report.error="CANCELLED_BY_USER: the proton cluster check did not finish.";return false;}
    else cout<<"ANGULAR CLUSTERS: the half-step mesh failed ("<<b.error<<"); no cluster result is certified."<<endl;
  }
  qm->results.settings["static_origin_atom"]=to_string(origin+1);
  qm->results.settings["static_angular_lmax"]=to_string(lmax);
  { ostringstream t;t<<setprecision(17)<<degeneracy_tol;qm->results.settings["static_degeneracy_tol"]=t.str(); }
  report.orbitals=primary.orbitals;
  qm->results.settings["static_angular_method"]="analytic first GTO derivatives; numerical quadrature; not a Laplace/Boys implementation";
  ResultTable table(qm,"static_analysis");
  table<<setprecision(17)<<"term,value,threshold,status,unit,grid_error,origin_atom\n";
  for(auto entry:primary.value){
    StaticObservable v;v.name=entry.first;v.value=entry.second;v.error=fabs(v.value-check.value[entry.first]);v.unit=primary.unit[entry.first];
    double tol=primary.tol.count(entry.first)?max(tolerance,primary.tol[entry.first]):tolerance; // cluster keys: distance in bohr (ANGULAR_CLUSTER_TOL), basin charge 0.05, angle 0.5 deg, counts exact
    if(clusters&&entry.first.compare(0,16,"PROTON_CLUSTERS.")==0){
      const string& k=entry.first;
      tol=k.find("distance")!=string::npos?clusters->tolerance:k.find("basin_charge")!=string::npos?0.05:k.find("angle_")!=string::npos?0.5:1e-9;
    }
    v.tol=tol;
    bool ok=isfinite(v.value)&&isfinite(v.error)&&v.error<=tol;
    if(v.name.find("partition_residual")!=string::npos||v.name.find("radial_norm_residual")!=string::npos)ok=ok&&v.value<=tolerance;
    if(v.name.find("T_angular")!=string::npos||v.name.find("T_radial")!=string::npos||v.name.find("L_total_squared")!=string::npos||v.name.find("beyond_lmax")!=string::npos)ok=ok&&v.value>=-tolerance;
    v.status=ok?"GRID_CHECK_PASSED":"GRID_NOT_CONVERGED";
    table<<v.name<<','<<v.value<<','<<tol<<','<<v.status<<','<<v.unit<<','<<v.error<<','<<origin+1<<'\n';report.values.push_back(v);
  }
  for(StaticOrbitalRow& r:report.orbitals)for(const StaticObservable& v:report.values)
    if(v.name.compare(0,r.base.size()+1,r.base+"_")==0){r.error=max(r.error,v.error);if(v.status!="GRID_CHECK_PASSED")r.bad=true;}
  report.radial_report="species,r_bohr,rho_bohr-3,rho_alpha_bohr-3,rho_beta_bohr-3,radial_distribution_bohr-1\n"+primary.radial;
  { ResultTable t(qm,"angular_radial");t<<report.radial_report; }
  ResultTable timer(qm,"static_timing");timer<<"section,wall_seconds\nSTATIC_ANALYSIS,"<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<'\n';
  return true;
}

