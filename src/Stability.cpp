// estabilidad del scf: hessiano orbital por diferencia del gradiente (PLAN_HESSIANO.md)
#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <iomanip>
#include <vector>
#include <lapacke.h>

#include <Global.h>
#include <Matrix.h>
#include <Basis.h>
#include <QM.h>
#include <SCF.h>
#include <Species.h>
#include <System.h>
#include <RunArchive.h>
#include <MulticomponentDIIS.h>

using namespace std;

namespace
{
// un juego de orbitales: un espin, o los dos en ROKS
struct Block
{
  Species* sp;
  vector<int> spins;            // espines que usan estos orbitales
  vector<double> w,n[2];        // peso y ocupaciones por espin
  vector< pair<int,int> > pair_;   // (i,a): rotaciones que cambian alguna densidad
  vector<double> c0;            // c0[mu+n*p]
};

// c = c0 (I + tK), reortonormalizado con (c^T S c)^-1/2
void Rotate(const Block& b,const double* x,double t)
{
  const int n=b.sp->basis->nco,m=b.n[0].size();
  if (b.pair_.empty()) return;
  vector<double> c(size_t(n)*m),sc(size_t(n)*m,0.0),ov(size_t(m)*m,0.0),w(m),h(size_t(m)*m,0.0);
  c.assign(b.c0.begin(),b.c0.begin()+size_t(n)*m);
  for (size_t k=0;k<b.pair_.size();k++)
  {
    const int i=b.pair_[k].first,a=b.pair_[k].second;
    for (int u=0;u<n;u++)
    {
      c[u+size_t(n)*i]+=t*x[k]*b.c0[u+size_t(n)*a];
      c[u+size_t(n)*a]-=t*x[k]*b.c0[u+size_t(n)*i];
    }
  }
  for (int p=0;p<m;p++) for (int u=0;u<n;u++) for (int v=0;v<n;v++) sc[u+size_t(n)*p]+=(*b.sp->S)(u,v)*c[v+size_t(n)*p];
  for (int p=0;p<m;p++) for (int q=0;q<m;q++) for (int u=0;u<n;u++) ov[p+size_t(m)*q]+=c[u+size_t(n)*p]*sc[u+size_t(n)*q];
  LAPACKE_dsyev(LAPACK_COL_MAJOR,'V','U',m,&ov[0],m,&w[0]);
  for (int p=0;p<m;p++) for (int q=0;q<m;q++) for (int k=0;k<m;k++) h[p+size_t(m)*q]+=ov[p+size_t(m)*k]*ov[q+size_t(m)*k]/sqrt(w[k]);
  for (int p=0;p<m;p++) for (int u=0;u<n;u++)
  {
    double v=0.0;
    for (int q=0;q<m;q++) v+=c[u+size_t(n)*q]*h[q+size_t(m)*p];
    for (int spin:b.spins) b.sp->C[spin]->SetValue(u,p,v);
  }
}
vector<Block> MakeBlocks(System* sys)
{
  vector<Block> blocks;
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species* sp=sys->species[is];
    const bool roks=sp->IsROKS() && sp->nspin>1;
    for (int s=0;s<(roks ? 1 : sp->ActiveSpinBlocks());s++)
    {
      Block b; b.sp=sp;
      b.spins=roks ? vector<int>{ALPHA,BETA} : vector<int>{s};
      const int n=sp->basis->nco,m=sp->nmo[s];
      for (size_t k=0;k<b.spins.size();k++)
      {
        const int spin=b.spins[k];
        b.w.push_back(roks ? 1.0 : sp->SpinWeight(spin));
        for (int p=0;p<m;p++) b.n[k].push_back(sp->oo[spin][p]>0.5 ? 1.0 : 0.0);
      }
      // de mayor a menor ocupacion: cerrado-abierto, cerrado-virtual, abierto-virtual
      auto level=[&](int p){ return b.n[0][p]+(roks ? b.n[1][p] : 0.0); };
      for (int i=0;i<m;i++) for (int a=0;a<m;a++) if (level(i)>level(a)+0.5) b.pair_.push_back(make_pair(i,a));
      b.c0.resize(size_t(n)*n);
      for (int u=0;u<n;u++) for (int p=0;p<n;p++) b.c0[u+size_t(n)*p]=(*sp->C[s])(u,p);
      blocks.push_back(b);
    }
  }
  return blocks;
}

int Variables(const vector<Block>& blocks)
{ int n=0; for (const Block& b:blocks) n+=b.pair_.size(); return n; }

void RotateAll(vector<Block>& blocks,const vector<double>& x,double t)
{
  size_t k=0;
  for (Block& b:blocks) { Rotate(b,x.data()+k,t); k+=b.pair_.size(); }
}

// g_ai = suma_espin 2 w (n_i-n_a) C_a^T F C_i; diag, si se pide, lo mismo con F_aa-F_ii
void Gradient(const vector<Block>& blocks,vector<double>& g,vector<double>* diag)
{
  size_t base=0;
  for (const Block& b:blocks)
  {
    const int n=b.sp->basis->nco,m=b.n[0].size();
    for (size_t k=0;k<b.pair_.size();k++) { g[base+k]=0.0; if (diag) (*diag)[base+k]=0.0; }
    for (size_t j=0;j<b.spins.size();j++)
    {
      const int spin=b.spins[j];
      vector<double> c(size_t(n)*m),fc(size_t(n)*m,0.0);
      for (int p=0;p<m;p++) for (int u=0;u<n;u++) c[u+size_t(n)*p]=(*b.sp->C[spin])(u,p);
      for (int p=0;p<m;p++) for (int u=0;u<n;u++) for (int v=0;v<n;v++) fc[u+size_t(n)*p]+=(*b.sp->F[spin])(u,v)*c[v+size_t(n)*p];
      auto f=[&](int p,int q){ double r=0.0; for (int u=0;u<n;u++) r+=c[u+size_t(n)*p]*fc[u+size_t(n)*q]; return r; };
      for (size_t k=0;k<b.pair_.size();k++)
      {
        const int i=b.pair_[k].first,a=b.pair_[k].second;
        const double w=2.0*b.w[j]*(b.n[j][i]-b.n[j][a]);
        if (w==0.0) continue;
        g[base+k]+=w*f(a,i);
        if (diag) (*diag)[base+k]+=w*(f(a,a)-f(i,i));
      }
    }
    base+=b.pair_.size();
  }
}

double Dot(const vector<double>& a,const vector<double>& b)
{ double r=0.0; for (size_t k=0;k<a.size();k++) r+=a[k]*b[k]; return r; }
}

// estado del cuasi newton orbital
struct OrbitalQN
{
  bool on=false;                  // desde el primer paso ya no se diagonaliza
  vector<double> B;               // hessiano aproximado, n x n
  vector<double> g,x;             // gradiente y paso anteriores
  vector< vector<double> > c;     // orbitales de los que salio el paso
  vector< vector<double> > V,W;   // hessiano exacto del ultimo davidson: W = H V
  double energy=0.0,trust=0.5;
};

void SCF::ResetOrbitalQN() { orbital_qn.reset(); }
bool SCF::QuasiNewtonActive() const { return stability==2 && orbital_qn && orbital_qn->on; }

// B <- B + correccion para que B V = W con V ortonormal (bloques), y secante msp entre pasos
void SCF::OrbitalStep()
{
  vector<Block> blocks=MakeBlocks(sys);
  const int n=Variables(blocks);
  if (!n) return;
  if (!orbital_qn) orbital_qn.reset(new OrbitalQN);
  OrbitalQN& q=*orbital_qn;
  vector<double> g(n),d(n);
  Gradient(blocks,g,&d);
  if ((int)q.B.size()!=n*n)
  {
    q.B.assign(size_t(n)*n,0.0);
    for (int k=0;k<n;k++) q.B[k+size_t(n)*k]=fabs(d[k])<0.2 ? 0.2 : d[k];
    q.x.clear();
  }
  bool rejected=false;
  if (q.on && (int)q.x.size()==n && energy>q.energy+1.0e-9 && (q.trust>1.0e-3 || energy>q.energy+1.0e-6))
  {
    // subio: vuelve a los orbitales anteriores con medio paso
    for (size_t i=0;i<blocks.size();i++) blocks[i].c0=q.c[i];
    for (double& v:q.x) v*=0.5;
    q.trust*=0.5;
    RotateAll(blocks,q.x,1.0);
    rejected=true;
  }
  else
  {
    if (q.on && (int)q.x.size()==n)
    {
      vector<double> r(n),bs(n,0.0);
      for (int k=0;k<n;k++) for (int l=0;l<n;l++) bs[k]+=q.B[k+size_t(n)*l]*q.x[l];
      for (int k=0;k<n;k++) r[k]=g[k]-q.g[k]-bs[k];
      const double ss=Dot(q.x,q.x),rr=Dot(r,r),rs=Dot(r,q.x);
      if (ss>1.0e-16 && rr>1.0e-20)
      {
        const double phi=rs*rs/(rr*ss);
        for (int k=0;k<n;k++) for (int l=0;l<n;l++)
          q.B[k+size_t(n)*l]+=(fabs(rs)>1.0e-14 ? phi*r[k]*r[l]/rs : 0.0)
            +(1.0-phi)*((r[k]*q.x[l]+q.x[k]*r[l])/ss-rs*q.x[k]*q.x[l]/(ss*ss));
      }
      q.trust=min(0.5,q.trust*1.5);
    }
    if (!q.V.empty() && (int)q.V[0].size()==n)   // curvatura exacta de este ciclo
    {
      const int m=q.V.size();
      vector< vector<double> > R=q.W;
      for (int j=0;j<m;j++) for (int k=0;k<n;k++) for (int l=0;l<n;l++) R[j][k]-=q.B[k+size_t(n)*l]*q.V[j][l];
      vector<double> vr(size_t(m)*m);
      for (int i=0;i<m;i++) for (int j=0;j<m;j++) vr[i+size_t(m)*j]=0.5*(Dot(q.V[i],R[j])+Dot(q.V[j],R[i]));
      for (int k=0;k<n;k++) for (int l=0;l<n;l++)
      {
        double add=0.0;
        for (int j=0;j<m;j++)
        {
          add+=R[j][k]*q.V[j][l]+q.V[j][k]*R[j][l];
          for (int i=0;i<m;i++) add-=q.V[i][k]*vr[i+size_t(m)*j]*q.V[j][l];
        }
        q.B[k+size_t(n)*l]+=add;
      }
      q.V.clear(); q.W.clear();
    }
    // paso de hessiano aumentado: newton que baja aunque haya curvatura negativa
    const int n1=n+1;
    vector<double> ah(size_t(n1)*n1,0.0),w(n1);
    for (int k=0;k<n;k++)
    {
      ah[k+1]=ah[size_t(n1)*(k+1)]=g[k];
      for (int l=0;l<n;l++) ah[k+1+size_t(n1)*(l+1)]=q.B[k+size_t(n)*l];
    }
    LAPACKE_dsyev(LAPACK_COL_MAJOR,'V','U',n1,ah.data(),n1,w.data());
    q.x.assign(n,0.0);
    if (fabs(ah[0])>1.0e-3) for (int k=0;k<n;k++) q.x[k]=ah[k+1]/ah[0];
    else for (int k=0;k<n;k++) q.x[k]=q.trust*ah[k+1];       // gradiente nulo en punto silla
    const double norm=sqrt(Dot(q.x,q.x));
    if (norm>q.trust) for (double& v:q.x) v*=q.trust/norm;
    q.g=g; q.energy=energy;
    q.c.clear(); for (const Block& b:blocks) q.c.push_back(b.c0);
    RotateAll(blocks,q.x,1.0);
  }
  q.on=true;
  cout << "SCF QN: cycle=" << cycle << " gradient=" << sqrt(Dot(g,g)) << " step=" << sqrt(Dot(q.x,q.x))
       << " trust=" << q.trust << (rejected ? " rejected" : "") << endl;
  ResultTable table(qm,"scf_qn",ios_base::app);
  table << cycle << ',' << sqrt(Dot(g,g)) << ',' << sqrt(Dot(q.x,q.x)) << ',' << q.trust << ',' << (rejected ? "rejected" : "accepted") << "\n";
}

// orbitales canonicos sin mezclar ocupaciones: no cambia ninguna densidad
void SCF::Canonicalize()
{
  vector<Block> blocks=MakeBlocks(sys);
  for (Block& b:blocks)
  {
    Species* sp=b.sp;
    const int s=b.spins[0],n=sp->basis->nco,m=b.n[0].size();
    auto level=[&](int p){ return int(b.n[0][p]+(b.spins.size()>1 ? b.n[1][p] : 0.0)); };
    for (int cls=0;cls<=2;cls++)
    {
      vector<int> id; for (int p=0;p<m;p++) if (level(p)==cls) id.push_back(p);
      const int k=id.size();
      if (!k) continue;
      vector<double> fc(size_t(n)*k,0.0),h(size_t(k)*k,0.0),e(k);
      for (int p=0;p<k;p++) for (int u=0;u<n;u++) for (int v=0;v<n;v++) fc[u+size_t(n)*p]+=(*sp->F[s])(u,v)*b.c0[v+size_t(n)*id[p]];
      for (int p=0;p<k;p++) for (int q=0;q<k;q++) for (int u=0;u<n;u++) h[p+size_t(k)*q]+=b.c0[u+size_t(n)*id[p]]*fc[u+size_t(n)*q];
      LAPACKE_dsyev(LAPACK_COL_MAJOR,'V','U',k,h.data(),k,e.data());
      for (int p=0;p<k;p++)
      {
        for (int u=0;u<n;u++)
        {
          double v=0.0;
          for (int q=0;q<k;q++) v+=b.c0[u+size_t(n)*id[q]]*h[q+size_t(k)*p];
          for (int spin:b.spins) sp->C[spin]->SetValue(u,id[p],v);
        }
        for (int spin:b.spins) sp->moe[spin][id[p]]=e[p];
      }
    }
    sp->UnshiftROKS();
  }
  for (size_t is=0;is<sys->species.size();is++) sys->species[is]->SynchronizeRestrictedSpin();
}

bool SCF::HessianAvailable(const char** why) const
{
  *why=0;
  if (rt || qm->pbc) *why="not available for RT or periodic runs";
  else if (const_cast<SCF*>(this)->MerminEnabled() || Fractional()) *why="fractional occupations";
  else for (size_t is=0;is<sys->species.size();is++)
    if (sys->species[is]->frac[ALPHA]>0.0 || sys->species[is]->frac[BETA]>0.0) *why="fractional occupations";
  return !*why;
}

void SCF::CheckStability()
{
  const char* why=0;
  if (!Converged()) why="SCF not converged";
  else HessianAvailable(&why);
  if (why) { cout << "SCF STABILITY: NOT_RUN (" << why << ")" << endl; return; }
  HessianAnalysis(true);
}

// menores autovalores (davidson) en los orbitales actuales; true si hay bajada
bool SCF::HessianAnalysis(bool final)
{
  vector<Block> blocks=MakeBlocks(sys);
  vector<Matrix> keep;          // C, P, F por bloque, para dejar todo como estaba
  const int nvar=Variables(blocks);
  for (Block& b:blocks) for (int spin:b.spins) { keep.push_back(*b.sp->C[spin]); keep.push_back(*b.sp->P[spin]); keep.push_back(*b.sp->F[spin]); }
  if (!nvar) { stability_status="STABLE"; stability_lowest=0.0; cout << "SCF STABILITY: STABLE (no orbital rotations)" << endl; return false; }

  auto build=[&](const vector<double>& x,double t)
  {
    RotateAll(blocks,x,t);
    for (size_t is=0;is<sys->species.size();is++) sys->species[is]->NewDensity(1.0);
    BuildFock();
  };
  const vector<double> zero(nvar,0.0);
  vector<double> g(nvar),d(nvar),gp(nvar),gm(nvar);
  build(zero,0.0);
  const double e0=Energy();
  Gradient(blocks,g,&d);
  const double gnorm=sqrt(Dot(g,g));

  // davidson: V ortonormal, W = H V
  const double h=1.0e-4;
  vector< vector<double> > V,W;
  auto add=[&](vector<double> v)
  {
    const double before=sqrt(Dot(v,v));
    if (before<1.0e-12) return false;
    for (int pass=0;pass<2;pass++)
      for (size_t j=0;j<V.size();j++) { const double o=Dot(v,V[j]); for (int k=0;k<nvar;k++) v[k]-=o*V[j][k]; }
    const double norm=sqrt(Dot(v,v));
    if (norm<1.0e-7*before) return false;
    for (int k=0;k<nvar;k++) v[k]/=norm;
    vector<double> hv(nvar);
    build(v,h);  Gradient(blocks,gp,0);
    build(v,-h); Gradient(blocks,gm,0);
    for (int k=0;k<nvar;k++) hv[k]=(gp[k]-gm[k])/(2.0*h);
    V.push_back(v); W.push_back(hv);
    return true;
  };
  add(g);
  vector<int> order(nvar); for (int k=0;k<nvar;k++) order[k]=k;
  sort(order.begin(),order.end(),[&](int a,int b){ return d[a]<d[b]; });
  for (int j=0;j<min(nvar,4);j++) { vector<double> u(nvar,0.0); u[order[j]]=1.0; add(u); }
  { vector<double> u(nvar); for (int k=0;k<nvar;k++) u[k]=sin(12.9898*(k+1))/(1.0+fabs(d[k])); add(u); }   // rompe simetrias

  const int nroot=min(nvar,3);
  vector<double> sub,eig;
  auto solve=[&]()
  {
    const int m=V.size();
    sub.assign(size_t(m)*m,0.0); eig.assign(m,0.0);
    for (int i=0;i<m;i++) for (int j=0;j<m;j++) sub[i+size_t(m)*j]=0.5*(Dot(V[i],W[j])+Dot(V[j],W[i]));
    LAPACKE_dsyev(LAPACK_COL_MAJOR,'V','U',m,sub.data(),m,eig.data());
  };
  bool done=false;
  while (!done && !V.empty())
  {
    solve();
    const int m=V.size();
    done=true;
    for (int r=0;r<min(nroot,m) && (int)V.size()<min(nvar,120);r++)
    {
      vector<double> res(nvar,0.0);
      for (int j=0;j<m;j++) for (int k=0;k<nvar;k++) res[k]+=sub[j+size_t(m)*r]*(W[j][k]-eig[r]*V[j][k]);
      if (sqrt(Dot(res,res))<(r ? 1.0e-2 : 1.0e-3)) continue;
      for (int k=0;k<nvar;k++) { double den=d[k]-eig[r]; if (fabs(den)<0.1) den=den<0.0 ? -0.1 : 0.1; res[k]/=den; }
      if (add(res)) done=false;
    }
  }
  solve();
  const int m=V.size();
  int negative=0; for (int r=0;r<min(nroot,m);r++) if (eig[r]<-1.0e-5) negative++;
  vector<double> mode(nvar,0.0);
  for (int j=0;j<m;j++) for (int k=0;k<nvar;k++) mode[k]+=sub[j]*V[j][k];
  double left=0.0;   // residuo del menor autovalor: estable solo si davidson llego
  for (int k=0;k<nvar;k++) { double r=0.0; for (int j=0;j<m;j++) r+=sub[j]*W[j][k]; r-=eig[0]*mode[k]; left+=r*r; }
  stability_status=negative ? "UNSTABLE" : (m<nvar && sqrt(left)>1.0e-2) ? "INCONCLUSIVE" : "STABLE";
  stability_lowest=eig[0];

  // en que especie y espin vive el modo, y su rotacion dominante
  ostringstream who,main_rotation;
  { size_t k=0; double best=-1.0;
    for (Block& b:blocks)
    {
      double part=0.0;
      const string name=string(SpeciesLabel(b.sp->type))+(b.spins.size()>1 ? "/roks" : b.spins[0] ? "/beta" : "/alpha");
      for (const pair<int,int>& q:b.pair_)
      {
        part+=mode[k]*mode[k];
        if (fabs(mode[k])>best) { best=fabs(mode[k]); main_rotation.str(""); main_rotation << name << ' ' << q.first+1 << "->" << q.second+1; }
        k++;
      }
      if (part>0.005) who << (who.str().empty() ? "" : " ") << name << ':' << fixed << setprecision(2) << part;
    }
  }

  // verificacion independiente del autovalor con la energia
  double second=0.0;
  if (final)
  {
    const double t=1.0e-2;
    build(mode,t);  const double ep=Energy();
    build(mode,-t); const double em=Energy();
    second=(ep-2.0*e0+em)/(t*t);
  }

  {
    size_t k=0;
    for (Block& b:blocks) for (int spin:b.spins) { b.sp->C[spin]->Copy(&keep[k]); b.sp->P[spin]->Copy(&keep[k+1]); k+=3; }
    for (size_t is=0;is<sys->species.size();is++) sys->species[is]->SynchronizeRestrictedSpin();
    BuildFock();
    k=0;
    for (Block& b:blocks) for (int spin:b.spins) { b.sp->F[spin]->Copy(&keep[k+2]); k+=3; }
    for (size_t is=0;is<sys->species.size();is++) sys->species[is]->SynchronizeRestrictedSpin();
  }
  if (stability==2)
  {
    if (!orbital_qn) orbital_qn.reset(new OrbitalQN);
    orbital_qn->V=V; orbital_qn->W=W;
  }

  ostringstream values;
  for (int r=0;r<min(nroot,m);r++) values << (r ? "," : "") << setprecision(6) << eig[r];
  cout << "SCF STABILITY: " << stability_status << " lowest=" << eig[0];
  if (final) cout << " energy_second_difference=" << second;
  cout << " cycle=" << cycle << " eigenvalues=" << values.str() << " negative=" << negative
       << " gradient=" << gnorm << " mode=[" << who.str() << "] main=[" << main_rotation.str() << "]"
       << " products=" << m << "/" << nvar;
  cout << endl;
  ResultTable table(qm,"scf_stability",ios_base::app);
  table << cycle << ',' << setprecision(12) << e0 << ',' << gnorm << ',' << negative << ',' << eig[0] << ",\""
        << values.str() << "\",\"" << who.str() << "\",\"" << main_rotation.str() << "\",";
  if (final) table << second;
  table << "\n";
  return negative>0;
}
