/*
This file is part of Agave software.

    Agave is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, version 3 of the License.

    Agave is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Agave.  If not, see <http://www.gnu.org/licenses/>.

Cite as follows:
 
R. Flores-Moreno, Agave 2, Guadalajara Jal. (2026)
*/
#include <math.h>
#include <string.h>

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>

#include <lapacke.h>

#include <ADFT.h>
#include <ADPT.h>
#include <CFunctional.h>
#include <PII.h>
#include <SCF.h>
#include <XFunctional.h>

#include <Array.h>
#include <Basis.h>
#include <Becke.h>
#include <Global.h>
#include <LOI.h>
#include <LOLOI.h>
#include <Matrix.h>
#include <Math.h>
#include <QM.h>
#include <Set.h>
#include <Shell.h>
#include <Species.h>
#include <SQC.h>
#include <SQEO.h>
#include <Structure.h>
#include <System.h>
#include <TDDFT.h>

using namespace std;

TDDFT::TDDFT(QM* iqm)
{
  qm = iqm;
  sys = qm->sys;
}

namespace
{
typedef vector<double> Vec;

double Dot(const double *a,const double *b,size_t n)
{
  return inner_product(a,a+n,b,0.0);
}

// casida: (d^2 + 4 d^1/2 b^t m b d^1/2); tda: d + 2 b^t m b
struct Response
{
  int nx,nov;        // auxiliares y pares i->a
  bool tda;
  Vec b,m,delta;     // b[k*nov+ia]=(k|ia)

  void Apply(const Vec &v,Vec &w) const
  {
    Vec s(nov),t(nx),u(nx,0.0);
    for (int p=0;p<nov;p++) s[p]=tda ? v[p] : sqrt(delta[p])*v[p];
    for (int k=0;k<nx;k++) t[k]=Dot(&b[size_t(k)*nov],&s[0],nov);
    for (int k=0;k<nx;k++) u[k]=Dot(&m[size_t(k)*nx],&t[0],nx);
    w.assign(nov,0.0);
    for (int k=0;k<nx;k++)
      for (int p=0;p<nov;p++) w[p]+=b[size_t(k)*nov+p]*u[k];
    for (int p=0;p<nov;p++)
      w[p]=tda ? delta[p]*v[p]+2.0*w[p] : delta[p]*delta[p]*v[p]+4.0*sqrt(delta[p])*w[p];
  }

  Vec Diagonal(void) const
  {
    Vec d(nov),c(nx);
    for (int p=0;p<nov;p++)
    {
      for (int k=0;k<nx;k++) c[k]=b[size_t(k)*nov+p];
      double s=0.0;
      for (int k=0;k<nx;k++) s+=c[k]*Dot(&m[size_t(k)*nx],&c[0],nx);
      d[p]=tda ? delta[p]+2.0*s : delta[p]*delta[p]+4.0*delta[p]*s;
    }
    return d;
  }
};

// valores y vectores (en columnas, por filas) de una simetrica n x n
bool Eigen(Vec &a,int n,Vec &w)
{
  w.assign(n,0.0);
  return LAPACKE_dsyev(LAPACK_ROW_MAJOR,'V','U',n,&a[0],n,&w[0])==0;
}

// gram-schmidt doble; false si v ya esta en el subespacio
bool Expand(vector<Vec> &V,Vec v)
{
  const size_t n=v.size();
  double norm=sqrt(Dot(&v[0],&v[0],n));
  if (!(norm>0.0)) return false;
  for (double &x:v) x/=norm;
  for (int pass=0;pass<2;pass++)
    for (const Vec &q:V)
    {
      const double s=Dot(&q[0],&v[0],n);
      for (size_t i=0;i<n;i++) v[i]-=s*q[i];
    }
  norm=sqrt(Dot(&v[0],&v[0],n));
  if (norm<1.0e-7) return false;
  for (double &x:v) x/=norm;
  V.push_back(v);
  return true;
}

struct Roots
{
  Vec value,residual;
  vector<Vec> vector_;
  int iterations=0,subspace=0;
};

bool Davidson(const Response &op,int nroots,const TDOptions &opt,Roots &out)
{
  const int max_iter=opt.max_iter;
  const double tol=opt.tolerance;
  const int n=op.nov;
  const int block=min(n,nroots+4),limit=min(n,max(8*block,40));
  const Vec diag=op.Diagonal();
  vector<int> order(n);
  iota(order.begin(),order.end(),0);
  stable_sort(order.begin(),order.end(),[&](int i,int j){ return diag[i]<diag[j]; });

  vector<Vec> V,AV;
  unsigned seed=12345;
  // el ruido rompe la simetria: sin el, el precondicionador no sale de su irrep
  auto noise=[&](){ seed=seed*1103515245u+12345u; return ((seed>>16)&0x7fff)/32767.0-0.5; };
  for (int i=0;i<min(n,2*block);i++)
  {
    Vec v(n);
    for (double &x:v) x=1.0e-2*noise();
    v[order[i]]+=1.0;
    Expand(V,v);
  }
  for (out.iterations=1;out.iterations<=max_iter;out.iterations++)
  {
    while (AV.size()<V.size()) { Vec w; op.Apply(V[AV.size()],w); AV.push_back(w); }
    const int m=V.size();
    Vec h(size_t(m)*m),theta;
    for (int i=0;i<m;i++)
      for (int j=0;j<m;j++)
        h[size_t(i)*m+j]=0.5*(Dot(&V[i][0],&AV[j][0],n)+Dot(&V[j][0],&AV[i][0],n));
    if (!Eigen(h,m,theta)) return false;
    const int nb=min(block,m);
    vector<Vec> x(nb,Vec(n,0.0)),ax(nb,Vec(n,0.0)),r(nb);
    out.value.assign(nroots,0.0); out.residual.assign(nroots,0.0);
    double worst=0.0;
    for (int k=0;k<nb;k++)
    {
      for (int i=0;i<m;i++)
      {
        const double c=h[size_t(i)*m+k];
        for (int p=0;p<n;p++) { x[k][p]+=c*V[i][p]; ax[k][p]+=c*AV[i][p]; }
      }
      r[k]=ax[k];
      for (int p=0;p<n;p++) r[k][p]-=theta[k]*x[k][p];
      if (k>=nroots) continue;
      out.value[k]=theta[k];
      out.residual[k]=sqrt(Dot(&r[k][0],&r[k][0],n));
      worst=max(worst,out.residual[k]);
    }
    out.subspace=m;
    out.vector_.assign(x.begin(),x.begin()+nroots);
    cout << "TDDFT DAVIDSON iteration " << out.iterations << " subspace " << m
         << " max residual " << scientific << setprecision(3) << worst << endl;
    const int done=count_if(out.residual.begin(),out.residual.end(),[&](double r){ return r<tol; });
    if (opt.progress && !opt.progress(out.iterations,m,done,worst)) return true;
    if (worst<tol || out.iterations==max_iter) return true;
    if (m+nb>limit && m<n)   // colapso al bloque de ritz
    {
      V.clear(); AV.clear();
      for (int k=0;k<nb;k++) Expand(V,x[k]);
    }
    bool grown=false;
    for (int k=0;k<nb;k++)
    {
      if (sqrt(Dot(&r[k][0],&r[k][0],n))<0.3*tol) continue;
      Vec t(n);
      for (int p=0;p<n;p++)
      {
        double den=theta[k]-diag[p];
        if (fabs(den)<1.0e-4) den=den<0.0 ? -1.0e-4 : 1.0e-4;
        t[p]=r[k][p]/den;
      }
      if ((int)V.size()<n) grown=Expand(V,t) || grown;
    }
    if (!grown) return true;
  }
  out.iterations=max_iter;
  return true;
}

string Label(int i,int homo,int a)
{
  const int h=homo-i,l=a-homo-1;
  return string("HOMO")+(h ? "-"+to_string(h) : "")+">LUMO"+(l ? "+"+to_string(l) : "");
}

const double EV=27.211386245988,EVNM=1239.841984,GAMMA_EV=0.20;
}

string TDDFT::Refusal() const
{
  ADFT *adft=qm->adft;
  Species *sp=sys->species.empty() ? 0 : sys->species[0];
  if (!qm->setup || !qm->scf || !sp || !qm->scf->Converged()) return "stationary reference is not certified.";
  if (!adft) return "TD-DFT needs an ADFT reference (no Hartree-Fock).";
  if (sys->species.size()!=1 || sp->type!=ELECTRON)
    return "only electrons; quantum protons and positrons are not supported.";
  if (qm->scf->MerminEnabled() || qm->scf->Fractional() || sp->frac[ALPHA]>0.0 || sp->frac[BETA]>0.0)
    return "integer occupations only; Mermin and fractional occupations are not supported.";
  if (sp->IsROKS() || !sp->IsRestrictedSpin() || sp->npart[ALPHA]!=sp->npart[BETA] || sp->npart[ALPHA]<1)
    return "closed shell only, with a restricted reference (REFERENCE R).";
  if (strncasecmp(adft->xfunctional[ELECTRON]->name,"dirac",5)!=0 ||
      (strncasecmp(adft->cfunctional[ELECTRON][ELECTRON]->name,"vwn",3)!=0 &&
       strncasecmp(adft->cfunctional[ELECTRON][ELECTRON]->name,"none",4)!=0))
    return "the kernel is LDA only (Dirac exchange, VWN or no correlation).";
  const int no=sp->npart[ALPHA];
  if (sp->nmo[ALPHA]-no<1) return "there are no virtual orbitals.";
  if (!(sp->moe[ALPHA][no]>*max_element(sp->moe[ALPHA],sp->moe[ALPHA]+no)))
    return "the reference is not aufbau (a virtual lies below an occupied orbital).";
  return string();
}

bool TDDFT::Run(const TDOptions &opt,const char *base)
{
  const string stem(base);
  for (const char *f:{"_tddft_states.csv","_tddft_spectrum.csv","_tddft_method.txt"})
  {
    remove((stem+f).c_str());
    qm->results.settings.erase(string("tddft")+f);
  }

  string why=Refusal();
  if (why.empty() && (opt.nstates<1 || opt.max_iter<1 || !(opt.tolerance>0.0)))
    why="TD_NSTATES, TD_MAX_ITER and TD_TOLERANCE must be positive.";
  if (!why.empty()) { cout << "TDDFT: NOT STARTED: " << why << endl; return false; }
  ADFT *adft=qm->adft;
  Species *sp=sys->species[0];
  const int no=sp->npart[ALPHA],nmo=sp->nmo[ALPHA],nv=nmo-no;
  sp->excited=ExcitedStates();

  Response op;
  op.tda=opt.tda;
  op.nov=no*nv;
  op.nx=sys->auxis_unique->nco;
  const int nx=op.nx,nov=op.nov,nbas=sp->basis->nco;
  Matrix &C=*sp->C[ALPHA];
  op.delta.resize(nov);
  for (int i=0;i<no;i++)
    for (int a=0;a<nv;a++) op.delta[i*nv+a]=sp->moe[ALPHA][no+a]-sp->moe[ALPHA][i];

  op.b.assign(size_t(nx)*nov,0.0);
  {
    PII pii(sys);
    Matrix eris(nx,nbas);
    for (int i=0;i<no;i++)
    {
      pii.EvaluateMOERI3(i,sp->basis,sys->auxis_unique,&C,eris);
      for (int k=0;k<nx;k++)
        for (int a=0;a<nv;a++) op.b[size_t(k)*nov+i*nv+a]=eris(k,no+a);
    }
  }

  // nucleo: f_s=(f_aa+f_ab)/2 con coulomb; f_t=(f_aa-f_ab)/2 sin el
  Matrix faa(nx,nx),fab(nx,nx);
  sp->SetRestrictedSpin(false);   // el nucleo cruzado necesita los dos bloques
  adft->KernelMatrix(&faa,0,0,ALPHA,ALPHA);
  adft->KernelMatrix(&fab,0,0,ALPHA,BETA);
  sp->SetRestrictedSpin(true);
  if (opt.triplet) fab.Scale(-1.0);
  faa.Add(&fab);
  faa.Scale(0.5);
  Matrix gf(nx,nx),gfg(nx,nx);
  sys->GI->Multiply(&faa,&gf,false);
  gf.Multiply(sys->GI,&gfg,false);
  op.m.assign(size_t(nx)*nx,0.0);
  for (int k=0;k<nx;k++)
    for (int l=0;l<nx;l++)
      op.m[size_t(k)*nx+l]=0.5*(gfg(k,l)+gfg(l,k))+(opt.triplet ? 0.0 : (*sys->GI)(k,l));

  const int nroots=min(opt.nstates,nov);
  cout << "TDDFT: " << (opt.tda ? "TDA" : "CASIDA") << " " << (opt.triplet ? "SINGLET->TRIPLET" : "SINGLET")
       << ", " << nroots << " of " << nov << " pairs, auxiliary functions " << nx
       << ", kernel_rho_min " << sys->adpt_kernel_rho_min << endl;
  if (opt.nstates>nov) cout << "TDDFT WARNING: only " << nov << " pairs exist; computing all of them." << endl;

  if (getenv("AGAVE_TDDFT_DENSE"))   // gancho de prueba: la misma matriz, densa
  {
    Vec h(size_t(nov)*nov),e,v(nov,0.0),w;
    for (int j=0;j<nov;j++)
    {
      v[j]=1.0; op.Apply(v,w); v[j]=0.0;
      for (int i=0;i<nov;i++) h[size_t(i)*nov+j]=w[i];
    }
    if (Eigen(h,nov,e))
      for (int k=0;k<nroots;k++)
        cout << "TDDFT DENSE ROOT " << k+1 << " " << scientific << setprecision(14) << e[k] << endl;
  }

  Roots roots;
  if (!Davidson(op,nroots,opt,roots))
  { cout << "TDDFT: FAILED: the subspace diagonalization failed." << endl; return false; }

  // dipolo <i|r|a>
  Vec mu[3];
  const char *lab[3]={"dipole x","dipole y","dipole z"};
  for (int c=0;c<3;c++)
  {
    Matrix D(nbas,nbas);
    double shift[3]={0.0,0.0,0.0};
    sp->OneParticleMatrix(sp->basis,&D,shift,lab[c]);
    Matrix half(nbas,nbas);
    D.Multiply(&C,&half,true);
    mu[c].assign(nov,0.0);
    for (int i=0;i<no;i++)
      for (int a=0;a<nv;a++)
        for (int k=0;k<nbas;k++) mu[c][i*nv+a]+=C(k,i)*half(k,no+a);
  }

  struct State { double value,omega,f,d[3],residual; bool ok; string jumps; };
  vector<State> st(nroots);
  const double homo=sp->moe[ALPHA][no-1];
  double alpha[3][3]={{0.0}},fsum=0.0,worst=0.0,ortho=0.0,lowest=roots.value[0];
  int unconverged=0,unstable=0,above=0;
  for (int k=0;k<nroots;k++)
  {
    State &s=st[k];
    const Vec &z=roots.vector_[k];
    s.value=roots.value[k]; s.residual=roots.residual[k];
    s.ok=s.residual<opt.tolerance;
    s.omega=opt.tda ? s.value : (s.value>0.0 ? sqrt(s.value) : 0.0);
    s.f=0.0; s.d[0]=s.d[1]=s.d[2]=0.0;
    worst=max(worst,s.residual);
    if (!s.ok) unconverged++;
    for (int j=0;j<=k;j++)
      ortho=max(ortho,fabs(Dot(&z[0],&roots.vector_[j][0],nov)-(j==k ? 1.0 : 0.0)));
    vector<int> p(nov);
    iota(p.begin(),p.end(),0);
    stable_sort(p.begin(),p.end(),[&](int a,int b){ return z[a]*z[a]>z[b]*z[b]; });
    for (int i=0;i<min(nov,3);i++)
    {
      const double w=z[p[i]]*z[p[i]];
      if (i && w<0.05) break;
      char buf[16]; snprintf(buf,sizeof buf," %.2f",w);
      s.jumps+=(i ? " ; " : "")+Label(p[i]/nv,no-1,no+p[i]%nv)+buf;
    }
    if (!(s.value>0.0)) { unstable++; continue; }
    if (!opt.triplet)
      for (int c=0;c<3;c++)
      {
        for (int q=0;q<nov;q++)
          s.d[c]+=mu[c][q]*(opt.tda ? 1.0 : sqrt(op.delta[q]/s.omega))*z[q];
        s.d[c]*=sqrt(2.0);
      }
    s.f=2.0/3.0*s.omega*(s.d[0]*s.d[0]+s.d[1]*s.d[1]+s.d[2]*s.d[2]);
    fsum+=s.f;
    for (int i=0;i<3;i++)
      for (int j=0;j<3;j++) alpha[i][j]+=2.0*s.d[i]*s.d[j]/s.omega;
    if (s.omega>-homo) above++;
  }

  cout << "TDDFT STATES   n        E(Eh)        E(eV)    lambda(nm)          f     residual  jumps" << endl;
  ofstream csv((stem+"_tddft_states.csv").c_str());
  csv << "n,E_Eh,E_eV,lambda_nm,f,dx,dy,dz,residual,status,jumps\n";
  for (int k=0;k<nroots;k++)
  {
    const State &s=st[k];
    const char *status=!(s.value>0.0) ? "UNSTABLE" : (s.ok ? "OK" : "NOT_CONVERGED");
    const double ev=s.omega*EV,nm=ev>0.0 ? EVNM/ev : 0.0;
    char line[160];
    snprintf(line,sizeof line,"TDDFT STATE %4d %12.6f %12.5f %12.2f %10.6f %12.3e",k+1,s.omega,ev,nm,s.f,s.residual);
    cout << line << "  " << s.jumps << (s.ok ? "" : "  NOT CONVERGED")
         << (s.value>0.0 ? "" : "  UNSTABLE") << endl;
    csv << k+1 << "," << setprecision(12) << s.omega << "," << ev << "," << nm << "," << s.f << ","
        << s.d[0] << "," << s.d[1] << "," << s.d[2] << "," << s.residual << "," << status
        << "," << s.jumps << "\n";
  }

  // espectro: solo raices convergidas; el triplete no absorbe
  if (!opt.triplet)
  {
    const double g=GAMMA_EV,lo=max(0.0,st.front().omega*EV-2.0),hi=st.back().omega*EV+2.0;
    ofstream spec((stem+"_tddft_spectrum.csv").c_str());
    spec << "E_eV,S_per_eV\n" << setprecision(8);
    const int npt=int((hi-lo)/(g/20.0))+1;
    for (int i=0;i<=npt;i++)
    {
      const double e=lo+i*g/20.0;
      double v=0.0;
      for (const State &s:st)
        if (s.ok && s.value>0.0)
          v+=s.f*g/M_PI/((e-s.omega*EV)*(e-s.omega*EV)+g*g);
      spec << e << "," << v << "\n";
    }
  }

  // alfa(0) por suma sobre estados contra adpt: solo con todas las raices
  const bool full=!opt.tda && !opt.triplet && nroots==nov && !unconverged && !unstable;
  double diff=-1.0,ref[3][3];
  if (full)
  {
    cout << "TDDFT: sum over states against ADPT polarizability" << endl;
    qm->PrepareForADPT();
    if (qm->adpt && qm->adpt->Polarizability(ref))
    {
      const double mean=fabs(ref[0][0]+ref[1][1]+ref[2][2])/3.0;
      diff=0.0;
      for (int i=0;i<3;i++)
        for (int j=0;j<3;j++) diff=max(diff,fabs(alpha[i][j]-ref[i][j])/mean);
    }
    sp->SetRestrictedSpin(true);
  }

  ofstream out((stem+"_tddft_method.txt").c_str());
  auto both=[&](const string &line){ cout << "TDDFT " << line << endl; out << line << "\n"; };
  auto num=[](double v){ char b[32]; snprintf(b,sizeof b,"%.6g",v); return string(b); };
  auto crit=[&](const char *name,const string &value,const char *state)
  { both(string("CHECK ")+name+": "+value+" "+state); };
  both(string("reference: ADFT ")+adft->xfunctional[ELECTRON]->name+"-"+
       adft->cfunctional[ELECTRON][ELECTRON]->name+", closed shell");
  both("problem: "+string(opt.tda ? "TDA" : "CASIDA")+" "+(opt.triplet ? "triplet" : "singlet")+
       ", "+to_string(nroots)+" of "+to_string(nov)+" pairs, auxiliary functions "+to_string(nx));
  both("kernel_rho_min: "+num(sys->adpt_kernel_rho_min)+"  spectrum half width (eV): "+num(GAMMA_EV));
  both("davidson: "+to_string(roots.iterations)+" iterations, subspace "+to_string(roots.subspace));
  crit("residual",num(worst)+" (tolerance "+num(opt.tolerance)+")",unconverged ? "FAIL" : "OK");
  crit("orthonormality",num(ortho)+" (tolerance "+num(opt.ortho_tol)+")",ortho<opt.ortho_tol ? "OK" : "FAIL");
  crit("stability",string("lowest ")+(opt.tda ? "w (Eh) " : "w^2 (Eh^2) ")+num(lowest),lowest>0.0 ? "OK" : "FAIL");
  crit("below ionization",to_string(above)+" of "+to_string(nroots)+" above -e_HOMO",above ? "WARNING" : "OK");
  if (diff<0.0) crit("alpha against ADPT","needs every Casida singlet root","NOT_EVALUATED");
  else
  {
    both("alpha sum over states (xx yy zz): "+num(alpha[0][0])+" "+num(alpha[1][1])+" "+num(alpha[2][2]));
    both("alpha ADPT (xx yy zz): "+num(ref[0][0])+" "+num(ref[1][1])+" "+num(ref[2][2]));
    crit("alpha against ADPT",num(diff)+" relative (tolerance "+num(opt.alpha_tol)+")",diff<opt.alpha_tol ? "OK" : "FAIL");
  }
  if (!opt.triplet) both("sum of oscillator strengths: "+num(fsum)+" (electrons "+to_string(2*no)+")");

  ExcitedStates &ex=sp->excited;
  static int runs=0;
  ex.run=++runs; ex.no=no; ex.nv=nv; ex.nbas=nbas; ex.triplet=opt.triplet;
  ex.c.resize(size_t(nbas)*nmo);
  for (int m=0;m<nbas;m++)
    for (int p=0;p<nmo;p++) ex.c[size_t(m)*nmo+p]=C(m,p);
  for (int k=0;k<nroots;k++)
  {
    const State &s=st[k];
    vector<double> x(nov,0.0),y(nov,0.0);
    if (s.value>0.0)
      for (int q=0;q<nov;q++)
      {
        const double z=roots.vector_[k][q];
        if (opt.tda) { x[q]=z; continue; }
        const double plus=sqrt(op.delta[q]/s.omega)*z,minus=sqrt(s.omega/op.delta[q])*z;
        x[q]=0.5*(plus+minus); y[q]=0.5*(plus-minus);
      }
    ex.x.push_back(x); ex.y.push_back(y);
    ex.dipole.push_back(vector<double>(s.d,s.d+3));
  }
  ex.revision=sys->field_revision;
  if (getenv("AGAVE_TDDFT_DENSITY"))   // gancho de prueba: trazas y dipolo de las densidades
  {
    Matrix D[3]={Matrix(nbas,nbas),Matrix(nbas,nbas),Matrix(nbas,nbas)};
    double shift[3]={0.0,0.0,0.0};
    for (int c=0;c<3;c++) sp->OneParticleMatrix(sp->basis,&D[c],shift,lab[c]);
    Matrix T(nbas,nbas),U(nbas,nbas);
    for (int k=0;k<nroots;k++)
    {
      sp->ExcitedDensity(k,false,T); sp->ExcitedDensity(k,true,U);
      double tt=0.0,tu=0.0,d[3]={0.0,0.0,0.0},gap=0.0;
      for (int m=0;m<nbas;m++)
        for (int n=0;n<nbas;n++)
        {
          tt+=T(m,n)*(*sp->S)(m,n); tu+=U(m,n)*(*sp->S)(m,n);
          for (int c=0;c<3;c++) d[c]+=T(m,n)*D[c](m,n);
        }
      if (!opt.triplet) for (int c=0;c<3;c++) gap=max(gap,fabs(d[c]-st[k].d[c]));
      cout << "TDDFT DENSITY " << k+1 << " " << scientific << setprecision(3)
           << fabs(tt) << " " << fabs(tu) << " " << gap << endl;
    }
  }

  // los textos viajan en el .agvchk: al reabrir se rellena la tabla
  csv.close(); out.close();
  for (const char *f:{"_tddft_states.csv","_tddft_spectrum.csv","_tddft_method.txt"})
  {
    ifstream in((stem+f).c_str()); ostringstream text; text << in.rdbuf();
    if (in.is_open()) qm->results.settings[string("tddft")+f]=text.str();
  }

  return !unconverged && !unstable && ortho<opt.ortho_tol && !(diff>=opt.alpha_tol);
}
