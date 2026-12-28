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
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>

#include <lapacke.h>

#include <Element.h>
#include <Parameter.h>
#include <Vibrations.h>

using namespace std;

// raiz de Eh/(a0^2 amu) entre 2 pi c
static const double EH=4.3597447222071e-18,A0=0.529177210903e-10,AMU=1.66053906660e-27,CLIGHT=2.99792458e10;
static const double TOCM=sqrt(EH/(A0*A0*AMU))/(2.0*3.14159265358979323846*CLIGHT);
static const double KMMOL=974.8802;   // (e/bohr)^2/amu -> km/mol
static const double CM_TO_EH=1.0/219474.6313632;

static double q_dummy(const vector< vector<double> >& q,const vector<double>& hq,int nv,int k,int i)
{
  double s=0.0; for (int a=0;a<nv;a++) s+=q[a][i]*hq[size_t(k)*nv+a];
  return s;
}

bool Vibrations::Compute(const vector<int>& z,const vector<double>& x,const vector<double>& h,const vector<int>& fixed,const vector<double>* dmu,const vector<double>* dalpha)
{
  raman.clear(); depol_p.clear(); depol_u.clear();
  failure.clear(); intensity.clear(); frequency.clear(); projected.clear(); mode.clear(); mass.clear();
  zpe=0.0; nimaginary=0; ntr=0; tr_residual=0.0;
  const int na=int(z.size()),n=3*na;
  if (na<1 || int(x.size())!=n || h.size()!=size_t(n)*n) { failure="bad_dimensions"; return false; }
  for (int a=0;a<na;a++)
  {
    if (z[a]<1 || z[a]>MAXATNUM) { failure="bad_atomic_number"; return false; }
    mass.push_back(ELEMENT_MASS[z[a]]);
  }
  vector<bool> frozen(na,false);
  for (int a:fixed) if (a>=0 && a<na) frozen[a]=true;
  vector<int> free_dof;   // todos los indices: los fijos quedan con 1e-8 (deMon de2fixed)
  int nmoving=0;
  for (int i=0;i<n;i++) { free_dof.push_back(i); if (!frozen[i/3]) nmoving++; }
  if (nmoving==0) { failure="all_atoms_fixed"; return false; }
  const bool anyfix=nmoving<n;
  const int nf=n;
  vector<double> w(n);
  for (int i=0;i<n;i++) w[i]=1.0/sqrt(mass[i/3]);
  vector<double> hm(size_t(n)*n);   // mass-weighted Hessian
  for (int i=0;i<n;i++) for (int j=0;j<n;j++) hm[size_t(i)*n+j]=h[size_t(i)*n+j]*w[i]*w[j];
  for (int i=0;i<n;i++) if (frozen[i/3]) { for (int j=0;j<n;j++) hm[size_t(i)*n+j]=hm[size_t(j)*n+i]=0.0; hm[size_t(i)*n+i]=1.0e-8*w[i]*w[i]; }
  // traslaciones y rotaciones (centro de masa), ponderadas y ortonormales
  vector< vector<double> > tr;
  if (!anyfix)
  {
    double mt=0.0,c[3]={0,0,0};
    for (int a=0;a<na;a++) { mt+=mass[a]; for (int k=0;k<3;k++) c[k]+=mass[a]*x[3*a+k]; }
    for (int k=0;k<3;k++) c[k]/=mt;
    vector< vector<double> > raw;
    for (int k=0;k<3;k++)
    {
      vector<double> v(n,0.0);
      for (int a=0;a<na;a++) v[3*a+k]=sqrt(mass[a]);
      raw.push_back(v);
    }
    for (int k=0;k<3;k++)
    {
      vector<double> v(n,0.0);
      for (int a=0;a<na;a++)
      {
        double r[3]; for (int m=0;m<3;m++) r[m]=x[3*a+m]-c[m];
        // rotation about axis k: e_k x r
        const double e[3]={k==0?0.0:(k==1?r[2]:-r[1]),k==1?0.0:(k==0?-r[2]:r[0]),k==2?0.0:(k==0?r[1]:-r[0])};
        for (int m=0;m<3;m++) v[3*a+m]=sqrt(mass[a])*e[m];
      }
      raw.push_back(v);
    }
    for (size_t t=0;t<raw.size();t++)
    {
      vector<double> v=raw[t];
      double n0=0.0; for (double s:v) n0+=s*s; n0=sqrt(n0);
      for (int pass=0;pass<2;pass++)
        for (const vector<double>& u:tr) { double d=0.0; for (int i=0;i<n;i++) d+=u[i]*v[i]; for (int i=0;i<n;i++) v[i]-=d*u[i]; }
      double n1=0.0; for (double s:v) n1+=s*s; n1=sqrt(n1);
      if (n0<=0.0 || n1<1.0e-6*n0) continue;   // linear molecule: one rotation is absent
      for (double& s:v) s/=n1;
      tr.push_back(v);
    }
  }
  ntr=int(tr.size());
  for (const vector<double>& v:tr)
  {
    for (int i=0;i<n;i++) { double s=0.0; for (int j=0;j<n;j++) s+=hm[size_t(i)*n+j]*v[j]; tr_residual=max(tr_residual,fabs(s)); }
  }
  // base ortonormal del complemento, desde vectores unitarios
  const int nv=nf-ntr;
  vector< vector<double> > q;
  vector< vector<double> > cand;
  for (int i:free_dof) { vector<double> v(n,0.0); v[i]=1.0; cand.push_back(v); }
  for (int pass=0;pass<2;pass++)
    for (vector<double>& v:cand)
    {
      for (const vector<double>& u:tr) { double d=0.0; for (int i=0;i<n;i++) d+=u[i]*v[i]; for (int i=0;i<n;i++) v[i]-=d*u[i]; }
    }
  while (int(q.size())<nv)
  {
    int best=-1; double bn=0.0;
    for (size_t c=0;c<cand.size();c++)
    {
      double s=0.0; for (double t:cand[c]) s+=t*t;
      if (s>bn) { bn=s; best=int(c); }
    }
    if (best<0 || bn<1.0e-12) { failure="projector_rank"; return false; }
    vector<double> v=cand[best]; const double nn=sqrt(bn);
    for (double& s:v) s/=nn;
    q.push_back(v);
    for (vector<double>& c:cand)
    {
      double d=0.0; for (int i=0;i<n;i++) d+=v[i]*c[i];
      for (int i=0;i<n;i++) c[i]-=d*v[i];
    }
  }
  // Q^T Hmw Q: autovalores vibracionales; el resto son ceros exactos
  vector<double> hq(size_t(nv)*nv,0.0);
  for (int a=0;a<nv;a++)
  {
    vector<double> hv(n,0.0);
    for (int i=0;i<n;i++) { double s=0.0; for (int j=0;j<n;j++) s+=hm[size_t(i)*n+j]*q[a][j]; hv[i]=s; }
    for (int b=0;b<nv;b++) { double s=0.0; for (int i=0;i<n;i++) s+=q[b][i]*hv[i]; hq[size_t(b)*nv+a]=s; }
  }
  for (int a=0;a<nv;a++) for (int b=a+1;b<nv;b++) hq[size_t(a)*nv+b]=hq[size_t(b)*nv+a]=0.5*(hq[size_t(a)*nv+b]+hq[size_t(b)*nv+a]);
  vector<double> ev(max(nv,1));
  if (nv>0 && LAPACKE_dsyev(LAPACK_COL_MAJOR,'V','U',nv,&hq[0],nv,&ev[0])!=0) { failure="diagonalization_failed"; return false; }
  projected.assign(ev.begin(),ev.begin()+nv);
  projected.insert(projected.end(),size_t(n-nf+ntr),0.0);   // fixed and projected directions
  sort(projected.begin(),projected.end());
  mode.assign(size_t(nv)*n,0.0);
  for (int k=0;k<nv;k++)
  {
    const double l=ev[k];
    frequency.push_back(l<0.0 ? -sqrt(-l)*TOCM : sqrt(l)*TOCM);
    double onfixed=0.0;   // modos de los atomos fijos (espurios): fuera del ZPE
    for (int i=0;i<n;i++) if (frozen[i/3]) { const double c=q_dummy(q,hq,nv,k,i); onfixed+=c*c; }
    if (l<0.0) nimaginary++; else if (onfixed<0.5) zpe+=0.5*sqrt(l)*TOCM*CM_TO_EH;
    double nn=0.0;
    for (int i=0;i<n;i++)
    {
      double s=0.0; for (int a=0;a<nv;a++) s+=q[a][i]*hq[size_t(k)*nv+a];   // column-major eigenvectors
      mode[size_t(k)*n+i]=s*w[i]; nn+=mode[size_t(k)*n+i]*mode[size_t(k)*n+i];
    }
    nn=sqrt(nn);
    for (int i=0;i<n;i++) mode[size_t(k)*n+i]/=nn;
    if (dmu && dmu->size()==size_t(n)*3)   // dmu/dQ with Q mass-weighted and unit norm
    {
      double en=0.0,p[3]={0,0,0};
      for (int i=0;i<n;i++) { const double e=mode[size_t(k)*n+i]/w[i]; en+=e*e; for (int c=0;c<3;c++) p[c]+=(*dmu)[size_t(i)*3+c]*w[i]*e; }
      intensity.push_back(KMMOL*(p[0]*p[0]+p[1]*p[1]+p[2]*p[2])/en);
    }
    if (dalpha && dalpha->size()==size_t(n)*9)   // deMon intensity.f
    {
      double en=0.0,d[9]={0};
      for (int i=0;i<n;i++) { const double e=mode[size_t(k)*n+i]/w[i]; en+=e*e; for (int c=0;c<9;c++) d[c]+=(*dalpha)[size_t(i)*9+c]*w[i]*e; }
      const double a=(d[0]+d[4]+d[8])/3.0,xy=0.5*(d[1]+d[3]),xz=0.5*(d[2]+d[6]),yz=0.5*(d[5]+d[7]);
      const double g=0.5*((d[0]-d[4])*(d[0]-d[4])+(d[0]-d[8])*(d[0]-d[8])+(d[4]-d[8])*(d[4]-d[8]))+3.0*(xy*xy+xz*xz+yz*yz);
      const double a4=pow(A0*1e10,4)/en,s=45.0*a*a+7.0*g;
      const bool active=s*a4>1.0e-6;   // inactive mode: ratios are noise, print 0
      raman.push_back(s*a4);
      depol_p.push_back(active?3.0*g/(45.0*a*a+4.0*g):0.0);
      depol_u.push_back(active?6.0*g/s:0.0);
    }
  }
  return true;
}

void Vibrations::Spectrum(double fwhm,double wmin,double wmax,int n,vector<double>& w,vector<double>& a) const
{
  w.assign(n,0.0); a.assign(n,0.0);
  const double g=0.5*fwhm,pi=3.14159265358979323846;
  for (int i=0;i<n;i++)
  {
    w[i]=n>1 ? wmin+(wmax-wmin)*i/(n-1) : wmin;
    for (size_t k=0;k<intensity.size() && k<frequency.size();k++)
      if (frequency[k]>0.0) a[i]+=intensity[k]*(g/pi)/((w[i]-frequency[k])*(w[i]-frequency[k])+g*g);
  }
}

bool Vibrations::WriteSpectrum(const char* file,double fwhm) const
{
  if (intensity.size()!=frequency.size() || frequency.empty() || !(fwhm>0.0)) return false;
  double top=0.0; for (double f:frequency) top=max(top,f);
  const double wmax=ceil((top+10.0*fwhm)/100.0)*100.0;
  vector<double> w,a; Spectrum(fwhm,0.0,wmax,int(wmax)+1,w,a);
  ofstream f(file);
  if (!f) return false;
  f << setprecision(10) << "# fwhm_cm-1," << fwhm << "\nwavenumber_cm-1,intensity_km_mol_per_cm-1\n";
  for (size_t i=0;i<w.size();i++) f << w[i] << ',' << a[i] << '\n';
  return bool(f);
}

bool Vibrations::Write(const char* frequencies,const char* modes) const
{
  ofstream f(frequencies);
  if (!f) return false;
  const bool ir=intensity.size()==frequency.size();
  f << setprecision(10) << "mode,frequency_cm-1" << (ir?",intensity_km_mol":"");
  const bool rm=raman.size()==frequency.size();
  f << (rm?",raman_A4_amu,depol_p,depol_u":"") << "\n";
  for (size_t k=0;k<frequency.size();k++) f << k+1 << ',' << frequency[k] << (ir?","+to_string(intensity[k]):string())
    << (rm?","+to_string(raman[k])+","+to_string(depol_p[k])+","+to_string(depol_u[k]):string()) << '\n';
  f << "zpe_Eh," << setprecision(12) << zpe << "\n";
  ofstream g(modes);
  if (!g) return false;
  const size_t n=mass.size()*3;
  g << setprecision(10);
  for (size_t k=0;k<frequency.size();k++)
    for (size_t i=0;i<n;i++) g << mode[k*n+i] << (i+1<n?',':'\n');
  return bool(f) && bool(g);
}
