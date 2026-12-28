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
#include <Thermo.h>

using namespace std;

static const double H_PL=6.62607015e-34,KB=1.380649e-23,NA=6.02214076e23,CL=2.99792458e10;
static const double R_GAS=KB*NA,AMU=1.66053906660e-27,A0=0.529177210903e-10,PI=3.14159265358979323846;
static const double B_AVG=1.0e-44;   // kg m^2, Grimme

int Thermo::SymmetryNumber(const vector<int>& z,const vector<double>& m,const vector<double>& x)
{
  const int n=int(z.size());
  if (n<2) return 1;
  double mt=0.0,c[3]={0,0,0};
  for (int a=0;a<n;a++) { mt+=m[a]; for (int k=0;k<3;k++) c[k]+=m[a]*x[3*a+k]; }
  vector<double> r(3*n);
  for (int a=0;a<n;a++) for (int k=0;k<3;k++) r[3*a+k]=x[3*a+k]-c[k]/mt;
  const double tol=0.05;   // bohr
  auto same=[&](const double* p,int a)   // is p an atom equal to a?
  {
    for (int b=0;b<n;b++)
      if (z[b]==z[a] && fabs(m[b]-m[a])<1e-6 &&
          (p[0]-r[3*b])*(p[0]-r[3*b])+(p[1]-r[3*b+1])*(p[1]-r[3*b+1])+(p[2]-r[3*b+2])*(p[2]-r[3*b+2])<tol*tol) return 1;
    return 0;
  };
  auto ok=[&](const double R[9])
  {
    for (int a=0;a<n;a++)
    {
      double p[3];
      for (int i=0;i<3;i++) p[i]=R[3*i]*r[3*a]+R[3*i+1]*r[3*a+1]+R[3*i+2]*r[3*a+2];
      if (!same(p,a)) return 0;
    }
    return 1;
  };
  // lineal: C*v (1) o D*h (2, inversion)
  double w[3]; double xx=0; for (int a=0;a<n;a++) xx+=r[3*a]*r[3*a]+r[3*a+1]*r[3*a+1]+r[3*a+2]*r[3*a+2];
  { double s[9]={0}; for (int a=0;a<n;a++) for (int i=0;i<3;i++) for (int j=0;j<3;j++) s[3*i+j]+=m[a]*((i==j?(r[3*a]*r[3*a]+r[3*a+1]*r[3*a+1]+r[3*a+2]*r[3*a+2]):0.0)-r[3*a+i]*r[3*a+j]);
    LAPACKE_dsyev(LAPACK_ROW_MAJOR,'N','U',3,s,3,w);
    if (w[0]<1e-8*max(w[2],1e-30)) { const double inv[9]={-1,0,0,0,-1,0,0,0,-1}; return ok(inv)?2:1; } }
  vector<double> axes;
  auto add=[&](double ax,double ay,double az)
  {
    const double l=sqrt(ax*ax+ay*ay+az*az);
    if (l<1e-6) return;
    ax/=l; ay/=l; az/=l;
    for (size_t k=0;k<axes.size()/3;k++) if (fabs(fabs(ax*axes[3*k]+ay*axes[3*k+1]+az*axes[3*k+2])-1.0)<1e-6) return;
    axes.push_back(ax); axes.push_back(ay); axes.push_back(az);
  };
  for (int a=0;a<n;a++)
  {
    add(r[3*a],r[3*a+1],r[3*a+2]);
    for (int b=a+1;b<n;b++)
    {
      if (z[a]==z[b]) add(r[3*a]+r[3*b],r[3*a+1]+r[3*b+1],r[3*a+2]+r[3*b+2]);
      add(r[3*a+1]*r[3*b+2]-r[3*a+2]*r[3*b+1],r[3*a+2]*r[3*b]-r[3*a]*r[3*b+2],r[3*a]*r[3*b+1]-r[3*a+1]*r[3*b]);
      if (z[a]!=z[b] || n>60) continue;
      for (int c2=b+1;c2<n;c2++)   // normal al plano de tres atomos iguales: ejes c3, c5
      {
        if (z[c2]!=z[a]) continue;
        const double u1[3]={r[3*b]-r[3*a],r[3*b+1]-r[3*a+1],r[3*b+2]-r[3*a+2]},u2[3]={r[3*c2]-r[3*a],r[3*c2+1]-r[3*a+1],r[3*c2+2]-r[3*a+2]};
        add(u1[1]*u2[2]-u1[2]*u2[1],u1[2]*u2[0]-u1[0]*u2[2],u1[0]*u2[1]-u1[1]*u2[0]);
      }
    }
  }
  vector< vector<double> > found;
  auto push=[&](const double R[9])
  {
    for (const vector<double>& f:found) { double d=0; for (int k=0;k<9;k++) d=max(d,fabs(f[k]-R[k])); if (d<1e-4) return; }
    found.push_back(vector<double>(R,R+9));
  };
  const double id[9]={1,0,0,0,1,0,0,0,1}; push(id);
  for (size_t k=0;k<axes.size()/3;k++)
    for (int q=2;q<=12;q++) for (int j=1;j<q;j++)
    {
      const double th=2.0*PI*j/q,cs=cos(th),sn=sin(th),ux=axes[3*k],uy=axes[3*k+1],uz=axes[3*k+2],t=1.0-cs;
      const double R[9]={cs+ux*ux*t,ux*uy*t-uz*sn,ux*uz*t+uy*sn, uy*ux*t+uz*sn,cs+uy*uy*t,uy*uz*t-ux*sn, uz*ux*t-uy*sn,uz*uy*t+ux*sn,cs+uz*uz*t};
      if (ok(R)) push(R);
    }
  (void)xx;
  return int(found.size());
}

bool Thermo::Setup(const vector<int>& z,const vector<double>& x,const vector<double>& f,int mult,int sig,string& error)
{
  natom=int(z.size()); multiplicity=mult; freq.clear(); nneglected=0;
  if (natom<1 || int(x.size())!=3*natom) { error="bad_dimensions"; return false; }
  vector<double> m(natom);
  mass=0.0;
  for (int a=0;a<natom;a++)
  {
    if (z[a]<1 || z[a]>MAXATNUM) { error="bad_atomic_number"; return false; }
    m[a]=ELEMENT_MASS[z[a]]; mass+=m[a];
  }
  for (double w:f) { if (w>0.0) freq.push_back(w); else nneglected++; }
  atom=natom==1; linear=false;
  inertia[0]=inertia[1]=inertia[2]=0.0;
  if (!atom)
  {
    double c[3]={0,0,0};
    for (int a=0;a<natom;a++) for (int k=0;k<3;k++) c[k]+=m[a]*x[3*a+k]/mass;
    double s[9]={0};
    for (int a=0;a<natom;a++)
    {
      double r[3]; for (int k=0;k<3;k++) r[k]=x[3*a+k]-c[k];
      const double r2=r[0]*r[0]+r[1]*r[1]+r[2]*r[2];
      for (int i=0;i<3;i++) for (int j=0;j<3;j++) s[3*i+j]+=m[a]*((i==j?r2:0.0)-r[i]*r[j]);
    }
    if (LAPACKE_dsyev(LAPACK_ROW_MAJOR,'N','U',3,s,3,inertia)!=0) { error="inertia_failed"; return false; }
    linear=inertia[0]<1.0e-8*inertia[2];
  }
  sigma=sig>0 ? sig : (atom ? 1 : SymmetryNumber(z,m,x));
  const int nvib=atom ? 0 : 3*natom-(linear?5:6);
  if (nvib!=int(freq.size())+nneglected) { error="frequency_count"; return false; }
  return true;
}

void Thermo::Evaluate(double T,double P,double omega0,ThermoPoint& o) const
{
  o=ThermoPoint(); o.T=T; o.P=P;
  const double RT=R_GAS*T,kT=KB*T,Pa=P*1.0e5;
  // traslacion: s=R[ln(q)+5/2], q=(2 pi m kT/h^2)^1.5 kT/P
  const double mk=mass*AMU;
  double s=R_GAS*(log(pow(2.0*PI*mk*kT/(H_PL*H_PL),1.5)*kT/Pa)+2.5),u=1.5*RT,cv=1.5*R_GAS;
  if (!atom)
  {
    const double fac=8.0*PI*PI*kT/(H_PL*H_PL),conv=AMU*A0*A0;
    if (linear) { s+=R_GAS*(log(fac*inertia[2]*conv/sigma)+1.0); u+=RT; cv+=R_GAS; }
    else
    {
      s+=R_GAS*(log(sqrt(PI)/sigma*pow(fac,1.5)*sqrt(inertia[0]*inertia[1]*inertia[2]*conv*conv*conv))+1.5);
      u+=1.5*RT; cv+=1.5*R_GAS;
    }
  }
  s+=R_GAS*log(double(multiplicity));
  double sv=0.0,uv=0.0,cvv=0.0,zpe=0.0,sq=0.0,uq=0.0;
  for (double w:freq)
  {
    const double th=H_PL*w*CL/KB,x=th/T,e=exp(x);
    const double si=R_GAS*(x/(e-1.0)-log(1.0-exp(-x))),ui=R_GAS*th/(e-1.0);
    sv+=si; uv+=ui; cvv+=R_GAS*x*x*e/((e-1.0)*(e-1.0)); zpe+=0.5*R_GAS*th;
    const double wt=1.0/(1.0+pow(omega0/w,4.0));
    const double mu=H_PL/(8.0*PI*PI*w*CL),mp=mu*B_AVG/(mu+B_AVG);
    const double sr=R_GAS*(0.5+log(sqrt(8.0*PI*PI*PI*mp*kT/(H_PL*H_PL))));
    sq+=wt*si+(1.0-wt)*sr; uq+=wt*ui+(1.0-wt)*0.5*RT;
  }
  double sr=0.0,sx=0.0;   // diatomica: acoplamiento rot-vib de deMon
  if (natom==2 && !freq.empty())
  {
    const double tr=H_PL*H_PL/(8.0*PI*PI*inertia[2]*AMU*A0*A0*KB),tv=H_PL*freq[0]*CL/KB;
    sr=16.0*T*tr/(tv*tv)*R_GAS; sx=8.0*T*T*tr/(tv*tv)*R_GAS;
    cv+=sr;
  }
  const double st=s+sv+sr,ut=u+uv+sx;
  o.zpe=zpe/1000.0;
  o.s=st; o.u=ut/1000.0; o.h=(ut+RT)/1000.0; o.cp=cv+cvv+R_GAS; o.g=o.h-T*st/1000.0;
  o.sq=s+sq+sr; o.uq=(u+uq+sx)/1000.0; o.hq=o.uq+RT/1000.0; o.gq=o.hq-T*o.sq/1000.0;
}

bool Thermo::WriteScan(const char* file,double tmin,double tmax,double tstep,double P,double omega0) const
{
  if (!(tstep>0.0) || tmax<tmin) return false;
  ofstream f(file);
  if (!f) return false;
  f << "# P_bar," << P << ",omega0_cm-1," << omega0 << ",sigma," << sigma << ",multiplicity," << multiplicity << "\n"
    << "T_K,Cp_J_K_mol,S_J_K_mol,H_kJ_mol,U_kJ_mol,G_kJ_mol,Sq_J_K_mol,Hq_kJ_mol,Gq_kJ_mol\n" << setprecision(10);
  const int n=int((tmax-tmin)/tstep+1e-9);
  for (int i=0;i<=n;i++)
  {
    ThermoPoint p; Evaluate(max(5.0,tmin+i*tstep),P,omega0,p);
    f << p.T << ',' << p.cp << ',' << p.s << ',' << p.h << ',' << p.u << ',' << p.g << ',' << p.sq << ',' << p.hq << ',' << p.gq << '\n';
  }
  return bool(f);
}
