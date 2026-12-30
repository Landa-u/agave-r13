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
#include <iostream>

#include <Engine.h>
#include <Hessian.h>
#include <Units.h>

using namespace std;

Hessian::Hessian(Engine* e) { engine=e; }

bool Hessian::Compute()
{
  failure.clear(); evaluations=0; not_stationary=false; gmax=0.0;
  QMEngine* qe=dynamic_cast<QMEngine*>(engine);
  const bool warm=qe ? qe->warm_start : false;
  if (qe) qe->warm_start=warm_start;
  // el error del dipolo es lineal en el residuo: 1/(2d)~50 en IR y otro 1/(2h)=250 en el alfa de campo finito
  struct Tight { QMEngine* q; ~Tight() { Release(); } void Release() { if (q) q->TightenResidual(0.0); q=0; } } tight={qe};
  if (qe && dipole_derivatives) residual=qe->TightenResidual(polarizability==2 ? 1.0e-9 : 1.0e-7);
  engine->Coordinates(x0);
  const int n=N();
  EnergyGradient r0;
  engine->want_dipole=dipole_derivatives;
  bool ok=engine->Evaluate(x0,true,r0);
  engine->want_dipole=false;
  mu0=r0.dipole;
  if (!ok) failure=r0.failure;
  else if (!r0.gradient_complete)
  {
    failure="gradient_incomplete:";
    for (const GradientTermStatus& t:r0.term_status) if (t.required && !t.implemented) failure+=" "+t.name;
    ok=false;
  }
  if (!ok || !(step>0.0)) { if (ok) failure="bad_step"; if (qe) qe->warm_start=warm; return false; }
  evaluations=1; e0=r0.energy; g0=r0.gradient;
  const double d=AngstromToBohr(step);
  vector<bool> frozen(n/3,false);
  for (int a:fixed) if (a>=0 && a<n/3) frozen[a]=true;
  for (int i=0;i<n;i++) if (!frozen[i/3]) gmax=std::max(gmax,std::fabs(g0[i]));
  if (max_force>0.0 && gmax>max_force)
  {
    not_stationary=true; failure="not_stationary";
    if (qe) qe->warm_start=warm;
    return false;
  }
  h.assign(size_t(n)*n,0.0);
  dmu.assign(size_t(n)*3,0.0);
  dalpha.assign(polarizability?size_t(n)*9:0,0.0);
  engine->want_dipole=dipole_derivatives;
  engine->want_polar=polarizability;
  int total=1;
  for (int i=0;i<n;i++) if (!frozen[i/3]) total+=2;
  const auto go_on=[&]{ return !progress || progress(evaluations,total); };
  bool stopped=false;
  for (int i=0;i<n && ok;i++)
  {
    if (frozen[i/3]) continue;
    if (!go_on()) { stopped=true; break; }
    EnergyGradient rp,rm;
    vector<double> x=x0;
    x[i]=x0[i]+d; ok=engine->Evaluate(x,true,rp);
    if (!ok) { failure=rp.failure; break; }
    if (!go_on()) { stopped=true; break; }
    x[i]=x0[i]-d; ok=engine->Evaluate(x,true,rm);
    if (!ok) { failure=rm.failure; break; }
    evaluations+=2;
    for (int j=0;j<n;j++) h[size_t(i)*n+j]=(rp.gradient[j]-rm.gradient[j])/(2.0*d);
    if (dipole_derivatives && rp.dipole.size()==3 && rm.dipole.size()==3)
      for (int k=0;k<3;k++) dmu[size_t(i)*3+k]=(rp.dipole[k]-rm.dipole[k])/(2.0*d);
    if (polarizability)
      for (int k=0;k<9;k++) dalpha[size_t(i)*9+k]=(rp.polar[k]-rm.polar[k])/(2.0*d);
  }
  engine->want_polar=0;
  if (stopped)   // volver a la geometria de referencia
  {
    tight.Release();
    engine->want_dipole=false;
    EnergyGradient back; engine->Evaluate(x0,false,back);
    failure="stopped"; ok=false;
  }
  if (ok)
  {
    asymmetry=0.0;
    for (int i=0;i<n;i++) for (int j=i+1;j<n;j++)
    {
      asymmetry=std::max(asymmetry,std::fabs(h[size_t(i)*n+j]-h[size_t(j)*n+i]));
      h[size_t(i)*n+j]=h[size_t(j)*n+i]=0.5*(h[size_t(i)*n+j]+h[size_t(j)*n+i]);
    }
    for (int i=0;i<n;i++) if (frozen[i/3]) for (int j=0;j<n;j++) h[size_t(i)*n+j]=h[size_t(j)*n+i]=0.0;
    tight.Release();
    EnergyGradient back;   // leave the SCF and the atoms at the reference geometry
    if (!engine->Evaluate(x0,false,back)) { failure=back.failure; ok=false; }
  }
  engine->want_dipole=false;
  if (qe) qe->warm_start=warm;
  return ok;
}

bool Hessian::Write(const char* filename) const
{
  ofstream f(filename);
  if (!f) return false;
  f << setprecision(16);
  for (int i=0;i<N();i++)
    for (int j=0;j<N();j++) f << h[size_t(i)*N()+j] << (j+1<N()?',':'\n');
  return bool(f);
}
