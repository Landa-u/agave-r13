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
#include <cmath>
#include <iomanip>
#include <istream>
#include <ostream>
#include <random>

#include <Engine.h>
#include <MD.h>
#include <NoseHoover.h>
#include <Units.h>

using namespace std;

static const double AMU=1822.888486209;        // electron masses per unified atomic mass unit
static const double FSEC=41.341373335;         // atomic units of time per femtosecond
static const double KBOLTZ=3.166811563e-6;     // hartree per kelvin

MD::MD(Engine* e,const vector<double>& mass_amu)
{
  engine=e;
  engine->Coordinates(x);
  valid=3*mass_amu.size()==x.size();
  mass.assign(x.size(),AMU);
  for (size_t i=0;valid && i<x.size();i++) mass[i]=AMU*mass_amu[i/3];
  v.assign(x.size(),0.0);
  dof=(int)x.size();
}

double MD::Kinetic() const
{
  double k=0.0;
  for (size_t i=0;i<v.size();i++) k+=0.5*mass[i]*v[i]*v[i];
  return k;
}

double MD::Temperature() const { return 2.0*Kinetic()/(dof*KBOLTZ); }

void MD::Momenta(double P[3],double L[3]) const
{
  double M=0.0,R[3]={0,0,0};
  for (int k=0;k<3;k++) P[k]=L[k]=0.0;
  for (size_t i=0;i<x.size();i++) { P[i%3]+=mass[i]*v[i]; R[i%3]+=mass[i]*x[i]; if (i%3==0) M+=mass[i]; }
  for (size_t a=0;a<x.size()/3;a++)
  {
    const double r[3]={x[3*a]-R[0]/M,x[3*a+1]-R[1]/M,x[3*a+2]-R[2]/M},*u=&v[3*a],m=mass[3*a];
    L[0]+=m*(r[1]*u[2]-r[2]*u[1]); L[1]+=m*(r[2]*u[0]-r[0]*u[2]); L[2]+=m*(r[0]*u[1]-r[1]*u[0]);
  }
}

bool MD::SetVelocities(const vector<double>& velocities)
{
  if (velocities.size()!=x.size()) return false;
  v=velocities;
  dof=(int)x.size();
  // sin P ni L (salvo redondeo) la molecula no se traslada ni gira: 3N-5/6, como al azar
  const double k=Kinetic();
  if (dof>3)
  {
    const bool linear=RemoveMomenta();
    if (k-Kinetic()<=1.0e-10*k) dof-=linear?5:6; else v=velocities;
  }
  return true;
}

// quita P y L; devuelve si la molecula es lineal
bool MD::RemoveMomenta()
{
  const int n=(int)x.size()/3;
  double P[3],L[3],M=0.0,R[3]={0,0,0},I[3][3]={{0,0,0},{0,0,0},{0,0,0}},r2=0.0;
  for (size_t i=0;i<x.size();i++) { R[i%3]+=mass[i]*x[i]; if (i%3==0) M+=mass[i]; }
  Momenta(P,L);
  for (size_t i=0;i<v.size();i++) v[i]-=P[i%3]/M;   // the same velocity from every atom: L is unchanged
  vector<double> r(x.size());
  for (size_t i=0;i<x.size();i++) r[i]=x[i]-R[i%3]/M;
  for (int a=0;a<n;a++)
  {
    const double m=mass[3*a],*q=&r[3*a],q2=q[0]*q[0]+q[1]*q[1]+q[2]*q[2];
    r2+=m*q2;
    for (int j=0;j<3;j++) for (int k=0;k<3;k++) I[j][k]+=m*((j==k?q2:0.0)-q[j]*q[k]);
  }
  const double det=I[0][0]*(I[1][1]*I[2][2]-I[1][2]*I[2][1])-I[0][1]*(I[1][0]*I[2][2]-I[1][2]*I[2][0])+I[0][2]*(I[1][0]*I[2][1]-I[1][1]*I[2][0]);
  double w[3];
  // det/r2^3 has no units and is 0 for a linear molecule
  const bool linear=det<1.0e-10*r2*r2*r2;
  if (linear) for (int k=0;k<3;k++) w[k]=L[k]/r2;   // r is along the axis, so L is perpendicular to it and I acts as r2
  else
  {
    const double c[3][3]={{I[1][1]*I[2][2]-I[1][2]*I[2][1],I[0][2]*I[2][1]-I[0][1]*I[2][2],I[0][1]*I[1][2]-I[0][2]*I[1][1]},
                          {I[1][2]*I[2][0]-I[1][0]*I[2][2],I[0][0]*I[2][2]-I[0][2]*I[2][0],I[0][2]*I[1][0]-I[0][0]*I[1][2]},
                          {I[1][0]*I[2][1]-I[1][1]*I[2][0],I[0][1]*I[2][0]-I[0][0]*I[2][1],I[0][0]*I[1][1]-I[0][1]*I[1][0]}};
    for (int j=0;j<3;j++) w[j]=(c[j][0]*L[0]+c[j][1]*L[1]+c[j][2]*L[2])/det;
  }
  for (int a=0;a<n;a++)
  {
    const double* q=&r[3*a];
    v[3*a]-=w[1]*q[2]-w[2]*q[1]; v[3*a+1]-=w[2]*q[0]-w[0]*q[2]; v[3*a+2]-=w[0]*q[1]-w[1]*q[0];
  }
  return linear;
}

void MD::RandomVelocities(double temperature,unsigned seed)
{
  const int n=(int)x.size()/3;
  mt19937 generator(seed);
  normal_distribution<double> normal(0.0,1.0);
  for (size_t i=0;i<v.size();i++) v[i]=normal(generator)*sqrt(KBOLTZ*temperature/mass[i]);
  dof=3*n;
  if (n>1)
  {
    dof=3*n-(RemoveMomenta()?5:6);   // only what was projected is subtracted
  }
  const double now=Temperature();
  if (now>0.0) for (size_t i=0;i<v.size();i++) v[i]*=sqrt(temperature/now);
}

void MD::Record(double potential)
{
  double P[3],L[3];
  Momenta(P,L);
  Row row;
  row.step=first+(int)rows.size();
  row.time_fs=row.step*timestep_fs;
  row.kinetic=Kinetic();
  row.temperature=Temperature();
  row.potential=potential;
  row.total=row.kinetic+potential;
  row.conserved=row.total+(bath?bath->Energy():-heat);
  row.heat=bath?bath->heat:heat;
  row.momentum=sqrt(P[0]*P[0]+P[1]*P[1]+P[2]*P[2]);
  row.angular=sqrt(L[0]*L[0]+L[1]*L[1]+L[2]*L[2]);
  rows.push_back(row);
}

bool MD::Start(string& error)
{
  EnergyGradient r;
  rows.clear();
  if (!valid) { error="wrong_number_of_masses"; return false; }
  if (bath && !restored && !bath->Setup(dof)) { error="invalid_thermostat"; return false; }
  if (!engine->Evaluate(x,true,r)) { error=r.failure; return false; }
  g=r.gradient;
  gradient_complete=r.gradient_complete;
  Record(r.energy);
  return true;
}

bool MD::Step(string& error)
{
  if (rows.empty() && !Start(error)) return false;
  const double dt=timestep_fs*FSEC;
  const vector<double> x_old=x,v_old=v;
  NoseHoover bath_old(0.0);
  if (bath) { bath_old=*bath; bath->HalfStep(v,mass,dt); }
  for (size_t i=0;i<x.size();i++) { v[i]-=0.5*dt*g[i]/mass[i]; x[i]+=dt*v[i]; }
  EnergyGradient r;
  if (!engine->Evaluate(x,true,r)) { x=x_old; v=v_old; if (bath) *bath=bath_old; error=r.failure; return false; }   // back at the last good step: a retry is clean
  g=r.gradient;
  gradient_complete=gradient_complete && r.gradient_complete;
  for (size_t i=0;i<x.size();i++) v[i]-=0.5*dt*g[i]/mass[i];
  if (bath) bath->HalfStep(v,mass,dt);
  else if (target>0.0 && (first+(int)rows.size())%interval==0 && Temperature()>0.0)
  {
    const double l2=1.0+coupling*(target/Temperature()-1.0);
    heat+=Kinetic()*(l2-1.0);
    for (size_t i=0;i<v.size();i++) v[i]*=sqrt(l2);
  }
  // el termostato amplifica el ruido de P y L hasta quitarle T a la vibracion
  if ((bath || target>0.0) && dof<(int)x.size()) RemoveMomenta();
  Record(r.energy);
  return true;
}

void MD::WriteRestart(ostream& out,const vector<string>& labels) const
{
  const int links=bath?(int)bath->xi.size():0;
  out << setprecision(17) << "agave_md_restart 1\n" << rows.back().step << ' ' << x.size()/3 << ' ' << dof << '\n';
  for (size_t a=0;a<x.size()/3;a++)
  {
    out << labels[a];
    for (int k=0;k<3;k++) out << ' ' << x[3*a+k];
    for (int k=0;k<3;k++) out << ' ' << v[3*a+k];
    out << '\n';
  }
  out << heat << ' ' << (bath?bath->heat:0.0) << ' ' << links << '\n';
  for (int k=0;k<links;k++) out << bath->xi[k] << ' ' << bath->vxi[k] << '\n';
}

bool MD::ReadRestart(istream& in,const vector<string>& labels,string& error)
{
  string tag,label; int version=0,n=0,links=0; double bath_heat=0.0;
  error="bad MD restart file";
  if (!(in>>tag>>version>>first>>n>>dof) || tag!="agave_md_restart" || version!=1 || first<0 || dof<1) return false;
  if (n!=(int)labels.size() || 3*n!=(int)x.size()) { error="MD restart has another number of atoms"; return false; }
  for (int a=0;a<n;a++)
  {
    if (!(in>>label) || label!=labels[a]) { error="MD restart has other atoms"; return false; }
    for (int k=0;k<3;k++) in>>x[3*a+k];
    for (int k=0;k<3;k++) in>>v[3*a+k];
  }
  if (!(in>>heat>>bath_heat>>links) || links<0) return false;
  vector<double> xi(links),vxi(links);
  for (int k=0;k<links;k++) in>>xi[k]>>vxi[k];
  if (!in) return false;
  // sin cadena en el archivo el bano arranca en reposo
  if (bath && links)
  {
    if (!bath->Setup(dof) || (int)bath->xi.size()!=links) { error="MD restart has another MD_NHC_LENGTH"; return false; }
    bath->xi=xi; bath->vxi=vxi; bath->heat=bath_heat;
    restored=true;
  }
  return true;
}

void MD::WriteHeader(ostream& out)
{
  out << "step,time_fs,temperature_K,kinetic_Eh,potential_Eh,total_Eh,drift_Eh,linear_momentum_au,angular_momentum_au,conserved_Eh,conserved_drift_Eh,bath_heat_Eh\n";
}

void MD::WriteRow(ostream& out,const Row& r) const
{
  out << r.step << ',' << setprecision(16) << r.time_fs << ',' << r.temperature << ',' << r.kinetic << ',' << r.potential
      << ',' << r.total << ',' << r.total-rows[0].total << ',' << r.momentum << ',' << r.angular
      << ',' << r.conserved << ',' << r.conserved-rows[0].conserved << ',' << r.heat << '\n';
}

void MD::WriteFrame(ostream& out,const vector<string>& labels) const
{
  const Row& r=rows.back();
  out << x.size()/3 << "\nopt_cycle=" << r.step << " scan_point=0 energy_Eh=" << setprecision(16) << r.potential
      << " time_fs=" << r.time_fs << " T_K=" << r.temperature << '\n';
  for (size_t a=0;a<x.size()/3;a++)
    out << labels[a] << ' ' << BohrToAngstrom(x[3*a]) << ' ' << BohrToAngstrom(x[3*a+1]) << ' ' << BohrToAngstrom(x[3*a+2]) << '\n';
}
