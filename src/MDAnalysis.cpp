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
#include <iomanip>
#include <ostream>

#include <MDAnalysis.h>
#include <Units.h>

using namespace std;

void RunningStat::Add(double x)
{
  n++;
  if (n==1) minimum=maximum=x;
  minimum=min(minimum,x); maximum=max(maximum,x);
  const double d=x-mean;
  mean+=d/n;
  m2+=d*(x-mean);
}

double RunningStat::Deviation(void) const
{
  return n>0 ? sqrt(max(0.0,m2/n)) : 0.0;
}

MDAnalysis::MDAnalysis(const vector<string>& elements)
{
  element=elements;
  const size_t N=element.size();
  rij.resize(N*(N-1)/2);
}

bool MDAnalysis::SetRDF(const string& a,const string& b,double rmax,double width,string& error)
{
  rdf_i.clear(); rdf_j.clear(); histogram.clear();
  frames=outside=0;
  if (!(rmax>0.0) || !(width>0.0) || width>rmax || rmax/width>1.0e6) { error="invalid_rdf_grid"; return false; }
  for (size_t i=0;i<element.size();i++)
    for (size_t j=i+1;j<element.size();j++)
      if ((element[i]==a && element[j]==b) || (element[i]==b && element[j]==a)) { rdf_i.push_back(i); rdf_j.push_back(j); }
  if (rdf_i.empty()) { error="no_pair_"+a+"-"+b; return false; }
  rdf_max=rmax; rdf_width=width;
  histogram.assign((size_t)ceil(rmax/width-1.0e-9),0);
  return true;
}

bool MDAnalysis::Add(int step,double T,double K,double V,double E,double C,const vector<double>& x)
{
  if (x.size()!=3*element.size()) return false;
  if (step<first_step) return true;
  temperature.Add(T); kinetic.Add(K); potential.Add(V); total.Add(E); conserved.Add(C);
  const size_t N=element.size();
  vector<double> r(rij.size());
  double sum=0.0;
  for (size_t i=0,p=0;i<N;i++)
    for (size_t j=i+1;j<N;j++,p++)
    {
      r[p]=BohrToAngstrom(sqrt(pow(x[3*i]-x[3*j],2)+pow(x[3*i+1]-x[3*j+1],2)+pow(x[3*i+2]-x[3*j+2],2)));
      rij[p].Add(r[p]);
      sum+=r[p];
    }
  if (!rij.empty()) mean_distance.Add(sum/rij.size());
  if (histogram.empty()) return true;
  frames++;
  for (size_t k=0;k<rdf_i.size();k++)
  {
    const size_t i=rdf_i[k],j=rdf_j[k];
    const double d=r[i*N-i*(i+1)/2+j-i-1];
    const size_t bin=(size_t)(d/rdf_width);
    if (d<rdf_max && bin<histogram.size()) histogram[bin]++; else outside++;
  }
  return true;
}

double MDAnalysis::Lindemann(void) const
{
  double sum=0.0;
  for (size_t p=0;p<rij.size();p++) if (rij[p].mean>0.0) sum+=rij[p].Deviation()/rij[p].mean;
  return rij.empty() ? 0.0 : sum/rij.size();
}

void MDAnalysis::WriteStatistics(ostream& out) const
{
  const char* name[6]={"temperature_K","kinetic_Eh","potential_Eh","total_Eh","conserved_Eh","mean_distance_A"};
  const RunningStat* s[6]={&temperature,&kinetic,&potential,&total,&conserved,&mean_distance};
  out << "quantity,steps,mean,deviation,minimum,maximum\n" << setprecision(16);
  for (int k=0;k<6;k++)
    out << name[k] << ',' << s[k]->n << ',' << s[k]->mean << ',' << s[k]->Deviation() << ',' << s[k]->minimum << ',' << s[k]->maximum << '\n';
  out << "lindemann," << temperature.n << ',' << Lindemann() << ",,,\n";
}

void MDAnalysis::WriteRDF(ostream& out) const
{
  out << "r_A,count,fraction,fraction_per_A,g_sphere\n" << setprecision(16);
  const double pairs=(double)frames*rdf_i.size();
  for (size_t b=0;b<histogram.size();b++)
  {
    const double lo=b*rdf_width,hi=min((b+1)*rdf_width,rdf_max);   // the last shell ends at rmax
    const double fraction=pairs>0.0 ? histogram[b]/pairs : 0.0;
    out << 0.5*(lo+hi) << ',' << histogram[b] << ',' << fraction << ',' << fraction/(hi-lo) << ','
        << fraction*pow(rdf_max,3)/(pow(hi,3)-pow(lo,3)) << '\n';
  }
}
