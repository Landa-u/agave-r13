#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

#include <Basis.h>
#include <Matrix.h>
#include <MulticomponentDIIS.h>
#include <Species.h>
#include <System.h>

using namespace std;

namespace
{

bool SolvePivoted(vector<double> &a,vector<double> &b,int n)
{
  for (int k=0;k<n;k++)
  {
    int pivot=k;
    double pmax=std::fabs(a[k*n+k]);
    for (int i=k+1;i<n;i++)
      if (std::fabs(a[i*n+k])>pmax)
      {
        pmax=std::fabs(a[i*n+k]);
        pivot=i;
      }
    if (pmax<1.0e-18 || !std::isfinite(pmax)) return false;
    if (pivot!=k)
    {
      for (int j=k;j<n;j++) std::swap(a[k*n+j],a[pivot*n+j]);
      std::swap(b[k],b[pivot]);
    }
    const double akk=a[k*n+k];
    for (int i=k+1;i<n;i++)
    {
      const double factor=a[i*n+k]/akk;
      a[i*n+k]=0.0;
      for (int j=k+1;j<n;j++) a[i*n+j]-=factor*a[k*n+j];
      b[i]-=factor*b[k];
    }
  }
  for (int i=n-1;i>=0;i--)
  {
    double rhs=b[i];
    for (int j=i+1;j<n;j++) rhs-=a[i*n+j]*b[j];
    if (std::fabs(a[i*n+i])<1.0e-18) return false;
    b[i]=rhs/a[i*n+i];
    if (!std::isfinite(b[i])) return false;
  }
  return true;
}

shared_ptr<Matrix> BuildResidual(Species *sp,int spin)
{
  if (!sp || !sp->basis || !sp->F[spin] || !sp->P[spin] || !sp->S)
    return shared_ptr<Matrix>();

  const int n=sp->basis->nco;
  shared_ptr<Matrix> residual(new Matrix(n,n));
  Matrix fp(n,n),fps(n,n),spm(n,n),spf(n,n);
  sp->F[spin]->Multiply(sp->P[spin],&fp,true);
  fp.Multiply(sp->S,&fps,true);
  sp->S->Multiply(sp->P[spin],&spm,true);
  spm.Multiply(sp->F[spin],&spf,true);
  for (int i=0;i<n;i++)
    for (int j=0;j<n;j++)
      (*residual)(i,j)=fps(i,j)-spf(i,j);
  return residual;
}
}

MulticomponentDIIS::MulticomponentDIIS()
  : enabled_(true), start_cycle_(3), max_history_(8),
    coefficient_limit_(20.0), regularization_(1.0e-12), current_cycle_(0),
    last_status_("not-used"), last_max_coefficient_(0.0), last_condition_proxy_(0.0)
{
}

void MulticomponentDIIS::Configure(bool enabled,int start_cycle,int max_history,
                                   double coefficient_limit,double regularization)
{
  enabled_=enabled;
  start_cycle_=std::max(1,start_cycle);
  max_history_=std::max(2,max_history);
  coefficient_limit_=std::max(1.0,coefficient_limit);
  regularization_=std::max(0.0,regularization);
  Reset();
}

void MulticomponentDIIS::Reset()
{
  history_.clear();
  current_cycle_=0;
  last_coefficients_.clear();
  last_status_="reset";
  last_max_coefficient_=0.0;
  last_condition_proxy_=0.0;
}

bool MulticomponentDIIS::Enabled() const { return enabled_; }
int MulticomponentDIIS::HistorySize() const { return (int)history_.size(); }
const vector<double>& MulticomponentDIIS::LastCoefficients() const { return last_coefficients_; }
const string& MulticomponentDIIS::LastStatus() const { return last_status_; }
double MulticomponentDIIS::LastMaxCoefficient() const { return last_max_coefficient_; }
double MulticomponentDIIS::LastConditionProxy() const { return last_condition_proxy_; }

shared_ptr<MulticomponentDIIS::Entry> MulticomponentDIIS::Snapshot(System *sys)
{
  if (!sys) return shared_ptr<Entry>();
  shared_ptr<Entry> entry(new Entry());
  for (size_t ispec=0;ispec<sys->species.size();ispec++)
  {
    Species *sp=sys->species[ispec];
    if (!sp || !sp->basis) continue;
    const int n=sp->basis->nco;
    for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
    {
      if (!sp->F[spin] || !sp->P[spin]) continue;
      shared_ptr<Matrix> f(new Matrix(n,n));
      f->Copy(sp->F[spin]);
      shared_ptr<Matrix> r=BuildResidual(sp,spin);
      if (!r) return shared_ptr<Entry>();
      entry->fock.push_back(f);
      entry->residual.push_back(r);
      entry->dimensions.push_back(n);
      entry->weights.push_back(sp->SpinWeight(spin));
    }
  }
  if (entry->fock.empty()) return shared_ptr<Entry>();
  return entry;
}

double MulticomponentDIIS::InnerProduct(const Entry& a,const Entry& b)
{
  if (a.residual.size()!=b.residual.size() || a.residual.empty())
    return std::numeric_limits<double>::infinity();
  if (a.weights.size()!=a.residual.size() || b.weights.size()!=b.residual.size())
    return std::numeric_limits<double>::infinity();
  double value=0.0,weight_sum=0.0;
  for (size_t ib=0;ib<a.residual.size();ib++)
  {
    if (a.dimensions[ib]!=b.dimensions[ib])
      return std::numeric_limits<double>::infinity();
    const int n=a.dimensions[ib];
    const int size=n*n;
    double block=0.0;
    for (int k=0;k<size;k++)
      block+=a.residual[ib]->values[k]*b.residual[ib]->values[k];
    if (std::fabs(a.weights[ib]-b.weights[ib])>1.0e-14 || a.weights[ib]<=0.0)
      return std::numeric_limits<double>::infinity();
    // Preserve the metric of the explicit alpha/beta representation.  A
    // restricted alpha block represents both physical spin channels, hence
    // enters with weight two rather than being treated as one of fewer blocks.
    value+=a.weights[ib]*block/double(size);
    weight_sum+=a.weights[ib];
  }
  return weight_sum>0.0 ? value/weight_sum : std::numeric_limits<double>::infinity();
}

double MulticomponentDIIS::GlobalResidualRMS(System *sys)
{
  shared_ptr<Entry> e=Snapshot(sys);
  if (!e) return std::numeric_limits<double>::infinity();
  const double norm2=InnerProduct(*e,*e);
  return norm2>=0.0 && std::isfinite(norm2) ? std::sqrt(norm2)
                                            : std::numeric_limits<double>::infinity();
}

vector<double> MulticomponentDIIS::BlockResidualRMS(System *sys)
{
  vector<double> values;
  shared_ptr<Entry> e=Snapshot(sys);
  if (!e) return values;
  for (size_t ib=0;ib<e->residual.size();ib++)
  {
    const int n=e->dimensions[ib];
    double sum2=0.0;
    for (int k=0;k<n*n;k++) sum2+=e->residual[ib]->values[k]*e->residual[ib]->values[k];
    values.push_back(std::sqrt(sum2/double(n*n)));
  }
  return values;
}

double MulticomponentDIIS::Push(System *sys,int cycle)
{
  current_cycle_=cycle;
  shared_ptr<Entry> entry=Snapshot(sys);
  if (!entry) return std::numeric_limits<double>::infinity();
  const double norm2=InnerProduct(*entry,*entry);
  const double rms=norm2>=0.0 ? std::sqrt(norm2)
                              : std::numeric_limits<double>::infinity();
  if (!enabled_) { last_status_="disabled"; return rms; }
  history_.push_back(entry);
  last_status_="stored";
  while ((int)history_.size()>max_history_) history_.erase(history_.begin());
  return rms;
}

bool MulticomponentDIIS::Extrapolate(System *sys,vector<double> *coefficients)
{
  last_coefficients_.clear();
  last_max_coefficient_=0.0;
  last_condition_proxy_=0.0;
  if (!enabled_) { last_status_="disabled"; return false; }
  if (current_cycle_<start_cycle_) { last_status_="before-start"; return false; }
  if (history_.size()<2) { last_status_="insufficient-history"; return false; }
  if (!sys) { last_status_="missing-system"; return false; }

  const int m=(int)history_.size();
  const int n=m+1;
  vector<double> a(n*n,0.0),rhs(n,0.0);
  double maxdiag=0.0;
  for (int i=0;i<m;i++)
    for (int j=0;j<m;j++)
    {
      const double bij=InnerProduct(*history_[i],*history_[j]);
      if (!std::isfinite(bij)) { last_status_="nonfinite-B"; return false; }
      a[i*n+j]=bij;
      if (i==j) maxdiag=std::max(maxdiag,std::fabs(bij));
    }
  double mindiag=std::numeric_limits<double>::infinity();
  for (int i=0;i<m;i++) mindiag=std::min(mindiag,std::fabs(a[i*n+i]));
  last_condition_proxy_=(mindiag>0.0 && std::isfinite(mindiag)) ? maxdiag/mindiag
                                                                : std::numeric_limits<double>::infinity();
  // B relativa a su mayor diagonal: con regularizacion absoluta, bajo R~1e-6 el DIIS solo promediaba los Fock y se estancaba
  if (maxdiag>0.0)
    for (int i=0;i<m;i++) for (int j=0;j<m;j++) a[i*n+j]/=maxdiag;
  for (int i=0;i<m;i++) a[i*n+m]=a[m*n+i]=-1.0;

  // si los coeficientes pasan del limite se amortiguan con mas regularizacion; borrar el historial dejaba al scf sin DIIS
  bool damped=false;
  // con residuos del orden del redondeo (<1e-11) B es ruido: ahi el shift domina y se promedia, extrapolarlo hacia oscilar la energia
  for (double shift=std::max(regularization_,maxdiag>0.0 ? 1.0e-22/maxdiag : 0.0);;shift=std::max(1.0e-12,10.0*shift))
  {
    vector<double> b(a);
    for (int i=0;i<m;i++) b[i*n+i]+=shift;
    std::fill(rhs.begin(),rhs.end(),0.0);
    rhs[m]=-1.0;
    last_status_="accepted";
    double sum=0.0,maxc=0.0;
    if (!SolvePivoted(b,rhs,n)) last_status_="singular";
    for (int i=0;i<m;i++) { sum+=rhs[i]; maxc=std::max(maxc,std::fabs(rhs[i])); }
    last_max_coefficient_=maxc;
    if (last_status_=="accepted" && !(std::fabs(sum-1.0)<=1.0e-6)) last_status_="coefficient-sum";
    if (last_status_=="accepted" && maxc>coefficient_limit_) last_status_="coefficient-limit";
    if (last_status_=="accepted") break;
    if (shift>1.0) return false;
    damped=true;
  }

  size_t iblock=0;
  for (size_t ispec=0;ispec<sys->species.size();ispec++)
  {
    Species *sp=sys->species[ispec];
    if (!sp || !sp->basis) continue;
    const int nbas=sp->basis->nco;
    for (int spin=0;spin<sp->ActiveSpinBlocks();spin++,iblock++)
    {
      if (!sp->F[spin] || iblock>=history_[0]->fock.size()) { last_status_="block-mismatch"; return false; }
      sp->F[spin]->SetZero();
      for (int ih=0;ih<m;ih++)
      {
        Matrix *src=history_[ih]->fock[iblock].get();
        if (!src || src->NRow()!=nbas || src->NCol()!=nbas) { last_status_="dimension-mismatch"; return false; }
        for (int k=0;k<nbas*nbas;k++)
          sp->F[spin]->values[k]+=rhs[ih]*src->values[k];
      }
      sp->F[spin]->Symmetrize();
    }
    sp->SynchronizeRestrictedSpin();
  }
  last_coefficients_.assign(rhs.begin(),rhs.begin()+m);
  last_status_=damped ? "accepted-damped" : "accepted";
  if (coefficients) coefficients->assign(rhs.begin(),rhs.begin()+m);
  return true;
}
