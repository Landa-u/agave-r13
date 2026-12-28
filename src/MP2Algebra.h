/*
This file is part of Agave software.

    Agave is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, version 3 of the License.
*/
#ifndef AGV_MP2ALGEBRA_H
#define AGV_MP2ALGEBRA_H

#include <cmath>
#include <vector>

// Small, dependency-free MP2 counting kernels.  The matrix contains
// (ia|jb), indexed by transition ia first and transition jb second.  These
// routines deliberately expose both complete ordered sums and unique-pair
// sums so unit tests can detect factors of two and four independently of the
// integral engine.
namespace MP2Algebra
{
inline size_t TransitionIndex(int i,int a,int nvir)
{ return size_t(i)*size_t(nvir)+size_t(a); }

inline double Integral(const std::vector<double>& eri,size_t ntransition,
                       int i,int a,int j,int b,int nvir)
{
  return eri[TransitionIndex(i,a,nvir)*ntransition+
             TransitionIndex(j,b,nvir)];
}

inline double SameSpinUnique(const std::vector<double>& eri,
                             const std::vector<double>& occupied,
                             const std::vector<double>& virtuals)
{
  const int no=int(occupied.size()),nv=int(virtuals.size());
  const size_t nt=size_t(no)*size_t(nv);
  if (eri.size()!=nt*nt) return std::nan("");
  double energy=0.0;
  for (int i=0;i<no;i++) for (int j=i+1;j<no;j++)
    for (int a=0;a<nv;a++) for (int b=a+1;b<nv;b++)
    {
      const double antisym=Integral(eri,nt,i,a,j,b,nv)-
                           Integral(eri,nt,i,b,j,a,nv);
      const double denominator=occupied[i]+occupied[j]-virtuals[a]-virtuals[b];
      energy+=antisym*antisym/denominator;
    }
  return energy;
}

inline double SameSpinFullOrdered(const std::vector<double>& eri,
                                  const std::vector<double>& occupied,
                                  const std::vector<double>& virtuals)
{
  const int no=int(occupied.size()),nv=int(virtuals.size());
  const size_t nt=size_t(no)*size_t(nv);
  if (eri.size()!=nt*nt) return std::nan("");
  double energy=0.0;
  for (int i=0;i<no;i++) for (int j=0;j<no;j++)
    for (int a=0;a<nv;a++) for (int b=0;b<nv;b++)
    {
      const double antisym=Integral(eri,nt,i,a,j,b,nv)-
                           Integral(eri,nt,i,b,j,a,nv);
      const double denominator=occupied[i]+occupied[j]-virtuals[a]-virtuals[b];
      energy+=0.25*antisym*antisym/denominator;
    }
  return energy;
}

inline double Distinguishable(const std::vector<double>& eri,
                              const std::vector<double>& occupied_a,
                              const std::vector<double>& virtual_a,
                              const std::vector<double>& occupied_b,
                              const std::vector<double>& virtual_b)
{
  const int noa=int(occupied_a.size()),nva=int(virtual_a.size());
  const int nob=int(occupied_b.size()),nvb=int(virtual_b.size());
  const size_t nta=size_t(noa)*size_t(nva),ntb=size_t(nob)*size_t(nvb);
  if (eri.size()!=nta*ntb) return std::nan("");
  double energy=0.0;
  for (int i=0;i<noa;i++) for (int a=0;a<nva;a++)
    for (int j=0;j<nob;j++) for (int b=0;b<nvb;b++)
    {
      const double value=eri[TransitionIndex(i,a,nva)*ntb+
                             TransitionIndex(j,b,nvb)];
      const double denominator=occupied_a[i]+occupied_b[j]-
                               virtual_a[a]-virtual_b[b];
      energy+=value*value/denominator;
    }
  return energy;
}

inline const char* PerturbativeStatus(double minimum_absolute_denominator,
                                      double maximum_absolute_amplitude,
                                      long long zero_denominators,
                                      double denominator_warning,
                                      double amplitude_warning,
                                      double amplitude_nonperturbative)
{
  if (zero_denominators>0) return "DENOMINATOR_ZERO";
  if (maximum_absolute_amplitude>=amplitude_nonperturbative) return "NONPERTURBATIVE";
  if (minimum_absolute_denominator<denominator_warning ||
      maximum_absolute_amplitude>=amplitude_warning) return "NEAR_DEGENERATE";
  return "PERTURBATIVE_OK";
}
}

#endif
