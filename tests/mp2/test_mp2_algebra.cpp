#include <cmath>
#include <iomanip>
#include <iostream>
#include <cstring>
#include <vector>

#include <MP2Algebra.h>

int main()
{
  std::vector<double> occupied;
  occupied.push_back(-1.1);
  occupied.push_back(-0.7);
  std::vector<double> virtuals;
  virtuals.push_back(0.2);
  virtuals.push_back(0.9);
  const double transition[4]={0.20,0.07,-0.11,0.19};
  std::vector<double> eri(16);
  for (int i=0;i<4;i++) for (int j=0;j<4;j++)
    eri[i*4+j]=transition[i]*transition[j];

  const double unique=MP2Algebra::SameSpinUnique(eri,occupied,virtuals);
  const double full=MP2Algebra::SameSpinFullOrdered(eri,occupied,virtuals);
  const double distinguishable=MP2Algebra::Distinguishable(
    eri,occupied,virtuals,occupied,virtuals);

  double restricted_spatial=0.0;
  for (int i=0;i<2;i++) for (int j=0;j<2;j++)
    for (int a=0;a<2;a++) for (int b=0;b<2;b++)
    {
      const size_t ia=MP2Algebra::TransitionIndex(i,a,2);
      const size_t jb=MP2Algebra::TransitionIndex(j,b,2);
      const size_t ib=MP2Algebra::TransitionIndex(i,b,2);
      const size_t ja=MP2Algebra::TransitionIndex(j,a,2);
      const double direct=eri[ia*4+jb];
      const double exchange=eri[ib*4+ja];
      restricted_spatial+=(2.0*direct-exchange)*direct/
        (occupied[i]+occupied[j]-virtuals[a]-virtuals[b]);
    }
  const double spin_orbital=2.0*unique+distinguishable;

  const bool same_spin_ok=std::fabs(unique-full)<1.0e-13;
  const bool restricted_ok=std::fabs(restricted_spatial-spin_orbital)<1.0e-13;
  const bool quarter_guard=std::fabs(distinguishable)>1.0e-15 &&
    std::fabs(distinguishable-0.25*distinguishable)>1.0e-12;
  const bool diagnostic_ok=
    std::strcmp(MP2Algebra::PerturbativeStatus(0.2,0.1,0,1.0e-3,0.2,0.5),"PERTURBATIVE_OK")==0 &&
    std::strcmp(MP2Algebra::PerturbativeStatus(1.0e-4,0.1,0,1.0e-3,0.2,0.5),"NEAR_DEGENERATE")==0 &&
    std::strcmp(MP2Algebra::PerturbativeStatus(0.2,0.3,0,1.0e-3,0.2,0.5),"NEAR_DEGENERATE")==0 &&
    std::strcmp(MP2Algebra::PerturbativeStatus(0.2,0.6,0,1.0e-3,0.2,0.5),"NONPERTURBATIVE")==0 &&
    std::strcmp(MP2Algebra::PerturbativeStatus(0.0,0.0,1,1.0e-3,0.2,0.5),"DENOMINATOR_ZERO")==0;

  std::cout << std::setprecision(17)
            << "same_spin_unique=" << unique << "\n"
            << "same_spin_full_prefactor_1_4=" << full << "\n"
            << "distinguishable_prefactor_1=" << distinguishable << "\n"
            << "distinguishable_wrong_prefactor_1_4=" << 0.25*distinguishable << "\n"
            << "rmp2_spatial=" << restricted_spatial << "\n"
            << "spin_orbital_sum=" << spin_orbital << "\n"
            << "same_spin_counting=" << (same_spin_ok?"PASS":"FAIL") << "\n"
            << "distinguishable_factor_guard=" << (quarter_guard?"PASS":"FAIL") << "\n"
            << "rmp2_ump2_equivalence=" << (restricted_ok?"PASS":"FAIL") << "\n"
            << "perturbative_classifier=" << (diagnostic_ok?"PASS":"FAIL") << "\n";
  return (same_spin_ok && quarter_guard && restricted_ok && diagnostic_ok) ? 0 : 1;
}
