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
#ifndef AGV_PROPAGATORLEHMANN_H
#define AGV_PROPAGATORLEHMANN_H

#include <functional>
#include <iosfwd>
#include <string>
#include <utility>
#include <vector>

#include <Propagator.h>

// Phase C: exact Lehmann representation of the one-particle propagator of a
// single fermion species in an active space (full CI of N_p and N_p +- 1).
//
// Conventions:
// - H = sum_pq h_pq a+_ps a_qs + 1/2 sum_pqrs (pq|rs) a+_ps a+_rt a_st a_qs,
//   spin-free, real; (pq|rs) in chemist notation.
// - The input basis chi_mu may be non-orthogonal (metric S).  It is replaced by
//   canonical orthonormal orbitals phi_k = sum_mu X_mu,k chi_mu, X = U s^-1/2,
//   keeping metric eigenvalues s > metric threshold (dropped ones are reported).
// - Amplitudes x_k = <m|a+_k|i> (addition) or <n|a_k|i> (removal) are in phi.
//   Dyson orbital, contravariant: c = X x, so psi = sum_mu c_mu chi_mu.
//   Covariant amplitude <m|a+_mu|i> (a+_mu creates chi_mu) is S c.
//   Pole strength Z = x^T x = c^T S c (valid because c is contravariant).
// - Poles are exact energy differences: addition E_m(N+1)-E_i(N),
//   removal E_i(N)-E_n(N-1).  No Dyson equation is solved here.
// - Every eigenstate is built inside one S block of CSFs, so it is spin pure.
struct LehmannModel
{
  int norb=0;                  // basis functions
  std::vector<double> h;       // norb^2, row-major
  std::vector<double> g;       // norb^4, (pq|rs) at ((p*n+q)*n+r)*n+s
  std::vector<double> s;       // metric norb^2; empty = orthonormal basis
  double core_energy=0.0;      // constant added to every sector energy
};

struct LehmannTolerances
{
  double metric=1.0e-8;        // smallest kept eigenvalue of S; below -metric S is rejected
  double hermiticity=1.0e-12;  // H, S^2 and residue matrices
  double sum_abs=1.0e-10, sum_rel=1.0e-8;   // spectral sum rules
  double pole=1.0e-12;         // absolute: eigenpair residual and pole vs Rayleigh difference
  double spin=1.0e-10;         // |<S^2>-S(S+1)| and S^2 variance
};

struct LehmannState
{
  int nalpha=0, nbeta=0, two_s=0, root=0;   // root: rank inside its S block
  double energy=0.0;                        // eigenvalue + core_energy
  double eigenvalue=0.0;                    // of H without core_energy
  double rayleigh=0.0;                      // c^T H c without core_energy
  double s2=0.0, s2_variance=0.0, sz=0.0;
  double residual=0.0;                      // ||H c - eigenvalue c||
};

struct LehmannPole
{
  LehmannState final_state;
  double omega=0.0;                   // Hartree
  double strength=0.0;                // Z = x^T x
  std::vector<double> amplitude;      // x, orthonormal phi basis
  std::vector<double> contravariant;  // c = X x, input basis
  std::vector<double> covariant;      // S c, input basis
};

struct LehmannRoute
{
  RouteDefinition route;
  LehmannState initial;
  std::vector<LehmannPole> poles;     // final states of the requested multiplets
  std::vector<double> residue_sum;    // sum over ALL final states of x x^T
  double sum_rule_error=0.0;          // max |residue_sum - target|
  double sum_rule_scale=0.0;          // max |target|
  double selection_rule_error=0.0;    // strength outside S_f = S_i +- 1/2
  double residue_asymmetry=0.0;
  double number_error=0.0;            // |tr gamma_sigma - N_sigma|
  double initial_gap=0.0;             // to the next root of the same S
  double pole_error=0.0;              // max |Omega - (rho_m - rho_i)|, rho = Rayleigh quotients
  std::string status;                 // Certified | Warning | Failed
  std::vector<std::string> notes;
};

struct LehmannResult
{
  int basis_functions=0, orbitals=0, dropped=0;
  double min_metric_eigenvalue=0.0;
  double metric_condition=1.0;        // largest/smallest kept metric eigenvalue
  double precision_bound=0.0;         // eps*cond^2*max|h,g|: round-off of the projected integrals
  double hamiltonian_asymmetry=0.0, s2_asymmetry=0.0;
  double max_spin_error=0.0, max_s2_variance=0.0, max_residual=0.0, max_pole_error=0.0;
  double total_sum_rule_error=0.0;    // add+remove = I (orthonormal)
  double covariant_sum_rule_error=0.0;// add+remove = S (input basis)
  int total_pairs=0;                  // 0: total sum rules not evaluated, never certified
  std::vector<LehmannRoute> routes;
  std::string status;
  std::vector<std::string> notes;
};

// Model expressed in the m columns of X (n x m, row-major): h'=X^T h X,
// (pq|rs)' four-index transformed, S'=X^T S X (left empty if S is empty).
LehmannModel ProjectModel(const LehmannModel& model,const std::vector<double>& X,int m);
// Canonical orthogonalization X = U s^-1/2 (n x m) keeping s > tol.metric.
// Rejects a non-symmetric or indefinite (s < -tol.metric) metric and m == 0.
// w returns all eigenvalues, ascending.
bool CanonicalOrthogonalization(const std::vector<double>& S,int n,const LehmannTolerances& tol,
                                std::vector<double>& X,int& m,std::vector<double>& w,
                                std::string& error);
// True when the (offset, AO count) shells tile [0,n) exactly once, n > 0.
bool AOShellsCoverBasis(const std::vector<std::pair<int,int> >& shells,int n,std::string& error);
LehmannTolerances PropagatorTolerances(const PropagatorSettings&);
// Called when a stage starts ("MODEL", "FCI_SECTOR 2a1b", "SUM_RULES", "ETA_SCAN", "ACTIVE_SPACE 2");
// returning false cancels the run there.
typedef std::function<bool(const std::string&)> PropagatorStage;
// Given a table as it stands mid-run, in the format of its file: "poles" after every route
// solved, "active_space" after every size of the scan. Nothing is written for it.
typedef std::function<void(const std::string& table,const std::string& csv)> PropagatorPartial;
// Runs every READY route of plan.  Returns false only on invalid input or when
// stage cancels (error "CANCELLED"); numerical failures are reported through status fields.
bool RunLehmann(const LehmannModel& model,const PropagatorPlan& plan,
                const LehmannTolerances& tol,LehmannResult& result,std::string& error,
                const PropagatorStage& stage=PropagatorStage(),
                const PropagatorPartial& partial=PropagatorPartial());
// Largest distance (eV) from a strong pole of one space to the nearest strong pole of the other, both ways,
// route by route. A route with no strong pole in one of the two spaces has no shift: it is left out, not counted
// as infinite. -1: nothing compared (written as an empty cell). partial: some route has strong poles in only one of
// the two spaces (a route missing from one of them has none there), so the shift does not speak for every route.
double PoleShift(const LehmannResult& a,const LehmannResult& b,double cutoff,bool* partial=0);
// propagator_summary.txt: calculation data, certification and poles per route.
void WriteLehmannSummary(std::ostream& out,const PropagatorSettings& settings,
                         const LehmannResult& result);
// propagator_spectrum.csv: omega (eV) and one broadened column per route.
void WriteLehmannSpectrum(std::ostream& out,const PropagatorSettings& settings,
                          const LehmannResult& result);

// propagator_certification.csv: one row per route, with the criteria of the design (CONTRATO_GUI_U.md).
void WriteLehmannCertification(std::ostream& out,const LehmannResult& result,
                               const LehmannTolerances& tol,double capture_error);
// propagator_poles.csv: every reported pole of every route.
void WriteLehmannPoles(std::ostream& out,const LehmannResult& result,int active_orbitals);

#endif // AGV_PROPAGATORLEHMANN_H
