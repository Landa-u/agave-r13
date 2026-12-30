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
#ifndef AGV_ADFT_H 
#define AGV_ADFT_H

#include <DFT.h>
#include <string>
#include <vector>

class QM;
class System;
class Vector;

class ADFT : public DFT
{
  public:
    ADFT(QM*);
    ADFT(System*);

    double exc;
    double ex;   // exchange energy contribution
    double ec;   // correlation energy contribution
    long long negative_points=0;   // densidad ajustada de espin < MINRHO: xc nulo
    // Decomposition infrastructure shared by present LDA and future e-p/p-p functionals.
    vector<double> ex_species;
    vector<double> ec_same_species;
    vector< vector<double> > ec_pair;
    vector<double> epc_species;
    // Exclusive physical timers populated by PotentialAndEnergy().  Pair
    // work is divided equally between its two participating species.
    vector<double> time_grid_exchange_species;
    vector<double> time_grid_correlation_species;
    vector<double> time_grid_epc_species;
    vector<double> time_z_solve_species;
    vector<long long> grid_exchange_evaluations;
    vector<long long> grid_correlation_evaluations;
    vector<long long> grid_epc_evaluations;
    // Term-resolved analytical local-gradient audit. Components are flattened
    // as [3*atom+xyz] and sum exactly to the local grid contribution returned
    // to Gradient::EvaluateAnalytical().
    vector<double> local_gradient_exchange;
    vector<double> local_gradient_correlation;
    vector<double> local_gradient_epc;
    double time_gradient_exchange;
    double time_gradient_correlation;
    double time_gradient_epc;
    double time_gradient_grid_common;
    double time_gradient_grid_total;
    // Variational Coulomb fitting decomposition in the common auxiliary basis.
    double fitted_coulomb_total;
    double epc_energy;
    // Robust Coulomb-fit min/max diagnostics at fixed one-particle density.
    double minmax_lower;
    double minmax_upper;
    double minmax_gap;
    double fitting_residual_rms;
    // Residuals of the total projected potential equations
    // G z^s_total = b^s_xc + b^s_epc, normalized by sqrt(Naux).
    double total_z_residual_e;
    double total_z_residual_p;
    std::string epc_functional_name;
    bool epc_available;
    vector<double> fitted_coulomb_self;
    vector< vector<double> > fitted_coulomb_pair;
    QM *qm;
    System *sys;

    //void EvaluateAuxiliaryDensities(System*,double,double,double,double*,double**);
    void PotentialAndEnergy(void);
    bool SetEPCFunctional(const char*);
    bool EPCReady(void) const;
    void EvaluateFittedCoulombEnergy(void);
    std::vector<double> GlobalChargeCoefficients(void) const;
    void EvaluateMinMaxDiagnostics(const std::vector<double>& old_charge_coefficients);
    bool EvaluateLocalFunctionalExplicitGradient(std::vector<Vector*>&);
    void KernelMatrix(Matrix*,size_t,size_t,size_t,size_t);
    void DensityGradient(size_t is,double x,double y,double z,double *d,double *dn);
};

#endif // AGV_ADFT_H
