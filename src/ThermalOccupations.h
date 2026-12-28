/*
This file is part of Agave software.

Finite-temperature electronic occupations and thermodynamic bookkeeping.
M0-M2: occupations / chemical potentials.
M3+: entropy and ensemble-specific thermodynamic potentials are consumed by SCF.
*/
#ifndef AGV_THERMAL_OCCUPATIONS_H
#define AGV_THERMAL_OCCUPATIONS_H

#include <vector>

class Species;

class ThermalOccupations
{
  public:
    enum Ensemble
    {
      DISABLED = 0,
      MACROCANON = 1, // fixed chemical potential(s), grand canonical
      CANON_FD = 2,   // pseudo-canonical: FD occupations with N constraint
      CANONICO = 3,   // strict canonical partition function; reserved/future
      // Backward-compatible internal names from M0-M2.
      FIXED_CHEMICAL_POTENTIAL = MACROCANON,
      FIXED_PARTICLE_NUMBER = CANON_FD
    };

    enum SpinConstraint
    {
      FIXED_MAGNETIZATION = 0, // spin channels constrained independently
      FREE_MAGNETIZATION = 1  // only total N fixed (CANON_FD), or common mu (MACROCANON)
    };

    ThermalOccupations(void);

    void SetEnabled(bool);
    void SetTemperature(double kelvin);
    void SetEnsemble(Ensemble);
    void SetSpinConstraint(SpinConstraint);
    void SetChemicalPotential(double mu_alpha,double mu_beta);
    void SetChemicalPotentialTolerance(double);
    double ChemicalPotentialTolerance(void) const;

    bool Enabled(void) const;
    bool Requested(void) const;
    bool StrictCanonicalAvailable(void) const;
    double Temperature(void) const;
    double Beta(void) const;
    Ensemble GetEnsemble(void) const;
    SpinConstraint GetSpinConstraint(void) const;
    double ChemicalPotential(int spin) const;
    double ParticleError(int spin) const;
    double OccupationSumStored(int spin) const;
    double Entropy(int spin) const;          // Hartree / kelvin
    double TotalEntropy(void) const;         // Hartree / kelvin
    double Magnetization(void) const;        // N_alpha - N_beta
    bool ParticleConstraintAppliesPerSpin(void) const;
    bool ParticleConstraintAppliesTotal(void) const;

    // Update electronic occupations after diagonalization.
    // MACROCANON: uses supplied mu values; N is an ensemble average.
    // CANON_FD + fixed magnetization: solves sum_i f_i=N_spin per spin.
    // CANON_FD + free magnetization: solves one common mu for total N.
    // CANONICO is intentionally unavailable until exact-N recurrence is implemented.
    bool UpdateElectronicSpecies(Species*);

    static double Fermi(double epsilon,double mu,double beta);
    static double OccupationSum(const double *epsilon,int n,double mu,double beta);
    static bool SolveChemicalPotential(const double *epsilon,int n,double target,
                                       double beta,double tolerance,double *mu);

  private:
    bool enabled;
    double temperature;
    double beta;
    Ensemble ensemble;
    SpinConstraint spin_constraint;
    double chemical_potential[2];
    double particle_error[2];
    double occupation_sum[2];
    double entropy[2];
    double mu_tolerance;

    double EntropyFromOccupations(Species*,int) const;
    bool SolveCommonChemicalPotential(Species*,double target,double *mu) const;
};

#endif
