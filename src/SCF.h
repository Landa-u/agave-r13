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
#ifndef AGV_SCF_H
#define AGV_SCF_H

#include <memory>
#include <fstream>
#include <vector>
#include <string>

#include <Parameter.h>

using namespace std;

class QM;
class System;
class MulticomponentDIIS;
class Matrix;
class Species;
class ThermalOccupations;

class SCF
{
  public:
    SCF(QM*);
    ~SCF();

    QM *qm;
    System *sys;
    char method[MAXSTR];

    void ChangeMethod(const char*);
    //void Dipole(double*);
    void Guess(void);
    void Setup(bool);
    void EnableRT(bool);
    void SetTolerance(double);
    void SetMixing(double);
    void SetDensityTolerance(double);
    void SetResidualTolerance(double);
    void SetFitTolerance(double);
    void SetMinMaxTolerance(double);
    void SetStreak(int n){if(n>=1)convergence_streak_required=n;}
    void SetStagnation(int n){if(n>=0)stag_window=n;}
    int Stagnation(void) const {return stag_window;}
    int Streak(void) const {return convergence_streak_required;}
    // matrix certification limits (keys ORTHONORMALITY_/IDEMPOTENCY_/SYMMETRY_TOLERANCE, SPIN_CONTAMINATION_TOLERANCE)
    double orthonormality_tolerance=1.0e-7,idempotency_tolerance=1.0e-5,symmetry_tolerance=1.0e-9,spin_contamination_tolerance=0.05;
    // MATRIX_DIAGNOSTICS CYCLE: worst orthonormality, idempotency and symmetry errors are evaluated and recorded every cycle (FINAL: at the end only).
    bool matrix_per_cycle=false;
    // Worst error over species and spin blocks; returns false when idempotency does not apply (thermal electrons). Cached for the current cycle.
    bool MatrixErrors(double& orth,double& idem,double& sym) const;
    // <S^2> of the single determinant of species is and its S(S+1); false when the species has no such determinant.
    bool SpinSquared(size_t is,double& value,double& expected) const;
    // Largest |<S^2>-S(S+1)| over the species (-1: none applies); detail lists every species.
    double WorstSpinContamination(std::string& detail) const;
    void SetFockDamping(bool);
    void SetDIIS(bool);
    void SetDIISStart(int);
    void SetDIISSize(int);
    void SetScreening(bool,double);
    void SetParallelIntegrals(bool);
    void SetProtonExactExchange(bool);
    bool SetProtonExchangeModel(const char*);
    bool SetProtonCorrelationModel(const char*);
    bool SetReferenceMode(const char*);
    const char* ReferenceModeName(void) const;
    bool ValidateReferenceSelection(const vector<Species*>&,string&) const;
    void SetMaxCycles(int);
    void SetMermin(bool);
    void SetMerminTemperature(double);
    void SetMerminEnsemble(const char*);
    void SetMerminChemicalPotential(double,double);
    void SetMerminMuTolerance(double);
    void SetMerminParticleTolerance(double);
    double MerminMuTolerance(void) const;
    double MerminParticleTolerance(void) const;
    void SetMerminSpinConstraint(const char*);
    void Step(void);
    void BuildFock(void);
    void CheckStability(void);
    int stability=0;          // SCF_STABILITY: 0 off, 1 check, 2 follow
    int stability_every=0;    // SCF_STABILITY_EVERY: hessiano cada n ciclos
    int stability_follows=0;
    bool proton_roks=false;   // PROTON_REFERENCE ROKS; sin la clave los protones van en U
    std::string stability_status;   // ultimo analisis: vacio si no se evaluo
    double stability_lowest=0.0;
    bool HessianAvailable(const char** why) const;
    bool HessianAnalysis(bool final);
    void OrbitalStep(void);
    void Canonicalize(void);
    void ResetOrbitalQN(void);
    bool QuasiNewtonActive(void) const;
    std::shared_ptr<struct OrbitalQN> orbital_qn;
    // void NewDensity(void);
    void SeekConvergence(void);
    void SetPBC(bool);

    bool Converged(void);
    // configuracion del reintento en curso; "" con las del usuario
    const char* RetryName(void) const;
    // claves LEVEL_SHIFT, SMEAR (Eh, 0 apagado) y SCF_RESCUE
    double level_shift=0.0,smear_width=0.0;
    bool rescue=true;
    bool Fractional(void) const;   // smear dejo ocupaciones fraccionarias
    std::string AufbauWarning(void) const;   // "" si es aufbau o no hubo shift
    std::string HalfFilledWarning(void) const;   // solo informa
    void PrintSmearing(std::ostream&) const;

    double Energy(void);
    double PhysicalEnergy(void) const;
    double OptimizationEnergy(void) const;   // A=E-TS con Mermin, E sin Mermin
    double BuildRTFock(const double*);
    double Error(void);
    double DensityError(void);
    double Tolerance(void);
    double DensityTolerance(void);
    double ResidualTolerance(void);
    double FitTolerance(void) const;
    double MinMaxTolerance(void) const;
    double ResidualError(void);
    double BlockResidualError(void) const {return residual_error_max;}
    int StreakCount(void) const {return convergence_streak;}
    double MaximumBlockResidualRMS(void) const;
    double MaximumElementCommutator(void) const;
    bool DIISEnabled(void);
    int DIISStart(void) const;
    int DIISSize(void) const;
    bool FockDampingEnabled(void) const;
    bool ScreeningEnabled(void);
    double ScreeningTolerance(void);
    bool ParallelIntegrals(void);
    bool ProtonExactExchange(void);
    const char* ProtonExchangeModel(void) const;
    const char* ProtonCorrelationModel(void) const;
    double Mixing(void);
    int Cycle(void);
    int MaxCycles(void);
    bool MerminEnabled(void) const;
    double MerminTemperature(void) const;
    const char* MerminEnsembleName(void) const;
    double MerminChemicalPotential(int) const;
    const char* MerminSpinConstraintName(void) const;
    double MerminEntropy(void) const;
    double MerminFreeEnergy(void) const;
    double MerminGrandPotential(void) const;
    double ThermodynamicPotential(void) const;
    bool propagated=false;   // rt cambio la densidad: ya no es la estacionaria
    int PotentialKind(void) const;   // 0: E, 1: A, 2: omega
    const char* PotentialSymbol(void) const { static const char* s[3]={"E","A","Omega"}; return s[PotentialKind()]; }
    double ActiveMixing(void) const { return active_mixing; }
    const std::string& DIISEvent(void) const { return diis_event; }
    double ScreenedPercent(void) const;   // -1: nada evaluado
    int ROKSShiftCycle(void) const;   // -1: no es ROKS; 0: nunca activo
    double ParticleError(void) const;   // mayor |N-N0|; -1 si no aplica
    double ParticleTolerance(void) const { return mermin_particle_tolerance; }
    double ThermodynamicError(void) const;
    double MerminAverageParticles(int) const;
    double MerminMagnetization(void) const;
    bool Failed(void);
    const char* FailureReason(void);
    const vector<double>& EnergyHistory(void) const;
    const vector<double>& ErrorHistory(void) const;
    const vector<double>& DensityHistory(void) const;
    const vector<double>& ResidualHistory(void) const;
    const vector<double>& MaximumResidualHistory(void) const;
    const vector<double>& FitHistory(void) const;
    const vector<double>& MinMaxHistory(void) const;
    void WriteEnergyReport(bool=true);
    void WriteTimingReport(void);
    void WriteEnergyTermTimingReport(void);
    void WriteHydrogenReports(void);
    // Writes a self-contained copy of the physical per-term timing table to
    // a visualization checkpoint.  The table is informational: loading a
    // checkpoint never reuses old wall times as live timers.
    void WriteCheckpointTiming(std::ostream&) const;
    void RestoreCheckpointTiming(const vector<string>&);
    void RestoreThermodynamicState(double,double,double);
    bool SaveResults(const char*);
    void RestoreVisualizationState(double,bool,int,bool,const char*);
    const char* SpeciesLabel(size_t type) const;

    bool print;

  protected:

    bool rt;

    double mixing;
    double energy;
    double entropy;
    double free_energy;
    double grand_potential;
    double thermodynamic_potential;
    double thermodynamic_error;
    double density_error;
    double density_error_max;
    double density_tolerance;
    double residual_error;
    double residual_error_max;
    double residual_element_max;
    double residual_tolerance;
    double fit_tolerance;
    double minmax_tolerance;
    double mermin_particle_tolerance;
    double previous_residual;
    double active_mixing;
    bool positron_hold=false;
    void ScalePositron(double f);
    int roks_shift_cycle=0;
    double error;
    double tolerance;
    int cycle;
    int max_cycles;
    int convergence_streak;
    int convergence_streak_required;
    bool certification_mode;
    bool certified;
    int diis_cooldown;
    bool diis_enabled;
    bool fock_damping_enabled;
    int diis_start;
    int diis_size;
    bool diis_used;
    std::string diis_event;
    bool energy_pass;
    bool global_residual_pass;
    bool block_residual_pass;
    bool density_guard_pass;
    bool matrix_diagnostics_pass;
    bool adft_fit_pass;
    bool adft_minmax_pass;
    bool screening_enabled;
    double screening_tolerance;
    bool parallel_integrals;
    bool proton_exact_exchange;
    char proton_exchange_model[MAXSTR];
    char proton_correlation_model[MAXSTR];
    char reference_mode[8];
    long long quartets_evaluated;
    long long quartets_screened;
    long long three_center_fit_triples;
    long long three_center_fock_triples;
    long long three_center_fit_integrals;
    long long three_center_fock_integrals;
    long long metric_shell_pairs;
    long long metric_integrals;
    long long proton_exchange_quartets;
    long long hf_coulomb_exchange_quartets;
    MulticomponentDIIS *diis;
    ThermalOccupations *thermal;
    bool failed;
    char failure_reason[MAXSTR];
    vector<double> energy_history;
    vector<double> thermodynamic_history;
    vector<double> entropy_history;
    vector<double> free_energy_history;
    vector<double> grand_potential_history;
    vector<double> error_history;
    vector<double> density_history;
    vector<double> residual_history;
    vector<double> residual_max_history;
    vector<double> fit_history;
    vector<double> minmax_history;
    // Exact per-term rows belonging to this SCF/checkpoint.  Keeping these
    // in memory prevents an unrelated scf_energy_term_timing.csv in the
    // working directory from contaminating a saved checkpoint.
    vector<string> checkpoint_timing_rows;
    vector<Matrix*> previous_working_fock;

    double time_density;
    double time_fitting;
    double time_core;
    double time_xc;
    double time_two_particle;
    double time_three_center_fock;
    double time_proton_exchange;
    double time_hf_four_center;
    double time_energy_checks;
    double time_diagonalization;
    double time_reporting;
    double time_total;
    double time_diis;
    double time_kinetic_energy;
    double time_external_energy;
    vector<double> time_diagonalization_species;

    bool FinalMatrixDiagnosticsPass(void) const;
    mutable int matrix_cache_cycle=-1;
    mutable double matrix_orth=0,matrix_idem=0,matrix_sym=0;
    mutable bool matrix_idem_seen=false;
    void ClearWorkingFockHistory(void);
    bool ApplyFockDamping(double alpha);
    bool UpdateThermalOccupations(void);
    void ConfigureSpinSymmetry(void);
    void StoreWorkingFock(void);
    void WriteProtonAffinityAudit(const char*);

    // 0 usuario; luego, segun Retry(): smear, shift, ocupaciones, DIIS, mezcla
    enum { USER,SHIFT,SMEAR,SMEAR_SHIFT,DENSITY_MIX,DIIS_NONE,SLOW,NCONFIG };
    int retry_config=USER,retry_next=-1,retry_best=-1;
    bool retry_rerun=false;
    int stag_window=100;        // ciclos sin mejora para pasar al rescate; 0 lo apaga
    double stag_best=99999.0;   // mejor residuo del intento
    int stag_cycle=0;           // ciclo de esa mejora
    double retry_phi=0.0;
    int retry_loose=-1;           // intento sin certificar de menor Phi
    double retry_loose_phi=0.0,retry_user_phi=0.0;
    vector<vector<double> > mix_in,mix_res;   // historia de anderson sobre P
    double density_gap=0.0;                   // |P de F nueva - P previa|
    vector<double> ElectronDensity(void) const;
    void MixDensity(const vector<double>&);
    bool DIISNow(void) const {return diis_enabled && retry_config!=DIIS_NONE && !DampedDensity();}
    double MixingNow(void) const {return retry_config==SLOW?0.1:mixing;}
    double SmearNow(void) const;
    double ShiftNow(void) const;
    bool DampedDensity(void) const {return retry_config==DENSITY_MIX || SmearNow()>0.0;}
    bool NewOccupations(void);
    void ConfigureDIIS(void);
    void Retry(void);
    void Restart(int);
};

#endif // AGV_SCF_H
