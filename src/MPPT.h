/*
This file is part of Agave software.

    Agave is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, version 3 of the License.
*/
#ifndef AGV_MPPT_H
#define AGV_MPPT_H

#include <iosfwd>
#include <string>
#include <vector>

class QM;
class Species;

struct MP2Configuration
{
  bool enabled;
  bool frozen_core;
  bool run_as_diagnostic;
  bool electronic_contact;
  bool protonic_contact;
  double denominator_zero;
  double denominator_warning;
  double amplitude_warning;
  double amplitude_nonperturbative;
  double amplitude_export_threshold;
  double sector_sum_tolerance;
  double counting_tolerance;
  double spin_tolerance;
  double contact_tolerance;
  double memory_limit_mb;
  long long maximum_export_rows;

  MP2Configuration();
};

// Conventional, post-SCF MP2 module.  It owns no SCF matrices: every
// transformation reads orbital coefficients and accumulates into local
// buffers.  R/U selection belongs to SCF because it determines the HF
// reference; this class records and audits the route actually obtained.
// Worst case over sectors and species of the last run, for one-shot views (Telemetry). -1: not evaluated.
struct MP2Diagnostics
{
  bool completed,certified,audit_pass;   // audit_pass: every sector passed the internal audit (sector sum, pair sum, counting)
  double energy,correlation;
  double min_denominator,max_amplitude,spin_contamination,sector_sum_error;
  long long below_warning,zero;
  std::string status,stability,reference_used;
};

class Species;
double SpinSquaredOf(Species*); // <S^2> of the single determinant of one species
class MPPT
{
  public:
    explicit MPPT(QM*);
    ~MPPT();

    QM *qm;
    MP2Configuration configuration;

    void SetEnabled(bool);
    bool Enabled(void) const;
    void SetFrozenCore(bool);
    void SetRunAsDiagnostic(bool);
    void SetContacts(bool,bool);
    bool SetThreshold(const char*,double);
    bool ThresholdsOrdered() const;   // cero<aviso y aviso<no perturbativa
    void SetMaximumExportRows(long long);

    // Execute after the final HF state.  Detailed tables are added to the
    // unified result archive; the separate readable output is
    // <base>_mp2_report.txt.
    bool Run(const char* output_base);
    void RequestCancel(void);
    bool CancellationRequested(void) const;
    bool EvaluateEnergy(double&,std::string&);
    double LastEnergy() const;
    bool LastRunCompleted(void) const;
    bool LastRunCertified(void) const;
    const char* LastStatus(void) const;
    const char* LastRoute(void) const;
    MP2Diagnostics LastDiagnostics(void) const;

    // Checkpoint v9 stores configuration only.  Amplitudes are rebuilt from
    // the saved HF reference, so stale MP2 data can never be reused.
    void WriteCheckpoint(std::ostream&) const;
    bool ReadCheckpoint(std::istream&,std::string* error=0);

    // Algebra-only self-test; it does not need a molecular System.
    static bool CountingSelfTest(std::ostream* report=0);

  private:
    struct Impl;
    Impl *impl;
    void ResetLastRun(void);
    bool RunInternal(const char*,bool);
};

// Full AO (mu nu|la si) of one species, chemist order, times charge^2.
bool SpeciesAOERI(Species*,std::vector<double>& eri,std::string& error);

#endif // AGV_MPPT_H
