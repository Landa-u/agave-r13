/*
This file is part of Agave software.

Operational electronic real-time ADFT driver.
First implementation: adiabatic local ADFT + self-consistent midpoint Magnus propagator.
*/
#ifndef AGV_RTADFT_H
#define AGV_RTADFT_H

#include <string>

class QM;
class System;

class RTADFT
{
  public:
    enum FieldType { FIELD_NONE=0, FIELD_KICK=1, FIELD_GAUSSIAN=2 };

    RTADFT(QM*);

    QM* qm;
    System* sys;

    bool Setup(void);
    bool Step(void);
    bool Run(int,const char*);
    bool Ready(void) const;
    long long SignChanges(void) const;   // cambio neto maximo de puntos con densidad ajustada < MINRHO
    bool LastInnerConverged(void) const;
    void Dipole(double*) const;
    double ParticleNumber(void) const;
    double InitialDipole(int) const;

    void SetTimeStepAttoseconds(double);
    void SetInnerMaxIterations(int);
    void SetFockTolerance(double);
    void SetEnergyTolerance(double);
    void SetFieldNone(void);
    void SetFieldKick(double,double,double);
    void SetFieldGaussian(double,double,double,double,double,double);

    double Energy(void) const;
    double Field(int) const;
    double MaximumHermiticityError(void) const;
    double MaximumIdempotencyError(void) const;
    double MaximumImaginaryTraceError(void) const;
    double TotalTime(void) const;
    double TimeStepAttoseconds(void) const;
    double FockTolerance(void) const;
    double EnergyTolerance(void) const;
    int InnerMaxIterations(void) const;
    int LastInnerIterations(void) const;
    double LastFockError(void) const;
    double LastEnergyError(void) const;
    double FieldFreeEnergy(void) const;
    double FieldCouplingEnergy(void) const;
    const char* FieldTypeName(void) const;
    const char* PropagatorName(void) const;

  protected:
    double energy;
    double field_free_energy;
    double field_coupling_energy;
    double rtt;
    double rtstep;
    double fock_tolerance;
    double energy_tolerance;
    double field_amplitude[3];
    double field[3];
    double initial_dipole[3];
    double gaussian_center_au;
    double gaussian_sigma_au;
    double gaussian_omega_au;
    double last_fock_error;
    double last_energy_error;
    int rtcycle;
    long long negative_reference=0,sign_changes=0;
    int inner_max_iterations;
    int last_inner_iterations;
    bool ready;
    bool last_inner_converged;
    FieldType field_type;

    void StoreReference(void);
    void RestoreReference(void);
    void EvaluateField(double,double*) const;
    void ComputeDipole(double*) const;
    double TotalParticleNumber(void) const;
};

#endif // AGV_RTADFT_H
