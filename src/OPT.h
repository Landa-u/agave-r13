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
#ifndef AGV_OPT_H
#define AGV_OPT_H

#include <Matrix.h>
#include <GeometryConstraints.h>
#include <PRFO.h>
#include <memory>
#include <string>
#include <vector>
#include <iosfwd>

class Gradient;
class QM;
class Internals;
class System;
class Spin;

class OPT
{
  public:
    OPT(QM*);

    QM* qm;
    System* sys;

    // line-search and trust-region limits (keys OPT_ARMIJO, OPT_TRUST_MAX, OPT_TRUST_RMS), bohr for the trust radii
    double armijo=1.0e-4,trust_max=0.20,trust_rms=0.10;

    bool Converged(void);
    bool Stopped(void) const;
    const char* LastReason(void) const;

    // RFO / P-RFO en internas (claves OPT_HESSIAN, OPT_UPDATE, OPT_FOLLOW)
    std::string hessian_model,hessian_update;   // vacio: segun el metodo
    int follow_mode=1;                          // base 1, orden ascendente
    std::vector<double> follow_direction;       // cartesiana; manda sobre follow_mode
    bool IsRFO() const { return method=="RFO" || method=="PRFO"; }
    int NegativeEigenvalues() const { return prfo.negative; }

    void Step(void);
    void Setup(void);
    void SetMaxCycles(int);
    void SetMethod(const char*);
    void SetStep(double);
    void SetForceTolerances(double,double);
    void SetDisplacementTolerances(double,double);
    void SetOutputBase(const char*);
    int MaxCycles(void) const;
    void WriteSettings(std::ostream&) const;
    bool ReadSettings(std::istream&);
    // hessiano aprendido junto al checkpoint (<base>_opt_hessian.txt)
    bool WriteHessian(const std::string& file) const;
    std::string Theory() const;
    bool ReadHessian(const std::string& file,std::string& why);
    GeometryConstraints constraints;
    int Cycle() const { return cycle; }
    const std::string& OutputBase() const { return output_base; }
    double CurrentMaxForce() const { return current_max_force; }
    double CurrentRMSForce() const { return current_rms_force; }
    double MaxDisplacement() const { return last_max_displacement; }
    double RMSDisplacement() const { return last_rms_displacement; }
    // desplazamiento que juzga Step (el que llevo a esta geometria); -1 en el ciclo 1
    double JudgedMaxDisplacement() const { return judged_max_displacement; }
    double JudgedRMSDisplacement() const { return judged_rms_displacement; }
    double MaxForceTolerance() const { return max_force_tolerance; }
    double RMSForceTolerance() const { return rms_force_tolerance; }
    double MaxDisplacementTolerance() const { return max_displacement_tolerance; }
    double RMSDisplacementTolerance() const { return rms_displacement_tolerance; }
    void TransformMatrixBasis(Matrix*,bool,bool);

  protected:

    double energy;
    double current_max_force=0, current_rms_force=0;
    double error;
    double step_size;
    double max_force_tolerance;
    double rms_force_tolerance;
    double max_displacement_tolerance;
    double rms_displacement_tolerance;
    double last_max_displacement;
    double last_rms_displacement;
    double judged_max_displacement=-1.0,judged_rms_displacement=-1.0;
    int max_cycles;
    bool converged;
    bool stopped;
    std::string last_reason;
    std::string method;
    std::string output_base;
    std::vector<double> inverse_hessian;
    std::vector<double> previous_coordinates;
    std::vector<double> previous_gradient;
    std::vector< std::vector<double> > lbfgs_s;
    std::vector< std::vector<double> > lbfgs_y;
    std::vector<double> lbfgs_rho;
    bool have_quasi_newton_reference;
    int lbfgs_max_history;
    int quasi_newton_updates;
    bool model_active=false;
    bool model_seeded=false;   // H0^-1 de Lindh ya cargado

    int cycle;

    Gradient *gradient;

    PRFO prfo;
    std::shared_ptr<Internals> internals;
    std::vector<double> internal_hessian,internal_x,internal_g;
    std::vector<double> internal_x0;   // geometria con que se construyeron
    double internal_trust=0.1;
    void BuildInternals(const std::vector<double>&);
    bool PrepareRFO(const std::vector<double>&,const std::vector<double>&,std::string&);
    bool RFOMove(const std::vector<double>&,std::vector<double>&,double&,std::string&);

    void Move(void);
    void ResetQuasiNewton(int);
    void SeedModelHessian(const std::vector<double>&);
    void UpdateQuasiNewton(const std::vector<double>&,const std::vector<double>&);
    void BuildDirection(const std::vector<double>&,std::vector<double>&);
    void WriteStepArtifacts(bool,const std::string&);
};

#endif // AGV_OPT_H
