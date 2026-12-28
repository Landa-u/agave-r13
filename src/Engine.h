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
#ifndef AGV_ENGINE_H
#define AGV_ENGINE_H

#include <Gradient.h>
#include <string>
#include <utility>
#include <vector>

class QM;

// Energy + gradient contract (docs/CONTRATO_ENERGIA_GRADIENTE.md).
// Hartree, bohr, hartree/bohr.  Coordinates and gradient: 3*Natom, atom-major.
struct EnergyGradient
{
  bool ok=false;
  std::string failure;                                  // why ok is false (setup_failed, scf_not_converged: ..., ...)
  double energy=0.0;                                    // the energy whose gradient is returned
  std::vector< std::pair<std::string,double> > terms;   // breakdown; sums to energy
  std::vector<double> gradient;                         // empty when not requested
  std::vector<double> dipole;                           // a.u., only when Engine::want_dipole
  std::vector<double> polar;                            // a.u. 3x3, only when want_polar
  bool gradient_complete=false;                         // false: term_status names the omitted terms
  std::vector<GradientTermStatus> term_status;
};

// Additive term (dispersion, wall, bias): energy and gradient together.
class EnergyTerm
{
  public:
    virtual ~EnergyTerm() {}
    virtual const char* Name(void) const = 0;
    // Returns the energy and, when g is not null, adds its gradient to g.
    virtual double Add(const std::vector<double>& x,std::vector<double>* g) = 0;
};

// One call for every consumer (OPT, MD, scans, frequencies); method-blind.
class Engine
{
  public:
    virtual ~Engine() {}
    virtual int Natom(void) const = 0;
    virtual void Coordinates(std::vector<double>&) const = 0;
    bool Evaluate(const std::vector<double>& x,bool want_gradient,EnergyGradient& out);
    std::vector<EnergyTerm*> terms;   // not owned
    bool want_dipole=false;           // fill EnergyGradient::dipole (QM engine)
    int want_polar=0;                 // polarizability: 1 ADPT, 2 finite field

  protected:
    virtual bool Base(const std::vector<double>& x,bool want_gradient,EnergyGradient& out) = 0;
};

// The SCF of AGAVE (HF, ADFT, every quantum species) with MP2 on top when enabled.
class QMEngine : public Engine
{
  public:
    QMEngine(QM*);
    int Natom(void) const;
    void Coordinates(std::vector<double>&) const;
    // Start from the previous geometry's converged Fock matrices (MD, small steps).
    // Off by default: with large steps the core guess is the safer start.
    bool warm_start=false;
    int LastSCFCycles(void) const;
    // residuo mas estricto mientras se derivan dipolos; 0 = vuelve al de la entrada
    double TightenResidual(double tol);   // devuelve el residuo en uso

  protected:
    bool Base(const std::vector<double>& x,bool want_gradient,EnergyGradient& out);
    QM* qm;
    double input_residual=0.0;   // >0: el residuo esta apretado
    bool stale=false;   // the SCF was perturbed by the polarizability
    bool Solve(const std::vector<double>& x,std::string& failure);
    bool Polarizability(const std::vector<double>& x,EnergyGradient& out);
};

#endif // AGV_ENGINE_H
