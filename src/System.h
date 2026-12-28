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
#ifndef AGV_SYSTEM_H
#define AGV_SYSTEM_H

#include <vector>
#include <string>
#include <iosfwd>

//#include <Parameter.h>
//#include <Matrix.h>

using namespace std;

class Array;
class Basis;
class Integrator;
class Matrix;
class Species;
class Structure;
class Symmetry;

static const double G_SOLVE_LIMIT=1.0e-9;   // sobre ella SolveGxb no es fiable

class System
{
  public:

    System(void);
    ~System();
    void ClearSCFData(void);
    void TouchFieldData(void);

    bool SetProtonBasisPlacement(const char*);
    bool SetQuantumHydrogens(const char*);
    bool SetQuantumHydrogens(const std::vector<std::string>&);
    bool SetHydrogenWavefunction(const char*);
    bool SetProtonFixedTemplate(const char*);
    const char* ProtonBasisPlacement() const;
    const char* QuantumHydrogensMode() const;
    const char* ProtonFixedTemplate() const;
    const char* HydrogenWavefunction() const;
    bool QuantumHydrogensAll() const;
    bool FixedProtonOnH() const;
    bool HydrogenModelActive() const;
    bool HydrogenHartreeProduct() const;
    bool HydrogenSlaterLocal() const;
    bool ValidateProtonConfiguration(const vector<Species*>&,string&);
    bool ResolveQuantumHydrogenOwners(string&);
    vector<int> QuantumHydrogenOwners() const;
    int GhostHydrogenCount() const;
    double TotalSystemCharge() const;
    bool WriteProtonBasisCenters(const char*,const string&) const;
    void WriteProtonSettings(std::ostream&) const;
    string preparation_error;

    Structure* mol;
    unsigned long field_revision;
    double *charges;
    //char fname[MAXSTR];
    Basis *auxis_unique;
    Symmetry *symmetry;
    Integrator *gaussi;
    Matrix *G;
    Matrix *GI;
    std::string auxiliary_basis_name;
    std::string auxiliary_library_path;
    std::string active_method;
    std::string active_epc_functional;
    double auxiliary_metric_threshold;
    bool g_refine=true;           // aplicar el refinamiento de SolveGxb; no con mermin
    double g_solve_error;         // mayor correccion relativa del ultimo refinamiento de SolveGxb
    double adpt_kernel_rho_min;   // ADPT_KERNEL_RHO_MIN: bajo ella f_xc se suaviza; 0 = apagado
    double g_threshold;
    std::string g_matrix_solver;
    bool certify_g_solver;
    int auxiliary_metric_rank;
    double auxiliary_metric_smallest_kept;
    double auxiliary_metric_largest;
    double g_matrix_condition;
    double g_reconstruction_error;
    long long metric_shell_pairs_evaluated;
    long long metric_integrals_evaluated;
    // Wall time spent evaluating the two-centre Coulomb metric integrals.
    // The metric is geometry dependent but cycle independent and is therefore
    // reported only on the first SCF cycle after System preparation.
    double metric_build_seconds;
    /*
    Matrix *GIS;
    vector<double> fx,fy,fz,fv;
    */
    vector<Species*> species;

    bool OnlyElectrons(void);
    bool PrepareForRT(void);
    bool PrepareForSCF(vector<Species*>,bool,bool=true);

    double Energy(void);

    //void EvaluateFittingCoefficients(void);
    void BuildFittingMatrix(Matrix*,Basis*);
    void FittingMatrix(void);
    void SetAuxiliaryBasis(const char*);
    void SetAuxiliaryMetricThreshold(double);
    bool SetGMatrixSolver(const char*);
    void SetGThreshold(double);
    void SetCertifyGSolver(bool);
    const char* AuxiliaryBasisName(void) const;
    const char* AuxiliaryLibraryPath(void) const;
    const char* GMatrixSolverName(void) const;
    double GThreshold(void) const;
    double LinearDependenceTolerance(void) const;
    bool CertifyGSolver(void) const;
    void SolveGxb(Array*);
    void Dipole(double*);
    void EvaluateCharges(char*,int,bool);
    void PrepareForLinearResponse(void);
    void ReadFile(const char*,const char*);
    void ReadAGV(const char*);
    void ReadD2K(const char*);
    //void ReadASC(const char *);
    void WriteFile(const char*,const char*);
    //void InvertSuper(Matrix,int);

    double GetAtomCharge(int);
    int FindSpeciesIndex(size_t) const;
    Species* FindSpecies(size_t) const;

  private:
    string proton_basis_placement;
    string quantum_hydrogens_mode;
    string proton_fixed_template;
    string hydrogen_wavefunction;
    vector<string> quantum_hydrogen_selectors;
    vector<int> quantum_hydrogen_owners;
    bool active_hydrogen_model;
};

#endif // AGV_SYSTEM_H
