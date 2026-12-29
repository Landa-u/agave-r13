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
#ifndef AGV_SPECIES_H
#define AGV_SPECIES_H

#include <vector>
#include <string>

#include <Parameter.h>

using namespace std;

class ECP;
class Array;
class Basis;
class ComplexMatrix;
class Matrix;
class Structure;
class System;

// Electronic BASIS library the engine reads (AGAVE_BASIS, ./BASIS, ...).
const char* AgaveBasisLibraryPath();

// estados excitados de la ultima corrida td-dft: orbitales y amplitudes x,y
struct ExcitedStates
{
  int no=0,nv=0,nbas=0,run=0;
  bool triplet=false;
  unsigned long long revision=0;   // field_revision al terminar
  std::vector<double> c;           // nbas x (no+nv)
  std::vector<std::vector<double> > x,y;   // por estado, i*nv+a
  std::vector<std::vector<double> > dipole;
  int Count(void) const { return int(x.size()); }
};

class Species
{
  public:

    Species(System*,size_t);
    ~Species();

    char basisname[MAXSTR];
    char ppname[MAXSTR];
    char guess[MAXSTR];
    double *condensed;
    size_t type;
    System *sys;
    Structure *mol;
    Basis *basis,*auxis,*pps;
    Array *x[MAXSPIN],*z[MAXSPIN];
    Matrix *S,*T,*V,*X,*H,*U,*Uaux;
    vector <ComplexMatrix*> Xk,Hk;
    vector <ComplexMatrix*> Fk[MAXSPIN];
    vector <ComplexMatrix*> Ck[MAXSPIN];
    vector <ComplexMatrix*> Pk[MAXSPIN];
    Matrix *D[3];
    Matrix *F[MAXSPIN],*C[MAXSPIN],*P[MAXSPIN];
    vector<Matrix*> Jfrom;
    vector<double> time_coulomb_from;
    vector<long long> coulomb_quartets_from;
    Matrix *Kexact[MAXSPIN];
    double density_change[MAXSPIN];
    double density_change_max[MAXSPIN];
    Matrix *Fcur[MAXSPIN],*Fold[MAXSPIN],*Fnew[MAXSPIN],*Fmid[MAXSPIN];
    ComplexMatrix *Pcur[MAXSPIN],*Pold[MAXSPIN],*Pnew[MAXSPIN];

    Array *x1[MAXSPIN],*z1[MAXSPIN];
    Matrix *F1[MAXSPIN];
    Matrix *P1[MAXSPIN];
    Matrix *FUKUIL,*FUKUIR;
    int response_status[3]={0,0,0};   // fukui l, fukui r, respuesta: 0 sin calcular, 1 certifica, 2 no certifica
    double global_softness=0.0;   // S = 1/(2 eta) from the last conceptual-DFT evaluation; scales the softness fields

    int nmo[MAXSPIN];
    double oo[MAXSPIN][MAXSTO];   // Orbital occupations
    double level_shift=0.0;   // Eh sobre los virtuales, solo en NewMOs
    bool smeared=false;       // ocupaciones fraccionarias a T=0
    void SmearOccupations(int spin,double width);
    void IntegerOccupations(void);
    void DetectSmeared(void);
    int nspin;
    int npart[MAXSPIN];
    double frac[MAXSPIN];         // occupation of orbital npart (fractional SCF, UKS only)
    double ParticleTarget(int spin) const { return npart[spin]+frac[spin]; }
    std::string ParticleText(int spin) const { char t[32]; snprintf(t,sizeof t,"%.12g",ParticleTarget(spin)); return t; }
    int nullity;   // combinaciones linealmente dependientes quitadas de X
    bool SinglePositron(void) const;   // un orbital de positron: J y K propios se cancelan

    // Geometry-centred HYDROGEN metadata.  PROTON never sets these fields.
    bool hydrogen_hartree_block;
    bool hydrogen_slater_local;
    int hydrogen_center_id;
    int hydrogen_atom_index;
    std::string hydrogen_atom_label;
    void ConfigureHydrogenHartreeBlock(int,int,const std::string&);
    void ConfigureHydrogenSlaterLocal(void);

    // R8 spin symmetry.  Storage remains two-channel for checkpoint and GUI
    // compatibility, while a restricted species has only one independent
    // alpha block.  SpinWeight() applies the physical multiplicity exactly
    // once in spin-summed quantities.
    int ActiveSpinBlocks(void) const;
    double SpinWeight(int) const;
    bool IsRestrictedSpin(void) const;
    // ROKS/ROHF: un solo juego de orbitales, Fock efectivo de Roothaan en los espacios cerrado/abierto/virtual
    bool IsROKS(void) const { return roks; }
    const Matrix* TrueFock(int s) const { return Ftrue[s]; }
    void ForgetTrueFock(void) { for (int k=0;k<2;k++) { delete Ftrue[k]; Ftrue[k]=0; } }
    Matrix* EnsureTrueFock(int s);
    double ROKSOrbitalEnergy(int s,int i) const { return roks_fdiag[s][i]; }   // <i|F_s|i> real, no la K efectiva   // Fock real por espin (ROKS)
    void SetROKS(bool on);
    bool BuildROKSFock(double shift=0.0);   // F[alpha]=F[beta]=K efectivo (en AO); guarda los F reales
    void UnshiftROKS(void);        // quita el desplazamiento de nivel de moe tras diagonalizar
    void RestoreSpinFock(void);    // devuelve F[alpha], F[beta] reales
    void SetRestrictedSpin(bool);
    void SynchronizeRestrictedSpin(void);

    bool PrepareForRT(void);
    bool PrepareForSCF(bool);
    void ChangeBasis(char*);
    //void ChangePPs(char*);
    void BuildSpinDensityMatrix(Matrix*,int,int,int);
    void ChangeGuess(const char*);
    void ChangeNumber(double,int);
    void CopyParameters(Species*);
    void Dipole(double*);
    void EvaluateCharges(double*,char*,bool);
    void EvaluateDipoleMatrices(void);
    void EvaluateFittingCoefficients(void);
    //void EvaluateFittingCoefficientsY(void);
    void ExtrapolateRT(void);
    void FittingVector(Basis*,Basis*,Matrix*,Array*);
    void FockFromCore(void);
    void GetDensityMatrix(Matrix*);
    void GetPulayMatrix(Matrix*);
    void GetAuxiliaryDensityVector(Array*,double,bool);
    void InterpolateRT(void);
    std::vector<double> rt_reference[2];   // densidad del scf antes de propagar
    ExcitedStates excited;
    // densidad de transicion 0->n o diferencia n-0 (sin relajar) del estado n, desde 0
    bool ExcitedDensity(int n,bool difference,Matrix&) const;
    void InitRT(void);
    void McWeeny(Matrix*,int);
    void McWeenyROKS(Matrix*,Matrix*);
    void PrepareROKSResponse(void);
    bool SetROKSLevels(double save[2][MAXSTO]);
    void ROKSDomainOrbitals(int,Matrix*,std::vector<double>&) const;
    void NewDensity(double);
    void NewMOs(void);
    void PrepareForFitting(bool);
    void PrepareForLinearResponse(void);

    void ReadFile(const char*,const char*,int);
    void ReadAGV(const char*,int);
    void ReadD2K(const char*,int);
    void RTDensity(void);
    void RestoreRTCurrentDensity(void);
    void AddElectricFieldToFock(const double*);
    double RTHermiticityError(int) const;
    double RTIdempotencyError(int) const;
    double RTImaginaryTraceError(int) const;

    void WriteFile(const char*,int);

    void OrthogonalizationMatrix(Basis*,Matrix*);
    void OneParticleMatrix(Basis*,Matrix*,double*,const char*);
    void PropagateRT(double);
    void SwitchRT(void);
    void TwoParticleMatrix(bool,double=0.0,bool=false);
    void TwoParticleMatrixDF(bool);
    void ExactExchangeMatrix(double,bool);
    //void TwoParticleIIMOMatrix(Species*,int,int,int,int,Matrix);
    void TwoParticleIITensor(Species*,int,int,int,vector<Matrix>&);
    void UpdateRT(double*);

    double Charge(void);
    double CoulombFactor(Species*);   // q_i q_j; 0 si no se repele a si misma
    double FieldFactor(void) { return -Charge(); }   // campo: h1 = -q r
    double ChargeIntegral(void);
    double ParticleNumber(int);
    double KineticEnergy(void);
    double ExternalPotentialEnergy(void);
    double SelfCoulombEnergy(void);
    double ExactExchangeEnergy(void);
    double CrossOverlapMetric(Species*);
    double HartreePairExchangeDiagnostic(Species*);
    void PositionExpectation(double*);
    double PositionVariance(double*);
    double InteractionTrace(size_t);
    double OrthonormalityError(int);
    double IdempotencyError(int);
    double CommutatorError(int);
    double CommutatorRMSError(int);
    bool MatricesFinite(void);
    double Energy(void);
    double Mass(void);

    int TotalNumberOfParticles(void);
    double moe[MAXSPIN][MAXSTO];      // Orbital energies

    long long integral_quartets_evaluated;
    long long integral_quartets_screened;
    long long integral_bound_evaluations;
    long long three_center_fit_shell_triples;
    long long three_center_fit_integrals;
    long long three_center_fock_shell_triples;
    long long three_center_fock_integrals;
    long long coulomb_quartets_evaluated;
    long long exchange_quartets_evaluated;
    double time_fitting_vector;
    double time_fitting_solve;
    double time_coulomb_build;
    double time_exchange_build;
    double time_three_center_fock_build;
    double time_one_body_build;
    double time_spherical_transform;
    double time_spherical_transform_one_body;

  protected:

    bool restricted_spin;
    bool roks=false;
    double roks_shift=0.0;
    std::vector<double> roks_fdiag[2];
    std::vector<double> roks_domC[3],roks_dome[3];
    Matrix *Ftrue[2]={0,0};

    double noshift[3] = {0.0,0.0,0.0};
    ECP *ecp;

    void AddInteraction(int,int,int,int,int,int,int,int,double b[MAXNCO][MAXNCO][MAXNCO][MAXNCO],Matrix*,Matrix*);
    void AddExchange(int,int,int,int,int,int,int,int,double b[MAXNCO][MAXNCO][MAXNCO][MAXNCO],Matrix**);
    void PrepareMeanFieldStorage(void);
    void EnsureSchwarzBounds(void);
    double SchwarzBound(int,int) const;
    vector<double> schwarz_bounds;
    int schwarz_nshell;
    void TransformMatrixBasis(Matrix*,bool,bool);
    void TransformComplexMatrixBasis(ComplexMatrix*,bool,bool);
};

#endif // AGV_SPECIES_H
