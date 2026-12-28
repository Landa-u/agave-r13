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
#ifndef AGV_ADPT_H
#define AGV_ADPT_H

#include <Matrix.h>
#include <Parameter.h>
#include <vector>

class Matrix;
class PII;
class QM;
class System;
class Spin;

// Descriptores de DFT conceptual (arboles de Geerlings, hasta 2o orden), en Eh y a.u.
struct ConceptualSet
{
  bool ok=false;
  int type=0,spin=0;
  double energy=0.0;                 // E(N0) del SCF
  double eps_homo=0.0,eps_lumo=0.0;  // Koopmans (orbitales congelados)
  double I=0.0,A=0.0;                // ADPT: energia de remocion/adicion
  bool delta_ok=false;               // DeltaSCF disponible (N+-1 por SCF)
  double e_minus=0.0,e_plus=0.0;     // E(N-1), E(N+1) por SCF
  double dI() const { return e_minus-energy; }
  double dA() const { return energy-e_plus; }
  int n_atoms=0;
  std::vector<double> fm,fp;         // Fukui condensado de Mulliken por atomo (f-,f+)
  std::vector<double> trace_m,trace_p; // cambio de poblacion por especie (f-,f+)
  // eta=(I-A)/2; mu=-(I+A)/2; S=1/(2 eta); omega=mu^2/(4 eta)
  double Mu(bool k=false) const { return k ? 0.5*(eps_homo+eps_lumo) : -0.5*(I+A); }
  double Eta(bool k=false) const { return k ? 0.5*(eps_lumo-eps_homo) : 0.5*(I-A); }
};

class ADPT
{
  public:
    ADPT(QM*);

    QM* qm;
    System* sys;
    PII *pii;
    Matrix *R;  // Response matrix => inverted
    char perturbation_label[MAXSTR];

    /*
    void HRemoval(double*,int,int);
    void NuclearFukuiFunction(int,int,int);
    */
    bool keep_fukui=true;   // false: un orbital suelto no escribe FUKUIL/R
    bool converged=true;   // ultima respuesta con intercambio exacto
    bool ParticleBindingEnergy(int,int,int,double*);   // false: no definida o sin converger
    bool Polarizability(double alpha[3][3]);
    bool Conceptual(int type,int spin,ConceptualSet &out);
    // Fukui de Mulliken por atomo de la especie speca (f- si hole, f+ si no) y traza (F S) de la especie js
    void CondensedFukui(int speca,bool hole,std::vector<double> &out);
    double Hardness(int js,int spin);
    double FukuiTrace(int js,bool hole);
    bool PrepareLinearResponse(void);   // false: respuesta singular o mal condicionada
    /*
    void ResponseToElectricField(int);
    */
    void x1Toz1(void);

  protected:

    // Constants
    int orbital_occupation = 0;
    int alchemical = 1;
    int electric_field = 2;
    int geometrical = 3;

    void BuildPolarizationMatrix(Matrix*,int,int);
    void BuildPolarizationDomain(Matrix*,int,int,int,int,int,int);
    //void BuildElectricPerturbationVector(double*,int,int);
    bool InvertResponseMatrix(Matrix&,int);
    void LinearResponse(double*,double*);
    void x1ToP1(int);
    bool ExactExchangeSpecies(int);
    void ExchangeResponse(const std::vector<double>&,int,int,Matrix*,int);
    std::vector< std::vector<Matrix> > VK;   // -K[dP] por especie y espin; vacio sin intercambio exacto
};

#endif // AGV_ADPT_H
