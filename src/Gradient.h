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
#ifndef AGV_GRADIENT_H
#define AGV_GRADIENT_H

#include <string>
#include <vector>

using namespace std;

class QM;
class System;
class Species;
class Integrator;
class Matrix;
class Vector;

struct GradientTermStatus
{
  GradientTermStatus(const std::string& n="",bool i=false,bool r=false,
                     const std::string& e="")
    : name(n),implemented(i),certified(i),required(r),evaluation(e) {}
  std::string name;
  bool implemented;
  bool certified;
  bool required;
  std::string evaluation;
  double norm=-1; // L2 norm of the term's contribution to the gradient; <0: not separable
};

class Gradient
{
  public:
    Gradient(QM*);
    ~Gradient();

    vector<Vector*> gradient;
    vector<GradientTermStatus> term_status;
    bool complete;
    QM *qm;
    System *sys;
    Integrator *gi;
   
    void Evaluate(void);
    bool EvaluateAnalytical(void);
    bool Refused(void);
    bool EvaluateForOptimization(double tolerance=1e-5);
    bool EvaluateADFTThreeCenterDerivative(void);
    bool EvaluateADFTAuxiliaryMetricDerivative(void);
    bool EvaluateHFFourCenterDerivative(void);
    bool IsComplete(void) const;
    const std::string& RejectReason(void) const { return reject_reason; }
    void WriteStatus(const char *filename="gradient_status.csv") const;
    void WriteComponents(const char *filename="gradient_components.csv") const;
    void OneParticleMatrixD1(Species*,Matrix*,Matrix*,Matrix*,const char*);

  protected:

    std::string reject_reason;
    void BuildTermStatus(void);
    void CoreMatrixDerivatives(Species*,Matrix*);
    void NuclearRepulsion(void);
    void Pack(int,int,double**,double**,double**,double**,const char*);
    void Save(Vector,int,int);
    void TracedOneParticleMatrixD1(Species*,Matrix*,const char*);
    void TracedPack(int,int,Vector*,double**,double**,const char*);

};

#endif // AGV_GRADIENT_H
