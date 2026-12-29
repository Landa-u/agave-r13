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

#ifndef AGV_TDDFT_H
#define AGV_TDDFT_H

#include <functional>
#include <string>

#include <Parameter.h>

class QM;
class System;

// opciones de la respuesta lineal (claves TD_*)
struct TDOptions
{
  bool tda=false,triplet=false;
  int nstates=10,max_iter=100;
  double tolerance=1.0e-5,ortho_tol=1.0e-8,alpha_tol=1.0e-4;
  // cada iteracion de davidson; false: detener y conservar lo que hay
  std::function<bool(int iteration,int subspace,int converged,double worst)> progress;
};

class TDDFT
{
  public:

    TDDFT(QM*);

    QM* qm;
    System *sys;

    // vacio: se puede calcular; si no, el motivo
    std::string Refusal(void) const;

    // casida o tda sobre el scf actual; false: rechazado o sin certificar
    bool Run(const TDOptions&,const char*);
};

#endif // AGV_TDDFT_H
