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
// apantallamientos nmr con orbitales giao, hf y adft de capa cerrada
#ifndef AGV_NMR_H
#define AGV_NMR_H

#include <string>
#include <vector>

class QM;
class Shell;
class System;

struct NMRShell { Shell* s; double r[3]; int off; };   // off: primer cao
struct NMRNucleus { double z, r[3]; };

// matrices cartesianas n x n, fila mu, columna nu. el factor alfa^2 va fuera
struct NMRData
{
  int n;
  std::vector<double> s[3],f[3];        // S^(B)=i s, h^(B)=i f
  std::vector<double> pso[3];           // h^(m)=i pso, por nucleo: [3*N+b]
  std::vector<double> dia[9];           // h^(Bm), por nucleo: [9*N+3*a+b]
  std::vector<std::vector<double> > pso_n,dia_n;
};

void NMROneElectron(const std::vector<NMRShell>&,const std::vector<NMRNucleus>&,
                    const std::vector<NMRNucleus>&,NMRData&);
// acumula f_2e = J/2 - (X-X^T)/4 con la densidad d y guarda las eri empacadas
void NMRTwoElectron(const std::vector<NMRShell>&,int,const std::vector<double>&,
                    std::vector<double> (&)[3],std::vector<double> (&)[3],
                    std::vector<double>&);
// J^a_mn = suma_k coef_k ((R_mu - R_nu) x r)_a mu nu|k)
void NMRThreeCenter(const std::vector<NMRShell>&,int,const std::vector<NMRShell>&,
                    const std::vector<double>&,std::vector<double> (&)[3]);
bool RunNMR(QM*,System*,std::string&);

#endif // AGV_NMR_H
