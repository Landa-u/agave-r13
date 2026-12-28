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
#ifndef AGV_THERMO_H
#define AGV_THERMO_H

#include <string>
#include <vector>

// termoquimica de gas ideal: rrho (como deMon freq/thermo) y quasi-rrho
// (entropia de Grimme 2012, entalpia de Head-Gordon 2014)
struct ThermoPoint
{
  double T=0.0,P=0.0;                 // K, bar
  double zpe=0.0;                     // kJ/mol
  double cp=0.0,s=0.0,h=0.0,u=0.0,g=0.0;       // J/(K mol), kJ/mol (sin zpe)
  double sq=0.0,hq=0.0,uq=0.0,gq=0.0;          // quasi-rrho
};

class Thermo
{
  public:
    // z: atomic numbers; x: bohr; freq: cm-1 (se ignoran las no positivas)
    bool Setup(const std::vector<int>& z,const std::vector<double>& x,const std::vector<double>& freq,
               int multiplicity,int sigma,std::string& error);
    void Evaluate(double T,double P,double omega0,ThermoPoint& out) const;
    bool WriteScan(const char* file,double tmin,double tmax,double tstep,double P,double omega0) const;
    static int SymmetryNumber(const std::vector<int>& z,const std::vector<double>& m,const std::vector<double>& x);

    int sigma=1,multiplicity=1,nneglected=0;
    bool linear=false,atom=false;
    double mass=0.0;                  // amu
    double inertia[3]={0,0,0};        // amu bohr^2
    std::vector<double> freq;         // cm-1, solo las positivas

  protected:
    int natom=0;
};

#endif // AGV_THERMO_H
