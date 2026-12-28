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
#ifndef AGV_MD_H
#define AGV_MD_H

#include <iosfwd>
#include <string>
#include <vector>

class Engine;
class NoseHoover;

// Born-Oppenheimer MD on the energy + gradient contract (Engine.h).
// Velocity Verlet, NVE or NVT (NoseHoover.h).  Units: bohr, a.u. time, me, Eh.
class MD
{
  public:
    struct Row { int step; double time_fs,temperature,kinetic,potential,total,momentum,angular,conserved,heat; };

    MD(Engine*,const std::vector<double>& mass_amu);

    double timestep_fs=0.5;
    NoseHoover* bath=0;         // not owned; set before Start; masses use the dof of v
    std::vector<double> x,v;    // bohr, bohr per atomic unit of time
    std::vector<Row> rows;      // row 0 is the initial state

    // l^2=1+coupling*(target/T-1) cada interval pasos, sin bath; target 0: nada
    // coupling: dt/tau (Berendsen) o 1 (reescalado)
    double target=0.0,coupling=1.0;
    int interval=1;

    // estado completo del paso actual; leer despues de fijar bath
    void WriteRestart(std::ostream&,const std::vector<std::string>& labels) const;
    bool ReadRestart(std::istream&,const std::vector<std::string>& labels,std::string& error);

    // Maxwell-Boltzmann at T (K), seeded; linear and angular momentum removed
    // (one atom keeps its velocity); scaled to T with the remaining dof.
    void RandomVelocities(double temperature,unsigned seed);
    // Velocities as given (bohr/a.u. time). With P or L they are kept, 3N dof; without, 3N-5/6.
    bool SetVelocities(const std::vector<double>&);   // false: not 3N values
    // False once a step used an incomplete gradient (MP2, ...): forces are not of E.
    bool gradient_complete=true;
    int DegreesOfFreedom(void) const { return dof; }

    bool Start(std::string& error);   // energy and gradient of the initial geometry
    bool Step(std::string& error);
    double Kinetic(void) const;
    double Temperature(void) const;
    static void WriteHeader(std::ostream&);
    void WriteRow(std::ostream&,const Row&) const;
    // One XYZ frame (angstrom) with the comment line TrajectoryView already reads.
    void WriteFrame(std::ostream&,const std::vector<std::string>& labels) const;

  protected:
    Engine* engine;
    std::vector<double> mass,g;   // electron masses; hartree/bohr
    int dof;
    bool valid;   // one mass per atom
    int first=0;  // paso de la fila 0
    double heat=0.0;          // energia dada por el reescalado
    bool restored=false;      // la cadena viene del reinicio
    void Momenta(double P[3],double L[3]) const;   // L about the centre of mass
    bool RemoveMomenta();
    void Record(double potential);
};

#endif // AGV_MD_H
