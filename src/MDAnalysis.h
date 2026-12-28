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
#ifndef AGV_MDANALYSIS_H
#define AGV_MDANALYSIS_H

#include <iosfwd>
#include <string>
#include <vector>

// Mean, population deviation and extrema of a series, updated value by value.
// The variance is taken about the running mean, not as <x^2> - <x>^2.
class RunningStat
{
  public:
    long n=0;
    double mean=0.0,minimum=0.0,maximum=0.0;
    void Add(double);
    double Deviation(void) const;   // divides by n
  protected:
    double m2=0.0;
};

// Statistics of an MD run, fed step by step (MD.h) or from stored records.
// Steps before first_step are left out (equilibration); default: only step 0.
class MDAnalysis
{
  public:
    MDAnalysis(const std::vector<std::string>& elements);   // one symbol per atom

    int first_step=1;
    RunningStat temperature,kinetic,potential,total,conserved;   // K and hartree
    RunningStat mean_distance;                                   // angstrom, over all pairs of atoms

    // Radial distribution of pairs of elements a-b, each once, to rmax, bin width (A).
    // Set it before the first Add: the histogram starts empty at this call.
    bool SetRDF(const std::string& a,const std::string& b,double rmax,double width,std::string& error);
    // False, and nothing is added: x is not three coordinates per element.
    bool Add(int step,double temperature_K,double kinetic_Eh,double potential_Eh,double total_Eh,double conserved_Eh,const std::vector<double>& x_bohr);

    // Mean over pairs of deviation(r_ij)/mean(r_ij); zero with <2 atoms or no step.
    double Lindemann(void) const;
    long RDFOutside(void) const { return outside; }   // pair distances at or beyond rmax, not in any bin

    void WriteStatistics(std::ostream&) const;
    // Columns: bin centre, count, fraction of a-b pairs, that per angstrom, and g:
    // that fraction over the shell's share of the sphere volume (g depends on rmax).
    void WriteRDF(std::ostream&) const;

  protected:
    std::vector<std::string> element;
    std::vector<RunningStat> rij;    // r_ij in angstrom, i<j
    std::vector<int> rdf_i,rdf_j;
    std::vector<long> histogram;
    double rdf_max=0.0,rdf_width=0.0;
    long frames=0,outside=0;
};

#endif // AGV_MDANALYSIS_H
