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
#ifndef AGV_JOBMANAGER_H
#define AGV_JOBMANAGER_H

#include <TDDFT.h>
#include <ProtonClusters.h>
#include <string>
#include <MDRun.h>
#include <IRC.h>

#include <Parameter.h>
#include <Propagator.h>

class System;
class QM;

class JobManager
{
  public:

    // external: load onto an existing QM of the same System (the GUI session) instead of a new one.
    // prepare=false skips PrepareForSCF (semantic validation of an .inp without building the SCF).
    JobManager(System*,const char*,QM* external=0,bool prepare=true);
    int error_line=0;   // line of the statement being read when the input became invalid (0 = none)

    System *sys;
    QM *qm;
    char input_file[MAXSTR];
    char output_file[MAXSTR];
    char result_base[MAXSTR];
    char input_directory[MAXSTR];
    char output_directory[MAXSTR];
    bool input_valid;
    bool grid_radial_set=false;   // clave en el .inp
    PropagatorSettings propagator;
    PropagatorPlan propagator_plan;
    bool gradient_requested;
    bool static_requested=false;
    bool freq_requested=false;   // Hessiano nuclear por diferencias finitas del gradiente
    double freq_step=0.005;      // angstrom
    int raman=0;                 // 1 ADPT (ruidoso), 2 campo finito
    std::vector<int> freq_fix;   // atomos fijos, base 0
    double freq_max_force=-1.0;  // Eh/bohr; <0: OPT_MAX_FORCE. Mayor fuerza: punto no estacionario
    bool nmr_requested=false;
    bool thermo_requested=false;
    double thermo_t=298.15,thermo_p=1.0;                       // K, bar
    double thermo_tmin=100.0,thermo_tmax=2000.0,thermo_tstep=100.0,thermo_omega0=100.0;
    int thermo_sigma=0;          // 0: automatico
    int freq_retry=0;            // re-OPT permitidas antes de parar
    int static_origin=0;
    double opt_armijo=1.0e-4,opt_trust_max=0.20,opt_trust_rms=0.10,scan_tolerance=1.0e-7;
    ClusterOptions cluster_options;
    double angular_grid_tol=1e-5;
    bool delta_scf=false,delta_add=true;
    int delta_spin=2; // 0 alpha, 1 beta, 2 both
    bool save_all=false,save_all_zip=false;   // <job>_resultados/ (and .zip) at the end of the run
    bool diagonal_g1pp=false;   // G1PP diagonal (one orbital, Newton on the quasi-particle equation); no certification
    std::string diagonal_method="G1PP-2";
    int diagonal_spin=0,diagonal_orbital=0;
    bool adpt_requested=false;   // respuesta lineal (ADPT): energia de enlace y Fukui por orbital; solo ADFT
    int adpt_type=0,adpt_spin=0;
    std::string adpt_orbitals="HOMO,LUMO";
    bool adpt_polar=false;
    bool tddft_requested=false;   // TDDFT ON: excitaciones por respuesta lineal
    TDOptions tddft_options;
    bool RunADPT(const char* base);   // orbital 1-based, 0 = highest occupied
    int angular_lmax=4;
    double angular_degeneracy_tol=1e-5;
    bool opt_requested;
    int opt_max_cycles;
    double opt_step;
    double opt_max_force;
    double opt_rms_force;
    double opt_max_displacement;
    double opt_rms_displacement;
    char opt_method[MAXSTR];
    char opt_linesearch[MAXSTR];
    std::string opt_hessian,opt_update,dhs_product;
    int opt_follow=1;
    bool scan_ts=false;
    MDSettings md;
    IRCSettings irc;
    bool restart_checkpoint_requested;
    char restart_checkpoint[MAXSTR];
    bool rt_requested;
    int rt_steps;
    int rt_inner_max;
    double rt_timestep_as;
    double rt_fock_tolerance;
    double rt_energy_tolerance;
    char rt_field_type[MAXSTR];
    double rt_field_amplitude[3];
    double rt_gaussian_center_as;
    double rt_gaussian_sigma_as;
    double rt_gaussian_omega_au;
    //bool plrbs;

    void Load( void );
    //void Load2( void );
    void Run( void );
    void DumpState( std::ostream& ) const;   // parsed state, no SCF (R0.5)
    int SpinWordToNumber( const std::string& );
    int TypeWordToNumber( const std::string& );
    std::string TypeNumberToWord( int );
    std::string SpinNumberToWord( int );
    void ResolveInputPath(const char*,char*) const;
};

#endif // AGV_JOBMANAGER_H
