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
// Master object for Quantum Chemistry calculations
#ifndef AGV_QM_H
#define AGV_QM_H

#include <vector>

#include <Parameter.h>
#include <Matrix.h>
#include <RunArchive.h>

using namespace std;

class ADFT;
class ADPT;
class MPPT;
class OPT;
class PBC;
class RTADFT;
class RelaxedScan;
class SCF;
class Species;
class System;
class TDDFT;

class QM
{
  public:

    QM(System*);

    System* sys;
    ADFT* adft;
    ADPT* adpt;
    string adpt_refusal;   // motivo si PrepareForADPT no deja adpt
    TDDFT *tddft;
    MPPT *mppt;
    OPT *opt;
    PBC *pbc;
    RTADFT* rtadft;
    SCF *scf;
    vector<Species*> species;
    bool setup;
    RunArchive results;
    RelaxedScan* scan;
    char epc_functional[MAXSTR];
    int grid_radial,grid_angular,grid_block_size;
    bool grid_euler;   // GRID_RADIAL EULER-MACLAURIN
    const char* GridRadialName() const { return grid_euler?"EULER-MACLAURIN":"TSKGC"; }
    bool SetGridConfig(int,int,int);

    int PBCN,PBCNK,PBCN1,PBCN2,PBCN3;
    int PBCM,PBCM1,PBCM2,PBCM3;
    double PBCD1[3],PBCD2[3],PBCD3[3];
    double PBCE1[3],PBCE2[3],PBCE3[3];

    /*
    void HRemoval(double*,int,int);
    void NuclearFukuiFunction(int,int,int);
    */
    void MapPBC(int*,int*,double*,const char*,const char*);
    bool ParticleBindingEnergy(int,int,int,double*);
    //void Polarizability(Matrix);
    void PrepareForSCF(bool);
    void PrepareForADPT(void);
    void PrepareForRT(void);
    void PrepareForTDDFT(void);
    void ChangeBasis(char*,int);
    //void ChangePPs(char*,int);
    void ChangeNumber(double,int,int);
    void ChangeGuess(const char*,int);
    /*
    void ReadFile(const char*);
    void WriteFile(const char*);
    */
    void SetPBC(bool);
    void SetEPCFunctional(const char*);
};

#endif // AGV_QM_H
