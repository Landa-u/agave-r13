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
#include <stdlib.h>
#include <string.h>

#include <iostream>
#include <fstream>

#include <MPPT.h>
#include <ADFT.h>
#include <ADPT.h>
#include <Basis.h>
#include <Atom.h>
#include <Becke.h>
#include <Global.h>
#include <OPT.h>
#include <PBC.h>
#include <QM.h>
#include <RTADFT.h>
#include <SCF.h>
#include <Species.h>
#include <Structure.h>
#include <System.h>
#include <TDDFT.h>
#include <Time.h>
#include <RelaxedScan.h>

using namespace std;

QM::QM(System *isys)
{
  sys = isys;

  // Initialize all module pointers before allocation.  Batch and GUI use
  // the same scientific core; only the graphical windows are excluded by
  // the project file.
  scf = 0;
  opt = 0;
  pbc = 0;
  mppt = 0;
  tddft = 0;
  adft = 0;
  adpt = 0;
  rtadft = 0;
  setup = false;
  strcpy(epc_functional,"NONE");
  grid_radial=75;
  grid_angular=302;
  grid_block_size=128;
  grid_euler=false;

  scf = new SCF(this);
  mppt = new MPPT(this);
  opt = new OPT(this);
  scan = new RelaxedScan(this);
  tddft = new TDDFT(this);

  species.clear();
  for (size_t itype=0;itype<NTYPES;itype++)
    species.push_back(new Species(sys,itype));

  ChangeGuess("Core",ELECTRON);
  ChangeGuess("Core",POSITRON);
  ChangeGuess("Core",HYDROGEN);
  ChangeGuess("Core",PROTON);
}

void QM::PrepareForSCF(bool print)
{
  setup = false;
  delete adpt; adpt=0;   // apunta a matrices del scf anterior
  string reference_error;
  if (scf && !scf->ValidateReferenceSelection(species,reference_error))
  {
    if (sys) sys->preparation_error=reference_error;
    cout << "Cannot prepare SCF: " << reference_error << endl;
    return;
  }
  if (sys && scf) sys->active_method=scf->method;
  if (sys) sys->active_epc_functional=epc_functional;

  bool use_adft = !(( strcasecmp( scf->method , "Hartree-Fock" ) == 0 ) ||
                    ( strcasecmp( scf->method , "Hartree-None" ) == 0 ));

  if (use_adft && grid_euler && sys && sys->mol)
    for (int i=0;i<sys->mol->Natom();i++)
      if (Becke::RadialScale(sys->mol->atom[i]->atomic_number)<=0.0)
      {
        sys->preparation_error=string("GRID_RADIAL EULER-MACLAURIN: no radial scale for ")
          +sys->mol->atom[i]->label+" (only H-Ar)";
        cout << "Cannot prepare SCF: " << sys->preparation_error << endl;
        return;
      }
  if (sys->PrepareForSCF(species,print,use_adft))
  {
    if (!use_adft)
    {
      if (adft) { delete adft; adft=0; }
    }
    else
    {
      if (!adft) adft = new ADFT(this);
      if (!adft->SetGrid(DFT::GridConfig(grid_radial,grid_angular,grid_block_size,grid_euler)))
      {
        cout << "Cannot run ADFT: invalid grid configuration" << endl;
        return;
      }
      adft->SetFunctional(scf->method);
      if (!adft->SetEPCFunctional(epc_functional))
      {
        cout << "Cannot run ADFT: requested EPC functional is not installed" << endl;
        return;
      }
    }

    if (adft&&(sys->auxis_unique->nco==0))
    {
      cout << "Cannot run ADFT without auxiliary functions"<<endl;
      return;
    }

    scf->Setup(print);
    scf->Guess();
    setup = true;
  }
}

bool QM::SetGridConfig(int radial,int angular,int block)
{
  if (!((radial==75 && angular==302) ||
        (radial==99 && angular==590) ||
        (radial==150 && angular==974)) ||
      (block!=64 && block!=128 && block!=256)) return false;
  grid_radial=radial;
  grid_angular=angular;
  grid_block_size=block;
  return true;
}

void QM::SetEPCFunctional(const char *name)
{
  if (!name || strlen(name)==0) strcpy(epc_functional,"NONE");
  else
  {
    strncpy(epc_functional,name,MAXSTR-1);
    epc_functional[MAXSTR-1]='\0';
  }
}

void QM::PrepareForADPT()
{
  adpt_refusal.clear();
  if (!adft) adpt_refusal="linear response needs an ADFT reference.";
  for (Species* s:sys->species) if (s->type!=ELECTRON && s->IsROKS()) adpt_refusal="linear response is not available for ROKS protons.";
  // adpt asume ocupaciones enteras a T=0; con mermin daria numeros sin sentido
  else if (scf && scf->Fractional())
    adpt_refusal="linear response needs integer occupations; SMEAR left fractional ones.";
  else if (scf && scf->MerminEnabled())
    adpt_refusal="linear response needs integer occupations at T=0; Mermin is not supported.";
  else for (size_t is=0;is<sys->species.size();is++)
    for (size_t s=0;s<sys->species[is]->nspin;s++)
      if (sys->species[is]->frac[s]>0.0)
        adpt_refusal="linear response needs integer occupations; a species has a fractional one.";
  if (!adpt_refusal.empty())
  {
    cout << "ADPT ERROR: " << adpt_refusal << endl;
    delete adpt; adpt=0;
    return;
  }

  Time *time = new Time();
  time->Start();

  // la respuesta usa los dos bloques de espin; beta ya es copia de alfa.
  // restringido deja SpinWeight=(2,0): una perturbacion de un solo espin (orbital HOMO/LUMO) sale mal (I 23.6 vs 13.0 eV en H2O); la polarizabilidad no cambia
  for (size_t is=0;is<sys->species.size();is++) sys->species[is]->SetRestrictedSpin(false);

  sys->PrepareForLinearResponse();

  if (adpt) delete adpt;
  adpt = new ADPT(this);
  if (!adpt->PrepareLinearResponse()) { delete adpt; adpt=0; }

  cout << "TIME (QM::PrepareForADPT): "<<time->Human()<<endl;
  delete time;
}

void QM::PrepareForRT()
{
  if (!adft)
  {
    cout << "RT-ADFT needs ADFT"<<endl;
    return;
  }

  if (sys->PrepareForRT())
  {
    if (rtadft) delete rtadft;
    rtadft = new RTADFT(this);
  }
  else
  {
    cout << "RT-ADFT setup failed"<<endl;
    return;
  }
}

void QM::PrepareForTDDFT()
{
  setup = true;
}

void QM::ChangeBasis(char *newbas, int type)
{
  for (size_t ispec=0;ispec<species.size();ispec++)
    if (species[ispec]->type == (unsigned)type )
      species[ispec]->ChangeBasis( newbas );
}

/*
void QM::ChangePPs(char *newpp, int type)
{
  for (size_t ispec=0;ispec<species.size();ispec++)
    if (species[ispec]->type == type )
      species[ispec]->ChangePPs( newpp );
}
*/

void QM::ChangeGuess(const char *newguess, int type)
{
  for (size_t ispec=0;ispec<species.size();ispec++)
    if (species[ispec]->type == (unsigned)type )
      species[ispec]->ChangeGuess( newguess );
}

/*
void QM::ReadFile(const char*filename)
{
}

void QM::WriteFile(const char*filename)
{
}

void QM::Polarizability(Matrix alpha)
{
  if (!adpt)
  {
    cout << "Prepare ADPT first"<<endl;
    return;
  }
  alpha.SetZero();
  adpt->Polarizability(&alpha);
};
*/

bool QM::ParticleBindingEnergy(int typea,int spina,int orbnuma,double *ie)
{
  if (!adpt)
  {
    cout << "Prepare ADPT first"<<endl;
    return false;
  }

  Time *time = new Time();
  time->Start();

  const bool ok=adpt->ParticleBindingEnergy(typea,spina,orbnuma,ie);
  cout << "TIME (Binding energy from ADPT): "<<time->Human()<<endl;
  delete time;
  return ok;
};

/*
void QM::NuclearFukuiFunction(int typea,int spina,int orbnuma)
{
  if (!adpt)
  {
    cout << "Prepare ADPT first"<<endl;
    return;
  }

  Time *time = new Time();
  time->Start();

  adpt->NuclearFukuiFunction(typea,spina,orbnuma);
  cout << "TIME (NNF from ADPT): "<<time->Human()<<endl;
  delete time;
};

void QM::HRemoval(double *he,int atomid,int n)
{
  if ((!adpt)&&(n>1))
  {
    cout << "Prepare ADPT first"<<endl;
    return;
  }

  Time *time = new Time();
  time->Start();

  adpt->HRemoval(he,atomid,n);
  cout << "TIME (H removal from ADPT): "<<time->Human()<<endl;
  delete time;
};
*/


void QM::ChangeNumber( double n, int type, int spin )
{
  for (size_t ispec=0;ispec<species.size();ispec++)
    if (species[ispec]->type== (unsigned)type)
      species[ispec]->ChangeNumber(n,spin);
}

void QM::SetPBC(bool ipbc )
{

  if (!ipbc) return;

  if (pbc) delete pbc;
  pbc = new PBC(sys);

  // H2 setup
  double d1[3],d2[3],d3[3];

  d1[0] = 4.0; d1[1] = 0.0; d1[2] = 0.0;
  d2[0] = 0.0; d2[1] = 1.0; d2[2] = 0.0;
  d3[0] = 0.0; d3[1] = 0.0; d3[2] = 1.0;

  pbc->Set(249,15,0,0,50,0,0,d1,d2,d3);
}
