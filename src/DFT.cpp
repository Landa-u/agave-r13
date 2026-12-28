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
#include <math.h>
#include <string.h>

#include <iostream>

#include <DFT.h>
#include <Basis.h>
#include <Becke.h>
#include <CFunctional.h>
#include <QM.h>
#include <SCF.h>
#include <System.h>
#include <Species.h>
#include <Structure.h>
#include <Atom.h>
#include <Math.h>
#include <Set.h>
#include <Shell.h>
#include <Evaluator.h>
#include <XFunctional.h>

using namespace std;

void DFT::InitializeStorage()
{
  becke = new Becke();
  gxref=gyref=gzref=gwref=gx=gy=gz=gw=0;
  SetGrid(grid_config);
}

bool DFT::SetGrid(const GridConfig& config)
{
  if (!((config.radial==75 && config.angular==302) ||
        (config.radial==99 && config.angular==590) ||
        (config.radial==150 && config.angular==974)) ||
      (config.block_size!=64 && config.block_size!=128 && config.block_size!=256))
    return false;
  if (gxref && config.radial==nradp && config.angular==nangp &&
      config.euler==grid_config.euler)
  { grid_config=config; return true; }
  delete[] gxref; delete[] gyref; delete[] gzref; delete[] gwref;
  delete[] gx; delete[] gy; delete[] gz; delete[] gw;
  grid_config=config;
  nradp=config.radial;
  nangp=config.angular;
  ngp = nradp*nangp;
  gxref = new double[ngp];
  gyref = new double[ngp];
  gzref = new double[ngp];
  gwref = new double[ngp];
  gx = new double[ngp];
  gy = new double[ngp];
  gz = new double[ngp];
  gw = new double[ngp];

  ref_scale=0.0;
  if (!config.euler)
    becke->BuildAtomicGrid(nradp,nangp,gxref,gyref,gzref,gwref);
  return true;
}

// malla de referencia del elemento; con TSKGC es la misma para todos
void DFT::ReferenceGrid(int iatom)
{
  if (!grid_config.euler) return;
  const double scale=Becke::RadialScale(sys->mol->atom[iatom]->atomic_number);
  if (scale==ref_scale) return;
  becke->BuildAtomicGrid(nradp,nangp,gxref,gyref,gzref,gwref,scale);
  ref_scale=scale;
}

DFT::~DFT()
{
  delete[] gxref; delete[] gyref; delete[] gzref; delete[] gwref;
  delete[] gx; delete[] gy; delete[] gz; delete[] gw;
  delete becke;
}

DFT::DFT(QM *iqm)
{
  qm=iqm;
  sys=qm ? qm->sys : 0;
  InitializeStorage();
}

DFT::DFT(System *isys)
{
  qm=0;
  sys=isys;
  InitializeStorage();
}

void DFT::PrepareGrid(int iatom,bool apply_partition_weights)
{
  int i;
  Atom *a;

  a = sys->mol->atom[iatom];
  ReferenceGrid(iatom);
  // Get atomic grid
  for (i=0;i<ngp;i++)
  {
    gx[i] = gxref[i] + a->x;
    gy[i] = gyref[i] + a->y;
    gz[i] = gzref[i] + a->z;
    gw[i] = gwref[i];
  }

  // Energy/potential quadratures need weighted points.  Analytical grid
  // derivatives request the unweighted atomic grid and evaluate the same
  // partition value together with its derivative in one pass.
  if (apply_partition_weights && sys->mol->Natom()>1)
    becke->Weights(sys->mol,iatom,gx,gy,gz,gw,ngp);
}

void DFT::Neighbors(int iatom,int irad, Basis* basis,const char* option)
{
  int ib,is;
  double dist,dist2;
  double ra[3],rb[3],rc[3];

  rb[0] = sys->mol->atom[iatom]->x;
  rb[1] = sys->mol->atom[iatom]->y;
  rb[2] = sys->mol->atom[iatom]->z;
  rc[0] = gx[irad*nangp] - rb[0];
  rc[1] = gy[irad*nangp] - rb[1];
  rc[2] = gz[irad*nangp] - rb[2];
  dist2 = sqrt(rc[0]*rc[0]+rc[1]*rc[1]+rc[2]*rc[2]);
  for (ib=0;ib<(signed)basis->set.size();ib++)
  {
    if (strncmp(option,"find",4)==0)
    {
      ra[0] = basis->mol->atom[ib]->x - rb[0];
      ra[1] = basis->mol->atom[ib]->y - rb[1];
      ra[2] = basis->mol->atom[ib]->z - rb[2];
      dist = sqrt(ra[0]*ra[0]+ra[1]*ra[1]+ra[2]*ra[2]);
      basis->set[ib]->is_neighbor = false;
      for (is=0;is<(signed)basis->set[ib]->shell.size();is++)
      {
        if (dist<dist2+basis->set[ib]->shell[is]->Radius())
        {
          basis->set[ib]->is_neighbor = true;
          break;
        }
      }
    }
    else basis->set[ib]->is_neighbor = true;
  }
}

void DFT::SetFunctional(const char *method)
{
  size_t itype,jtype;

  // Initialize the full functional table.  This is mandatory for
  // multicomponent calculations because PROTON is type 3 and was not
  // initialized in the original code.
  for (itype=0;itype<NTYPES;itype++)
  {
    xfunctional[itype] = new XFunctional("none");
    for (jtype=0;jtype<NTYPES;jtype++)
      cfunctional[itype][jtype] = new CFunctional("none");
  }

  // Dirac exchange depends on charge and spin density, not particle mass.
  // The explicit PROTON_X choice controls whether the same local functional
  // is used for fermionic protons/hydrogen or replaced by exact exchange/zero.
  if (strncmp(method,"Dirac",5) == 0 )
  {
    xfunctional[ELECTRON] = new XFunctional("dirac");
    bool single=false;   // sin autointeraccion: la resta ADFT, no dirac
    if (qm && qm->sys)
      for (size_t is=0;is<qm->sys->species.size();is++)
        if (qm->sys->species[is]->SinglePositron()) single=true;
    xfunctional[POSITRON] = new XFunctional(single ? "none" : "dirac");
    xfunctional[HYDROGEN] = new XFunctional("none");
    xfunctional[PROTON] = new XFunctional("none");
  }
  else if ( strncmp(method,"None",4) == 0 )
  {
    // already initialized as none
  }
  else
  {
    cout << "DFT: Invalid EXCHANGE functional " << method << endl;
  }

  const bool proton_lda=(qm && qm->scf &&
    strcasecmp(qm->scf->ProtonExchangeModel(),"LDA_DIRAC")==0);
  if (proton_lda)
  {
    xfunctional[HYDROGEN] = new XFunctional("dirac");
    xfunctional[PROTON] = new XFunctional("dirac");
  }

  // PROTON_C is routed through CFunctional even though NONE is the only
  // physically certified model.  Future p-p functionals enter here after a
  // separate homogeneous-proton-gas derivation; electronic VWN is not reused.
  if (qm && qm->scf &&
      CFunctional::ProtonModelSupported(qm->scf->ProtonCorrelationModel()))
  {
    cfunctional[HYDROGEN][HYDROGEN] = new CFunctional("none");
    cfunctional[PROTON][PROTON] = new CFunctional("none");
  }

  // Correlation available in this source tree: e-e VWN only.  Electron-proton
  // correlation functionals such as epc17/epc19 are not implemented here; the
  // e-p coupling in this patched version is therefore the classical Coulomb
  // coupling from TwoParticleMatrixDF().
  if (strncmp(method,"Dirac-VWN-Tremble",17) == 0 )
  {
    cfunctional[ELECTRON][ELECTRON] = new CFunctional("VWN");
    cfunctional[ELECTRON][POSITRON] = new CFunctional("tremble");
    cfunctional[POSITRON][ELECTRON] = new CFunctional("tremble");
    cfunctional[POSITRON][POSITRON] = new CFunctional("VWN");
  }
  else if (strncmp(method,"Dirac-VWN",9) == 0 )
  {
    cfunctional[ELECTRON][ELECTRON] = new CFunctional("VWN");
  }
  else if ((strncmp(method,"Dirac-None",10) == 0)||
           (strncmp(method,"None-None",9) == 0))
  {
    // already initialized as none
  }
  else
  {
    cout << "DFT: Invalid CORRELATION functional " << method << endl;
  }
};
