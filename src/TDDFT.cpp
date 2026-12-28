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

#include <Array.h>
#include <Basis.h>
#include <Becke.h>
#include <Global.h>
#include <LOI.h>
#include <LOLOI.h>
#include <Matrix.h>
#include <Math.h>
#include <QM.h>
#include <Set.h>
#include <Shell.h>
#include <Species.h>
#include <SQC.h>
#include <SQEO.h>
#include <Structure.h>
#include <System.h>
#include <TDDFT.h>

using namespace std;

TDDFT::TDDFT(QM* iqm)
{
  qm = iqm;
  sys = qm->sys;

  energy = 0.0;
  intensity = 0.0;
}

void TDDFT::Initialize()
{
  int natom;

  natom = sys->mol->Natom();
  if (natom!=1) 
  {
    cout << "TDDFT::Initialize, number of atoms is not 1"<<endl;
    return;
  }

  basis = sys->species[0]->basis;

  // Prepare states
  States();
  
}

// Determine states for a given electronic configuration.
void TDDFT::States()
{
  size_t fdsd,idsd;

  // Determine discrete spectra
  int it,ft;
  abcisas.clear();
  oordinates.clear();
  /*
  for (it=0;it<interm;it++)
  {
    for (ft=0;ft<fnterm;ft++)
    {
      abcisas.push_back( fterme[ft] - iterme[it] );
      oordinates.push_back( FGR(iis,ifs,itermn,ftermn,itermf,ftermf) );
    }
  }
  */
}




double TDDFT::Energy()
{
  return energy;
}

double TDDFT::Intensity()
{
  return intensity;
}


void TDDFT::Step()
{
}

void TDDFT::ChangeMethod(const char *new_method)
{
  strcpy(method,new_method);
}
