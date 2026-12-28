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
#ifndef AGV_DFT_H 
#define AGV_DFT_H

#include <vector>

#include <Becke.h>
#include <Global.h>
#include <Matrix.h>

using namespace std;

class Basis;
class CFunctional;
class QM;
class System;
class XFunctional;

class DFT 
{
  public:
    DFT(QM*);
    DFT(System*);
    virtual ~DFT();

    struct GridConfig
    {
      int radial, angular, block_size;
      bool euler;   // radial EULER-MACLAURIN con escala por elemento
      GridConfig(int r=75,int a=302,int b=128,bool e=false)
        : radial(r), angular(a), block_size(b), euler(e) {}
    };
    // Rebuild both the reference and translated buffers after changing level.
    bool SetGrid(const GridConfig&);
    GridConfig GetGrid() const { return grid_config; }

    QM* qm;
    System* sys;
    XFunctional *xfunctional[NTYPES];
    CFunctional *cfunctional[NTYPES][NTYPES];
    Becke *becke;

    void SetFunctional(const char* );

  protected:
    GridConfig grid_config;

    int ngp;
    int nradp;
    int nangp;
    double *gxref;
    double *gyref;
    double *gzref;
    double *gwref;
    double *gx;
    double *gy;
    double *gz;
    double *gw;

    void InitializeStorage(void);
    double ref_scale;   // escala de la malla de referencia actual
    void ReferenceGrid(int);
    void PrepareGrid(int,bool=true);
    void Neighbors(int,int,Basis*,const char*);
};

#endif  // AGV_DFT_H
