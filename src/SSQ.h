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
#ifndef AGV_SSQ_H
#define AGV_SSQ_H

#include <cstddef>

extern size_t SHIFT_QP;
extern size_t SHIFT_WF;
extern size_t SHIFT_EXT;

extern size_t HP;

extern size_t NTQP;
extern size_t ATQP[2];

extern char bias[256];

class QM;

class SSQ
{
  public:

    SSQ(QM*);
   ~SSQ();

     QM *qm;

  public:
    void Run(void);

  protected:


};

#endif // AGV_SSQ_H
