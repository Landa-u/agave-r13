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
#ifndef AGV_PROPAGATORRUN_H
#define AGV_PROPAGATORRUN_H

#include <string>

#include <Propagator.h>
#include <PropagatorLehmann.h>

class QM;

// Post-SCF driver of the proton propagator (phase C, CI_LEVEL PROTON_CI).
// Electrons are frozen at the converged reference: the proton Hamiltonian is
// h = F_sigma - J[P] + K[P_sigma] (AO), checked spin-free, projected on the
// lowest canonical orbitals of (F_alpha+F_beta)/2.  Writes
// <base>_propagator_summary.txt, <base>_propagator_spectrum.csv and
// <base>_propagator_run.log.  Returns false (with status) when not run.
// stage is told every stage as it starts and may cancel there: status is then
// CANCELLED and no result table is written, only the log and the plan tables.
// partial is given the pole table after every route and the active-space table after every size.
bool RunPropagator(QM* qm,const PropagatorSettings& settings,const PropagatorPlan& plan,
                   const char* base,std::string& status,const PropagatorStage& stage=PropagatorStage(),
                   const PropagatorPartial& partial=PropagatorPartial());

#endif // AGV_PROPAGATORRUN_H
