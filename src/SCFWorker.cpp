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
#if not defined(BATCH)
#include <cmath>

#include <QElapsedTimer>
#include <QMutexLocker>
#include <QThread>

#include <QM.h>
#include <System.h>
#include <Species.h>
#include <SCF.h>
#include <ADFT.h>
#include <SCFWorker.h>
#include <RunArchive.h>

SCFWorker::SCFWorker(QM *iqm)
  : QObject(0), qm(iqm), pause_requested(false), cancelled_through(0), busy(false), view_every(0), view_hold(false)
{
}

void SCFWorker::RequestCancel(int run_id)
{
  int seen=cancelled_through.load();
  while (seen<run_id && !cancelled_through.compare_exchange_weak(seen,run_id)) {}
}

void SCFWorker::WaitUntilIdle()
{
  // Run() holds run_mutex for its whole duration.
  QMutexLocker wait(&run_mutex);
}

void SCFWorker::Run(int run_id,int max_steps)
{
  QMutexLocker lock(&run_mutex);
  busy.store(true);
  view_hold.store(false);   // a hold of a cancelled run, whose snapshot the GUI dropped
  const auto cancelled=[this,run_id](){ return run_id<=cancelled_through.load(); };

  int reason=STEP_LIMIT;
  for (int n=0; max_steps<0 || n<max_steps; ++n)
  {
    while ((pause_requested.load() || view_hold.load()) && !cancelled())
      QThread::msleep(50);
    if (cancelled()) { reason=CANCELLED; break; }
    if (!qm || !qm->setup || !qm->scf) { reason=FAILED; break; }
    if (qm->scf->Failed()) { reason=FAILED; break; }

    QElapsedTimer clock;
    clock.start();
    qm->scf->Step();

    std::shared_ptr<SCFSnapshot> snap=std::make_shared<SCFSnapshot>();
    snap->run_id=run_id;
    snap->cycle=qm->scf->Cycle();
    snap->energy=qm->scf->PhysicalEnergy();
    snap->diis=qm->scf->DIISEnabled(); snap->diis_reset=qm->scf->DIISEvent().compare(0,5,"reset")==0;
    if (qm->scf->FockDampingEnabled()) { snap->mixing=qm->scf->ActiveMixing(); snap->mixing_start=qm->scf->Mixing(); }
    if (qm->scf->ScreeningEnabled()) { snap->screened=qm->scf->ScreenedPercent(); snap->screening_tolerance=qm->scf->ScreeningTolerance(); }
    snap->roks_shift_cycle=qm->scf->ROKSShiftCycle();
    snap->phi=qm->scf->ThermodynamicPotential(); snap->phi_kind=qm->scf->PotentialKind();
    for (size_t is=0;is<qm->sys->species.size();is++)
    {
      Species *sp=qm->sys->species[is];
      if (!sp || !sp->basis) continue;
      const int n=sp->ActiveSpinBlocks();
      for (int spin=0;spin<n;spin++)
        snap->blocks.push_back({int(is),QString(qm->scf->SpeciesLabel(sp->type))+(n>1?QString::fromUtf8(spin?" β":" α"):QString()),
                                sp->CommutatorRMSError(spin),sp->density_change[spin]});
    }
    snap->particle_error=qm->scf->ParticleError(); snap->particle_tolerance=qm->scf->ParticleTolerance();
    snap->energy_error=qm->scf->ThermodynamicError();   // el que juzga el motor (ΔΦ; ΔE sin mermin)
    snap->residual_error=qm->scf->ResidualError();
    snap->density_error=qm->scf->DensityError();
    snap->block_residual=qm->scf->BlockResidualError();
    snap->streak=qm->scf->StreakCount(); snap->streak_required=qm->scf->Streak();
    if (qm->scf->matrix_per_cycle || qm->scf->Converged() || qm->scf->Failed())
    {
      double o,i,y; const bool seen=qm->scf->MatrixErrors(o,i,y);
      snap->orth_error=o; snap->idem_error=seen?i:-1.0; snap->sym_error=y;
    }
    if (qm->scf->Converged())
    {
      std::string detail;
      snap->spin_contamination=qm->scf->WorstSpinContamination(detail);
      snap->spin_tolerance=qm->scf->spin_contamination_tolerance; snap->spin_detail=QString::fromStdString(detail);
    }
    snap->has_adft=(qm->adft!=0);
    snap->fit_error=qm->adft?qm->adft->fitting_residual_rms:0.0;
    snap->minmax_error=qm->adft?qm->adft->minmax_gap:0.0;
    if (qm->adft) { snap->minmax_lower=qm->adft->minmax_lower; snap->minmax_upper=qm->adft->minmax_upper; }
    snap->converged=qm->scf->Converged();
    snap->failed=qm->scf->Failed();
    if (snap->failed) snap->failure_reason=QString::fromLatin1(qm->scf->FailureReason());
    if (snap->converged && qm->scf->stability==1) qm->scf->CheckStability();
    if (qm->scf->stability)
    {
      snap->stability_state=QString::fromStdString(qm->scf->stability_status);
      for (const ResultBlock& b:qm->results.blocks)
        if (b.scf_run==qm->results.scf_run && b.name=="scf_stability") snap->stability_table+=QString::fromStdString(b.text);
        else if (b.scf_run==qm->results.scf_run && b.name=="scf_qn") snap->qn_table+=QString::fromStdString(b.text);
    }
    snap->cycle_seconds=clock.nsecsElapsed()*1.0e-9;
    const int every=view_every.load();
    snap->hold=(every>0 && snap->cycle%every==0 && !snap->converged && !snap->failed && !cancelled());
    if (snap->hold) view_hold.store(true);   // before the snapshot leaves: nothing below touches qm until released
    emit snapshotReady(SCFSnapshotPtr(snap));

    if (snap->converged) { reason=CONVERGED; break; }
    if (snap->failed) { reason=FAILED; break; }
  }

  busy.store(false);
  emit runFinished(run_id,reason);
}

#endif
