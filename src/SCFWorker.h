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

#ifndef AGV_SCFWORKER_H
#define AGV_SCFWORKER_H

#include <atomic>
#include <memory>

#include <QObject>
#include <QMutex>
#include <QString>
#include <QMetaType>

class QM;

// Immutable copy of the scalar SCF state after one cycle.  The GUI only ever
// reads snapshots; it never touches qm->scf while a worker run is active.
struct SCFSnapshot
{
  int run_id=0;          // Snapshots from a superseded run are ignored.
  int cycle=0;
  double energy=0.0;
  double energy_error=0.0;
  double residual_error=0.0;
  double density_error=0.0;
  double fit_error=0.0;
  double minmax_error=0.0;
  double minmax_lower=0.0,minmax_upper=0.0;   // fitted Coulomb energy with the previous and the current fit coefficients
  double block_residual=0.0;
  double orth_error=-1.0,idem_error=-1.0,sym_error=-1.0;   // -1: not evaluated (MATRIX_DIAGNOSTICS FINAL, mid-run) or not applicable
  double spin_contamination=-1.0,spin_tolerance=0.0;   // worst |<S^2>-S(S+1)| over species once converged (-1: not evaluated)
  QString spin_detail;
  int streak=0,streak_required=0;
  bool has_adft=false;
  bool converged=false;
  bool failed=false;
  QString failure_reason;
  double cycle_seconds=0.0;
  struct Block { int species; QString name; double residual,dp; };
  std::vector<Block> blocks;                           // error de cada particula y espin
  int phi_kind=0;                                      // SCF::PotentialKind
  double phi=0.0;                                      // la que converge: energia, A u omega
  double particle_error=-1.0,particle_tolerance=0.0;
  // lo que solo explica como converge (pestaña Algoritmo)
  double mixing=-1.0,mixing_start=0.0;                 // -1: sin amortiguamiento
  bool diis=false,diis_reset=false;
  double screened=-1.0,screening_tolerance=0.0;        // % omitido; -1: sin cribado
  QString stability_state,stability_table,qn_table;   // hessiano orbital: texto de las tablas
  int roks_shift_cycle=-1;                             // -1: no es ROKS; 0: sin activar
  bool hold=false;       // the worker waits after this cycle until ReleaseView(): the GUI may read the densities
};

typedef std::shared_ptr<const SCFSnapshot> SCFSnapshotPtr;
Q_DECLARE_METATYPE(SCFSnapshotPtr)

// Runs SCF::Step() on a dedicated QThread.  Pause and cancel requests are
// checked between cycles: a cycle that is already running always completes,
// so the SCF state is never left half-updated.
class SCFWorker : public QObject
{
  Q_OBJECT

  public:
    enum FinishReason { CONVERGED=0, FAILED=1, CANCELLED=2, STEP_LIMIT=3 };

    explicit SCFWorker(QM*);

    void RequestPause(bool on) { pause_requested.store(on); }
    // Cancels every run whose id is <= run_id, including runs still waiting
    // in the thread's event queue.  Run ids must increase monotonically.
    void RequestCancel(int run_id);
    bool Busy(void) const { return busy.load(); }
    // Live Rendering layers: every n cycles (0: never) the run waits after the
    // cycle, with snapshot.hold set, until the GUI calls ReleaseView().
    void SetViewEvery(int n) { view_every.store(n); }
    void ReleaseView(void) { view_hold.store(false); }

    // Blocks the caller until the current cycle (if any) has finished.
    // Call RequestCancel() first, otherwise this waits for the whole run.
    void WaitUntilIdle(void);

  public slots:
    // max_steps < 0 runs until convergence, failure or cancellation.
    void Run(int run_id,int max_steps);

  signals:
    void snapshotReady(SCFSnapshotPtr);
    void runFinished(int run_id,int reason);

  private:
    QM *qm;
    QMutex run_mutex;
    std::atomic<bool> pause_requested;
    std::atomic<int> cancelled_through;
    std::atomic<bool> busy;
    std::atomic<int> view_every;
    std::atomic<bool> view_hold;   // apart from pause_requested: the Pause key must not release it
};

#endif // AGV_SCFWORKER_H

#endif
