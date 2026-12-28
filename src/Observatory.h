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

#ifndef AGV_OBSERVATORY_H
#define AGV_OBSERVATORY_H

#include <vector>

#include <QWidget>
#include <QLabel>
#include <QLineEdit>
#include <QPointer>
#include <QVector3D>
#include <QMatrix4x4>
#include <functional>
#include <TelemetrySnapshots.h>

#include <SCFWorker.h>
#include <Criteria.h>

class Agave;
class QVBoxLayout;
class RunArchive;
class QPushButton;
class QGridLayout;
class QTabWidget;
class QSlider;
class QTableWidget;
class QComboBox;
class QSpinBox;
class QDoubleSpinBox;
class QPlainTextEdit;
class QTimer;

// ---------------------------------------------------------------------------
// "Topology Observatory" shell.  Re-hosts the existing Agave pages in docks
// around a dominant 3D stage.  It owns no scientific state: every control
// writes through the same System/SCF setters the classic pages use, and all
// live data arrives as SCFSnapshot copies already filtered by WinSCF.
//
//   +-----------------------------------------------------------------+
//   | header: SYS | METHOD | MODEL | STATE | CYCLE                      |
//   +--+-----------+-----------------------------------+-----------+--+
//   |r | INPUT     |                                   | RENDERING |r |
//   |a | BUILDER   |          3D STAGE (Viewer)        | [α][β][αβ]|a |
//   |i | accordion |                                   |           |i |
//   |l |           |                                   |           |l |
//   +--+-----------+-----------------------------------+-----------+--+
//   | TELEMETRY (only SCF graphs): energy | convergence | perf | proof |
//   +-----------------------------------------------------------------+
//   | status bar: [Telemetry] [Fit workspace]                          |
// ---------------------------------------------------------------------------
namespace Observatory
{
  // The default.  False only for --classic on the command line or AGAVE_UI=classic
  // (the unthemed tab window); --observatory and AGAVE_UI=observatory are still accepted.
  bool Requested(int argc,char **argv);
  // Call once, after Agave has been constructed and before it is shown.
  void Install(Agave*);
}

// Scientific-notation field: shows 1.000e-08, accepts any double literal.
class SciField : public QLineEdit
{
  Q_OBJECT
  public:
    SciField(double minimum,double maximum,QWidget *parent=0);
    void SetValue(double);
    double Value(void) const { return value; }
  signals:
    void valueCommitted(double);
  private slots:
    void Commit(void);
  private:
    double value,lo,hi;
};

// Antialiased polyline without markers, optional dashed reference level.
class Sparkline : public QWidget
{
  Q_OBJECT
  public:
    explicit Sparkline(const QColor& stroke,QWidget *parent=0);
    void SetData(const std::vector<double>&);
    void SetReference(bool on,double level=0.0);
    QSize sizeHint(void) const override { return QSize(220,56); }
  protected:
    void paintEvent(QPaintEvent*) override;
  private:
    std::vector<double> data;
    QColor stroke;
    bool has_reference=false;
    double reference=0.0;
};

// Curves against the SCF cycle with minimal axes: first and last cycle below, the range (and the reference) at the left.
// Tones are Theme tokens, resolved at paint so a theme switch repaints them.
class CycleChart : public QWidget
{
  public:
    struct Series { const char *token; QString label; std::vector<double> y; };
    explicit CycleChart(QWidget *parent=0);
    void Set(const std::vector<Series>&);
    void SetMarks(const std::vector<size_t>& m) { marks=m; update(); }   // verticales ambar (reinicios DIIS)
    void SetReference(double level) { has_reference=true; reference=level; }
    void SetDecades(bool on) { decades=on; }   // the values are log10: label them as powers of ten
    void SetBand(bool on) { band=on; }         // fill between the first two curves
    QString Describe(void) const;              // what is drawn, in one line (selftest)
    QSize sizeHint(void) const override { return QSize(240,110); }
  protected:
    void paintEvent(QPaintEvent*) override;
  private:
    std::vector<Series> series;
    std::vector<size_t> marks;
    bool has_reference=false,decades=false,band=false;
    double reference=0.0;
};

// OPT trajectory: ball-and-stick frames of <job>_opt_trajectory.xyz painted in 2D; dragging rotates. Not the Viewer.
class TrajectoryView : public QWidget
{
  Q_OBJECT
  public:
    explicit TrajectoryView(QWidget *parent=0);
    int Load(const QString& path);   // frames read; a missing file clears the view
    int Frames(void) const { return int(frames.size()); }
    int Bonds(void) const;           // in the shown frame
    QString Label(void) const;
    QSize sizeHint(void) const override { return QSize(220,160); }
  public slots:
    void SetFrame(int);
  protected:
    void paintEvent(QPaintEvent*) override;
    void mousePressEvent(QMouseEvent*) override;
    void mouseMoveEvent(QMouseEvent*) override;
  private:
    struct Frame { int cycle=0,point=0; double energy=0.0; std::vector<int> z; std::vector<QVector3D> r; };   // r in Angstrom
    std::vector<Frame> frames;
    int current=0;
    QVector3D center; float extent=1.0f;   // fixed over the whole trajectory so atoms do not jump between frames
    QMatrix4x4 rotation;
    QPoint grab;
    bool Bonded(const Frame&,size_t,size_t) const;
};

// G1PP poles of <job>_propagator_poles.csv as bars: energy (eV) across, strength up, one colour per route.
class PoleSpectrum : public QWidget
{
  Q_OBJECT
  public:
    struct Pole { double ev,strength; int route; };
    explicit PoleSpectrum(QWidget *parent=0);
    void SetPoles(const std::vector<Pole>&);
    int Poles(void) const { return int(poles.size()); }
    int Selected(void) const { return selected; }
    QSize sizeHint(void) const override { return QSize(220,56); }
  public slots:
    void Select(int);   // index in the file order; -1: none
  protected:
    void paintEvent(QPaintEvent*) override;
  private:
    std::vector<Pole> poles;
    int selected=-1;
};

class InputBuilder : public QWidget
{
  Q_OBJECT
  public:
    explicit InputBuilder(Agave*);
  public slots:
    // Re-read setters' current values (another page may have changed them).
    void SyncFromModel(void);
    // Locks editors during an SCF run; the calculation pages stay live so
    // Stop/Pause keep working (WinQM::SetTaskMode locks the other pages).
    void SetRunning(bool);
  private:
    Agave *agv;
    std::vector<QWidget*> lockable;
};

namespace GuiCriteria { class Cells; }

class TelemetryPanel : public QWidget
{
  Q_OBJECT
  public:
    TelemetryPanel(Agave*,std::function<void()> criteriaChanged,QWidget *parent=0);
    void AddPage(QWidget*,const QString&);
    void AddFrames(QWidget*);   // 3D frames of the SCF, shown only
    void SetLocked(bool);   // a task runs: thresholds cannot be edited
    // Also rebuilds the metric choices like WinSCF::UpdateMetricChoices.
    void SetTolerances(double energy,double residual,double density,
                       double fit,double minmax,bool adft,
                       double orth,double idem,double sym,int charge=0);
    std::function<void()> recompute;   // banda: volver a calcular con los umbrales nuevos
  public slots:
    void OnSnapshot(SCFSnapshotPtr);
    void OnRunState(bool running);
    void Clear(void);
    void Note(const QString& text) { Log("VIEW",text); }
    // OPT and Angular views; each switches the tab to the method that starts running.
    void OnOptStep(const OptSnapshot&);
    void OnOptReset(void);
    void OnOptRunState(bool running);
    void OnAngular(const AngularSnapshot&);
    void OnMP2(const MP2Snapshot&);
    void ShowPropagator(const QString& base,const QString& status=QString());   // reads <base>_propagator_{poles,certification,active_space}.csv of a finished run; status captions an empty one
    void OnPropagator(const QString& event,const QString& a,const QString& b);   // a run of the G1PP page, live (GuiPropagator::Tell)
    void ShowPropagatorArchive(const RunArchive&);   // the tables of the last archived run; without them the tab stays as it was
    void ResetMethods(void);   // OPT, Angular, MP2 and G1PP rows back to not run: an .agvchk replaces the system they were graded on
    void ShowScf(void);
    void ShowTab(int);
  public:
    // Gate U3c-3b: what the badges say is not reliable, for the Rendering dock (contract 5.4).
    struct Alert { CritState state; QString text,reason; int tab; };
    QList<Alert> Alerts(void) const;
  private:
    QTabWidget *tabs;
    QLabel *energyValue,*energyPhi;
    class QVBoxLayout *frameCol;
    QWidget *optPage,*angPage,*mp2Page,*g1Page;
    struct AlgoRow { QLabel *name,*now,*worry; } algoRows[6];
    CycleChart *mixChart,*dpChart;
    std::vector<size_t> resets; std::vector<double> mixes;
    void ShowAlgorithm(const SCFSnapshot&);
    struct Band { QLabel *state=0,*why=0; };
    Band MakeBand(QVBoxLayout*,QWidget* parent);
    void SetBand(Band&,int state,const QString& text,const QString& why);   // state: CritState
    Band scfBand,optBand,stabilityBand;
    QTableWidget *stabilityTable=nullptr,*qnTable=nullptr;
    void ShowStability(const SCFSnapshot*);
    QWidget *staleRow;
    int totalCharge=0;
    void ScfBand(bool running);
    // One row per criterion: value, state badge (click explains why), registry key (Criteria.cpp).
    struct CritRow { QLabel *name,*value; QPushButton *badge; };   // key and reason ride on the badge's properties
    CritRow MakeRow(QGridLayout*,int line,const QString& label,const char *key,QWidget *parent,const char *input=0,QLabel *error=0);
    GuiCriteria::Cells *cells;
    CritRow rows[6];   // |dE|, residual, block residual, density, ADFT fit, Min-Max
    CritRow certRows[6];   // orthonormality, idempotency, symmetry, streak, spin contamination, particles
    CritRow optRows[4];   // max force, RMS force, max displacement, RMS displacement
    CritRow angRows[2];   // grid error, terms passing
    CritRow mp2Rows[6];   // min |denominator|, max |amplitude|, small denominators, spin contamination, sector sum, HF stability
    QLabel *mp2Energy,*mp2Correlation,*mp2Status;
    CritRow g1Rows[2];    // routes certified, active-space shift
    PoleSpectrum *g1Spectrum;
    Sparkline *g1Line;
    QTableWidget *g1Table;
    QLabel *g1Source;
    QLabel *g1Stage[5];   // MODEL, FCI_SECTOR, SUM_RULES, ETA_SCAN, ACTIVE_SPACE
    QStringList g1Plan;   // the stages the running (or last) run has
    QString g1Poles,g1Space;   // tables of the running run, as far as they got
    void StageBar(int current,const QString& detail=QString());   // -1: none started, 5: all done
    bool FillPropagator(const QString& name,const QString& poles,const QString& cert,const QString& space,const QString& run,bool live);
    void SetState(CritRow&,const QString& value,CritState,const QString& reason);
    QLabel *optEnergyValue,*optDelta,*optScf,*optReason,*angStage;
    Sparkline *optLine;
    TrajectoryView *optView;
    QSlider *optSlider;
    QLabel *optFrame;
    std::vector<double> optEnergies;
    bool angRunning=false;   // the tab is switched once per run, so the user can leave it
    void SetRow(CritRow&,double value,double tolerance,bool halted);
    void SetScfRows(const SCFSnapshot&,bool halted);
    void SetCert(const SCFSnapshot&,bool halted);
    void ResetRow(CritRow&);
    QLabel *cycleTime,*meanTime,*cycleCount;
    CycleChart *convergenceChart,*phiChart,*adftBounds;
    CycleChart *optRatios,*optGap;
    std::vector<double> optRatio[4];
    void RedrawConvergence(void);
    QFrame *adftCard;                     // only for an ADFT run
    bool adftRun=false;
    std::vector<double> boundLow,boundHigh;   // fitted Coulomb energy with the previous and the current fit, every cycle
    QPlainTextEdit *proof;
    std::vector<double> energies,seconds,phis;
    // Raw per-cycle errors, normalized at draw time (like WinSCF::RefreshGraphs):
    // energy, residual (also DIIS commutator), density, ADFT fit, Min–Max (these two drawn in the ADFT card), block.
    std::vector<double> errors[6];
    bool running=false;
    double tolE=1.0,tolR=1.0,tolD=1.0,tolF=1.0,tolM=1.0,tolO=1.0,tolI=1.0,tolS=1.0;
    SCFSnapshotPtr last;
    void Log(const QString& tag,const QString& text);
};

class ObservatoryHeader : public QWidget
{
  Q_OBJECT
  public:
    explicit ObservatoryHeader(Agave*);
  public slots:
    void RefreshIdle(void);
    void OnSnapshot(SCFSnapshotPtr);
    void OnRunState(bool running);
  private:
    Agave *agv;
    QLabel *system,*method,*model,*state,*cycle;
    bool running=false;
    SCFSnapshotPtr last;
    void SetState(const QString& text,const char *tone);
};

#endif // AGV_OBSERVATORY_H

#endif
