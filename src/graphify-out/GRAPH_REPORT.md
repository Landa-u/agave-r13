# Graph Report - src  (2026-12-30)

## Corpus Check
- 276 files · ~324,943 words
- Verdict: corpus is large enough that graph structure adds value.
- Unclassified: 10 file(s) not represented in the graph (top: .pro 2, .xyz 2, (none) 1)

## Summary
- 7845 nodes · 16927 edges · 406 communities (258 shown, 148 thin omitted)
- Extraction: 85% EXTRACTED · 15% INFERRED · 0% AMBIGUOUS · INFERRED: 2485 edges (avg confidence: 0.85)
- Token cost: 0 input · 0 output

## Graph Freshness
- Built from commit: `d6964db2`
- Run `git rev-parse HEAD` and compare to check if the graph is stale.
- Run `graphify update .` after code changes (no API cost).

## Community Hubs (Navigation)
- SCF
- WinPlot
- Species
- OPT
- GuiDriver.cpp
- Parameter.h
- Gradient
- MD
- Symmetry
- WinSCF
- Structure
- WinRT
- ThermalOccupations
- WinQM
- Curve
- ComplexMatrix
- SCF::Step
- WinOPT
- Species
- System
- ADFT
- Viewer.cpp
- MulticomponentDIIS
- PBC
- QM
- Lebedev.cpp
- fstream
- WinGeo
- Reflow
- Basis
- JobManager
- RelaxedScan
- OPT::Step
- WinTDDFT
- TelemetryPanel
- FrameChrome.cpp
- JobManager::Run
- Shell
- WinProp
- JobManager::Load
- Grid.cpp
- CFP
- Atom
- SumKDC
- SumSQC
- SurfaceFieldKind
- Surface
- Block
- Canvas
- WinSpecies
- SQO
- Plotter
- Vector
- PropagatorSettings
- Matrix.h
- ClusterResult
- Internals
- NMR.cpp
- MDAnalysis
- SCFWorker
- .Run
- CoordPlot
- element
- SQC
- KDC
- WinAngular
- DFT
- ECP.cpp
- LCSQC
- Observatory.cpp
- Propagator.cpp
- Integrator.cpp
- Plot
- PLCGM
- RunData
- Equation.cpp
- LCSumKDC
- WinPlot.cpp
- Matrix
- Observatory.h
- LCGM
- ScanAxis
- Tag
- QMEngine
- PeriodicFamilyId
- Evaluator.cpp
- GuiMD
- WinProp.cpp
- OptSnapshot
- RtResults
- SpinCSF.cpp
- Lex
- PlotLayer
- Array
- Set
- FitOnResize
- Agave
- .RunInternal
- FockKet
- StaticReport
- DeltaSCFRow
- MD.cpp
- MP2Snapshot
- Harmonic.cpp
- main
- Vibrations
- LOI
- LOLOI
- Plotter.h
- functional
- vector
- QString
- ObservatoryHeader
- CritState
- Viewer.h
- Surface::Compute
- AmplitudeRow
- CutData
- SCFSnapshot
- Drift
- SQEO
- PropagatorLehmann.cpp
- GuiInput.cpp
- TdResults
- KD
- vector
- PII.h
- LehmannResult
- EPCFunctional.cpp
- sstream
- Radial
- ElementCell
- InputModel
- LCKDC
- MDSettings
- .RequestPlot
- .PrepareForSCF
- IRC.cpp
- .Run
- RunArchive
- SurfaceFieldData
- WinFreq
- SE.cpp
- Panel
- map
- Cells
- .ReadState
- RouteDefinition
- JobManager.cpp
- CoordPlot
- iostream
- ModelHessian.cpp
- AuditRow
- MPPT.cpp
- System.cpp
- Cells::Item
- Keyword
- GuiMD.cpp
- WinADPT
- .Natom
- BohrToAngstrom
- Field
- Repolish
- MP2Configuration
- WinGeo.cpp
- GM
- .OneParticleMatrix
- .Multiply
- Symmetry.cpp
- SCF.cpp
- string
- DispersionD3
- Becke
- Row
- SSQ.h
- Tab
- DHS
- Alert
- ConceptualSet
- Bessel.cpp
- build_batch.sh
- build_gui.sh
- CLAUDE.md
- WinPlot::WinPlot
- WinGeo::RefreshPalette
- RTADFT
- .Prepare
- XcPart
- .Prepared
- NoseHoover
- EnergyGradient
- CycleChart
- FreqRun
- Model
- string
- GeometryFrame
- RunArchive
- Species
- GradPart
- GridResults
- .Extrapolate
- TDOptions
- .LaunchRun
- Series
- WinSCF.h
- DenominatorRow
- PairRow
- CFP.h
- CFunctional.cpp
- Row
- EquationImage
- WinFreq.cpp
- WinPlot::BuildPlot
- WinADPT::ComputeConceptual
- SpinRow
- GuiCut.cpp
- XFunctional.cpp
- SectorRow
- ChannelRow
- .Finish
- TimerRow
- DecimalPoint
- WinProp.h
- Gradient::EvaluateAnalytical
- Matrix
- Energy
- MP2Algebra.h
- WinSpecies::WinSpecies
- TelemetrySnapshots.h
- .Apply
- Modal
- LehmannResult
- AllBasisScope
- ShellRef
- WinProp::WinProp
- .CaptureGeometry
- FitTabs
- InversionSolver
- WinFreq::Compute
- .tr
- Saved
- Entry
- GuiCriteria.cpp
- FieldType
- State
- Grid
- LayerNameButton
- CutCanvas
- Step
- ResultBlock
- Key
- TeXSection
- .CoreMatrixDerivatives
- ExcitedStates
- .Snapshot
- CutCanvas
- Surface::BuildLocalPotential
- DFT::~DFT
- .LoadColourMap
- Fixed
- AutoViewRange
- MulticomponentDIIS::LastStatus
- GuiSection.h
- GradientTermStatus
- Label
- GradientShellRef
- .ActiveSpinBlocks
- CutAtom
- FrozenOrbitalRow
- .CriteriaDialog
- EsTranslator
- .SetData
- QWidget
- Mark
- .OneParticleMatrix
- LocalDescriptors
- PB45Identity
- Option
- .Diagonalize
- GuiPropagator.h
- Kind
- GuiMD::Read
- ComplexMatrix.h

## God Nodes (most connected - your core abstractions)
1. `SCF` - 401 edges
2. `WinPlot` - 254 edges
3. `Species` - 230 edges
4. `System` - 184 edges
5. `TelemetryPanel` - 146 edges
6. `Plotter` - 124 edges
7. `OPT` - 120 edges
8. `JobManager` - 106 edges
9. `WinGeo` - 105 edges
10. `Surface` - 100 edges

## Surprising Connections (you probably didn't know these)
- `WinRT::WinRT()` --calls--> `text`  [INFERRED]
  WinRT.cpp → RunArchive.h
- `WinSCF::OpenTheoryDialog()` --calls--> `accepted`  [INFERRED]
  WinSCF.cpp → RunArchive.h
- `Viewer::SetObservatoryTheme()` --calls--> `QColor`  [INFERRED]
  Viewer.cpp → WinPlot.h
- `WinGeo::Update()` --calls--> `layout`  [INFERRED]
  WinGeo.cpp → WinProp.h
- `Current()` --calls--> `InputKeywords()`  [INFERRED]
  GuiInput.cpp → InputModel.cpp

## Import Cycles
- None detected.

## Communities (406 total, 148 thin omitted)

### Community 0 - "SCF"
Cohesion: 0.01
Nodes (133): Matrix, MulticomponentDIIS, QM, SCF, active_mixing, adft_fit_pass, adft_minmax_pass, block_residual_pass (+125 more)

### Community 1 - "WinPlot"
Cohesion: 0.02
Nodes (118): Agave, CutPanel, GuiSection, PlotFrame, bytes, label, surfaces, Plotter (+110 more)

### Community 2 - "Species"
Cohesion: 0.02
Nodes (98): Array, Basis, ComplexMatrix, ECP, Matrix, Species, auxis, basis (+90 more)

### Community 3 - "OPT"
Cohesion: 0.03
Nodes (52): SetOpt(), OPT::Converged(), OPT::LastReason(), OPT::Move(), OPT::Stopped(), OPT, armijo, constraints (+44 more)

### Community 4 - "GuiDriver.cpp"
Cohesion: 0.22
Nodes (13): Capture(), Clean(), Find(), FindItem(), FindTab(), GuiDriver::DumpUI(), GuiDriver::Run(), OpenCheckpoint() (+5 more)

### Community 5 - "Parameter.h"
Cohesion: 0.14
Nodes (11): GAPP::NumberOfHoles(), GAPP::NumberOfParticles(), GAPP, GAPP::GAPP(), last_cycles, last_dw, last_residual, last_z (+3 more)

### Community 6 - "Gradient"
Cohesion: 0.09
Nodes (13): Gradient::BuildTermStatus(), Gradient::IsComplete(), Gradient::NuclearRepulsion(), Gradient::Refused(), Gradient, complete, gi, gradient (+5 more)

### Community 7 - "MD"
Cohesion: 0.08
Nodes (20): MD::Kinetic(), MD::Temperature(), MD, bath, coupling, dof, engine, first (+12 more)

### Community 8 - "Symmetry"
Cohesion: 0.07
Nodes (26): Basis, LOLOI, Matrix, Structure, Symmetry, distanceMatrix, gen, genname (+18 more)

### Community 9 - "WinSCF"
Cohesion: 0.04
Nodes (34): WinSCF::FlushView(), WinSCF::SaveResults(), WinSCF, agv, cells, certification, certificationButton, convergence (+26 more)

### Community 12 - "WinRT"
Cohesion: 0.04
Nodes (43): Agave, WinRT::KickEdited(), WinRT::Missing(), WinRT::SaveField(), WinRT::SaveTrace(), WinRT::Signature(), WinRT::SyncField(), QM (+35 more)

### Community 13 - "ThermalOccupations"
Cohesion: 0.06
Nodes (24): SCF::FinalMatrixDiagnosticsPass(), SCF::Guess(), SCF::MaximumBlockResidualRMS(), SCF::MaximumElementCommutator(), SCF::ParticleError(), SCF::WriteEnergyTermTimingReport(), SCF::WriteHydrogenReports(), Species (+16 more)

### Community 14 - "WinQM"
Cohesion: 0.06
Nodes (36): Agave, GuiMD, QM, QTabWidget, System, WinADPT, WinAngular, WinFreq (+28 more)

### Community 15 - "Curve"
Cohesion: 0.05
Nodes (32): Curve, antialiased, brush, Curve::Curve(), Curve::HighlightPoint(), Curve::minimumSizeHint(), Curve::paintEvent(), pen (+24 more)

### Community 16 - "ComplexMatrix"
Cohesion: 0.12
Nodes (5): ComplexMatrix, dim_col, dim_row, ivalues, rvalues

### Community 19 - "SCF::Step"
Cohesion: 0.06
Nodes (8): SCF::AufbauWarning(), SCF::ConfigureDIIS(), SCF::HalfFilledWarning(), SCF::Retry(), SCF::SeekConvergence(), SCF::SmearNow(), SCF::Step(), SCF::CheckStability()

### Community 20 - "WinOPT"
Cohesion: 0.07
Nodes (19): WinOPT::Refresh(), WinOPT::SaveResults(), WinOPT::SetGraphical(), WinOPT::Setup(), WinOPT::Start(), WinOPT::Stop(), WinOPT, agv (+11 more)

### Community 21 - "Species"
Cohesion: 0.04
Nodes (21): SCF::BuildFock(), SCF::NewOccupations(), AddCoulombBlock(), AddExchangeBlock(), BlockMaxAbs(), Species::EnsureSchwarzBounds(), Species::EvaluateFittingCoefficients(), Species::NewMOs() (+13 more)

### Community 22 - "System"
Cohesion: 0.02
Nodes (43): Basis, Integrator, Matrix, Species, Structure, Symmetry, System, active_epc_functional (+35 more)

### Community 23 - "ADFT"
Cohesion: 0.04
Nodes (41): ADFT, ec, ec_pair, ec_same_species, epc_available, epc_energy, epc_functional_name, epc_species (+33 more)

### Community 24 - "Viewer.cpp"
Cohesion: 0.06
Nodes (20): width, Arrow(), Viewer::ChangeTags(), Viewer::DrawLegend(), Viewer::DrawMoments(), Viewer::FitToScene(), Viewer::Grab(), Viewer::initializeGL() (+12 more)

### Community 25 - "MulticomponentDIIS"
Cohesion: 0.06
Nodes (16): MulticomponentDIIS::Enabled(), MulticomponentDIIS::HistorySize(), MulticomponentDIIS::LastConditionProxy(), MulticomponentDIIS::LastMaxCoefficient(), MulticomponentDIIS::Reset(), MulticomponentDIIS, coefficient_limit_, current_cycle_ (+8 more)

### Community 26 - "PBC"
Cohesion: 0.07
Nodes (24): ComplexMatrix, PBC, A1, A2, A3, B1, B2, B3 (+16 more)

### Community 27 - "QM"
Cohesion: 0.04
Nodes (49): ADFT, ADPT, QM::PrepareForADPT(), QM::PrepareForRT(), QM::PrepareForTDDFT(), MPPT, OPT, PBC (+41 more)

### Community 28 - "Lebedev.cpp"
Cohesion: 0.13
Nodes (34): gen_oh(), ld0006(), ld0014(), ld0026(), ld0038(), ld0050(), ld0074(), ld0086() (+26 more)

### Community 29 - "fstream"
Cohesion: 0.07
Nodes (23): Hessian::Compute(), Hessian, asymmetry, dalpha, dipole_derivatives, dmu, e0, engine (+15 more)

### Community 30 - "WinGeo"
Cohesion: 0.04
Nodes (39): Agave, WinGeo::Busy(), WinGeo::ShowSelection(), QAction, QCheckBox, QComboBox, QHideEvent, QLabel (+31 more)

### Community 32 - "Reflow"
Cohesion: 0.07
Nodes (10): Create(), Reflow::Break(), Reflow::minimumSize(), Reflow::~Reflow(), Reflow::sizeHint(), GuiReflow::Rewrap(), Reflow, ends (+2 more)

### Community 33 - "Basis"
Cohesion: 0.08
Nodes (16): AgavePackagedBasisPath(), AgavePositronBasisPath(), Basis, mol, nco, nuclear_basis_hash, proton_template_hash, set (+8 more)

### Community 34 - "JobManager"
Cohesion: 0.02
Nodes (86): JobManager, adpt_orbitals, adpt_polar, adpt_requested, adpt_spin, adpt_type, angular_degeneracy_tol, angular_grid_tol (+78 more)

### Community 35 - "RelaxedScan"
Cohesion: 0.07
Nodes (10): RelaxedScan::Save(), RelaxedScan::Step(), RelaxedScan::Total(), QM, RelaxedScan, axes, next_point, opt_settings (+2 more)

### Community 36 - "OPT::Step"
Cohesion: 0.11
Nodes (10): OPT::Setup(), OPT::Step(), PRFO, direction, follow, followed_eigenvalue, negative, SymmetricEigen() (+2 more)

### Community 37 - "WinTDDFT"
Cohesion: 0.05
Nodes (39): Agave, GuiSection, QCheckBox, QComboBox, QLabel, QLineEdit, QM, QPushButton (+31 more)

### Community 38 - "TelemetryPanel"
Cohesion: 0.02
Nodes (80): TelemetryPanel::ResetMethods(), TelemetryPanel, adftBounds, adftCard, adftRun, angPage, angRows, angRunning (+72 more)

### Community 39 - "FrameChrome.cpp"
Cohesion: 0.12
Nodes (6): Agave::Agave(), EdgesAt(), Filter, win, Install(), QMainWindow

### Community 40 - "JobManager::Run"
Cohesion: 0.11
Nodes (8): JobManager::Run(), OPT::Theory(), QM, ResultTable, closed, name, qm, WinSCF::Sync()

### Community 41 - "Shell"
Cohesion: 0.06
Nodes (18): Shell::EvaluateRadius(), Shell::PrintOut(), Shell::Radius(), Shell, cartesian_to_spherical, d, input_d, is_normalized (+10 more)

### Community 42 - "WinProp"
Cohesion: 0.03
Nodes (51): WinProp::DefaultOrbitals(), WinProp::Evaluate(), WinProp::RunMP2(), WinProp::StopEvaluate(), WinProp::UpdateEquation(), WinProp, agv, correlation (+43 more)

### Community 44 - "JobManager::Load"
Cohesion: 0.06
Nodes (4): ResetSession(), JobManager::Load(), WinSCF::ApplyMermin(), WinSCF::OpenTheoryDialog()

### Community 45 - "Grid.cpp"
Cohesion: 0.14
Nodes (7): Grid, dstep, Grid::Grid(), npoint, revision, vertex, Structure

### Community 46 - "CFP"
Cohesion: 0.06
Nodes (25): CFP, basis, becke, bessel, cfpr, cfpw, current_potential, dca (+17 more)

### Community 48 - "Atom"
Cohesion: 0.07
Nodes (28): Atom, angle, Atom::Atom(), atomic_number, bond, dihedral, Atom::Distance(), Atom::GetColor() (+20 more)

### Community 49 - "SumKDC"
Cohesion: 0.08
Nodes (9): SumKDC::Beautify(), SumKDC::ShiftDown(), SumKDC::Simplify(), KDC, SumKDC, index, kdc, tag (+1 more)

### Community 50 - "SumSQC"
Cohesion: 0.09
Nodes (11): KDC, LCKDC, LCSumKDC, SQC, SQEO, SumKDC, SumSQC, index (+3 more)

### Community 51 - "SurfaceFieldKind"
Cohesion: 0.05
Nodes (39): Surface::FieldKind(), SurfaceFieldKind, FIELD_ALPHA_DENSITY, FIELD_ALPHA_RESPONSE_DENSITY, FIELD_BETA_DENSITY, FIELD_BETA_RESPONSE_DENSITY, FIELD_CONTACT, FIELD_COULOMB_POTENTIAL (+31 more)

### Community 52 - "Surface"
Cohesion: 0.03
Nodes (27): Surface::FinalizeField(), Surface, cmap, color, color_field, color_field_name, field, grid (+19 more)

### Community 53 - "Block"
Cohesion: 0.09
Nodes (26): Block, c0, n, pair_, sp, spins, w, Dot() (+18 more)

### Community 54 - "Canvas"
Cohesion: 0.04
Nodes (41): Arrow, add, alpha, from, to, Canvas, agv, all (+33 more)

### Community 55 - "WinSpecies"
Cohesion: 0.05
Nodes (27): QShowEvent, WinSpecies::CommitBasisText(), WinSpecies::Default(), WinSpecies::RefreshHydrogenCenters(), WinSpecies::ShowBasis(), WinSpecies::SyncFromSystem(), QCheckBox, QComboBox (+19 more)

### Community 56 - "SQO"
Cohesion: 0.12
Nodes (10): GM::GetSum(), SQO::SetAsMPV(), LCSumKDC, SQC, SQEO, SQO, sumsqc, weight (+2 more)

### Community 57 - "Plotter"
Cohesion: 0.03
Nodes (36): Plotter::Clear(), Plotter::ClearFieldCache(), Plotter::CurrentPlotStyle(), Plotter::CurrentPlotType(), Plotter::DrawPlaneFrames(), Plotter::FieldCacheBytes(), Plotter::FramedPlanes(), Plotter::InvalidateSurfaceLists() (+28 more)

### Community 58 - "Vector"
Cohesion: 0.17
Nodes (5): Matrix, Vector, x, y, z

### Community 59 - "PropagatorSettings"
Cohesion: 0.15
Nodes (20): PropagatorPlan, proton_orbitals, routes, states, PropagatorSettings, block_read, routes, values (+12 more)

### Community 60 - "Matrix.h"
Cohesion: 0.08
Nodes (19): ADPT, alchemical, converged, electric_field, geometrical, keep_fukui, orbital_occupation, perturbation_label (+11 more)

### Community 61 - "ClusterResult"
Cohesion: 0.04
Nodes (50): Acc, peak, peak_index, q, r, rr, ClusterOptions, enabled (+42 more)

### Community 62 - "Internals"
Cohesion: 0.13
Nodes (27): Angle(), Cross(), Dot(), Eigen(), GMatrix(), Internals, error, Internals::Internals() (+19 more)

### Community 63 - "NMR.cpp"
Cohesion: 0.06
Nodes (49): Base(), Density(), Deriv(), Dot(), Exchange(), Fn, NMRData, dia (+41 more)

### Community 64 - "MDAnalysis"
Cohesion: 0.07
Nodes (24): MDAnalysis, conserved, element, first_step, frames, histogram, kinetic, MDAnalysis::MDAnalysis() (+16 more)

### Community 65 - "SCFWorker"
Cohesion: 0.10
Nodes (10): SCFWorker::WaitUntilIdle(), QM, SCFWorker, cancelled_through, pause_requested, public, qm, run_mutex (+2 more)

### Community 66 - ".Run"
Cohesion: 0.10
Nodes (23): TDDFT::Refusal(), Davidson(), Dot(), Eigen(), Expand(), Label(), Response, b (+15 more)

### Community 68 - "CoordPlot"
Cohesion: 0.10
Nodes (11): CoordCanvas, grid, Point, e, x, y, points, two (+3 more)

### Community 69 - "element"
Cohesion: 0.07
Nodes (23): Thermo, atom, freq, inertia, linear, mass, multiplicity, natom (+15 more)

### Community 70 - "SQC"
Cohesion: 0.15
Nodes (4): LCKDC, SQC, a, SQEO

### Community 72 - "KDC"
Cohesion: 0.17
Nodes (3): KD, KDC, kd

### Community 73 - "WinAngular"
Cohesion: 0.04
Nodes (44): Agave, WinAngular::Cancel(), WinAngular::Save(), QComboBox, QDoubleSpinBox, QLabel, QM, QProgressBar (+36 more)

### Community 74 - "DFT"
Cohesion: 0.06
Nodes (29): CFunctional, DFT::InitializeStorage(), DFT, becke, cfunctional, grid_config, GridConfig, angular (+21 more)

### Community 75 - "ECP.cpp"
Cohesion: 0.15
Nodes (8): ECP, angint, bastab, ECP::ECP(), rint, slaa, slab, Species

### Community 76 - "LCSQC"
Cohesion: 0.18
Nodes (12): LCSQC, LCSQC::AddLCSQC(), LCSQC::AddSQC(), LCSQC::Clear(), LCSQC::Copy(), LCSQC::Delete(), LCSQC::MultiplyLCSQC(), LCSQC::Print() (+4 more)

### Community 77 - "Observatory.cpp"
Cohesion: 0.07
Nodes (31): ApplyTheme(), Badge(), Caption(), Card(), TelemetryPanel::RedrawConvergence(), TelemetryPanel::ShowScf(), CycleChart::CycleChart(), ErrorLine() (+23 more)

### Community 78 - "Propagator.cpp"
Cohesion: 0.19
Nodes (22): BuildPropagatorPlan(), Canonical(), Contains(), Expand(), Find(), HalfText(), MultipletList(), ParsePropagatorInput() (+14 more)

### Community 79 - "Integrator.cpp"
Cohesion: 0.26
Nodes (5): GammaCoulomb(), Integrator, Integrator::Integrator(), Set, Shell

### Community 80 - "Plot"
Cohesion: 0.11
Nodes (12): Plot, cursor, log, marks, message, series, x, xmax (+4 more)

### Community 81 - "PLCGM"
Cohesion: 0.13
Nodes (7): GM, LCGM, LCSQC, LCSumKDC, PLCGM, kind, lcgm

### Community 82 - "RunData"
Cohesion: 0.06
Nodes (35): impl, cancel_requested, last, RunData, algebra_ok, amplitudes, amplitudes_truncated, audit (+27 more)

### Community 83 - "Equation.cpp"
Cohesion: 0.28
Nodes (10): Block(), Caption(), Find(), Header(), Image(), Info(), Row, key (+2 more)

### Community 84 - "LCSumKDC"
Cohesion: 0.13
Nodes (5): LCSumKDC, sumkdc, weight, SQC, SumKDC

### Community 85 - "WinPlot.cpp"
Cohesion: 0.08
Nodes (27): WinPlot::AskImage(), WinPlot::ChooseCut(), WinPlot::DescribeFrames(), WinPlot::DescribePlane(), WinPlot::DescribeResponse(), WinPlot::FillFrameAtoms(), WinPlot::FitBox(), WinPlot::FrameChanged() (+19 more)

### Community 86 - "Matrix"
Cohesion: 0.07
Nodes (13): InverseCholesky(), InverseEVD(), InverseLU(), InverseQR(), InverseSVD(), Matrix, dim_col, dim_row (+5 more)

### Community 87 - "Observatory.h"
Cohesion: 0.04
Nodes (34): Agave, Cells, CoordPlot, InputBuilder::SyncFromModel(), SciField::Commit(), InputBuilder, agv, lockable (+26 more)

### Community 88 - "LCGM"
Cohesion: 0.13
Nodes (6): GM, LCGM, gm, weight, LCSumKDC, SQC

### Community 89 - "ScanAxis"
Cohesion: 0.11
Nodes (17): GeometryConstraints, axes, targets, tolerance, Kind, Angle, Dihedral, Distance (+9 more)

### Community 90 - "Tag"
Cohesion: 0.14
Nodes (6): Tag, label, number_of_excitations, order, Tag::Tag(), type

### Community 91 - "QMEngine"
Cohesion: 0.09
Nodes (11): QMEngine::LastSCFCycles(), QMEngine::Natom(), Engine, terms, want_dipole, want_polar, QMEngine, input_residual (+3 more)

### Community 92 - "PeriodicFamilyId"
Cohesion: 0.17
Nodes (12): PeriodicFamilyId, PF_ACTINIDE, PF_ALKALI, PF_ALKALINE, PF_COUNT, PF_HALOGEN, PF_LANTHANIDE, PF_METALLOID (+4 more)

### Community 93 - "Evaluator.cpp"
Cohesion: 0.19
Nodes (16): GetBasis(), GetBasisBatch(), GetBasisDerivatives(), GetChargeDensity(), GetChargeDensityDerivatives(), GetDensityLike(), GetDensityLikeDerivatives(), GetFukui() (+8 more)

### Community 94 - "GuiMD"
Cohesion: 0.05
Nodes (29): GuiMD::Finished(), GuiMD, agv, atoms, bandState, bandWhy, base, blocked (+21 more)

### Community 95 - "WinProp.cpp"
Cohesion: 0.08
Nodes (14): Model, QM, System, Viewer, WinGeo, WinPlot, WinQM, QWidget (+6 more)

### Community 96 - "OptSnapshot"
Cohesion: 0.09
Nodes (20): OptSnapshot, axes, converged, cycle, done, energy, max_disp, max_force (+12 more)

### Community 97 - "RtResults"
Cohesion: 0.06
Nodes (28): RtChart, Series, color, name, x, y, xName, RtResults (+20 more)

### Community 98 - "SpinCSF.cpp"
Cohesion: 0.12
Nodes (21): Expansion, SpinCSF::Apply(), SpinCSF::Build(), SpinCSF::Determinants(), SpinCSF::HasMultiplet(), SpinCSF::MaxAsymmetry(), SpinCSF::MultipletFromName(), SpinCSF::MultipletName() (+13 more)

### Community 99 - "Lex"
Cohesion: 0.16
Nodes (17): B(), Find(), Fold(), InputKeywords(), IsNumber(), Lex(), Put(), Reader (+9 more)

### Community 100 - "PlotLayer"
Cohesion: 0.08
Nodes (23): WinPlot::CutLayer(), PlotLayer, autoscale, channel, cmap, color, field, initial (+15 more)

### Community 101 - "Array"
Cohesion: 0.13
Nodes (16): Array, Array::Add(), Array::Array(), Array::Copy(), dim, Array::Fill(), Array::Scale(), Array::SetValue() (+8 more)

### Community 102 - "Set"
Cohesion: 0.10
Nodes (8): Set, basname, elname, is_neighbor, ll, nco, shell, ul

### Community 103 - "FitOnResize"
Cohesion: 0.33
Nodes (3): FitOnResize, fit, TableFit

### Community 104 - "Agave"
Cohesion: 0.11
Nodes (14): Agave, input_file, program_name, qm, status, sys, WinGeo::Take(), Snapshot (+6 more)

### Community 105 - ".RunInternal"
Cohesion: 0.13
Nodes (16): AuditSectorSums(), BuildSpinDiagnostics(), DetermineFrozenCore(), FinalizeDiagnostics(), FrozenCoreForZ(), GapProxy(), MPPT::MPPT(), OccupationsAreIntegral() (+8 more)

### Community 106 - "FockKet"
Cohesion: 0.13
Nodes (13): FockKet, alpha, beta, determinants, ket, nalpha, nbeta, two_s (+5 more)

### Community 107 - "StaticReport"
Cohesion: 0.08
Nodes (27): StaticObservable, error, name, status, tol, unit, value, StaticOrbitalRow (+19 more)

### Community 109 - "DeltaSCFRow"
Cohesion: 0.12
Nodes (16): DeltaSCFRow, converged, cycles, e_final, e_initial, m_final, m_initial, mp2 (+8 more)

### Community 110 - "MD.cpp"
Cohesion: 0.16
Nodes (3): MD::RemoveMomenta(), MD::MD(), RunMD()

### Community 111 - "MP2Snapshot"
Cohesion: 0.10
Nodes (21): MP2Snapshot, audit_pass, below_warning, cancelled, certified, completed, correlation, done (+13 more)

### Community 112 - "Harmonic.cpp"
Cohesion: 0.24
Nodes (7): Harmonic, ctostm, ptostm, stoctm, DoubleFactorial(), Factorial(), Noverk()

### Community 113 - "main"
Cohesion: 0.11
Nodes (16): Viewer, alpha, delta, delta_origin, mu, origin, public, td (+8 more)

### Community 114 - "Vibrations"
Cohesion: 0.10
Nodes (15): q_dummy(), Vibrations, depol_p, depol_u, failure, frequency, intensity, mass (+7 more)

### Community 116 - "LOLOI"
Cohesion: 0.20
Nodes (3): LOI, LOLOI, loi

### Community 117 - "Plotter.h"
Cohesion: 0.18
Nodes (10): Matrix, System, Agave, Grid, Surface, SurfaceFieldData, Basis, Grid (+2 more)

### Community 118 - "functional"
Cohesion: 0.14
Nodes (9): Array, System, Agave, QString, QWidget, Engine, Hessian::Hessian(), QM (+1 more)

### Community 119 - "vector"
Cohesion: 0.13
Nodes (14): MP2Diagnostics, audit_pass, below_warning, certified, completed, correlation, energy, max_amplitude (+6 more)

### Community 120 - "QString"
Cohesion: 0.17
Nodes (18): ColourSpeciesForField(), WinPlot::DensityChannel(), WinPlot::DescribeLayers(), WinPlot::LegendTitle(), WinPlot::UpdateFieldControls(), DecodeLayer(), Excited(), FieldUnit() (+10 more)

### Community 121 - "ObservatoryHeader"
Cohesion: 0.11
Nodes (15): ObservatoryHeader::RefreshIdle(), ObservatoryHeader, agv, cycle, last, method, model, public (+7 more)

### Community 122 - "CritState"
Cohesion: 0.14
Nodes (13): Criterion, adft_only, key, name, CriterionApplies(), CritState, CRIT_CERTIFIED, CRIT_INFO (+5 more)

### Community 123 - "Viewer.h"
Cohesion: 0.14
Nodes (9): Agave, AtomVisible(), Plotter, SelectedAtoms(), SetSelection(), System, Viewer::DrawStrings(), Viewer::wheelEvent() (+1 more)

### Community 124 - "Surface::Compute"
Cohesion: 0.12
Nodes (7): Surface::BuildFukui(), Surface::BuildInducedDensity(), Surface::BuildPairField(), Surface::CacheKey(), Surface::Compute(), Surface::IsNonNegativeField(), Filled()

### Community 125 - "AmplitudeRow"
Cohesion: 0.11
Nodes (18): AmplitudeRow, amplitude, channel, contribution, denominator, flags, integral, model (+10 more)

### Community 126 - "CutData"
Cohesion: 0.11
Nodes (17): CutData, atoms, colour, du, dv, hi, lo, nu (+9 more)

### Community 127 - "SCFSnapshot"
Cohesion: 0.04
Nodes (45): SCFSnapshot, Block, dp, name, block_residual, species, blocks, converged (+37 more)

### Community 128 - "Drift"
Cohesion: 0.11
Nodes (20): Agave, CycleChart, Drift, def, edit, key, limit, state (+12 more)

### Community 129 - "SQEO"
Cohesion: 0.24
Nodes (6): SQEO, id, set, SQEO::SQEO(), tqp, type

### Community 130 - "PropagatorLehmann.cpp"
Cohesion: 0.07
Nodes (50): Act(), AOShellsCoverBasis(), BuildSector(), CanonicalOrthogonalization(), Dot(), Key, LehmannTolerances, hermiticity (+42 more)

### Community 131 - "GuiInput.cpp"
Cohesion: 0.15
Nodes (33): ApplyMany(), ApplyOpt(), Check(), CheckSemantics(), CheckSyntax(), Current(), CurrentText(), Dir() (+25 more)

### Community 132 - "TdResults"
Cohesion: 0.09
Nodes (17): TdResults, axis, chart, checks, gamma, ionization, it, list (+9 more)

### Community 133 - "KD"
Cohesion: 0.23
Nodes (4): KD, a, b, KD::KD()

### Community 134 - "vector"
Cohesion: 0.10
Nodes (22): Structure, QM, Basis, QM, Integrator, Matrix, QM, Species (+14 more)

### Community 135 - "PII.h"
Cohesion: 0.23
Nodes (7): Basis, Integrator, Matrix, PII, sys, Species, System

### Community 136 - "LehmannResult"
Cohesion: 0.11
Nodes (19): LehmannResult, basis_functions, covariant_sum_rule_error, dropped, hamiltonian_asymmetry, max_pole_error, max_residual, max_s2_variance (+11 more)

### Community 137 - "EPCFunctional.cpp"
Cohesion: 0.12
Nodes (15): BNEps(), BNEpsDensity(), BNTerms, g, gg, h, n, ng (+7 more)

### Community 138 - "sstream"
Cohesion: 0.18
Nodes (7): Time::Human(), Time::Milliseconds(), Time::Minutes(), Time::Seconds(), Time::Start(), Time, ref_time

### Community 139 - "Radial"
Cohesion: 0.18
Nodes (11): Matrix, Radial, adrian, lmax, nangp, nradp, r, step (+3 more)

### Community 140 - "ElementCell"
Cohesion: 0.14
Nodes (7): ElementCell, badge, dim, marked, move, supported, z

### Community 141 - "InputModel"
Cohesion: 0.08
Nodes (23): Warnings(), InputModel, basis, gas, geometry_format, geometry_path, grid, grid_block (+15 more)

### Community 142 - "LCKDC"
Cohesion: 0.22
Nodes (4): KDC, LCKDC, kdc, weight

### Community 143 - "MDSettings"
Cohesion: 0.06
Nodes (28): JobManager::JobManager(), MDSettings, a1, a2, chain, dispersion, drift_fail, drift_min_ps (+20 more)

### Community 146 - ".PrepareForSCF"
Cohesion: 0.13
Nodes (8): System::QuantumHydrogenOwners(), ExistingFile(), FindAuxiliaryLibrary(), SiblingFile(), System::System(), WinSpecies::ApplyHydrogenSelection(), WinSpecies::ClearHydrogenSelection(), WinSpecies::SelectAllHydrogens()

### Community 147 - "IRC.cpp"
Cohesion: 0.10
Nodes (39): Apply(), Block(), Complement(), cosine(), dot(), Down(), Internal(), IRCSettings (+31 more)

### Community 148 - ".Run"
Cohesion: 0.18
Nodes (7): Counts(), Csv, DeltaSCF, ProtonSpecies(), ReadCsv(), to_string_p(), WinSCF::LoadedCheckpoint()

### Community 149 - "RunArchive"
Cohesion: 0.10
Nodes (13): Blob(), RunArchive, blocks, initial_state, model, opt_cycle, optimizing, recording (+5 more)

### Community 150 - "SurfaceFieldData"
Cohesion: 0.13
Nodes (14): SurfaceFieldData, error, evaluation_seconds, grid_revision, gx, gy, gz, integral (+6 more)

### Community 152 - "WinFreq"
Cohesion: 0.05
Nodes (29): Agave, WinFreq::Join(), WinFreq::Stop(), FreqRun, QM, WinFreq, agv, cancel (+21 more)

### Community 153 - "SE.cpp"
Cohesion: 0.10
Nodes (12): LCPLCGM::Clear(), LCPLCGM::Print(), LCPLCGM, plcgm, weight, PLCGM, SE::BuildPLCGMs(), LCPLCGM (+4 more)

### Community 154 - "Panel"
Cohesion: 0.06
Nodes (35): Create(), Finished(), FoldOf(), Go(), Idle(), Label(), Page, panel (+27 more)

### Community 155 - "map"
Cohesion: 0.09
Nodes (19): Agave, FileActions(), QMenu, Agave, Group, Acceleration, Certification, Convergence (+11 more)

### Community 156 - "Cells"
Cohesion: 0.10
Nodes (8): Cells, agv, items, locked, panel, readOnly, used, wide

### Community 157 - ".ReadState"
Cohesion: 0.09
Nodes (30): Agave::ReadFile(), BasisLibraryPath(), BasisRecord, atomic_number, name, shell, type, Checkpoint (+22 more)

### Community 158 - "RouteDefinition"
Cohesion: 0.10
Nodes (19): RouteDefinition, enabled, equivalent_route, final_nalpha, final_nbeta, final_two_s, id, initial_state (+11 more)

### Community 159 - "JobManager.cpp"
Cohesion: 0.35
Nodes (5): SpinNumberMap(), SpinWordMap(), TypeNumberMap(), TypeWordMap(), UpperAscii()

### Community 160 - "CoordPlot"
Cohesion: 0.17
Nodes (6): CoordPlot, canvas, edit, filled, scanning, steps

### Community 164 - "iostream"
Cohesion: 0.05
Nodes (29): ADPT::ADPT(), Integrator, Matrix, Set, Structure, CFP::CFP(), QMEngine::QMEngine(), Basis (+21 more)

### Community 165 - "ModelHessian.cpp"
Cohesion: 0.23
Nodes (10): Distance(), HessianModel, Baker, Fischer, Lindh, Unity, ModelForceConstants(), ModelHessian() (+2 more)

### Community 166 - "AuditRow"
Cohesion: 0.33
Nodes (6): AuditRow, count_mismatch, counting_error, pass, sector, sector_sum_error

### Community 168 - "MPPT.cpp"
Cohesion: 0.05
Nodes (21): MPPT::CancellationRequested(), MPPT::Enabled(), MPPT::LastDiagnostics(), MPPT::LastEnergy(), MPPT::LastRoute(), MPPT::LastRunCertified(), MPPT::LastRunCompleted(), MPPT::LastStatus() (+13 more)

### Community 169 - "System.cpp"
Cohesion: 0.06
Nodes (23): System::AuxiliaryBasisName(), System::AuxiliaryLibraryPath(), System::CertifyGSolver(), System::ClearSCFData(), System::Energy(), System::FixedProtonOnH(), System::GhostHydrogenCount(), System::GMatrixSolverName() (+15 more)

### Community 170 - "Cells::Item"
Cohesion: 0.13
Nodes (11): Cells::Item, all, check, def, edit, error, key, mark (+3 more)

### Community 171 - "Keyword"
Cohesion: 0.08
Nodes (24): IsOn(), Keyword, aliases, allowed, default_value, dependency, group, help (+16 more)

### Community 173 - "GuiMD.cpp"
Cohesion: 0.16
Nodes (6): Card(), GuiMD::Launch(), GuiMD::Running(), GuiMD::GuiMD(), Label(), State()

### Community 174 - "WinADPT"
Cohesion: 0.04
Nodes (34): Agave, WinADPT::Finish(), WinADPT::Join(), WinADPT::ShowStage(), WinADPT::Stop(), QM, WinADPT, after (+26 more)

### Community 175 - ".Natom"
Cohesion: 0.14
Nodes (7): WinGeo::ChangeCoordinates(), WinGeo::ChangeUnits(), WinGeo::DeleteAtom(), WinGeo::RedoGeometry(), WinGeo::RememberGeometry(), WinGeo::UndoGeometry(), SelectHydrogens()

### Community 176 - "BohrToAngstrom"
Cohesion: 0.13
Nodes (9): AngstromToBohr(), BohrToAngstrom(), DegreeToRadian(), RadianToDegree(), WinGeo::ExportBatchInput(), WinGeo::FixSelection(), WinGeo::RefreshAxes(), WinGeo::ScanSelection() (+1 more)

### Community 178 - "Field"
Cohesion: 0.14
Nodes (6): AllBasisScope, saved, Field, g, scopes, species

### Community 179 - "Repolish"
Cohesion: 0.12
Nodes (10): StateText(), TelemetryPanel::Clear(), TelemetryPanel::OnOptReset(), FillStability(), QPushButton, Repolish(), CritRow, badge (+2 more)

### Community 183 - "MP2Configuration"
Cohesion: 0.12
Nodes (17): MP2Configuration, amplitude_export_threshold, amplitude_nonperturbative, amplitude_warning, contact_tolerance, counting_tolerance, denominator_warning, denominator_zero (+9 more)

### Community 186 - "WinGeo.cpp"
Cohesion: 0.05
Nodes (6): Agave::OpenInputFile(), Basis::Basis(), Set::PrimitiveFingerprint(), SSQ::SSQ(), WinQM::SetPBC(), WinQM::WinQM()

### Community 188 - "GM"
Cohesion: 0.16
Nodes (12): GM, GM::Copy(), GM::Kind(), GM::LeftOrder(), GM::Order(), order_left, order_right, GM::Print() (+4 more)

### Community 189 - ".OneParticleMatrix"
Cohesion: 0.13
Nodes (3): Gradient::EvaluateADFTThreeCenterDerivative(), Species::EvaluateDipoleMatrices(), Species::FockFromCore()

### Community 190 - ".Multiply"
Cohesion: 0.12
Nodes (5): ResponseEigenvalue(), Bessel::Bessel(), Matrix::Matrix(), Symmetry::InerceMatrix(), System::FittingMatrix()

### Community 191 - "Symmetry.cpp"
Cohesion: 0.23
Nodes (4): Symmetry::HasI(), Symmetry::PointGroup(), mulliken, Symmetry::Symmetry()

### Community 194 - "SCF.cpp"
Cohesion: 0.04
Nodes (46): CopyTextFile(), SCF::ClearWorkingFockHistory(), SCF::Converged(), SCF::Cycle(), SCF::DensityError(), SCF::DensityHistory(), SCF::DensityTolerance(), SCF::DIISEnabled() (+38 more)

### Community 197 - "string"
Cohesion: 0.17
Nodes (22): AddPair(), AddSingles(), CrossSpecies(), DistinguishableChannel(), ExcitationText(), ExportAmplitude(), Flags(), FlattenShells() (+14 more)

### Community 199 - "DispersionD3"
Cohesion: 0.06
Nodes (21): DispersionD2, c6, DispersionD2::DispersionD2(), error, radius, s6, D3C6(), D3Count() (+13 more)

### Community 201 - "Becke"
Cohesion: 0.12
Nodes (9): Becke, derivative_partition_product, derivative_product_jacobian, derivative_radius, derivative_radius_jacobian, derivative_sum_jacobian, derivative_workspace_atoms, BeckeCutoff3() (+1 more)

### Community 203 - "Row"
Cohesion: 0.15
Nodes (13): Kind, Bool, Num, Pick, Row, def, help, key (+5 more)

### Community 204 - "SSQ.h"
Cohesion: 0.31
Nodes (4): SSQ::Run(), QM, SSQ, qm

### Community 205 - "Tab"
Cohesion: 0.13
Nodes (9): Tab, badge, check, density, distribution, log, pick, species (+1 more)

### Community 206 - "DHS"
Cohesion: 0.14
Nodes (12): DHS, direction, distance, distance_tolerance, engine, failure, guess, max_cycles (+4 more)

### Community 208 - "Alert"
Cohesion: 0.10
Nodes (12): TelemetryPanel::Alerts(), Alert, reason, state, tab, text, Color(), Sheet() (+4 more)

### Community 209 - "ConceptualSet"
Cohesion: 0.10
Nodes (17): ConceptualSet, A, delta_ok, e_minus, e_plus, energy, eps_homo, eps_lumo (+9 more)

### Community 210 - "Bessel.cpp"
Cohesion: 0.28
Nodes (4): Bessel, nztab, SKMSTab, Matrix

### Community 214 - "WinPlot::WinPlot"
Cohesion: 0.16
Nodes (6): WinPlot::CurrentField(), WinPlot::DescribeFields(), WinPlot::RefreshFields(), ItemKey(), Usable(), WinPlot::WinPlot()

### Community 215 - "WinGeo::RefreshPalette"
Cohesion: 0.09
Nodes (12): PeriodicCell(), PeriodicFamily(), PeriodicName(), PeriodicSymbol(), AtomDrawIcon(), WinGeo::AddAtomStart(), WinGeo::CancelSelection(), WinGeo::RefreshPalette() (+4 more)

### Community 216 - "RTADFT"
Cohesion: 0.05
Nodes (29): RTADFT::Setup(), RTADFT::Step(), QM, RTADFT, energy_tolerance, field_amplitude, field_coupling_energy, field_free_energy (+21 more)

### Community 217 - ".Prepare"
Cohesion: 0.18
Nodes (3): RTADFT::RTADFT(), AttosecondToAU(), WinRT::Setup()

### Community 218 - "XcPart"
Cohesion: 0.12
Nodes (16): XcPart, ec, ec_pair, ec_same_species, epc_energy, epc_species, ex, ex_species (+8 more)

### Community 219 - ".Prepared"
Cohesion: 0.17
Nodes (3): WinRT::Propagate(), WinRT::Step(), WinRT::Stop()

### Community 220 - "NoseHoover"
Cohesion: 0.12
Nodes (10): NoseHoover::Energy(), NoseHoover, dof, heat, kT, length, omega, Q (+2 more)

### Community 221 - "EnergyGradient"
Cohesion: 0.15
Nodes (10): EnergyGradient, dipole, energy, failure, gradient, gradient_complete, ok, polar (+2 more)

### Community 222 - "CycleChart"
Cohesion: 0.14
Nodes (11): CycleChart::Describe(), CycleChart, band, decades, has_reference, marks, reference, Series (+3 more)

### Community 223 - "FreqRun"
Cohesion: 0.13
Nodes (11): FreqRun, attempt, engine, failure, fixed, good, hs, retry (+3 more)

### Community 224 - "Model"
Cohesion: 0.13
Nodes (11): Agave, Atom, Model, agv, crs, drawmol, Model::Model(), mol (+3 more)

### Community 225 - "string"
Cohesion: 0.28
Nodes (8): CopyFile(), Exists(), Notable(), Quote(), Safe(), Split(), TeX(), WriteTeXReport()

### Community 226 - "GeometryFrame"
Cohesion: 0.17
Nodes (11): GeometryFrame, accepted, achieved, cycle, energy, opt_converged, reason, scan_point (+3 more)

### Community 227 - "RunArchive"
Cohesion: 0.18
Nodes (4): Belongs(), BlockCycle(), HasColumn(), Number()

### Community 228 - "Species"
Cohesion: 0.29
Nodes (7): Species, alpha, beta, passed, r, rho, value

### Community 230 - "GradPart"
Cohesion: 0.17
Nodes (12): GradPart, basis_derivative_values, g, grid_points, lc, le, lx, tcommon (+4 more)

### Community 231 - "GridResults"
Cohesion: 0.12
Nodes (12): AnalysisGrid, GridResults, angular, cancelled, l2, orbitals, radial, tang (+4 more)

### Community 233 - "TDOptions"
Cohesion: 0.20
Nodes (9): TDOptions, alpha_tol, max_iter, nstates, ortho_tol, progress, tda, tolerance (+1 more)

### Community 234 - ".LaunchRun"
Cohesion: 0.21
Nodes (5): WinSCF::Go(), WinSCF::ShutdownWorker(), WinSCF::Step(), WinSCF::Stop(), WinSCF::StopAndWait()

### Community 236 - "Series"
Cohesion: 0.29
Nodes (5): Series, name, style, tone, y

### Community 237 - "WinSCF.h"
Cohesion: 0.18
Nodes (9): Agave, QButtonGroup, QComboBox, QDialog, QDoubleSpinBox, QLabel, QM, QSpinBox (+1 more)

### Community 238 - "DenominatorRow"
Cohesion: 0.17
Nodes (11): DenominatorRow, amplitude_norm, count_below_ten_warning, count_below_warning, count_total, count_zero, maximum_amplitude, min_excitation (+3 more)

### Community 239 - "PairRow"
Cohesion: 0.17
Nodes (11): PairRow, channel, energy, model, occupied_a, occupied_b, sector, species_a (+3 more)

### Community 242 - "CFP.h"
Cohesion: 0.39
Nodes (7): Basis, Becke, Bessel, Harmonic, Matrix, Shell, Species

### Community 243 - "CFunctional.cpp"
Cohesion: 0.34
Nodes (3): CFunctional, name, DropEmptySpin()

### Community 244 - "Row"
Cohesion: 0.18
Nodes (11): Row, angular, conserved, heat, kinetic, momentum, potential, step (+3 more)

### Community 245 - "EquationImage"
Cohesion: 0.19
Nodes (5): EquationImage, mask, natural, tinted, tintedLight

### Community 246 - "WinFreq.cpp"
Cohesion: 0.15
Nodes (6): WinFreq::SaveImage(), SpectrumView, freq, fwhm, inten, public

### Community 247 - "WinPlot::BuildPlot"
Cohesion: 0.09
Nodes (10): SuggestView(), WinPlot::BuildPlot(), WinPlot::FieldKey(), WinPlot::HasSelectedField(), WinPlot::Iso(), WinPlot::PlotDifference(), WinPlot::Recipe(), WinPlot::RefreshIso() (+2 more)

### Community 248 - "WinADPT::ComputeConceptual"
Cohesion: 0.25
Nodes (5): HartreeToeV(), WinADPT::ComputeConceptual(), WinADPT::ComputeOrbital(), WinADPT::ComputePolarizability(), WinADPT::Refusal()

### Community 249 - "SpinRow"
Cohesion: 0.18
Nodes (11): SpinRow, contamination, model, ms, nalpha, nbeta, species, status (+3 more)

### Community 250 - "GuiCut.cpp"
Cohesion: 0.23
Nodes (3): CutCanvas::CutCanvas(), CutPanel::CutPanel(), QString

### Community 252 - "SectorRow"
Cohesion: 0.22
Nodes (8): SectorRow, computed, energy, excitations, model, present, sector, status

### Community 253 - "ChannelRow"
Cohesion: 0.25
Nodes (7): ChannelRow, channel, energy, excitations, model, sector, status

### Community 254 - ".Finish"
Cohesion: 0.17
Nodes (12): row, WinTDDFT::Compute(), WinTDDFT::Join(), WinTDDFT::Save(), WinTDDFT::Stop(), WinTDDFT::Sync(), Keep(), Lines() (+4 more)

### Community 256 - "TimerRow"
Cohesion: 0.33
Nodes (6): TimerRow, peak_bytes, sector, stage, threads, wall

### Community 258 - "WinProp.h"
Cohesion: 0.11
Nodes (11): Agave, QM, Agave, Curve, GuiSection, QLabel, QM, QPushButton (+3 more)

### Community 262 - "Energy"
Cohesion: 0.29
Nodes (7): Energy, cycle, opt, point, run, stage, values

### Community 263 - "MP2Algebra.h"
Cohesion: 0.50
Nodes (5): Distinguishable(), Integral(), SameSpinFullOrdered(), SameSpinUnique(), TransitionIndex()

### Community 264 - "WinSpecies::WinSpecies"
Cohesion: 0.10
Nodes (7): WinSpecies::SyncMultiplet(), MultipletName(), ParticleSpin, PrimaryBasisLibraryPath(), ReadBasisNames(), ReadPositronNames(), WinSpecies::WinSpecies()

### Community 266 - "TelemetrySnapshots.h"
Cohesion: 0.20
Nodes (9): AngularSnapshot, done, failing, failure, max_error, ok, stage, terms (+1 more)

### Community 267 - ".Apply"
Cohesion: 0.33
Nodes (6): changed, onStale, Cells::Refresh(), Same(), SetEditor(), Show()

### Community 268 - "Modal"
Cohesion: 0.12
Nodes (13): Modal, act, acted, delay, forced, limit, miss, seen (+5 more)

### Community 270 - "LehmannResult"
Cohesion: 0.05
Nodes (39): LehmannModel, core_energy, g, h, norb, s, LehmannPole, amplitude (+31 more)

### Community 272 - "ShellRef"
Cohesion: 0.40
Nodes (4): ShellRef, offset, r, shell

### Community 273 - "WinProp::WinProp"
Cohesion: 0.17
Nodes (4): WinProp::SyncSelectors(), FitTabs(), WinProp::AddAngular(), WinProp::WinProp()

### Community 276 - "InversionSolver"
Cohesion: 0.33
Nodes (6): InversionSolver, Cholesky, EVD, LU, QR, SVD

### Community 278 - ".tr"
Cohesion: 0.20
Nodes (3): WinAngular::EvaluationFinished(), WinAngular::LoadedCheckpoint(), WinAngular::WinAngular()

### Community 279 - "Saved"
Cohesion: 0.29
Nodes (5): SemiGuard, Saved, c, e, sp

### Community 281 - "Entry"
Cohesion: 0.29
Nodes (5): Entry, dimensions, fock, residual, weights

### Community 282 - "GuiCriteria.cpp"
Cohesion: 0.17
Nodes (5): Cells::Cells(), Cells::MarkUsed(), Defaults(), Every(), Thresholds()

### Community 283 - "FieldType"
Cohesion: 0.50
Nodes (4): FieldType, FIELD_GAUSSIAN, FIELD_KICK, FIELD_NONE

### Community 287 - "State"
Cohesion: 0.33
Nodes (6): State, d, ev, f, jumps, status

### Community 288 - "Grid"
Cohesion: 0.12
Nodes (14): Bar, parts, Cell(), WinAngular::Render(), Empty(), F6(), Fit(), FriendlyName() (+6 more)

### Community 291 - "CutCanvas"
Cohesion: 0.29
Nodes (5): CutCanvas::Area(), CutCanvas, contours, cursor, data

### Community 292 - "Step"
Cohesion: 0.17
Nodes (12): Step, dmu, energy, field, fockRms, herm, idem, imag (+4 more)

### Community 293 - "ResultBlock"
Cohesion: 0.29
Nodes (6): ResultBlock, name, opt_cycle, scan_point, scf_run, text

### Community 294 - "Key"
Cohesion: 0.33
Nodes (6): Key, def, key, label, note, options

### Community 296 - "TeXSection"
Cohesion: 0.29
Nodes (7): TeXSection, TEX_ANGULAR, TEX_CONDITIONS, TEX_OPT, TEX_PROPERTIES, TEX_SCF, TEX_TIMERS

### Community 299 - "ExcitedStates"
Cohesion: 0.14
Nodes (11): ExcitedStates, c, dipole, nbas, no, nv, revision, run (+3 more)

### Community 305 - "CutCanvas"
Cohesion: 0.17
Nodes (15): CutPanel, canvas, close, contours, cursor, percentiles, plane, position (+7 more)

### Community 306 - "Surface::BuildLocalPotential"
Cohesion: 0.38
Nodes (5): Surface::BuildLocalPotential(), ExternalPotentialAtPoint(), FittedCoulombPotentialOnGrid(), HasDensity(), Surface::Surface()

### Community 308 - ".LoadColourMap"
Cohesion: 0.21
Nodes (6): WinPlot::AdjustBox(), WinPlot::ResetEndpoints(), EyeIcon(), PaletteGradient(), PaletteIcon(), SwatchIcon()

### Community 311 - "Fixed"
Cohesion: 0.50
Nodes (4): Fixed, method, name, text

### Community 312 - "AutoViewRange"
Cohesion: 0.33
Nodes (6): AutoViewRange, high, low, negative, positive, valid

### Community 314 - "GuiSection.h"
Cohesion: 0.24
Nodes (4): GuiSection, body, col, head

### Community 315 - "GradientTermStatus"
Cohesion: 0.20
Nodes (7): GradientTermStatus, certified, evaluation, implemented, name, norm, required

### Community 316 - "Label"
Cohesion: 0.17
Nodes (5): Agave, Label, text, x, y

### Community 317 - "GradientShellRef"
Cohesion: 0.15
Nodes (9): GradientERI(), GradientFourBlock, v, GradientShellRef, atom, offset, r, shell (+1 more)

### Community 318 - ".ActiveSpinBlocks"
Cohesion: 0.09
Nodes (16): ADFT::ADFT(), ADFTClock, ADFTSeconds(), ADFT::EvaluateFittedCoulombEnergy(), ADFT::GlobalChargeCoefficients(), ADFT::PotentialAndEnergy(), EPCKindOf(), EPCPartner() (+8 more)

### Community 319 - "CutAtom"
Cohesion: 0.33
Nodes (5): CutAtom, name, off, u, v

### Community 322 - "FrozenOrbitalRow"
Cohesion: 0.40
Nodes (5): FrozenOrbitalRow, energy, index, species, spin

### Community 323 - ".CriteriaDialog"
Cohesion: 0.12
Nodes (4): WinSCF::ResetForNewGeometry(), WinSCF::Setup(), ValidateSCFSelection(), WinSCF::WinSCF()

### Community 326 - "QWidget"
Cohesion: 0.43
Nodes (4): At(), Describe(), Rows(), Show()

### Community 327 - "Mark"
Cohesion: 0.29
Nodes (3): Mark, label, x

### Community 330 - "LocalDescriptors"
Cohesion: 0.33
Nodes (6): LocalDescriptors, gradient, pauli, rho, tau, weizsaecker

### Community 342 - "PB45Identity"
Cohesion: 0.40
Nodes (5): FindPB45Identity(), PB45Identity, name, primitive_fingerprint, record_sha256

### Community 343 - "Option"
Cohesion: 0.33
Nodes (6): Option, help, key, name, ready, value

### Community 344 - ".Diagonalize"
Cohesion: 0.60
Nodes (3): LapackComplexImag(), LapackComplexReal(), MakeLapackComplex()

### Community 345 - "GuiPropagator.h"
Cohesion: 0.60
Nodes (3): Agave, QWidget, Tell

### Community 403 - "Kind"
Cohesion: 0.40
Nodes (5): Kind, Bend, Dihedral, LinearBend, Stretch

## Knowledge Gaps
- **2661 isolated node(s):** `lines`, `l`, `p`, `cycle`, `run` (+2656 more)
  These have ≤1 connection - possible missing edges or undocumented components. (Counts symbols only; 3918 node(s) total have ≤1 connection when file, concept and rationale nodes are included.)
- **148 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `SCF` connect `SCF` to `PropagatorLehmann.cpp`, `Gradient::EvaluateAnalytical`, `Gradient`, `vector`, `WinRT`, `ThermalOccupations`, `.CaptureGeometry`, `SCF::Step`, `.Run`, `Species`, `WinFreq::Compute`, `WinOPT`, `Panel`, `QM`, `.ReadState`, `RelaxedScan`, `OPT::Step`, `iostream`, `JobManager::Run`, `WinProp`, `ExcitedStates`, `JobManager::Load`, `Block`, `Matrix.h`, `ClusterResult`, `.ActiveSpinBlocks`, `NMR.cpp`, `SCF.cpp`, `.Run`, `WinAngular`, `.OnSnapshot`, `Observatory.cpp`, `RTADFT`, `QMEngine`, `WinProp.cpp`, `.RunInternal`, `.LaunchRun`, `WinADPT::ComputeConceptual`, `.Finish`?**
  _High betweenness centrality (0.095) - this node is a cross-community bridge._
- **Are the 57 inferred relationships involving `SCF` (e.g. with `.EvaluateLocalFunctionalExplicitGradient()` and `.Conceptual()`) actually correct?**
  _`SCF` has 57 INFERRED edges - model-reasoned connections that need verification._
- **What connects `lines`, `l`, `p` to the rest of the system?**
  _2661 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `SCF` be split into smaller, more focused modules?**
  _Cohesion score 0.011602209944751382 - nodes in this community are weakly interconnected._
- **Why does `Species` connect `Species` to `Matrix`, `vector`, `ThermalOccupations`, `.PrepareForSCF`, `SCF::Step`, `Species`, `.ReadState`, `Basis`, `iostream`, `JobManager::Run`, `.CoreMatrixDerivatives`, `ExcitedStates`, `Block`, `Matrix.h`, `.OneParticleMatrix`, `.ActiveSpinBlocks`, `.OneParticleMatrix`, `RTADFT`, `GridResults`, `.RunInternal`, `Surface::Compute`?**
  _High betweenness centrality (0.052) - this node is a cross-community bridge._
- **Are the 38 inferred relationships involving `System` (e.g. with `.EvaluateMinMaxDiagnostics()` and `.ParticleBindingEnergy()`) actually correct?**
  _`System` has 38 INFERRED edges - model-reasoned connections that need verification._
- **Should `WinPlot` be split into smaller, more focused modules?**
  _Cohesion score 0.016369513085184025 - nodes in this community are weakly interconnected._