# Graph Report - src  (2026-12-29)

## Corpus Check
- 276 files · ~322,170 words
- Verdict: corpus is large enough that graph structure adds value.
- Unclassified: 10 file(s) not represented in the graph (top: .pro 2, .xyz 2, (none) 1)

## Summary
- 7669 nodes · 16446 edges · 402 communities (242 shown, 160 thin omitted)
- Extraction: 85% EXTRACTED · 15% INFERRED · 0% AMBIGUOUS · INFERRED: 2508 edges (avg confidence: 0.85)
- Token cost: 0 input · 0 output

## Graph Freshness
- Built from commit: `9c318023`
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
- JobManager.cpp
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
- Checkpoint.cpp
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
- Compute
- Matrix.h
- map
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
- WinPlot::UpdateCut
- Matrix
- CycleChart
- LCGM
- ScanAxis
- Tag
- QMEngine
- WinGeo::RefreshPalette
- Evaluator.cpp
- GuiMD
- .paintEvent
- OptSnapshot
- RtResults
- SpinCSF.cpp
- Lex
- Surface
- Array
- ObservatoryHeader
- FitOnResize
- Agave
- QString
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
- WinAngular::Render
- WinPlot::WinPlot
- vector
- WinPlot.cpp
- Shell.cpp
- PlotLayer
- Set
- LCKDC
- AmplitudeRow
- CutData
- SCFSnapshot
- main.cpp
- SQEO
- PropagatorLehmann.cpp
- GuiInput.cpp
- TdResults
- KD
- vector
- Basis
- RunArchive
- EPCFunctional.cpp
- sstream
- Radial
- ElementCell
- InputModel
- .LoadColourMap
- MDSettings
- WinPlot::BuildPlot
- .PrepareForSCF
- IRC.cpp
- .Prepared
- string
- SurfaceFieldData
- WinFreq
- SE.cpp
- GuiPropagator.cpp
- PRFO
- Cells
- string
- RouteDefinition
- JobManager.cpp
- .ShiftValue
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
- .TransformMatrixBasis
- MD
- GM
- TeXSection
- Preview
- StaticOrbitalRow
- SCF.cpp
- EquationImage
- DispersionD3
- Becke
- Row
- SSQ.h
- Tab
- DHS
- Alert
- JobManager::Load
- Bessel.cpp
- build_batch.sh
- build_gui.sh
- CLAUDE.md
- Basis
- PeriodicFamilyId
- RTADFT
- .Run
- GuiMD.h
- WinOPT.cpp
- NoseHoover
- EnergyGradient
- WinElement
- WinAngular.h
- Series
- Set
- ResultTable
- Integrator
- Evaluator.h
- GridResults
- MP2Configuration
- TDOptions
- Primitive
- FitTabs
- IntegralMatrix
- DenominatorRow
- PairRow
- RunIRC
- CFunctional.cpp
- Row
- GeometryFrame
- WinFreq.cpp
- WinProp::WinProp
- .CoreMatrixDerivatives
- SpinRow
- .FieldKind
- XFunctional.cpp
- SectorRow
- ChannelRow
- .Finish
- TimerRow
- DecimalPoint
- GradientShellRef
- FrozenOrbitalRow
- Point
- Energy
- MP2Algebra.h
- GradientTermStatus
- Observatory.h
- WinOPT::Setup
- Gradient.h
- LehmannResult
- SQO.h
- Model
- NMR.h
- AllBasisScope
- QWidget
- LehmannState
- WinAngular::WinAngular
- WinProp.h
- IRCSettings
- GuiCriteria.cpp
- FieldType
- Mark
- Group
- Species
- LayerNameButton
- InputBuilder::InputBuilder
- Step
- Criteria.cpp
- AutoViewRange
- Key
- PB45Identity
- ExcitedStates
- Label
- CutCanvas
- DFT::~DFT
- Fixed
- impl
- ADFT::ADFT
- GuiSection.h
- .BuildTermStatus
- Integrator.h
- .ReadFile
- .Extrapolate
- ADPT::ADPT
- .CriteriaDialog
- Parameter.h
- QMEngine::QMEngine
- Entry
- Hessian::Hessian
- State
- LocalDescriptors
- OPT::OPT
- RelaxedScan::RelaxedScan
- .Snapshot
- SCFWorker::SCFWorker
- SSQ::SSQ
- TDDFT::TDDFT
- MulticomponentDIIS::LastStatus

## God Nodes (most connected - your core abstractions)
1. `SCF` - 453 edges
2. `WinPlot` - 256 edges
3. `Species` - 229 edges
4. `System` - 183 edges
5. `TelemetryPanel` - 146 edges
6. `OPT` - 120 edges
7. `Plotter` - 113 edges
8. `JobManager` - 106 edges
9. `WinGeo` - 105 edges
10. `WinSCF` - 88 edges

## Surprising Connections (you probably didn't know these)
- `Cells::Refresh()` --calls--> `onStale`  [INFERRED]
  GuiCriteria.cpp → GuiCriteria.h
- `Viewer::SetObservatoryTheme()` --calls--> `QColor`  [INFERRED]
  Viewer.cpp → WinPlot.h
- `WinGeo::Update()` --calls--> `layout`  [INFERRED]
  WinGeo.cpp → WinProp.h
- `main()` --calls--> `Fold`  [INFERRED]
  main.cpp → Species.h
- `WinSCF::OpenTheoryDialog()` --calls--> `accepted`  [INFERRED]
  WinSCF.cpp → RunArchive.h

## Import Cycles
- None detected.

## Communities (402 total, 160 thin omitted)

### Community 0 - "SCF"
Cohesion: 0.01
Nodes (125): SCF, active_mixing, adft_fit_pass, adft_minmax_pass, block_residual_pass, certification_mode, certified, checkpoint_timing_rows (+117 more)

### Community 1 - "WinPlot"
Cohesion: 0.02
Nodes (119): Agave, CutPanel, GuiSection, PlotFrame, bytes, label, surfaces, Plotter (+111 more)

### Community 2 - "Species"
Cohesion: 0.01
Nodes (100): SCF::NewOccupations(), Array, Basis, ComplexMatrix, Species::FockFromCore(), ECP, Species, auxis (+92 more)

### Community 3 - "OPT"
Cohesion: 0.03
Nodes (51): OPT::Converged(), OPT::LastReason(), OPT::Move(), OPT::Stopped(), OPT, armijo, constraints, current_max_force (+43 more)

### Community 4 - "GuiDriver.cpp"
Cohesion: 0.10
Nodes (26): Agave, Capture(), Clean(), Find(), FindItem(), FindTab(), GuiDriver::DumpUI(), GuiDriver::Run() (+18 more)

### Community 5 - "Parameter.h"
Cohesion: 0.19
Nodes (6): GAPP::NumberOfHoles(), GAPP::NumberOfParticles(), GAPP, GAPP::GAPP(), method, sys

### Community 6 - "Gradient"
Cohesion: 0.08
Nodes (14): Gradient::BuildTermStatus(), Gradient::EvaluateAnalytical(), Gradient::IsComplete(), Gradient::NuclearRepulsion(), Gradient::Refused(), Gradient, complete, gi (+6 more)

### Community 7 - "JobManager.cpp"
Cohesion: 0.10
Nodes (11): QM, QM, System, Matrix, MulticomponentDIIS, QM, Species, System (+3 more)

### Community 8 - "Symmetry"
Cohesion: 0.07
Nodes (30): Basis, Symmetry::HasI(), Symmetry::PointGroup(), LOLOI, Matrix, Structure, Symmetry, distanceMatrix (+22 more)

### Community 9 - "WinSCF"
Cohesion: 0.03
Nodes (46): Agave, WinSCF::FlushView(), WinSCF::LoadedCheckpoint(), WinSCF::ResetForNewGeometry(), WinSCF::SaveResults(), WinSCF::Setup(), QButtonGroup, QComboBox (+38 more)

### Community 11 - "Structure"
Cohesion: 0.10
Nodes (4): Structure, atom, Symmetry::GASE(), AngstromToBohr()

### Community 12 - "WinRT"
Cohesion: 0.04
Nodes (44): Agave, WinRT::KickEdited(), WinRT::Missing(), WinRT::SaveField(), WinRT::SaveTrace(), WinRT::Setup(), WinRT::Signature(), WinRT::SyncField() (+36 more)

### Community 13 - "ThermalOccupations"
Cohesion: 0.07
Nodes (20): SCF::Guess(), SCF::MerminEnsembleName(), SCF::MerminTemperature(), Species, ThermalOccupations, chemical_potential, Ensemble, CANON_FD (+12 more)

### Community 14 - "WinQM"
Cohesion: 0.06
Nodes (35): Agave, GuiMD, QM, System, WinADPT, WinAngular, WinFreq, WinOPT (+27 more)

### Community 15 - "Curve"
Cohesion: 0.05
Nodes (33): Curve, antialiased, brush, Curve::Curve(), Curve::HighlightPoint(), Curve::minimumSizeHint(), Curve::paintEvent(), pen (+25 more)

### Community 16 - "ComplexMatrix"
Cohesion: 0.10
Nodes (9): ComplexMatrix, dim_col, dim_row, ivalues, rvalues, LapackComplexImag(), LapackComplexReal(), MakeLapackComplex() (+1 more)

### Community 19 - "SCF::Step"
Cohesion: 0.06
Nodes (7): SCF::AufbauWarning(), SCF::ConfigureDIIS(), SCF::Retry(), SCF::SeekConvergence(), SCF::SmearNow(), SCF::Step(), SCF::CheckStability()

### Community 20 - "WinOPT"
Cohesion: 0.07
Nodes (18): WinOPT::SaveResults(), WinOPT::SetGraphical(), WinOPT::Setup(), WinOPT::Start(), WinOPT::Stop(), WinOPT, agv, busy (+10 more)

### Community 21 - "Species"
Cohesion: 0.04
Nodes (21): SCF::BuildFock(), AddCoulombBlock(), AddExchangeBlock(), BlockMaxAbs(), Species::EnsureSchwarzBounds(), Species::EvaluateDipoleMatrices(), Species::EvaluateFittingCoefficients(), Species::NewMOs() (+13 more)

### Community 22 - "System"
Cohesion: 0.02
Nodes (43): Basis, Integrator, Matrix, Species, Structure, Symmetry, System, active_epc_functional (+35 more)

### Community 23 - "ADFT"
Cohesion: 0.04
Nodes (53): ADFT, ec, ec_pair, ec_same_species, epc_available, epc_energy, epc_functional_name, epc_species (+45 more)

### Community 24 - "Viewer.cpp"
Cohesion: 0.05
Nodes (23): width, Arrow(), AtomVisible(), Viewer::ChangeTags(), Viewer::DrawLegend(), Viewer::DrawMoments(), Viewer::DrawStrings(), Viewer::FitToScene() (+15 more)

### Community 25 - "MulticomponentDIIS"
Cohesion: 0.06
Nodes (16): MulticomponentDIIS::Enabled(), MulticomponentDIIS::HistorySize(), MulticomponentDIIS::LastConditionProxy(), MulticomponentDIIS::LastMaxCoefficient(), MulticomponentDIIS::Reset(), MulticomponentDIIS, coefficient_limit_, current_cycle_ (+8 more)

### Community 26 - "PBC"
Cohesion: 0.06
Nodes (25): ComplexMatrix, PBC, A1, A2, A3, B1, B2, B3 (+17 more)

### Community 27 - "QM"
Cohesion: 0.04
Nodes (48): ADFT, ADPT, QM::PrepareForRT(), QM::PrepareForTDDFT(), MPPT, OPT, PBC, QM (+40 more)

### Community 28 - "Lebedev.cpp"
Cohesion: 0.13
Nodes (34): gen_oh(), ld0006(), ld0014(), ld0026(), ld0038(), ld0050(), ld0074(), ld0086() (+26 more)

### Community 29 - "fstream"
Cohesion: 0.07
Nodes (22): Hessian::Compute(), Hessian, asymmetry, dalpha, dipole_derivatives, dmu, e0, engine (+14 more)

### Community 30 - "WinGeo"
Cohesion: 0.04
Nodes (37): Agave, QAction, QCheckBox, QComboBox, QHideEvent, QLabel, QLineEdit, QToolButton (+29 more)

### Community 32 - "Reflow"
Cohesion: 0.06
Nodes (13): Create(), Reflow::Break(), Reflow::minimumSize(), Reflow::~Reflow(), Reflow::sizeHint(), GuiReflow::Rewrap(), Reflow, ends (+5 more)

### Community 33 - "Basis"
Cohesion: 0.11
Nodes (9): Basis, mol, nco, nuclear_basis_hash, proton_template_hash, set, spherical_primary, Set (+1 more)

### Community 34 - "JobManager"
Cohesion: 0.02
Nodes (86): JobManager, adpt_orbitals, adpt_polar, adpt_requested, adpt_spin, adpt_type, angular_degeneracy_tol, angular_grid_tol (+78 more)

### Community 35 - "RelaxedScan"
Cohesion: 0.07
Nodes (10): RelaxedScan::Save(), RelaxedScan::Step(), RelaxedScan::Total(), RelaxedScan, axes, next_point, opt_settings, qm (+2 more)

### Community 37 - "WinTDDFT"
Cohesion: 0.05
Nodes (42): Agave, WinTDDFT::Join(), WinTDDFT::Save(), WinTDDFT::Stop(), GuiSection, QCheckBox, QComboBox, QLabel (+34 more)

### Community 38 - "TelemetryPanel"
Cohesion: 0.02
Nodes (80): TelemetryPanel::ResetMethods(), TelemetryPanel, adftBounds, adftCard, adftRun, angPage, angRows, angRunning (+72 more)

### Community 39 - "FrameChrome.cpp"
Cohesion: 0.12
Nodes (6): Agave::Agave(), EdgesAt(), Filter, win, Install(), QMainWindow

### Community 40 - "JobManager::Run"
Cohesion: 0.05
Nodes (13): JobManager::Run(), OPT::Theory(), RTADFT::RTADFT(), SCF::FinalMatrixDiagnosticsPass(), SCF::MaximumBlockResidualRMS(), SCF::MaximumElementCommutator(), SCF::MerminEnabled(), SCF::ParticleError() (+5 more)

### Community 41 - "Shell"
Cohesion: 0.09
Nodes (15): Shell, cartesian_to_spherical, d, input_d, is_normalized, l, ll, n (+7 more)

### Community 42 - "WinProp"
Cohesion: 0.04
Nodes (36): WinProp::CancelMP2(), WinProp::DefaultOrbitals(), WinProp::MP2Finished(), WinProp::RunMP2(), WinProp::SyncMP2FromModel(), WinProp::UpdateEquation(), WinProp, agv (+28 more)

### Community 44 - "Checkpoint.cpp"
Cohesion: 0.09
Nodes (25): Agave::ReadFile(), BasisLibraryPath(), BasisRecord, atomic_number, name, shell, type, Checkpoint (+17 more)

### Community 45 - "Grid.cpp"
Cohesion: 0.14
Nodes (7): Grid, dstep, Grid::Grid(), npoint, revision, vertex, Structure

### Community 46 - "CFP"
Cohesion: 0.06
Nodes (26): CFP, basis, becke, bessel, CFP::CFP(), cfpr, cfpw, current_potential (+18 more)

### Community 48 - "Atom"
Cohesion: 0.11
Nodes (21): Atom, angle, Atom::Atom(), atomic_number, bond, dihedral, Atom::Distance(), Atom::GetColor() (+13 more)

### Community 49 - "SumKDC"
Cohesion: 0.08
Nodes (9): SumKDC::Beautify(), SumKDC::ShiftDown(), SumKDC::Simplify(), KDC, SumKDC, index, kdc, tag (+1 more)

### Community 50 - "SumSQC"
Cohesion: 0.09
Nodes (11): KDC, LCKDC, LCSumKDC, SQC, SQEO, SumKDC, SumSQC, index (+3 more)

### Community 51 - "SurfaceFieldKind"
Cohesion: 0.05
Nodes (38): SurfaceFieldKind, FIELD_ALPHA_DENSITY, FIELD_ALPHA_RESPONSE_DENSITY, FIELD_BETA_DENSITY, FIELD_BETA_RESPONSE_DENSITY, FIELD_CONTACT, FIELD_COULOMB_POTENTIAL, FIELD_DIFFERENCE_DENSITY (+30 more)

### Community 52 - "Surface"
Cohesion: 0.06
Nodes (27): Surface::IsSignedField(), Surface, cmap, color, color_field, color_field_name, field, grid (+19 more)

### Community 53 - "Block"
Cohesion: 0.09
Nodes (26): Block, c0, n, pair_, sp, spins, w, Dot() (+18 more)

### Community 54 - "Canvas"
Cohesion: 0.04
Nodes (40): Arrow, add, alpha, from, to, Canvas, agv, all (+32 more)

### Community 55 - "WinSpecies"
Cohesion: 0.04
Nodes (32): WinSpecies::CommitBasisText(), WinSpecies::Default(), WinSpecies::ShowBasis(), WinSpecies::SyncFromSystem(), WinSpecies::SyncMultiplet(), MultipletName(), ParticleSpin, PrimaryBasisLibraryPath() (+24 more)

### Community 56 - "SQO"
Cohesion: 0.15
Nodes (5): GM::GetSum(), SQO::SetAsMPV(), SQO, sumsqc, weight

### Community 57 - "Plotter"
Cohesion: 0.04
Nodes (46): main(), MoleculeBox(), Agave, Plotter::Clear(), Plotter::ClearFieldCache(), Plotter::CurrentPlotStyle(), Plotter::CurrentPlotType(), Plotter::DrawPlaneFrames() (+38 more)

### Community 58 - "Vector"
Cohesion: 0.18
Nodes (5): Matrix, Vector, x, y, z

### Community 59 - "Compute"
Cohesion: 0.16
Nodes (15): PropagatorPlan, proton_orbitals, routes, states, WritePropagatorRoutes(), PoleShift(), PropagatorPartial, PropagatorStage (+7 more)

### Community 60 - "Matrix.h"
Cohesion: 0.05
Nodes (31): ADPT, alchemical, converged, electric_field, geometrical, keep_fukui, orbital_occupation, perturbation_label (+23 more)

### Community 61 - "map"
Cohesion: 0.04
Nodes (47): Acc, peak, peak_index, q, r, rr, ClusterOptions, enabled (+39 more)

### Community 62 - "Internals"
Cohesion: 0.14
Nodes (24): Angle(), Cross(), Dot(), Eigen(), GMatrix(), Internals, error, Internals::Internals() (+16 more)

### Community 63 - "NMR.cpp"
Cohesion: 0.07
Nodes (43): Base(), Density(), Deriv(), Dot(), Exchange(), Fn, NMRData, dia (+35 more)

### Community 64 - "MDAnalysis"
Cohesion: 0.07
Nodes (24): MDAnalysis, conserved, element, first_step, frames, histogram, kinetic, MDAnalysis::MDAnalysis() (+16 more)

### Community 65 - "SCFWorker"
Cohesion: 0.07
Nodes (15): SCFWorker::WaitUntilIdle(), QM, SCFWorker, cancelled_through, pause_requested, public, qm, run_mutex (+7 more)

### Community 66 - ".Run"
Cohesion: 0.10
Nodes (23): TDDFT::Refusal(), Davidson(), Dot(), Eigen(), Expand(), Label(), Response, b (+15 more)

### Community 68 - "CoordPlot"
Cohesion: 0.09
Nodes (16): CoordCanvas, grid, Point, e, x, y, points, two (+8 more)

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
Cohesion: 0.05
Nodes (32): WinAngular, agv, cancelButton, cancelRequested, convergence, deformation, density, distance (+24 more)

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
Nodes (29): ApplyTheme(), Badge(), Caption(), Card(), TelemetryPanel::RedrawConvergence(), TelemetryPanel::ShowScf(), CycleChart::CycleChart(), ErrorLine() (+21 more)

### Community 78 - "Propagator.cpp"
Cohesion: 0.15
Nodes (28): BuildPropagatorPlan(), Canonical(), Contains(), Expand(), Find(), HalfText(), MultipletList(), ParsePropagatorInput() (+20 more)

### Community 79 - "Integrator.cpp"
Cohesion: 0.33
Nodes (3): GammaCoulomb(), Integrator, Integrator::Integrator()

### Community 80 - "Plot"
Cohesion: 0.11
Nodes (12): Plot, cursor, log, marks, message, series, x, xmax (+4 more)

### Community 81 - "PLCGM"
Cohesion: 0.14
Nodes (7): GM, LCGM, LCSQC, LCSumKDC, PLCGM, kind, lcgm

### Community 82 - "RunData"
Cohesion: 0.06
Nodes (32): RunData, algebra_ok, amplitudes, amplitudes_truncated, audit, calculation_id, certified, channels (+24 more)

### Community 83 - "Equation.cpp"
Cohesion: 0.25
Nodes (10): Block(), Caption(), Find(), Header(), Image(), Info(), Row, key (+2 more)

### Community 84 - "LCSumKDC"
Cohesion: 0.14
Nodes (5): LCSumKDC, sumkdc, weight, SQC, SumKDC

### Community 85 - "WinPlot::UpdateCut"
Cohesion: 0.12
Nodes (11): WinPlot::AdjustBox(), WinPlot::DescribePlane(), WinPlot::FillFrameAtoms(), WinPlot::FitBox(), WinPlot::FrameChanged(), WinPlot::LoadedCheckpoint(), WinPlot::ResetEndpoints(), WinPlot::ShowPlane() (+3 more)

### Community 86 - "Matrix"
Cohesion: 0.06
Nodes (21): InverseCholesky(), InverseEVD(), InverseLU(), InverseQR(), InverseSVD(), InversionSolver, Cholesky, EVD (+13 more)

### Community 87 - "CycleChart"
Cohesion: 0.05
Nodes (30): Agave, CycleChart::Describe(), InputBuilder::SyncFromModel(), CycleChart, band, decades, has_reference, marks (+22 more)

### Community 88 - "LCGM"
Cohesion: 0.13
Nodes (6): GM, LCGM, gm, weight, LCSumKDC, SQC

### Community 89 - "ScanAxis"
Cohesion: 0.12
Nodes (16): GeometryConstraints, axes, targets, tolerance, Kind, Angle, Dihedral, Distance (+8 more)

### Community 90 - "Tag"
Cohesion: 0.16
Nodes (6): Tag, label, number_of_excitations, order, Tag::Tag(), type

### Community 91 - "QMEngine"
Cohesion: 0.09
Nodes (11): QMEngine::LastSCFCycles(), QMEngine::Natom(), Engine, terms, want_dipole, want_polar, QMEngine, input_residual (+3 more)

### Community 92 - "WinGeo::RefreshPalette"
Cohesion: 0.09
Nodes (17): PeriodicCell(), PeriodicFamily(), PeriodicName(), PeriodicSymbol(), SelectedQuantumHydrogens(), AgaveBasisLibraryPath(), AtomDrawIcon(), WinGeo::AddAtomStart() (+9 more)

### Community 93 - "Evaluator.cpp"
Cohesion: 0.17
Nodes (15): GetBasis(), GetBasisDerivatives(), GetChargeDensity(), GetChargeDensityDerivatives(), GetDensityLike(), GetDensityLikeDerivatives(), GetFukui(), GetFukuiDerivatives() (+7 more)

### Community 94 - "GuiMD"
Cohesion: 0.06
Nodes (28): GuiMD::Finished(), GuiMD, agv, atoms, bandState, bandWhy, base, blocked (+20 more)

### Community 96 - "OptSnapshot"
Cohesion: 0.06
Nodes (29): AngularSnapshot, done, failing, failure, max_error, ok, stage, terms (+21 more)

### Community 97 - "RtResults"
Cohesion: 0.07
Nodes (28): RtChart, Series, color, name, x, y, xName, RtResults (+20 more)

### Community 98 - "SpinCSF.cpp"
Cohesion: 0.12
Nodes (21): Expansion, SpinCSF::Apply(), SpinCSF::Build(), SpinCSF::Determinants(), SpinCSF::HasMultiplet(), SpinCSF::MaxAsymmetry(), SpinCSF::MultipletFromName(), SpinCSF::MultipletName() (+13 more)

### Community 99 - "Lex"
Cohesion: 0.17
Nodes (18): B(), Find(), Fold(), InputKeywords(), IsNumber(), Lex(), Put(), Reader (+10 more)

### Community 100 - "Surface"
Cohesion: 0.07
Nodes (9): Surface::FieldData(), Surface::FieldKind(), Surface::FinalizeField(), ExternalPotentialAtPoint(), Filled(), FittedCoulombPotentialOnGrid(), HasDensity(), Surface::Surface() (+1 more)

### Community 101 - "Array"
Cohesion: 0.16
Nodes (15): Array, Array::Add(), Array::Copy(), dim, Array::Fill(), Array::Scale(), Array::SetValue(), Array::SetZero() (+7 more)

### Community 102 - "ObservatoryHeader"
Cohesion: 0.11
Nodes (15): ObservatoryHeader::RefreshIdle(), ObservatoryHeader, agv, cycle, last, method, model, public (+7 more)

### Community 103 - "FitOnResize"
Cohesion: 0.33
Nodes (3): FitOnResize, fit, TableFit

### Community 104 - "Agave"
Cohesion: 0.07
Nodes (20): Agave, input_file, program_name, qm, status, sys, QM, System (+12 more)

### Community 106 - "FockKet"
Cohesion: 0.10
Nodes (24): Choose(), FockColumn(), FockExpansion(), FockKet, alpha, beta, determinants, ket (+16 more)

### Community 107 - "StaticReport"
Cohesion: 0.14
Nodes (13): StaticObservable, error, name, status, tol, unit, value, StaticReport (+5 more)

### Community 109 - "DeltaSCFRow"
Cohesion: 0.12
Nodes (16): DeltaSCFRow, converged, cycles, e_final, e_initial, m_final, m_initial, mp2 (+8 more)

### Community 111 - "MP2Snapshot"
Cohesion: 0.10
Nodes (21): MP2Snapshot, audit_pass, below_warning, cancelled, certified, completed, correlation, done (+13 more)

### Community 112 - "Harmonic.cpp"
Cohesion: 0.24
Nodes (7): Harmonic, ctostm, ptostm, stoctm, DoubleFactorial(), Factorial(), Noverk()

### Community 113 - "main"
Cohesion: 0.10
Nodes (21): Viewer, alpha, delta, delta_origin, mu, origin, public, td (+13 more)

### Community 114 - "Vibrations"
Cohesion: 0.10
Nodes (15): q_dummy(), Vibrations, depol_p, depol_u, failure, frequency, intensity, mass (+7 more)

### Community 116 - "LOLOI"
Cohesion: 0.20
Nodes (3): LOI, LOLOI, loi

### Community 117 - "WinAngular::Render"
Cohesion: 0.13
Nodes (13): Bar, parts, Cell(), WinAngular::Render(), Empty(), F6(), Fit(), FriendlyName() (+5 more)

### Community 118 - "WinPlot::WinPlot"
Cohesion: 0.16
Nodes (6): WinPlot::CurrentField(), WinPlot::DescribeFields(), WinPlot::RefreshFields(), ItemKey(), Usable(), WinPlot::WinPlot()

### Community 119 - "vector"
Cohesion: 0.13
Nodes (14): MP2Diagnostics, audit_pass, below_warning, certified, completed, correlation, energy, max_amplitude (+6 more)

### Community 120 - "WinPlot.cpp"
Cohesion: 0.09
Nodes (33): ColourSpeciesForField(), WinPlot::AskImage(), WinPlot::ChooseCut(), WinPlot::DensityChannel(), WinPlot::DescribeLayers(), WinPlot::DescribeResponse(), WinPlot::HasPhaseLegend(), WinPlot::Iso() (+25 more)

### Community 121 - "Shell.cpp"
Cohesion: 0.17
Nodes (3): Shell::EvaluateRadius(), Shell::PrintOut(), Shell::Radius()

### Community 122 - "PlotLayer"
Cohesion: 0.08
Nodes (23): WinPlot::CutLayer(), PlotLayer, autoscale, channel, cmap, color, field, initial (+15 more)

### Community 123 - "Set"
Cohesion: 0.11
Nodes (8): Set, basname, elname, is_neighbor, ll, nco, shell, ul

### Community 124 - "LCKDC"
Cohesion: 0.22
Nodes (4): KDC, LCKDC, kdc, weight

### Community 125 - "AmplitudeRow"
Cohesion: 0.11
Nodes (18): AmplitudeRow, amplitude, channel, contribution, denominator, flags, integral, model (+10 more)

### Community 126 - "CutData"
Cohesion: 0.08
Nodes (22): CutAtom, name, off, u, v, CutData, atoms, colour (+14 more)

### Community 127 - "SCFSnapshot"
Cohesion: 0.04
Nodes (45): SCFSnapshot, Block, dp, name, block_residual, species, blocks, converged (+37 more)

### Community 128 - "main.cpp"
Cohesion: 0.04
Nodes (21): Agave::OpenInputFile(), Model, Viewer, WinGeo, WinPlot, WinQM, Agave, FileActions() (+13 more)

### Community 129 - "SQEO"
Cohesion: 0.20
Nodes (6): SQEO, id, set, SQEO::SQEO(), tqp, type

### Community 130 - "PropagatorLehmann.cpp"
Cohesion: 0.08
Nodes (44): Act(), AOShellsCoverBasis(), BuildSector(), CanonicalOrthogonalization(), Dot(), Key, LehmannModel, core_energy (+36 more)

### Community 131 - "GuiInput.cpp"
Cohesion: 0.17
Nodes (28): ApplyOpt(), Check(), Current(), CurrentText(), Dir(), EditBlock(), First(), HasPropagator() (+20 more)

### Community 132 - "TdResults"
Cohesion: 0.10
Nodes (17): TdResults, axis, chart, checks, gamma, ionization, it, list (+9 more)

### Community 133 - "KD"
Cohesion: 0.24
Nodes (4): KD, a, b, KD::KD()

### Community 134 - "vector"
Cohesion: 0.06
Nodes (24): QM, System, Vector, Structure, QM, QM, Basis, QM (+16 more)

### Community 135 - "Basis"
Cohesion: 0.10
Nodes (9): Basis::Basis(), Basis, Integrator, Matrix, PII, PII::PII(), sys, Species (+1 more)

### Community 136 - "RunArchive"
Cohesion: 0.12
Nodes (13): Blob(), RunArchive, blocks, initial_state, model, opt_cycle, optimizing, recording (+5 more)

### Community 137 - "EPCFunctional.cpp"
Cohesion: 0.12
Nodes (15): BNEps(), BNEpsDensity(), BNTerms, g, gg, h, n, ng (+7 more)

### Community 138 - "sstream"
Cohesion: 0.18
Nodes (7): Time::Human(), Time::Milliseconds(), Time::Minutes(), Time::Seconds(), Time::Start(), Time, ref_time

### Community 139 - "Radial"
Cohesion: 0.16
Nodes (11): Matrix, Radial, adrian, lmax, nangp, nradp, r, step (+3 more)

### Community 140 - "ElementCell"
Cohesion: 0.14
Nodes (7): ElementCell, badge, dim, marked, move, supported, z

### Community 141 - "InputModel"
Cohesion: 0.08
Nodes (22): InputModel, basis, gas, geometry_format, geometry_path, grid, grid_block, has_geometry (+14 more)

### Community 142 - ".LoadColourMap"
Cohesion: 0.33
Nodes (4): EyeIcon(), PaletteGradient(), PaletteIcon(), SwatchIcon()

### Community 143 - "MDSettings"
Cohesion: 0.06
Nodes (28): JobManager::JobManager(), MDSettings, a1, a2, chain, dispersion, drift_fail, drift_min_ps (+20 more)

### Community 144 - "WinPlot::BuildPlot"
Cohesion: 0.15
Nodes (7): SuggestView(), WinPlot::BuildPlot(), WinPlot::FieldKey(), WinPlot::HasSelectedField(), WinPlot::PlotDifference(), WinPlot::Recipe(), WinPlot::SetupPlot()

### Community 146 - ".PrepareForSCF"
Cohesion: 0.13
Nodes (8): System::QuantumHydrogenOwners(), ExistingFile(), FindAuxiliaryLibrary(), SiblingFile(), System::System(), WinSpecies::ApplyHydrogenSelection(), WinSpecies::ClearHydrogenSelection(), WinSpecies::SelectAllHydrogens()

### Community 147 - "IRC.cpp"
Cohesion: 0.37
Nodes (15): Apply(), Block(), Complement(), cosine(), dot(), Down(), Internal(), LevenbergStep() (+7 more)

### Community 148 - ".Prepared"
Cohesion: 0.19
Nodes (3): WinRT::Propagate(), WinRT::Step(), WinRT::Stop()

### Community 149 - "string"
Cohesion: 0.18
Nodes (9): CopyFile(), Exists(), Notable(), Number(), Quote(), Safe(), Split(), TeX() (+1 more)

### Community 150 - "SurfaceFieldData"
Cohesion: 0.10
Nodes (18): Basis, Grid, Matrix, SurfaceFieldData, error, evaluation_seconds, grid_revision, gx (+10 more)

### Community 152 - "WinFreq"
Cohesion: 0.08
Nodes (19): Agave, QM, WinFreq, agv, fixBox, forceBox, fwhmBox, omegaBox (+11 more)

### Community 153 - "SE.cpp"
Cohesion: 0.10
Nodes (12): LCPLCGM::Clear(), LCPLCGM::Print(), LCPLCGM, plcgm, weight, PLCGM, SE::BuildPLCGMs(), LCPLCGM (+4 more)

### Community 154 - "GuiPropagator.cpp"
Cohesion: 0.07
Nodes (30): Agave, Create(), Finished(), FoldOf(), Go(), Page, panel, Panel (+22 more)

### Community 155 - "PRFO"
Cohesion: 0.19
Nodes (9): OPT::Setup(), PRFO, direction, follow, followed_eigenvalue, negative, SymmetricEigen(), UpdateMSP() (+1 more)

### Community 156 - "Cells"
Cohesion: 0.08
Nodes (16): Agave, Cells, agv, changed, items, locked, onStale, panel (+8 more)

### Community 157 - "string"
Cohesion: 0.33
Nodes (13): AddPair(), AddSingles(), CrossSpecies(), DistinguishableChannel(), ExcitationText(), ExportAmplitude(), Flags(), MakeSpace() (+5 more)

### Community 158 - "RouteDefinition"
Cohesion: 0.09
Nodes (19): RouteDefinition, enabled, equivalent_route, final_nalpha, final_nbeta, final_two_s, id, initial_state (+11 more)

### Community 159 - "JobManager.cpp"
Cohesion: 0.35
Nodes (5): SpinNumberMap(), SpinWordMap(), TypeNumberMap(), TypeWordMap(), UpperAscii()

### Community 160 - ".ShiftValue"
Cohesion: 0.15
Nodes (4): ResponseEigenvalue(), Array::Array(), Matrix::Matrix(), Symmetry::InerceMatrix()

### Community 164 - "iostream"
Cohesion: 0.12
Nodes (5): ADFTClock, Integrator, Matrix, Clock, Array

### Community 165 - "ModelHessian.cpp"
Cohesion: 0.23
Nodes (10): Distance(), HessianModel, Baker, Fischer, Lindh, Unity, ModelForceConstants(), ModelHessian() (+2 more)

### Community 166 - "AuditRow"
Cohesion: 0.33
Nodes (6): AuditRow, count_mismatch, counting_error, pass, sector, sector_sum_error

### Community 168 - "MPPT.cpp"
Cohesion: 0.07
Nodes (16): MPPT::CancellationRequested(), MPPT::Enabled(), MPPT::LastDiagnostics(), MPPT::LastEnergy(), MPPT::LastRoute(), MPPT::LastRunCertified(), MPPT::LastRunCompleted(), MPPT::LastStatus() (+8 more)

### Community 169 - "System.cpp"
Cohesion: 0.07
Nodes (22): System::AuxiliaryBasisName(), System::AuxiliaryLibraryPath(), System::CertifyGSolver(), System::Energy(), System::FixedProtonOnH(), System::GhostHydrogenCount(), System::GMatrixSolverName(), System::GThreshold() (+14 more)

### Community 170 - "Cells::Item"
Cohesion: 0.13
Nodes (11): Cells::Item, all, check, def, edit, error, key, mark (+3 more)

### Community 171 - "Keyword"
Cohesion: 0.09
Nodes (23): IsOn(), Keyword, aliases, allowed, default_value, dependency, group, help (+15 more)

### Community 173 - "GuiMD.cpp"
Cohesion: 0.12
Nodes (8): Card(), GuiMD::Launch(), GuiMD::Read(), GuiMD::Refresh(), GuiMD::Running(), GuiMD::GuiMD(), Label(), State()

### Community 174 - "WinADPT"
Cohesion: 0.07
Nodes (27): HartreeToeV(), Agave, WinADPT::ComputeConceptual(), WinADPT::ComputeOrbital(), WinADPT::ComputePolarizability(), WinADPT::Refusal(), QM, WinADPT (+19 more)

### Community 175 - ".Natom"
Cohesion: 0.20
Nodes (5): WinGeo::ChangeCoordinates(), WinGeo::ChangeUnits(), WinGeo::DeleteAtom(), WinGeo::ExportBatchInput(), WinGeo::GeometryChanged()

### Community 176 - "BohrToAngstrom"
Cohesion: 0.18
Nodes (6): BohrToAngstrom(), DegreeToRadian(), RadianToDegree(), WinGeo::FixSelection(), WinGeo::RefreshAxes(), WinGeo::ScanSelection()

### Community 178 - "Field"
Cohesion: 0.14
Nodes (6): AllBasisScope, saved, Field, g, scopes, species

### Community 179 - "Repolish"
Cohesion: 0.12
Nodes (10): StateText(), TelemetryPanel::Clear(), TelemetryPanel::OnOptReset(), FillStability(), QPushButton, Repolish(), CritRow, badge (+2 more)

### Community 186 - "MD"
Cohesion: 0.08
Nodes (21): MD::Kinetic(), MD::RemoveMomenta(), MD::Temperature(), MD, bath, coupling, dof, engine (+13 more)

### Community 188 - "GM"
Cohesion: 0.15
Nodes (12): GM, GM::Copy(), GM::Kind(), GM::LeftOrder(), GM::Order(), order_left, order_right, GM::Print() (+4 more)

### Community 189 - "TeXSection"
Cohesion: 0.22
Nodes (9): Belongs(), HasColumn(), TeXSection, TEX_ANGULAR, TEX_CONDITIONS, TEX_OPT, TEX_PROPERTIES, TEX_SCF (+1 more)

### Community 190 - "Preview"
Cohesion: 0.19
Nodes (7): ApplyMany(), CheckSemantics(), CheckSyntax(), Parse(), Preview(), SetRoutes(), Warnings()

### Community 191 - "StaticOrbitalRow"
Cohesion: 0.14
Nodes (14): StaticOrbitalRow, bad, base, beyond, block, energy, error, first (+6 more)

### Community 194 - "SCF.cpp"
Cohesion: 0.04
Nodes (43): CopyTextFile(), SCF::ClearWorkingFockHistory(), SCF::Converged(), SCF::Cycle(), SCF::DensityError(), SCF::DensityHistory(), SCF::DensityTolerance(), SCF::DIISEnabled() (+35 more)

### Community 197 - "EquationImage"
Cohesion: 0.21
Nodes (5): EquationImage, mask, natural, tinted, tintedLight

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

### Community 209 - "JobManager::Load"
Cohesion: 0.09
Nodes (4): ResponseHeader(), JobManager::Load(), WinSCF::ApplyMermin(), WinSCF::OpenTheoryDialog()

### Community 210 - "Bessel.cpp"
Cohesion: 0.38
Nodes (4): Bessel, nztab, SKMSTab, Matrix

### Community 215 - "PeriodicFamilyId"
Cohesion: 0.17
Nodes (12): PeriodicFamilyId, PF_ACTINIDE, PF_ALKALI, PF_ALKALINE, PF_COUNT, PF_HALOGEN, PF_LANTHANIDE, PF_METALLOID (+4 more)

### Community 216 - "RTADFT"
Cohesion: 0.05
Nodes (25): RTADFT::Setup(), RTADFT::Step(), RTADFT, energy_tolerance, field_amplitude, field_coupling_energy, field_free_energy, field_type (+17 more)

### Community 217 - ".Run"
Cohesion: 0.18
Nodes (6): Counts(), Csv, DeltaSCF, ProtonSpecies(), ReadCsv(), to_string_p()

### Community 218 - "GuiMD.h"
Cohesion: 0.11
Nodes (20): Agave, CycleChart, Drift, def, edit, key, limit, state (+12 more)

### Community 219 - "WinOPT.cpp"
Cohesion: 0.13
Nodes (11): Gradient, Internals, QM, Spin, System, Agave, Plotter, SelectedAtoms() (+3 more)

### Community 220 - "NoseHoover"
Cohesion: 0.12
Nodes (10): NoseHoover::Energy(), NoseHoover, dof, heat, kT, length, omega, Q (+2 more)

### Community 221 - "EnergyGradient"
Cohesion: 0.15
Nodes (10): EnergyGradient, dipole, energy, failure, gradient, gradient_complete, ok, polar (+2 more)

### Community 222 - "WinElement"
Cohesion: 0.17
Nodes (7): QToolButton, WinElement, element, public, selected_element, WinElement::WinElement(), QGridLayout

### Community 223 - "WinAngular.h"
Cohesion: 0.17
Nodes (10): Agave, QComboBox, QDoubleSpinBox, QLabel, QM, QProgressBar, QPushButton, QTimer (+2 more)

### Community 224 - "Series"
Cohesion: 0.29
Nodes (5): Series, name, style, tone, y

### Community 226 - "ResultTable"
Cohesion: 0.15
Nodes (11): QM, ResultBlock, name, opt_cycle, scan_point, scf_run, text, ResultTable (+3 more)

### Community 228 - "Integrator"
Cohesion: 0.36
Nodes (7): Basis, Becke, Bessel, Harmonic, Matrix, Shell, Species

### Community 230 - "Evaluator.h"
Cohesion: 0.24
Nodes (7): Basis, Matrix, Set, Species, Spin, System, Radial::Radial()

### Community 231 - "GridResults"
Cohesion: 0.13
Nodes (12): AnalysisGrid, GridResults, angular, cancelled, l2, orbitals, radial, tang (+4 more)

### Community 232 - "MP2Configuration"
Cohesion: 0.08
Nodes (30): AuditSectorSums(), BuildSpinDiagnostics(), DetermineFrozenCore(), FinalizeDiagnostics(), FrozenCoreForZ(), GapProxy(), MP2Configuration, amplitude_export_threshold (+22 more)

### Community 233 - "TDOptions"
Cohesion: 0.20
Nodes (9): TDOptions, alpha_tol, max_iter, nstates, ortho_tol, progress, tda, tolerance (+1 more)

### Community 234 - "Primitive"
Cohesion: 0.25
Nodes (8): Primitive, atom, axis, Kind, Bend, Dihedral, LinearBend, Stretch

### Community 237 - "IntegralMatrix"
Cohesion: 0.09
Nodes (23): FlattenShells(), IntegralBlock, v, IntegralMatrix(), SemiCanonicalize(), SemiGuard, Saved, c (+15 more)

### Community 238 - "DenominatorRow"
Cohesion: 0.17
Nodes (11): DenominatorRow, amplitude_norm, count_below_ten_warning, count_below_warning, count_total, count_zero, maximum_amplitude, min_excitation (+3 more)

### Community 239 - "PairRow"
Cohesion: 0.17
Nodes (11): PairRow, channel, energy, model, occupied_a, occupied_b, sector, species_a (+3 more)

### Community 242 - "RunIRC"
Cohesion: 0.20
Nodes (6): Path, engine, error, h, sm, RunIRC()

### Community 243 - "CFunctional.cpp"
Cohesion: 0.34
Nodes (3): CFunctional, name, DropEmptySpin()

### Community 244 - "Row"
Cohesion: 0.18
Nodes (11): Row, angular, conserved, heat, kinetic, momentum, potential, step (+3 more)

### Community 245 - "GeometryFrame"
Cohesion: 0.17
Nodes (11): GeometryFrame, accepted, achieved, cycle, energy, opt_converged, reason, scan_point (+3 more)

### Community 246 - "WinFreq.cpp"
Cohesion: 0.12
Nodes (7): WinFreq::Compute(), WinFreq::SaveImage(), SpectrumView, freq, fwhm, inten, public

### Community 249 - "SpinRow"
Cohesion: 0.18
Nodes (11): SpinRow, contamination, model, ms, nalpha, nbeta, species, status (+3 more)

### Community 250 - ".FieldKind"
Cohesion: 0.12
Nodes (8): GetBasisBatch(), Surface::BuildFukui(), Surface::BuildInducedDensity(), Surface::BuildLocalPotential(), Surface::BuildPairField(), Surface::CacheKey(), Surface::Compute(), Surface::IsNonNegativeField()

### Community 252 - "SectorRow"
Cohesion: 0.22
Nodes (8): SectorRow, computed, energy, excitations, model, present, sector, status

### Community 253 - "ChannelRow"
Cohesion: 0.25
Nodes (7): ChannelRow, channel, energy, excitations, model, sector, status

### Community 254 - ".Finish"
Cohesion: 0.16
Nodes (9): row, WinTDDFT::Compute(), WinTDDFT::Sync(), Keep(), Lines(), Number(), On(), Text() (+1 more)

### Community 256 - "TimerRow"
Cohesion: 0.33
Nodes (6): TimerRow, peak_bytes, sector, stage, threads, wall

### Community 258 - "GradientShellRef"
Cohesion: 0.14
Nodes (9): GradientERI(), GradientFourBlock, v, GradientShellRef, atom, offset, r, shell (+1 more)

### Community 260 - "FrozenOrbitalRow"
Cohesion: 0.40
Nodes (5): FrozenOrbitalRow, energy, index, species, spin

### Community 261 - "Point"
Cohesion: 0.25
Nodes (8): Point, cycles, e, g, maxg, q, rmsg, s

### Community 262 - "Energy"
Cohesion: 0.29
Nodes (7): Energy, cycle, opt, point, run, stage, values

### Community 263 - "MP2Algebra.h"
Cohesion: 0.50
Nodes (5): Distinguishable(), Integral(), SameSpinFullOrdered(), SameSpinUnique(), TransitionIndex()

### Community 264 - "GradientTermStatus"
Cohesion: 0.20
Nodes (7): GradientTermStatus, certified, evaluation, implemented, name, norm, required

### Community 266 - "Observatory.h"
Cohesion: 0.07
Nodes (17): Cells, CoordPlot, SciField::Commit(), QComboBox, QDoubleSpinBox, QGridLayout, QPlainTextEdit, QSpinBox (+9 more)

### Community 268 - "Gradient.h"
Cohesion: 0.43
Nodes (6): Integrator, Matrix, QM, Species, System, Vector

### Community 270 - "LehmannResult"
Cohesion: 0.05
Nodes (40): LehmannPole, amplitude, contravariant, covariant, final_state, omega, strength, LehmannResult (+32 more)

### Community 271 - "SQO.h"
Cohesion: 0.33
Nodes (5): LCSumKDC, SQC, SQEO, SumSQC, Tag

### Community 272 - "Model"
Cohesion: 0.13
Nodes (11): Agave, Atom, Model, agv, crs, drawmol, Model::Model(), mol (+3 more)

### Community 273 - "NMR.h"
Cohesion: 0.36
Nodes (6): NMRNucleus, r, z, QM, Shell, System

### Community 276 - "QWidget"
Cohesion: 0.43
Nodes (4): At(), Describe(), Rows(), Show()

### Community 277 - "LehmannState"
Cohesion: 0.17
Nodes (12): LehmannState, eigenvalue, energy, nalpha, nbeta, rayleigh, residual, root (+4 more)

### Community 278 - "WinAngular::WinAngular"
Cohesion: 0.20
Nodes (4): section, WinAngular::EvaluationFinished(), WinAngular::LoadedCheckpoint(), WinAngular::WinAngular()

### Community 279 - "WinProp.h"
Cohesion: 0.18
Nodes (9): Agave, Curve, GuiSection, QLabel, QM, QPushButton, QSpinBox, QTableWidget (+1 more)

### Community 281 - "IRCSettings"
Cohesion: 0.17
Nodes (10): IRCSettings, direction, hessian_step, mass_weighted, max_steps, requested, step, tolerance (+2 more)

### Community 282 - "GuiCriteria.cpp"
Cohesion: 0.14
Nodes (8): Cells::Cells(), Cells::Refresh(), Defaults(), Every(), Same(), SetEditor(), Show(), Thresholds()

### Community 283 - "FieldType"
Cohesion: 0.50
Nodes (4): FieldType, FIELD_GAUSSIAN, FIELD_KICK, FIELD_NONE

### Community 285 - "Mark"
Cohesion: 0.29
Nodes (3): Mark, label, x

### Community 287 - "Group"
Cohesion: 0.29
Nodes (7): Group, Acceleration, Certification, Convergence, GMatrix, Limits, Method

### Community 288 - "Species"
Cohesion: 0.29
Nodes (7): Species, alpha, beta, passed, r, rho, value

### Community 292 - "Step"
Cohesion: 0.17
Nodes (12): Step, dmu, energy, field, fockRms, herm, idem, imag (+4 more)

### Community 293 - "Criteria.cpp"
Cohesion: 0.14
Nodes (13): Criterion, adft_only, key, name, CriterionApplies(), CritState, CRIT_CERTIFIED, CRIT_INFO (+5 more)

### Community 294 - "AutoViewRange"
Cohesion: 0.33
Nodes (6): AutoViewRange, high, low, negative, positive, valid

### Community 296 - "Key"
Cohesion: 0.33
Nodes (6): Key, def, key, label, note, options

### Community 298 - "PB45Identity"
Cohesion: 0.40
Nodes (5): FindPB45Identity(), PB45Identity, name, primitive_fingerprint, record_sha256

### Community 299 - "ExcitedStates"
Cohesion: 0.17
Nodes (11): ExcitedStates, c, dipole, nbas, no, nv, revision, run (+3 more)

### Community 304 - "Label"
Cohesion: 0.33
Nodes (4): Label, text, x, y

### Community 305 - "CutCanvas"
Cohesion: 0.09
Nodes (23): CutCanvas::Area(), CutCanvas, contours, cursor, CutCanvas::CutCanvas(), data, CutPanel, canvas (+15 more)

### Community 311 - "Fixed"
Cohesion: 0.50
Nodes (4): Fixed, method, name, text

### Community 312 - "impl"
Cohesion: 0.50
Nodes (3): impl, cancel_requested, last

### Community 314 - "GuiSection.h"
Cohesion: 0.16
Nodes (6): GuiSection, body, col, head, Agave, QM

### Community 324 - "Parameter.h"
Cohesion: 0.12
Nodes (13): Matrix, PII, QM, Spin, System, Bessel::Bessel(), Array, System (+5 more)

### Community 326 - "Entry"
Cohesion: 0.29
Nodes (5): Entry, dimensions, fock, residual, weights

### Community 328 - "State"
Cohesion: 0.33
Nodes (6): State, d, ev, f, jumps, status

### Community 330 - "LocalDescriptors"
Cohesion: 0.33
Nodes (6): LocalDescriptors, gradient, pauli, rho, tau, weizsaecker

## Knowledge Gaps
- **2571 isolated node(s):** `Num`, `Bool`, `Pick`, `method`, `tab` (+2566 more)
  These have ≤1 connection - possible missing edges or undocumented components. (Counts symbols only; 3866 node(s) total have ≤1 connection when file, concept and rationale nodes are included.)
- **160 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `SCF` connect `SCF` to `main.cpp`, `Species`, `Gradient`, `JobManager.cpp`, `vector`, `WinSCF`, `WinRT`, `ThermalOccupations`, `SCF::Step`, `Species`, `GuiPropagator.cpp`, `RelaxedScan`, `OPT::Step`, `iostream`, `JobManager::Run`, `MPPT.cpp`, `WinProp`, `Checkpoint.cpp`, `WinADPT`, `Block`, `Plotter`, `Compute`, `Matrix.h`, `map`, `NMR.cpp`, `SCFWorker`, `SCF.cpp`, `.Run`, `Observatory.cpp`, `JobManager::Load`, `Matrix`, `RTADFT`, `.Run`, `QMEngine`, `MP2Configuration`, `QString`, `WinFreq.cpp`, `.Finish`?**
  _High betweenness centrality (0.101) - this node is a cross-community bridge._
- **Are the 56 inferred relationships involving `SCF` (e.g. with `.Conceptual()` and `.ExactExchangeSpecies()`) actually correct?**
  _`SCF` has 56 INFERRED edges - model-reasoned connections that need verification._
- **What connects `Num`, `Bool`, `Pick` to the rest of the system?**
  _2571 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `SCF` be split into smaller, more focused modules?**
  _Cohesion score 0.008968253968253969 - nodes in this community are weakly interconnected._
- **Why does `TelemetryPanel` connect `TelemetryPanel` to `OptSnapshot`, `ObservatoryHeader`, `Observatory.h`, `Observatory.cpp`, `GuiMD.cpp`, `Alert`, `Repolish`, `CycleChart`, `Cells`?**
  _High betweenness centrality (0.055) - this node is a cross-community bridge._
- **Are the 2 inferred relationships involving `WinPlot` (e.g. with `main()` and `MoleculeBox()`) actually correct?**
  _`WinPlot` has 2 INFERRED edges - model-reasoned connections that need verification._
- **Should `WinPlot` be split into smaller, more focused modules?**
  _Cohesion score 0.016082309459594445 - nodes in this community are weakly interconnected._