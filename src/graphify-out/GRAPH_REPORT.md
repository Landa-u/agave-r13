# Graph Report - src  (2026-12-31)

## Corpus Check
- 276 files · ~325,399 words
- Verdict: corpus is large enough that graph structure adds value.
- Unclassified: 10 file(s) not represented in the graph (top: .pro 2, .xyz 2, (none) 1)

## Summary
- 7886 nodes · 17022 edges · 401 communities (253 shown, 148 thin omitted)
- Extraction: 85% EXTRACTED · 15% INFERRED · 0% AMBIGUOUS · INFERRED: 2557 edges (avg confidence: 0.85)
- Token cost: 0 input · 0 output

## Graph Freshness
- Built from commit: `69e88526`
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
- Observatory::Install
- WinTDDFT
- TelemetryPanel
- FrameChrome.cpp
- .InputText
- Shell
- WinProp
- .ReadState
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
- ObservatoryHeader
- Matrix.h
- WinFreq.h
- Internals
- NMR.cpp
- MDAnalysis
- SCFWorker
- .Run
- CoordCanvas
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
- .Report
- Matrix
- Observatory.h
- LCGM
- ScanAxis
- Tag
- EnergyGradient
- .OneParticleMatrix
- Evaluator.cpp
- GuiMD
- main.cpp
- OptSnapshot
- RtResults
- SpinCSF.cpp
- Lex
- PlotLayer
- Array
- PropagatorFock.cpp
- FitOnResize
- Agave
- Set
- Compute
- StaticReport
- vector
- MD.cpp
- MP2Snapshot
- Harmonic.cpp
- main
- Vibrations
- LOI
- LOLOI
- LehmannResult
- WinSpecies.cpp
- vector
- WinPlot.cpp
- Create
- CritState
- Viewer.h
- Surface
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
- Parameter.h
- CutPanel
- EPCFunctional.cpp
- sstream
- Radial
- ElementCell
- InputModel
- LCKDC
- MDSettings
- OPT.h
- .PrepareForSCF
- IRC.cpp
- .PrepareForSCF
- RunArchive
- SurfaceFieldData
- WinFreq
- SE.cpp
- Panel
- GuiCriteria.h
- Cells
- .ReadState
- RouteDefinition
- JobManager.cpp
- WinElement
- iostream
- ModelHessian.cpp
- AuditRow
- MPPT.cpp
- Engine
- Cells::Item
- Keyword
- GuiMD.cpp
- WinADPT
- .Natom
- BohrToAngstrom
- Field
- Snapshot
- MP2Configuration
- Agave.cpp
- GM
- Matrix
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
- Theme.cpp
- WinProp::Evaluate
- Bessel
- build_batch.sh
- build_gui.sh
- CLAUDE.md
- WinProp.h
- WinGeo::RefreshPalette
- RTADFT
- ClusterResult
- IRCSettings
- .Prepared
- NoseHoover
- Model.cpp
- WinADPT::WinADPT
- FreqRun
- Model
- string
- GeometryFrame
- TDOptions
- QWidget
- QMEngine
- GridResults
- Vector
- .Extrapolate
- RunIRC
- CoordPlot
- AutoViewRange
- DenominatorRow
- PairRow
- Evaluator.h
- CFunctional.cpp
- Row
- EquationImage
- WinFreq.cpp
- WinPlot::UpdateCut
- WinADPT::ComputeConceptual
- SpinRow
- GuiPropagator.h
- XFunctional.cpp
- SectorRow
- ChannelRow
- .Finish
- TimerRow
- DecimalPoint
- Series
- Gradient::EvaluateAnalytical
- GuiMD.h
- Energy
- MP2Algebra.h
- WinSpecies::WinSpecies
- TelemetrySnapshots.h
- Every
- Modal
- LehmannResult
- Mark
- OPT::Step
- Cells::Refresh
- .CaptureGeometry
- FitTabs
- InversionSolver
- WinFreq::Compute
- .tr
- Point
- Species
- GuiCriteria.cpp
- FieldType
- Entry
- ADFT.h
- Grid
- ResultBlock
- JobManager::Run
- Step
- .OneParticleMatrix
- Key
- TeXSection
- .CoreMatrixDerivatives
- Kind
- State
- CutCanvas
- Set
- .Diagonalize
- .LoadColourMap
- .Snapshot
- Agave
- GuiSection.h
- GradientTermStatus
- font
- GradientShellRef
- ADFT
- FrozenOrbitalRow
- MulticomponentDIIS::LastStatus
- EsTranslator
- DFT::~DFT
- Go
- LocalDescriptors
- Option
- Page
- Kind
- NumberItem
- GuiMD::Finished
- System.cpp

## God Nodes (most connected - your core abstractions)
1. `SCF` - 465 edges
2. `WinPlot` - 256 edges
3. `Species` - 229 edges
4. `System` - 184 edges
5. `TelemetryPanel` - 146 edges
6. `OPT` - 120 edges
7. `Plotter` - 113 edges
8. `JobManager` - 109 edges
9. `WinGeo` - 105 edges
10. `WinProp` - 100 edges

## Surprising Connections (you probably didn't know these)
- `WinGeo::Update()` --calls--> `layout`  [INFERRED]
  WinGeo.cpp → WinProp.h
- `Viewer::SetObservatoryTheme()` --calls--> `QColor`  [INFERRED]
  Viewer.cpp → WinPlot.h
- `WinSCF::OpenTheoryDialog()` --calls--> `accepted`  [INFERRED]
  WinSCF.cpp → RunArchive.h
- `main()` --calls--> `PaletteRGB()`  [INFERRED]
  main.cpp → Plotter.cpp
- `PaletteGradient()` --calls--> `PaletteRGB()`  [INFERRED]
  WinPlot.cpp → Plotter.cpp

## Import Cycles
- None detected.

## Communities (401 total, 148 thin omitted)

### Community 0 - "SCF"
Cohesion: 0.01
Nodes (131): SCF, active_mixing, adft_fit_pass, adft_minmax_pass, block_residual_pass, certification_mode, certified, checkpoint_timing_rows (+123 more)

### Community 1 - "WinPlot"
Cohesion: 0.02
Nodes (119): Agave, CutPanel, GuiSection, PlotFrame, bytes, label, surfaces, Plotter (+111 more)

### Community 2 - "Species"
Cohesion: 0.01
Nodes (96): Array, Basis, ComplexMatrix, ECP, Species, auxis, basis, basisname (+88 more)

### Community 3 - "OPT"
Cohesion: 0.03
Nodes (51): OPT::Converged(), OPT::LastReason(), OPT::Move(), OPT::Stopped(), OPT, armijo, constraints, current_max_force (+43 more)

### Community 4 - "GuiDriver.cpp"
Cohesion: 0.25
Nodes (12): Capture(), Clean(), Find(), FindItem(), FindTab(), GuiDriver::DumpUI(), GuiDriver::Run(), OpenCheckpoint() (+4 more)

### Community 5 - "Parameter.h"
Cohesion: 0.06
Nodes (33): Counts(), Csv, DeltaSCF, DeltaSCFRow, converged, cycles, e_final, e_initial (+25 more)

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
Cohesion: 0.03
Nodes (52): Agave, WinSCF::FlushView(), WinSCF::Go(), WinSCF::LoadedCheckpoint(), WinSCF::ResetForNewGeometry(), WinSCF::Setup(), WinSCF::ShutdownWorker(), WinSCF::Step() (+44 more)

### Community 11 - "Structure"
Cohesion: 0.10
Nodes (4): Structure, atom, Symmetry::GASE(), AngstromToBohr()

### Community 12 - "WinRT"
Cohesion: 0.04
Nodes (42): Agave, WinRT::KickEdited(), WinRT::Missing(), WinRT::SaveField(), WinRT::Signature(), WinRT::SyncField(), QM, RtResults (+34 more)

### Community 13 - "ThermalOccupations"
Cohesion: 0.05
Nodes (24): SCF::FinalMatrixDiagnosticsPass(), SCF::Guess(), SCF::MerminEnabled(), SCF::MerminEnsembleName(), SCF::MerminTemperature(), SCF::ParticleError(), Species, ThermalOccupations (+16 more)

### Community 14 - "WinQM"
Cohesion: 0.06
Nodes (36): Agave, GuiMD, QM, QTabWidget, System, WinADPT, WinAngular, WinFreq (+28 more)

### Community 15 - "Curve"
Cohesion: 0.06
Nodes (30): Curve, antialiased, brush, Curve::Curve(), Curve::HighlightPoint(), Curve::minimumSizeHint(), Curve::paintEvent(), pen (+22 more)

### Community 16 - "ComplexMatrix"
Cohesion: 0.11
Nodes (6): ComplexMatrix, dim_col, dim_row, ivalues, rvalues, Matrix

### Community 19 - "SCF::Step"
Cohesion: 0.06
Nodes (8): SCF::AufbauWarning(), SCF::ConfigureDIIS(), SCF::HalfFilledWarning(), SCF::Retry(), SCF::SeekConvergence(), SCF::SmearNow(), SCF::Step(), SCF::CheckStability()

### Community 20 - "WinOPT"
Cohesion: 0.06
Nodes (20): Agave, WinOPT::SaveResults(), WinOPT::SetGraphical(), WinOPT::Setup(), WinOPT::Start(), WinOPT::Stop(), QM, WinOPT (+12 more)

### Community 21 - "Species"
Cohesion: 0.04
Nodes (31): ADFT::EvaluateFittedCoulombEnergy(), ADFT::GlobalChargeCoefficients(), Gradient::EvaluateADFTAuxiliaryMetricDerivative(), Gradient::EvaluateHFFourCenterDerivative(), SCF::BuildFock(), SCF::NewOccupations(), SCF::WriteEnergyTermTimingReport(), AddCoulombBlock() (+23 more)

### Community 22 - "System"
Cohesion: 0.02
Nodes (43): Basis, Integrator, Matrix, Species, Structure, Symmetry, System, active_epc_functional (+35 more)

### Community 23 - "ADFT"
Cohesion: 0.04
Nodes (38): ADFT, ec, ec_pair, ec_same_species, epc_available, epc_energy, epc_functional_name, epc_species (+30 more)

### Community 24 - "Viewer.cpp"
Cohesion: 0.07
Nodes (13): Arrow(), Viewer::DrawLegend(), Viewer::DrawMoments(), Viewer::keyPressEvent(), Viewer::mouseMoveEvent(), Viewer::mousePressEvent(), Viewer::mouseReleaseEvent(), Viewer::PickAtom() (+5 more)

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
Nodes (37): Agave, QAction, QCheckBox, QComboBox, QLabel, QLineEdit, QShowEvent, QToolButton (+29 more)

### Community 32 - "Reflow"
Cohesion: 0.08
Nodes (9): Reflow::Break(), Reflow::minimumSize(), Reflow::~Reflow(), Reflow::sizeHint(), GuiReflow::Rewrap(), Reflow, ends, items (+1 more)

### Community 33 - "Basis"
Cohesion: 0.06
Nodes (17): AgavePackagedBasisPath(), AgavePositronBasisPath(), Basis, mol, nco, nuclear_basis_hash, proton_template_hash, set (+9 more)

### Community 34 - "JobManager"
Cohesion: 0.02
Nodes (84): JobManager, adpt_orbitals, adpt_polar, adpt_requested, adpt_spin, adpt_type, angular_degeneracy_tol, angular_grid_tol (+76 more)

### Community 35 - "RelaxedScan"
Cohesion: 0.07
Nodes (10): RelaxedScan::Save(), RelaxedScan::Step(), RelaxedScan::Total(), RelaxedScan, axes, next_point, opt_settings, qm (+2 more)

### Community 36 - "Observatory::Install"
Cohesion: 0.11
Nodes (20): ApplyTheme(), Badge(), Caption(), Card(), CycleChart::CycleChart(), ErrorLine(), Head(), InputBuilder::InputBuilder() (+12 more)

### Community 37 - "WinTDDFT"
Cohesion: 0.05
Nodes (41): Agave, WinTDDFT::Join(), WinTDDFT::Save(), WinTDDFT::Stop(), GuiSection, QCheckBox, QComboBox, QLabel (+33 more)

### Community 38 - "TelemetryPanel"
Cohesion: 0.02
Nodes (81): TelemetryPanel::ResetMethods(), TelemetryPanel::ShowScf(), TelemetryPanel, adftBounds, adftCard, adftRun, angPage, angRows (+73 more)

### Community 39 - "FrameChrome.cpp"
Cohesion: 0.13
Nodes (6): Agave::Agave(), EdgesAt(), Filter, win, Install(), QMainWindow

### Community 41 - "Shell"
Cohesion: 0.07
Nodes (17): Shell::EvaluateRadius(), Shell::PrintOut(), Shell::Radius(), Shell, cartesian_to_spherical, input_d, is_normalized, l (+9 more)

### Community 42 - "WinProp"
Cohesion: 0.03
Nodes (52): WinProp::CancelMP2(), WinProp::DefaultOrbitals(), WinProp::KeepBinding(), WinProp::StopEvaluate(), WinProp::SyncMP2FromModel(), WinProp::UpdateEquation(), WinProp, agv (+44 more)

### Community 44 - ".ReadState"
Cohesion: 0.07
Nodes (5): BasisLibraryPath(), ReadExcited(), ResponseHeader(), JobManager::Load(), WinSCF::OpenTheoryDialog()

### Community 45 - "Grid.cpp"
Cohesion: 0.13
Nodes (7): Grid, dstep, Grid::Grid(), npoint, revision, vertex, Structure

### Community 46 - "CFP"
Cohesion: 0.06
Nodes (32): Basis, Becke, Bessel, CFP, basis, becke, bessel, cfpr (+24 more)

### Community 48 - "Atom"
Cohesion: 0.13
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
Cohesion: 0.05
Nodes (28): Surface::FieldData(), Surface::IsSignedField(), Surface, cmap, color, color_field, color_field_name, field (+20 more)

### Community 53 - "Block"
Cohesion: 0.09
Nodes (26): Block, c0, n, pair_, sp, spins, w, Dot() (+18 more)

### Community 54 - "Canvas"
Cohesion: 0.04
Nodes (40): Arrow, add, alpha, from, to, Canvas, agv, all (+32 more)

### Community 55 - "WinSpecies"
Cohesion: 0.05
Nodes (27): WinSpecies::ApplyHydrogenSelection(), WinSpecies::ClearHydrogenSelection(), WinSpecies::RefreshHydrogenCenters(), WinSpecies::SelectAllHydrogens(), WinSpecies::ShowBasis(), WinSpecies::SyncFromSystem(), QCheckBox, QComboBox (+19 more)

### Community 56 - "SQO"
Cohesion: 0.14
Nodes (5): GM::GetSum(), SQO::SetAsMPV(), SQO, sumsqc, weight

### Community 57 - "Plotter"
Cohesion: 0.04
Nodes (43): Agave, Plotter::Clear(), Plotter::ClearFieldCache(), Plotter::CurrentPlotStyle(), Plotter::CurrentPlotType(), Plotter::DrawPlaneFrames(), Plotter::FieldCacheBytes(), Plotter::FramedPlanes() (+35 more)

### Community 58 - "Vector"
Cohesion: 0.18
Nodes (5): Matrix, Vector, x, y, z

### Community 59 - "ObservatoryHeader"
Cohesion: 0.10
Nodes (18): ObservatoryHeader, agv, cycle, last, method, model, public, running (+10 more)

### Community 60 - "Matrix.h"
Cohesion: 0.05
Nodes (36): ADPT, alchemical, converged, electric_field, geometrical, keep_fukui, orbital_occupation, perturbation_label (+28 more)

### Community 61 - "WinFreq.h"
Cohesion: 0.40
Nodes (3): Agave, FreqRun, QM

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
Nodes (11): SCFWorker::WaitUntilIdle(), QM, SCFSnapshotPtr, SCFWorker, cancelled_through, pause_requested, public, qm (+3 more)

### Community 66 - ".Run"
Cohesion: 0.13
Nodes (19): T, Davidson(), Dot(), Eigen(), Expand(), Response, b, delta (+11 more)

### Community 68 - "CoordCanvas"
Cohesion: 0.11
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
Nodes (43): Agave, WinAngular::Cancel(), QComboBox, QDoubleSpinBox, QLabel, QM, QProgressBar, QPushButton (+35 more)

### Community 74 - "DFT"
Cohesion: 0.06
Nodes (29): CFunctional, DFT::InitializeStorage(), DFT, becke, cfunctional, grid_config, GridConfig, angular (+21 more)

### Community 75 - "ECP.cpp"
Cohesion: 0.13
Nodes (8): ECP, angint, bastab, ECP::ECP(), rint, slaa, slab, Species

### Community 76 - "LCSQC"
Cohesion: 0.18
Nodes (12): LCSQC, LCSQC::AddLCSQC(), LCSQC::AddSQC(), LCSQC::Clear(), LCSQC::Copy(), LCSQC::Delete(), LCSQC::MultiplyLCSQC(), LCSQC::Print() (+4 more)

### Community 77 - "Observatory.cpp"
Cohesion: 0.08
Nodes (18): StateText(), GuiMD::Read(), CycleChart::Describe(), ObservatoryHeader::RefreshIdle(), TelemetryPanel::Alerts(), TelemetryPanel::Clear(), TelemetryPanel::OnOptReset(), TelemetryPanel::RedrawConvergence() (+10 more)

### Community 78 - "Propagator.cpp"
Cohesion: 0.15
Nodes (28): BuildPropagatorPlan(), Canonical(), Contains(), Expand(), Find(), HalfText(), MultipletList(), ParsePropagatorInput() (+20 more)

### Community 79 - "Integrator.cpp"
Cohesion: 0.27
Nodes (4): GammaCoulomb(), Integrator, Integrator::Integrator(), work

### Community 80 - "Plot"
Cohesion: 0.11
Nodes (12): Plot, cursor, log, marks, message, series, x, xmax (+4 more)

### Community 81 - "PLCGM"
Cohesion: 0.14
Nodes (7): GM, LCGM, LCSQC, LCSumKDC, PLCGM, kind, lcgm

### Community 82 - "RunData"
Cohesion: 0.06
Nodes (35): impl, cancel_requested, last, RunData, algebra_ok, amplitudes, amplitudes_truncated, audit (+27 more)

### Community 83 - "Equation.cpp"
Cohesion: 0.28
Nodes (10): Block(), Caption(), Find(), Header(), Image(), Info(), Row, key (+2 more)

### Community 84 - "LCSumKDC"
Cohesion: 0.14
Nodes (5): LCSumKDC, sumkdc, weight, SQC, SumKDC

### Community 85 - ".Report"
Cohesion: 0.13
Nodes (11): WinPlot::AdjustBox(), WinPlot::DescribePlane(), WinPlot::FillFrameAtoms(), WinPlot::FitBox(), WinPlot::FrameChanged(), WinPlot::LoadedCheckpoint(), WinPlot::ResetEndpoints(), WinPlot::ShowPlane() (+3 more)

### Community 86 - "Matrix"
Cohesion: 0.07
Nodes (13): InverseCholesky(), InverseEVD(), InverseLU(), InverseQR(), InverseSVD(), Matrix, dim_col, dim_row (+5 more)

### Community 87 - "Observatory.h"
Cohesion: 0.04
Nodes (45): Agave, Cells, CoordPlot, InputBuilder::SyncFromModel(), SciField::Commit(), CycleChart, band, decades (+37 more)

### Community 88 - "LCGM"
Cohesion: 0.13
Nodes (6): GM, LCGM, gm, weight, LCSumKDC, SQC

### Community 89 - "ScanAxis"
Cohesion: 0.14
Nodes (12): GeometryConstraints, axes, targets, tolerance, ScanAxis, atoms, first, kind (+4 more)

### Community 90 - "Tag"
Cohesion: 0.16
Nodes (6): Tag, label, number_of_excitations, order, Tag::Tag(), type

### Community 91 - "EnergyGradient"
Cohesion: 0.15
Nodes (10): EnergyGradient, dipole, energy, failure, gradient, gradient_complete, ok, polar (+2 more)

### Community 92 - ".OneParticleMatrix"
Cohesion: 0.12
Nodes (6): Gradient::EvaluateADFTThreeCenterDerivative(), SCF::MaximumBlockResidualRMS(), SCF::MaximumElementCommutator(), SCF::WriteHydrogenReports(), Species::EvaluateDipoleMatrices(), TransformedOneBody()

### Community 93 - "Evaluator.cpp"
Cohesion: 0.18
Nodes (16): GetBasis(), GetBasisBatch(), GetBasisDerivatives(), GetChargeDensity(), GetChargeDensityDerivatives(), GetDensityLike(), GetDensityLikeDerivatives(), GetFukui() (+8 more)

### Community 94 - "GuiMD"
Cohesion: 0.05
Nodes (30): GuiMD::Refresh(), GuiMD::Running(), GuiMD, agv, atoms, bandState, bandWhy, base (+22 more)

### Community 95 - "main.cpp"
Cohesion: 0.05
Nodes (23): Model, Viewer, WinGeo, WinPlot, WinQM, Fixed, method, name (+15 more)

### Community 96 - "OptSnapshot"
Cohesion: 0.09
Nodes (20): OptSnapshot, axes, converged, cycle, done, energy, max_disp, max_force (+12 more)

### Community 97 - "RtResults"
Cohesion: 0.07
Nodes (29): RtChart, Series, color, name, x, y, xName, RtResults (+21 more)

### Community 98 - "SpinCSF.cpp"
Cohesion: 0.12
Nodes (21): Expansion, SpinCSF::Apply(), SpinCSF::Build(), SpinCSF::Determinants(), SpinCSF::HasMultiplet(), SpinCSF::MaxAsymmetry(), SpinCSF::MultipletFromName(), SpinCSF::MultipletName() (+13 more)

### Community 99 - "Lex"
Cohesion: 0.17
Nodes (17): B(), Find(), Fold(), InputKeywords(), IsNumber(), Lex(), Put(), Reader (+9 more)

### Community 100 - "PlotLayer"
Cohesion: 0.08
Nodes (23): WinPlot::CutLayer(), PlotLayer, autoscale, channel, cmap, color, field, initial (+15 more)

### Community 101 - "Array"
Cohesion: 0.13
Nodes (16): Array, Array::Add(), Array::Array(), Array::Copy(), dim, Array::Fill(), Array::Scale(), Array::SetValue() (+8 more)

### Community 102 - "PropagatorFock.cpp"
Cohesion: 0.08
Nodes (28): PropagatorPlan, proton_orbitals, routes, states, Choose(), FockColumn(), FockExpansion(), FockKet (+20 more)

### Community 103 - "FitOnResize"
Cohesion: 0.33
Nodes (3): FitOnResize, fit, TableFit

### Community 104 - "Agave"
Cohesion: 0.15
Nodes (10): Agave, input_file, program_name, qm, status, sys, QM, System (+2 more)

### Community 105 - "Set"
Cohesion: 0.08
Nodes (8): Set, basname, elname, is_neighbor, ll, nco, shell, ul

### Community 106 - "Compute"
Cohesion: 0.21
Nodes (11): WritePropagatorRoutes(), PoleShift(), PropagatorPartial, PropagatorStage, Compute(), EtaScan(), Publish(), RunPropagator() (+3 more)

### Community 107 - "StaticReport"
Cohesion: 0.08
Nodes (27): StaticObservable, error, name, status, tol, unit, value, StaticOrbitalRow (+19 more)

### Community 109 - "vector"
Cohesion: 0.11
Nodes (18): BuildSpinDiagnostics(), FlattenShells(), IntegralBlock, v, SemiCanonicalize(), SemiGuard, Saved, c (+10 more)

### Community 110 - "MD.cpp"
Cohesion: 0.16
Nodes (3): MD::RemoveMomenta(), MD::MD(), RunMD()

### Community 111 - "MP2Snapshot"
Cohesion: 0.10
Nodes (21): MP2Snapshot, audit_pass, below_warning, cancelled, certified, completed, correlation, done (+13 more)

### Community 112 - "Harmonic.cpp"
Cohesion: 0.22
Nodes (7): Harmonic, ctostm, ptostm, stoctm, DoubleFactorial(), Factorial(), Noverk()

### Community 113 - "main"
Cohesion: 0.09
Nodes (20): main(), MoleculeBox(), Viewer, alpha, delta, delta_origin, mu, origin (+12 more)

### Community 114 - "Vibrations"
Cohesion: 0.10
Nodes (15): q_dummy(), Vibrations, depol_p, depol_u, failure, frequency, intensity, mass (+7 more)

### Community 116 - "LOLOI"
Cohesion: 0.20
Nodes (3): LOI, LOLOI, loi

### Community 117 - "LehmannResult"
Cohesion: 0.11
Nodes (19): LehmannResult, basis_functions, covariant_sum_rule_error, dropped, hamiltonian_asymmetry, max_pole_error, max_residual, max_s2_variance (+11 more)

### Community 118 - "WinSpecies.cpp"
Cohesion: 0.15
Nodes (5): Agave, FileActions(), QMenu, WinSpecies::SyncMultiplet(), MultipletName()

### Community 119 - "vector"
Cohesion: 0.12
Nodes (16): MPPT::LastDiagnostics(), MP2Diagnostics, audit_pass, below_warning, certified, completed, correlation, energy (+8 more)

### Community 120 - "WinPlot.cpp"
Cohesion: 0.08
Nodes (38): ColourSpeciesForField(), WinPlot::AskImage(), WinPlot::CurrentField(), WinPlot::DensityChannel(), WinPlot::DescribeFields(), WinPlot::DescribeFrames(), WinPlot::DescribeLayers(), WinPlot::DescribeResponse() (+30 more)

### Community 121 - "Create"
Cohesion: 0.31
Nodes (7): Create(), FoldOf(), Idle(), Label(), Save(), Set(), Sync()

### Community 122 - "CritState"
Cohesion: 0.09
Nodes (18): Criterion, adft_only, key, name, CriterionApplies(), CritState, CRIT_CERTIFIED, CRIT_INFO (+10 more)

### Community 123 - "Viewer.h"
Cohesion: 0.17
Nodes (8): Agave, AtomVisible(), Plotter, SelectedAtoms(), SetSelection(), System, Viewer::DrawStrings(), wheelEvent

### Community 124 - "Surface"
Cohesion: 0.06
Nodes (15): d, Surface::BuildFukui(), Surface::BuildInducedDensity(), Surface::BuildLocalPotential(), Surface::BuildPairField(), Surface::CacheKey(), Surface::Compute(), Surface::FieldKind() (+7 more)

### Community 125 - "AmplitudeRow"
Cohesion: 0.11
Nodes (18): AmplitudeRow, amplitude, channel, contribution, denominator, flags, integral, model (+10 more)

### Community 126 - "CutData"
Cohesion: 0.08
Nodes (22): CutAtom, name, off, u, v, CutData, atoms, colour (+14 more)

### Community 127 - "SCFSnapshot"
Cohesion: 0.04
Nodes (45): SCFSnapshot, Block, dp, name, block_residual, species, blocks, converged (+37 more)

### Community 128 - "Drift"
Cohesion: 0.25
Nodes (8): Drift, def, edit, key, limit, state, value, QLineEdit

### Community 129 - "SQEO"
Cohesion: 0.20
Nodes (6): SQEO, id, set, SQEO::SQEO(), tqp, type

### Community 130 - "PropagatorLehmann.cpp"
Cohesion: 0.09
Nodes (38): Act(), AOShellsCoverBasis(), BuildSector(), CanonicalOrthogonalization(), Dot(), Key, LehmannTolerances, hermiticity (+30 more)

### Community 131 - "GuiInput.cpp"
Cohesion: 0.15
Nodes (28): ApplyMany(), ApplyOpt(), Check(), CheckSemantics(), CheckSyntax(), Dir(), EditBlock(), First() (+20 more)

### Community 132 - "TdResults"
Cohesion: 0.08
Nodes (17): TdResults, axis, chart, checks, gamma, ionization, it, list (+9 more)

### Community 133 - "KD"
Cohesion: 0.24
Nodes (4): KD, a, b, KD::KD()

### Community 134 - "vector"
Cohesion: 0.08
Nodes (29): Integrator, Matrix, Set, Structure, Structure, QM, Basis, QM (+21 more)

### Community 135 - "Parameter.h"
Cohesion: 0.07
Nodes (22): Array, System, Engine, QM, System, QM, System, Basis (+14 more)

### Community 136 - "CutPanel"
Cohesion: 0.15
Nodes (14): CutPanel, canvas, close, contours, cursor, percentiles, plane, position (+6 more)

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
Nodes (22): InputModel, basis, gas, geometry_format, geometry_path, grid, grid_block, has_geometry (+14 more)

### Community 142 - "LCKDC"
Cohesion: 0.22
Nodes (4): KDC, LCKDC, kdc, weight

### Community 143 - "MDSettings"
Cohesion: 0.06
Nodes (28): JobManager::JobManager(), MDSettings, a1, a2, chain, dispersion, drift_fail, drift_min_ps (+20 more)

### Community 144 - "OPT.h"
Cohesion: 0.22
Nodes (11): Gradient, Internals, QM, Spin, System, Matrix, MulticomponentDIIS, QM (+3 more)

### Community 146 - ".PrepareForSCF"
Cohesion: 0.16
Nodes (5): System::QuantumHydrogenOwners(), ExistingFile(), FindAuxiliaryLibrary(), SiblingFile(), System::System()

### Community 147 - "IRC.cpp"
Cohesion: 0.42
Nodes (15): Apply(), Block(), Complement(), cosine(), dot(), Down(), Internal(), LevenbergStep() (+7 more)

### Community 148 - ".PrepareForSCF"
Cohesion: 0.17
Nodes (11): ExcitedStates, c, dipole, nbas, no, nv, revision, run (+3 more)

### Community 149 - "RunArchive"
Cohesion: 0.11
Nodes (13): Blob(), RunArchive, blocks, initial_state, model, opt_cycle, optimizing, recording (+5 more)

### Community 150 - "SurfaceFieldData"
Cohesion: 0.10
Nodes (18): Basis, Grid, Matrix, SurfaceFieldData, error, evaluation_seconds, grid_revision, gx (+10 more)

### Community 152 - "WinFreq"
Cohesion: 0.05
Nodes (26): WinFreq::Join(), WinFreq::Stop(), WinFreq, agv, cancel, fixBox, forceBox, fwhmBox (+18 more)

### Community 153 - "SE.cpp"
Cohesion: 0.11
Nodes (12): LCPLCGM::Clear(), LCPLCGM::Print(), LCPLCGM, plcgm, weight, PLCGM, SE::BuildPLCGMs(), LCPLCGM (+4 more)

### Community 154 - "Panel"
Cohesion: 0.07
Nodes (21): Panel, agv, body, cancel, choices, editors, enable, fock (+13 more)

### Community 155 - "GuiCriteria.h"
Cohesion: 0.10
Nodes (15): QM, Agave, Group, Acceleration, Certification, Convergence, GMatrix, Limits (+7 more)

### Community 156 - "Cells"
Cohesion: 0.10
Nodes (10): Cells, agv, changed, items, locked, panel, readOnly, used (+2 more)

### Community 157 - ".ReadState"
Cohesion: 0.07
Nodes (29): BasisRecord, atomic_number, name, shell, type, Checkpoint, CollectBasisRecords(), EmbeddedContains() (+21 more)

### Community 158 - "RouteDefinition"
Cohesion: 0.10
Nodes (19): RouteDefinition, enabled, equivalent_route, final_nalpha, final_nbeta, final_two_s, id, initial_state (+11 more)

### Community 159 - "JobManager.cpp"
Cohesion: 0.35
Nodes (5): SpinNumberMap(), SpinWordMap(), TypeNumberMap(), TypeWordMap(), UpperAscii()

### Community 160 - "WinElement"
Cohesion: 0.17
Nodes (7): QToolButton, WinElement, element, public, selected_element, WinElement::WinElement(), QGridLayout

### Community 164 - "iostream"
Cohesion: 0.06
Nodes (14): ADPT::ADPT(), Basis::Basis(), CFP::CFP(), QMEngine::QMEngine(), Hessian::Hessian(), OPT::OPT(), PII::PII(), Clock (+6 more)

### Community 165 - "ModelHessian.cpp"
Cohesion: 0.25
Nodes (10): Distance(), HessianModel, Baker, Fischer, Lindh, Unity, ModelForceConstants(), ModelHessian() (+2 more)

### Community 166 - "AuditRow"
Cohesion: 0.33
Nodes (6): AuditRow, count_mismatch, counting_error, pass, sector, sector_sum_error

### Community 168 - "MPPT.cpp"
Cohesion: 0.05
Nodes (22): AuditSectorSums(), MPPT::CancellationRequested(), MPPT::Enabled(), MPPT::LastEnergy(), MPPT::LastRoute(), MPPT::LastRunCertified(), MPPT::LastRunCompleted(), MPPT::LastStatus() (+14 more)

### Community 169 - "Engine"
Cohesion: 0.25
Nodes (4): Engine, terms, want_dipole, want_polar

### Community 170 - "Cells::Item"
Cohesion: 0.13
Nodes (11): Cells::Item, all, check, def, edit, error, key, mark (+3 more)

### Community 171 - "Keyword"
Cohesion: 0.08
Nodes (24): IsOn(), Keyword, aliases, allowed, default_value, dependency, group, help (+16 more)

### Community 173 - "GuiMD.cpp"
Cohesion: 0.26
Nodes (5): Card(), GuiMD::Launch(), GuiMD::GuiMD(), Label(), State()

### Community 174 - "WinADPT"
Cohesion: 0.04
Nodes (34): Agave, WinADPT::Finish(), WinADPT::Join(), WinADPT::ShowStage(), WinADPT::Stop(), QM, WinADPT, after (+26 more)

### Community 175 - ".Natom"
Cohesion: 0.10
Nodes (15): SelectedQuantumHydrogens(), WinGeo::AddAtomStart(), WinGeo::Busy(), WinGeo::CancelSelection(), WinGeo::ChangeCoordinates(), WinGeo::ChangeUnits(), WinGeo::DeleteAtom(), WinGeo::ExportBatchInput() (+7 more)

### Community 176 - "BohrToAngstrom"
Cohesion: 0.16
Nodes (8): BohrToAngstrom(), DegreeToRadian(), RadianToDegree(), WinGeo::FixSelection(), WinGeo::RefreshAxes(), WinGeo::ScanSelection(), WinGeo::Update(), WinOPT::WinOPT()

### Community 178 - "Field"
Cohesion: 0.14
Nodes (6): AllBasisScope, saved, Field, g, scopes, species

### Community 179 - "Snapshot"
Cohesion: 0.15
Nodes (8): Agave, Snapshot, atoms, axes, freqFix, keys, origin, quantum

### Community 183 - "MP2Configuration"
Cohesion: 0.12
Nodes (17): MP2Configuration, amplitude_export_threshold, amplitude_nonperturbative, amplitude_warning, contact_tolerance, counting_tolerance, denominator_warning, denominator_zero (+9 more)

### Community 186 - "Agave.cpp"
Cohesion: 0.09
Nodes (4): Agave::OpenInputFile(), Agave::ReadFile(), WinQM::SetPBC(), WinQM::WinQM()

### Community 188 - "GM"
Cohesion: 0.17
Nodes (12): GM, GM::Copy(), GM::Kind(), GM::LeftOrder(), GM::Order(), order_left, order_right, GM::Print() (+4 more)

### Community 189 - "Matrix"
Cohesion: 0.18
Nodes (3): WriteMatrix(), RTADFT::RestoreReference(), RTADFT::StoreReference()

### Community 190 - ".Multiply"
Cohesion: 0.12
Nodes (5): ResponseEigenvalue(), Bessel::Bessel(), Matrix::Matrix(), Symmetry::InerceMatrix(), System::FittingMatrix()

### Community 191 - "Symmetry.cpp"
Cohesion: 0.23
Nodes (4): Symmetry::HasI(), Symmetry::PointGroup(), mulliken, Symmetry::Symmetry()

### Community 194 - "SCF.cpp"
Cohesion: 0.04
Nodes (43): CopyTextFile(), SCF::ClearWorkingFockHistory(), SCF::Converged(), SCF::Cycle(), SCF::DensityError(), SCF::DensityHistory(), SCF::DensityTolerance(), SCF::DIISEnabled() (+35 more)

### Community 197 - "string"
Cohesion: 0.17
Nodes (23): AddPair(), AddSingles(), CrossSpecies(), DistinguishableChannel(), ExcitationText(), ExportAmplitude(), Flags(), IntegralMatrix() (+15 more)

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

### Community 208 - "Theme.cpp"
Cohesion: 0.20
Nodes (6): Color(), Sheet(), Token, dark, light, name

### Community 209 - "WinProp::Evaluate"
Cohesion: 0.12
Nodes (3): WinProp::Evaluate(), WinProp::SyncSelectors(), WinProp::WinProp()

### Community 210 - "Bessel"
Cohesion: 0.28
Nodes (4): Bessel, nztab, SKMSTab, Matrix

### Community 214 - "WinProp.h"
Cohesion: 0.17
Nodes (9): Agave, Curve, GuiSection, QLabel, QM, QPushButton, QSpinBox, QTableWidget (+1 more)

### Community 215 - "WinGeo::RefreshPalette"
Cohesion: 0.08
Nodes (21): PeriodicCell(), PeriodicFamily(), PeriodicFamilyId, PF_ACTINIDE, PF_ALKALI, PF_ALKALINE, PF_COUNT, PF_HALOGEN (+13 more)

### Community 216 - "RTADFT"
Cohesion: 0.06
Nodes (27): RTADFT::Setup(), RTADFT::Step(), RTADFT, energy_tolerance, field_amplitude, field_coupling_energy, field_free_energy, field_type (+19 more)

### Community 217 - "ClusterResult"
Cohesion: 0.04
Nodes (47): Acc, peak, peak_index, q, r, rr, ClusterOptions, enabled (+39 more)

### Community 218 - "IRCSettings"
Cohesion: 0.17
Nodes (10): IRCSettings, direction, hessian_step, mass_weighted, max_steps, requested, step, tolerance (+2 more)

### Community 219 - ".Prepared"
Cohesion: 0.17
Nodes (3): WinRT::Propagate(), WinRT::Step(), WinRT::Stop()

### Community 220 - "NoseHoover"
Cohesion: 0.12
Nodes (10): NoseHoover::Energy(), NoseHoover, dof, heat, kT, length, omega, Q (+2 more)

### Community 223 - "FreqRun"
Cohesion: 0.13
Nodes (11): FreqRun, attempt, engine, failure, fixed, good, hs, retry (+3 more)

### Community 224 - "Model"
Cohesion: 0.16
Nodes (10): Agave, Atom, Model, agv, crs, drawmol, mol, q (+2 more)

### Community 225 - "string"
Cohesion: 0.16
Nodes (12): Belongs(), BlockCycle(), CopyFile(), Exists(), HasColumn(), Notable(), Number(), Quote() (+4 more)

### Community 226 - "GeometryFrame"
Cohesion: 0.17
Nodes (11): GeometryFrame, accepted, achieved, cycle, energy, opt_converged, reason, scan_point (+3 more)

### Community 227 - "TDOptions"
Cohesion: 0.20
Nodes (9): TDOptions, alpha_tol, max_iter, nstates, ortho_tol, progress, tda, tolerance (+1 more)

### Community 228 - "QWidget"
Cohesion: 0.31
Nodes (5): At(), Create(), Describe(), Rows(), Show()

### Community 230 - "QMEngine"
Cohesion: 0.12
Nodes (7): QMEngine::LastSCFCycles(), QMEngine::Natom(), QMEngine, input_residual, qm, stale, warm_start

### Community 231 - "GridResults"
Cohesion: 0.10
Nodes (13): AllBasisScope, saved, GridResults, angular, cancelled, l2, orbitals, radial (+5 more)

### Community 232 - "Vector"
Cohesion: 0.22
Nodes (6): QM, LCSumKDC, SQC, SQEO, SumSQC, Tag

### Community 236 - "CoordPlot"
Cohesion: 0.14
Nodes (6): CoordPlot, canvas, edit, filled, scanning, steps

### Community 237 - "AutoViewRange"
Cohesion: 0.25
Nodes (7): AutoViewRange, high, low, negative, positive, valid, SuggestView()

### Community 238 - "DenominatorRow"
Cohesion: 0.17
Nodes (11): DenominatorRow, amplitude_norm, count_below_ten_warning, count_below_warning, count_total, count_zero, maximum_amplitude, min_excitation (+3 more)

### Community 239 - "PairRow"
Cohesion: 0.17
Nodes (11): PairRow, channel, energy, model, occupied_a, occupied_b, sector, species_a (+3 more)

### Community 242 - "Evaluator.h"
Cohesion: 0.43
Nodes (6): Basis, Matrix, Set, Species, Spin, System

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

### Community 247 - "WinPlot::UpdateCut"
Cohesion: 0.12
Nodes (11): WinPlot::BuildPlot(), WinPlot::HasSelectedField(), WinPlot::Iso(), WinPlot::Recipe(), WinPlot::SetupPlot(), WinPlot::UpdateCut(), CutU(), CutV() (+3 more)

### Community 248 - "WinADPT::ComputeConceptual"
Cohesion: 0.25
Nodes (5): HartreeToeV(), WinADPT::ComputeConceptual(), WinADPT::ComputeOrbital(), WinADPT::ComputePolarizability(), WinADPT::Refusal()

### Community 249 - "SpinRow"
Cohesion: 0.18
Nodes (11): SpinRow, contamination, model, ms, nalpha, nbeta, species, status (+3 more)

### Community 250 - "GuiPropagator.h"
Cohesion: 0.53
Nodes (4): Agave, QString, QWidget, Tell

### Community 252 - "SectorRow"
Cohesion: 0.22
Nodes (8): SectorRow, computed, energy, excitations, model, present, sector, status

### Community 253 - "ChannelRow"
Cohesion: 0.25
Nodes (7): ChannelRow, channel, energy, excitations, model, sector, status

### Community 254 - ".Finish"
Cohesion: 0.11
Nodes (10): row, WinTDDFT::Compute(), WinTDDFT::LoadedCheckpoint(), WinTDDFT::Sync(), Keep(), Lines(), Number(), On() (+2 more)

### Community 256 - "TimerRow"
Cohesion: 0.33
Nodes (6): TimerRow, peak_bytes, sector, stage, threads, wall

### Community 258 - "Series"
Cohesion: 0.29
Nodes (5): Series, name, style, tone, y

### Community 261 - "GuiMD.h"
Cohesion: 0.19
Nodes (12): Agave, CycleChart, Field, def, edit, key, name, pick (+4 more)

### Community 262 - "Energy"
Cohesion: 0.29
Nodes (7): Energy, cycle, opt, point, run, stage, values

### Community 263 - "MP2Algebra.h"
Cohesion: 0.50
Nodes (5): Distinguishable(), Integral(), SameSpinFullOrdered(), SameSpinUnique(), TransitionIndex()

### Community 264 - "WinSpecies::WinSpecies"
Cohesion: 0.11
Nodes (7): WinSpecies::CommitBasisText(), WinSpecies::Default(), ParticleSpin, PrimaryBasisLibraryPath(), ReadBasisNames(), ReadPositronNames(), WinSpecies::WinSpecies()

### Community 266 - "TelemetrySnapshots.h"
Cohesion: 0.20
Nodes (9): AngularSnapshot, done, failing, failure, max_error, ok, stage, terms (+1 more)

### Community 268 - "Modal"
Cohesion: 0.12
Nodes (13): Modal, act, acted, delay, forced, limit, miss, seen (+5 more)

### Community 270 - "LehmannResult"
Cohesion: 0.05
Nodes (39): LehmannModel, core_energy, g, h, norb, s, LehmannPole, amplitude (+31 more)

### Community 271 - "Mark"
Cohesion: 0.29
Nodes (3): Mark, label, x

### Community 272 - "OPT::Step"
Cohesion: 0.10
Nodes (11): OPT::Setup(), OPT::Step(), OPT::Theory(), PRFO, direction, follow, followed_eigenvalue, negative (+3 more)

### Community 273 - "Cells::Refresh"
Cohesion: 0.39
Nodes (5): onStale, Cells::Refresh(), Same(), SetEditor(), Show()

### Community 275 - "FitTabs"
Cohesion: 0.13
Nodes (7): FitTabs, width, Viewer::FitToScene(), Viewer::initializeGL(), Viewer::MoleculeBounds(), Viewer::paintGL(), Viewer::Viewer()

### Community 276 - "InversionSolver"
Cohesion: 0.33
Nodes (6): InversionSolver, Cholesky, EVD, LU, QR, SVD

### Community 278 - ".tr"
Cohesion: 0.20
Nodes (3): WinAngular::EvaluationFinished(), WinAngular::LoadedCheckpoint(), WinAngular::WinAngular()

### Community 279 - "Point"
Cohesion: 0.13
Nodes (13): Path, engine, error, h, sm, Point, cycles, e (+5 more)

### Community 281 - "Species"
Cohesion: 0.29
Nodes (7): Species, alpha, beta, passed, r, rho, value

### Community 283 - "FieldType"
Cohesion: 0.50
Nodes (4): FieldType, FIELD_GAUSSIAN, FIELD_KICK, FIELD_NONE

### Community 285 - "Entry"
Cohesion: 0.29
Nodes (5): Entry, dimensions, fock, residual, weights

### Community 287 - "ADFT.h"
Cohesion: 0.22
Nodes (4): QM, System, Vector, SCFWorker::SCFWorker()

### Community 288 - "Grid"
Cohesion: 0.12
Nodes (14): Bar, parts, Cell(), WinAngular::Render(), Empty(), F6(), Fit(), FriendlyName() (+6 more)

### Community 290 - "ResultBlock"
Cohesion: 0.16
Nodes (7): ResultBlock, name, opt_cycle, scan_point, scf_run, text, LayerNameButton

### Community 291 - "JobManager::Run"
Cohesion: 0.11
Nodes (9): JobManager::Run(), RTADFT::RTADFT(), QM, ResultTable, closed, name, qm, AttosecondToAU() (+1 more)

### Community 292 - "Step"
Cohesion: 0.17
Nodes (12): Step, dmu, energy, field, fockRms, herm, idem, imag (+4 more)

### Community 294 - "Key"
Cohesion: 0.33
Nodes (6): Key, def, key, label, note, options

### Community 296 - "TeXSection"
Cohesion: 0.29
Nodes (7): TeXSection, TEX_ANGULAR, TEX_CONDITIONS, TEX_OPT, TEX_PROPERTIES, TEX_SCF, TEX_TIMERS

### Community 299 - "Kind"
Cohesion: 0.50
Nodes (4): Kind, Angle, Dihedral, Distance

### Community 304 - "State"
Cohesion: 0.33
Nodes (6): State, d, ev, f, jumps, status

### Community 305 - "CutCanvas"
Cohesion: 0.14
Nodes (8): CutCanvas::Area(), CutCanvas, contours, cursor, CutCanvas::CutCanvas(), data, CutPanel::CutPanel(), QLabel

### Community 307 - ".Diagonalize"
Cohesion: 0.60
Nodes (3): LapackComplexImag(), LapackComplexReal(), MakeLapackComplex()

### Community 308 - ".LoadColourMap"
Cohesion: 0.33
Nodes (4): EyeIcon(), PaletteGradient(), PaletteIcon(), SwatchIcon()

### Community 312 - "Agave"
Cohesion: 0.27
Nodes (9): Current(), CurrentText(), Parse(), Preview(), SaveInput(), SaveModel(), Values(), Warnings() (+1 more)

### Community 314 - "GuiSection.h"
Cohesion: 0.24
Nodes (4): GuiSection, body, col, head

### Community 315 - "GradientTermStatus"
Cohesion: 0.20
Nodes (7): GradientTermStatus, certified, evaluation, implemented, name, norm, required

### Community 316 - "font"
Cohesion: 0.12
Nodes (10): Curve::SaveImage(), Curve::SetLabels(), Label, font, text, x, y, Viewer::ChangeTags() (+2 more)

### Community 317 - "GradientShellRef"
Cohesion: 0.15
Nodes (9): GradientERI(), GradientFourBlock, v, GradientShellRef, atom, offset, r, shell (+1 more)

### Community 318 - "ADFT"
Cohesion: 0.05
Nodes (35): ADFT::ADFT(), ADFTClock, ADFTSeconds(), ADFT::PotentialAndEnergy(), EPCKindOf(), EPCPartner(), GradPart, basis_derivative_values (+27 more)

### Community 322 - "FrozenOrbitalRow"
Cohesion: 0.40
Nodes (5): FrozenOrbitalRow, energy, index, species, spin

### Community 328 - "Go"
Cohesion: 0.33
Nodes (4): Finished(), Go(), Running(), Verdict()

### Community 330 - "LocalDescriptors"
Cohesion: 0.33
Nodes (6): LocalDescriptors, gradient, pauli, rho, tau, weizsaecker

### Community 343 - "Option"
Cohesion: 0.33
Nodes (6): Option, help, key, name, ready, value

### Community 403 - "Kind"
Cohesion: 0.40
Nodes (5): Kind, Bend, Dihedral, LinearBend, Stretch

### Community 412 - "System.cpp"
Cohesion: 0.06
Nodes (23): System::AuxiliaryBasisName(), System::AuxiliaryLibraryPath(), System::CertifyGSolver(), System::ClearSCFData(), System::Energy(), System::FixedProtonOnH(), System::GhostHydrogenCount(), System::GMatrixSolverName() (+15 more)

## Knowledge Gaps
- **2665 isolated node(s):** `program_name`, `input_file`, `sys`, `qm`, `status` (+2660 more)
  These have ≤1 connection - possible missing edges or undocumented components. (Counts symbols only; 4004 node(s) total have ≤1 connection when file, concept and rationale nodes are included.)
- **148 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `SCF` connect `SCF` to `Gradient::EvaluateAnalytical`, `Parameter.h`, `Gradient`, `vector`, `Parameter.h`, `WinSCF`, `WinRT`, `ThermalOccupations`, `OPT::Step`, `OPT.h`, `.CaptureGeometry`, `SCF::Step`, `Species`, `WinFreq::Compute`, `QM`, `.ReadState`, `JobManager::Run`, `Observatory::Install`, `RelaxedScan`, `.InputText`, `MPPT.cpp`, `.ReadState`, `Block`, `Matrix.h`, `ADFT`, `NMR.cpp`, `SCFWorker`, `SCF.cpp`, `Go`, `WinProp::Evaluate`, `RTADFT`, `ClusterResult`, `.OneParticleMatrix`, `main.cpp`, `QMEngine`, `Compute`, `main`, `WinADPT::ComputeConceptual`, `.Finish`?**
  _High betweenness centrality (0.090) - this node is a cross-community bridge._
- **Are the 57 inferred relationships involving `SCF` (e.g. with `.EvaluateLocalFunctionalExplicitGradient()` and `.Conceptual()`) actually correct?**
  _`SCF` has 57 INFERRED edges - model-reasoned connections that need verification._
- **What connects `program_name`, `input_file`, `sys` to the rest of the system?**
  _2665 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `SCF` be split into smaller, more focused modules?**
  _Cohesion score 0.008771929824561403 - nodes in this community are weakly interconnected._
- **Why does `WinPlot` connect `WinPlot` to `RtResults`, `PlotLayer`, `main`, `.LoadColourMap`, `.Report`, `WinPlot::UpdateCut`, `WinPlot.cpp`?**
  _High betweenness centrality (0.059) - this node is a cross-community bridge._
- **Are the 2 inferred relationships involving `WinPlot` (e.g. with `main()` and `MoleculeBox()`) actually correct?**
  _`WinPlot` has 2 INFERRED edges - model-reasoned connections that need verification._
- **Should `WinPlot` be split into smaller, more focused modules?**
  _Cohesion score 0.016238437821171636 - nodes in this community are weakly interconnected._