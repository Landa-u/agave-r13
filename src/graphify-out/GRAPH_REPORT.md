# Graph Report - src  (2026-12-31)

## Corpus Check
- 276 files · ~325,065 words
- Verdict: corpus is large enough that graph structure adds value.
- Unclassified: 10 file(s) not represented in the graph (top: .pro 2, .xyz 2, (none) 1)

## Summary
- 7831 nodes · 16939 edges · 402 communities (252 shown, 150 thin omitted)
- Extraction: 85% EXTRACTED · 15% INFERRED · 0% AMBIGUOUS · INFERRED: 2489 edges (avg confidence: 0.85)
- Token cost: 0 input · 0 output

## Graph Freshness
- Built from commit: `1a16b8e2`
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
- .InputText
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
- SCF::WriteHydrogenReports
- Matrix.h
- ClusterResult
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
- WinPlot.cpp
- Matrix
- Observatory.h
- LCGM
- ScanAxis
- Tag
- EnergyGradient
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
- PropagatorSettings
- FitOnResize
- Agave
- Set
- FockKet
- StaticReport
- .RunInternal
- MD.cpp
- MP2Snapshot
- Harmonic.cpp
- main
- Vibrations
- LOI
- LOLOI
- Plotter.h
- Parameter.h
- vector
- WinPlot.cpp
- GuiPropagator.cpp
- Repolish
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
- map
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
- ConceptualSet
- iostream
- ModelHessian.cpp
- AuditRow
- MPPT.cpp
- LehmannResult
- Cells::Item
- Keyword
- GuiMD.cpp
- WinADPT
- WinGeo::DeleteAtom
- BohrToAngstrom
- Field
- GuiReflow.cpp
- MP2Configuration
- GuiBand.cpp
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
- WinProp::Evaluate
- Bessel
- build_batch.sh
- build_gui.sh
- CLAUDE.md
- StaticOrbitalRow
- WinGeo::WinGeo
- RTADFT
- .Prepare
- XcPart
- .Prepared
- NoseHoover
- GradPart
- CycleChart
- FreqRun
- Model
- string
- GeometryFrame
- Set
- GuiRadial.cpp
- QMEngine
- GridResults
- .Extrapolate
- TDOptions
- .LaunchRun
- CoordPlot
- WinSCF.h
- DenominatorRow
- PairRow
- Bar
- CFunctional.cpp
- Row
- EquationImage
- WinFreq.cpp
- .LoadSelectors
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
- GuiMD.h
- Energy
- MP2Algebra.h
- WinSpecies::WinSpecies
- TelemetrySnapshots.h
- Every
- Modal
- LehmannResult
- .ShiftValue
- PRFO
- WinProp::WinProp
- .CaptureGeometry
- FitTabs
- InversionSolver
- WinFreq::Compute
- .tr
- Evaluator.h
- Entry
- GuiCriteria.cpp
- FieldType
- Saved
- ADFT.h
- Grid
- LayerNameButton
- ResultTable
- Step
- ShellRef
- Key
- TeXSection
- .CoreMatrixDerivatives
- Kind
- .Snapshot
- CutCanvas
- Surface
- Point
- .LoadColourMap
- Fixed
- Kind
- MulticomponentDIIS::LastStatus
- GuiSection.h
- GradientTermStatus
- Label
- GradientShellRef
- .ActiveSpinBlocks
- palette
- FrozenOrbitalRow
- .CriteriaDialog
- EsTranslator
- LocalDescriptors
- Option
- SQO.h
- Page
- Kind
- NumberItem
- RTADFT.h
- GuiMD::Finished

## God Nodes (most connected - your core abstractions)
1. `SCF` - 404 edges
2. `WinPlot` - 254 edges
3. `Species` - 230 edges
4. `System` - 159 edges
5. `TelemetryPanel` - 146 edges
6. `Plotter` - 124 edges
7. `OPT` - 120 edges
8. `JobManager` - 109 edges
9. `WinGeo` - 105 edges
10. `Surface` - 100 edges

## Surprising Connections (you probably didn't know these)
- `WinRT::WinRT()` --calls--> `text`  [INFERRED]
  WinRT.cpp → RunArchive.h
- `WinSCF::OpenTheoryDialog()` --calls--> `accepted`  [INFERRED]
  WinSCF.cpp → RunArchive.h
- `Viewer::SetObservatoryTheme()` --calls--> `QColor`  [INFERRED]
  Viewer.cpp → WinPlot.h
- `OPT::Step()` --calls--> `UpdateTrust()`  [INFERRED]
  OPT.cpp → PRFO.cpp
- `WinGeo::Update()` --calls--> `layout`  [INFERRED]
  WinGeo.cpp → WinProp.h

## Import Cycles
- None detected.

## Communities (402 total, 150 thin omitted)

### Community 0 - "SCF"
Cohesion: 0.01
Nodes (136): Matrix, MulticomponentDIIS, QM, SCF, active_mixing, adft_fit_pass, adft_minmax_pass, block_residual_pass (+128 more)

### Community 1 - "WinPlot"
Cohesion: 0.02
Nodes (121): Agave, WinPlot::LiveEvery(), WinPlot::ShowBoxInfo(), WinPlot::ShowReasons(), CutPanel, GuiSection, PlotFrame, bytes (+113 more)

### Community 2 - "Species"
Cohesion: 0.02
Nodes (92): Species::FockFromCore(), Species, auxis, basis, basisname, C, Ck, condensed (+84 more)

### Community 3 - "OPT"
Cohesion: 0.03
Nodes (54): OPT::Converged(), OPT::LastReason(), OPT::Move(), OPT::Stopped(), OPT, armijo, constraints, current_max_force (+46 more)

### Community 4 - "GuiDriver.cpp"
Cohesion: 0.25
Nodes (12): Capture(), Clean(), Find(), FindItem(), FindTab(), GuiDriver::DumpUI(), GuiDriver::Run(), OpenCheckpoint() (+4 more)

### Community 5 - "Parameter.h"
Cohesion: 0.06
Nodes (33): Counts(), Csv, DeltaSCFRow, converged, cycles, e_final, e_initial, m_final (+25 more)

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
Nodes (35): WinSCF::FlushView(), WinSCF::ResetForNewGeometry(), WinSCF::Setup(), WinSCF, agv, cells, certification, certificationButton (+27 more)

### Community 11 - "Structure"
Cohesion: 0.09
Nodes (4): Structure, atom, Symmetry::GASE(), AngstromToBohr()

### Community 12 - "WinRT"
Cohesion: 0.04
Nodes (42): Agave, WinRT::KickEdited(), WinRT::Missing(), WinRT::SaveField(), WinRT::Signature(), WinRT::SyncField(), QM, RtResults (+34 more)

### Community 13 - "ThermalOccupations"
Cohesion: 0.06
Nodes (22): SCF::FinalMatrixDiagnosticsPass(), SCF::Guess(), SCF::MerminEnabled(), SCF::MerminEnsembleName(), SCF::ParticleError(), Species, ThermalOccupations, chemical_potential (+14 more)

### Community 14 - "WinQM"
Cohesion: 0.06
Nodes (36): Agave, GuiMD, QM, QTabWidget, System, WinADPT, WinAngular, WinFreq (+28 more)

### Community 15 - "Curve"
Cohesion: 0.05
Nodes (32): Curve, antialiased, brush, Curve::Curve(), Curve::HighlightPoint(), Curve::minimumSizeHint(), Curve::paintEvent(), pen (+24 more)

### Community 16 - "ComplexMatrix"
Cohesion: 0.10
Nodes (9): ComplexMatrix, dim_col, dim_row, ivalues, rvalues, LapackComplexImag(), LapackComplexReal(), MakeLapackComplex() (+1 more)

### Community 19 - "SCF::Step"
Cohesion: 0.05
Nodes (15): SCF::AufbauWarning(), SCF::ConfigureDIIS(), SCF::HalfFilledWarning(), SCF::MerminTemperature(), SCF::Retry(), SCF::SeekConvergence(), SCF::SmearNow(), SCF::Step() (+7 more)

### Community 20 - "WinOPT"
Cohesion: 0.06
Nodes (20): Agave, WinOPT::SaveResults(), WinOPT::SetGraphical(), WinOPT::Setup(), WinOPT::Start(), WinOPT::Stop(), QM, WinOPT (+12 more)

### Community 21 - "Species"
Cohesion: 0.04
Nodes (21): SCF::BuildFock(), SCF::NewOccupations(), AddCoulombBlock(), AddExchangeBlock(), BlockMaxAbs(), Species::EnsureSchwarzBounds(), Species::EvaluateFittingCoefficients(), Species::NewMOs() (+13 more)

### Community 22 - "System"
Cohesion: 0.03
Nodes (67): SCF::Energy(), Basis, System::AuxiliaryBasisName(), System::AuxiliaryLibraryPath(), System::CertifyGSolver(), System::ClearSCFData(), System::Energy(), System::FixedProtonOnH() (+59 more)

### Community 23 - "ADFT"
Cohesion: 0.04
Nodes (38): ADFT, ec, ec_pair, ec_same_species, epc_available, epc_energy, epc_functional_name, epc_species (+30 more)

### Community 24 - "Viewer.cpp"
Cohesion: 0.06
Nodes (20): width, Arrow(), Viewer::ChangeTags(), Viewer::DrawLegend(), Viewer::DrawMoments(), Viewer::FitToScene(), Viewer::Grab(), Viewer::initializeGL() (+12 more)

### Community 25 - "MulticomponentDIIS"
Cohesion: 0.06
Nodes (16): MulticomponentDIIS::Enabled(), MulticomponentDIIS::HistorySize(), MulticomponentDIIS::LastConditionProxy(), MulticomponentDIIS::LastMaxCoefficient(), MulticomponentDIIS::Reset(), MulticomponentDIIS, coefficient_limit_, current_cycle_ (+8 more)

### Community 26 - "PBC"
Cohesion: 0.06
Nodes (25): ComplexMatrix, PBC, A1, A2, A3, B1, B2, B3 (+17 more)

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
Nodes (43): Agave, WinGeo::Busy(), WinGeo::RedoGeometry(), WinGeo::RememberGeometry(), WinGeo::ShowSelection(), WinGeo::UndoGeometry(), QAction, QCheckBox (+35 more)

### Community 32 - "Reflow"
Cohesion: 0.12
Nodes (5): GuiReflow::Rewrap(), Reflow, ends, items, stretches

### Community 33 - "Basis"
Cohesion: 0.06
Nodes (18): AgavePackagedBasisPath(), AgavePositronBasisPath(), Basis, mol, nco, nuclear_basis_hash, proton_template_hash, set (+10 more)

### Community 34 - "JobManager"
Cohesion: 0.02
Nodes (84): JobManager, adpt_orbitals, adpt_polar, adpt_requested, adpt_spin, adpt_type, angular_degeneracy_tol, angular_grid_tol (+76 more)

### Community 35 - "RelaxedScan"
Cohesion: 0.11
Nodes (8): RelaxedScan::Step(), RelaxedScan::Total(), QM, RelaxedScan, axes, next_point, opt_settings, qm

### Community 37 - "WinTDDFT"
Cohesion: 0.05
Nodes (42): Agave, WinTDDFT::Join(), WinTDDFT::Save(), WinTDDFT::Stop(), GuiSection, QCheckBox, QComboBox, QLabel (+34 more)

### Community 38 - "TelemetryPanel"
Cohesion: 0.02
Nodes (80): TelemetryPanel::ResetMethods(), TelemetryPanel, adftBounds, adftCard, adftRun, angPage, angRows, angRunning (+72 more)

### Community 39 - "FrameChrome.cpp"
Cohesion: 0.12
Nodes (6): Agave::Agave(), EdgesAt(), Filter, win, Install(), QMainWindow

### Community 40 - ".InputText"
Cohesion: 0.09
Nodes (3): AnalysisGrid, WinSCF::LoadedCheckpoint(), WinSCF::Sync()

### Community 41 - "Shell"
Cohesion: 0.06
Nodes (18): Shell::EvaluateRadius(), Shell::PrintOut(), Shell::Radius(), Shell, cartesian_to_spherical, d, input_d, is_normalized (+10 more)

### Community 42 - "WinProp"
Cohesion: 0.03
Nodes (51): WinProp::CancelMP2(), WinProp::DefaultOrbitals(), WinProp::StopEvaluate(), WinProp::SyncMP2FromModel(), WinProp::UpdateEquation(), WinProp, agv, correlation (+43 more)

### Community 44 - "JobManager::Load"
Cohesion: 0.09
Nodes (6): ReadExcited(), ResponseHeader(), ResetSession(), JobManager::Load(), WinSCF::ApplyMermin(), WinSCF::OpenTheoryDialog()

### Community 45 - "Grid.cpp"
Cohesion: 0.11
Nodes (8): Species, Grid, dstep, Grid::Grid(), npoint, revision, vertex, Structure

### Community 46 - "CFP"
Cohesion: 0.07
Nodes (32): Basis, Becke, Bessel, CFP, basis, becke, bessel, cfpr (+24 more)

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
Cohesion: 0.04
Nodes (26): Surface, cmap, color, color_field, color_field_name, field, grid, iso (+18 more)

### Community 53 - "Block"
Cohesion: 0.09
Nodes (26): Block, c0, n, pair_, sp, spins, w, Dot() (+18 more)

### Community 54 - "Canvas"
Cohesion: 0.04
Nodes (41): Arrow, add, alpha, from, to, Canvas, agv, all (+33 more)

### Community 55 - "WinSpecies"
Cohesion: 0.06
Nodes (23): WinSpecies::SyncFromSystem(), QCheckBox, QComboBox, QDoubleSpinBox, QM, QToolButton, WinSpecies, alphaSpin (+15 more)

### Community 56 - "SQO"
Cohesion: 0.15
Nodes (5): GM::GetSum(), SQO::SetAsMPV(), SQO, sumsqc, weight

### Community 57 - "Plotter"
Cohesion: 0.03
Nodes (39): Plotter::Clear(), Plotter::ClearFieldCache(), Plotter::CurrentPlotStyle(), Plotter::CurrentPlotType(), Plotter::DrawPlaneFrames(), Plotter::FieldCacheBytes(), Plotter::FramedPlanes(), Plotter::InvalidateSurfaceLists() (+31 more)

### Community 58 - "Vector"
Cohesion: 0.18
Nodes (5): Matrix, Vector, x, y, z

### Community 59 - "SCF::WriteHydrogenReports"
Cohesion: 0.18
Nodes (5): SelectedQuantumHydrogens(), SCF::MaximumBlockResidualRMS(), SCF::MaximumElementCommutator(), SCF::WriteHydrogenReports(), WinGeo::RefreshMarkers()

### Community 60 - "Matrix.h"
Cohesion: 0.09
Nodes (19): ADPT, alchemical, converged, electric_field, geometrical, keep_fukui, orbital_occupation, perturbation_label (+11 more)

### Community 61 - "ClusterResult"
Cohesion: 0.04
Nodes (50): Acc, peak, peak_index, q, r, rr, ClusterOptions, enabled (+42 more)

### Community 62 - "Internals"
Cohesion: 0.14
Nodes (23): Angle(), Cross(), Dot(), Eigen(), GMatrix(), Internals, error, Internals::Internals() (+15 more)

### Community 63 - "NMR.cpp"
Cohesion: 0.06
Nodes (49): Base(), Density(), Deriv(), Dot(), Exchange(), Fn, NMRData, dia (+41 more)

### Community 64 - "MDAnalysis"
Cohesion: 0.07
Nodes (24): MDAnalysis, conserved, element, first_step, frames, histogram, kinetic, MDAnalysis::MDAnalysis() (+16 more)

### Community 65 - "SCFWorker"
Cohesion: 0.11
Nodes (10): SCFWorker::WaitUntilIdle(), QM, SCFWorker, cancelled_through, pause_requested, public, qm, run_mutex (+2 more)

### Community 66 - ".Run"
Cohesion: 0.10
Nodes (23): TDDFT::Refusal(), Davidson(), Dot(), Eigen(), Expand(), Label(), Response, b (+15 more)

### Community 68 - "CoordCanvas"
Cohesion: 0.16
Nodes (6): CoordCanvas, grid, points, two, xName, yName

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
Nodes (30): CFunctional, DFT::InitializeStorage(), DFT, becke, cfunctional, DFT::~DFT(), grid_config, GridConfig (+22 more)

### Community 75 - "ECP.cpp"
Cohesion: 0.15
Nodes (7): ECP, angint, bastab, ECP::ECP(), rint, slaa, slab

### Community 76 - "LCSQC"
Cohesion: 0.18
Nodes (12): LCSQC, LCSQC::AddLCSQC(), LCSQC::AddSQC(), LCSQC::Clear(), LCSQC::Copy(), LCSQC::Delete(), LCSQC::MultiplyLCSQC(), LCSQC::Print() (+4 more)

### Community 77 - "Observatory.cpp"
Cohesion: 0.08
Nodes (29): ApplyTheme(), Badge(), Caption(), Card(), TelemetryPanel::RedrawConvergence(), TelemetryPanel::ShowScf(), CycleChart::CycleChart(), ErrorLine() (+21 more)

### Community 78 - "Propagator.cpp"
Cohesion: 0.19
Nodes (22): BuildPropagatorPlan(), Canonical(), Contains(), Expand(), Find(), HalfText(), MultipletList(), ParsePropagatorInput() (+14 more)

### Community 79 - "Integrator.cpp"
Cohesion: 0.22
Nodes (6): GammaCoulomb(), Integrator, Integrator::Integrator(), work, Set, Shell

### Community 80 - "Plot"
Cohesion: 0.09
Nodes (15): Mark, label, x, Plot, cursor, log, marks, message (+7 more)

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

### Community 85 - "WinPlot.cpp"
Cohesion: 0.09
Nodes (22): WinPlot::AdjustBox(), WinPlot::AskImage(), WinPlot::DescribePlane(), WinPlot::FillFrameAtoms(), WinPlot::FitBox(), WinPlot::FrameChanged(), WinPlot::LoadedCheckpoint(), WinPlot::RefreshFrames() (+14 more)

### Community 86 - "Matrix"
Cohesion: 0.07
Nodes (13): InverseCholesky(), InverseEVD(), InverseLU(), InverseQR(), InverseSVD(), Matrix, dim_col, dim_row (+5 more)

### Community 87 - "Observatory.h"
Cohesion: 0.04
Nodes (37): Agave, Cells, CoordPlot, InputBuilder::SyncFromModel(), SciField::Commit(), InputBuilder, agv, lockable (+29 more)

### Community 88 - "LCGM"
Cohesion: 0.13
Nodes (6): GM, LCGM, gm, weight, LCSumKDC, SQC

### Community 89 - "ScanAxis"
Cohesion: 0.14
Nodes (13): GeometryConstraints, axes, targets, tolerance, ScanAxis, atoms, first, kind (+5 more)

### Community 90 - "Tag"
Cohesion: 0.15
Nodes (6): Tag, label, number_of_excitations, order, Tag::Tag(), type

### Community 91 - "EnergyGradient"
Cohesion: 0.08
Nodes (14): EnergyGradient, dipole, energy, failure, gradient, gradient_complete, ok, polar (+6 more)

### Community 92 - "PeriodicFamilyId"
Cohesion: 0.12
Nodes (17): PeriodicCell(), PeriodicFamily(), PeriodicFamilyId, PF_ACTINIDE, PF_ALKALI, PF_ALKALINE, PF_COUNT, PF_HALOGEN (+9 more)

### Community 93 - "Evaluator.cpp"
Cohesion: 0.19
Nodes (16): GetBasis(), GetBasisBatch(), GetBasisDerivatives(), GetChargeDensity(), GetChargeDensityDerivatives(), GetDensityLike(), GetDensityLikeDerivatives(), GetFukui() (+8 more)

### Community 94 - "GuiMD"
Cohesion: 0.05
Nodes (28): GuiMD, agv, atoms, bandState, bandWhy, base, blocked, conserved (+20 more)

### Community 95 - "WinProp.cpp"
Cohesion: 0.06
Nodes (17): Agave::OpenInputFile(), Model, QM, System, Viewer, WinGeo, WinPlot, WinQM (+9 more)

### Community 96 - "OptSnapshot"
Cohesion: 0.09
Nodes (20): OptSnapshot, axes, converged, cycle, done, energy, max_disp, max_force (+12 more)

### Community 97 - "RtResults"
Cohesion: 0.06
Nodes (29): RtChart, Series, color, name, x, y, xName, RtResults (+21 more)

### Community 98 - "SpinCSF.cpp"
Cohesion: 0.12
Nodes (21): Expansion, SpinCSF::Apply(), SpinCSF::Build(), SpinCSF::Determinants(), SpinCSF::HasMultiplet(), SpinCSF::MaxAsymmetry(), SpinCSF::MultipletFromName(), SpinCSF::MultipletName() (+13 more)

### Community 99 - "Lex"
Cohesion: 0.17
Nodes (18): B(), Find(), Fold(), InputKeywords(), IsNumber(), Lex(), Put(), Reader (+10 more)

### Community 100 - "PlotLayer"
Cohesion: 0.08
Nodes (23): WinPlot::CutLayer(), PlotLayer, autoscale, channel, cmap, color, field, initial (+15 more)

### Community 101 - "Array"
Cohesion: 0.13
Nodes (16): Array, Array::Add(), Array::Array(), Array::Copy(), dim, Array::Fill(), Array::Scale(), Array::SetValue() (+8 more)

### Community 102 - "PropagatorSettings"
Cohesion: 0.15
Nodes (20): PropagatorPlan, proton_orbitals, routes, states, PropagatorSettings, block_read, routes, values (+12 more)

### Community 103 - "FitOnResize"
Cohesion: 0.33
Nodes (3): FitOnResize, fit, TableFit

### Community 104 - "Agave"
Cohesion: 0.09
Nodes (15): Agave, input_file, program_name, qm, status, sys, WinGeo::Take(), SelectHydrogens() (+7 more)

### Community 105 - "Set"
Cohesion: 0.08
Nodes (8): Set, basname, elname, is_neighbor, ll, nco, shell, ul

### Community 106 - "FockKet"
Cohesion: 0.13
Nodes (13): FockKet, alpha, beta, determinants, ket, nalpha, nbeta, two_s (+5 more)

### Community 107 - "StaticReport"
Cohesion: 0.14
Nodes (13): StaticObservable, error, name, status, tol, unit, value, StaticReport (+5 more)

### Community 109 - ".RunInternal"
Cohesion: 0.14
Nodes (16): AuditSectorSums(), BuildSpinDiagnostics(), DetermineFrozenCore(), FinalizeDiagnostics(), FrozenCoreForZ(), GapProxy(), MPPT::MPPT(), OccupationsAreIntegral() (+8 more)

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
Cohesion: 0.11
Nodes (17): Viewer, alpha, delta, delta_origin, mu, origin, public, td (+9 more)

### Community 114 - "Vibrations"
Cohesion: 0.10
Nodes (15): q_dummy(), Vibrations, depol_p, depol_u, failure, frequency, intensity, mass (+7 more)

### Community 116 - "LOLOI"
Cohesion: 0.20
Nodes (3): LOI, LOLOI, loi

### Community 117 - "Plotter.h"
Cohesion: 0.16
Nodes (10): Matrix, System, Agave, Grid, Surface, SurfaceFieldData, Basis, Grid (+2 more)

### Community 118 - "Parameter.h"
Cohesion: 0.11
Nodes (15): Array, System, Agave, QString, QWidget, Engine, Array, Basis (+7 more)

### Community 119 - "vector"
Cohesion: 0.12
Nodes (15): MPPT::LastDiagnostics(), MP2Diagnostics, audit_pass, below_warning, certified, completed, correlation, energy (+7 more)

### Community 120 - "WinPlot.cpp"
Cohesion: 0.08
Nodes (28): ColourSpeciesForField(), WinPlot::CurrentField(), WinPlot::DensityChannel(), WinPlot::DescribeFields(), WinPlot::DescribeFrames(), WinPlot::DescribeLayers(), WinPlot::DescribeResponse(), WinPlot::HasPhaseLegend() (+20 more)

### Community 121 - "GuiPropagator.cpp"
Cohesion: 0.15
Nodes (12): Create(), Finished(), FoldOf(), Go(), Idle(), Label(), Running(), Save() (+4 more)

### Community 122 - "Repolish"
Cohesion: 0.07
Nodes (25): Criterion, adft_only, key, name, CriterionApplies(), CritState, CRIT_CERTIFIED, CRIT_INFO (+17 more)

### Community 123 - "Viewer.h"
Cohesion: 0.14
Nodes (9): Agave, AtomVisible(), Plotter, SelectedAtoms(), SetSelection(), System, Viewer::DrawStrings(), Viewer::wheelEvent() (+1 more)

### Community 124 - "Surface::Compute"
Cohesion: 0.12
Nodes (8): Surface::BuildFukui(), Surface::BuildInducedDensity(), Surface::BuildPairField(), Surface::CacheKey(), Surface::Compute(), Surface::IsNonNegativeField(), Filled(), HasDensity()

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
Cohesion: 0.14
Nodes (15): Drift, def, edit, key, limit, state, value, Field (+7 more)

### Community 129 - "SQEO"
Cohesion: 0.23
Nodes (6): SQEO, id, set, SQEO::SQEO(), tqp, type

### Community 130 - "PropagatorLehmann.cpp"
Cohesion: 0.07
Nodes (50): Act(), AOShellsCoverBasis(), BuildSector(), CanonicalOrthogonalization(), Dot(), Key, LehmannTolerances, hermiticity (+42 more)

### Community 131 - "GuiInput.cpp"
Cohesion: 0.14
Nodes (35): ApplyMany(), ApplyOpt(), Check(), CheckSemantics(), CheckSyntax(), Current(), CurrentText(), Dir() (+27 more)

### Community 132 - "TdResults"
Cohesion: 0.08
Nodes (23): TdResults, axis, chart, checks, gamma, ionization, it, list (+15 more)

### Community 133 - "KD"
Cohesion: 0.23
Nodes (4): KD, a, b, KD::KD()

### Community 134 - "vector"
Cohesion: 0.09
Nodes (25): Integrator, Matrix, Set, Structure, Structure, DeltaSCF, QM, Basis (+17 more)

### Community 135 - "PII.h"
Cohesion: 0.23
Nodes (7): Basis, Integrator, Matrix, PII, sys, Species, System

### Community 136 - "map"
Cohesion: 0.12
Nodes (12): QM, Agave, QDialog, QString, map, Engine, NoseHoover, Gradient (+4 more)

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
Nodes (23): InputModel, basis, gas, geometry_format, geometry_path, grid, grid_block, has_geometry (+15 more)

### Community 142 - "LCKDC"
Cohesion: 0.22
Nodes (4): KDC, LCKDC, kdc, weight

### Community 143 - "MDSettings"
Cohesion: 0.06
Nodes (28): JobManager::JobManager(), MDSettings, a1, a2, chain, dispersion, drift_fail, drift_min_ps (+20 more)

### Community 146 - ".PrepareForSCF"
Cohesion: 0.16
Nodes (5): System::QuantumHydrogenOwners(), ExistingFile(), FindAuxiliaryLibrary(), SiblingFile(), System::System()

### Community 147 - "IRC.cpp"
Cohesion: 0.10
Nodes (39): Apply(), Block(), Complement(), cosine(), dot(), Down(), Internal(), IRCSettings (+31 more)

### Community 148 - ".PrepareForSCF"
Cohesion: 0.11
Nodes (13): SCF::StoreWorkingFock(), SCF::SCF(), ExcitedStates, c, dipole, nbas, no, nv (+5 more)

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
Cohesion: 0.08
Nodes (21): Panel, agv, body, cancel, choices, editors, enable, fock (+13 more)

### Community 155 - "GuiCriteria.h"
Cohesion: 0.19
Nodes (12): Agave, Group, Acceleration, Certification, Convergence, GMatrix, Limits, Method (+4 more)

### Community 156 - "Cells"
Cohesion: 0.11
Nodes (8): Cells, agv, items, locked, panel, readOnly, used, wide

### Community 157 - ".ReadState"
Cohesion: 0.10
Nodes (22): Agave::ReadFile(), BasisRecord, atomic_number, name, shell, type, Checkpoint, CollectBasisRecords() (+14 more)

### Community 158 - "RouteDefinition"
Cohesion: 0.10
Nodes (19): RouteDefinition, enabled, equivalent_route, final_nalpha, final_nbeta, final_two_s, id, initial_state (+11 more)

### Community 159 - "JobManager.cpp"
Cohesion: 0.35
Nodes (5): SpinNumberMap(), SpinWordMap(), TypeNumberMap(), TypeWordMap(), UpperAscii()

### Community 160 - "ConceptualSet"
Cohesion: 0.10
Nodes (17): ConceptualSet, A, delta_ok, e_minus, e_plus, energy, eps_homo, eps_lumo (+9 more)

### Community 164 - "iostream"
Cohesion: 0.06
Nodes (17): ADPT::ADPT(), Basis::Basis(), CFP::CFP(), QMEngine::QMEngine(), Hessian::Hessian(), Species, OPT::OPT(), PII::PII() (+9 more)

### Community 165 - "ModelHessian.cpp"
Cohesion: 0.23
Nodes (10): Distance(), HessianModel, Baker, Fischer, Lindh, Unity, ModelForceConstants(), ModelHessian() (+2 more)

### Community 166 - "AuditRow"
Cohesion: 0.33
Nodes (6): AuditRow, count_mismatch, counting_error, pass, sector, sector_sum_error

### Community 168 - "MPPT.cpp"
Cohesion: 0.05
Nodes (14): MPPT::CancellationRequested(), MPPT::Enabled(), MPPT::LastEnergy(), MPPT::LastRoute(), MPPT::LastRunCertified(), MPPT::LastRunCompleted(), MPPT::LastStatus(), MPPT::RequestCancel() (+6 more)

### Community 169 - "LehmannResult"
Cohesion: 0.11
Nodes (19): LehmannResult, basis_functions, covariant_sum_rule_error, dropped, hamiltonian_asymmetry, max_pole_error, max_residual, max_s2_variance (+11 more)

### Community 170 - "Cells::Item"
Cohesion: 0.13
Nodes (11): Cells::Item, all, check, def, edit, error, key, mark (+3 more)

### Community 171 - "Keyword"
Cohesion: 0.08
Nodes (24): IsOn(), Keyword, aliases, allowed, default_value, dependency, group, help (+16 more)

### Community 173 - "GuiMD.cpp"
Cohesion: 0.14
Nodes (8): Card(), GuiMD::Launch(), GuiMD::Read(), GuiMD::Refresh(), GuiMD::Running(), GuiMD::GuiMD(), Label(), State()

### Community 174 - "WinADPT"
Cohesion: 0.04
Nodes (34): Agave, WinADPT::Finish(), WinADPT::Join(), WinADPT::ShowStage(), WinADPT::Stop(), QM, WinADPT, after (+26 more)

### Community 175 - "WinGeo::DeleteAtom"
Cohesion: 0.29
Nodes (3): WinGeo::ChangeCoordinates(), WinGeo::ChangeUnits(), WinGeo::DeleteAtom()

### Community 176 - "BohrToAngstrom"
Cohesion: 0.12
Nodes (10): BohrToAngstrom(), DegreeToRadian(), RadianToDegree(), WinGeo::ExportBatchInput(), WinGeo::FixSelection(), WinGeo::GeometryChanged(), WinGeo::RefreshAxes(), WinGeo::ScanSelection() (+2 more)

### Community 178 - "Field"
Cohesion: 0.14
Nodes (6): AllBasisScope, saved, Field, g, scopes, species

### Community 179 - "GuiReflow.cpp"
Cohesion: 0.14
Nodes (4): Reflow::Break(), Reflow::minimumSize(), Reflow::~Reflow(), Reflow::sizeHint()

### Community 183 - "MP2Configuration"
Cohesion: 0.12
Nodes (17): MP2Configuration, amplitude_export_threshold, amplitude_nonperturbative, amplitude_warning, contact_tolerance, counting_tolerance, denominator_warning, denominator_zero (+9 more)

### Community 186 - "GuiBand.cpp"
Cohesion: 0.36
Nodes (3): Agave, FileActions(), QMenu

### Community 188 - "GM"
Cohesion: 0.15
Nodes (12): GM, GM::Copy(), GM::Kind(), GM::LeftOrder(), GM::Order(), order_left, order_right, GM::Print() (+4 more)

### Community 189 - ".OneParticleMatrix"
Cohesion: 0.11
Nodes (6): ReadMatrix(), WriteMatrix(), Gradient::EvaluateADFTThreeCenterDerivative(), RTADFT::RestoreReference(), RTADFT::StoreReference(), Species::EvaluateDipoleMatrices()

### Community 191 - "Symmetry.cpp"
Cohesion: 0.28
Nodes (4): Symmetry::HasI(), Symmetry::PointGroup(), mulliken, Symmetry::Symmetry()

### Community 194 - "SCF.cpp"
Cohesion: 0.05
Nodes (40): CopyTextFile(), SCF::ClearWorkingFockHistory(), SCF::Converged(), SCF::Cycle(), SCF::DensityError(), SCF::DensityHistory(), SCF::DensityTolerance(), SCF::DIISEnabled() (+32 more)

### Community 197 - "string"
Cohesion: 0.15
Nodes (24): AddPair(), AddSingles(), CrossSpecies(), DistinguishableChannel(), ExcitationText(), ExportAmplitude(), Flags(), FlattenShells() (+16 more)

### Community 199 - "DispersionD3"
Cohesion: 0.06
Nodes (21): DispersionD2, c6, DispersionD2::DispersionD2(), error, radius, s6, D3C6(), D3Count() (+13 more)

### Community 201 - "Becke"
Cohesion: 0.12
Nodes (9): Becke, derivative_partition_product, derivative_product_jacobian, derivative_radius, derivative_radius_jacobian, derivative_sum_jacobian, derivative_workspace_atoms, BeckeCutoff3() (+1 more)

### Community 203 - "Row"
Cohesion: 0.15
Nodes (15): changed, onStale, Cells::Refresh(), Row, def, help, key, kind (+7 more)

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

### Community 210 - "Bessel"
Cohesion: 0.15
Nodes (4): Bessel, nztab, SKMSTab, Matrix

### Community 214 - "StaticOrbitalRow"
Cohesion: 0.14
Nodes (14): StaticOrbitalRow, bad, base, beyond, block, energy, error, first (+6 more)

### Community 215 - "WinGeo::WinGeo"
Cohesion: 0.13
Nodes (6): AtomDrawIcon(), WinGeo::AddAtomStart(), WinGeo::CancelSelection(), LineIcon(), TitleCase(), WinGeo::WinGeo()

### Community 216 - "RTADFT"
Cohesion: 0.06
Nodes (27): RTADFT::Setup(), RTADFT::Step(), RTADFT, energy_tolerance, field_amplitude, field_coupling_energy, field_free_energy, field_type (+19 more)

### Community 217 - ".Prepare"
Cohesion: 0.17
Nodes (4): JobManager::Run(), RTADFT::RTADFT(), AttosecondToAU(), WinRT::Setup()

### Community 218 - "XcPart"
Cohesion: 0.12
Nodes (16): XcPart, ec, ec_pair, ec_same_species, epc_energy, epc_species, ex, ex_species (+8 more)

### Community 219 - ".Prepared"
Cohesion: 0.17
Nodes (3): WinRT::Propagate(), WinRT::Step(), WinRT::Stop()

### Community 220 - "NoseHoover"
Cohesion: 0.12
Nodes (10): NoseHoover::Energy(), NoseHoover, dof, heat, kT, length, omega, Q (+2 more)

### Community 221 - "GradPart"
Cohesion: 0.15
Nodes (12): GradPart, basis_derivative_values, g, grid_points, lc, le, lx, tcommon (+4 more)

### Community 222 - "CycleChart"
Cohesion: 0.05
Nodes (22): CycleChart::Describe(), TelemetryPanel::Clear(), CycleChart, band, decades, has_reference, marks, reference (+14 more)

### Community 223 - "FreqRun"
Cohesion: 0.13
Nodes (11): FreqRun, attempt, engine, failure, fixed, good, hs, retry (+3 more)

### Community 224 - "Model"
Cohesion: 0.13
Nodes (11): Agave, Atom, Model, agv, crs, drawmol, Model::Model(), mol (+3 more)

### Community 225 - "string"
Cohesion: 0.18
Nodes (10): BlockCycle(), CopyFile(), Exists(), Notable(), Number(), Quote(), Safe(), Split() (+2 more)

### Community 226 - "GeometryFrame"
Cohesion: 0.17
Nodes (11): GeometryFrame, accepted, achieved, cycle, energy, opt_converged, reason, scan_point (+3 more)

### Community 228 - "GuiRadial.cpp"
Cohesion: 0.14
Nodes (17): At(), Create(), Describe(), Rows(), Series, name, style, tone (+9 more)

### Community 230 - "QMEngine"
Cohesion: 0.15
Nodes (7): QMEngine::LastSCFCycles(), QMEngine::Natom(), QMEngine, input_residual, qm, stale, warm_start

### Community 231 - "GridResults"
Cohesion: 0.10
Nodes (13): AllBasisScope, saved, GridResults, angular, cancelled, l2, orbitals, radial (+5 more)

### Community 233 - "TDOptions"
Cohesion: 0.20
Nodes (9): TDOptions, alpha_tol, max_iter, nstates, ortho_tol, progress, tda, tolerance (+1 more)

### Community 234 - ".LaunchRun"
Cohesion: 0.21
Nodes (5): WinSCF::Go(), WinSCF::ShutdownWorker(), WinSCF::Step(), WinSCF::Stop(), WinSCF::StopAndWait()

### Community 236 - "CoordPlot"
Cohesion: 0.22
Nodes (6): CoordPlot, canvas, edit, filled, scanning, steps

### Community 237 - "WinSCF.h"
Cohesion: 0.20
Nodes (9): Agave, QButtonGroup, QComboBox, QDialog, QDoubleSpinBox, QLabel, QM, QSpinBox (+1 more)

### Community 238 - "DenominatorRow"
Cohesion: 0.17
Nodes (11): DenominatorRow, amplitude_norm, count_below_ten_warning, count_below_warning, count_total, count_zero, maximum_amplitude, min_excitation (+3 more)

### Community 239 - "PairRow"
Cohesion: 0.17
Nodes (11): PairRow, channel, energy, model, occupied_a, occupied_b, sector, species_a (+3 more)

### Community 242 - "Bar"
Cohesion: 0.24
Nodes (6): Bar, parts, Part, name, tone, value

### Community 243 - "CFunctional.cpp"
Cohesion: 0.32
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

### Community 247 - ".LoadSelectors"
Cohesion: 0.10
Nodes (15): AutoViewRange, high, low, negative, positive, valid, SuggestView(), WinPlot::BuildPlot() (+7 more)

### Community 248 - "WinADPT::ComputeConceptual"
Cohesion: 0.21
Nodes (4): WinADPT::ComputeConceptual(), WinADPT::ComputeOrbital(), WinADPT::ComputePolarizability(), WinADPT::Refusal()

### Community 249 - "SpinRow"
Cohesion: 0.18
Nodes (11): SpinRow, contamination, model, ms, nalpha, nbeta, species, status (+3 more)

### Community 250 - "GuiCut.cpp"
Cohesion: 0.15
Nodes (7): CutCanvas::Area(), CutCanvas::CutCanvas(), CutPanel::CutPanel(), Agave, QString, QWidget, Tell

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

### Community 258 - "WinProp.h"
Cohesion: 0.14
Nodes (9): Agave, Curve, GuiSection, QLabel, QM, QPushButton, QSpinBox, QTableWidget (+1 more)

### Community 261 - "GuiMD.h"
Cohesion: 0.29
Nodes (5): Agave, CycleChart, QComboBox, QProcess, QPushButton

### Community 262 - "Energy"
Cohesion: 0.29
Nodes (7): Energy, cycle, opt, point, run, stage, values

### Community 263 - "MP2Algebra.h"
Cohesion: 0.50
Nodes (5): Distinguishable(), Integral(), SameSpinFullOrdered(), SameSpinUnique(), TransitionIndex()

### Community 264 - "WinSpecies::WinSpecies"
Cohesion: 0.12
Nodes (13): WinSpecies::ApplyHydrogenSelection(), WinSpecies::ClearHydrogenSelection(), WinSpecies::CommitBasisText(), WinSpecies::Default(), WinSpecies::RefreshHydrogenCenters(), WinSpecies::SelectAllHydrogens(), WinSpecies::ShowBasis(), WinSpecies::SyncMultiplet() (+5 more)

### Community 266 - "TelemetrySnapshots.h"
Cohesion: 0.17
Nodes (9): AngularSnapshot, done, failing, failure, max_error, ok, stage, terms (+1 more)

### Community 268 - "Modal"
Cohesion: 0.12
Nodes (13): Modal, act, acted, delay, forced, limit, miss, seen (+5 more)

### Community 270 - "LehmannResult"
Cohesion: 0.05
Nodes (39): LehmannModel, core_energy, g, h, norb, s, LehmannPole, amplitude (+31 more)

### Community 271 - ".ShiftValue"
Cohesion: 0.17
Nodes (4): ResponseEigenvalue(), Bessel::Bessel(), Matrix::Matrix(), Symmetry::InerceMatrix()

### Community 272 - "PRFO"
Cohesion: 0.19
Nodes (9): OPT::Setup(), PRFO, direction, follow, followed_eigenvalue, negative, SymmetricEigen(), UpdateMSP() (+1 more)

### Community 273 - "WinProp::WinProp"
Cohesion: 0.17
Nodes (4): WinProp::SyncSelectors(), FitTabs(), WinProp::AddAngular(), WinProp::WinProp()

### Community 276 - "InversionSolver"
Cohesion: 0.33
Nodes (6): InversionSolver, Cholesky, EVD, LU, QR, SVD

### Community 278 - ".tr"
Cohesion: 0.20
Nodes (3): WinAngular::EvaluationFinished(), WinAngular::LoadedCheckpoint(), WinAngular::WinAngular()

### Community 279 - "Evaluator.h"
Cohesion: 0.43
Nodes (6): Basis, Matrix, Set, Species, Spin, System

### Community 281 - "Entry"
Cohesion: 0.29
Nodes (5): Entry, dimensions, fock, residual, weights

### Community 282 - "GuiCriteria.cpp"
Cohesion: 0.22
Nodes (3): Cells::Cells(), Cells::MarkUsed(), Thresholds()

### Community 283 - "FieldType"
Cohesion: 0.50
Nodes (4): FieldType, FIELD_GAUSSIAN, FIELD_KICK, FIELD_NONE

### Community 285 - "Saved"
Cohesion: 0.29
Nodes (5): SemiGuard, Saved, c, e, sp

### Community 287 - "ADFT.h"
Cohesion: 0.60
Nodes (3): QM, System, Vector

### Community 288 - "Grid"
Cohesion: 0.23
Nodes (8): Cell(), WinAngular::Render(), Empty(), F6(), Fit(), FriendlyName(), Grid(), Say()

### Community 291 - "ResultTable"
Cohesion: 0.14
Nodes (11): QM, ResultBlock, name, opt_cycle, scan_point, scf_run, text, ResultTable (+3 more)

### Community 292 - "Step"
Cohesion: 0.17
Nodes (12): Step, dmu, energy, field, fockRms, herm, idem, imag (+4 more)

### Community 293 - "ShellRef"
Cohesion: 0.40
Nodes (4): ShellRef, offset, r, shell

### Community 294 - "Key"
Cohesion: 0.33
Nodes (6): Key, def, key, label, note, options

### Community 296 - "TeXSection"
Cohesion: 0.22
Nodes (9): Belongs(), HasColumn(), TeXSection, TEX_ANGULAR, TEX_CONDITIONS, TEX_OPT, TEX_PROPERTIES, TEX_SCF (+1 more)

### Community 299 - "Kind"
Cohesion: 0.50
Nodes (4): Kind, Angle, Dihedral, Distance

### Community 305 - "CutCanvas"
Cohesion: 0.13
Nodes (19): CutCanvas, contours, cursor, data, CutPanel, canvas, close, contours (+11 more)

### Community 306 - "Surface"
Cohesion: 0.08
Nodes (5): Surface::BuildLocalPotential(), Surface::FinalizeField(), ExternalPotentialAtPoint(), FittedCoulombPotentialOnGrid(), Surface::Surface()

### Community 307 - "Point"
Cohesion: 0.50
Nodes (4): Point, e, x, y

### Community 308 - ".LoadColourMap"
Cohesion: 0.33
Nodes (4): EyeIcon(), PaletteGradient(), PaletteIcon(), SwatchIcon()

### Community 311 - "Fixed"
Cohesion: 0.50
Nodes (4): Fixed, method, name, text

### Community 312 - "Kind"
Cohesion: 0.50
Nodes (4): Kind, Bool, Num, Pick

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

### Community 322 - "FrozenOrbitalRow"
Cohesion: 0.40
Nodes (5): FrozenOrbitalRow, energy, index, species, spin

### Community 330 - "LocalDescriptors"
Cohesion: 0.33
Nodes (6): LocalDescriptors, gradient, pauli, rho, tau, weizsaecker

### Community 343 - "Option"
Cohesion: 0.33
Nodes (6): Option, help, key, name, ready, value

### Community 345 - "SQO.h"
Cohesion: 0.33
Nodes (5): LCSumKDC, SQC, SQEO, SumSQC, Tag

### Community 403 - "Kind"
Cohesion: 0.25
Nodes (9): Make(), Primitive, atom, axis, Kind, Bend, Dihedral, LinearBend (+1 more)

## Knowledge Gaps
- **2665 isolated node(s):** `work`, `qm`, `sys`, `method`, `orthonormality_tolerance` (+2660 more)
  These have ≤1 connection - possible missing edges or undocumented components. (Counts symbols only; 3900 node(s) total have ≤1 connection when file, concept and rationale nodes are included.)
- **150 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `SCF` connect `SCF` to `PropagatorLehmann.cpp`, `OPT`, `Gradient::EvaluateAnalytical`, `Parameter.h`, `Gradient`, `vector`, `WinRT`, `ThermalOccupations`, `SCF::Step`, `.PrepareForSCF`, `Species`, `System`, `WinFreq::Compute`, `QM`, `fstream`, `.ReadState`, `RelaxedScan`, `OPT::Step`, `iostream`, `.InputText`, `MPPT.cpp`, `JobManager::Load`, `Block`, `SCF::WriteHydrogenReports`, `Matrix.h`, `ClusterResult`, `.ActiveSpinBlocks`, `NMR.cpp`, `SCF.cpp`, `.Run`, `DFT`, `.OnSnapshot`, `Observatory.cpp`, `WinProp::Evaluate`, `RTADFT`, `.Prepare`, `WinProp.cpp`, `Lex`, `QMEngine`, `.LaunchRun`, `.RunInternal`, `WinADPT::ComputeConceptual`, `GuiPropagator.cpp`, `.Finish`?**
  _High betweenness centrality (0.116) - this node is a cross-community bridge._
- **Are the 57 inferred relationships involving `SCF` (e.g. with `.EvaluateLocalFunctionalExplicitGradient()` and `.Conceptual()`) actually correct?**
  _`SCF` has 57 INFERRED edges - model-reasoned connections that need verification._
- **What connects `work`, `qm`, `sys` to the rest of the system?**
  _2665 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `SCF` be split into smaller, more focused modules?**
  _Cohesion score 0.011494252873563218 - nodes in this community are weakly interconnected._
- **Why does `Species` connect `Species` to `vector`, `ThermalOccupations`, `.PrepareForSCF`, `SCF::Step`, `.PrepareForSCF`, `Species`, `PBC`, `Basis`, `iostream`, `.InputText`, `.CoreMatrixDerivatives`, `Block`, `SCF::WriteHydrogenReports`, `Matrix.h`, `.OneParticleMatrix`, `.ActiveSpinBlocks`, `RTADFT`, `Lex`, `.RunInternal`, `Parameter.h`, `Surface::Compute`?**
  _High betweenness centrality (0.054) - this node is a cross-community bridge._
- **Are the 38 inferred relationships involving `System` (e.g. with `.EvaluateMinMaxDiagnostics()` and `.ParticleBindingEnergy()`) actually correct?**
  _`System` has 38 INFERRED edges - model-reasoned connections that need verification._
- **Should `WinPlot` be split into smaller, more focused modules?**
  _Cohesion score 0.015493623051487954 - nodes in this community are weakly interconnected._