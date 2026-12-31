# Graph Report - src  (2026-12-31)

## Corpus Check
- 276 files · ~325,363 words
- Verdict: corpus is large enough that graph structure adds value.
- Unclassified: 10 file(s) not represented in the graph (top: .pro 2, .xyz 2, (none) 1)

## Summary
- 7863 nodes · 17037 edges · 406 communities (256 shown, 150 thin omitted)
- Extraction: 85% EXTRACTED · 15% INFERRED · 0% AMBIGUOUS · INFERRED: 2601 edges (avg confidence: 0.85)
- Token cost: 0 input · 0 output

## Graph Freshness
- Built from commit: `21e14462`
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
- .ActiveSpinBlocks
- WinTDDFT
- TelemetryPanel
- FrameChrome.cpp
- JobManager::Run
- Shell
- WinProp
- .PrepareForSCF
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
- map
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
- Viewer
- Matrix
- Observatory.h
- LCGM
- ScanAxis
- Tag
- EnergyGradient
- PeriodicFamilyId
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
- .RunInternal
- MD.cpp
- MP2Snapshot
- Harmonic.cpp
- .RebuildLayers
- Vibrations
- LOI
- LOLOI
- DeltaSCFRow
- WinTDDFT::Compute
- vector
- WinPlot.cpp
- Create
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
- Parameter.h
- WinPlot::WinPlot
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
- Group
- Cells
- .ReadState
- RouteDefinition
- JobManager.cpp
- ConceptualSet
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
- AllBasisScope
- GuiReflow.cpp
- MP2Configuration
- Agave.cpp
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
- Theme.cpp
- WinProp::Evaluate
- build_batch.sh
- build_gui.sh
- CLAUDE.md
- StaticOrbitalRow
- WinGeo::RefreshPalette
- RTADFT
- ClusterResult
- IRCSettings
- .Prepared
- NoseHoover
- LehmannState
- .tr
- FreqRun
- Model
- string
- GeometryFrame
- Surface::BuildLocalPotential
- GuiRadial.cpp
- QMEngine
- GridResults
- WinAngular.h
- ClusterRegion
- RunIRC
- CoordPlot
- CFP.h
- DenominatorRow
- PairRow
- SciField
- CFunctional.cpp
- Row
- EquationImage
- WinFreq.cpp
- .LoadSelectors
- WinADPT::ComputeConceptual
- SpinRow
- GuiPropagator.h
- XFunctional.cpp
- SectorRow
- ChannelRow
- .Finish
- TimerRow
- DecimalPoint
- Basis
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
- OPT::Step
- Cells::Refresh
- .CaptureGeometry
- FitTabs
- InversionSolver
- WinFreq::Compute
- .tr
- Point
- AllBasisScope
- GuiCriteria.cpp
- FieldType
- .Step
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
- Acc
- CutCanvas
- Surface
- Field
- .LoadColourMap
- Fixed
- Preview
- Set
- GuiSection.h
- GradientTermStatus
- font
- GradientShellRef
- ADFT
- ClusterPair
- FrozenOrbitalRow
- ClusterSweep
- EsTranslator
- .Analyze
- DFT::~DFT
- Go
- LocalDescriptors
- impl
- Option
- Page
- Kind
- NumberItem
- RTADFT.h
- GuiMD::Finished
- System.cpp

## God Nodes (most connected - your core abstractions)
1. `SCF` - 465 edges
2. `WinPlot` - 256 edges
3. `Species` - 203 edges
4. `System` - 184 edges
5. `TelemetryPanel` - 146 edges
6. `Plotter` - 124 edges
7. `OPT` - 120 edges
8. `JobManager` - 109 edges
9. `WinGeo` - 105 edges
10. `WinProp` - 100 edges

## Surprising Connections (you probably didn't know these)
- `TelemetryPanel::TelemetryPanel()` --calls--> `recompute`  [INFERRED]
  Observatory.cpp → Observatory.h
- `Viewer::SetObservatoryTheme()` --calls--> `QColor`  [INFERRED]
  Viewer.cpp → WinPlot.h
- `WinGeo::Update()` --calls--> `layout`  [INFERRED]
  WinGeo.cpp → WinProp.h
- `WinSCF::OpenTheoryDialog()` --calls--> `accepted`  [INFERRED]
  WinSCF.cpp → RunArchive.h
- `WinRT::WinRT()` --calls--> `text`  [INFERRED]
  WinRT.cpp → RunArchive.h

## Import Cycles
- None detected.

## Communities (406 total, 150 thin omitted)

### Community 0 - "SCF"
Cohesion: 0.01
Nodes (131): SCF, active_mixing, adft_fit_pass, adft_minmax_pass, block_residual_pass, certification_mode, certified, checkpoint_timing_rows (+123 more)

### Community 1 - "WinPlot"
Cohesion: 0.02
Nodes (122): Agave, WinPlot::LiveEvery(), WinPlot::ShowBoxInfo(), WinPlot::ShowReasons(), CutPanel, GuiSection, PlotFrame, bytes (+114 more)

### Community 2 - "Species"
Cohesion: 0.02
Nodes (99): Array, Basis, ComplexMatrix, Species::FockFromCore(), ECP, Matrix, Species, auxis (+91 more)

### Community 3 - "OPT"
Cohesion: 0.03
Nodes (52): SetOpt(), OPT::Converged(), OPT::LastReason(), OPT::Move(), OPT::Stopped(), OPT, armijo, constraints (+44 more)

### Community 4 - "GuiDriver.cpp"
Cohesion: 0.25
Nodes (12): Capture(), Clean(), Find(), FindItem(), FindTab(), GuiDriver::DumpUI(), GuiDriver::Run(), OpenCheckpoint() (+4 more)

### Community 5 - "Parameter.h"
Cohesion: 0.14
Nodes (12): GAPP::NumberOfHoles(), GAPP::NumberOfParticles(), GAPP, GAPP::GAPP(), last_cycles, last_dw, last_residual, last_z (+4 more)

### Community 6 - "Gradient"
Cohesion: 0.09
Nodes (13): Gradient::BuildTermStatus(), Gradient::IsComplete(), Gradient::NuclearRepulsion(), Gradient::Refused(), Gradient, complete, gi, gradient (+5 more)

### Community 7 - "MD"
Cohesion: 0.09
Nodes (19): MD::Temperature(), MD, bath, coupling, dof, engine, first, g (+11 more)

### Community 8 - "Symmetry"
Cohesion: 0.07
Nodes (26): Basis, LOLOI, Matrix, Structure, Symmetry, distanceMatrix, gen, genname (+18 more)

### Community 9 - "WinSCF"
Cohesion: 0.03
Nodes (53): Agave, WinSCF::FlushView(), WinSCF::Go(), WinSCF::LoadedCheckpoint(), WinSCF::ResetForNewGeometry(), WinSCF::SaveResults(), WinSCF::Setup(), WinSCF::ShutdownWorker() (+45 more)

### Community 11 - "Structure"
Cohesion: 0.10
Nodes (4): Structure, atom, Symmetry::GASE(), AngstromToBohr()

### Community 12 - "WinRT"
Cohesion: 0.04
Nodes (43): Agave, WinRT::KickEdited(), WinRT::Missing(), WinRT::SaveField(), WinRT::SaveTrace(), WinRT::Signature(), WinRT::SyncField(), QM (+35 more)

### Community 13 - "ThermalOccupations"
Cohesion: 0.07
Nodes (19): SCF::Guess(), SCF::MerminEnabled(), SCF::MerminEnsembleName(), SCF::ParticleError(), Species, ThermalOccupations, chemical_potential, Ensemble (+11 more)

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
Cohesion: 0.06
Nodes (10): SCF::AufbauWarning(), SCF::ConfigureDIIS(), SCF::HalfFilledWarning(), SCF::MerminTemperature(), SCF::NewOccupations(), SCF::Retry(), SCF::SeekConvergence(), SCF::SmearNow() (+2 more)

### Community 20 - "WinOPT"
Cohesion: 0.06
Nodes (20): Agave, WinOPT::SaveResults(), WinOPT::SetGraphical(), WinOPT::Setup(), WinOPT::Start(), WinOPT::Stop(), QM, WinOPT (+12 more)

### Community 21 - "Species"
Cohesion: 0.04
Nodes (19): SCF::MaximumBlockResidualRMS(), SCF::WriteEnergyTermTimingReport(), SCF::WriteHydrogenReports(), AddCoulombBlock(), AddExchangeBlock(), Species::EnsureSchwarzBounds(), Species::NewMOs(), Species::SelfCoulombEnergy() (+11 more)

### Community 22 - "System"
Cohesion: 0.02
Nodes (43): Basis, Integrator, Matrix, Species, Structure, Symmetry, System, active_epc_functional (+35 more)

### Community 23 - "ADFT"
Cohesion: 0.05
Nodes (38): ADFT, ec, ec_pair, ec_same_species, epc_available, epc_energy, epc_functional_name, epc_species (+30 more)

### Community 24 - "Viewer.cpp"
Cohesion: 0.06
Nodes (21): width, Arrow(), Viewer::ChangeTags(), Viewer::DrawLegend(), Viewer::DrawMoments(), Viewer::FitToScene(), Viewer::initializeGL(), Viewer::keyPressEvent() (+13 more)

### Community 25 - "MulticomponentDIIS"
Cohesion: 0.05
Nodes (25): BuildResidual(), MulticomponentDIIS::Enabled(), MulticomponentDIIS::HistorySize(), MulticomponentDIIS::LastCoefficients(), MulticomponentDIIS::LastConditionProxy(), MulticomponentDIIS::LastMaxCoefficient(), MulticomponentDIIS::LastStatus(), MulticomponentDIIS::Reset() (+17 more)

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
Nodes (22): Hessian, asymmetry, dalpha, dipole_derivatives, dmu, e0, engine, evaluations (+14 more)

### Community 30 - "WinGeo"
Cohesion: 0.04
Nodes (38): Agave, WinGeo::ShowSelection(), QAction, QCheckBox, QComboBox, QHideEvent, QLabel, QLineEdit (+30 more)

### Community 32 - "Reflow"
Cohesion: 0.11
Nodes (6): Create(), GuiReflow::Rewrap(), Reflow, ends, items, stretches

### Community 33 - "Basis"
Cohesion: 0.07
Nodes (17): AgavePackagedBasisPath(), AgavePositronBasisPath(), Basis, mol, nco, nuclear_basis_hash, proton_template_hash, set (+9 more)

### Community 34 - "JobManager"
Cohesion: 0.02
Nodes (84): JobManager, adpt_orbitals, adpt_polar, adpt_requested, adpt_spin, adpt_type, angular_degeneracy_tol, angular_grid_tol (+76 more)

### Community 35 - "RelaxedScan"
Cohesion: 0.07
Nodes (10): RelaxedScan::Save(), RelaxedScan::Step(), RelaxedScan::Total(), RelaxedScan, axes, next_point, opt_settings, qm (+2 more)

### Community 36 - ".ActiveSpinBlocks"
Cohesion: 0.13
Nodes (13): ADFT::EvaluateFittedCoulombEnergy(), ADFT::GlobalChargeCoefficients(), Gradient::EvaluateADFTAuxiliaryMetricDerivative(), Gradient::EvaluateHFFourCenterDerivative(), SCF::BuildFock(), BlockMaxAbs(), Species::ChargeIntegral(), Species::Energy() (+5 more)

### Community 37 - "WinTDDFT"
Cohesion: 0.05
Nodes (41): Agave, WinTDDFT::Join(), WinTDDFT::Save(), WinTDDFT::Stop(), GuiSection, QCheckBox, QComboBox, QLabel (+33 more)

### Community 38 - "TelemetryPanel"
Cohesion: 0.02
Nodes (82): TelemetryPanel::ResetMethods(), TelemetryPanel::ShowScf(), TelemetryPanel, adftBounds, adftCard, adftRun, angPage, angRows (+74 more)

### Community 39 - "FrameChrome.cpp"
Cohesion: 0.13
Nodes (6): Agave::Agave(), EdgesAt(), Filter, win, Install(), QMainWindow

### Community 40 - "JobManager::Run"
Cohesion: 0.06
Nodes (11): JobManager::Run(), OPT::Theory(), SCF::FinalMatrixDiagnosticsPass(), SCF::MaximumElementCommutator(), TDDFT::Refusal(), Label(), SpinConstraint, FIXED_MAGNETIZATION (+3 more)

### Community 41 - "Shell"
Cohesion: 0.07
Nodes (18): Shell::EvaluateRadius(), Shell::PrintOut(), Shell::Radius(), Shell, cartesian_to_spherical, d, input_d, is_normalized (+10 more)

### Community 42 - "WinProp"
Cohesion: 0.03
Nodes (60): Agave, WinProp::DefaultOrbitals(), WinProp::KeepBinding(), WinProp::RunMP2(), WinProp::StopEvaluate(), WinProp::UpdateEquation(), Curve, GuiSection (+52 more)

### Community 44 - ".PrepareForSCF"
Cohesion: 0.18
Nodes (6): Counts(), Csv, DeltaSCF, ProtonSpecies(), ReadCsv(), to_string_p()

### Community 45 - "Grid.cpp"
Cohesion: 0.11
Nodes (8): Species, Grid, dstep, Grid::Grid(), npoint, revision, vertex, Structure

### Community 46 - "CFP"
Cohesion: 0.07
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
Cohesion: 0.04
Nodes (26): Surface, cmap, color, color_field, color_field_name, field, grid, iso (+18 more)

### Community 53 - "Block"
Cohesion: 0.09
Nodes (26): Block, c0, n, pair_, sp, spins, w, Dot() (+18 more)

### Community 54 - "Canvas"
Cohesion: 0.04
Nodes (40): Arrow, add, alpha, from, to, Canvas, agv, all (+32 more)

### Community 55 - "WinSpecies"
Cohesion: 0.05
Nodes (29): WinSpecies::ApplyHydrogenSelection(), WinSpecies::ClearHydrogenSelection(), WinSpecies::CommitBasisText(), WinSpecies::Default(), WinSpecies::RefreshHydrogenCenters(), WinSpecies::SelectAllHydrogens(), WinSpecies::ShowBasis(), WinSpecies::SyncFromSystem() (+21 more)

### Community 56 - "SQO"
Cohesion: 0.10
Nodes (10): GM::GetSum(), SQO::SetAsMPV(), LCSumKDC, SQC, SQEO, SQO, sumsqc, weight (+2 more)

### Community 57 - "Plotter"
Cohesion: 0.03
Nodes (41): main(), MoleculeBox(), Plotter::Clear(), Plotter::ClearFieldCache(), Plotter::CurrentPlotStyle(), Plotter::CurrentPlotType(), Plotter::DrawPlaneFrames(), Plotter::FieldCacheBytes() (+33 more)

### Community 58 - "Vector"
Cohesion: 0.18
Nodes (5): Matrix, Vector, x, y, z

### Community 59 - "ObservatoryHeader"
Cohesion: 0.10
Nodes (18): ObservatoryHeader, agv, cycle, last, method, model, public, running (+10 more)

### Community 60 - "Matrix.h"
Cohesion: 0.09
Nodes (18): ADPT, alchemical, converged, electric_field, geometrical, keep_fukui, orbital_occupation, perturbation_label (+10 more)

### Community 61 - "map"
Cohesion: 0.08
Nodes (19): map, Agave, Grid, Surface, SurfaceFieldData, ClusterOptions, enabled, fractions (+11 more)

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
Cohesion: 0.09
Nodes (28): T, Davidson(), Dot(), Eigen(), Expand(), Response, b, delta (+20 more)

### Community 68 - "CoordCanvas"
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
Cohesion: 0.05
Nodes (34): WinAngular::Cancel(), WinAngular::Save(), WinAngular, agv, cancelButton, cancelRequested, convergence, deformation (+26 more)

### Community 74 - "DFT"
Cohesion: 0.06
Nodes (29): CFunctional, DFT::InitializeStorage(), DFT, becke, cfunctional, grid_config, GridConfig, angular (+21 more)

### Community 75 - "ECP.cpp"
Cohesion: 0.16
Nodes (6): ECP, angint, bastab, rint, slaa, slab

### Community 76 - "LCSQC"
Cohesion: 0.18
Nodes (12): LCSQC, LCSQC::AddLCSQC(), LCSQC::AddSQC(), LCSQC::Clear(), LCSQC::Copy(), LCSQC::Delete(), LCSQC::MultiplyLCSQC(), LCSQC::Print() (+4 more)

### Community 77 - "Observatory.cpp"
Cohesion: 0.08
Nodes (28): ApplyTheme(), Badge(), Caption(), Card(), CycleChart::Describe(), CycleChart::CycleChart(), ErrorLine(), FillStability() (+20 more)

### Community 78 - "Propagator.cpp"
Cohesion: 0.15
Nodes (27): BuildPropagatorPlan(), Canonical(), Contains(), Expand(), Find(), HalfText(), MultipletList(), ParsePropagatorInput() (+19 more)

### Community 79 - "Integrator.cpp"
Cohesion: 0.27
Nodes (4): GammaCoulomb(), Integrator, Integrator::Integrator(), work

### Community 80 - "Plot"
Cohesion: 0.09
Nodes (15): Mark, label, x, Plot, cursor, log, marks, message (+7 more)

### Community 81 - "PLCGM"
Cohesion: 0.14
Nodes (7): GM, LCGM, LCSQC, LCSumKDC, PLCGM, kind, lcgm

### Community 82 - "RunData"
Cohesion: 0.06
Nodes (32): RunData, algebra_ok, amplitudes, amplitudes_truncated, audit, calculation_id, certified, channels (+24 more)

### Community 83 - "Equation.cpp"
Cohesion: 0.28
Nodes (10): Block(), Caption(), Find(), Header(), Image(), Info(), Row, key (+2 more)

### Community 84 - "LCSumKDC"
Cohesion: 0.14
Nodes (5): LCSumKDC, sumkdc, weight, SQC, SumKDC

### Community 85 - "Viewer"
Cohesion: 0.10
Nodes (21): Viewer, alpha, delta, delta_origin, mu, origin, public, td (+13 more)

### Community 86 - "Matrix"
Cohesion: 0.07
Nodes (13): InverseCholesky(), InverseEVD(), InverseLU(), InverseQR(), InverseSVD(), Matrix, dim_col, dim_row (+5 more)

### Community 87 - "Observatory.h"
Cohesion: 0.04
Nodes (40): Agave, Cells, CoordPlot, InputBuilder::SyncFromModel(), CycleChart, band, decades, has_reference (+32 more)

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

### Community 92 - "PeriodicFamilyId"
Cohesion: 0.17
Nodes (12): PeriodicFamilyId, PF_ACTINIDE, PF_ALKALI, PF_ALKALINE, PF_COUNT, PF_HALOGEN, PF_LANTHANIDE, PF_METALLOID (+4 more)

### Community 93 - "Evaluator.cpp"
Cohesion: 0.19
Nodes (16): GetBasis(), GetBasisBatch(), GetBasisDerivatives(), GetChargeDensity(), GetChargeDensityDerivatives(), GetDensityLike(), GetDensityLikeDerivatives(), GetFukui() (+8 more)

### Community 94 - "GuiMD"
Cohesion: 0.06
Nodes (29): GuiMD::Refresh(), GuiMD::Running(), GuiMD, agv, atoms, bandState, bandWhy, base (+21 more)

### Community 95 - "main.cpp"
Cohesion: 0.05
Nodes (21): Model, QM, System, Viewer, WinGeo, WinPlot, WinQM, QGridLayout (+13 more)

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
Cohesion: 0.09
Nodes (22): PlotLayer, autoscale, channel, cmap, color, field, initial, iso (+14 more)

### Community 101 - "Array"
Cohesion: 0.13
Nodes (17): ADPT::x1Toz1(), Array, Array::Add(), Array::Array(), Array::Copy(), dim, Array::Fill(), Array::Scale() (+9 more)

### Community 102 - "PropagatorFock.cpp"
Cohesion: 0.09
Nodes (28): PropagatorPlan, proton_orbitals, routes, states, Choose(), FockColumn(), FockExpansion(), FockKet (+20 more)

### Community 103 - "FitOnResize"
Cohesion: 0.33
Nodes (3): FitOnResize, fit, TableFit

### Community 104 - "Agave"
Cohesion: 0.07
Nodes (19): Agave, input_file, program_name, qm, status, sys, FileActions(), WinGeo::RedoGeometry() (+11 more)

### Community 105 - "Set"
Cohesion: 0.10
Nodes (8): Set, basname, elname, is_neighbor, ll, nco, shell, ul

### Community 106 - "Compute"
Cohesion: 0.21
Nodes (11): WritePropagatorRoutes(), PoleShift(), PropagatorPartial, PropagatorStage, Compute(), EtaScan(), Publish(), RunPropagator() (+3 more)

### Community 107 - "StaticReport"
Cohesion: 0.14
Nodes (13): StaticObservable, error, name, status, tol, unit, value, StaticReport (+5 more)

### Community 109 - ".RunInternal"
Cohesion: 0.11
Nodes (21): AuditSectorSums(), BuildSpinDiagnostics(), DetermineFrozenCore(), FinalizeDiagnostics(), FrozenCoreForZ(), GapProxy(), MPPT::MPPT(), OccupationsAreIntegral() (+13 more)

### Community 110 - "MD.cpp"
Cohesion: 0.17
Nodes (3): MD::Kinetic(), MD::MD(), RunMD()

### Community 111 - "MP2Snapshot"
Cohesion: 0.10
Nodes (21): MP2Snapshot, audit_pass, below_warning, cancelled, certified, completed, correlation, done (+13 more)

### Community 112 - "Harmonic.cpp"
Cohesion: 0.24
Nodes (7): Harmonic, ctostm, ptostm, stoctm, DoubleFactorial(), Factorial(), Noverk()

### Community 113 - ".RebuildLayers"
Cohesion: 0.15
Nodes (4): WinPlot::FitBox(), WinPlot::NewRun(), FrameLattice(), MoleculeBox()

### Community 114 - "Vibrations"
Cohesion: 0.10
Nodes (15): q_dummy(), Vibrations, depol_p, depol_u, failure, frequency, intensity, mass (+7 more)

### Community 116 - "LOLOI"
Cohesion: 0.20
Nodes (3): LOI, LOLOI, loi

### Community 117 - "DeltaSCFRow"
Cohesion: 0.12
Nodes (16): DeltaSCFRow, converged, cycles, e_final, e_initial, m_final, m_initial, mp2 (+8 more)

### Community 118 - "WinTDDFT::Compute"
Cohesion: 0.15
Nodes (6): QM, System, TDDFT, qm, sys, WinTDDFT::Compute()

### Community 119 - "vector"
Cohesion: 0.12
Nodes (15): MP2Diagnostics, audit_pass, below_warning, certified, completed, correlation, energy, max_amplitude (+7 more)

### Community 120 - "WinPlot.cpp"
Cohesion: 0.10
Nodes (41): ColourSpeciesForField(), WinPlot::AddLayer(), WinPlot::AskImage(), WinPlot::ChangeColourMap(), WinPlot::ChooseCut(), WinPlot::CurrentField(), WinPlot::CutLayer(), WinPlot::DensityChannel() (+33 more)

### Community 121 - "Create"
Cohesion: 0.38
Nodes (5): Create(), FoldOf(), Idle(), Label(), Save()

### Community 122 - "CritState"
Cohesion: 0.08
Nodes (19): Criterion, adft_only, key, name, CriterionApplies(), CritState, CRIT_CERTIFIED, CRIT_INFO (+11 more)

### Community 123 - "Viewer.h"
Cohesion: 0.17
Nodes (8): Agave, AtomVisible(), Plotter, SelectedAtoms(), SetSelection(), System, Viewer::DrawStrings(), wheelEvent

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
Cohesion: 0.25
Nodes (8): Drift, def, edit, key, limit, state, value, QLabel

### Community 129 - "SQEO"
Cohesion: 0.23
Nodes (6): SQEO, id, set, SQEO::SQEO(), tqp, type

### Community 130 - "PropagatorLehmann.cpp"
Cohesion: 0.09
Nodes (39): Act(), AOShellsCoverBasis(), BuildSector(), CanonicalOrthogonalization(), Dot(), Key, LehmannTolerances, hermiticity (+31 more)

### Community 131 - "GuiInput.cpp"
Cohesion: 0.16
Nodes (31): ApplyMany(), ApplyOpt(), Check(), CheckSemantics(), CheckSyntax(), Current(), CurrentText(), Dir() (+23 more)

### Community 132 - "TdResults"
Cohesion: 0.07
Nodes (24): TdResults, axis, chart, checks, gamma, ionization, it, list (+16 more)

### Community 133 - "KD"
Cohesion: 0.23
Nodes (4): KD, a, b, KD::KD()

### Community 134 - "vector"
Cohesion: 0.08
Nodes (32): Integrator, Matrix, Set, Structure, Structure, QM, Basis, QM (+24 more)

### Community 135 - "Parameter.h"
Cohesion: 0.10
Nodes (13): Array, System, Engine, Set, Shell, Basis, Integrator, Matrix (+5 more)

### Community 136 - "WinPlot::WinPlot"
Cohesion: 0.17
Nodes (3): WinPlot::RefreshFields(), QColor, WinPlot::WinPlot()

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

### Community 146 - ".PrepareForSCF"
Cohesion: 0.16
Nodes (5): System::QuantumHydrogenOwners(), ExistingFile(), FindAuxiliaryLibrary(), SiblingFile(), System::System()

### Community 147 - "IRC.cpp"
Cohesion: 0.37
Nodes (15): Apply(), Block(), Complement(), cosine(), dot(), Down(), Internal(), LevenbergStep() (+7 more)

### Community 148 - ".PrepareForSCF"
Cohesion: 0.13
Nodes (11): ExcitedStates, c, dipole, nbas, no, nv, revision, run (+3 more)

### Community 149 - "RunArchive"
Cohesion: 0.10
Nodes (14): Blob(), BlockCycle(), RunArchive, blocks, initial_state, model, opt_cycle, optimizing (+6 more)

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
Cohesion: 0.07
Nodes (21): Panel, agv, body, cancel, choices, editors, enable, fock (+13 more)

### Community 155 - "Group"
Cohesion: 0.29
Nodes (7): Group, Acceleration, Certification, Convergence, GMatrix, Limits, Method

### Community 156 - "Cells"
Cohesion: 0.10
Nodes (12): Agave, Cells, agv, changed, items, locked, panel, readOnly (+4 more)

### Community 157 - ".ReadState"
Cohesion: 0.11
Nodes (27): BasisLibraryPath(), BasisRecord, atomic_number, name, shell, type, Checkpoint, CollectBasisRecords() (+19 more)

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
Cohesion: 0.07
Nodes (18): ADPT::ADPT(), QMEngine::QMEngine(), Hessian::Hessian(), Species, OPT::OPT(), Clock, QM::QM(), RelaxedScan::RelaxedScan() (+10 more)

### Community 165 - "ModelHessian.cpp"
Cohesion: 0.26
Nodes (10): Distance(), HessianModel, Baker, Fischer, Lindh, Unity, ModelForceConstants(), ModelHessian() (+2 more)

### Community 166 - "AuditRow"
Cohesion: 0.33
Nodes (6): AuditRow, count_mismatch, counting_error, pass, sector, sector_sum_error

### Community 168 - "MPPT.cpp"
Cohesion: 0.07
Nodes (20): MPPT::CancellationRequested(), MPPT::Enabled(), MPPT::LastDiagnostics(), MPPT::LastEnergy(), MPPT::LastRoute(), MPPT::LastRunCertified(), MPPT::LastRunCompleted(), MPPT::LastStatus() (+12 more)

### Community 169 - "Engine"
Cohesion: 0.17
Nodes (5): Engine, terms, want_dipole, want_polar, Hessian::Compute()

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
Cohesion: 0.14
Nodes (12): SelectedQuantumHydrogens(), WinGeo::AddAtomStart(), WinGeo::Busy(), WinGeo::CancelSelection(), WinGeo::ChangeCoordinates(), WinGeo::ChangeUnits(), WinGeo::DeleteAtom(), WinGeo::ExportBatchInput() (+4 more)

### Community 176 - "BohrToAngstrom"
Cohesion: 0.16
Nodes (6): BohrToAngstrom(), DegreeToRadian(), RadianToDegree(), WinGeo::FixSelection(), WinGeo::RefreshAxes(), WinOPT::WinOPT()

### Community 179 - "GuiReflow.cpp"
Cohesion: 0.14
Nodes (4): Reflow::Break(), Reflow::minimumSize(), Reflow::~Reflow(), Reflow::sizeHint()

### Community 183 - "MP2Configuration"
Cohesion: 0.12
Nodes (17): MP2Configuration, amplitude_export_threshold, amplitude_nonperturbative, amplitude_warning, contact_tolerance, counting_tolerance, denominator_warning, denominator_zero (+9 more)

### Community 186 - "Agave.cpp"
Cohesion: 0.09
Nodes (7): Agave::OpenInputFile(), Agave::ReadFile(), Agave, QMenu, FitTabs(), WinProp::AddAngular(), WinQM::SetPBC()

### Community 188 - "GM"
Cohesion: 0.19
Nodes (12): GM, GM::Copy(), GM::Kind(), GM::LeftOrder(), GM::Order(), order_left, order_right, GM::Print() (+4 more)

### Community 189 - ".OneParticleMatrix"
Cohesion: 0.10
Nodes (5): Gradient::EvaluateADFTThreeCenterDerivative(), RTADFT::RestoreReference(), RTADFT::StoreReference(), Species::EvaluateDipoleMatrices(), Symmetry::InerceMatrix()

### Community 191 - "Symmetry.cpp"
Cohesion: 0.28
Nodes (4): Symmetry::HasI(), Symmetry::PointGroup(), mulliken, Symmetry::Symmetry()

### Community 194 - "SCF.cpp"
Cohesion: 0.03
Nodes (43): JobManager::Load(), CopyTextFile(), SCF::ClearWorkingFockHistory(), SCF::Converged(), SCF::Cycle(), SCF::DensityError(), SCF::DensityHistory(), SCF::DensityTolerance() (+35 more)

### Community 197 - "string"
Cohesion: 0.18
Nodes (21): AddPair(), AddSingles(), CrossSpecies(), DistinguishableChannel(), ExcitationText(), ExportAmplitude(), Flags(), FlattenShells() (+13 more)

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
Cohesion: 0.11
Nodes (3): WinProp::Evaluate(), WinProp::SyncSelectors(), WinProp::WinProp()

### Community 214 - "StaticOrbitalRow"
Cohesion: 0.14
Nodes (14): StaticOrbitalRow, bad, base, beyond, block, energy, error, first (+6 more)

### Community 215 - "WinGeo::RefreshPalette"
Cohesion: 0.11
Nodes (10): PeriodicCell(), PeriodicFamily(), PeriodicName(), PeriodicSymbol(), AtomDrawIcon(), WinGeo::RefreshPalette(), WinGeo::Update(), LineIcon() (+2 more)

### Community 216 - "RTADFT"
Cohesion: 0.05
Nodes (30): RTADFT::Setup(), RTADFT::Step(), RTADFT, energy_tolerance, field_amplitude, field_coupling_energy, field_free_energy, field_type (+22 more)

### Community 217 - "ClusterResult"
Cohesion: 0.15
Nodes (12): ClusterResult, box, error, main, mass, mesh, nprotons, origin (+4 more)

### Community 218 - "IRCSettings"
Cohesion: 0.17
Nodes (10): IRCSettings, direction, hessian_step, mass_weighted, max_steps, requested, step, tolerance (+2 more)

### Community 219 - ".Prepared"
Cohesion: 0.17
Nodes (3): WinRT::Propagate(), WinRT::Step(), WinRT::Stop()

### Community 220 - "NoseHoover"
Cohesion: 0.12
Nodes (10): NoseHoover::Energy(), NoseHoover, dof, heat, kT, length, omega, Q (+2 more)

### Community 221 - "LehmannState"
Cohesion: 0.17
Nodes (12): LehmannState, eigenvalue, energy, nalpha, nbeta, rayleigh, residual, root (+4 more)

### Community 222 - ".tr"
Cohesion: 0.12
Nodes (10): StateText(), GuiMD::Read(), ObservatoryHeader::RefreshIdle(), TelemetryPanel::Clear(), TelemetryPanel::OnOptReset(), TelemetryPanel::RedrawConvergence(), Repolish(), scfBand (+2 more)

### Community 223 - "FreqRun"
Cohesion: 0.13
Nodes (11): FreqRun, attempt, engine, failure, fixed, good, hs, retry (+3 more)

### Community 224 - "Model"
Cohesion: 0.13
Nodes (11): Agave, Atom, Model, agv, crs, drawmol, Model::Model(), mol (+3 more)

### Community 225 - "string"
Cohesion: 0.21
Nodes (10): system, CopyFile(), Exists(), Notable(), Number(), Quote(), Safe(), Split() (+2 more)

### Community 226 - "GeometryFrame"
Cohesion: 0.17
Nodes (11): GeometryFrame, accepted, achieved, cycle, energy, opt_converged, reason, scan_point (+3 more)

### Community 227 - "Surface::BuildLocalPotential"
Cohesion: 0.20
Nodes (5): Surface::BuildLocalPotential(), Surface::FinalizeField(), ExternalPotentialAtPoint(), FittedCoulombPotentialOnGrid(), Surface::Surface()

### Community 228 - "GuiRadial.cpp"
Cohesion: 0.12
Nodes (16): At(), Describe(), Rows(), Series, name, style, tone, y (+8 more)

### Community 230 - "QMEngine"
Cohesion: 0.14
Nodes (7): QMEngine::LastSCFCycles(), QMEngine::Natom(), QMEngine, input_residual, qm, stale, warm_start

### Community 231 - "GridResults"
Cohesion: 0.12
Nodes (12): AnalysisGrid, GridResults, angular, cancelled, l2, orbitals, radial, tang (+4 more)

### Community 232 - "WinAngular.h"
Cohesion: 0.17
Nodes (10): Agave, QComboBox, QDoubleSpinBox, QLabel, QM, QProgressBar, QPushButton, QTimer (+2 more)

### Community 233 - "ClusterRegion"
Cohesion: 0.18
Nodes (11): ClusterRegion, basin_charge, basin_distance, centroid, charge, dipole, distance, peak (+3 more)

### Community 234 - "RunIRC"
Cohesion: 0.20
Nodes (6): Path, engine, error, h, sm, RunIRC()

### Community 236 - "CoordPlot"
Cohesion: 0.17
Nodes (6): CoordPlot, canvas, edit, filled, scanning, steps

### Community 237 - "CFP.h"
Cohesion: 0.39
Nodes (7): Basis, Becke, Bessel, Harmonic, Matrix, Shell, Species

### Community 238 - "DenominatorRow"
Cohesion: 0.17
Nodes (11): DenominatorRow, amplitude_norm, count_below_ten_warning, count_below_warning, count_total, count_zero, maximum_amplitude, min_excitation (+3 more)

### Community 239 - "PairRow"
Cohesion: 0.17
Nodes (11): PairRow, channel, energy, model, occupied_a, occupied_b, sector, species_a (+3 more)

### Community 242 - "SciField"
Cohesion: 0.25
Nodes (5): SciField::Commit(), SciField, hi, lo, public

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

### Community 247 - ".LoadSelectors"
Cohesion: 0.12
Nodes (12): AutoViewRange, high, low, negative, positive, valid, SuggestView(), WinPlot::BuildPlot() (+4 more)

### Community 248 - "WinADPT::ComputeConceptual"
Cohesion: 0.19
Nodes (4): WinADPT::ComputeConceptual(), WinADPT::ComputeOrbital(), WinADPT::ComputePolarizability(), WinADPT::Refusal()

### Community 249 - "SpinRow"
Cohesion: 0.18
Nodes (11): SpinRow, contamination, model, ms, nalpha, nbeta, species, status (+3 more)

### Community 250 - "GuiPropagator.h"
Cohesion: 0.40
Nodes (4): Agave, QString, QWidget, Tell

### Community 252 - "SectorRow"
Cohesion: 0.22
Nodes (8): SectorRow, computed, energy, excitations, model, present, sector, status

### Community 253 - "ChannelRow"
Cohesion: 0.25
Nodes (7): ChannelRow, channel, energy, excitations, model, sector, status

### Community 254 - ".Finish"
Cohesion: 0.17
Nodes (8): row, WinTDDFT::Sync(), Keep(), Lines(), Number(), On(), Text(), WinTDDFT::WinTDDFT()

### Community 256 - "TimerRow"
Cohesion: 0.33
Nodes (6): TimerRow, peak_bytes, sector, stage, threads, wall

### Community 261 - "GuiMD.h"
Cohesion: 0.17
Nodes (12): Agave, CycleChart, Field, def, edit, key, name, pick (+4 more)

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

### Community 268 - "Modal"
Cohesion: 0.12
Nodes (13): Modal, act, acted, delay, forced, limit, miss, seen (+5 more)

### Community 270 - "LehmannResult"
Cohesion: 0.04
Nodes (46): LehmannModel, core_energy, g, h, norb, s, LehmannPole, amplitude (+38 more)

### Community 271 - ".ShiftValue"
Cohesion: 0.20
Nodes (3): ResponseEigenvalue(), Matrix::Matrix(), QM::PrepareForADPT()

### Community 272 - "OPT::Step"
Cohesion: 0.11
Nodes (10): OPT::Setup(), OPT::Step(), PRFO, direction, follow, followed_eigenvalue, negative, SymmetricEigen() (+2 more)

### Community 273 - "Cells::Refresh"
Cohesion: 0.39
Nodes (5): onStale, Cells::Refresh(), Same(), SetEditor(), Show()

### Community 276 - "InversionSolver"
Cohesion: 0.33
Nodes (6): InversionSolver, Cholesky, EVD, LU, QR, SVD

### Community 278 - ".tr"
Cohesion: 0.20
Nodes (3): WinAngular::EvaluationFinished(), WinAngular::LoadedCheckpoint(), WinAngular::WinAngular()

### Community 279 - "Point"
Cohesion: 0.25
Nodes (8): Point, cycles, e, g, maxg, q, rmsg, s

### Community 283 - "FieldType"
Cohesion: 0.50
Nodes (4): FieldType, FIELD_GAUSSIAN, FIELD_KICK, FIELD_NONE

### Community 287 - "ADFT.h"
Cohesion: 0.60
Nodes (3): QM, System, Vector

### Community 288 - "Grid"
Cohesion: 0.12
Nodes (14): Bar, parts, Cell(), WinAngular::Render(), Empty(), F6(), Fit(), FriendlyName() (+6 more)

### Community 291 - "ResultTable"
Cohesion: 0.14
Nodes (11): QM, ResultBlock, name, opt_cycle, scan_point, scf_run, text, ResultTable (+3 more)

### Community 292 - "Step"
Cohesion: 0.17
Nodes (12): Step, dmu, energy, field, fockRms, herm, idem, imag (+4 more)

### Community 293 - "ShellRef"
Cohesion: 0.25
Nodes (7): IntegralBlock, v, ShellRef, offset, r, shell, SphericalERI()

### Community 294 - "Key"
Cohesion: 0.33
Nodes (6): Key, def, key, label, note, options

### Community 296 - "TeXSection"
Cohesion: 0.22
Nodes (9): Belongs(), HasColumn(), TeXSection, TEX_ANGULAR, TEX_CONDITIONS, TEX_OPT, TEX_PROPERTIES, TEX_SCF (+1 more)

### Community 299 - "Kind"
Cohesion: 0.50
Nodes (4): Kind, Angle, Dihedral, Distance

### Community 304 - "Acc"
Cohesion: 0.29
Nodes (6): Acc, peak, peak_index, q, r, rr

### Community 305 - "CutCanvas"
Cohesion: 0.07
Nodes (23): CutCanvas::Area(), CutCanvas, contours, cursor, CutCanvas::CutCanvas(), data, CutPanel, canvas (+15 more)

### Community 306 - "Surface"
Cohesion: 0.04
Nodes (16): Bessel, Bessel::Bessel(), nztab, SKMSTab, Matrix, CFP::CFP(), ECP::ECP(), Basis (+8 more)

### Community 307 - "Field"
Cohesion: 0.29
Nodes (4): Field, g, scopes, species

### Community 308 - ".LoadColourMap"
Cohesion: 0.29
Nodes (4): EyeIcon(), PaletteGradient(), PaletteIcon(), SwatchIcon()

### Community 311 - "Fixed"
Cohesion: 0.50
Nodes (4): Fixed, method, name, text

### Community 312 - "Preview"
Cohesion: 0.47
Nodes (3): Preview(), SaveModel(), Warnings()

### Community 313 - "Set"
Cohesion: 0.33
Nodes (3): Set(), Sync(), QShowEvent

### Community 314 - "GuiSection.h"
Cohesion: 0.24
Nodes (4): GuiSection, body, col, head

### Community 315 - "GradientTermStatus"
Cohesion: 0.20
Nodes (7): GradientTermStatus, certified, evaluation, implemented, name, norm, required

### Community 316 - "font"
Cohesion: 0.18
Nodes (6): Label, font, text, x, y, Viewer::Grab()

### Community 317 - "GradientShellRef"
Cohesion: 0.15
Nodes (9): GradientERI(), GradientFourBlock, v, GradientShellRef, atom, offset, r, shell (+1 more)

### Community 318 - "ADFT"
Cohesion: 0.05
Nodes (35): ADFT::ADFT(), ADFTClock, ADFTSeconds(), ADFT::PotentialAndEnergy(), EPCKindOf(), EPCPartner(), GradPart, basis_derivative_values (+27 more)

### Community 319 - "ClusterPair"
Cohesion: 0.33
Nodes (6): ClusterPair, angle, eligible, i, j, uncertainty

### Community 322 - "FrozenOrbitalRow"
Cohesion: 0.40
Nodes (5): FrozenOrbitalRow, energy, index, species, spin

### Community 323 - "ClusterSweep"
Cohesion: 0.40
Nodes (4): ClusterSweep, clusters, fraction, threshold

### Community 328 - "Go"
Cohesion: 0.50
Nodes (4): Finished(), Go(), Running(), Verdict()

### Community 330 - "LocalDescriptors"
Cohesion: 0.33
Nodes (6): LocalDescriptors, gradient, pauli, rho, tau, weizsaecker

### Community 331 - "impl"
Cohesion: 0.50
Nodes (3): impl, cancel_requested, last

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
- **2665 isolated node(s):** `Num`, `Bool`, `Pick`, `method`, `tab` (+2660 more)
  These have ≤1 connection - possible missing edges or undocumented components. (Counts symbols only; 3988 node(s) total have ≤1 connection when file, concept and rationale nodes are included.)
- **150 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `SCF` connect `SCF` to `Gradient::EvaluateAnalytical`, `Gradient`, `vector`, `WinSCF`, `WinRT`, `ThermalOccupations`, `.ShiftValue`, `OPT::Step`, `SCF::Step`, `.PrepareForSCF`, `Species`, `WinFreq::Compute`, `.ReadState`, `RelaxedScan`, `iostream`, `.ActiveSpinBlocks`, `JobManager::Run`, `Engine`, `WinProp`, `.PrepareForSCF`, `Block`, `Plotter`, `Matrix.h`, `map`, `ADFT`, `NMR.cpp`, `.Multiply`, `SCF.cpp`, `Go`, `WinAngular`, `Observatory.cpp`, `WinProp::Evaluate`, `RTADFT`, `main.cpp`, `QMEngine`, `Compute`, `.RunInternal`, `WinTDDFT::Compute`, `WinADPT::ComputeConceptual`?**
  _High betweenness centrality (0.086) - this node is a cross-community bridge._
- **Are the 57 inferred relationships involving `SCF` (e.g. with `.EvaluateLocalFunctionalExplicitGradient()` and `.Conceptual()`) actually correct?**
  _`SCF` has 57 INFERRED edges - model-reasoned connections that need verification._
- **What connects `Num`, `Bool`, `Pick` to the rest of the system?**
  _2665 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `SCF` be split into smaller, more focused modules?**
  _Cohesion score 0.00873329568981743 - nodes in this community are weakly interconnected._
- **Why does `Species` connect `Species` to `Basis`, `.Run`, `iostream`, `.ActiveSpinBlocks`, `vector`, `GridResults`, `JobManager::Run`, `.CoreMatrixDerivatives`, `Matrix.h`, `.Natom`, `.PrepareForSCF`, `SCF::Step`, `.PrepareForSCF`, `Species`, `Block`, `PBC`, `Surface::Compute`, `.OneParticleMatrix`?**
  _High betweenness centrality (0.053) - this node is a cross-community bridge._
- **Are the 2 inferred relationships involving `WinPlot` (e.g. with `main()` and `MoleculeBox()`) actually correct?**
  _`WinPlot` has 2 INFERRED edges - model-reasoned connections that need verification._
- **Should `WinPlot` be split into smaller, more focused modules?**
  _Cohesion score 0.015260158117300974 - nodes in this community are weakly interconnected._