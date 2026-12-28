# Graph Report - src  (2026-12-23)

## Corpus Check
- 270 files · ~307,576 words
- Verdict: corpus is large enough that graph structure adds value.
- Unclassified: 10 file(s) not represented in the graph (top: .pro 2, .xyz 2, (none) 1)

## Summary
- 7113 nodes · 15128 edges · 389 communities (231 shown, 158 thin omitted)
- Extraction: 85% EXTRACTED · 15% INFERRED · 0% AMBIGUOUS · INFERRED: 2265 edges (avg confidence: 0.85)
- Token cost: 0 input · 0 output

## Graph Freshness
- Built from commit: `cce081b3`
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
- System.cpp
- Symmetry
- WinSCF
- Structure
- WinRT
- ThermalOccupations
- WinQM
- Curve
- ComplexMatrix
- TrajectoryView
- WinOPT
- Species
- System
- ADFT
- Viewer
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
- OPT.cpp
- WinTDDFT
- TelemetryPanel
- FrameChrome.cpp
- .WriteEnergyReport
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
- Model.cpp
- Canvas
- WinSpecies
- SQO
- Plotter
- Vector
- PropagatorFock.cpp
- Matrix.h
- ProtonClusters.h
- Internals
- NMR.cpp
- MDAnalysis
- SCFWorker
- TDDFT
- MP2Configuration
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
- Atom
- WinGeo::RefreshPalette
- Evaluator.cpp
- GuiMD
- Plotter.h
- main
- JobManager::Run
- SpinCSF.cpp
- Lex
- Surface
- Array
- Observatory.h
- FitOnResize
- Agave
- WinProp.cpp
- FockKet
- StaticOrbitalRow
- DeltaSCFRow
- MD.cpp
- Becke
- Harmonic.cpp
- PropagatorRun.cpp
- Vibrations
- LOI
- LOLOI
- WinAngular.cpp
- .RunInternal
- vector
- WinPlot.cpp
- ConceptualSet
- PlotLayer
- Set
- LCKDC
- AmplitudeRow
- CutData
- SCFSnapshot
- Agave.cpp
- SQEO
- PropagatorLehmann.cpp
- GuiInput.cpp
- WinSCF.cpp
- KD
- OPT.cpp
- Parameter.h
- RunArchive
- EPCFunctional.cpp
- sstream
- Radial
- ElementCell
- InputModel
- WinPlot::WinPlot
- MDSettings
- .Report
- .PrepareForSCF
- IRC.cpp
- .RequestPlot
- string
- CFunctional.cpp
- WinFreq
- SE.cpp
- GuiPropagator.cpp
- Observatory.cpp
- Cells
- MP2Configuration
- RouteDefinition
- JobManager.cpp
- ProtonClusters.cpp
- iostream
- ModelHessian.cpp
- AuditRow
- MPPT.cpp
- WinRT::WinRT
- Cells::Item
- Keyword
- GuiMD.cpp
- WinADPT
- WinGeo::DeleteAtom
- .Natom
- Field
- .Multiply
- GuiRadial.h
- MD
- GM
- TeXSection
- CutPanel
- SCF.cpp
- Viewer.cpp
- DispersionD3
- Modal
- Row
- SSQ.h
- Tab
- DHS
- Theme.cpp
- JobManager::Load
- Bessel.cpp
- build_batch.sh
- build_gui.sh
- CLAUDE.md
- .ReadNuclearBasis
- Curve.cpp
- RTADFT
- .Run
- QLabel
- JobManager.cpp
- NoseHoover
- EnergyGradient
- WinElement
- CFP.cpp
- QWidget
- Set
- ResultTable
- PeriodicFamilyId
- LehmannState
- WinSCF::WinSCF
- Surface::Compute
- ThermoPoint
- Primitive
- WinAngular.h
- IntegralMatrix
- DenominatorRow
- PairRow
- RunIRC
- BNTerms
- Row
- GeometryFrame
- WinFreq.cpp
- WinProp::WinProp
- .addWidget
- SpinRow
- .FieldKind
- XFunctional.cpp
- SectorRow
- ChannelRow
- .Step
- TimerRow
- DecimalPoint
- GradientShellRef
- FrozenOrbitalRow
- Point
- Energy
- MP2Algebra.h
- .OneParticleMatrix
- WinSCF.h
- WinOPT::Setup
- WinProp.h
- LehmannResult
- SQO.h
- LocalDescriptors
- PB45Identity
- .Diagonalize
- GuiReflow::Rewrap
- WinAngular::WinAngular
- DFT::~DFT
- IRCSettings
- Curve::SaveImage
- FieldType
- WinADPT::WinADPT
- GuiReflow.cpp
- .Place
- WinSpecies::WinSpecies
- QShowEvent
- Series
- CritState
- MP2ScientificSpin
- Mark
- Species
- SCFWorker.cpp
- ComplexMatrix.h
- SE
- CutCanvas
- Curve::paintEvent
- Curve::setBrush
- WinFreq::Compute
- Curve::setPen
- Curve::setShape
- Surface::FieldData
- FittedCoulombPotentialOnGrid
- GuiCriteria.cpp
- impl
- WinADPT::ComputeOrbital
- WinQM::WinQM

## God Nodes (most connected - your core abstractions)
1. `SCF` - 323 edges
2. `WinPlot` - 224 edges
3. `Species` - 192 edges
4. `System` - 152 edges
5. `TelemetryPanel` - 135 edges
6. `Plotter` - 128 edges
7. `OPT` - 120 edges
8. `Viewer` - 117 edges
9. `WinSCF` - 110 edges
10. `WinGeo` - 105 edges

## Surprising Connections (you probably didn't know these)
- `SolveEVD()` --calls--> `y`  [INFERRED]
  Matrix.cpp → Viewer.h
- `ADFT::PotentialAndEnergy()` --calls--> `GetBasis()`  [INFERRED]
  ADFT.cpp → Evaluator.cpp
- `ReadPositronNames()` --calls--> `AgavePositronBasisPath()`  [INFERRED]
  WinSpecies.cpp → Basis.cpp
- `QMEngine::LastSCFCycles()` --references--> `SCF`  [INFERRED]
  Engine.cpp → SCF.h
- `Gradient::BuildTermStatus()` --references--> `ADFT`  [INFERRED]
  Gradient.cpp → ADFT.h

## Import Cycles
- None detected.

## Communities (389 total, 158 thin omitted)

### Community 0 - "SCF"
Cohesion: 0.01
Nodes (110): SCF::SeekConvergence(), SCF::Step(), Matrix, MulticomponentDIIS, QM, SCF, active_mixing, adft_fit_pass (+102 more)

### Community 1 - "WinPlot"
Cohesion: 0.02
Nodes (104): MoleculeBox(), Agave, WinPlot::AdjustBox(), WinPlot::LiveEvery(), WinPlot::ResetEndpoints(), WinPlot::ShowBoxInfo(), WinPlot::ShowReasons(), CutPanel (+96 more)

### Community 2 - "Species"
Cohesion: 0.02
Nodes (93): Array, Basis, ComplexMatrix, ECP, Species, auxis, basis, basisname (+85 more)

### Community 3 - "OPT"
Cohesion: 0.03
Nodes (54): OPT::Converged(), OPT::LastReason(), OPT::Stopped(), OPT, armijo, constraints, current_max_force, current_rms_force (+46 more)

### Community 4 - "GuiDriver.cpp"
Cohesion: 0.23
Nodes (12): Capture(), Clean(), Find(), FindItem(), FindTab(), GuiDriver::DumpUI(), GuiDriver::Run(), OpenCheckpoint() (+4 more)

### Community 5 - "Parameter.h"
Cohesion: 0.19
Nodes (6): GAPP::NumberOfHoles(), GAPP::NumberOfParticles(), GAPP, GAPP::GAPP(), method, sys

### Community 6 - "Gradient"
Cohesion: 0.06
Nodes (29): CartesianW(), Gradient::BuildTermStatus(), Gradient::EvaluateADFTAuxiliaryMetricDerivative(), Gradient::EvaluateADFTThreeCenterDerivative(), Gradient::EvaluateAnalytical(), Gradient::Gradient(), Gradient::IsComplete(), Gradient::NuclearRepulsion() (+21 more)

### Community 7 - "System.cpp"
Cohesion: 0.06
Nodes (21): System::AuxiliaryBasisName(), System::AuxiliaryLibraryPath(), System::CertifyGSolver(), System::Energy(), System::FixedProtonOnH(), System::GMatrixSolverName(), System::GThreshold(), System::HydrogenHartreeProduct() (+13 more)

### Community 8 - "Symmetry"
Cohesion: 0.07
Nodes (31): Basis, Symmetry::GASE(), Symmetry::HasI(), Symmetry::PointGroup(), LOLOI, Matrix, Structure, Symmetry (+23 more)

### Community 9 - "WinSCF"
Cohesion: 0.03
Nodes (42): WinSCF::FlushView(), WinSCF::SyncSolverControls(), WinSCF::UpdateMetricChoices(), WinSCF, accelerationButton, agv, auxBasisBox, auxMetricSpin (+34 more)

### Community 11 - "Structure"
Cohesion: 0.11
Nodes (4): Atom, Structure, atom, AngstromToBohr()

### Community 12 - "WinRT"
Cohesion: 0.03
Nodes (44): WinRT::RefreshCurve(), WinRT::SetGraphical(), WinRT::Start(), WinRT::Stop(), WinRT::UpdateFieldControls(), WinRT, agv, completedSteps (+36 more)

### Community 13 - "ThermalOccupations"
Cohesion: 0.07
Nodes (18): Ensemble, CANON_FD, CANONICO, DISABLED, FIXED_CHEMICAL_POTENTIAL, FIXED_PARTICLE_NUMBER, MACROCANON, Species (+10 more)

### Community 14 - "WinQM"
Cohesion: 0.06
Nodes (34): Agave, QM, QTabWidget, System, WinADPT, WinAngular, WinFreq, WinOPT (+26 more)

### Community 15 - "Curve"
Cohesion: 0.08
Nodes (17): Curve, antialiased, brush, pen, plot_title, public, sel, shape (+9 more)

### Community 16 - "ComplexMatrix"
Cohesion: 0.12
Nodes (5): ComplexMatrix, dim_col, dim_row, ivalues, rvalues

### Community 19 - "TrajectoryView"
Cohesion: 0.11
Nodes (13): TrajectoryView, center, current, extent, Frame, cycle, energy, point (+5 more)

### Community 20 - "WinOPT"
Cohesion: 0.05
Nodes (31): Agave, WinOPT::SetGraphical(), WinOPT::Start(), WinOPT::Stop(), Curve, QM, WinOPT, agv (+23 more)

### Community 21 - "Species"
Cohesion: 0.04
Nodes (27): ADFT::EvaluateFittedCoulombEnergy(), ADFT::GlobalChargeCoefficients(), AddCoulombBlock(), AddExchangeBlock(), BlockMaxAbs(), Species::ChargeIntegral(), Species::Energy(), Species::EnsureSchwarzBounds() (+19 more)

### Community 22 - "System"
Cohesion: 0.04
Nodes (42): SCF::Energy(), Basis, System::ClearSCFData(), Integrator, Matrix, Species, Structure, Symmetry (+34 more)

### Community 23 - "ADFT"
Cohesion: 0.04
Nodes (46): ADFT, ec, ec_pair, ec_same_species, epc_available, epc_energy, epc_functional_name, epc_species (+38 more)

### Community 24 - "Viewer"
Cohesion: 0.03
Nodes (58): width, main(), Viewer::ClearSelection(), Viewer::DrawBackgroundGradient(), Viewer::DrawStrings(), Viewer::FitToScene(), Viewer::Grab(), Viewer::paintGL() (+50 more)

### Community 25 - "MulticomponentDIIS"
Cohesion: 0.08
Nodes (20): BuildResidual(), Entry, dimensions, fock, residual, weights, Matrix, MulticomponentDIIS (+12 more)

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
Cohesion: 0.08
Nodes (20): Hessian, asymmetry, dalpha, dipole_derivatives, dmu, e0, engine, evaluations (+12 more)

### Community 30 - "WinGeo"
Cohesion: 0.04
Nodes (39): Agave, WinGeo::RedoGeometry(), WinGeo::RememberGeometry(), WinGeo::UndoGeometry(), QAction, QCheckBox, QComboBox, QLabel (+31 more)

### Community 32 - "Reflow"
Cohesion: 0.14
Nodes (4): Reflow, ends, items, stretches

### Community 33 - "Basis"
Cohesion: 0.12
Nodes (10): AgavePositronBasisPath(), Basis, mol, nco, nuclear_basis_hash, proton_template_hash, set, spherical_primary (+2 more)

### Community 34 - "JobManager"
Cohesion: 0.02
Nodes (84): JobManager, adpt_orbitals, adpt_polar, adpt_requested, adpt_spin, adpt_type, angular_degeneracy_tol, angular_grid_tol (+76 more)

### Community 35 - "RelaxedScan"
Cohesion: 0.11
Nodes (7): RelaxedScan::Step(), RelaxedScan::Total(), RelaxedScan, axes, next_point, opt_settings, qm

### Community 36 - "OPT.cpp"
Cohesion: 0.11
Nodes (10): OPT::Setup(), OPT::Step(), PRFO, direction, follow, followed_eigenvalue, negative, SymmetricEigen() (+2 more)

### Community 37 - "WinTDDFT"
Cohesion: 0.05
Nodes (32): QTimer, QListWidget, QVBoxLayout, Agave, Curve, QComboBox, QM, WinTDDFT (+24 more)

### Community 38 - "TelemetryPanel"
Cohesion: 0.03
Nodes (75): TelemetryPanel::ResetMethods(), TelemetryPanel, adftBounds, adftCard, adftRun, algoRows, angPage, angRows (+67 more)

### Community 39 - "FrameChrome.cpp"
Cohesion: 0.12
Nodes (6): Agave::Agave(), EdgesAt(), Filter, win, Install(), QMainWindow

### Community 40 - ".WriteEnergyReport"
Cohesion: 0.19
Nodes (6): SCF::FinalMatrixDiagnosticsPass(), SCF::MaximumBlockResidualRMS(), SCF::MaximumElementCommutator(), SCF::WriteEnergyTermTimingReport(), SCF::WriteHydrogenReports(), Species::SelfCoulombEnergy()

### Community 41 - "Shell"
Cohesion: 0.08
Nodes (18): Shell::EvaluateRadius(), Shell::PrintOut(), Shell::Radius(), Shell, cartesian_to_spherical, d, input_d, is_normalized (+10 more)

### Community 42 - "WinProp"
Cohesion: 0.05
Nodes (31): WinProp, agv, eqHost, equationLabel, frame, ida, idb, layout (+23 more)

### Community 44 - "Checkpoint.cpp"
Cohesion: 0.08
Nodes (24): BasisLibraryPath(), BasisRecord, atomic_number, name, shell, type, Checkpoint, CollectBasisRecords() (+16 more)

### Community 45 - "Grid.cpp"
Cohesion: 0.11
Nodes (9): BeckeCutoff3(), CalculateBeckeWeights(), Grid, dstep, Grid::Grid(), npoint, revision, vertex (+1 more)

### Community 46 - "CFP"
Cohesion: 0.07
Nodes (30): Basis, Becke, Bessel, CFP, basis, becke, bessel, cfpr (+22 more)

### Community 48 - "Atom"
Cohesion: 0.12
Nodes (21): Atom, angle, Atom::Atom(), atomic_number, bond, dihedral, Atom::Distance(), Atom::GetColor() (+13 more)

### Community 49 - "SumKDC"
Cohesion: 0.08
Nodes (9): SumKDC::Beautify(), SumKDC::ShiftDown(), SumKDC::Simplify(), KDC, SumKDC, index, kdc, tag (+1 more)

### Community 50 - "SumSQC"
Cohesion: 0.09
Nodes (11): KDC, LCKDC, LCSumKDC, SQC, SQEO, SumKDC, SumSQC, index (+3 more)

### Community 51 - "SurfaceFieldKind"
Cohesion: 0.06
Nodes (36): Surface::FieldKind(), SurfaceFieldKind, FIELD_ALPHA_DENSITY, FIELD_ALPHA_RESPONSE_DENSITY, FIELD_BETA_DENSITY, FIELD_BETA_RESPONSE_DENSITY, FIELD_CONTACT, FIELD_COULOMB_POTENTIAL (+28 more)

### Community 52 - "Surface"
Cohesion: 0.04
Nodes (26): Surface, cmap, color, color_field, color_field_name, field, grid, iso (+18 more)

### Community 53 - "Model.cpp"
Cohesion: 0.13
Nodes (10): Agave, Atom, Model, agv, crs, drawmol, mol, q (+2 more)

### Community 54 - "Canvas"
Cohesion: 0.04
Nodes (40): Arrow, add, alpha, from, to, Canvas, agv, all (+32 more)

### Community 55 - "WinSpecies"
Cohesion: 0.05
Nodes (27): WinSpecies::ApplyHydrogenSelection(), WinSpecies::ClearHydrogenSelection(), WinSpecies::RefreshHydrogenCenters(), WinSpecies::SelectAllHydrogens(), WinSpecies::ShowBasis(), WinSpecies::SyncFromSystem(), QCheckBox, QComboBox (+19 more)

### Community 56 - "SQO"
Cohesion: 0.13
Nodes (5): GM::GetSum(), SQO::SetAsMPV(), SQO, sumsqc, weight

### Community 57 - "Plotter"
Cohesion: 0.03
Nodes (37): Plotter::Clear(), Plotter::ClearFieldCache(), Plotter::CurrentPlotStyle(), Plotter::CurrentPlotType(), Plotter::DrawPlaneFrames(), Plotter::FieldCacheBytes(), Plotter::FramedPlanes(), Plotter::InvalidateSurfaceLists() (+29 more)

### Community 58 - "Vector"
Cohesion: 0.18
Nodes (5): Matrix, Vector, x, y, z

### Community 59 - "PropagatorFock.cpp"
Cohesion: 0.19
Nodes (16): PropagatorPlan, proton_orbitals, routes, states, Choose(), FockColumn(), FockExpansion(), FockKey() (+8 more)

### Community 60 - "Matrix.h"
Cohesion: 0.09
Nodes (17): ADPT, alchemical, converged, electric_field, geometrical, orbital_occupation, perturbation_label, pii (+9 more)

### Community 61 - "ProtonClusters.h"
Cohesion: 0.05
Nodes (44): ClusterOptions, enabled, fractions, mesh, tolerance, ClusterPair, angle, eligible (+36 more)

### Community 62 - "Internals"
Cohesion: 0.15
Nodes (23): Angle(), Cross(), Dot(), Eigen(), GMatrix(), Internals, error, Internals::Internals() (+15 more)

### Community 63 - "NMR.cpp"
Cohesion: 0.07
Nodes (43): Base(), Density(), Deriv(), Dot(), Exchange(), Fn, NMRData, dia (+35 more)

### Community 64 - "MDAnalysis"
Cohesion: 0.07
Nodes (24): MDAnalysis, conserved, element, first_step, frames, histogram, kinetic, MDAnalysis::MDAnalysis() (+16 more)

### Community 65 - "SCFWorker"
Cohesion: 0.12
Nodes (9): QM, SCFWorker, cancelled_through, pause_requested, public, qm, run_mutex, view_every (+1 more)

### Community 66 - "TDDFT"
Cohesion: 0.09
Nodes (16): Basis, Becke, LOI, LOLOI, Matrix, QM, Shell, SQC (+8 more)

### Community 68 - "MP2Configuration"
Cohesion: 0.21
Nodes (19): AddPair(), AddSingles(), CrossSpecies(), DistinguishableChannel(), ExcitationText(), ExportAmplitude(), Flags(), IntegralMatrix() (+11 more)

### Community 69 - "element"
Cohesion: 0.14
Nodes (10): Thermo, atom, freq, inertia, linear, mass, multiplicity, natom (+2 more)

### Community 70 - "SQC"
Cohesion: 0.15
Nodes (4): LCKDC, SQC, a, SQEO

### Community 72 - "KDC"
Cohesion: 0.17
Nodes (3): KD, KDC, kd

### Community 73 - "WinAngular"
Cohesion: 0.06
Nodes (25): WinAngular::Cancel(), WinAngular::Evaluate(), WinAngular::LoadedCheckpoint(), WinAngular, agv, cancelButton, cancelRequested, convergence (+17 more)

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
Cohesion: 0.16
Nodes (17): Badge(), Caption(), Card(), CycleChart::CycleChart(), ErrorLine(), Head(), InputBuilder::InputBuilder(), Metric() (+9 more)

### Community 78 - "Propagator.cpp"
Cohesion: 0.16
Nodes (26): BuildPropagatorPlan(), Canonical(), Contains(), Expand(), Find(), HalfText(), MultipletList(), ParsePropagatorInput() (+18 more)

### Community 79 - "Integrator.cpp"
Cohesion: 0.26
Nodes (5): GammaCoulomb(), Integrator, Integrator::Integrator(), Set, Shell

### Community 80 - "Plot"
Cohesion: 0.12
Nodes (12): Plot, cursor, log, marks, message, series, x, xmax (+4 more)

### Community 81 - "PLCGM"
Cohesion: 0.14
Nodes (7): GM, LCGM, LCSQC, LCSumKDC, PLCGM, kind, lcgm

### Community 82 - "RunData"
Cohesion: 0.06
Nodes (31): RunData, algebra_ok, amplitudes, amplitudes_truncated, audit, calculation_id, certified, channels (+23 more)

### Community 83 - "Equation.cpp"
Cohesion: 0.13
Nodes (15): Block(), Caption(), EquationImage, mask, natural, tinted, tintedLight, Find() (+7 more)

### Community 84 - "LCSumKDC"
Cohesion: 0.14
Nodes (5): LCSumKDC, sumkdc, weight, SQC, SumKDC

### Community 85 - "WinPlot::UpdateCut"
Cohesion: 0.10
Nodes (14): WinPlot::DescribePlane(), WinPlot::FillFrameAtoms(), WinPlot::FitBox(), WinPlot::FrameChanged(), WinPlot::LoadedCheckpoint(), WinPlot::ShowPlane(), WinPlot::UpdateCut(), CutU() (+6 more)

### Community 86 - "Matrix"
Cohesion: 0.06
Nodes (20): InverseCholesky(), InverseEVD(), InverseLU(), InverseQR(), InverseSVD(), InversionSolver, Cholesky, EVD (+12 more)

### Community 87 - "CycleChart"
Cohesion: 0.06
Nodes (21): CycleChart::Describe(), CycleChart, band, decades, has_reference, marks, reference, Series (+13 more)

### Community 88 - "LCGM"
Cohesion: 0.13
Nodes (6): GM, LCGM, gm, weight, LCSumKDC, SQC

### Community 89 - "ScanAxis"
Cohesion: 0.14
Nodes (14): GeometryConstraints, axes, targets, tolerance, Kind, Angle, Dihedral, Distance (+6 more)

### Community 90 - "Tag"
Cohesion: 0.14
Nodes (6): Tag, label, number_of_excitations, order, Tag::Tag(), type

### Community 91 - "Atom"
Cohesion: 0.18
Nodes (7): QMEngine::LastSCFCycles(), QMEngine::Natom(), QM, QMEngine, qm, stale, warm_start

### Community 92 - "WinGeo::RefreshPalette"
Cohesion: 0.09
Nodes (15): PeriodicCell(), PeriodicFamily(), PeriodicName(), PeriodicSymbol(), AtomDrawIcon(), WinGeo::AddAtomStart(), WinGeo::Busy(), WinGeo::CancelSelection() (+7 more)

### Community 93 - "Evaluator.cpp"
Cohesion: 0.17
Nodes (16): GetBasis(), GetBasisBatch(), GetBasisDerivatives(), GetChargeDensity(), GetChargeDensityDerivatives(), GetDensityLike(), GetDensityLikeDerivatives(), GetFukui() (+8 more)

### Community 94 - "GuiMD"
Cohesion: 0.04
Nodes (46): Agave, GuiMD::Finished(), CycleChart, GuiMD, agv, atoms, bandState, bandWhy (+38 more)

### Community 95 - "Plotter.h"
Cohesion: 0.21
Nodes (8): Agave, Grid, Surface, SurfaceFieldData, Basis, Grid, Matrix, System

### Community 96 - "main"
Cohesion: 0.20
Nodes (6): WinPlot::ChangeColourMap(), WinPlot::ChooseCut(), WinPlot::NewRun(), WinPlot::RefreshLayers(), WinPlot::StaleLayers(), MappedType()

### Community 97 - "JobManager::Run"
Cohesion: 0.08
Nodes (12): JobManager::Run(), OPT::Theory(), RTADFT::RTADFT(), AnalysisGrid, AttosecondToAU(), WinAngular::Save(), WinProp::MP2Finished(), WinProp::RunMP2() (+4 more)

### Community 98 - "SpinCSF.cpp"
Cohesion: 0.12
Nodes (21): Expansion, SpinCSF::Apply(), SpinCSF::Build(), SpinCSF::Determinants(), SpinCSF::HasMultiplet(), SpinCSF::MaxAsymmetry(), SpinCSF::MultipletFromName(), SpinCSF::MultipletName() (+13 more)

### Community 99 - "Lex"
Cohesion: 0.16
Nodes (19): B(), Find(), Fold(), InputKeywords(), IsNumber(), IsOn(), Lex(), Put() (+11 more)

### Community 100 - "Surface"
Cohesion: 0.13
Nodes (6): Basis, Matrix, Set, Species, Spin, System

### Community 101 - "Array"
Cohesion: 0.13
Nodes (17): Array, Array::Add(), Array::Array(), Array::Copy(), dim, Array::Fill(), Array::Scale(), Array::SetValue() (+9 more)

### Community 102 - "Observatory.h"
Cohesion: 0.05
Nodes (36): Agave, Cells, InputBuilder::SyncFromModel(), ObservatoryHeader::RefreshIdle(), SciField::Commit(), InputBuilder, agv, lockable (+28 more)

### Community 103 - "FitOnResize"
Cohesion: 0.33
Nodes (3): FitOnResize, fit, TableFit

### Community 104 - "Agave"
Cohesion: 0.08
Nodes (18): Agave, input_file, program_name, qm, status, sys, QM, System (+10 more)

### Community 105 - "WinProp.cpp"
Cohesion: 0.19
Nodes (3): WinProp::DefaultOrbitals(), WinProp::Evaluate(), WinProp::UpdateEquation()

### Community 106 - "FockKet"
Cohesion: 0.10
Nodes (16): Agave, QString, QWidget, FockKet, alpha, beta, determinants, ket (+8 more)

### Community 107 - "StaticOrbitalRow"
Cohesion: 0.04
Nodes (39): AllBasisScope, saved, GridResults, angular, cancelled, l2, orbitals, radial (+31 more)

### Community 109 - "DeltaSCFRow"
Cohesion: 0.12
Nodes (16): DeltaSCFRow, converged, cycles, e_final, e_initial, m_final, m_initial, mp2 (+8 more)

### Community 110 - "MD.cpp"
Cohesion: 0.17
Nodes (3): MD::Kinetic(), MD::MD(), RunMD()

### Community 111 - "Becke"
Cohesion: 0.15
Nodes (7): Becke, derivative_partition_product, derivative_product_jacobian, derivative_radius, derivative_radius_jacobian, derivative_sum_jacobian, derivative_workspace_atoms

### Community 112 - "Harmonic.cpp"
Cohesion: 0.22
Nodes (7): Harmonic, ctostm, ptostm, stoctm, DoubleFactorial(), Factorial(), Noverk()

### Community 113 - "PropagatorRun.cpp"
Cohesion: 0.18
Nodes (11): PropagatorPartial, PropagatorStage, Clock, Compute(), EtaScan(), Publish(), QM, RunPropagator() (+3 more)

### Community 114 - "Vibrations"
Cohesion: 0.10
Nodes (15): q_dummy(), Vibrations, depol_p, depol_u, failure, frequency, intensity, mass (+7 more)

### Community 116 - "LOLOI"
Cohesion: 0.18
Nodes (3): LOI, LOLOI, loi

### Community 117 - "WinAngular.cpp"
Cohesion: 0.33
Nodes (5): WinAngular::EvaluationFinished(), EquationKey(), FriendlyName(), Put(), Tint()

### Community 118 - ".RunInternal"
Cohesion: 0.19
Nodes (11): AuditSectorSums(), DetermineFrozenCore(), FinalizeDiagnostics(), FrozenCoreForZ(), GapProxy(), MPPT::MPPT(), OccupationsAreIntegral(), Seconds() (+3 more)

### Community 119 - "vector"
Cohesion: 0.13
Nodes (14): MP2Diagnostics, audit_pass, below_warning, certified, completed, correlation, energy, max_amplitude (+6 more)

### Community 120 - "WinPlot.cpp"
Cohesion: 0.12
Nodes (30): ColourSpeciesForField(), WinPlot::AskImage(), WinPlot::CurrentField(), WinPlot::CutLayer(), WinPlot::DensityChannel(), WinPlot::DescribeFields(), WinPlot::DescribeFrames(), WinPlot::DescribeLayers() (+22 more)

### Community 121 - "ConceptualSet"
Cohesion: 0.09
Nodes (18): ConceptualSet, A, delta_ok, e_minus, e_plus, energy, eps_homo, eps_lumo (+10 more)

### Community 122 - "PlotLayer"
Cohesion: 0.09
Nodes (21): PlotLayer, autoscale, channel, cmap, color, field, iso, key (+13 more)

### Community 123 - "Set"
Cohesion: 0.10
Nodes (8): Set, basname, elname, is_neighbor, ll, nco, shell, ul

### Community 124 - "LCKDC"
Cohesion: 0.22
Nodes (4): KDC, LCKDC, kdc, weight

### Community 125 - "AmplitudeRow"
Cohesion: 0.11
Nodes (18): AmplitudeRow, amplitude, channel, contribution, denominator, flags, integral, model (+10 more)

### Community 126 - "CutData"
Cohesion: 0.11
Nodes (17): CutData, atoms, colour, du, dv, hi, lo, nu (+9 more)

### Community 127 - "SCFSnapshot"
Cohesion: 0.06
Nodes (36): SCFSnapshot, block_residual, converged, cycle, cycle_seconds, density_error, diis, diis_reset (+28 more)

### Community 128 - "Agave.cpp"
Cohesion: 0.09
Nodes (10): Agave::OpenInputFile(), Agave::ReadFile(), Model, Viewer, WinGeo, WinPlot, WinQM, Agave (+2 more)

### Community 129 - "SQEO"
Cohesion: 0.23
Nodes (6): SQEO, id, set, SQEO::SQEO(), tqp, type

### Community 130 - "PropagatorLehmann.cpp"
Cohesion: 0.08
Nodes (42): Act(), AOShellsCoverBasis(), BuildSector(), CanonicalOrthogonalization(), Dot(), Key, LehmannTolerances, hermiticity (+34 more)

### Community 131 - "GuiInput.cpp"
Cohesion: 0.15
Nodes (29): ApplyMany(), Check(), CheckSemantics(), CheckSyntax(), Current(), CurrentText(), Dir(), EditBlock() (+21 more)

### Community 132 - "WinSCF.cpp"
Cohesion: 0.21
Nodes (6): WinSCF::Go(), WinSCF::ShutdownWorker(), WinSCF::Start(), WinSCF::Step(), WinSCF::Stop(), WinSCF::StopAndWait()

### Community 133 - "KD"
Cohesion: 0.24
Nodes (4): KD, a, b, KD::KD()

### Community 134 - "OPT.cpp"
Cohesion: 0.06
Nodes (17): ADFT::ADFT(), ADFTClock, ADPT::ADPT(), Basis::Basis(), Integrator, Matrix, Structure, Basis (+9 more)

### Community 135 - "Parameter.h"
Cohesion: 0.16
Nodes (7): Spin, Array, System, Basis, Integrator, Matrix, Species

### Community 136 - "RunArchive"
Cohesion: 0.10
Nodes (13): Blob(), RunArchive, blocks, initial_state, model, opt_cycle, optimizing, recording (+5 more)

### Community 137 - "EPCFunctional.cpp"
Cohesion: 0.20
Nodes (8): BNEps(), BNEpsDensity(), EPCFunctional, EPCResult, electron_gradient, electron_potential, energy_density, proton_potential

### Community 138 - "sstream"
Cohesion: 0.08
Nodes (21): SurfaceFieldData, error, evaluation_seconds, grid_revision, gx, gy, gz, integral (+13 more)

### Community 139 - "Radial"
Cohesion: 0.15
Nodes (12): Matrix, Radial, adrian, lmax, nangp, nradp, r, step (+4 more)

### Community 140 - "ElementCell"
Cohesion: 0.14
Nodes (7): ElementCell, badge, dim, marked, move, supported, z

### Community 141 - "InputModel"
Cohesion: 0.08
Nodes (23): Warnings(), InputModel, basis, gas, geometry_format, geometry_path, grid, grid_block (+15 more)

### Community 142 - "WinPlot::WinPlot"
Cohesion: 0.12
Nodes (5): EyeIcon(), PaletteGradient(), PaletteIcon(), SwatchIcon(), WinPlot::WinPlot()

### Community 143 - "MDSettings"
Cohesion: 0.06
Nodes (28): JobManager::JobManager(), MDSettings, a1, a2, chain, dispersion, drift_fail, drift_min_ps (+20 more)

### Community 144 - ".Report"
Cohesion: 0.12
Nodes (14): AutoViewRange, high, low, negative, positive, valid, SuggestView(), WinPlot::Adjust() (+6 more)

### Community 146 - ".PrepareForSCF"
Cohesion: 0.16
Nodes (5): System::QuantumHydrogenOwners(), ExistingFile(), FindAuxiliaryLibrary(), SiblingFile(), System::System()

### Community 147 - "IRC.cpp"
Cohesion: 0.37
Nodes (15): Apply(), Block(), Complement(), cosine(), dot(), Down(), Internal(), LevenbergStep() (+7 more)

### Community 149 - "string"
Cohesion: 0.23
Nodes (10): system, CopyFile(), Exists(), Notable(), Number(), Quote(), Safe(), Split() (+2 more)

### Community 150 - "CFunctional.cpp"
Cohesion: 0.37
Nodes (3): CFunctional, name, DropEmptySpin()

### Community 152 - "WinFreq"
Cohesion: 0.08
Nodes (19): Agave, QM, WinFreq, agv, fixBox, forceBox, fwhmBox, omegaBox (+11 more)

### Community 153 - "SE.cpp"
Cohesion: 0.15
Nodes (7): LCPLCGM::Clear(), LCPLCGM::Print(), LCPLCGM, plcgm, weight, PLCGM, SE::BuildPLCGMs()

### Community 154 - "GuiPropagator.cpp"
Cohesion: 0.07
Nodes (27): Create(), Finished(), FoldOf(), Go(), Page, panel, Panel, agv (+19 more)

### Community 155 - "Observatory.cpp"
Cohesion: 0.07
Nodes (16): StateText(), ApplyTheme(), TelemetryPanel::Clear(), TelemetryPanel::OnOptReset(), TelemetryPanel::RedrawConvergence(), TelemetryPanel::ShowScf(), FirstFamily(), MakeDock() (+8 more)

### Community 156 - "Cells"
Cohesion: 0.10
Nodes (12): Agave, Cells, agv, changed, items, locked, panel, used (+4 more)

### Community 157 - "MP2Configuration"
Cohesion: 0.12
Nodes (17): MP2Configuration, amplitude_export_threshold, amplitude_nonperturbative, amplitude_warning, contact_tolerance, counting_tolerance, denominator_warning, denominator_zero (+9 more)

### Community 158 - "RouteDefinition"
Cohesion: 0.10
Nodes (19): RouteDefinition, enabled, equivalent_route, final_nalpha, final_nbeta, final_two_s, id, initial_state (+11 more)

### Community 159 - "JobManager.cpp"
Cohesion: 0.35
Nodes (5): SpinNumberMap(), SpinWordMap(), TypeNumberMap(), TypeWordMap(), UpperAscii()

### Community 160 - "ProtonClusters.cpp"
Cohesion: 0.29
Nodes (6): Acc, peak, peak_index, q, r, rr

### Community 164 - "iostream"
Cohesion: 0.09
Nodes (8): QMEngine::QMEngine(), Hessian::Hessian(), OPT::OPT(), Plotter::Plotter(), RelaxedScan::RelaxedScan(), Species, SSQ::SSQ(), Array

### Community 165 - "ModelHessian.cpp"
Cohesion: 0.23
Nodes (10): Distance(), HessianModel, Baker, Fischer, Lindh, Unity, ModelForceConstants(), ModelHessian() (+2 more)

### Community 166 - "AuditRow"
Cohesion: 0.33
Nodes (6): AuditRow, count_mismatch, counting_error, pass, sector, sector_sum_error

### Community 168 - "MPPT.cpp"
Cohesion: 0.07
Nodes (17): MPPT::CancellationRequested(), MPPT::Enabled(), MPPT::LastDiagnostics(), MPPT::LastEnergy(), MPPT::LastRoute(), MPPT::LastRunCertified(), MPPT::LastRunCompleted(), MPPT::LastStatus() (+9 more)

### Community 170 - "Cells::Item"
Cohesion: 0.13
Nodes (11): Cells::Item, check, def, edit, error, key, mark, name (+3 more)

### Community 171 - "Keyword"
Cohesion: 0.09
Nodes (23): Keyword, aliases, allowed, default_value, dependency, group, help, inverted_bool (+15 more)

### Community 173 - "GuiMD.cpp"
Cohesion: 0.08
Nodes (14): Card(), GuiMD::Launch(), GuiMD::Read(), GuiMD::Refresh(), GuiMD::Running(), GuiMD::GuiMD(), Key, def (+6 more)

### Community 174 - "WinADPT"
Cohesion: 0.08
Nodes (19): Agave, QM, WinADPT, agv, alphaResult, alphaTable, atoms, deltaBox (+11 more)

### Community 175 - "WinGeo::DeleteAtom"
Cohesion: 0.23
Nodes (3): WinGeo::ChangeCoordinates(), WinGeo::ChangeUnits(), WinGeo::DeleteAtom()

### Community 176 - ".Natom"
Cohesion: 0.11
Nodes (13): OPT::Move(), SelectedQuantumHydrogens(), AgaveBasisLibraryPath(), System::GhostHydrogenCount(), BohrToAngstrom(), DegreeToRadian(), RadianToDegree(), WinGeo::ExportBatchInput() (+5 more)

### Community 178 - "Field"
Cohesion: 0.15
Nodes (6): AllBasisScope, saved, Field, g, scopes, species

### Community 179 - ".Multiply"
Cohesion: 0.09
Nodes (6): Bessel::Bessel(), PII, sys, System, Symmetry::InerceMatrix(), System::FittingMatrix()

### Community 186 - "MD"
Cohesion: 0.09
Nodes (19): MD::Temperature(), MD, bath, coupling, dof, engine, first, g (+11 more)

### Community 188 - "GM"
Cohesion: 0.19
Nodes (12): GM, GM::Copy(), GM::Kind(), GM::LeftOrder(), GM::Order(), order_left, order_right, GM::Print() (+4 more)

### Community 189 - "TeXSection"
Cohesion: 0.13
Nodes (15): Belongs(), HasColumn(), ResultBlock, name, opt_cycle, scan_point, scf_run, text (+7 more)

### Community 190 - "CutPanel"
Cohesion: 0.11
Nodes (19): CutAtom, name, off, u, v, CutPanel, canvas, close (+11 more)

### Community 194 - "SCF.cpp"
Cohesion: 0.04
Nodes (43): CopyTextFile(), SCF::ClearWorkingFockHistory(), SCF::Converged(), SCF::Cycle(), SCF::DensityError(), SCF::DensityHistory(), SCF::DensityTolerance(), SCF::DIISEnabled() (+35 more)

### Community 197 - "Viewer.cpp"
Cohesion: 0.08
Nodes (8): Agave, QString, EsTranslator, map, Agave, Plotter, System, wheelEvent

### Community 199 - "DispersionD3"
Cohesion: 0.06
Nodes (21): DispersionD2, c6, DispersionD2::DispersionD2(), error, radius, s6, D3C6(), D3Count() (+13 more)

### Community 201 - "Modal"
Cohesion: 0.13
Nodes (13): Modal, act, acted, delay, forced, limit, miss, seen (+5 more)

### Community 203 - "Row"
Cohesion: 0.11
Nodes (19): onStale, Cells::Refresh(), Defaults(), Kind, Bool, Num, Pick, Row (+11 more)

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
Cohesion: 0.18
Nodes (6): Color(), Sheet(), Token, dark, light, name

### Community 209 - "JobManager::Load"
Cohesion: 0.09
Nodes (7): ResetSession(), JobManager::Load(), accepted, WinProp::OpenMP2Criteria(), WinSCF::OpenAccelerationDialog(), WinSCF::OpenConvergenceDialog(), WinSCF::OpenTheoryDialog()

### Community 210 - "Bessel.cpp"
Cohesion: 0.38
Nodes (4): Bessel, nztab, SKMSTab, Matrix

### Community 215 - "Curve.cpp"
Cohesion: 0.15
Nodes (9): Curve::Curve(), Curve::HighlightPoint(), Curve::minimumSizeHint(), Curve::Redraw(), Curve::setAntialiased(), Curve::SetBounds(), Curve::SetData(), Curve::setTransformed() (+1 more)

### Community 216 - "RTADFT"
Cohesion: 0.05
Nodes (25): RTADFT::Setup(), RTADFT::Step(), RTADFT, energy_tolerance, field_amplitude, field_coupling_energy, field_free_energy, field_type (+17 more)

### Community 217 - ".Run"
Cohesion: 0.18
Nodes (6): Counts(), Csv, DeltaSCF, ProtonSpecies(), ReadCsv(), to_string_p()

### Community 218 - "QLabel"
Cohesion: 0.15
Nodes (12): QPushButton, AlgoRow, name, now, worry, Band, state, why (+4 more)

### Community 219 - "JobManager.cpp"
Cohesion: 0.06
Nodes (21): QM, QM, Engine, Engine, NoseHoover, QM, System, NMRNucleus (+13 more)

### Community 220 - "NoseHoover"
Cohesion: 0.12
Nodes (10): NoseHoover::Energy(), NoseHoover, dof, heat, kT, length, omega, Q (+2 more)

### Community 221 - "EnergyGradient"
Cohesion: 0.09
Nodes (15): EnergyGradient, dipole, energy, failure, gradient, gradient_complete, ok, polar (+7 more)

### Community 222 - "WinElement"
Cohesion: 0.18
Nodes (7): QToolButton, WinElement, element, public, selected_element, WinElement::WinElement(), QGridLayout

### Community 223 - "CFP.cpp"
Cohesion: 0.17
Nodes (3): CFP::CFP(), potential, CFP::HasPotential()

### Community 224 - "QWidget"
Cohesion: 0.36
Nodes (5): At(), Create(), Describe(), Rows(), Show()

### Community 226 - "ResultTable"
Cohesion: 0.20
Nodes (6): QM, ResultTable, closed, name, qm, ResultTable::ResultTable()

### Community 228 - "PeriodicFamilyId"
Cohesion: 0.17
Nodes (12): PeriodicFamilyId, PF_ACTINIDE, PF_ALKALI, PF_ALKALINE, PF_COUNT, PF_HALOGEN, PF_LANTHANIDE, PF_METALLOID (+4 more)

### Community 230 - "LehmannState"
Cohesion: 0.17
Nodes (12): LehmannState, eigenvalue, energy, nalpha, nbeta, rayleigh, residual, root (+4 more)

### Community 231 - "WinSCF::WinSCF"
Cohesion: 0.11
Nodes (7): WinSCF::LoadedCheckpoint(), WinSCF::RefreshGraphs(), WinSCF::ResetForNewGeometry(), WinSCF::Setup(), ScientificSpin(), ValidateSCFSelection(), WinSCF::WinSCF()

### Community 232 - "Surface::Compute"
Cohesion: 0.12
Nodes (3): Surface::BuildFukui(), Surface::Compute(), Surface::FinalizeField()

### Community 233 - "ThermoPoint"
Cohesion: 0.15
Nodes (13): ThermoPoint, cp, g, gq, h, hq, P, s (+5 more)

### Community 234 - "Primitive"
Cohesion: 0.25
Nodes (9): Make(), Primitive, atom, axis, Kind, Bend, Dihedral, LinearBend (+1 more)

### Community 236 - "WinAngular.h"
Cohesion: 0.14
Nodes (10): Agave, QDoubleSpinBox, QLabel, QM, QProgressBar, QPushButton, QSpinBox, QTableWidget (+2 more)

### Community 237 - "IntegralMatrix"
Cohesion: 0.11
Nodes (18): BuildSpinDiagnostics(), FlattenShells(), IntegralBlock, v, SemiCanonicalize(), SemiGuard, Saved, c (+10 more)

### Community 238 - "DenominatorRow"
Cohesion: 0.17
Nodes (11): DenominatorRow, amplitude_norm, count_below_ten_warning, count_below_warning, count_total, count_zero, maximum_amplitude, min_excitation (+3 more)

### Community 239 - "PairRow"
Cohesion: 0.17
Nodes (11): PairRow, channel, energy, model, occupied_a, occupied_b, sector, species_a (+3 more)

### Community 242 - "RunIRC"
Cohesion: 0.20
Nodes (6): Path, engine, error, h, sm, RunIRC()

### Community 243 - "BNTerms"
Cohesion: 0.25
Nodes (7): BNTerms, g, gg, h, n, ng, nn

### Community 244 - "Row"
Cohesion: 0.18
Nodes (11): Row, angular, conserved, heat, kinetic, momentum, potential, step (+3 more)

### Community 245 - "GeometryFrame"
Cohesion: 0.18
Nodes (10): GeometryFrame, achieved, cycle, energy, opt_converged, reason, scan_point, scf_converged (+2 more)

### Community 246 - "WinFreq.cpp"
Cohesion: 0.14
Nodes (7): WinFreq::SaveImage(), SpectrumView, freq, fwhm, inten, public, QPainter

### Community 249 - "SpinRow"
Cohesion: 0.18
Nodes (11): SpinRow, contamination, model, ms, nalpha, nbeta, species, status (+3 more)

### Community 250 - ".FieldKind"
Cohesion: 0.23
Nodes (5): Surface::BuildPairField(), Surface::CacheKey(), Surface::IsNonNegativeField(), Filled(), HasDensity()

### Community 252 - "SectorRow"
Cohesion: 0.22
Nodes (8): SectorRow, computed, energy, excitations, model, present, sector, status

### Community 253 - "ChannelRow"
Cohesion: 0.25
Nodes (7): ChannelRow, channel, energy, excitations, model, sector, status

### Community 256 - "TimerRow"
Cohesion: 0.33
Nodes (6): TimerRow, peak_bytes, sector, stage, threads, wall

### Community 258 - "GradientShellRef"
Cohesion: 0.18
Nodes (11): Gradient::EvaluateHFFourCenterDerivative(), GradientERI(), GradientFourBlock, v, GradientShellRef, atom, offset, r (+3 more)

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

### Community 266 - "WinSCF.h"
Cohesion: 0.18
Nodes (7): Agave, Curve, QComboBox, QDoubleSpinBox, QLabel, QM, QThread

### Community 268 - "WinProp.h"
Cohesion: 0.20
Nodes (7): Agave, Curve, QLabel, QM, QPushButton, QSpinBox, QTableWidget

### Community 270 - "LehmannResult"
Cohesion: 0.04
Nodes (46): LehmannModel, core_energy, g, h, norb, s, LehmannPole, amplitude (+38 more)

### Community 271 - "SQO.h"
Cohesion: 0.33
Nodes (5): LCSumKDC, SQC, SQEO, SumSQC, Tag

### Community 272 - "LocalDescriptors"
Cohesion: 0.33
Nodes (6): LocalDescriptors, gradient, pauli, rho, tau, weizsaecker

### Community 273 - "PB45Identity"
Cohesion: 0.40
Nodes (5): FindPB45Identity(), PB45Identity, name, primitive_fingerprint, record_sha256

### Community 274 - ".Diagonalize"
Cohesion: 0.60
Nodes (3): LapackComplexImag(), LapackComplexReal(), MakeLapackComplex()

### Community 281 - "IRCSettings"
Cohesion: 0.17
Nodes (10): IRCSettings, direction, hessian_step, mass_weighted, max_steps, requested, step, tolerance (+2 more)

### Community 283 - "FieldType"
Cohesion: 0.50
Nodes (4): FieldType, FIELD_GAUSSIAN, FIELD_KICK, FIELD_NONE

### Community 290 - "WinSpecies::WinSpecies"
Cohesion: 0.09
Nodes (9): WinSpecies::CommitBasisText(), WinSpecies::Default(), WinSpecies::SyncMultiplet(), MultipletName(), ParticleSpin, PrimaryBasisLibraryPath(), ReadBasisNames(), ReadPositronNames() (+1 more)

### Community 292 - "Series"
Cohesion: 0.29
Nodes (5): Series, name, style, tone, y

### Community 293 - "CritState"
Cohesion: 0.08
Nodes (20): Criterion, adft_only, key, name, CriterionApplies(), CritState, CRIT_CERTIFIED, CRIT_INFO (+12 more)

### Community 296 - "Mark"
Cohesion: 0.29
Nodes (3): Mark, label, x

### Community 297 - "Species"
Cohesion: 0.29
Nodes (7): Species, alpha, beta, passed, r, rho, value

### Community 304 - "SE"
Cohesion: 0.32
Nodes (5): LCPLCGM, SE, kind, lcplcgm, order

### Community 305 - "CutCanvas"
Cohesion: 0.12
Nodes (13): CutCanvas::Area(), CutCanvas, contours, cursor, CutCanvas::CutCanvas(), data, CutPanel::CutPanel(), QLabel (+5 more)

### Community 314 - "FittedCoulombPotentialOnGrid"
Cohesion: 0.43
Nodes (4): Surface::BuildLocalPotential(), ExternalPotentialAtPoint(), FittedCoulombPotentialOnGrid(), Surface::Surface()

### Community 316 - "GuiCriteria.cpp"
Cohesion: 0.20
Nodes (5): Cells::Cells(), Fixed, method, name, text

### Community 317 - "impl"
Cohesion: 0.50
Nodes (3): impl, cancel_requested, last

### Community 322 - "WinADPT::ComputeOrbital"
Cohesion: 0.33
Nodes (3): WinADPT::ComputeOrbital(), WinADPT::ComputePolarizability(), WinADPT::Refusal()

## Knowledge Gaps
- **2379 isolated node(s):** `ok`, `type`, `spin`, `energy`, `eps_homo` (+2374 more)
  These have ≤1 connection - possible missing edges or undocumented components. (Counts symbols only; 3532 node(s) total have ≤1 connection when file, concept and rationale nodes are included.)
- **158 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `SCF` connect `SCF` to `Species`, `OPT`, `WinSCF.cpp`, `Gradient`, `WinSCF`, `.Run`, `System`, `Viewer`, `GuiPropagator.cpp`, `QM`, `Observatory.cpp`, `RelaxedScan`, `OPT.cpp`, `iostream`, `.WriteEnergyReport`, `Checkpoint.cpp`, `WinFreq::Compute`, `Matrix.h`, `NMR.cpp`, `SCFSnapshotPtr`, `SCF.cpp`, `WinADPT::ComputeOrbital`, `JobManager::Load`, `RTADFT`, `.Run`, `Atom`, `JobManager.cpp`, `JobManager::Run`, `WinSCF::WinSCF`, `WinProp.cpp`, `.RunInternal`, `ConceptualSet`?**
  _High betweenness centrality (0.074) - this node is a cross-community bridge._
- **Are the 48 inferred relationships involving `SCF` (e.g. with `.Conceptual()` and `.ExactExchangeSpecies()`) actually correct?**
  _`SCF` has 48 INFERRED edges - model-reasoned connections that need verification._
- **What connects `ok`, `type`, `spin` to the rest of the system?**
  _2379 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `SCF` be split into smaller, more focused modules?**
  _Cohesion score 0.013533954303001354 - nodes in this community are weakly interconnected._
- **Why does `Species` connect `Species` to `JobManager::Run`, `Basis`, `iostream`, `.WriteEnergyReport`, `.OneParticleMatrix`, `Checkpoint.cpp`, `.PrepareForSCF`, `ProtonClusters.h`, `.Multiply`, `Species`, `Matrix`, `ADFT`, `RTADFT`, `Matrix.h`, `Evaluator.cpp`?**
  _High betweenness centrality (0.036) - this node is a cross-community bridge._
- **Are the 2 inferred relationships involving `WinPlot` (e.g. with `main()` and `MoleculeBox()`) actually correct?**
  _`WinPlot` has 2 INFERRED edges - model-reasoned connections that need verification._
- **Should `WinPlot` be split into smaller, more focused modules?**
  _Cohesion score 0.018208661417322834 - nodes in this community are weakly interconnected._