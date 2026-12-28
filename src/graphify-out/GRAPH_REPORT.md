# Graph Report - src  (2026-12-28)

## Corpus Check
- 274 files · ~317,155 words
- Verdict: corpus is large enough that graph structure adds value.
- Unclassified: 10 file(s) not represented in the graph (top: .pro 2, .xyz 2, (none) 1)

## Summary
- 7262 nodes · 15659 edges · 396 communities (237 shown, 159 thin omitted)
- Extraction: 84% EXTRACTED · 16% INFERRED · 0% AMBIGUOUS · INFERRED: 2503 edges (avg confidence: 0.85)
- Token cost: 0 input · 0 output

## Graph Freshness
- Built from commit: `98c74d39`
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
- .ActiveSpinBlocks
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
- OPT.cpp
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
- PropagatorFock.cpp
- Matrix.h
- ClusterResult
- Internals
- NMR.cpp
- MDAnalysis
- SCFWorker
- TDDFT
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
- width
- OptSnapshot
- WinRT::Setup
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
- PropagatorRun.cpp
- Vibrations
- LOI
- LOLOI
- WinAngular::Render
- LehmannResult
- vector
- WinPlot.cpp
- ConceptualSet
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
- RTADFT::Setup
- KD
- vector
- Parameter.h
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
- main
- string
- SurfaceFieldData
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
- Card
- WinADPT
- .Natom
- BohrToAngstrom
- Field
- WinPlot::RefreshFields
- MD
- GM
- TeXSection
- CutPanel
- StaticOrbitalRow
- SCF.cpp
- EsTranslator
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
- Basis
- WinSpecies.cpp
- RTADFT
- .Run
- GuiMD.h
- string
- NoseHoover
- EnergyGradient
- WinElement
- .FindSpeciesIndex
- Species
- Set
- ResultTable
- PeriodicFamilyId
- Evaluator.h
- GridResults
- ClusterRegion
- Primitive
- Bar
- IntegralMatrix
- DenominatorRow
- PairRow
- RunIRC
- Snapshot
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
- Integrator
- TimerRow
- DecimalPoint
- GradientShellRef
- FrozenOrbitalRow
- Point
- Energy
- MP2Algebra.h
- GradientTermStatus
- SciField
- WinOPT::Setup
- ClusterOptions
- LehmannResult
- SQO.h
- WinRT::Step
- AngularSnapshot
- Cells::Refresh
- Preview
- Drift
- PRFO
- WinAngular::WinAngular
- AllBasisScope
- IRCSettings
- Every
- FieldType
- Gradient.h
- Group
- AllBasisScope
- LayerNameButton
- Series
- CritState
- AutoViewRange
- Key
- InversionSolver
- SCFWorker::SCFWorker
- ClusterPair
- Label
- CutCanvas
- .Analyze
- Blob
- WinAngular::CheckRequirement
- WinADPT::ComputeConceptual
- Kind
- ADFT::ADFT
- FittedCoulombPotentialOnGrid
- GuiMD::Finished
- GuiCriteria.cpp
- Integrator.h
- WinADPT::ComputeOrbital
- ADPT::ADPT
- QMEngine::QMEngine
- Hessian::Hessian
- OPT::OPT
- QM::QM
- RelaxedScan::RelaxedScan

## God Nodes (most connected - your core abstractions)
1. `SCF` - 389 edges
2. `WinPlot` - 252 edges
3. `Species` - 199 edges
4. `System` - 156 edges
5. `TelemetryPanel` - 144 edges
6. `Plotter` - 113 edges
7. `OPT` - 112 edges
8. `WinGeo` - 105 edges
9. `JobManager` - 103 edges
10. `WinSCF` - 89 edges

## Surprising Connections (you probably didn't know these)
- `TelemetryPanel::TelemetryPanel()` --calls--> `recompute`  [INFERRED]
  Observatory.cpp → Observatory.h
- `WinSCF::OpenTheoryDialog()` --calls--> `accepted`  [INFERRED]
  WinSCF.cpp → RunArchive.h
- `ADFT::PotentialAndEnergy()` --calls--> `GetBasis()`  [INFERRED]
  ADFT.cpp → Evaluator.cpp
- `GuiDriver::Run()` --references--> `Agave`  [INFERRED]
  GuiDriver.cpp → Agave.h
- `Preview()` --references--> `Agave`  [INFERRED]
  GuiInput.cpp → Agave.h

## Import Cycles
- None detected.

## Communities (396 total, 159 thin omitted)

### Community 0 - "SCF"
Cohesion: 0.01
Nodes (130): Matrix, MulticomponentDIIS, QM, SCF, active_mixing, adft_fit_pass, adft_minmax_pass, block_residual_pass (+122 more)

### Community 1 - "WinPlot"
Cohesion: 0.02
Nodes (120): Viewer::DrawLegend(), Agave, WinPlot::LiveEvery(), WinPlot::ShowBoxInfo(), WinPlot::ShowReasons(), CutPanel, GuiSection, PlotFrame (+112 more)

### Community 2 - "Species"
Cohesion: 0.02
Nodes (96): Array, Basis, ComplexMatrix, ECP, Species, auxis, basis, basisname (+88 more)

### Community 3 - "OPT"
Cohesion: 0.03
Nodes (55): OPT::Converged(), OPT::LastReason(), OPT::Move(), OPT::Stopped(), Gradient, Internals, OPT, armijo (+47 more)

### Community 4 - "GuiDriver.cpp"
Cohesion: 0.25
Nodes (12): Capture(), Clean(), Find(), FindItem(), FindTab(), GuiDriver::DumpUI(), GuiDriver::Run(), OpenCheckpoint() (+4 more)

### Community 5 - "Parameter.h"
Cohesion: 0.20
Nodes (7): GAPP::NumberOfHoles(), GAPP::NumberOfParticles(), GAPP, GAPP::GAPP(), method, sys, System

### Community 6 - "Gradient"
Cohesion: 0.11
Nodes (14): Gradient::BuildTermStatus(), Gradient::EvaluateAnalytical(), Gradient::Gradient(), Gradient::IsComplete(), Gradient::NuclearRepulsion(), Gradient::Refused(), Gradient, complete (+6 more)

### Community 7 - ".ActiveSpinBlocks"
Cohesion: 0.08
Nodes (19): ADFTSeconds(), ADFT::EvaluateFittedCoulombEnergy(), ADFT::GlobalChargeCoefficients(), ADFT::PotentialAndEnergy(), EPCKindOf(), EPCPartner(), PolFloor(), Gradient::EvaluateADFTAuxiliaryMetricDerivative() (+11 more)

### Community 8 - "Symmetry"
Cohesion: 0.07
Nodes (31): Basis, Symmetry::GASE(), Symmetry::HasI(), Symmetry::PointGroup(), LOLOI, Matrix, Structure, Symmetry (+23 more)

### Community 9 - "WinSCF"
Cohesion: 0.03
Nodes (48): Agave, WinSCF::FlushView(), WinSCF::LoadedCheckpoint(), WinSCF::ResetForNewGeometry(), WinSCF::SaveResults(), WinSCF::Setup(), QButtonGroup, QComboBox (+40 more)

### Community 11 - "Structure"
Cohesion: 0.09
Nodes (4): Atom, Structure, atom, AngstromToBohr()

### Community 12 - "WinRT"
Cohesion: 0.04
Nodes (36): Agave, WinRT::RefreshCurve(), WinRT::SaveTrace(), WinRT::SetGraphical(), WinRT::Stop(), WinRT::SyncField(), Curve, QM (+28 more)

### Community 13 - "ThermalOccupations"
Cohesion: 0.07
Nodes (22): SCF::Guess(), SCF::MerminEnabled(), SCF::MerminEnsembleName(), SCF::MerminTemperature(), SCF::ParticleError(), Species, ThermalOccupations, chemical_potential (+14 more)

### Community 14 - "WinQM"
Cohesion: 0.06
Nodes (35): Agave, GuiMD, QM, System, WinADPT, WinAngular, WinFreq, WinOPT (+27 more)

### Community 15 - "Curve"
Cohesion: 0.05
Nodes (32): Curve, antialiased, brush, Curve::Curve(), Curve::HighlightPoint(), Curve::minimumSizeHint(), Curve::paintEvent(), pen (+24 more)

### Community 16 - "ComplexMatrix"
Cohesion: 0.10
Nodes (9): ComplexMatrix, dim_col, dim_row, ivalues, rvalues, LapackComplexImag(), LapackComplexReal(), MakeLapackComplex() (+1 more)

### Community 19 - "SCF::Step"
Cohesion: 0.07
Nodes (7): SCF::AufbauWarning(), SCF::ConfigureDIIS(), SCF::Retry(), SCF::SeekConvergence(), SCF::SmearNow(), SCF::Step(), SCF::CheckStability()

### Community 20 - "WinOPT"
Cohesion: 0.06
Nodes (20): Agave, WinOPT::SaveResults(), WinOPT::SetGraphical(), WinOPT::Setup(), WinOPT::Start(), WinOPT::Stop(), QM, WinOPT (+12 more)

### Community 21 - "Species"
Cohesion: 0.05
Nodes (19): AddCoulombBlock(), AddExchangeBlock(), BlockMaxAbs(), Species::EnsureSchwarzBounds(), Species::EvaluateDipoleMatrices(), Species::EvaluateFittingCoefficients(), Species::SelfCoulombEnergy(), ElapsedSeconds() (+11 more)

### Community 22 - "System"
Cohesion: 0.03
Nodes (68): SCF::Energy(), Basis, System::AuxiliaryBasisName(), System::AuxiliaryLibraryPath(), System::CertifyGSolver(), System::ClearSCFData(), System::Energy(), System::FixedProtonOnH() (+60 more)

### Community 23 - "ADFT"
Cohesion: 0.04
Nodes (41): ADFT, ec, ec_pair, ec_same_species, epc_available, epc_energy, epc_functional_name, epc_species (+33 more)

### Community 24 - "Viewer.cpp"
Cohesion: 0.06
Nodes (14): Agave, AtomVisible(), Plotter, SelectedAtoms(), SetSelection(), System, Viewer::DrawStrings(), Viewer::keyPressEvent() (+6 more)

### Community 25 - "MulticomponentDIIS"
Cohesion: 0.05
Nodes (26): BuildResidual(), MulticomponentDIIS::Enabled(), MulticomponentDIIS::HistorySize(), MulticomponentDIIS::LastCoefficients(), MulticomponentDIIS::LastConditionProxy(), MulticomponentDIIS::LastMaxCoefficient(), MulticomponentDIIS::LastStatus(), MulticomponentDIIS::Reset() (+18 more)

### Community 26 - "PBC"
Cohesion: 0.06
Nodes (25): ComplexMatrix, PBC, A1, A2, A3, B1, B2, B3 (+17 more)

### Community 27 - "QM"
Cohesion: 0.04
Nodes (49): ADFT, ADPT, QM::PrepareForADPT(), QM::PrepareForRT(), QM::PrepareForTDDFT(), MPPT, OPT, PBC (+41 more)

### Community 28 - "Lebedev.cpp"
Cohesion: 0.07
Nodes (41): Becke, derivative_partition_product, derivative_product_jacobian, derivative_radius, derivative_radius_jacobian, derivative_sum_jacobian, derivative_workspace_atoms, gen_oh() (+33 more)

### Community 29 - "fstream"
Cohesion: 0.08
Nodes (23): Hessian::Compute(), Engine, Hessian, asymmetry, dalpha, dipole_derivatives, dmu, e0 (+15 more)

### Community 30 - "WinGeo"
Cohesion: 0.04
Nodes (39): Agave, WinGeo::RedoGeometry(), WinGeo::RememberGeometry(), WinGeo::ShowSelection(), WinGeo::UndoGeometry(), QAction, QComboBox, QLabel (+31 more)

### Community 32 - "Reflow"
Cohesion: 0.09
Nodes (9): Reflow::Break(), Reflow::minimumSize(), Reflow::~Reflow(), Reflow::sizeHint(), GuiReflow::Rewrap(), Reflow, ends, items (+1 more)

### Community 33 - "Basis"
Cohesion: 0.09
Nodes (9): Basis, mol, nco, nuclear_basis_hash, proton_template_hash, set, spherical_primary, Set (+1 more)

### Community 34 - "JobManager"
Cohesion: 0.02
Nodes (84): JobManager, adpt_orbitals, adpt_polar, adpt_requested, adpt_spin, adpt_type, angular_degeneracy_tol, angular_grid_tol (+76 more)

### Community 35 - "RelaxedScan"
Cohesion: 0.07
Nodes (10): RelaxedScan::Save(), RelaxedScan::Step(), RelaxedScan::Total(), RelaxedScan, axes, next_point, opt_settings, qm (+2 more)

### Community 36 - "OPT.cpp"
Cohesion: 0.17
Nodes (4): OPT::Step(), SymmetricEigen(), UpdateMSP(), UpdateTrust()

### Community 37 - "WinTDDFT"
Cohesion: 0.06
Nodes (23): Agave, Curve, QComboBox, QM, WinTDDFT, agv, energies, error (+15 more)

### Community 38 - "TelemetryPanel"
Cohesion: 0.02
Nodes (84): TelemetryPanel::ResetMethods(), TelemetryPanel::ShowScf(), TelemetryPanel, adftBounds, adftCard, adftRun, angPage, angRows (+76 more)

### Community 39 - "FrameChrome.cpp"
Cohesion: 0.13
Nodes (6): Agave::Agave(), EdgesAt(), Filter, win, Install(), QMainWindow

### Community 40 - "JobManager::Run"
Cohesion: 0.08
Nodes (8): JobManager::Run(), OPT::Theory(), SCF::FinalMatrixDiagnosticsPass(), SCF::MaximumBlockResidualRMS(), SCF::MaximumElementCommutator(), SCF::WriteEnergyTermTimingReport(), SCF::WriteHydrogenReports(), WinSCF::Sync()

### Community 41 - "Shell"
Cohesion: 0.07
Nodes (18): Shell::EvaluateRadius(), Shell::PrintOut(), Shell::Radius(), Shell, cartesian_to_spherical, d, input_d, is_normalized (+10 more)

### Community 42 - "WinProp"
Cohesion: 0.04
Nodes (39): WinProp::CancelMP2(), WinProp::DefaultOrbitals(), WinProp::MP2Finished(), WinProp::RunMP2(), WinProp::SyncMP2FromModel(), WinProp::UpdateEquation(), WinProp, agv (+31 more)

### Community 44 - "Checkpoint.cpp"
Cohesion: 0.09
Nodes (25): Agave::ReadFile(), BasisLibraryPath(), BasisRecord, atomic_number, name, shell, type, Checkpoint (+17 more)

### Community 45 - "Grid.cpp"
Cohesion: 0.11
Nodes (9): BeckeCutoff3(), CalculateBeckeWeights(), Grid, dstep, Grid::Grid(), npoint, revision, vertex (+1 more)

### Community 46 - "CFP"
Cohesion: 0.06
Nodes (26): CFP, basis, becke, bessel, CFP::CFP(), cfpr, cfpw, current_potential (+18 more)

### Community 48 - "Atom"
Cohesion: 0.06
Nodes (32): Atom, angle, Atom::Atom(), atomic_number, bond, dihedral, Atom::Distance(), Atom::GetColor() (+24 more)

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
Cohesion: 0.05
Nodes (30): Surface::FinalizeField(), Surface::IsSignedField(), Grid, Surface, cmap, color, color_field, color_field_name (+22 more)

### Community 53 - "Block"
Cohesion: 0.09
Nodes (26): Block, c0, n, pair_, sp, spins, w, Dot() (+18 more)

### Community 54 - "Canvas"
Cohesion: 0.04
Nodes (40): Arrow, add, alpha, from, to, Canvas, agv, all (+32 more)

### Community 55 - "WinSpecies"
Cohesion: 0.04
Nodes (37): Counts(), QShowEvent, WinSpecies::ApplyHydrogenSelection(), WinSpecies::ClearHydrogenSelection(), WinSpecies::CommitBasisText(), WinSpecies::Default(), WinSpecies::RefreshHydrogenCenters(), WinSpecies::SelectAllHydrogens() (+29 more)

### Community 56 - "SQO"
Cohesion: 0.15
Nodes (5): GM::GetSum(), SQO::SetAsMPV(), SQO, sumsqc, weight

### Community 57 - "Plotter"
Cohesion: 0.04
Nodes (44): Agave, Plotter::Clear(), Plotter::ClearFieldCache(), Plotter::CurrentPlotStyle(), Plotter::CurrentPlotType(), Plotter::DrawPlaneFrames(), Plotter::FieldCacheBytes(), Plotter::FramedPlanes() (+36 more)

### Community 58 - "Vector"
Cohesion: 0.18
Nodes (5): Matrix, Vector, x, y, z

### Community 59 - "PropagatorFock.cpp"
Cohesion: 0.17
Nodes (15): PropagatorPlan, proton_orbitals, routes, states, Choose(), FockColumn(), FockExpansion(), FockKey() (+7 more)

### Community 60 - "Matrix.h"
Cohesion: 0.08
Nodes (18): ADPT, alchemical, converged, electric_field, geometrical, keep_fukui, orbital_occupation, perturbation_label (+10 more)

### Community 61 - "ClusterResult"
Cohesion: 0.15
Nodes (12): ClusterResult, box, error, main, mass, mesh, nprotons, origin (+4 more)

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
Cohesion: 0.08
Nodes (15): SCFWorker::WaitUntilIdle(), QM, SCFWorker, cancelled_through, pause_requested, public, qm, run_mutex (+7 more)

### Community 66 - "TDDFT"
Cohesion: 0.09
Nodes (16): Basis, Becke, LOI, LOLOI, Matrix, QM, Shell, SQC (+8 more)

### Community 68 - "CoordCanvas"
Cohesion: 0.10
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
Cohesion: 0.04
Nodes (44): Agave, WinAngular::Cancel(), WinAngular::Save(), QComboBox, QDoubleSpinBox, QLabel, QM, QProgressBar (+36 more)

### Community 74 - "DFT"
Cohesion: 0.05
Nodes (33): CFunctional, name, DropEmptySpin(), CFunctional, DFT::InitializeStorage(), DFT, becke, cfunctional (+25 more)

### Community 75 - "ECP.cpp"
Cohesion: 0.15
Nodes (8): ECP, angint, bastab, ECP::ECP(), rint, slaa, slab, Species

### Community 76 - "LCSQC"
Cohesion: 0.18
Nodes (12): LCSQC, LCSQC::AddLCSQC(), LCSQC::AddSQC(), LCSQC::Clear(), LCSQC::Copy(), LCSQC::Delete(), LCSQC::MultiplyLCSQC(), LCSQC::Print() (+4 more)

### Community 77 - "Observatory.cpp"
Cohesion: 0.09
Nodes (28): ApplyTheme(), Badge(), Caption(), Card(), CycleChart::Describe(), TelemetryPanel::RedrawConvergence(), CycleChart::CycleChart(), ErrorLine() (+20 more)

### Community 78 - "Propagator.cpp"
Cohesion: 0.14
Nodes (29): BuildPropagatorPlan(), Canonical(), Contains(), Expand(), Find(), HalfText(), MultipletList(), ParsePropagatorInput() (+21 more)

### Community 79 - "Integrator.cpp"
Cohesion: 0.33
Nodes (3): GammaCoulomb(), Integrator, Integrator::Integrator()

### Community 80 - "Plot"
Cohesion: 0.09
Nodes (15): Mark, label, x, Plot, cursor, log, marks, message (+7 more)

### Community 81 - "PLCGM"
Cohesion: 0.14
Nodes (7): GM, LCGM, LCSQC, LCSumKDC, PLCGM, kind, lcgm

### Community 82 - "RunData"
Cohesion: 0.06
Nodes (34): impl, cancel_requested, last, RunData, algebra_ok, amplitudes, amplitudes_truncated, audit (+26 more)

### Community 83 - "Equation.cpp"
Cohesion: 0.12
Nodes (15): Block(), Caption(), EquationImage, mask, natural, tinted, tintedLight, Find() (+7 more)

### Community 84 - "LCSumKDC"
Cohesion: 0.14
Nodes (5): LCSumKDC, sumkdc, weight, SQC, SumKDC

### Community 85 - "WinPlot::UpdateCut"
Cohesion: 0.13
Nodes (10): WinPlot::AdjustBox(), WinPlot::DescribePlane(), WinPlot::FillFrameAtoms(), WinPlot::FitBox(), WinPlot::FrameChanged(), WinPlot::LoadedCheckpoint(), WinPlot::ResetEndpoints(), FrameLattice() (+2 more)

### Community 86 - "Matrix"
Cohesion: 0.06
Nodes (19): ResponseEigenvalue(), Array::Array(), Bessel::Bessel(), InverseCholesky(), InverseEVD(), InverseLU(), InverseQR(), InverseSVD() (+11 more)

### Community 87 - "CycleChart"
Cohesion: 0.04
Nodes (41): Agave, Cells, CoordPlot, InputBuilder::SyncFromModel(), CycleChart, band, decades, has_reference (+33 more)

### Community 88 - "LCGM"
Cohesion: 0.13
Nodes (6): GM, LCGM, gm, weight, LCSumKDC, SQC

### Community 89 - "ScanAxis"
Cohesion: 0.13
Nodes (14): GeometryConstraints, axes, targets, tolerance, ScanAxis, atoms, first, kind (+6 more)

### Community 90 - "Tag"
Cohesion: 0.15
Nodes (6): Tag, label, number_of_excitations, order, Tag::Tag(), type

### Community 91 - "QMEngine"
Cohesion: 0.09
Nodes (12): QMEngine::LastSCFCycles(), QMEngine::Natom(), Engine, terms, want_dipole, want_polar, QM, QMEngine (+4 more)

### Community 92 - "WinGeo::RefreshPalette"
Cohesion: 0.11
Nodes (12): PeriodicCell(), PeriodicFamily(), PeriodicName(), PeriodicSymbol(), SelectedQuantumHydrogens(), AgaveBasisLibraryPath(), AtomDrawIcon(), WinGeo::RefreshMarkers() (+4 more)

### Community 93 - "Evaluator.cpp"
Cohesion: 0.10
Nodes (23): GetBasis(), GetBasisDerivatives(), GetChargeDensity(), GetChargeDensityDerivatives(), GetDensityLike(), GetDensityLikeDerivatives(), GetFukui(), GetFukuiDerivatives() (+15 more)

### Community 94 - "GuiMD"
Cohesion: 0.06
Nodes (29): GuiMD::Refresh(), GuiMD::Running(), GuiMD, agv, atoms, bandState, bandWhy, base (+21 more)

### Community 95 - "width"
Cohesion: 0.11
Nodes (10): FitTabs, width, Viewer::ChangeTags(), Viewer::FitToScene(), Viewer::Grab(), Viewer::initializeGL(), Viewer::MoleculeBounds(), Viewer::paintGL() (+2 more)

### Community 96 - "OptSnapshot"
Cohesion: 0.09
Nodes (20): OptSnapshot, axes, converged, cycle, done, energy, max_disp, max_force (+12 more)

### Community 97 - "WinRT::Setup"
Cohesion: 0.18
Nodes (3): RTADFT::RTADFT(), AttosecondToAU(), WinRT::Setup()

### Community 98 - "SpinCSF.cpp"
Cohesion: 0.12
Nodes (21): Expansion, SpinCSF::Apply(), SpinCSF::Build(), SpinCSF::Determinants(), SpinCSF::HasMultiplet(), SpinCSF::MaxAsymmetry(), SpinCSF::MultipletFromName(), SpinCSF::MultipletName() (+13 more)

### Community 99 - "Lex"
Cohesion: 0.16
Nodes (19): B(), Find(), Fold(), InputKeywords(), IsNumber(), IsOn(), Lex(), Put() (+11 more)

### Community 101 - "Array"
Cohesion: 0.16
Nodes (15): Array, Array::Add(), Array::Copy(), dim, Array::Fill(), Array::Scale(), Array::SetValue(), Array::SetZero() (+7 more)

### Community 102 - "ObservatoryHeader"
Cohesion: 0.15
Nodes (12): ObservatoryHeader::RefreshIdle(), ObservatoryHeader, agv, cycle, last, method, model, public (+4 more)

### Community 103 - "FitOnResize"
Cohesion: 0.33
Nodes (3): FitOnResize, fit, TableFit

### Community 104 - "Agave"
Cohesion: 0.13
Nodes (11): Agave, input_file, program_name, qm, status, sys, QM, System (+3 more)

### Community 106 - "FockKet"
Cohesion: 0.09
Nodes (17): Agave, QString, QWidget, FockKet, alpha, beta, determinants, ket (+9 more)

### Community 107 - "StaticReport"
Cohesion: 0.14
Nodes (13): StaticObservable, error, name, status, tol, unit, value, StaticReport (+5 more)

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
Cohesion: 0.22
Nodes (7): Harmonic, ctostm, ptostm, stoctm, DoubleFactorial(), Factorial(), Noverk()

### Community 113 - "PropagatorRun.cpp"
Cohesion: 0.23
Nodes (9): PropagatorPartial, PropagatorStage, Compute(), EtaScan(), Publish(), RunPropagator(), Sci(), Since() (+1 more)

### Community 114 - "Vibrations"
Cohesion: 0.10
Nodes (15): q_dummy(), Vibrations, depol_p, depol_u, failure, frequency, intensity, mass (+7 more)

### Community 116 - "LOLOI"
Cohesion: 0.20
Nodes (3): LOI, LOLOI, loi

### Community 117 - "WinAngular::Render"
Cohesion: 0.22
Nodes (8): Cell(), WinAngular::Render(), Empty(), F6(), Fit(), FriendlyName(), Grid(), Say()

### Community 118 - "LehmannResult"
Cohesion: 0.10
Nodes (20): LehmannResult, basis_functions, covariant_sum_rule_error, dropped, hamiltonian_asymmetry, max_pole_error, max_residual, max_s2_variance (+12 more)

### Community 119 - "vector"
Cohesion: 0.13
Nodes (14): MP2Diagnostics, audit_pass, below_warning, certified, completed, correlation, energy, max_amplitude (+6 more)

### Community 120 - "WinPlot.cpp"
Cohesion: 0.09
Nodes (41): Viewer, alpha, mu, origin, public, WinPlot::AddLayer(), WinPlot::AskImage(), WinPlot::ChangeColourMap() (+33 more)

### Community 121 - "ConceptualSet"
Cohesion: 0.10
Nodes (17): ConceptualSet, A, delta_ok, e_minus, e_plus, energy, eps_homo, eps_lumo (+9 more)

### Community 122 - "PlotLayer"
Cohesion: 0.09
Nodes (22): PlotLayer, autoscale, channel, cmap, color, field, initial, iso (+14 more)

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
Nodes (34): Agave::OpenInputFile(), Model, Viewer, WinGeo, WinPlot, WinQM, QM, Fixed (+26 more)

### Community 129 - "SQEO"
Cohesion: 0.24
Nodes (6): SQEO, id, set, SQEO::SQEO(), tqp, type

### Community 130 - "PropagatorLehmann.cpp"
Cohesion: 0.09
Nodes (38): Act(), AOShellsCoverBasis(), BuildSector(), CanonicalOrthogonalization(), Dot(), Key, LehmannTolerances, hermiticity (+30 more)

### Community 131 - "GuiInput.cpp"
Cohesion: 0.16
Nodes (29): ApplyMany(), ApplyOpt(), Check(), Current(), CurrentText(), Dir(), EditBlock(), First() (+21 more)

### Community 132 - "RTADFT::Setup"
Cohesion: 0.12
Nodes (3): RTADFT::Setup(), RTADFT::Step(), AUToAttosecond()

### Community 133 - "KD"
Cohesion: 0.21
Nodes (4): KD, a, b, KD::KD()

### Community 134 - "vector"
Cohesion: 0.10
Nodes (11): Integrator, Matrix, Structure, Basis, Engine, NoseHoover, PII::PII(), Integrator (+3 more)

### Community 135 - "Parameter.h"
Cohesion: 0.14
Nodes (9): Array, Basis, Integrator, Matrix, PII, sys, Species, System (+1 more)

### Community 136 - "RunArchive"
Cohesion: 0.14
Nodes (12): RunArchive, blocks, initial_state, model, opt_cycle, optimizing, recording, scan_point (+4 more)

### Community 137 - "EPCFunctional.cpp"
Cohesion: 0.12
Nodes (15): BNEps(), BNEpsDensity(), BNTerms, g, gg, h, n, ng (+7 more)

### Community 138 - "sstream"
Cohesion: 0.16
Nodes (7): Time::Human(), Time::Milliseconds(), Time::Minutes(), Time::Seconds(), Time::Start(), Time, ref_time

### Community 139 - "Radial"
Cohesion: 0.14
Nodes (12): Matrix, Radial, adrian, lmax, nangp, nradp, r, step (+4 more)

### Community 140 - "ElementCell"
Cohesion: 0.14
Nodes (7): ElementCell, badge, dim, marked, move, supported, z

### Community 141 - "InputModel"
Cohesion: 0.08
Nodes (22): InputModel, basis, gas, geometry_format, geometry_path, grid, grid_block, has_geometry (+14 more)

### Community 142 - ".LoadColourMap"
Cohesion: 0.29
Nodes (4): EyeIcon(), PaletteGradient(), PaletteIcon(), SwatchIcon()

### Community 143 - "MDSettings"
Cohesion: 0.06
Nodes (28): JobManager::JobManager(), MDSettings, a1, a2, chain, dispersion, drift_fail, drift_min_ps (+20 more)

### Community 144 - "WinPlot::BuildPlot"
Cohesion: 0.14
Nodes (8): SuggestView(), WinPlot::BuildPlot(), WinPlot::HasSelectedField(), WinPlot::NewRun(), WinPlot::PlotDifference(), WinPlot::Recipe(), WinPlot::SetupPlot(), WinPlot::WinPlot()

### Community 146 - ".PrepareForSCF"
Cohesion: 0.16
Nodes (5): System::QuantumHydrogenOwners(), ExistingFile(), FindAuxiliaryLibrary(), SiblingFile(), System::System()

### Community 147 - "IRC.cpp"
Cohesion: 0.37
Nodes (15): Apply(), Block(), Complement(), cosine(), dot(), Down(), Internal(), LevenbergStep() (+7 more)

### Community 148 - "main"
Cohesion: 0.10
Nodes (6): main(), MoleculeBox(), Sparkline::Sparkline(), Surface::FieldData(), Viewer::SetObservatoryTheme(), QColor

### Community 149 - "string"
Cohesion: 0.18
Nodes (9): CopyFile(), Exists(), Notable(), Number(), Quote(), Safe(), Split(), TeX() (+1 more)

### Community 150 - "SurfaceFieldData"
Cohesion: 0.13
Nodes (14): SurfaceFieldData, error, evaluation_seconds, grid_revision, gx, gy, gz, integral (+6 more)

### Community 152 - "WinFreq"
Cohesion: 0.08
Nodes (19): Agave, QM, WinFreq, agv, fixBox, forceBox, fwhmBox, omegaBox (+11 more)

### Community 153 - "SE.cpp"
Cohesion: 0.10
Nodes (12): LCPLCGM::Clear(), LCPLCGM::Print(), LCPLCGM, plcgm, weight, PLCGM, SE::BuildPLCGMs(), LCPLCGM (+4 more)

### Community 154 - "GuiPropagator.cpp"
Cohesion: 0.06
Nodes (30): Agave, Create(), Finished(), FoldOf(), Go(), Page, panel, Panel (+22 more)

### Community 155 - "Observatory.cpp"
Cohesion: 0.08
Nodes (15): Agave::WriteFile(), StateText(), GuiMD::Read(), TelemetryPanel::Clear(), TelemetryPanel::OnOptReset(), PoleSpectrum::SetPoles(), QPushButton, Repolish() (+7 more)

### Community 156 - "Cells"
Cohesion: 0.11
Nodes (10): Cells, agv, changed, items, locked, panel, readOnly, used (+2 more)

### Community 157 - "MP2Configuration"
Cohesion: 0.09
Nodes (41): AddPair(), AddSingles(), AuditSectorSums(), BuildSpinDiagnostics(), CrossSpecies(), DetermineFrozenCore(), DistinguishableChannel(), ExcitationText() (+33 more)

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
Cohesion: 0.13
Nodes (6): ADFTClock, Spin, Species, Clock, Species, Array

### Community 165 - "ModelHessian.cpp"
Cohesion: 0.23
Nodes (10): Distance(), HessianModel, Baker, Fischer, Lindh, Unity, ModelForceConstants(), ModelHessian() (+2 more)

### Community 166 - "AuditRow"
Cohesion: 0.33
Nodes (6): AuditRow, count_mismatch, counting_error, pass, sector, sector_sum_error

### Community 168 - "MPPT.cpp"
Cohesion: 0.07
Nodes (16): MPPT::CancellationRequested(), MPPT::Enabled(), MPPT::LastDiagnostics(), MPPT::LastEnergy(), MPPT::LastRoute(), MPPT::LastRunCertified(), MPPT::LastRunCompleted(), MPPT::LastStatus() (+8 more)

### Community 170 - "Cells::Item"
Cohesion: 0.12
Nodes (12): Cells::Item, all, check, def, edit, error, key, mark (+4 more)

### Community 171 - "Keyword"
Cohesion: 0.09
Nodes (22): Keyword, aliases, allowed, default_value, dependency, group, help, inverted_bool (+14 more)

### Community 173 - "Card"
Cohesion: 0.26
Nodes (5): Card(), GuiMD::Launch(), GuiMD::GuiMD(), Label(), State()

### Community 174 - "WinADPT"
Cohesion: 0.08
Nodes (19): Agave, QM, WinADPT, agv, alphaResult, alphaTable, atoms, deltaBox (+11 more)

### Community 175 - ".Natom"
Cohesion: 0.16
Nodes (10): WinGeo::AddAtomStart(), WinGeo::Busy(), WinGeo::CancelSelection(), WinGeo::ChangeCoordinates(), WinGeo::ChangeUnits(), WinGeo::DeleteAtom(), WinGeo::ExportBatchInput(), WinGeo::GeometryChanged() (+2 more)

### Community 176 - "BohrToAngstrom"
Cohesion: 0.18
Nodes (7): BohrToAngstrom(), DegreeToRadian(), RadianToDegree(), WinGeo::FixSelection(), WinGeo::RefreshAxes(), WinGeo::Update(), WinOPT::WinOPT()

### Community 178 - "Field"
Cohesion: 0.29
Nodes (4): Field, g, scopes, species

### Community 183 - "WinPlot::RefreshFields"
Cohesion: 0.23
Nodes (5): WinPlot::CurrentField(), WinPlot::DescribeFields(), WinPlot::RefreshFields(), ItemKey(), Usable()

### Community 186 - "MD"
Cohesion: 0.08
Nodes (20): MD::Kinetic(), MD::Temperature(), MD, bath, coupling, dof, engine, first (+12 more)

### Community 188 - "GM"
Cohesion: 0.15
Nodes (12): GM, GM::Copy(), GM::Kind(), GM::LeftOrder(), GM::Order(), order_left, order_right, GM::Print() (+4 more)

### Community 189 - "TeXSection"
Cohesion: 0.22
Nodes (9): Belongs(), HasColumn(), TeXSection, TEX_ANGULAR, TEX_CONDITIONS, TEX_OPT, TEX_PROPERTIES, TEX_SCF (+1 more)

### Community 190 - "CutPanel"
Cohesion: 0.14
Nodes (19): CutCanvas, contours, cursor, data, CutPanel, canvas, close, contours (+11 more)

### Community 191 - "StaticOrbitalRow"
Cohesion: 0.14
Nodes (14): StaticOrbitalRow, bad, base, beyond, block, energy, error, first (+6 more)

### Community 194 - "SCF.cpp"
Cohesion: 0.04
Nodes (42): CopyTextFile(), SCF::ClearWorkingFockHistory(), SCF::Converged(), SCF::Cycle(), SCF::DensityError(), SCF::DensityHistory(), SCF::DensityTolerance(), SCF::DIISEnabled() (+34 more)

### Community 199 - "DispersionD3"
Cohesion: 0.06
Nodes (21): DispersionD2, c6, DispersionD2::DispersionD2(), error, radius, s6, D3C6(), D3Count() (+13 more)

### Community 201 - "Modal"
Cohesion: 0.12
Nodes (13): Modal, act, acted, delay, forced, limit, miss, seen (+5 more)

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

### Community 209 - "JobManager::Load"
Cohesion: 0.09
Nodes (5): ResponseHeader(), ResetSession(), JobManager::Load(), WinSCF::ApplyMermin(), WinSCF::OpenTheoryDialog()

### Community 210 - "Bessel.cpp"
Cohesion: 0.38
Nodes (4): Bessel, nztab, SKMSTab, Matrix

### Community 214 - "Basis"
Cohesion: 0.12
Nodes (8): AgavePositronBasisPath(), Basis::Basis(), FindNuclearBasisLibrary(), FindPB45Identity(), PB45Identity, name, primitive_fingerprint, record_sha256

### Community 216 - "RTADFT"
Cohesion: 0.06
Nodes (23): QM, RTADFT, energy_tolerance, field_amplitude, field_coupling_energy, field_free_energy, field_type, fock_tolerance (+15 more)

### Community 217 - ".Run"
Cohesion: 0.26
Nodes (5): Csv, DeltaSCF, ProtonSpecies(), ReadCsv(), to_string_p()

### Community 218 - "GuiMD.h"
Cohesion: 0.17
Nodes (12): Agave, CycleChart, Field, def, edit, key, name, pick (+4 more)

### Community 219 - "string"
Cohesion: 0.06
Nodes (17): QM, Agave, QGridLayout, QLabel, QVBoxLayout, QWidget, map, QM (+9 more)

### Community 220 - "NoseHoover"
Cohesion: 0.12
Nodes (10): NoseHoover::Energy(), NoseHoover, dof, heat, kT, length, omega, Q (+2 more)

### Community 221 - "EnergyGradient"
Cohesion: 0.17
Nodes (10): EnergyGradient, dipole, energy, failure, gradient, gradient_complete, ok, polar (+2 more)

### Community 222 - "WinElement"
Cohesion: 0.17
Nodes (7): QToolButton, WinElement, element, public, selected_element, WinElement::WinElement(), QGridLayout

### Community 223 - ".FindSpeciesIndex"
Cohesion: 0.31
Nodes (6): ColourSpeciesForField(), WinPlot::DensityChannel(), WinPlot::UpdateFieldControls(), PairField(), SpinOfChannel(), TypeOfParticle()

### Community 224 - "Species"
Cohesion: 0.16
Nodes (12): At(), Create(), Describe(), Rows(), Show(), Species, alpha, beta (+4 more)

### Community 226 - "ResultTable"
Cohesion: 0.15
Nodes (11): QM, ResultBlock, name, opt_cycle, scan_point, scf_run, text, ResultTable (+3 more)

### Community 228 - "PeriodicFamilyId"
Cohesion: 0.17
Nodes (12): PeriodicFamilyId, PF_ACTINIDE, PF_ALKALI, PF_ALKALINE, PF_COUNT, PF_HALOGEN, PF_LANTHANIDE, PF_METALLOID (+4 more)

### Community 230 - "Evaluator.h"
Cohesion: 0.24
Nodes (7): Basis, Matrix, Set, Species, Spin, System, Radial::Radial()

### Community 231 - "GridResults"
Cohesion: 0.17
Nodes (11): GridResults, angular, cancelled, l2, orbitals, radial, tang, tol (+3 more)

### Community 233 - "ClusterRegion"
Cohesion: 0.18
Nodes (11): ClusterRegion, basin_charge, basin_distance, centroid, charge, dipole, distance, peak (+3 more)

### Community 234 - "Primitive"
Cohesion: 0.40
Nodes (5): Kind, Bend, Dihedral, LinearBend, Stretch

### Community 236 - "Bar"
Cohesion: 0.24
Nodes (6): Bar, parts, Part, name, tone, value

### Community 237 - "IntegralMatrix"
Cohesion: 0.08
Nodes (24): FlattenShells(), IntegralBlock, v, IntegralMatrix(), Seconds(), SemiCanonicalize(), SemiGuard, Saved (+16 more)

### Community 238 - "DenominatorRow"
Cohesion: 0.17
Nodes (11): DenominatorRow, amplitude_norm, count_below_ten_warning, count_below_warning, count_total, count_zero, maximum_amplitude, min_excitation (+3 more)

### Community 239 - "PairRow"
Cohesion: 0.17
Nodes (11): PairRow, channel, energy, model, occupied_a, occupied_b, sector, species_a (+3 more)

### Community 242 - "RunIRC"
Cohesion: 0.20
Nodes (6): Path, engine, error, h, sm, RunIRC()

### Community 243 - "Snapshot"
Cohesion: 0.18
Nodes (7): Snapshot, atoms, axes, freqFix, keys, origin, quantum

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
Nodes (7): Surface::BuildFukui(), Surface::BuildPairField(), Surface::CacheKey(), Surface::Compute(), Surface::IsNonNegativeField(), Filled(), HasDensity()

### Community 252 - "SectorRow"
Cohesion: 0.22
Nodes (8): SectorRow, computed, energy, excitations, model, present, sector, status

### Community 253 - "ChannelRow"
Cohesion: 0.25
Nodes (7): ChannelRow, channel, energy, excitations, model, sector, status

### Community 254 - "Integrator"
Cohesion: 0.36
Nodes (7): Basis, Becke, Bessel, Harmonic, Matrix, Shell, Species

### Community 256 - "TimerRow"
Cohesion: 0.33
Nodes (6): TimerRow, peak_bytes, sector, stage, threads, wall

### Community 258 - "GradientShellRef"
Cohesion: 0.15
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

### Community 266 - "SciField"
Cohesion: 0.22
Nodes (5): SciField::Commit(), SciField, hi, lo, public

### Community 268 - "ClusterOptions"
Cohesion: 0.20
Nodes (9): ClusterOptions, enabled, fractions, mesh, tolerance, ClusterSweep, clusters, fraction (+1 more)

### Community 270 - "LehmannResult"
Cohesion: 0.05
Nodes (39): LehmannModel, core_energy, g, h, norb, s, LehmannPole, amplitude (+31 more)

### Community 271 - "SQO.h"
Cohesion: 0.33
Nodes (5): LCSumKDC, SQC, SQEO, SumSQC, Tag

### Community 273 - "AngularSnapshot"
Cohesion: 0.20
Nodes (9): AngularSnapshot, done, failing, failure, max_error, ok, stage, terms (+1 more)

### Community 274 - "Cells::Refresh"
Cohesion: 0.39
Nodes (5): onStale, Cells::Refresh(), Same(), SetEditor(), Show()

### Community 275 - "Preview"
Cohesion: 0.36
Nodes (5): CheckSemantics(), CheckSyntax(), Parse(), Preview(), Warnings()

### Community 276 - "Drift"
Cohesion: 0.25
Nodes (8): Drift, def, edit, key, limit, state, value, QLabel

### Community 277 - "PRFO"
Cohesion: 0.25
Nodes (6): OPT::Setup(), PRFO, direction, follow, followed_eigenvalue, negative

### Community 278 - "WinAngular::WinAngular"
Cohesion: 0.20
Nodes (4): section, WinAngular::EvaluationFinished(), WinAngular::LoadedCheckpoint(), WinAngular::WinAngular()

### Community 281 - "IRCSettings"
Cohesion: 0.17
Nodes (10): IRCSettings, direction, hessian_step, mass_weighted, max_steps, requested, step, tolerance (+2 more)

### Community 283 - "FieldType"
Cohesion: 0.50
Nodes (4): FieldType, FIELD_GAUSSIAN, FIELD_KICK, FIELD_NONE

### Community 285 - "Gradient.h"
Cohesion: 0.29
Nodes (6): Integrator, Matrix, QM, Species, System, Vector

### Community 287 - "Group"
Cohesion: 0.29
Nodes (7): Group, Acceleration, Certification, Convergence, GMatrix, Limits, Method

### Community 292 - "Series"
Cohesion: 0.29
Nodes (5): Series, name, style, tone, y

### Community 293 - "CritState"
Cohesion: 0.08
Nodes (19): Criterion, adft_only, key, name, CriterionApplies(), CritState, CRIT_CERTIFIED, CRIT_INFO (+11 more)

### Community 294 - "AutoViewRange"
Cohesion: 0.33
Nodes (6): AutoViewRange, high, low, negative, positive, valid

### Community 296 - "Key"
Cohesion: 0.33
Nodes (6): Key, def, key, label, note, options

### Community 297 - "InversionSolver"
Cohesion: 0.33
Nodes (6): InversionSolver, Cholesky, EVD, LU, QR, SVD

### Community 299 - "ClusterPair"
Cohesion: 0.33
Nodes (6): ClusterPair, angle, eligible, i, j, uncertainty

### Community 304 - "Label"
Cohesion: 0.33
Nodes (4): Label, text, x, y

### Community 305 - "CutCanvas"
Cohesion: 0.15
Nodes (5): CutCanvas::Area(), CutCanvas::CutCanvas(), CutPanel::CutPanel(), QString, palette

### Community 308 - "WinAngular::CheckRequirement"
Cohesion: 0.30
Nodes (3): AngularKey(), WinAngular::CheckRequirement(), WinAngular::Evaluate()

### Community 312 - "Kind"
Cohesion: 0.50
Nodes (4): Kind, Angle, Dihedral, Distance

### Community 314 - "FittedCoulombPotentialOnGrid"
Cohesion: 0.32
Nodes (5): GetBasisBatch(), Surface::BuildLocalPotential(), ExternalPotentialAtPoint(), FittedCoulombPotentialOnGrid(), Surface::Surface()

### Community 322 - "WinADPT::ComputeOrbital"
Cohesion: 0.43
Nodes (3): WinADPT::ComputeOrbital(), WinADPT::ComputePolarizability(), WinADPT::Refusal()

## Knowledge Gaps
- **2463 isolated node(s):** `ok`, `type`, `spin`, `energy`, `eps_homo` (+2458 more)
  These have ≤1 connection - possible missing edges or undocumented components. (Counts symbols only; 3640 node(s) total have ≤1 connection when file, concept and rationale nodes are included.)
- **159 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `SCF` connect `SCF` to `RTADFT::Setup`, `Gradient`, `.ActiveSpinBlocks`, `vector`, `WinSCF`, `ThermalOccupations`, `SCF::Step`, `main`, `System`, `GuiPropagator.cpp`, `QM`, `MP2Configuration`, `RelaxedScan`, `OPT.cpp`, `iostream`, `JobManager::Run`, `MPPT.cpp`, `WinProp`, `Checkpoint.cpp`, `WinAngular::CheckRequirement`, `Block`, `WinADPT::ComputeConceptual`, `Matrix.h`, `NMR.cpp`, `SCFWorker`, `SCF.cpp`, `WinADPT::ComputeOrbital`, `WinAngular`, `DFT`, `Observatory.cpp`, `JobManager::Load`, `.Run`, `QMEngine`, `Evaluator.cpp`, `QString`, `PropagatorRun.cpp`, `WinFreq.cpp`, `WinProp::WinProp`?**
  _High betweenness centrality (0.103) - this node is a cross-community bridge._
- **Are the 52 inferred relationships involving `SCF` (e.g. with `.Conceptual()` and `.ExactExchangeSpecies()`) actually correct?**
  _`SCF` has 52 INFERRED edges - model-reasoned connections that need verification._
- **What connects `ok`, `type`, `spin` to the rest of the system?**
  _2463 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `SCF` be split into smaller, more focused modules?**
  _Cohesion score 0.01176390588875289 - nodes in this community are weakly interconnected._
- **Why does `Species` connect `Species` to `Basis`, `RTADFT::Setup`, `iostream`, `.ActiveSpinBlocks`, `JobManager::Run`, `Checkpoint.cpp`, `Matrix.h`, `.PrepareForSCF`, `Species`, `Matrix`, `Block`, `.CoreMatrixDerivatives`, `PBC`, `WinGeo::RefreshPalette`?**
  _High betweenness centrality (0.051) - this node is a cross-community bridge._
- **Are the 2 inferred relationships involving `WinPlot` (e.g. with `main()` and `MoleculeBox()`) actually correct?**
  _`WinPlot` has 2 INFERRED edges - model-reasoned connections that need verification._
- **Should `WinPlot` be split into smaller, more focused modules?**
  _Cohesion score 0.01546920137918181 - nodes in this community are weakly interconnected._