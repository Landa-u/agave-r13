# Graph Report - src  (2026-12-29)

## Corpus Check
- 276 files · ~322,955 words
- Verdict: corpus is large enough that graph structure adds value.
- Unclassified: 10 file(s) not represented in the graph (top: .pro 2, .xyz 2, (none) 1)

## Summary
- 7806 nodes · 16740 edges · 395 communities (248 shown, 147 thin omitted)
- Extraction: 85% EXTRACTED · 15% INFERRED · 0% AMBIGUOUS · INFERRED: 2477 edges (avg confidence: 0.85)
- Token cost: 0 input · 0 output

## Graph Freshness
- Built from commit: `c4fffa3e`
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
- .WriteState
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
- .SaveResults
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
- main.cpp
- OptSnapshot
- RtResults
- SpinCSF.cpp
- Lex
- Surface
- Array
- WinPlot::WinPlot
- FitOnResize
- Agave
- .ActiveSpinBlocks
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
- RTADFT.cpp
- vector
- WinPlot.cpp
- FockKet
- PlotLayer
- Set
- map
- AmplitudeRow
- CutData
- SCFSnapshot
- System.h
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
- WinPlot::WinPlot
- .PrepareForSCF
- IRC.cpp
- .Prepared
- string
- SurfaceFieldData
- WinFreq
- SE.cpp
- GuiPropagator.cpp
- .Multiply
- Cells
- MPPT.cpp
- RouteDefinition
- JobManager.cpp
- .PrepareLinearResponse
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
- .OneParticleMatrix
- MD
- GM
- TeXSection
- main
- CFP.cpp
- SCF.cpp
- EquationImage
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
- .ReadNuclearBasis
- PeriodicFamilyId
- RTADFT
- .PrepareForSCF
- JobManager::Run
- OPT.h
- NoseHoover
- Symmetry.cpp
- WinElement
- FreqRun
- Model
- Set
- ResultTable
- EnergyGradient
- Evaluator.h
- GridResults
- MP2Configuration
- TDOptions
- Primitive
- width
- IntegralMatrix
- DenominatorRow
- PairRow
- .CoreMatrixDerivatives
- CFunctional.cpp
- Row
- GeometryFrame
- WinFreq.cpp
- LehmannState
- WinADPT::ComputeConceptual
- SpinRow
- GuiCut.cpp
- XFunctional.cpp
- SectorRow
- ChannelRow
- .Finish
- TimerRow
- DecimalPoint
- GradientShellRef
- FrozenOrbitalRow
- Preview
- Energy
- MP2Algebra.h
- WinSpecies::WinSpecies
- Observatory.h
- WinOPT::Setup
- Modal
- LehmannResult
- SQO.h
- Model.cpp
- SciField
- AllBasisScope
- FitTabs
- Species
- WinFreq::Compute
- WinAngular::WinAngular
- Species.h
- GradientTermStatus
- GuiCriteria.cpp
- FieldType
- EsTranslator
- Group
- CutCanvas
- LayerNameButton
- QWidget
- Step
- Viewer::SaveImage
- AutoViewRange
- .OneParticleMatrix
- InversionSolver
- CutAtom
- ExcitedStates
- Viewer.h
- CutCanvas
- .Diagonalize
- DFT::~DFT
- Fixed
- impl
- Point
- GuiSection.h
- Kind
- GuiDriver.h
- ComplexMatrix.h
- .Extrapolate
- .CriteriaDialog
- Parameter.h
- Entry
- Hessian::Hessian
- LocalDescriptors
- .Snapshot
- Species::FockFromCore
- MulticomponentDIIS::LastStatus

## God Nodes (most connected - your core abstractions)
1. `SCF` - 453 edges
2. `WinPlot` - 254 edges
3. `Species` - 230 edges
4. `System` - 184 edges
5. `TelemetryPanel` - 146 edges
6. `Plotter` - 124 edges
7. `OPT` - 120 edges
8. `JobManager` - 109 edges
9. `WinGeo` - 105 edges
10. `Surface` - 100 edges

## Surprising Connections (you probably didn't know these)
- `WinTDDFT::WinTDDFT()` --calls--> `row`  [INFERRED]
  WinTDDFT.cpp → GuiCriteria.cpp
- `Cells::Refresh()` --calls--> `onStale`  [INFERRED]
  GuiCriteria.cpp → GuiCriteria.h
- `WinSCF::OpenTheoryDialog()` --calls--> `accepted`  [INFERRED]
  WinSCF.cpp → RunArchive.h
- `Viewer::SetObservatoryTheme()` --calls--> `QColor`  [INFERRED]
  Viewer.cpp → WinPlot.h
- `WinGeo::Update()` --calls--> `layout`  [INFERRED]
  WinGeo.cpp → WinProp.h

## Import Cycles
- None detected.

## Communities (395 total, 147 thin omitted)

### Community 0 - "SCF"
Cohesion: 0.01
Nodes (125): SCF, active_mixing, adft_fit_pass, adft_minmax_pass, block_residual_pass, certification_mode, certified, checkpoint_timing_rows (+117 more)

### Community 1 - "WinPlot"
Cohesion: 0.02
Nodes (122): Agave, WinPlot::LiveEvery(), WinPlot::ShowBoxInfo(), WinPlot::ShowReasons(), CutPanel, GuiSection, PlotFrame, bytes (+114 more)

### Community 2 - "Species"
Cohesion: 0.02
Nodes (91): Species, auxis, basis, basisname, C, Ck, condensed, coulomb_quartets_evaluated (+83 more)

### Community 3 - "OPT"
Cohesion: 0.03
Nodes (51): OPT::Converged(), OPT::LastReason(), OPT::Move(), OPT::Stopped(), OPT, armijo, constraints, current_max_force (+43 more)

### Community 4 - "GuiDriver.cpp"
Cohesion: 0.25
Nodes (12): Capture(), Clean(), Find(), FindItem(), FindTab(), GuiDriver::DumpUI(), GuiDriver::Run(), OpenCheckpoint() (+4 more)

### Community 5 - "Parameter.h"
Cohesion: 0.19
Nodes (6): GAPP::NumberOfHoles(), GAPP::NumberOfParticles(), GAPP, GAPP::GAPP(), method, sys

### Community 6 - "Gradient"
Cohesion: 0.07
Nodes (15): Gradient::BuildTermStatus(), Gradient::EvaluateAnalytical(), Gradient::Gradient(), Gradient::IsComplete(), Gradient::NuclearRepulsion(), Gradient::Refused(), Gradient, complete (+7 more)

### Community 7 - ".WriteState"
Cohesion: 0.08
Nodes (27): BasisLibraryPath(), BasisRecord, atomic_number, name, shell, type, Checkpoint, CollectBasisRecords() (+19 more)

### Community 8 - "Symmetry"
Cohesion: 0.07
Nodes (26): Basis, LOLOI, Matrix, Structure, Symmetry, distanceMatrix, gen, genname (+18 more)

### Community 9 - "WinSCF"
Cohesion: 0.03
Nodes (43): Agave, WinSCF::FlushView(), WinSCF::SaveResults(), QButtonGroup, QComboBox, QDialog, QDoubleSpinBox, QLabel (+35 more)

### Community 11 - "Structure"
Cohesion: 0.09
Nodes (4): Structure, atom, Symmetry::GASE(), AngstromToBohr()

### Community 12 - "WinRT"
Cohesion: 0.04
Nodes (40): Agave, WinRT::Missing(), WinRT::SaveTrace(), WinRT::Signature(), WinRT::SyncField(), QM, RtResults, WinRT (+32 more)

### Community 13 - "ThermalOccupations"
Cohesion: 0.07
Nodes (20): SCF::Guess(), SCF::MerminEnsembleName(), SCF::MerminTemperature(), Species, ThermalOccupations, chemical_potential, Ensemble, CANON_FD (+12 more)

### Community 14 - "WinQM"
Cohesion: 0.06
Nodes (36): Agave, GuiMD, QM, QTabWidget, System, WinADPT, WinAngular, WinFreq (+28 more)

### Community 15 - "Curve"
Cohesion: 0.06
Nodes (30): Curve, antialiased, brush, Curve::Curve(), Curve::HighlightPoint(), Curve::minimumSizeHint(), Curve::paintEvent(), pen (+22 more)

### Community 16 - "ComplexMatrix"
Cohesion: 0.12
Nodes (5): ComplexMatrix, dim_col, dim_row, ivalues, rvalues

### Community 19 - "SCF::Step"
Cohesion: 0.06
Nodes (8): OPT::Setup(), SCF::AufbauWarning(), SCF::ConfigureDIIS(), SCF::Retry(), SCF::SeekConvergence(), SCF::SmearNow(), SCF::Step(), SCF::CheckStability()

### Community 20 - "WinOPT"
Cohesion: 0.07
Nodes (18): WinOPT::SaveResults(), WinOPT::SetGraphical(), WinOPT::Setup(), WinOPT::Start(), WinOPT::Stop(), WinOPT, agv, busy (+10 more)

### Community 21 - "Species"
Cohesion: 0.04
Nodes (20): SCF::BuildFock(), SCF::NewOccupations(), AddCoulombBlock(), AddExchangeBlock(), BlockMaxAbs(), Species::EnsureSchwarzBounds(), Species::EvaluateFittingCoefficients(), Species::NewMOs() (+12 more)

### Community 22 - "System"
Cohesion: 0.03
Nodes (38): SCF::Energy(), System, active_epc_functional, active_hydrogen_model, active_method, adpt_kernel_rho_min, auxiliary_basis_name, auxiliary_library_path (+30 more)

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
Nodes (48): ADFT, ADPT, QM::PrepareForRT(), QM::PrepareForTDDFT(), MPPT, OPT, PBC, QM (+40 more)

### Community 28 - "Lebedev.cpp"
Cohesion: 0.13
Nodes (34): gen_oh(), ld0006(), ld0014(), ld0026(), ld0038(), ld0050(), ld0074(), ld0086() (+26 more)

### Community 29 - "fstream"
Cohesion: 0.07
Nodes (24): Hessian::Compute(), Engine, Hessian, asymmetry, dalpha, dipole_derivatives, dmu, e0 (+16 more)

### Community 30 - "WinGeo"
Cohesion: 0.04
Nodes (39): Agave, WinGeo::Busy(), WinGeo::ShowSelection(), QAction, QCheckBox, QComboBox, QHideEvent, QLabel (+31 more)

### Community 32 - "Reflow"
Cohesion: 0.08
Nodes (9): Reflow::Break(), Reflow::minimumSize(), Reflow::~Reflow(), Reflow::sizeHint(), GuiReflow::Rewrap(), Reflow, ends, items (+1 more)

### Community 33 - "Basis"
Cohesion: 0.10
Nodes (8): AgavePositronBasisPath(), Basis, mol, nco, nuclear_basis_hash, proton_template_hash, set, spherical_primary

### Community 34 - "JobManager"
Cohesion: 0.02
Nodes (84): JobManager, adpt_orbitals, adpt_polar, adpt_requested, adpt_spin, adpt_type, angular_degeneracy_tol, angular_grid_tol (+76 more)

### Community 35 - "RelaxedScan"
Cohesion: 0.08
Nodes (10): RelaxedScan::Save(), RelaxedScan::Step(), RelaxedScan::Total(), RelaxedScan, axes, next_point, opt_settings, qm (+2 more)

### Community 36 - "OPT::Step"
Cohesion: 0.12
Nodes (9): OPT::Step(), PRFO, direction, follow, followed_eigenvalue, negative, SymmetricEigen(), UpdateMSP() (+1 more)

### Community 37 - "WinTDDFT"
Cohesion: 0.05
Nodes (39): Agave, GuiSection, QCheckBox, QComboBox, QLabel, QLineEdit, QM, QPushButton (+31 more)

### Community 38 - "TelemetryPanel"
Cohesion: 0.02
Nodes (80): TelemetryPanel::ResetMethods(), TelemetryPanel, adftBounds, adftCard, adftRun, angPage, angRows, angRunning (+72 more)

### Community 39 - "FrameChrome.cpp"
Cohesion: 0.12
Nodes (6): Agave::Agave(), EdgesAt(), Filter, win, Install(), QMainWindow

### Community 40 - ".SaveResults"
Cohesion: 0.09
Nodes (10): JobManager::Run(), OPT::Theory(), SCF::FinalMatrixDiagnosticsPass(), SCF::MaximumBlockResidualRMS(), SCF::MaximumElementCommutator(), SCF::MerminEnabled(), SCF::ParticleError(), SCF::WriteEnergyTermTimingReport() (+2 more)

### Community 41 - "Shell"
Cohesion: 0.07
Nodes (18): Shell::EvaluateRadius(), Shell::PrintOut(), Shell::Radius(), Shell, cartesian_to_spherical, d, input_d, is_normalized (+10 more)

### Community 42 - "WinProp"
Cohesion: 0.03
Nodes (48): QShowEvent, Agave, WinProp::CancelMP2(), WinProp::DefaultOrbitals(), WinProp::Evaluate(), WinProp::MP2Finished(), WinProp::RunMP2(), WinProp::SyncMP2FromModel() (+40 more)

### Community 44 - ".ReadState"
Cohesion: 0.08
Nodes (6): ReadExcited(), ResponseHeader(), ResetSession(), JobManager::Load(), WinSCF::ApplyMermin(), WinSCF::OpenTheoryDialog()

### Community 45 - "Grid.cpp"
Cohesion: 0.10
Nodes (9): BeckeCutoff3(), CalculateBeckeWeights(), Grid, dstep, Grid::Grid(), npoint, revision, vertex (+1 more)

### Community 46 - "CFP"
Cohesion: 0.08
Nodes (30): Basis, Becke, Bessel, CFP, basis, becke, bessel, cfpr (+22 more)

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
Nodes (39): Surface::FieldKind(), SurfaceFieldKind, FIELD_ALPHA_DENSITY, FIELD_ALPHA_RESPONSE_DENSITY, FIELD_BETA_DENSITY, FIELD_BETA_RESPONSE_DENSITY, FIELD_CONTACT, FIELD_COULOMB_POTENTIAL (+31 more)

### Community 52 - "Surface"
Cohesion: 0.03
Nodes (28): Surface::FinalizeField(), Surface::IsSignedField(), Surface, cmap, color, color_field, color_field_name, field (+20 more)

### Community 53 - "Block"
Cohesion: 0.09
Nodes (26): Block, c0, n, pair_, sp, spins, w, Dot() (+18 more)

### Community 54 - "Canvas"
Cohesion: 0.04
Nodes (40): Arrow, add, alpha, from, to, Canvas, agv, all (+32 more)

### Community 55 - "WinSpecies"
Cohesion: 0.05
Nodes (27): WinSpecies::CommitBasisText(), WinSpecies::Default(), WinSpecies::RefreshHydrogenCenters(), WinSpecies::ShowBasis(), WinSpecies::SyncFromSystem(), QCheckBox, QComboBox, QDoubleSpinBox (+19 more)

### Community 56 - "SQO"
Cohesion: 0.15
Nodes (5): GM::GetSum(), SQO::SetAsMPV(), SQO, sumsqc, weight

### Community 57 - "Plotter"
Cohesion: 0.04
Nodes (39): Plotter::Clear(), Plotter::ClearFieldCache(), Plotter::CurrentPlotStyle(), Plotter::CurrentPlotType(), Plotter::DrawPlaneFrames(), Plotter::FieldCacheBytes(), Plotter::FramedPlanes(), Plotter::InvalidateSurfaceLists() (+31 more)

### Community 58 - "Vector"
Cohesion: 0.18
Nodes (5): Matrix, Vector, x, y, z

### Community 59 - "Compute"
Cohesion: 0.25
Nodes (9): PropagatorPartial, PropagatorStage, Compute(), EtaScan(), Publish(), RunPropagator(), Sci(), Since() (+1 more)

### Community 60 - "Matrix.h"
Cohesion: 0.09
Nodes (13): ADPT, alchemical, converged, electric_field, geometrical, keep_fukui, orbital_occupation, perturbation_label (+5 more)

### Community 61 - "map"
Cohesion: 0.04
Nodes (50): Acc, peak, peak_index, q, r, rr, ClusterOptions, enabled (+42 more)

### Community 62 - "Internals"
Cohesion: 0.13
Nodes (27): Angle(), Cross(), Dot(), Eigen(), GMatrix(), Internals, error, Internals::Internals() (+19 more)

### Community 63 - "NMR.cpp"
Cohesion: 0.06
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
Nodes (15): CoordCanvas, grid, points, two, xName, yName, CoordPlot, canvas (+7 more)

### Community 69 - "element"
Cohesion: 0.07
Nodes (23): Thermo, atom, freq, inertia, linear, mass, multiplicity, natom (+15 more)

### Community 70 - "SQC"
Cohesion: 0.15
Nodes (4): LCKDC, SQC, a, SQEO

### Community 72 - "KDC"
Cohesion: 0.09
Nodes (7): KD, KDC, kd, KDC, LCKDC, kdc, weight

### Community 73 - "WinAngular"
Cohesion: 0.04
Nodes (42): Agave, QComboBox, QDoubleSpinBox, QLabel, QM, QProgressBar, QPushButton, QTimer (+34 more)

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
Cohesion: 0.08
Nodes (15): ApplyTheme(), Badge(), TelemetryPanel::RedrawConvergence(), TelemetryPanel::ShowScf(), FillStability(), FirstFamily(), MakeDock(), Observatory::Install() (+7 more)

### Community 78 - "Propagator.cpp"
Cohesion: 0.16
Nodes (25): Canonical(), Contains(), Expand(), Find(), HalfText(), MultipletList(), ParsePropagatorInput(), PropagatorFamily() (+17 more)

### Community 79 - "Integrator.cpp"
Cohesion: 0.26
Nodes (5): GammaCoulomb(), Integrator, Integrator::Integrator(), Set, Shell

### Community 80 - "Plot"
Cohesion: 0.07
Nodes (20): Mark, label, x, Plot, cursor, log, marks, message (+12 more)

### Community 81 - "PLCGM"
Cohesion: 0.14
Nodes (7): GM, LCGM, LCSQC, LCSumKDC, PLCGM, kind, lcgm

### Community 82 - "RunData"
Cohesion: 0.06
Nodes (33): MPPT::ResetLastRun(), RunData, algebra_ok, amplitudes, amplitudes_truncated, audit, calculation_id, certified (+25 more)

### Community 83 - "Equation.cpp"
Cohesion: 0.28
Nodes (10): Block(), Caption(), Find(), Header(), Image(), Info(), Row, key (+2 more)

### Community 84 - "LCSumKDC"
Cohesion: 0.14
Nodes (5): LCSumKDC, sumkdc, weight, SQC, SumKDC

### Community 85 - "WinPlot::UpdateCut"
Cohesion: 0.10
Nodes (16): WinPlot::AdjustBox(), WinPlot::DescribePlane(), WinPlot::FillFrameAtoms(), WinPlot::FitBox(), WinPlot::FrameChanged(), WinPlot::LoadedCheckpoint(), WinPlot::ResetEndpoints(), WinPlot::ShowPlane() (+8 more)

### Community 86 - "Matrix"
Cohesion: 0.07
Nodes (13): InverseCholesky(), InverseEVD(), InverseLU(), InverseQR(), InverseSVD(), Matrix, dim_col, dim_row (+5 more)

### Community 87 - "CycleChart"
Cohesion: 0.06
Nodes (22): CycleChart::Describe(), CycleChart, band, decades, has_reference, marks, reference, Series (+14 more)

### Community 88 - "LCGM"
Cohesion: 0.13
Nodes (6): GM, LCGM, gm, weight, LCSumKDC, SQC

### Community 89 - "ScanAxis"
Cohesion: 0.14
Nodes (12): GeometryConstraints, axes, targets, tolerance, ScanAxis, atoms, first, kind (+4 more)

### Community 90 - "Tag"
Cohesion: 0.16
Nodes (6): Tag, label, number_of_excitations, order, Tag::Tag(), type

### Community 91 - "QMEngine"
Cohesion: 0.09
Nodes (11): QMEngine::LastSCFCycles(), QMEngine::Natom(), Engine, terms, want_dipole, want_polar, QMEngine, input_residual (+3 more)

### Community 92 - "WinGeo::RefreshPalette"
Cohesion: 0.13
Nodes (9): PeriodicCell(), PeriodicFamily(), PeriodicName(), PeriodicSymbol(), AtomDrawIcon(), WinGeo::RefreshPalette(), LineIcon(), TitleCase() (+1 more)

### Community 93 - "Evaluator.cpp"
Cohesion: 0.18
Nodes (16): GetBasis(), GetBasisBatch(), GetBasisDerivatives(), GetChargeDensity(), GetChargeDensityDerivatives(), GetDensityLike(), GetDensityLikeDerivatives(), GetFukui() (+8 more)

### Community 94 - "GuiMD"
Cohesion: 0.04
Nodes (50): Agave, GuiMD::Finished(), GuiMD::Refresh(), CycleChart, GuiMD, agv, atoms, bandState (+42 more)

### Community 95 - "main.cpp"
Cohesion: 0.06
Nodes (17): Model, QM, System, Viewer, WinGeo, WinPlot, WinQM, MoleculeBox() (+9 more)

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
Cohesion: 0.15
Nodes (20): CurrentText(), B(), Find(), Fold(), InputKeywords(), IsNumber(), IsOn(), Lex() (+12 more)

### Community 100 - "Surface"
Cohesion: 0.10
Nodes (12): Surface::BuildFukui(), Surface::BuildInducedDensity(), Surface::BuildLocalPotential(), Surface::BuildPairField(), Surface::CacheKey(), Surface::Compute(), Surface::IsNonNegativeField(), ExternalPotentialAtPoint() (+4 more)

### Community 101 - "Array"
Cohesion: 0.14
Nodes (16): ADPT::x1Toz1(), Array, Array::Add(), Array::Copy(), dim, Array::Fill(), Array::Scale(), Array::SetValue() (+8 more)

### Community 102 - "WinPlot::WinPlot"
Cohesion: 0.15
Nodes (3): WinPlot::RefreshFields(), QColor, WinPlot::WinPlot()

### Community 103 - "FitOnResize"
Cohesion: 0.33
Nodes (3): FitOnResize, fit, TableFit

### Community 104 - "Agave"
Cohesion: 0.08
Nodes (18): Agave, input_file, program_name, qm, status, sys, WinGeo::RedoGeometry(), WinGeo::RememberGeometry() (+10 more)

### Community 105 - ".ActiveSpinBlocks"
Cohesion: 0.11
Nodes (15): ADFTSeconds(), ADFT::EvaluateFittedCoulombEnergy(), ADFT::GlobalChargeCoefficients(), ADFT::PotentialAndEnergy(), EPCKindOf(), EPCPartner(), PolFloor(), Gradient::EvaluateADFTAuxiliaryMetricDerivative() (+7 more)

### Community 106 - "FockKet"
Cohesion: 0.18
Nodes (17): BuildPropagatorPlan(), PropagatorPlan, proton_orbitals, routes, states, Choose(), FockColumn(), FockExpansion() (+9 more)

### Community 107 - "StaticReport"
Cohesion: 0.08
Nodes (27): StaticObservable, error, name, status, tol, unit, value, StaticOrbitalRow (+19 more)

### Community 109 - "DeltaSCFRow"
Cohesion: 0.12
Nodes (16): DeltaSCFRow, converged, cycles, e_final, e_initial, m_final, m_initial, mp2 (+8 more)

### Community 110 - "MD.cpp"
Cohesion: 0.17
Nodes (3): MD::RemoveMomenta(), MD::MD(), RunMD()

### Community 111 - "MP2Snapshot"
Cohesion: 0.10
Nodes (21): MP2Snapshot, audit_pass, below_warning, cancelled, certified, completed, correlation, done (+13 more)

### Community 112 - "Harmonic.cpp"
Cohesion: 0.24
Nodes (7): Harmonic, ctostm, ptostm, stoctm, DoubleFactorial(), Factorial(), Noverk()

### Community 113 - "main"
Cohesion: 0.11
Nodes (17): Viewer, alpha, delta, delta_origin, mu, origin, public, td (+9 more)

### Community 114 - "Vibrations"
Cohesion: 0.10
Nodes (15): q_dummy(), Vibrations, depol_p, depol_u, failure, frequency, intensity, mass (+7 more)

### Community 116 - "LOLOI"
Cohesion: 0.18
Nodes (3): LOI, LOLOI, loi

### Community 117 - "WinAngular::Render"
Cohesion: 0.13
Nodes (17): AngularKey(), Bar, parts, Cell(), WinAngular::CheckRequirement(), WinAngular::Evaluate(), WinAngular::Render(), Empty() (+9 more)

### Community 118 - "RTADFT.cpp"
Cohesion: 0.14
Nodes (4): RTADFT::Setup(), RTADFT::Step(), AUToAttosecond(), WinRT::DeltaArrow()

### Community 119 - "vector"
Cohesion: 0.12
Nodes (15): MPPT::LastDiagnostics(), MP2Diagnostics, audit_pass, below_warning, certified, completed, correlation, energy (+7 more)

### Community 120 - "WinPlot.cpp"
Cohesion: 0.11
Nodes (34): ColourSpeciesForField(), WinPlot::AskImage(), WinPlot::CurrentField(), WinPlot::DensityChannel(), WinPlot::DescribeFields(), WinPlot::DescribeFrames(), WinPlot::DescribeLayers(), WinPlot::DescribeResponse() (+26 more)

### Community 121 - "FockKet"
Cohesion: 0.13
Nodes (13): FockKet, alpha, beta, determinants, ket, nalpha, nbeta, two_s (+5 more)

### Community 122 - "PlotLayer"
Cohesion: 0.08
Nodes (23): WinPlot::CutLayer(), PlotLayer, autoscale, channel, cmap, color, field, initial (+15 more)

### Community 123 - "Set"
Cohesion: 0.10
Nodes (8): Set, basname, elname, is_neighbor, ll, nco, shell, ul

### Community 124 - "map"
Cohesion: 0.17
Nodes (7): Agave, FileActions(), QMenu, Agave, QDialog, QString, map

### Community 125 - "AmplitudeRow"
Cohesion: 0.11
Nodes (18): AmplitudeRow, amplitude, channel, contribution, denominator, flags, integral, model (+10 more)

### Community 126 - "CutData"
Cohesion: 0.11
Nodes (17): CutData, atoms, colour, du, dv, hi, lo, nu (+9 more)

### Community 127 - "SCFSnapshot"
Cohesion: 0.04
Nodes (45): SCFSnapshot, Block, dp, name, block_residual, species, blocks, converged (+37 more)

### Community 128 - "System.h"
Cohesion: 0.08
Nodes (11): Agave::OpenInputFile(), Agave::ReadFile(), Array, Basis, Integrator, Matrix, Species, Structure (+3 more)

### Community 129 - "SQEO"
Cohesion: 0.20
Nodes (6): SQEO, id, set, SQEO::SQEO(), tqp, type

### Community 130 - "PropagatorLehmann.cpp"
Cohesion: 0.08
Nodes (42): Act(), AOShellsCoverBasis(), BuildSector(), CanonicalOrthogonalization(), Dot(), Key, LehmannTolerances, hermiticity (+34 more)

### Community 131 - "GuiInput.cpp"
Cohesion: 0.16
Nodes (25): ApplyMany(), ApplyOpt(), Current(), EditBlock(), First(), HasPropagator(), IsByMethod(), IsCount() (+17 more)

### Community 132 - "TdResults"
Cohesion: 0.08
Nodes (23): TdResults, axis, chart, checks, gamma, ionization, it, list (+15 more)

### Community 133 - "KD"
Cohesion: 0.24
Nodes (4): KD, a, b, KD::KD()

### Community 134 - "vector"
Cohesion: 0.05
Nodes (35): QM, System, Vector, Integrator, Matrix, Set, Structure, Structure (+27 more)

### Community 135 - "Basis"
Cohesion: 0.10
Nodes (9): Basis::Basis(), Basis, Integrator, Matrix, PII, PII::PII(), sys, Species (+1 more)

### Community 136 - "RunArchive"
Cohesion: 0.11
Nodes (13): Blob(), RunArchive, blocks, initial_state, model, opt_cycle, optimizing, recording (+5 more)

### Community 137 - "EPCFunctional.cpp"
Cohesion: 0.12
Nodes (15): BNEps(), BNEpsDensity(), BNTerms, g, gg, h, n, ng (+7 more)

### Community 138 - "sstream"
Cohesion: 0.18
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
Cohesion: 0.33
Nodes (4): EyeIcon(), PaletteGradient(), PaletteIcon(), SwatchIcon()

### Community 143 - "MDSettings"
Cohesion: 0.06
Nodes (28): JobManager::JobManager(), MDSettings, a1, a2, chain, dispersion, drift_fail, drift_min_ps (+20 more)

### Community 144 - "WinPlot::WinPlot"
Cohesion: 0.10
Nodes (7): SuggestView(), Surface::FieldData(), WinPlot::BuildPlot(), WinPlot::HasSelectedField(), WinPlot::PlotDifference(), WinPlot::Recipe(), WinPlot::SetupPlot()

### Community 146 - ".PrepareForSCF"
Cohesion: 0.13
Nodes (8): System::QuantumHydrogenOwners(), ExistingFile(), FindAuxiliaryLibrary(), SiblingFile(), System::System(), WinSpecies::ApplyHydrogenSelection(), WinSpecies::ClearHydrogenSelection(), WinSpecies::SelectAllHydrogens()

### Community 147 - "IRC.cpp"
Cohesion: 0.10
Nodes (39): Apply(), Block(), Complement(), cosine(), dot(), Down(), Internal(), IRCSettings (+31 more)

### Community 148 - ".Prepared"
Cohesion: 0.19
Nodes (3): WinRT::Propagate(), WinRT::Step(), WinRT::Stop()

### Community 149 - "string"
Cohesion: 0.18
Nodes (9): CopyFile(), Exists(), Notable(), Number(), Quote(), Safe(), Split(), TeX() (+1 more)

### Community 150 - "SurfaceFieldData"
Cohesion: 0.13
Nodes (14): SurfaceFieldData, error, evaluation_seconds, grid_revision, gx, gy, gz, integral (+6 more)

### Community 152 - "WinFreq"
Cohesion: 0.05
Nodes (29): Agave, WinFreq::Join(), WinFreq::Stop(), FreqRun, QM, WinFreq, agv, cancel (+21 more)

### Community 153 - "SE.cpp"
Cohesion: 0.10
Nodes (12): LCPLCGM::Clear(), LCPLCGM::Print(), LCPLCGM, plcgm, weight, PLCGM, SE::BuildPLCGMs(), LCPLCGM (+4 more)

### Community 154 - "GuiPropagator.cpp"
Cohesion: 0.06
Nodes (30): Agave, Create(), Finished(), FoldOf(), Go(), Page, panel, Panel (+22 more)

### Community 156 - "Cells"
Cohesion: 0.08
Nodes (16): Agave, Cells, agv, changed, items, locked, onStale, panel (+8 more)

### Community 157 - "MPPT.cpp"
Cohesion: 0.14
Nodes (18): AuditSectorSums(), BuildSpinDiagnostics(), DetermineFrozenCore(), FinalizeDiagnostics(), FrozenCoreForZ(), GapProxy(), MP2Clock, MPPT::MPPT() (+10 more)

### Community 158 - "RouteDefinition"
Cohesion: 0.10
Nodes (19): RouteDefinition, enabled, equivalent_route, final_nalpha, final_nbeta, final_two_s, id, initial_state (+11 more)

### Community 159 - "JobManager.cpp"
Cohesion: 0.35
Nodes (5): SpinNumberMap(), SpinWordMap(), TypeNumberMap(), TypeWordMap(), UpperAscii()

### Community 160 - ".PrepareLinearResponse"
Cohesion: 0.23
Nodes (4): ResponseEigenvalue(), Array::Array(), Matrix::Matrix(), QM::PrepareForADPT()

### Community 164 - "iostream"
Cohesion: 0.06
Nodes (14): ADFT::ADFT(), ADFTClock, ADPT::ADPT(), QMEngine::QMEngine(), OPT::OPT(), Clock, QM::QM(), RelaxedScan::RelaxedScan() (+6 more)

### Community 165 - "ModelHessian.cpp"
Cohesion: 0.26
Nodes (10): Distance(), HessianModel, Baker, Fischer, Lindh, Unity, ModelForceConstants(), ModelHessian() (+2 more)

### Community 166 - "AuditRow"
Cohesion: 0.33
Nodes (6): AuditRow, count_mismatch, counting_error, pass, sector, sector_sum_error

### Community 168 - "MPPT.cpp"
Cohesion: 0.05
Nodes (12): MPPT::CancellationRequested(), MPPT::Enabled(), MPPT::LastEnergy(), MPPT::LastRoute(), MPPT::LastRunCertified(), MPPT::LastRunCompleted(), MPPT::LastStatus(), MPPT::RequestCancel() (+4 more)

### Community 169 - "System.cpp"
Cohesion: 0.06
Nodes (23): System::AuxiliaryBasisName(), System::AuxiliaryLibraryPath(), System::CertifyGSolver(), System::ClearSCFData(), System::Energy(), System::FixedProtonOnH(), System::GhostHydrogenCount(), System::GMatrixSolverName() (+15 more)

### Community 170 - "Cells::Item"
Cohesion: 0.12
Nodes (12): Cells::Item, all, check, def, edit, error, key, mark (+4 more)

### Community 171 - "Keyword"
Cohesion: 0.09
Nodes (22): Keyword, aliases, allowed, default_value, dependency, group, help, inverted_bool (+14 more)

### Community 173 - "GuiMD.cpp"
Cohesion: 0.09
Nodes (13): Card(), GuiMD::Launch(), GuiMD::Read(), GuiMD::Running(), GuiMD::GuiMD(), Key, def, key (+5 more)

### Community 174 - "WinADPT"
Cohesion: 0.04
Nodes (34): Agave, WinADPT::Finish(), WinADPT::Join(), WinADPT::ShowStage(), WinADPT::Stop(), QM, WinADPT, after (+26 more)

### Community 175 - ".Natom"
Cohesion: 0.14
Nodes (11): SelectedQuantumHydrogens(), AgaveBasisLibraryPath(), WinGeo::AddAtomStart(), WinGeo::CancelSelection(), WinGeo::ChangeCoordinates(), WinGeo::ChangeUnits(), WinGeo::DeleteAtom(), WinGeo::ExportBatchInput() (+3 more)

### Community 176 - "BohrToAngstrom"
Cohesion: 0.16
Nodes (6): BohrToAngstrom(), DegreeToRadian(), RadianToDegree(), WinGeo::FixSelection(), WinGeo::RefreshAxes(), WinGeo::ScanSelection()

### Community 178 - "Field"
Cohesion: 0.14
Nodes (6): AllBasisScope, saved, Field, g, scopes, species

### Community 179 - "Repolish"
Cohesion: 0.08
Nodes (25): Criterion, adft_only, key, name, CriterionApplies(), CritState, CRIT_CERTIFIED, CRIT_INFO (+17 more)

### Community 183 - ".OneParticleMatrix"
Cohesion: 0.09
Nodes (6): WriteMatrix(), RTADFT::RestoreReference(), RTADFT::StoreReference(), Species::EvaluateDipoleMatrices(), Species::SelfCoulombEnergy(), Symmetry::InerceMatrix()

### Community 186 - "MD"
Cohesion: 0.08
Nodes (20): MD::Kinetic(), MD::Temperature(), MD, bath, coupling, dof, engine, first (+12 more)

### Community 188 - "GM"
Cohesion: 0.15
Nodes (12): GM, GM::Copy(), GM::Kind(), GM::LeftOrder(), GM::Order(), order_left, order_right, GM::Print() (+4 more)

### Community 189 - "TeXSection"
Cohesion: 0.22
Nodes (9): Belongs(), HasColumn(), TeXSection, TEX_ANGULAR, TEX_CONDITIONS, TEX_OPT, TEX_PROPERTIES, TEX_SCF (+1 more)

### Community 191 - "CFP.cpp"
Cohesion: 0.17
Nodes (3): CFP::CFP(), potential, CFP::HasPotential()

### Community 194 - "SCF.cpp"
Cohesion: 0.05
Nodes (40): CopyTextFile(), SCF::ClearWorkingFockHistory(), SCF::Converged(), SCF::Cycle(), SCF::DensityError(), SCF::DensityHistory(), SCF::DensityTolerance(), SCF::DIISEnabled() (+32 more)

### Community 197 - "EquationImage"
Cohesion: 0.19
Nodes (5): EquationImage, mask, natural, tinted, tintedLight

### Community 199 - "DispersionD3"
Cohesion: 0.06
Nodes (21): DispersionD2, c6, DispersionD2::DispersionD2(), error, radius, s6, D3C6(), D3Count() (+13 more)

### Community 201 - "Becke"
Cohesion: 0.15
Nodes (7): Becke, derivative_partition_product, derivative_product_jacobian, derivative_radius, derivative_radius_jacobian, derivative_sum_jacobian, derivative_workspace_atoms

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
Cohesion: 0.38
Nodes (4): Bessel, nztab, SKMSTab, Matrix

### Community 214 - ".ReadNuclearBasis"
Cohesion: 0.25
Nodes (6): FindNuclearBasisLibrary(), FindPB45Identity(), PB45Identity, name, primitive_fingerprint, record_sha256

### Community 215 - "PeriodicFamilyId"
Cohesion: 0.17
Nodes (12): PeriodicFamilyId, PF_ACTINIDE, PF_ALKALI, PF_ALKALINE, PF_COUNT, PF_HALOGEN, PF_LANTHANIDE, PF_METALLOID (+4 more)

### Community 216 - "RTADFT"
Cohesion: 0.06
Nodes (23): QM, RTADFT, energy_tolerance, field_amplitude, field_coupling_energy, field_free_energy, field_type, fock_tolerance (+15 more)

### Community 217 - ".PrepareForSCF"
Cohesion: 0.11
Nodes (10): Counts(), Csv, DeltaSCF, ProtonSpecies(), ReadCsv(), to_string_p(), WinSCF::LoadedCheckpoint(), WinSCF::ResetForNewGeometry() (+2 more)

### Community 218 - "JobManager::Run"
Cohesion: 0.10
Nodes (6): RTADFT::RTADFT(), AttosecondToAU(), WinRT::KickEdited(), WinRT::SaveField(), WinRT::Setup(), WinRT::WinRT()

### Community 219 - "OPT.h"
Cohesion: 0.16
Nodes (13): Gradient, Internals, QM, Spin, System, Agave, Grid, Surface (+5 more)

### Community 220 - "NoseHoover"
Cohesion: 0.12
Nodes (10): NoseHoover::Energy(), NoseHoover, dof, heat, kT, length, omega, Q (+2 more)

### Community 221 - "Symmetry.cpp"
Cohesion: 0.28
Nodes (4): Symmetry::HasI(), Symmetry::PointGroup(), mulliken, Symmetry::Symmetry()

### Community 222 - "WinElement"
Cohesion: 0.17
Nodes (7): QToolButton, WinElement, element, public, selected_element, WinElement::WinElement(), QGridLayout

### Community 223 - "FreqRun"
Cohesion: 0.13
Nodes (11): FreqRun, attempt, engine, failure, fixed, good, hs, retry (+3 more)

### Community 224 - "Model"
Cohesion: 0.16
Nodes (10): Agave, Atom, Model, agv, crs, drawmol, mol, q (+2 more)

### Community 226 - "ResultTable"
Cohesion: 0.29
Nodes (6): ResultBlock, name, opt_cycle, scan_point, scf_run, text

### Community 228 - "EnergyGradient"
Cohesion: 0.15
Nodes (10): EnergyGradient, dipole, energy, failure, gradient, gradient_complete, ok, polar (+2 more)

### Community 230 - "Evaluator.h"
Cohesion: 0.24
Nodes (7): Basis, Matrix, Set, Species, Spin, System, Radial::Radial()

### Community 231 - "GridResults"
Cohesion: 0.13
Nodes (12): AnalysisGrid, GridResults, angular, cancelled, l2, orbitals, radial, tang (+4 more)

### Community 232 - "MP2Configuration"
Cohesion: 0.12
Nodes (30): AddPair(), AddSingles(), CrossSpecies(), DistinguishableChannel(), ExcitationText(), ExportAmplitude(), Flags(), MakeSpace() (+22 more)

### Community 233 - "TDOptions"
Cohesion: 0.20
Nodes (9): TDOptions, alpha_tol, max_iter, nstates, ortho_tol, progress, tda, tolerance (+1 more)

### Community 234 - "Primitive"
Cohesion: 0.40
Nodes (5): Kind, Bend, Dihedral, LinearBend, Stretch

### Community 236 - "width"
Cohesion: 0.12
Nodes (8): width, Viewer::FitToScene(), Viewer::Grab(), Viewer::initializeGL(), Viewer::MoleculeBounds(), Viewer::paintGL(), Viewer::Viewer(), palette

### Community 237 - "IntegralMatrix"
Cohesion: 0.10
Nodes (19): FlattenShells(), IntegralBlock, v, IntegralMatrix(), Saved, c, e, sp (+11 more)

### Community 238 - "DenominatorRow"
Cohesion: 0.17
Nodes (11): DenominatorRow, amplitude_norm, count_below_ten_warning, count_below_warning, count_total, count_zero, maximum_amplitude, min_excitation (+3 more)

### Community 239 - "PairRow"
Cohesion: 0.17
Nodes (11): PairRow, channel, energy, model, occupied_a, occupied_b, sector, species_a (+3 more)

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
Cohesion: 0.15
Nodes (6): WinFreq::SaveImage(), SpectrumView, freq, fwhm, inten, public

### Community 247 - "LehmannState"
Cohesion: 0.17
Nodes (12): LehmannState, eigenvalue, energy, nalpha, nbeta, rayleigh, residual, root (+4 more)

### Community 248 - "WinADPT::ComputeConceptual"
Cohesion: 0.27
Nodes (4): WinADPT::ComputeConceptual(), WinADPT::ComputeOrbital(), WinADPT::ComputePolarizability(), WinADPT::Refusal()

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
Cohesion: 0.16
Nodes (11): WinTDDFT::Compute(), WinTDDFT::Join(), WinTDDFT::Save(), WinTDDFT::Stop(), WinTDDFT::Sync(), Keep(), Lines(), Number() (+3 more)

### Community 256 - "TimerRow"
Cohesion: 0.33
Nodes (6): TimerRow, peak_bytes, sector, stage, threads, wall

### Community 258 - "GradientShellRef"
Cohesion: 0.18
Nodes (9): GradientERI(), GradientFourBlock, v, GradientShellRef, atom, offset, r, shell (+1 more)

### Community 260 - "FrozenOrbitalRow"
Cohesion: 0.40
Nodes (5): FrozenOrbitalRow, energy, index, species, spin

### Community 261 - "Preview"
Cohesion: 0.27
Nodes (8): Check(), CheckSemantics(), CheckSyntax(), Dir(), Parse(), Preview(), SaveModel(), Warnings()

### Community 262 - "Energy"
Cohesion: 0.29
Nodes (7): Energy, cycle, opt, point, run, stage, values

### Community 263 - "MP2Algebra.h"
Cohesion: 0.50
Nodes (5): Distinguishable(), Integral(), SameSpinFullOrdered(), SameSpinUnique(), TransitionIndex()

### Community 264 - "WinSpecies::WinSpecies"
Cohesion: 0.18
Nodes (6): WinSpecies::SyncMultiplet(), MultipletName(), ParticleSpin, PrimaryBasisLibraryPath(), ReadBasisNames(), ReadPositronNames()

### Community 266 - "Observatory.h"
Cohesion: 0.05
Nodes (33): Agave, Cells, CoordPlot, InputBuilder::SyncFromModel(), ObservatoryHeader::RefreshIdle(), InputBuilder, agv, lockable (+25 more)

### Community 268 - "Modal"
Cohesion: 0.12
Nodes (13): Modal, act, acted, delay, forced, limit, miss, seen (+5 more)

### Community 270 - "LehmannResult"
Cohesion: 0.04
Nodes (46): LehmannModel, core_energy, g, h, norb, s, LehmannPole, amplitude (+38 more)

### Community 271 - "SQO.h"
Cohesion: 0.33
Nodes (5): LCSumKDC, SQC, SQEO, SumSQC, Tag

### Community 273 - "SciField"
Cohesion: 0.22
Nodes (5): SciField::Commit(), SciField, hi, lo, public

### Community 276 - "Species"
Cohesion: 0.18
Nodes (12): At(), Create(), Describe(), Rows(), Show(), Species, alpha, beta (+4 more)

### Community 278 - "WinAngular::WinAngular"
Cohesion: 0.20
Nodes (4): section, WinAngular::EvaluationFinished(), WinAngular::LoadedCheckpoint(), WinAngular::WinAngular()

### Community 279 - "Species.h"
Cohesion: 0.39
Nodes (7): Array, Basis, ComplexMatrix, ECP, Matrix, Structure, System

### Community 281 - "GradientTermStatus"
Cohesion: 0.25
Nodes (7): GradientTermStatus, certified, evaluation, implemented, name, norm, required

### Community 282 - "GuiCriteria.cpp"
Cohesion: 0.15
Nodes (8): Cells::Cells(), Cells::Refresh(), Defaults(), Every(), Same(), SetEditor(), Show(), Thresholds()

### Community 283 - "FieldType"
Cohesion: 0.50
Nodes (4): FieldType, FIELD_GAUSSIAN, FIELD_KICK, FIELD_NONE

### Community 287 - "Group"
Cohesion: 0.29
Nodes (7): Group, Acceleration, Certification, Convergence, GMatrix, Limits, Method

### Community 288 - "CutCanvas"
Cohesion: 0.29
Nodes (5): CutCanvas::Area(), CutCanvas, contours, cursor, data

### Community 291 - "QWidget"
Cohesion: 0.18
Nodes (15): Caption(), Card(), CycleChart::CycleChart(), ErrorLine(), Head(), InputBuilder::InputBuilder(), Metric(), PoleSpectrum::PoleSpectrum() (+7 more)

### Community 292 - "Step"
Cohesion: 0.17
Nodes (12): Step, dmu, energy, field, fockRms, herm, idem, imag (+4 more)

### Community 293 - "Viewer::SaveImage"
Cohesion: 0.33
Nodes (4): Curve::SaveImage(), Curve::SetLabels(), Viewer::ChangeTags(), Viewer::SaveImage()

### Community 294 - "AutoViewRange"
Cohesion: 0.33
Nodes (6): AutoViewRange, high, low, negative, positive, valid

### Community 297 - "InversionSolver"
Cohesion: 0.33
Nodes (6): InversionSolver, Cholesky, EVD, LU, QR, SVD

### Community 298 - "CutAtom"
Cohesion: 0.33
Nodes (5): CutAtom, name, off, u, v

### Community 299 - "ExcitedStates"
Cohesion: 0.10
Nodes (14): WriteExcited(), SCF::StoreWorkingFock(), SCF::SCF(), ExcitedStates, c, dipole, nbas, no (+6 more)

### Community 304 - "Viewer.h"
Cohesion: 0.11
Nodes (12): Agave, AtomVisible(), Label, text, x, y, Plotter, SelectedAtoms() (+4 more)

### Community 305 - "CutCanvas"
Cohesion: 0.17
Nodes (15): CutPanel, canvas, close, contours, cursor, percentiles, plane, position (+7 more)

### Community 306 - ".Diagonalize"
Cohesion: 0.60
Nodes (3): LapackComplexImag(), LapackComplexReal(), MakeLapackComplex()

### Community 311 - "Fixed"
Cohesion: 0.50
Nodes (4): Fixed, method, name, text

### Community 312 - "impl"
Cohesion: 0.50
Nodes (3): impl, cancel_requested, last

### Community 313 - "Point"
Cohesion: 0.50
Nodes (4): Point, e, x, y

### Community 314 - "GuiSection.h"
Cohesion: 0.16
Nodes (6): GuiSection, body, col, head, Agave, QM

### Community 315 - "Kind"
Cohesion: 0.50
Nodes (4): Kind, Angle, Dihedral, Distance

### Community 324 - "Parameter.h"
Cohesion: 0.10
Nodes (15): Matrix, PII, QM, Spin, System, Bessel::Bessel(), Array, System (+7 more)

### Community 326 - "Entry"
Cohesion: 0.29
Nodes (5): Entry, dimensions, fock, residual, weights

### Community 330 - "LocalDescriptors"
Cohesion: 0.33
Nodes (6): LocalDescriptors, gradient, pauli, rho, tau, weizsaecker

## Knowledge Gaps
- **2599 isolated node(s):** `step`, `dipole_derivatives`, `polarizability`, `residual`, `warm_start` (+2594 more)
  These have ≤1 connection - possible missing edges or undocumented components. (Counts symbols only; 3934 node(s) total have ≤1 connection when file, concept and rationale nodes are included.)
- **147 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `SCF` connect `SCF` to `Gradient`, `.WriteState`, `vector`, `WinOPT::Setup`, `WinRT`, `ThermalOccupations`, `SCF::Step`, `Species`, `System`, `WinFreq::Compute`, `GuiPropagator.cpp`, `MPPT.cpp`, `.PrepareLinearResponse`, `RelaxedScan`, `OPT::Step`, `iostream`, `.SaveResults`, `WinProp`, `ExcitedStates`, `.ReadState`, `Block`, `Compute`, `Matrix.h`, `map`, `main`, `NMR.cpp`, `SCFWorker`, `SCF.cpp`, `.Run`, `CoordPlot`, `Observatory.cpp`, `.PrepareForSCF`, `QMEngine`, `main.cpp`, `WinAngular::Render`, `RTADFT.cpp`, `WinADPT::ComputeConceptual`, `.Finish`?**
  _High betweenness centrality (0.096) - this node is a cross-community bridge._
- **Are the 56 inferred relationships involving `SCF` (e.g. with `.Conceptual()` and `.ExactExchangeSpecies()`) actually correct?**
  _`SCF` has 56 INFERRED edges - model-reasoned connections that need verification._
- **What connects `step`, `dipole_derivatives`, `polarizability` to the rest of the system?**
  _2599 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `SCF` be split into smaller, more focused modules?**
  _Cohesion score 0.009009009009009009 - nodes in this community are weakly interconnected._
- **Why does `System` connect `System` to `System.h`, `GuiInput.cpp`, `Parameter.h`, `Gradient`, `.WriteState`, `WinRT`, `.PrepareForSCF`, `SCF::Step`, `ADFT`, `QM`, `.Multiply`, `.PrepareLinearResponse`, `.SaveResults`, `System.cpp`, `.ReadState`, `.Natom`, `.OneParticleMatrix`, `WinSpecies`, `Matrix.h`, `map`, `main`, `SCF.cpp`, `Observatory.cpp`, `QMEngine`, `.WriteProtonSettings`, `Agave`, `main`, `WinAngular::Render`, `RTADFT.cpp`, `WinPlot.cpp`, `.Finish`?**
  _High betweenness centrality (0.062) - this node is a cross-community bridge._
- **Are the 37 inferred relationships involving `System` (e.g. with `.EvaluateMinMaxDiagnostics()` and `.ParticleBindingEnergy()`) actually correct?**
  _`System` has 37 INFERRED edges - model-reasoned connections that need verification._
- **Should `WinPlot` be split into smaller, more focused modules?**
  _Cohesion score 0.015352086780658209 - nodes in this community are weakly interconnected._