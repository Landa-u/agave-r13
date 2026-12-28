# Feature map de la GUI (generado)

Generado por `tests/gui/ui_to_featuremap.py` desde `AGAVE_DUMP_UI` con `water_hartree_baseline.inp`; no editar a mano.
Selector del driver (`AGAVE_DRIVER`): el `objectName`, o `text:<texto>` si no tiene.

Controles interactivos: 695; con objectName: 526 (75 %).

## Pestañas

- WinADPT: DFT conceptual | Energía de enlace de orbital | Polarizabilidad
- WinProp: Funciones de Green | G1PP
- WinTDDFT: TD-DFT Energy
- MethodTabs: SCF | OPT | MD | Properties | Post-SCF | ADPT | Frequencies | RT-ADFT | TD-DFT
- SpeciesTabs: ELECTRON | POSITRON | HYDROGEN | PROTON
- TelemetryTabs: SCF | Algorithm | OPT | MD | Angular | MP2 | G1PP | RT

## Docks

- INPUT BUILDER
- RENDERING
- TELEMETRY

## Controles por sección

### GlassCard

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `Crit_MD_DRIFT_FAIL` | QLineEdit | 10 | Red drift / meV·atom⁻¹·ps⁻¹
MD_DRIFT_FAIL: 10 | sí |
| `Crit_MD_DRIFT_MIN_PS` | QLineEdit | 0.1 | Minimum time / ps
MD_DRIFT_MIN_PS: 0.1 | sí |
| `Crit_MD_DRIFT_MIN_STEPS` | QLineEdit | 200 | Minimum steps to judge
MD_DRIFT_MIN_STEPS: 200 | sí |
| `Crit_MD_DRIFT_WARNING` | QLineEdit | 1 | Amber drift / meV·atom⁻¹·ps⁻¹
MD_DRIFT_WARNING: 1 | sí |
| `DrawAtom` | QToolButton |  | Insert atom: periodic table; click again to finish | sí |
| `GeoBohr` | QCheckBox | Bohrs |  | sí |
| `GeoCoords` | QToolButton | cart | Coordinates: Cartesian / Z-matrix | sí |
| `GeoDelete` | QToolButton |  | Delete the selected atoms, or the last one | sí |
| `GeoLabels` | QComboBox | None / Symbols / Numbers / Sym+Num / Mulliken Charge / Mulli |  | sí |
| `GeoMeasure` | QToolButton |  | Measurement | sí |
| `GeoRedo` | QToolButton |  | Redo geometry | sí |
| `GeoShowAtoms` | QToolButton |  | Show / hide atoms and bonds | sí |
| `GeoSymmetry` | QToolButton |  | Symmetry | sí |
| `GeoUndo` | QToolButton |  | Undo geometry | sí |
| `Md_DISPERSION_A1` | QLineEdit |  | DISPERSION_A1
D3BJ: required, no factory value. | no |
| `Md_DISPERSION_A2` | QLineEdit |  | DISPERSION_A2
D3BJ: required, no factory value. | no |
| `Md_DISPERSION_S6` | QLineEdit |  | DISPERSION_S6 | no |
| `Md_DISPERSION_S8` | QLineEdit |  | DISPERSION_S8
D3BJ: required, no factory value. | no |
| `Md_DISPERSION` | QComboBox | NONE / D2 / D3BJ | DISPERSION | sí |
| `Md_MD_EQUILIBRATION` | QLineEdit |  | MD_EQUILIBRATION | sí |
| `Md_MD_NHC_FREQUENCY` | QLineEdit |  | MD_NHC_FREQUENCY | no |
| `Md_MD_NHC_LENGTH` | QLineEdit |  | MD_NHC_LENGTH
1 to 20. | no |
| `Md_MD_RDF_MAX` | QLineEdit |  | MD_RDF_MAX | no |
| `Md_MD_RDF_WIDTH` | QLineEdit |  | MD_RDF_WIDTH | no |
| `Md_MD_RDF` | QLineEdit |  | MD_RDF
Elements of the molecule. | sí |
| `Md_MD_RESTART` | QLineEdit |  | MD_RESTART
A <job>_md_restart.txt; not with a velo | sí |
| `Md_MD_SCALE_INTERVAL` | QLineEdit |  | MD_SCALE_INTERVAL | no |
| `Md_MD_SEED` | QLineEdit |  | MD_SEED
Random initial velocities. | sí |
| `Md_MD_STEPS` | QLineEdit |  | MD_STEPS | sí |
| `Md_MD_TAU` | QLineEdit |  | MD_TAU
Not smaller than the time step. | no |
| `Md_MD_TEMPERATURE` | QLineEdit |  | MD_TEMPERATURE | sí |
| `Md_MD_THERMOSTAT` | QComboBox | NONE / NOSE_HOOVER / BERENDSEN / SCALING | MD_THERMOSTAT | sí |
| `Md_MD_TIMESTEP` | QLineEdit |  | MD_TIMESTEP | sí |
| `Md_MD_VELOCITIES` | QLineEdit |  | MD_VELOCITIES
bohr / a.u. of time, 3 per atom. | sí |
| `Md_MD_WARM_START` | QComboBox | OFF / ON | MD_WARM_START | sí |
| `Md_MD` | QComboBox | OFF / ON | MD
For the saved .inp; Launch always runs it ON. | sí |
| `PeriodicBox` | QGroupBox | Periodic table · select an element, then click the molecular |  | sí |
| `PrimaryAction` | QPushButton | Guardar .inp | Write an AGAVE batch input (.inp) and its geometry | sí |
| `ProofStream` | QPlainTextEdit |  |  | sí |
| `ScfSettingsToggle` | QToolButton | Method settings |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | no |
| `StateBadge` | QPushButton | NOT RUN |  | no |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `StateBadge` | QPushButton | NOT RUN |  | sí |
| `ViewRestore_ACTIVE_SPACE_SHIFT_TOL` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_AUX_BASIS` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_AUX_METRIC_THRESHOLD` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_CERTIFY_SOLVER` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_CONSTRAINT_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_DAMPING` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_DENSITY_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_DIIS_SIZE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_DIIS_START` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_DIIS` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_ETA_SHIFT_TOL` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_FIT_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_G_THRESHOLD` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_HERMITICITY_TOL` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_IDEMPOTENCY_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_MATRIX_DIAGNOSTICS` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_MAX_CYCLES` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_METRIC_THRESHOLD` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_MINMAX_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_MIXING` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_MP2_AMPLITUDE_NONPERTURBATIVE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_MP2_AMPLITUDE_WARNING` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_MP2_CONTACT_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_MP2_COUNTING_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_MP2_DENOMINATOR_WARNING` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_MP2_DENOMINATOR_ZERO` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_MP2_SECTOR_SUM_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_MP2_SPIN_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_MU_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_OPT_ARMIJO` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_OPT_MAX_CYCLES` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_OPT_MAX_DISPLACEMENT` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_OPT_MAX_FORCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_OPT_RMS_DISPLACEMENT` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_OPT_RMS_FORCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_OPT_TRUST_MAX` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_OPT_TRUST_RMS` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_ORTHONORMALITY_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_PARALLEL_INTEGRALS` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_PARTICLE_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_RESIDUAL_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_RESIDUE_CUTOFF` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_SCF_STREAK` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_SCREENING_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_SCREENING` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_SOLVER` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_SPIN_CONTAMINATION_MAX` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_SPIN_CONTAMINATION_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_SUM_RULE_ABS_TOL` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_SUM_RULE_REL_TOL` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_SYMMETRY_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `ViewRestore_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `View_ACTIVE_SPACE_SHIFT_TOL` | QLineEdit | 0.001 | Pole shift when the active space grows (eV).
ACTIV | no |
| `View_AUX_BASIS` | QComboBox | GENERATED | Generated from the orbital basis; no named AUXIS e | no |
| `View_AUX_METRIC_THRESHOLD` | QLineEdit | 1e-08 | Auxiliary-metric linear-dependence cut.
AUX_METRIC | no |
| `View_CERTIFY_SOLVER` | QCheckBox |  | Cross-checks the solver with a second one.
CERTIFY | no |
| `View_CONSTRAINT_TOLERANCE` | QLineEdit | 1e-07 | Residual of a fixed coordinate, in (0,1e-2].
CONST | no |
| `View_DAMPING` | QCheckBox |  | Mixes the new Fock matrix with the old one.
DAMPIN | no |
| `View_DENSITY_TOLERANCE` | QLineEdit | 0.1 | RMS change of the density matrix, worst species an | no |
| `View_DIIS_SIZE` | QLineEdit | 8 | Stored vectors.
DIIS_SIZE: 8 | no |
| `View_DIIS_START` | QLineEdit | 3 | First cycle that uses DIIS.
DIIS_START: 3 | no |
| `View_DIIS` | QCheckBox |  | Pulay extrapolation.
DIIS: ON | no |
| `View_ETA_SHIFT_TOL` | QLineEdit | 0.0001 | Peak shift of an isolated pole in the η scan (eV). | no |
| `View_FIT_TOLERANCE` | QLineEdit | 1e-05 | RMS of the auxiliary fit (ADFT methods only).
FIT_ | no |
| `View_G_THRESHOLD` | QLineEdit | 1e-12 | Eigenvalue cut of the pseudo-inverse.
G_THRESHOLD: | no |
| `View_HERMITICITY_TOL` | QLineEdit | 1e-12 | Asymmetry of H, S² and residue matrices.
HERMITICI | no |
| `View_IDEMPOTENCY_TOLERANCE` | QLineEdit | 1e-05 | Largest /PSP − P/ element.
IDEMPOTENCY_TOLERANCE:  | no |
| `View_MATRIX_DIAGNOSTICS` | QComboBox | FINAL / CYCLE | FINAL reports orthonormality, idempotency and symm | no |
| `View_MAX_CYCLES` | QLineEdit | 500 | Cycles before the SCF gives up.
MAX_CYCLES: 500 | no |
| `View_METRIC_THRESHOLD` | QLineEdit | 1e-08 | Smallest eigenvalue of the proton metric kept.
MET | no |
| `View_MINMAX_TOLERANCE` | QLineEdit | 1e-06 | Min–Max gap (ADFT methods only).
MINMAX_TOLERANCE: | no |
| `View_MIXING` | QLineEdit | 0.3 | Damping fraction in [0,1].
MIXING: 0.3 | no |
| `View_MP2_AMPLITUDE_NONPERTURBATIVE` | QLineEdit | 0.5 | Amplitudes above it mark MP2 as non-perturbative.
 | no |
| `View_MP2_AMPLITUDE_WARNING` | QLineEdit | 0.2 | Amplitudes above it are reported.
MP2_AMPLITUDE_WA | no |
| `View_MP2_CONTACT_TOLERANCE` | QLineEdit | 1e-05 | Contact density against its audit.
MP2_CONTACT_TOL | no |
| `View_MP2_COUNTING_TOLERANCE` | QLineEdit | 1e-12 | Pair/amplitude count check (Eh).
MP2_COUNTING_TOLE | no |
| `View_MP2_DENOMINATOR_WARNING` | QLineEdit | 0.001 | Smaller denominators are reported (Eh).
MP2_DENOMI | no |
| `View_MP2_DENOMINATOR_ZERO` | QLineEdit | 1e-12 | Orbital-energy denominators below it are errors (E | no |
| `View_MP2_SECTOR_SUM_TOLERANCE` | QLineEdit | 1e-10 | Sum over sectors against the total (Eh).
MP2_SECTO | no |
| `View_MP2_SPIN_TOLERANCE` | QLineEdit | 1e-06 | Spin-contamination bound of the reference.
MP2_SPI | no |
| `View_MU_TOLERANCE` | QLineEdit | 1e-10 | Accuracy of the chemical potential solved at fixed | no |
| `View_OPT_ARMIJO` | QLineEdit | 0.0001 | Sufficient-decrease test of the line search, in (0 | no |
| `View_OPT_MAX_CYCLES` | QLineEdit | 100 | Steps before the optimization gives up.
OPT_MAX_CY | no |
| `View_OPT_MAX_DISPLACEMENT` | QLineEdit | 0.0012 | Largest step component (bohr).
OPT_MAX_DISPLACEMEN | no |
| `View_OPT_MAX_FORCE` | QLineEdit | 0.0003 | Largest gradient component (Eh/bohr).
OPT_MAX_FORC | no |
| `View_OPT_RMS_DISPLACEMENT` | QLineEdit | 0.0008 | RMS step (bohr).
OPT_RMS_DISPLACEMENT: 0.0008 | no |
| `View_OPT_RMS_FORCE` | QLineEdit | 0.0001 | RMS gradient (Eh/bohr).
OPT_RMS_FORCE: 0.0001 | no |
| `View_OPT_TRUST_MAX` | QLineEdit | 0.2 | Largest allowed step component (bohr).
OPT_TRUST_M | no |
| `View_OPT_TRUST_RMS` | QLineEdit | 0.1 | RMS of the allowed step (bohr).
OPT_TRUST_RMS: 0.1 | no |
| `View_ORTHONORMALITY_TOLERANCE` | QLineEdit | 1e-07 | Largest /CᵀSC − 1/ element.
ORTHONORMALITY_TOLERAN | no |
| `View_PARALLEL_INTEGRALS` | QCheckBox |  | Threaded integral evaluation.
PARALLEL_INTEGRALS:  | no |
| `View_PARTICLE_TOLERANCE` | QLineEdit | 1e-06 | Largest particle-number error of the density.
PART | no |
| `View_RESIDUAL_TOLERANCE` | QLineEdit | 1e-05 | RMS of the Fock–density commutator; the same limit | no |
| `View_RESIDUE_CUTOFF` | QLineEdit | 1e-06 | Smallest residue reported.
RESIDUE_CUTOFF: 1e-06 | no |
| `View_SCF_STREAK` | QLineEdit | 2 | Consecutive passing cycles needed.
SCF_STREAK: 2 | no |
| `View_SCREENING_TOLERANCE` | QLineEdit | 1e-12 | Integrals below it are skipped.
SCREENING_TOLERANC | no |
| `View_SCREENING` | QCheckBox |  | Skips negligible integrals.
SCREENING: ON | no |
| `View_SOLVER` | QComboBox | AUTO / CHOLESKY / EVD / SVD | Inversion of the auxiliary metric.
SOLVER: AUTO | no |
| `View_SPIN_CONTAMINATION_MAX` | QLineEdit | 1e-06 | Largest ⟨S²⟩ deviation of a pole.
SPIN_CONTAMINATI | no |
| `View_SPIN_CONTAMINATION_TOLERANCE` | QLineEdit | 0.05 | Largest ⟨S²⟩ deviation from S(S+1).
SPIN_CONTAMINA | no |
| `View_SUM_RULE_ABS_TOL` | QLineEdit | 1e-10 | Absolute tolerance of the spectral sum rules.
SUM_ | no |
| `View_SUM_RULE_REL_TOL` | QLineEdit | 1e-08 | Relative tolerance of the spectral sum rules.
SUM_ | no |
| `View_SYMMETRY_TOLERANCE` | QLineEdit | 1e-09 | Largest asymmetry of the density and Fock matrices | no |
| `View_TOLERANCE` | QLineEdit | 1e-06 | Energy change from the previous cycle (Eh); with M | no |
| `text:Advanced (fixed today)` | QToolButton | Advanced (fixed today) |  | sí |
| `text:PBC` | QCheckBox | PBC |  | sí |
| `text:Preview .inp` | QPushButton | Preview .inp | Show and edit the input as the text engine will re | sí |
| `text:▶` | QToolButton | ▶ | Play the accepted geometries | sí |

### GuiMD

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `MdLaunch` | QPushButton | ▶ Launch MD |  | no |
| `MdStop` | QPushButton | ■ Stop |  | no |
| `MdView` | QPushButton | View .inp |  | sí |

### PostScfPage

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `Crit_ACTIVE_SPACE_SHIFT_TOL` | QLineEdit | 0.001 | Pole shift when the active space grows (eV).
ACTIV | sí |
| `Crit_ANGULAR_CLUSTER_MESH` | QLineEdit | 0.05 | From 0.04 to 1.
ANGULAR_CLUSTER_MESH: 0.05 | sí |
| `Crit_ANGULAR_CLUSTER_TOL` | QLineEdit | 0.005 | Largest change of a cluster distance between meshe | sí |
| `Crit_ANGULAR_DEGENERACY_TOL` | QLineEdit | 1e-05 | Orbitals closer in energy than this are one degene | sí |
| `Crit_ANGULAR_GRID_TOL` | QLineEdit | 1e-05 | Largest change allowed between the main and the ch | sí |
| `Crit_ANGULAR_LMAX` | QLineEdit | 4 | From 0 to 4.
ANGULAR_LMAX: 4 | sí |
| `Crit_ETA_SHIFT_TOL` | QLineEdit | 0.0001 | Peak shift of an isolated pole in the η scan (eV). | sí |
| `Crit_HERMITICITY_TOL` | QLineEdit | 1e-12 | Asymmetry of H, S² and residue matrices.
HERMITICI | sí |
| `Crit_METRIC_THRESHOLD` | QLineEdit | 1e-08 | Smallest eigenvalue of the proton metric kept.
MET | sí |
| `Crit_MP2_AMPLITUDE_EXPORT` | QLineEdit | 0 | Smaller amplitudes are not exported; 0 exports all | sí |
| `Crit_MP2_AMPLITUDE_NONPERTURBATIVE` | QLineEdit | 0.5 | Amplitudes above it mark MP2 as non-perturbative.
 | sí |
| `Crit_MP2_AMPLITUDE_WARNING` | QLineEdit | 0.2 | Amplitudes above it are reported.
MP2_AMPLITUDE_WA | sí |
| `Crit_MP2_CONTACT_TOLERANCE` | QLineEdit | 1e-05 | Contact density against its audit.
MP2_CONTACT_TOL | sí |
| `Crit_MP2_COUNTING_TOLERANCE` | QLineEdit | 1e-12 | Pair/amplitude count check (Eh).
MP2_COUNTING_TOLE | sí |
| `Crit_MP2_DENOMINATOR_WARNING` | QLineEdit | 0.001 | Smaller denominators are reported (Eh).
MP2_DENOMI | sí |
| `Crit_MP2_DENOMINATOR_ZERO` | QLineEdit | 1e-12 | Orbital-energy denominators below it are errors (E | sí |
| `Crit_MP2_MAXIMUM_EXPORT_ROWS` | QLineEdit | 200000 | Rows of each exported table.
MP2_MAXIMUM_EXPORT_RO | sí |
| `Crit_MP2_MEMORY_MB` | QLineEdit | 512 | Largest tensor allowed (MB).
MP2_MEMORY_MB: 512 | sí |
| `Crit_MP2_SECTOR_SUM_TOLERANCE` | QLineEdit | 1e-10 | Sum over sectors against the total (Eh).
MP2_SECTO | sí |
| `Crit_MP2_SPIN_TOLERANCE` | QLineEdit | 1e-06 | Spin-contamination bound of the reference.
MP2_SPI | sí |
| `Crit_POLE_TOL` | QLineEdit | 1e-08 | Pole positions (Eh).
POLE_TOL: 1e-08 | sí |
| `Crit_RESIDUE_CUTOFF` | QLineEdit | 1e-06 | Smallest residue reported.
RESIDUE_CUTOFF: 1e-06 | sí |
| `Crit_SPIN_CONTAMINATION_MAX` | QLineEdit | 1e-06 | Largest ⟨S²⟩ deviation of a pole.
SPIN_CONTAMINATI | sí |
| `Crit_SUM_RULE_ABS_TOL` | QLineEdit | 1e-10 | Absolute tolerance of the spectral sum rules.
SUM_ | sí |
| `Crit_SUM_RULE_REL_TOL` | QLineEdit | 1e-08 | Relative tolerance of the spectral sum rules.
SUM_ | sí |
| `Restore_ACTIVE_SPACE_SHIFT_TOL` | QToolButton | ↺ | Restore the default | no |
| `Restore_ANGULAR_CLUSTER_MESH` | QToolButton | ↺ | Restore the default | no |
| `Restore_ANGULAR_CLUSTER_TOL` | QToolButton | ↺ | Restore the default | no |
| `Restore_ANGULAR_DEGENERACY_TOL` | QToolButton | ↺ | Restore the default | no |
| `Restore_ANGULAR_GRID_TOL` | QToolButton | ↺ | Restore the default | no |
| `Restore_ANGULAR_LMAX` | QToolButton | ↺ | Restore the default | no |
| `Restore_ETA_SHIFT_TOL` | QToolButton | ↺ | Restore the default | no |
| `Restore_HERMITICITY_TOL` | QToolButton | ↺ | Restore the default | no |
| `Restore_METRIC_THRESHOLD` | QToolButton | ↺ | Restore the default | no |
| `Restore_MP2_AMPLITUDE_EXPORT` | QToolButton | ↺ | Restore the default | no |
| `Restore_MP2_AMPLITUDE_NONPERTURBATIVE` | QToolButton | ↺ | Restore the default | no |
| `Restore_MP2_AMPLITUDE_WARNING` | QToolButton | ↺ | Restore the default | no |
| `Restore_MP2_CONTACT_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_MP2_COUNTING_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_MP2_DENOMINATOR_WARNING` | QToolButton | ↺ | Restore the default | no |
| `Restore_MP2_DENOMINATOR_ZERO` | QToolButton | ↺ | Restore the default | no |
| `Restore_MP2_MAXIMUM_EXPORT_ROWS` | QToolButton | ↺ | Restore the default | no |
| `Restore_MP2_MEMORY_MB` | QToolButton | ↺ | Restore the default | no |
| `Restore_MP2_SECTOR_SUM_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_MP2_SPIN_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_POLE_TOL` | QToolButton | ↺ | Restore the default | no |
| `Restore_RESIDUE_CUTOFF` | QToolButton | ↺ | Restore the default | no |
| `Restore_SPIN_CONTAMINATION_MAX` | QToolButton | ↺ | Restore the default | no |
| `Restore_SUM_RULE_ABS_TOL` | QToolButton | ↺ | Restore the default | no |
| `Restore_SUM_RULE_REL_TOL` | QToolButton | ↺ | Restore the default | no |

### MethodTabs

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `(sin selector)` | QComboBox | Alpha / Beta |  | sí |
| `(sin selector)` | QComboBox | Alpha / Beta |  | sí |
| `(sin selector)` | QComboBox | Electron / Positron / Proton |  | sí |
| `(sin selector)` | QComboBox | Electron / Positron / Proton |  | sí |
| `(sin selector)` | QComboBox | G0 / G0tAG0 |  | no |
| `(sin selector)` | QComboBox | G1PP-1 / G1PP-2 / G1PP-P3 / G1PP-3 / G1PP-P4 / SCF |  | sí |
| `(sin selector)` | QComboBox | Particle binding energies |  | sí |
| `(sin selector)` | QComboBox | TODOS LOS ELECTRONES / NÚCLEO CONGELADO |  | no |
| `(sin selector)` | QSpinBox |  |  | sí |
| `AdptOrbitalGo` | QPushButton | Evaluar orbital |  | sí |
| `AdptOrbital` | QSpinBox |  |  | sí |
| `AdptPolarGo` | QPushButton | Calcular polarizabilidad |  | sí |
| `AdptSpecies` | QComboBox | Electrón / Positrón / Protón |  | sí |
| `AdptSpin` | QComboBox | Alfa / Beta |  | sí |
| `AngularRun` | QPushButton | Calcular | ✕ Núcleos clásicos: 0; se admite exactamente 1
✕ S | no |
| `ConceptualCompute` | QPushButton | Calcular descriptores |  | sí |
| `ConceptualDelta` | QCheckBox | Incluir ΔSCF (dos SCF adicionales: N−1 y N+1) |  | sí |
| `Crit_CONSTRAINT_TOLERANCE` | QLineEdit | 1e-07 | Residual of a fixed coordinate, in (0,1e-2].
CONST | sí |
| `Crit_OPT_ARMIJO` | QLineEdit | 0.0001 | Sufficient-decrease test of the line search, in (0 | sí |
| `Crit_OPT_FOLLOW` | QLineEdit | 1 | PRFO: Hessian mode climbed, from 1.
OPT_FOLLOW: 1 | sí |
| `Crit_OPT_HESSIAN` | QComboBox | AUTO / NUMERIC / FISCHER / LINDH / BAKER / UNITY | AUTO: the one of the method.
OPT_HESSIAN: AUTO | sí |
| `Crit_OPT_LINESEARCH` | QComboBox | ARMIJO | Only ARMIJO is available.
OPT_LINESEARCH: ARMIJO | sí |
| `Crit_OPT_MAX_CYCLES` | QLineEdit | 100 | Steps before the optimization gives up.
OPT_MAX_CY | sí |
| `Crit_OPT_MAX_DISPLACEMENT` | QLineEdit | 0.0012 | Largest step component (bohr).
OPT_MAX_DISPLACEMEN | sí |
| `Crit_OPT_MAX_FORCE` | QLineEdit | 0.0003 | Largest gradient component (Eh/bohr).
OPT_MAX_FORC | sí |
| `Crit_OPT_METHOD` | QComboBox | BFGS / LBFGS / RFO / PRFO | Step algorithm; a run in progress takes it at the  | sí |
| `Crit_OPT_RMS_DISPLACEMENT` | QLineEdit | 0.0008 | RMS step (bohr).
OPT_RMS_DISPLACEMENT: 0.0008 | sí |
| `Crit_OPT_RMS_FORCE` | QLineEdit | 0.0001 | RMS gradient (Eh/bohr).
OPT_RMS_FORCE: 0.0001 | sí |
| `Crit_OPT_STEP` | QLineEdit | 0.05 | First step length (bohr²/Eh).
OPT_STEP: 0.05 | sí |
| `Crit_OPT_TRUST_MAX` | QLineEdit | 0.2 | Largest allowed step component (bohr).
OPT_TRUST_M | sí |
| `Crit_OPT_TRUST_RMS` | QLineEdit | 0.1 | RMS of the allowed step (bohr).
OPT_TRUST_RMS: 0.1 | sí |
| `Crit_OPT_UPDATE` | QComboBox | AUTO / BFGS / MSP / SR1 | AUTO: the one of the method.
OPT_UPDATE: AUTO | sí |
| `Crit_RT_ENERGY_TOLERANCE` | QLineEdit | 1e-07 | Energy change between inner iterations.
RT_ENERGY_ | sí |
| `Crit_RT_FOCK_TOLERANCE` | QLineEdit | 1e-08 | RMS change of the midpoint Fock matrix.
RT_FOCK_TO | sí |
| `Crit_RT_INNER_MAX` | QLineEdit | 50 | Iterations of the midpoint corrector.
RT_INNER_MAX | sí |
| `Crit_RT_STEPS` | QLineEdit | 1000 | Start stops after them. In an .inp this key also t | sí |
| `Crit_RT_TIMESTEP_AS` | QLineEdit | 0.1 | Step of the propagation (attoseconds).
RT_TIMESTEP | sí |
| `Crit_SCAN_TS` | QCheckBox |  | Batch runs only: the maximum of the scan starts a  | sí |
| `FreqCompute` | QPushButton | Calcular frecuencias |  | sí |
| `FreqFWHM` | QDoubleSpinBox |  |  | sí |
| `FreqFix` | QLineEdit |  | Átomos fijos, base 1, separados por coma | sí |
| `FreqMaxForce` | QDoubleSpinBox |  | Fuerza máxima (Eh/bohr) sobre los átomos libres: m | sí |
| `FreqOmega0` | QDoubleSpinBox |  | Corte del quasi-RRHO (Grimme): por debajo la entro | sí |
| `FreqPressure` | QDoubleSpinBox |  |  | sí |
| `FreqRetry` | QSpinBox |  | Optimizaciones permitidas antes de parar si el pun | sí |
| `FreqSavePng` | QPushButton | Guardar PNG |  | sí |
| `FreqSigma` | QSpinBox |  | Número de simetría; 0 lo calcula por conteo de rot | sí |
| `FreqStep` | QDoubleSpinBox |  |  | sí |
| `FreqTemperature` | QDoubleSpinBox |  |  | sí |
| `LayerEvery` | QSpinBox |  | LAYER_EVERY: during an SCF the 3D layers are compu | sí |
| `MerminConstraint` | QComboBox | FIXED / FREE | SPIN_CONSTRAINT | sí |
| `MerminEnsemble` | QComboBox | CANON_FD / MACROCANON / CANONICO · Not implemented | MERMIN_ENSEMBLE | sí |
| `MerminMuAlpha` | QDoubleSpinBox |  | CHEMICAL_POTENTIAL | sí |
| `MerminMuBeta` | QDoubleSpinBox |  | CHEMICAL_POTENTIAL | sí |
| `MerminNo` | QToolButton | No | MERMIN | sí |
| `MerminTemperature` | QDoubleSpinBox |  | TEMPERATURE | sí |
| `MerminYes` | QToolButton | Yes | MERMIN | sí |
| `OptSaveresults` | QToolButton | Save results |  | sí |
| `OptScan` | QToolButton | Scan |  | sí |
| `OptSetup` | QToolButton | Setup |  | sí |
| `OptStart` | QToolButton | Start |  | no |
| `OptStep` | QToolButton | Step |  | no |
| `OptStop` | QToolButton | Stop |  | no |
| `PropEvaluate` | QToolButton | Evaluate |  | sí |
| `PropOrbital` | QSpinBox |  |  | sí |
| `RadialSpecies` | QComboBox |  |  | sí |
| `Restore_CONSTRAINT_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_ARMIJO` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_FOLLOW` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_HESSIAN` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_LINESEARCH` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_MAX_CYCLES` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_MAX_DISPLACEMENT` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_MAX_FORCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_METHOD` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_RMS_DISPLACEMENT` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_RMS_FORCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_STEP` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_TRUST_MAX` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_TRUST_RMS` | QToolButton | ↺ | Restore the default | no |
| `Restore_OPT_UPDATE` | QToolButton | ↺ | Restore the default | no |
| `Restore_RT_ENERGY_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_RT_FOCK_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_RT_INNER_MAX` | QToolButton | ↺ | Restore the default | no |
| `Restore_RT_STEPS` | QToolButton | ↺ | Restore the default | no |
| `Restore_RT_TIMESTEP_AS` | QToolButton | ↺ | Restore the default | no |
| `Restore_SCAN_TS` | QToolButton | ↺ | Restore the default | no |
| `RtCenter` | QDoubleSpinBox |  | RT_FIELD | no |
| `RtEx` | QDoubleSpinBox |  | RT_FIELD | no |
| `RtEy` | QDoubleSpinBox |  | RT_FIELD | no |
| `RtEz` | QDoubleSpinBox |  | RT_FIELD | no |
| `RtField` | QComboBox | NONE / KICK / GAUSSIAN | RT_FIELD | sí |
| `RtOmega` | QDoubleSpinBox |  | RT_FIELD | no |
| `RtSave` | QToolButton | Save results |  | sí |
| `RtSetup` | QToolButton | Setup |  | sí |
| `RtSigma` | QDoubleSpinBox |  | RT_FIELD | no |
| `RtStart` | QToolButton | Start |  | sí |
| `RtStep` | QToolButton | Step |  | sí |
| `RtStop` | QToolButton | Stop |  | sí |
| `ScfCertification` | QToolButton | Certification |  | sí |
| `ScfConvergence` | QToolButton | Convergence |  | sí |
| `ScfGo` | QToolButton | Go |  | sí |
| `ScfMethod` | QComboBox | Hartree-Fock / Hartree-None / Dirac-VWN / Dirac-None / None- | SCF | sí |
| `ScfPause` | QToolButton | Pause | Pause after the cycle in progress; press again to  | no |
| `ScfSave` | QToolButton | Save results |  | no |
| `ScfSetup` | QToolButton | Setup |  | sí |
| `ScfStart` | QToolButton | Start |  | sí |
| `ScfStep` | QToolButton | Step |  | sí |
| `ScfStop` | QToolButton | Stop | Cancel the run. The cycle in progress finishes fir | no |
| `ScfTheory` | QToolButton | Theory |  | sí |
| `ScrollLeftButton` | QToolButton |  |  | no |
| `ScrollLeftButton` | QToolButton |  |  | no |
| `ScrollLeftButton` | QToolButton |  |  | no |
| `ScrollLeftButton` | QToolButton |  |  | no |
| `ScrollRightButton` | QToolButton |  |  | sí |
| `ScrollRightButton` | QToolButton |  |  | sí |
| `ScrollRightButton` | QToolButton |  |  | sí |
| `ScrollRightButton` | QToolButton |  |  | sí |
| `SectionHead` | QToolButton | 1 · ¿A qué distancia? |  | sí |
| `SectionHead` | QToolButton | 2 · ¿Qué forma tienen los orbitales? |  | sí |
| `SectionHead` | QToolButton | 3 · ¿Cómo se mueve? |  | sí |
| `SectionHead` | QToolButton | 4 · ¿Está deformada? |  | sí |
| `SectionHead` | QToolButton | 5 · ¿Me puedo fiar? |  | sí |
| `SectionHead` | QToolButton | Correlación (MP2) |  | sí |
| `SectionHead` | QToolButton | Energías de enlace |  | sí |
| `SectionHead` | QToolButton | Estructura espacial (Angular) |  | sí |
| `text:Advanced (fixed today)` | QToolButton | Advanced (fixed today) |  | sí |
| `text:Cancelar` | QPushButton | Cancelar |  | no |
| `text:Cancelar` | QPushButton | Cancelar |  | no |
| `text:Ejecutar MP2 y guardar resultados` | QPushButton | Ejecutar MP2 y guardar resultados |  | sí |
| `text:Gradients (planned)` | QToolButton | Gradients (planned) | The gradient interface belongs to OPT; its dedicat | no |
| `text:Graphical RT` | QCheckBox | Graphical RT |  | sí |
| `text:Graphical TD-DFT` | QCheckBox | Graphical TD-DFT |  | no |
| `text:Guardar resultados` | QPushButton | Guardar resultados |  | sí |
| `text:MP2 NO` | QToolButton | MP2 NO |  | sí |
| `text:Setup` | QToolButton | Setup |  | sí |
| `text:Start` | QToolButton | Start | TD-DFT linear-response propagation is not implemen | no |
| `text:Step` | QToolButton | Step | TD-DFT linear-response propagation is not implemen | no |
| `text:Stop` | QToolButton | Stop |  | sí |
| `text:Update molecular view` | QCheckBox | Update molecular view |  | sí |

### G1ppPanel

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `G1ppEnable` | QToolButton | G1PP OFF |  | sí |
| `G1ppGo` | QPushButton | Go |  | sí |
| `G1ppSave` | QPushButton | Save results | Copies the .txt and .csv files of the last finishe | no |
| `G1ppStop` | QPushButton | Stop | Cancels between stages and between active-space si | no |
| `G1pp_ACTIVE_ELECTRON_ORBITALS` | QLineEdit | AUTO | Active electronic orbitals of the multicomponent C | sí |
| `G1pp_ACTIVE_SPACE_SCAN` | QCheckBox |  | Repeat the calculation with up to 3 fewer proton o | sí |
| `G1pp_CI_LEVEL` | QComboBox | PROTON_CI / MC_CASCI / MC_CASSCF | PROTON_CI: one electronic determinant; MC_CASCI: f | sí |
| `G1pp_EIGENSOLVER` | QComboBox | FULL / DAVIDSON / LANCZOS | Diagonalizer of the CI sectors. | sí |
| `G1pp_ETA_SCAN` | QCheckBox |  | Check at ETA/4, ETA and 4*ETA that the broadened l | sí |
| `G1pp_ETA` | QLineEdit | 0.02 | Broadening of the plotted spectrum; must not move  | sí |
| `G1pp_FOCK_MAX_DETERMINANTS` | QLineEdit | 20000 | Sectors with more determinants are listed in propa | sí |
| `G1pp_INITIAL_PARTICLES` | QLineEdit | UNSET | N_p of the initial states (number of quantum proto | sí |
| `G1pp_INITIAL_STATE_SOURCE` | QComboBox | MULTIPLET / CHECKPOINT / STATE_FILE | Origin of the initial N_p states.
only MULTIPLET i | sí |
| `G1pp_METHOD` | QComboBox | EXACT_LEHMANN_ACTIVE_SPACE / PROPAGATOR_PP2 | Propagator engine; exact Lehmann in an active spac | sí |
| `G1pp_MOLECULE` | QLineEdit | MOL | Label used to build state identifiers, e.g. H2O_S0 | sí |
| `G1pp_NROOTS_FINAL` | QLineEdit | 32 | Roots of each N_p+-1 sector. [roots] | sí |
| `G1pp_NROOTS_INITIAL` | QLineEdit | 8 | Roots of the N_p sector. [roots] | sí |
| `G1pp_OMEGA_MAX` | QLineEdit | 2e+01 | Upper limit of the plotted frequency grid. [eV]
OM | sí |
| `G1pp_OMEGA_MIN` | QLineEdit | -2e+01 | Lower limit of the plotted frequency grid. [eV]
OM | sí |
| `G1pp_OMEGA_POINTS` | QLineEdit | 4001 | Points of the frequency grid. [points]
>= 2 | sí |
| `G1pp_ORBITAL_POLICY` | QComboBox | COMMON / BIORTHOGONAL | COMMON orbitals for N_p and N_p+-1, or explicit bi | sí |
| `G1pp_ORBITAL_SOURCE` | QComboBox | CHECKPOINT / SCF | Origin of the common orbital space. | sí |
| `G1pp_OUTPUT_UNITS` | QLineEdit | EV KCAL_MOL HARTREE | Units of reported energies.
EV KCAL_MOL HARTREE | sí |
| `G1pp_POLE_SOLVER` | QComboBox | DIRECT / DYSON_ROOT | DIRECT reads poles from sector energies; DYSON_ROO | sí |
| `G1pp_PRINT_POLE_TABLE` | QCheckBox |  | Print the pole table. | sí |
| `G1pp_PRINT_ROUTE_TABLE` | QCheckBox |  | Print initial states and raw routes. | sí |
| `G1pp_PRINT_SPECTRA` | QCheckBox |  | Print spectra. | sí |
| `G1pp_PRINT_SPIN_ANALYSIS` | QCheckBox |  | Print CSF/S^2 analysis of every sector. | sí |
| `G1pp_REFERENCE_METHOD` | QComboBox | HF / ADFT | Mean-field reference providing the common orbital  | sí |
| `G1pp_ROOT_ENERGY_WINDOW` | QLineEdit | 2 | Energy window above the lowest root kept per secto | sí |
| `G1pp_SELF_ENERGY_CHANNELS` | QLineEdit | PP PE | Second-order self-energy channels.
PP PE | sí |
| `G1pp_SPECIES` | QComboBox | PROTON | Particle created or annihilated by the propagator. | sí |
| `G1pp_SPIN_ADAPTATION` | QComboBox | CSF / S2_DIAGONALIZE / NONE | Spin adaptation of the CI spaces; NONE cannot prod | sí |
| `G1pp_STORE_CI_VECTORS` | QCheckBox |  | Store CI vectors. | sí |
| `G1pp_STORE_DYSON_ORBITALS` | QCheckBox |  | Store protonic Dyson orbitals. | sí |
| `G1pp_STORE_SELF_ENERGY` | QCheckBox |  | Store Sigma(w). | sí |
| `G1pp_STORE_TRANSITION_DENSITY` | QCheckBox |  | Store transition densities. | sí |
| `SectionToggle` | QToolButton | Convergence |  | sí |
| `SectionToggle` | QToolButton | Fock space |  | sí |
| `SectionToggle` | QToolButton | Output |  | sí |
| `SectionToggle` | QToolButton | Theory |  | sí |

### G1ppFock

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `FockAddition` | QToolButton | Addition |  | sí |
| `FockBoth` | QToolButton | Both |  | sí |
| `FockClear` | QPushButton | Clear | Switches every route off. | sí |
| `FockOrbitals` | QSpinBox |  | Active proton orbitals (ACTIVE_PROTON_ORBITALS): t | sí |
| `FockRemoval` | QToolButton | Removal |  | sí |

### RadialTab

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `RadialLog` | QCheckBox | log ρ̄ |  | sí |
| `RadialUnit` | QComboBox | bohr / Å | Unit of what is drawn. The table batch writes stay | sí |
| `StateBadge` | QPushButton |  |  | sí |

### CertificationDialog

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `Crit_AUX_BASIS` | QComboBox | GENERATED | Generated from the orbital basis; no named AUXIS e | sí |
| `Crit_AUX_METRIC_THRESHOLD` | QLineEdit | 1e-08 | Auxiliary-metric linear-dependence cut.
AUX_METRIC | sí |
| `Crit_CERTIFY_SOLVER` | QCheckBox |  | Cross-checks the solver with a second one.
CERTIFY | sí |
| `Crit_G_THRESHOLD` | QLineEdit | 1e-12 | Eigenvalue cut of the pseudo-inverse.
G_THRESHOLD: | sí |
| `Crit_IDEMPOTENCY_TOLERANCE` | QLineEdit | 1e-05 | Largest /PSP − P/ element.
IDEMPOTENCY_TOLERANCE:  | sí |
| `Crit_MATRIX_DIAGNOSTICS` | QComboBox | FINAL / CYCLE | FINAL reports orthonormality, idempotency and symm | sí |
| `Crit_ORTHONORMALITY_TOLERANCE` | QLineEdit | 1e-07 | Largest /CᵀSC − 1/ element.
ORTHONORMALITY_TOLERAN | sí |
| `Crit_PARTICLE_TOLERANCE` | QLineEdit | 1e-06 | Largest particle-number error of the density.
PART | sí |
| `Crit_SCF_STREAK` | QLineEdit | 2 | Consecutive passing cycles needed.
SCF_STREAK: 2 | sí |
| `Crit_SOLVER` | QComboBox | AUTO / CHOLESKY / EVD / SVD | Inversion of the auxiliary metric.
SOLVER: AUTO | sí |
| `Crit_SPIN_CONTAMINATION_TOLERANCE` | QLineEdit | 0.05 | Largest ⟨S²⟩ deviation from S(S+1).
SPIN_CONTAMINA | sí |
| `Crit_SYMMETRY_TOLERANCE` | QLineEdit | 1e-09 | Largest asymmetry of the density and Fock matrices | sí |
| `Restore_AUX_BASIS` | QToolButton | ↺ | Restore the default | no |
| `Restore_AUX_METRIC_THRESHOLD` | QToolButton | ↺ | Restore the default | no |
| `Restore_CERTIFY_SOLVER` | QToolButton | ↺ | Restore the default | no |
| `Restore_G_THRESHOLD` | QToolButton | ↺ | Restore the default | no |
| `Restore_IDEMPOTENCY_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_MATRIX_DIAGNOSTICS` | QToolButton | ↺ | Restore the default | no |
| `Restore_ORTHONORMALITY_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_PARTICLE_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_SCF_STREAK` | QToolButton | ↺ | Restore the default | no |
| `Restore_SOLVER` | QToolButton | ↺ | Restore the default | no |
| `Restore_SPIN_CONTAMINATION_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_SYMMETRY_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `text:Close` | QPushButton | Close |  | sí |

### ConvergenceDialog

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `Crit_DAMPING` | QCheckBox |  | Mixes the new Fock matrix with the old one.
DAMPIN | sí |
| `Crit_DENSITY_TOLERANCE` | QLineEdit | 0.1 | RMS change of the density matrix, worst species an | sí |
| `Crit_DIIS_SIZE` | QLineEdit | 8 | Stored vectors.
DIIS_SIZE: 8 | sí |
| `Crit_DIIS_START` | QLineEdit | 3 | First cycle that uses DIIS.
DIIS_START: 3 | sí |
| `Crit_DIIS` | QCheckBox |  | Pulay extrapolation.
DIIS: ON | sí |
| `Crit_FIT_TOLERANCE` | QLineEdit | 1e-05 | RMS of the auxiliary fit (ADFT methods only).
FIT_ | sí |
| `Crit_MAX_CYCLES` | QLineEdit | 500 | Cycles before the SCF gives up.
MAX_CYCLES: 500 | sí |
| `Crit_MINMAX_TOLERANCE` | QLineEdit | 1e-06 | Min–Max gap (ADFT methods only).
MINMAX_TOLERANCE: | sí |
| `Crit_MIXING` | QLineEdit | 0.3 | Damping fraction in [0,1].
MIXING: 0.3 | sí |
| `Crit_MU_TOLERANCE` | QLineEdit | 1e-10 | Accuracy of the chemical potential solved at fixed | sí |
| `Crit_PARALLEL_INTEGRALS` | QCheckBox |  | Threaded integral evaluation.
PARALLEL_INTEGRALS:  | sí |
| `Crit_RESIDUAL_TOLERANCE` | QLineEdit | 1e-05 | RMS of the Fock–density commutator; the same limit | sí |
| `Crit_SCREENING_TOLERANCE` | QLineEdit | 1e-12 | Integrals below it are skipped.
SCREENING_TOLERANC | sí |
| `Crit_SCREENING` | QCheckBox |  | Skips negligible integrals.
SCREENING: ON | sí |
| `Crit_TOLERANCE` | QLineEdit | 1e-06 | Energy change from the previous cycle (Eh); with M | sí |
| `Restore_DAMPING` | QToolButton | ↺ | Restore the default | no |
| `Restore_DENSITY_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_DIIS_SIZE` | QToolButton | ↺ | Restore the default | no |
| `Restore_DIIS_START` | QToolButton | ↺ | Restore the default | no |
| `Restore_DIIS` | QToolButton | ↺ | Restore the default | no |
| `Restore_FIT_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_MAX_CYCLES` | QToolButton | ↺ | Restore the default | no |
| `Restore_MINMAX_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_MIXING` | QToolButton | ↺ | Restore the default | no |
| `Restore_MU_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_PARALLEL_INTEGRALS` | QToolButton | ↺ | Restore the default | no |
| `Restore_RESIDUAL_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_SCREENING_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `Restore_SCREENING` | QToolButton | ↺ | Restore the default | no |
| `Restore_TOLERANCE` | QToolButton | ↺ | Restore the default | no |
| `text:Close` | QPushButton | Close |  | sí |

### SpeciesTabs

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `(sin selector)` | QComboBox | Core / Hydrogen |  | sí |
| `(sin selector)` | QComboBox | Core |  | sí |
| `(sin selector)` | QComboBox | Core |  | sí |
| `(sin selector)` | QComboBox | Core |  | sí |
| `(sin selector)` | QComboBox | Hartree product / Slater determinant (local centers) |  | sí |
| `(sin selector)` | QComboBox | NONE / DZVP / DZV / STO-3G / 4-31G / 6-311G |  | sí |
| `(sin selector)` | QComboBox | NONE / ET-STANDARD / ET-DIFFUSE / ET-10S9P8D7F3G |  | sí |
| `(sin selector)` | QComboBox | NONE / PROTON-DZVP / H+DZSPDN / CC-PVDZ / CC-PVTZ / CC-PVQZ |  | sí |
| `(sin selector)` | QComboBox | PB4-D / PB4-F1 / PB4-F2 / PB5-D / PB5-F / PB5-G |  | sí |
| `(sin selector)` | QLineEdit | NONE |  | sí |
| `(sin selector)` | QLineEdit | NONE |  | sí |
| `(sin selector)` | QLineEdit | NONE |  | sí |
| `Alpha_ELECTRON` | QDoubleSpinBox |  |  | sí |
| `Alpha_HYDROGEN` | QDoubleSpinBox |  |  | no |
| `Alpha_POSITRON` | QDoubleSpinBox |  |  | sí |
| `Alpha_PROTON` | QDoubleSpinBox |  |  | sí |
| `Beta_ELECTRON` | QDoubleSpinBox |  |  | sí |
| `Beta_HYDROGEN` | QDoubleSpinBox |  |  | no |
| `Beta_POSITRON` | QDoubleSpinBox |  |  | sí |
| `Beta_PROTON` | QDoubleSpinBox |  |  | sí |
| `Multiplet_ELECTRON` | QComboBox | 1 singlet | 2S+1 at fixed N = Nα+Nβ (Ms = S) | sí |
| `Multiplet_HYDROGEN` | QComboBox | 1 singlet | 2S+1 at fixed N = Nα+Nβ (Ms = S) | no |
| `Multiplet_POSITRON` | QComboBox | 1 singlet | 2S+1 at fixed N = Nα+Nβ (Ms = S) | sí |
| `Multiplet_PROTON` | QComboBox | 1 singlet | 2S+1 at fixed N = Nα+Nβ (Ms = S) | sí |
| `text:Clear selection` | QPushButton | Clear selection |  | sí |
| `text:Count` | QToolButton | Count |  | sí |
| `text:Select all H as quantum` | QPushButton | Select all H as quantum |  | sí |

### SpeciesTabBar

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `ScrollLeftButton` | QToolButton |  |  | no |
| `ScrollRightButton` | QToolButton |  |  | sí |

### PeriodicBox

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `(sin selector)` | QComboBox | Markers: none / Classical (geometry) / Electronic basis / PR |  | sí |
| `(sin selector)` | QLineEdit |  |  | sí |
| `text:Ac` | QToolButton | Ac | Actinium — Z=89 · Actinide | sí |
| `text:Ag` | QToolButton | Ag | Silver — Z=47 · Transition | sí |
| `text:Al` | QToolButton | Al | Aluminium — Z=13 · Post-transition | sí |
| `text:Am` | QToolButton | Am | Americium — Z=95 · Actinide | sí |
| `text:Ar` | QToolButton | Ar | Argon — Z=18 · Noble gas | sí |
| `text:As` | QToolButton | As | Arsenic — Z=33 · Metalloid | sí |
| `text:At` | QToolButton | At | Astatine — Z=85 · Halogen | sí |
| `text:Au` | QToolButton | Au | Gold — Z=79 · Transition | sí |
| `text:B` | QToolButton | B | Boron — Z=5 · Metalloid | sí |
| `text:Ba` | QToolButton | Ba | Barium — Z=56 · Alkaline earth | sí |
| `text:Be` | QToolButton | Be | Beryllium — Z=4 · Alkaline earth | sí |
| `text:Bh` | QToolButton | Bh | Bohrium — Z=107 · Transition
Not supported by AGAV | sí |
| `text:Bi` | QToolButton | Bi | Bismuth — Z=83 · Post-transition | sí |
| `text:Bk` | QToolButton | Bk | Berkelium — Z=97 · Actinide | sí |
| `text:Br` | QToolButton | Br | Bromine — Z=35 · Halogen | sí |
| `text:C` | QToolButton | C | Carbon — Z=6 · Nonmetal | sí |
| `text:Ca` | QToolButton | Ca | Calcium — Z=20 · Alkaline earth | sí |
| `text:Cd` | QToolButton | Cd | Cadmium — Z=48 · Transition | sí |
| `text:Ce` | QToolButton | Ce | Cerium — Z=58 · Lanthanide | sí |
| `text:Cf` | QToolButton | Cf | Californium — Z=98 · Actinide | sí |
| `text:Cl` | QToolButton | Cl | Chlorine — Z=17 · Halogen | sí |
| `text:Cm` | QToolButton | Cm | Curium — Z=96 · Actinide | sí |
| `text:Cn` | QToolButton | Cn | Copernicium — Z=112 · Transition
Not supported by  | sí |
| `text:Co` | QToolButton | Co | Cobalt — Z=27 · Transition | sí |
| `text:Cr` | QToolButton | Cr | Chromium — Z=24 · Transition | sí |
| `text:Cs` | QToolButton | Cs | Cesium — Z=55 · Alkali | sí |
| `text:Cu` | QToolButton | Cu | Copper — Z=29 · Transition | sí |
| `text:Db` | QToolButton | Db | Dubnium — Z=105 · Transition
Not supported by AGAV | sí |
| `text:Ds` | QToolButton | Ds | Darmstadtium — Z=110 · Transition
Not supported by | sí |
| `text:Dy` | QToolButton | Dy | Dysprosium — Z=66 · Lanthanide | sí |
| `text:Er` | QToolButton | Er | Erbium — Z=68 · Lanthanide | sí |
| `text:Es` | QToolButton | Es | Einsteinium — Z=99 · Actinide | sí |
| `text:Eu` | QToolButton | Eu | Europium — Z=63 · Lanthanide | sí |
| `text:F` | QToolButton | F | Fluorine — Z=9 · Halogen | sí |
| `text:Fe` | QToolButton | Fe | Iron — Z=26 · Transition | sí |
| `text:Fl` | QToolButton | Fl | Flerovium — Z=114 · Post-transition
Not supported  | sí |
| `text:Fm` | QToolButton | Fm | Fermium — Z=100 · Actinide | sí |
| `text:Fr` | QToolButton | Fr | Francium — Z=87 · Alkali | sí |
| `text:Ga` | QToolButton | Ga | Gallium — Z=31 · Post-transition | sí |
| `text:Gd` | QToolButton | Gd | Gadolinium — Z=64 · Lanthanide | sí |
| `text:Ge` | QToolButton | Ge | Germanium — Z=32 · Metalloid | sí |
| `text:H` | QToolButton | H | Hydrogen — Z=1 · Nonmetal | sí |
| `text:He` | QToolButton | He | Helium — Z=2 · Noble gas | sí |
| `text:Hf` | QToolButton | Hf | Hafnium — Z=72 · Transition | sí |
| `text:Hg` | QToolButton | Hg | Mercury — Z=80 · Transition | sí |
| `text:Ho` | QToolButton | Ho | Holmium — Z=67 · Lanthanide | sí |
| `text:Hs` | QToolButton | Hs | Hassium — Z=108 · Transition
Not supported by AGAV | sí |
| `text:I` | QToolButton | I | Iodine — Z=53 · Halogen | sí |
| `text:In` | QToolButton | In | Indium — Z=49 · Post-transition | sí |
| `text:Ir` | QToolButton | Ir | Iridium — Z=77 · Transition | sí |
| `text:K` | QToolButton | K | Potassium — Z=19 · Alkali | sí |
| `text:Kr` | QToolButton | Kr | Krypton — Z=36 · Noble gas | sí |
| `text:La` | QToolButton | La | Lanthanum — Z=57 · Lanthanide | sí |
| `text:Li` | QToolButton | Li | Lithium — Z=3 · Alkali | sí |
| `text:Lr` | QToolButton | Lr | Lawrencium — Z=103 · Actinide | sí |
| `text:Lu` | QToolButton | Lu | Lutetium — Z=71 · Lanthanide | sí |
| `text:Lv` | QToolButton | Lv | Livermorium — Z=116 · Post-transition
Not supporte | sí |
| `text:Mc` | QToolButton | Mc | Moscovium — Z=115 · Post-transition
Not supported  | sí |
| `text:Md` | QToolButton | Md | Mendelevium — Z=101 · Actinide | sí |
| `text:Mg` | QToolButton | Mg | Magnesium — Z=12 · Alkaline earth | sí |
| `text:Mn` | QToolButton | Mn | Manganese — Z=25 · Transition | sí |
| `text:Mo` | QToolButton | Mo | Molybdenum — Z=42 · Transition | sí |
| `text:Mt` | QToolButton | Mt | Meitnerium — Z=109 · Transition
Not supported by A | sí |
| `text:N` | QToolButton | N | Nitrogen — Z=7 · Nonmetal | sí |
| `text:Na` | QToolButton | Na | Sodium — Z=11 · Alkali | sí |
| `text:Nb` | QToolButton | Nb | Niobium — Z=41 · Transition | sí |
| `text:Nd` | QToolButton | Nd | Neodymium — Z=60 · Lanthanide | sí |
| `text:Ne` | QToolButton | Ne | Neon — Z=10 · Noble gas | sí |
| `text:Nh` | QToolButton | Nh | Nihonium — Z=113 · Post-transition
Not supported b | sí |
| `text:Ni` | QToolButton | Ni | Nickel — Z=28 · Transition | sí |
| `text:No` | QToolButton | No | Nobelium — Z=102 · Actinide | sí |
| `text:Np` | QToolButton | Np | Neptunium — Z=93 · Actinide | sí |
| `text:O` | QToolButton | O | Oxygen — Z=8 · Nonmetal | sí |
| `text:Og` | QToolButton | Og | Oganesson — Z=118 · Noble gas
Not supported by AGA | sí |
| `text:Os` | QToolButton | Os | Osmium — Z=76 · Transition | sí |
| `text:P` | QToolButton | P | Phosphorus — Z=15 · Nonmetal | sí |
| `text:Pa` | QToolButton | Pa | Protactinium — Z=91 · Actinide | sí |
| `text:Pb` | QToolButton | Pb | Lead — Z=82 · Post-transition | sí |
| `text:Pd` | QToolButton | Pd | Palladium — Z=46 · Transition | sí |
| `text:Pm` | QToolButton | Pm | Promethium — Z=61 · Lanthanide | sí |
| `text:Po` | QToolButton | Po | Polonium — Z=84 · Post-transition | sí |
| `text:Pr` | QToolButton | Pr | Praseodymium — Z=59 · Lanthanide | sí |
| `text:Pt` | QToolButton | Pt | Platinum — Z=78 · Transition | sí |
| `text:Pu` | QToolButton | Pu | Plutonium — Z=94 · Actinide | sí |
| `text:Ra` | QToolButton | Ra | Radium — Z=88 · Alkaline earth | sí |
| `text:Rb` | QToolButton | Rb | Rubidium — Z=37 · Alkali | sí |
| `text:Re` | QToolButton | Re | Rhenium — Z=75 · Transition | sí |
| `text:Rf` | QToolButton | Rf | Rutherfordium — Z=104 · Transition
Not supported b | sí |
| `text:Rg` | QToolButton | Rg | Roentgenium — Z=111 · Transition
Not supported by  | sí |
| `text:Rh` | QToolButton | Rh | Rhodium — Z=45 · Transition | sí |
| `text:Rn` | QToolButton | Rn | Radon — Z=86 · Noble gas | sí |
| `text:Ru` | QToolButton | Ru | Ruthenium — Z=44 · Transition | sí |
| `text:S` | QToolButton | S | Sulfur — Z=16 · Nonmetal | sí |
| `text:Sb` | QToolButton | Sb | Antimony — Z=51 · Metalloid | sí |
| `text:Sc` | QToolButton | Sc | Scandium — Z=21 · Transition | sí |
| `text:Se` | QToolButton | Se | Selenium — Z=34 · Nonmetal | sí |
| `text:Sg` | QToolButton | Sg | Seaborgium — Z=106 · Transition
Not supported by A | sí |
| `text:Si` | QToolButton | Si | Silicon — Z=14 · Metalloid | sí |
| `text:Sm` | QToolButton | Sm | Samarium — Z=62 · Lanthanide | sí |
| `text:Sn` | QToolButton | Sn | Tin — Z=50 · Post-transition | sí |
| `text:Sr` | QToolButton | Sr | Strontium — Z=38 · Alkaline earth | sí |
| `text:Ta` | QToolButton | Ta | Tantalum — Z=73 · Transition | sí |
| `text:Tb` | QToolButton | Tb | Terbium — Z=65 · Lanthanide | sí |
| `text:Tc` | QToolButton | Tc | Technetium — Z=43 · Transition | sí |
| `text:Te` | QToolButton | Te | Tellurium — Z=52 · Metalloid | sí |
| `text:Th` | QToolButton | Th | Thorium — Z=90 · Actinide | sí |
| `text:Ti` | QToolButton | Ti | Titanium — Z=22 · Transition | sí |
| `text:Tl` | QToolButton | Tl | Thallium — Z=81 · Post-transition | sí |
| `text:Tm` | QToolButton | Tm | Thulium — Z=69 · Lanthanide | sí |
| `text:Ts` | QToolButton | Ts | Tennessine — Z=117 · Halogen
Not supported by AGAV | sí |
| `text:U` | QToolButton | U | Uranium — Z=92 · Actinide | sí |
| `text:V` | QToolButton | V | Vanadium — Z=23 · Transition | sí |
| `text:W` | QToolButton | W | Tungsten — Z=74 · Transition | sí |
| `text:Xe` | QToolButton | Xe | Xenon — Z=54 · Noble gas | sí |
| `text:Y` | QToolButton | Y | Yttrium — Z=39 · Transition | sí |
| `text:Yb` | QToolButton | Yb | Ytterbium — Z=70 · Lanthanide | sí |
| `text:Zn` | QToolButton | Zn | Zinc — Z=30 · Transition | sí |
| `text:Zr` | QToolButton | Zr | Zirconium — Z=40 · Transition | sí |

### InputBuilder

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `SectionToggle` | QToolButton | GEOMETRY |  | sí |
| `SectionToggle` | QToolButton | MÉTODO |  | sí |
| `SectionToggle` | QToolButton | PARTÍCULAS · BASES |  | sí |
| `SectionToggle` | QToolButton | SALIDA |  | sí |

### DockScroll

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `BoxFrameAtom1` | QComboBox |  |  | sí |
| `BoxFrameAtom2` | QComboBox |  |  | sí |
| `BoxFrameAtom3` | QComboBox |  |  | sí |
| `BoxFrame` | QComboBox | Laboratory axes / Three atoms | Three atoms: the box turns so that its axes 1 and  | sí |
| `BoxMargin` | QDoubleSpinBox |  | Molecule + margin: the box holds the atoms and thi | sí |
| `ImageLegend` | QCheckBox | Leyenda | Fases e isovalor de la superficie y escala de colo | no |
| `ImageSave` | QPushButton | Guardar imagen… |  | sí |
| `ImageScale` | QComboBox | ×1 / ×2 / ×4 | Resolución de la imagen: ×1 = los píxeles del viso | sí |
| `LightReset` | QPushButton | Reset |  | sí |
| `PlaneAxis` | QComboBox | XY / XZ / YZ | The plane of Coloured Plane and Contours, normal t | sí |
| `PlanePosition` | QDoubleSpinBox |  | From the origin of the frame along the normal; it  | sí |
| `PlotBuild` | QPushButton | Add layer | Draws the chosen field. It takes the place of the  | sí |
| `PlotChannel` | QComboBox |  | For densities: Total, Alpha, Beta or Spin differen | sí |
| `PlotCustomHigh` | QToolButton |  | Colour of the upper end of the custom palette | no |
| `PlotCustomLow` | QToolButton |  | Colour of the lower end of the custom palette | no |
| `PlotEndpoint` | QComboBox | Final / Initial / Final − initial | Final − initial is drawn with Add layer: red posit | sí |
| `PlotKeep` | QCheckBox | keep the others | Add without replacing the layer of that particle. | sí |
| `PlotLine` | QSpinBox |  | Line width of meshes, contours and curves. | sí |
| `PlotMax` | QDoubleSpinBox |  | Upper scalar value used by contours and the colour | no |
| `PlotMesh` | QDoubleSpinBox |  | Spacing of the field grid, in bohr. | sí |
| `PlotMinMax` | QPushButton | min–max | MIN and MAX from the smallest and largest values. | no |
| `PlotMin` | QDoubleSpinBox |  | Lower scalar value used by contours and the colour | no |
| `PlotOrbitalList` | QComboBox |  | Number, HOMO/LUMO, energy in hartree and occupatio | sí |
| `PlotOrbital` | QSpinBox |  |  | sí |
| `PlotPairReference` | QSpinBox |  |  | sí |
| `PlotPalette` | QComboBox | Thermal / Blue / Red / Green / Viridis / Magma | Colores del mapa. Se aplica a la próxima capa y a  | no |
| `PlotParticle` | QComboBox |  |  | sí |
| `PlotPercentiles` | QPushButton | 2–98 % | MIN and MAX from the 2nd and 98th percentiles of t | no |
| `PlotPoint` | QSpinBox |  | Point size of the Points style. | sí |
| `PlotReference` | QComboBox |  | Fixes r1 at the selected atom for a conditional pa | sí |
| `PlotScale` | QComboBox | Linear / Symmetric signed / Signed log | Colour normalization only; it never changes the ca | no |
| `PlotStep` | QDoubleSpinBox |  | Spacing between contour levels; it must be positiv | no |
| `PlotStyle` | QComboBox | Solid / Points / Translucent / Mesh |  | sí |
| `PlotType` | QComboBox | Isosurface / Contours / Coloured Iso-Density / Coloured Plan |  | sí |
| `SectionHead` | QToolButton | Appearance |  | sí |
| `SectionHead` | QToolButton | Box |  | sí |
| `SectionHead` | QToolButton | How do they move? | Nothing here can be computed yet: no system is loa | no |
| `SectionHead` | QToolButton | How do they respond to a perturbation? | Nothing here can be computed yet: no system is loa | no |
| `SectionHead` | QToolButton | Image |  | sí |
| `SectionHead` | QToolButton | Plane |  | sí |
| `SectionHead` | QToolButton | What potential do they feel? | Nothing here can be computed yet: no system is loa | no |
| `SectionHead` | QToolButton | What shape is each orbital? | Nothing here can be computed yet: no system is loa | no |
| `SectionHead` | QToolButton | Where are the particles? | Nothing here can be computed yet: no system is loa | no |
| `SectionHead` | QToolButton | Where does it react? | Nothing here can be computed yet: no system is loa | sí |
| `ShapeAutoView` | QPushButton | Auto view | One ± isovalue: 85 percent of the weight of both p | sí |
| `ViewColoured` | QPushButton | Colour on density | The selected field supplies colour; PARTICLE DENSI | sí |
| `ViewContours` | QPushButton | Contours | A colour or line map on a plane. | sí |
| `ViewPlane` | QPushButton | Coloured plane | A colour or line map on a plane. | sí |
| `ViewSurface` | QPushButton | Surface | A surface: the shape of the field. | sí |
| `WhiteBackground` | QCheckBox | Fondo blanco | Muestra el espacio detrás de la molécula en blanco | sí |
| `text:Light` | QGroupBox | Light |  | sí |

### LayerList

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `LayerClear` | QPushButton | Clear all | Remove every layer; the sampled fields stay cached | no |

### IsoColumnElectron

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `PlotIsoPositive` | QDoubleSpinBox |  |  | sí |

### IsoColumnHydrogen

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `PlotIsoHydrogen` | QDoubleSpinBox |  |  | no |

### IsoColumnPositron

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `PlotIsoPositron` | QDoubleSpinBox |  |  | no |

### IsoColumnProton

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `PlotIsoProton` | QDoubleSpinBox |  |  | no |

### TelemetryTabs

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `RTObservable` | QComboBox | Induced dipole X / Induced dipole Y / Induced dipole Z / Tot |  | sí |
| `Recompute` | QPushButton | Recompute |  | sí |
| `ScrollLeftButton` | QToolButton |  |  | no |
| `ScrollRightButton` | QToolButton |  |  | sí |

### (sin nombre)

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `ScrollLeftButton` | QToolButton |  |  | sí |
| `ScrollRightButton` | QToolButton |  |  | no |
| `WinClose` | QToolButton | ✕ | Cerrar | sí |
| `WinMax` | QToolButton | □ | Maximizar | sí |
| `WinMin` | QToolButton | – | Minimizar | sí |
| `text:Fit workspace` | QToolButton | Fit workspace | Fit workspace | sí |
| `text:TELEMETRY` | QToolButton | TELEMETRY | TELEMETRY | sí |

### HeaderStrip

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `ThemeSwitch` | QToolButton | ◐ | Dark (navy) / light (peach) theme | sí |

### RailLeft

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `text:INPUT BUILDER` | QToolButton | INPUT BUILDER | INPUT BUILDER | sí |

### RailRight

| selector | clase | texto / opciones | tooltip | habilitado |
|---|---|---|---|---|
| `text:RENDERING` | QToolButton | RENDERING | RENDERING | sí |
