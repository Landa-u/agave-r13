#!/usr/bin/env python3
"""Source-level GUI contract checks for the current development baseline."""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
regressions = []


def regress(ok: bool, msg: str):
    """A contract the current GUI breaks: recorded, the run goes on and ends in failure."""
    if not ok:
        regressions.append(msg)


def source(name: str) -> str:
    return (ROOT / "src" / name).read_text(encoding="utf-8")


win_scf = source("WinSCF.cpp")
win_scf_h = source("WinSCF.h")
win_prop = source("WinProp.cpp")
win_prop_h = source("WinProp.h")
win_plot = source("WinPlot.cpp")
plotter = source("Plotter.cpp")
surface = source("Surface.cpp")
win_geo = source("WinGeo.cpp")
criteria = source("GuiCriteria.cpp")
telemetry = source("Observatory.cpp")
win_geo_h = source("WinGeo.h")
viewer = source("Viewer.cpp")
win_qm = source("WinQM.cpp")
win_angular = source("WinAngular.cpp")
win_species = source("WinSpecies.cpp")
job = source("JobManager.cpp")
gradient = source("Gradient.cpp")

# MP2 is post-SCF and belongs to Properties, never to an SCF cycle or its UI.
for token in (
    "MP2 NO",
    "TODOS LOS ELECTRONES",
    "NÚCLEO CONGELADO",
    "MP2 post-SCF",
):
    assert token in win_prop, f"missing Properties MP2 token: {token}"

for slot in ("MP2Toggled", "ChangeMP2Core", "RunMP2"):
    assert slot in win_prop and slot in win_prop_h, f"missing Properties MP2 slot: {slot}"

# la referencia tiene un solo control (Theory) y los umbrales una sola pagina (Post-SCF)
assert "TheoryReference" in win_scf and "No restringida (U)" in win_scf and "Restringida (R)" in win_scf
assert "ChangeMP2Reference" not in win_prop and "OpenMP2Criteria" not in win_prop
for key in ("DENOMINATOR_ZERO", "DENOMINATOR_WARNING", "AMPLITUDE_WARNING", "AMPLITUDE_NONPERTURBATIVE", "AMPLITUDE_EXPORT",
            "SECTOR_SUM_TOLERANCE", "COUNTING_TOLERANCE", "SPIN_TOLERANCE", "MEMORY_MB"):
    assert f'"MP2_{key}"' in criteria, f"missing MP2 criterion: {key}"

assert "mppt->Run" not in win_scf, "MP2 must not execute or be presented by SCF"
assert "MP2Toggled" not in win_scf_h, "obsolete MP2 controls remain in WinSCF"
# the GUI cannot call a G1PP number a certified IP/EA spectrum; the status row says what it is
assert "sin polos IP/EA completos ni certificación espectral" in win_prop
assert "polo del propagador diagonal con autoenergía de segundo orden o superior" in win_prop
# frozen core = second item of the combo, chosen by index (text is translated)
core_items = re.search(r'mp2CoreBox->addItems\(\{tr\("([^"]+)"\),tr\("([^"]+)"\)\}\)', win_prop)
assert core_items and "CONGELADO" in core_items.group(2), "MP2 core combo not found"
assert "SetFrozenCore(mp2CoreBox->currentIndex()==1)" in win_prop, "frozen core must follow the combo index"
assert "QtConcurrent::run" in win_prop and "CancelMP2" in win_prop
assert "RequestCancel" in source("MPPT.cpp")

# Builder is the only geometry-editing surface and supports direct drawing + undo.
for token in (
    "Show / hide atoms and bonds",
    "SetMoleculeVisible",
    "Insert atom: periodic table",
    "Periodic table",
    "Undo geometry",
    "QKeySequence::Undo",
    "Export Bash input",
    "AGAVE_VERSION",
):
    assert token in win_geo, f"missing Builder token: {token}"
assert "Show only elements" not in win_geo
assert "ScrollBarAlwaysOn" in win_geo
assert "EditingEnabled" in win_geo_h
assert "qlineargradient" not in win_geo, "fixed interface colour: the theme sheet styles the periodic table"
assert 'setObjectName("PeriodicBox")' in win_geo
assert "if (molecule_visible)" in viewer
assert "agv->wingeo->EditingEnabled()" in viewer

# Plotter fields are contextual, carry a visible quantitative scale and retain
# a bounded cache / parallel field construction path.
for token in (
    "Auto view",
    "Final − initial",
    "UpdateFieldControls",
    "Reference:",
    '"PlotReference"',
    "PairField(field)",
    "pairReferenceLabel->setVisible(pair)",
    "Conditional two-particle probability",
    "Spatial kinetic-energy density",
    "for(const char *name:normnames)scaleC->addItem(tr(name))",
):
    assert token in win_plot, f"missing Plotter token: {token}"
assert '{"Linear","Symmetric signed","Signed log"}' in plotter, "colour-scale normalizations changed"
assert "ColourLegend" in plotter and "ColourLegend" in viewer
assert "entry_limit=12" in plotter and "byte_limit=size_t(256)*1024*1024" in plotter
assert "omp parallel" in surface, "surface fields are not using the parallel path"

# MÉTODO fija umbrales: las graficas y los valores por ciclo del SCF viven en Telemetry.
for token in ("Curve", "QListWidget", "UpdateMetricChoices"):
    assert token not in win_scf and token not in win_scf_h, f"per-cycle output left in the SCF page: {token}"
for token in ("ConvergenceChart", "PhiChart", '"RESIDUAL_TOLERANCE"', '"FIT_TOLERANCE"', '"MINMAX_TOLERANCE"'):
    assert token in telemetry, f"missing SCF metric in Telemetry: {token}"

# Angular is independent of SCF/OPT/Properties, computes real observables with an
# independent-grid control, runs in the background and does not claim unavailable science.
assert 'AddAngular( winangular )' in win_qm   # tercer bloque de Properties
for token in (
    "Angular kinetic energy",
    "Y_lm weight beyond lmax",
    "AngularRun",
    "Malla de control",
    "Malla de control: %1 de %2 términos pasan",
    "SCF convergido, no periódico, T = 0",
    "resto (l > lmax)",
):
    assert token in win_angular, f"missing Angular token: {token}"
for key in ("ANGULAR_LMAX", "ANGULAR_GRID_TOL", "ANGULAR_DEGENERACY_TOL"):
    assert f'"{key}"' in criteria and f'"{key}"' in win_angular, f"Angular must read {key} from MÉTODO"
assert "QtConcurrent::run" in win_angular and 'tr("Cancelar")' in win_angular
for claimed in ("Exact ⟨L⁴⟩", "proton–proton distance distribution", "libration", "Spin–orbit", "NOT_IMPLEMENTED"):
    assert claimed not in win_angular, f"Angular promises something the engine lacks: {claimed}"

# Bases can be typed and searched in the active BASIS library.
for token in ("setEditable(true)", "QCompleter", "availableBasisNames", "AGAVE_BASIS_FILE"):
    assert token in win_species, f"missing free basis search token: {token}"

# Batch remains post-SCF and numerical gradients have been removed entirely.
assert job.index("scf->SaveResults") < job.index("mppt->Run"), "batch MP2 must be post-SCF"
assert "RUN AS DIAGNOSTIC" not in win_scf and "CONTACT BOTH" not in win_scf
for forbidden in ("EvaluateNumerical", "EvaluateVerifiedNumerical", "EvaluateCheck"):
    assert forbidden not in gradient, f"obsolete numerical-gradient path remains: {forbidden}"
assert "only GRADIENT ANALYTICAL is supported" in job

print("Builder-only editing, direct drawing and undo contract: PASS")
print("Plotter contextual fields, legend and bounded parallel path: PASS")
print("SCF graph split, Properties MP2 and independent Angular tab: PASS")
print("Free basis search and analytical-gradient-only contract: PASS")
if regressions:
    print("\n".join("REGRESSION: " + r for r in regressions))
    sys.exit(1)
