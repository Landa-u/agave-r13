#!/usr/bin/env python3
"""G1 Observatory layout contract (source level) + offscreen launch smoke."""

import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
obs = (ROOT / "src" / "Observatory.cpp").read_text(encoding="utf-8")
qm = (ROOT / "src" / "WinQM.cpp").read_text(encoding="utf-8")
plot = (ROOT / "src" / "WinPlot.cpp").read_text(encoding="utf-8")
crit = (ROOT / "src" / "GuiCriteria.cpp").read_text(encoding="utf-8")

# No CALCULATOR dock; its content lives in the Input Builder accordion.
assert "DockCalculator" not in obs and '"CALCULATOR"' not in obs
sections = ["GEOMETRY", "PARTÍCULAS · BASES", "MÉTODO", "SALIDA"]
pos = [obs.index(f'tr("{s}")') for s in sections]
assert pos == sorted(pos), "accordion sections out of order"
for host in ("PBCBox()", "SpeciesTabs()", "CalculationTabs()"):
    assert f"qm->{host}" in obs, f"WinQM content not re-hosted: {host}"
# Every WinQM page is in the re-hosted CalculationTabs (none dropped).
for page in ("SCF", "OPT", "Properties", "RT-ADFT", "TD-DFT"):   # Angular vive en Properties
    assert f'QString("{page}") )' in qm, f"WinQM page missing: {page}"
# Pages pruned on purpose (record in PODA.md, tag pre-poda).
for page in ("KKR", "SSQ", "RSGF", "LFT", "RMN", "XPS", "IR"):
    assert f'QString("{page}") )' not in qm, f"pruned page is back: {page}"

# SCF graphs only in Telemetry; run lock must not disable Stop/Pause.
assert "ShowGraphs" not in (ROOT / "src" / "WinSCF.cpp").read_text(encoding="utf-8")
# ... and every SCF criterion has its row, with the value/tolerance chart (no option lost).
for metric in ('"ΔΦ / Eh"', '"Residual"', '"Block residual"', '"ΔP guard"', '"ADFT fit"'):
    assert metric in obs, f"Telemetry lacks metric: {metric}"
assert '"ConvergenceChart"' in obs and 'relative(errors[1],tolR)' in obs, "convergence chart lost"
# The two ADFT metrics have their rows (dimmed without ADFT) and the bounds card (gate ADFT in Telemetry).
assert '"ADFT Min–Max"' in obs and "setEnabled(adft)" in obs and '"AdftBounds"' in obs and "adftCard->setVisible(adft)" in obs
assert "builder->setEnabled(!on)" not in obs and "builder->SetRunning(on)" in obs
# Lock follows every task (SCF, MP2, Angular) through WinQM::SetTaskMode.
assert "&WinQM::taskModeChanged" in obs and "emit taskModeChanged(running)" in qm

# Rails, persistence with new version, collapsible telemetry, fit workspace.
for token in ('"RailLeft"', '"RailRight"', "restoreState(", "saveState(",
              "layoutVersion=3", "addPermanentWidget(telemetryToggle)",
              'tr("Fit workspace")', "setMinimumHeight(96)"):
    assert token in obs, f"missing layout token: {token}"

# Channel: the three α/β buttons of the Observatory are gone (gate U3c-2); WinPlot's own PlotChannel
# lists only the channels a field has, is hidden when forced, and a recipe with a forced channel is not rebuilt.
assert '{"α",1},{"β",2},{"α+β",0}' not in obs and "SpinSelector()" not in obs, "spin buttons are back and can override a forced channel"
assert 'setObjectName("PlotChannel")' in plot
assert "fill(spinSelector,Channels(field,typea)" in plot and "ChangeSpin(spinSelector->currentText());\n  spinLabel->setVisible(spinSelector->count()>1)" in plot, \
    "channel is not taken from the list the field allows"
assert "spinSelector->setVisible(spinSelector->count()>1)" in plot, "a forced channel is still offered"
assert "return Recipe().key==l.key" in plot, "a forced channel or a clamped value would build another layer"
# Each species page has Nα Nβ Multiplet bound to its own boxes and a bounded list.
species = (ROOT / "src" / "WinSpecies.cpp").read_text(encoding="utf-8")
assert "k<64" in species and "alphaSpin->maximum()" in species and "MultipletName" in species, "unbounded multiplet list"
# A run locks geometry, species (WinQM) and the file actions as well as the pages, never Stop/Pause.
assert "tabSpecies->setEnabled(!running)" in qm and '"FileActions"' in obs and "for (QWidget *w:lockable) w->setEnabled(!on)" in obs
# Numeric fields keep the width of their content and do not stretch with the dock.
assert "setFixedWidth(fontMetrics().horizontalAdvance" in obs
assert "setMaximumWidth(90)" in crit and "low->addStretch(1)" in crit, "criteria fields stretch with the dock"
print("Observatory G1 layout contract: PASS")

# Launch smoke: the Observatory must install and keep running (no crash).
gui = ROOT / "src" / "build-gui" / "agave"
if gui.exists():
    with tempfile.TemporaryDirectory() as cfg:
        env = dict(os.environ, QT_QPA_PLATFORM="offscreen", XDG_CONFIG_HOME=cfg)
        try:
            p = subprocess.run([str(gui), "--observatory"], env=env, timeout=6,
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            sys.exit(f"Observatory exited early with code {p.returncode}")
        except subprocess.TimeoutExpired:
            print("Observatory offscreen launch smoke: PASS")
