#!/usr/bin/env python3
"""G2 Builder palette contract (source level)."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
geo = (ROOT / "src" / "WinGeo.cpp").read_text(encoding="utf-8")
obs = (ROOT / "src" / "Observatory.cpp").read_text(encoding="utf-8")

assert "periodPosition" not in geo, "old fixed table still used"
assert "for(int z=1;z<=PERIODIC_Z_MAX;z++)" in geo and "PeriodicCell(z,col,row)" in geo
assert "setColumnStretch(c,1)" in geo and "setSpacing(PERIODIC_SPACING)" in geo
assert "setFixedSize(23,26)" not in geo, "cells must fit the dock width"
# Z>103: drawn as unsupported, card + focus allowed, never inserted.
palette = geo[geo.index("void WinGeo::RefreshPalette()"):geo.index("void WinGeo::MovePaletteFocus")]
assert "supported(iz<=MAXATNUM)" in geo and "setEnabled(false)" not in palette
assert 'if(z>MAXATNUM){agv->Report("Not supported by AGAVE (Z>103)")' in geo
# HYDROGEN marker follows QUANTUM_HYDROGENS (Hartree product has zero occupations).
assert "SelectedQuantumHydrogens(agv->sys->QuantumHydrogensMode(),nh)" in geo
assert "QVBoxLayout *below" in geo, "legend/card side by side widen the dock"
for mode in ("Markers: none", "Classical (geometry)", "Electronic basis", "PROTON", "HYDROGEN"):
    assert f'tr("{mode}")' in geo, f"missing marker mode: {mode}"
# Electronic-basis marker uses the engine's library path and Set::ReadFile rule.
assert "AgaveBasisLibraryPath()" in geo and 'line.find(string("-")+ELEMENT_NAME[z])==1' in geo
for token in ("Search Z, symbol or name", "ShowElementCard(z)", "PERIODIC_FAMILY_NAME[f]",
              "Qt::Key_Left", "Qt::Key_Return", "setFocusPolicy(Qt::StrongFocus)",
              "isChecked()", "underMouse()", "hasFocus()"):
    assert token in geo, f"missing palette token: {token}"
# Element click still only sets the draw element; no viewer selection reset.
click = geo[geo.index("connect(button,&QToolButton::clicked"):geo.index("int col=0,row=0;PeriodicCell")]
assert "ClearSelection" not in click and "default_element=z" in click
assert "a->wingeo->RefreshMarkers()" in obs
print("Builder palette G2 contract: PASS")
