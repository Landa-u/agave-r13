#!/usr/bin/env python3
"""Recorrido GUI: los controles de Rendering se pueden manejar por objectName (FEATURE_MAP.md: 'Sin objectName ni texto no hay selector').
Espera: ningun QSpinBox, QDoubleSpinBox, QComboBox ni QListWidget de WinPlot sin objectName (MAX y STEP del mapa, Line, Point,
el combo Final/Initial y las cinco listas de campos hoy son '(sin selector)'; MIN, ISO+, ISO- y Mesh si tienen nombre).
Hoy: no tienen. Causa: src/WinPlot.cpp (constructor, ~83-330; NewList en 407)."""
from recorrido_lib import *
r=Run('hf',[{'do':'dump','file':'{W}/ui.json'}],boot=False)
bad=[(o['class'],o['text'] or ','.join(o.get('items',[])[:2])) for o in r.dump() if 'WinPlot' in o['path'] and o['class'] in ('QSpinBox','QDoubleSpinBox','QComboBox','QListWidget') and not o['name']]
assert not bad,f'controles de WinPlot sin objectName ({len(bad)}): {bad}'
print('objectnames: PASS')
