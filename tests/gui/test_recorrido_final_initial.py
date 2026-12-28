#!/usr/bin/env python3
"""Recorrido GUI: 'Final - initial' tras un SCF corrido desde la GUI (PENDIENTES: 'usa el estado convergido como inicial').
Espera: el boton o bien esta deshabilitado, o dibuja una diferencia (capa), o explica sin bloquear; nunca un dialogo modal
'This checkpoint has no initial field state' despues de un SCF vivo.
Hoy: el SCF de la GUI no guarda estado inicial (solo SCF::SaveResults lo captura, y entonces ya converge: inicial = final), el boton sigue habilitado
y abre un QMessageBox modal que, sin watcher, detiene el guion (timeout).
Causa probable: src/WinPlot.cpp (Final - initial, ~1575-1600) + src/SCF.cpp:1706 (CaptureInitial al guardar) + src/Checkpoint.cpp:201."""
from recorrido_lib import *
r=Run('hf',[{'do':'select','item':'PARTICLE DENSITY'},{'do':'set','target':'PlotEndpoint','value':'Final − initial'},{'do':'click','target':'PlotBuild','ms':3000,'modal_timeout':3000},{'do':'dump','file':'{W}/ui.json'}],timeout=120)
assert not r.timeout and not r.blocked(),'el boton Final - initial dejo la GUI bloqueada en un dialogo modal: '+str(r.blocked()[:1])
disabled=any('Final' in l and 'button disabled' in l for l in r.failed())
assert disabled or r.layers()>=1,f'tras un SCF vivo se esperaba deshabilitado o una capa; capas={r.layers()}; '+str(r.failed()[:2])
print('final-initial: PASS')
