#!/usr/bin/env python3
"""Recorrido GUI: colormap por defecto (PENDIENTES: 'Colormap -1..1 por defecto').
Espera: al elegir y construir un campo, MIN del mapa cae dentro del rango del campo (para PARTICLE DENSITY [0,max], MIN>=0;
para COULOMB POTENTIAL [0.5,..], MIN>=0.5), de modo que Coloured Plane, Contours y Coloured Iso-Density usen toda la paleta.
Hoy: MIN=-1 y MAX=1 fijos; la densidad (0..16) y el potencial Coulomb (0.5..19) quedan casi todos en un solo color (verde).
Causa probable: valores MIN/MAX/STEP globales, no por campo (src/WinPlot.cpp, rejilla 'Values'; Auto view los calcula solo a peticion, WinPlot.cpp:1642)."""
from recorrido_lib import *
steps=[{'do':'set','target':'PlotType','value':'Coloured plane'}]   # el rango del mapa solo aplica a los tipos con mapa (test_gui_layers: la isosuperficie conserva -1..1)
for i,f in enumerate(('PARTICLE DENSITY','COULOMB POTENTIAL')):
    steps+=[{'do':'select','item':f},{'do':'click','target':'PlotBuild','ms':2000},{'do':'dump','file':'{W}/ui%d.json'%i}]
r=Run('dft',steps)
assert not r.failed(),r.failed()
for i,(f,lo) in enumerate((('PARTICLE DENSITY',0.0),('COULOMB POTENTIAL',0.4))):
    v=r.widget('PlotMin','ui%d'%i)['value']
    assert v>=lo-1e-9,f'{f}: se esperaba MIN dentro del rango del campo (>= {lo}); PlotMin={v} (por defecto -1..1)'
print('colormap default: PASS')
