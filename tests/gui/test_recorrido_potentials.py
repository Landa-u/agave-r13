#!/usr/bin/env python3
"""Recorrido GUI: EXTERNAL POTENTIAL y COULOMB POTENTIAL con los valores por defecto.
Espera: 'Agregar capa' sobre cada campo, con los ISO que trae la ventana, deja al menos una capa visible.
Hoy: ISO+/ISO- = 0.02 y el campo vale [-59,-0.5] (externo) o [0.5,18] (Coulomb): 'NO ISOSURFACE', cero capas, solo un aviso en la barra.
Causa probable: valores ISO fijos que no siguen al campo (src/WinPlot.cpp BuildPlot, 858; src/Plotter.cpp:335)."""
from recorrido_lib import *
steps=[]
for i,f in enumerate(('EXTERNAL POTENTIAL','COULOMB POTENTIAL')):
    steps+=[{'do':'select','item':f},{'do':'click','target':'PlotBuild','ms':2000},{'do':'dump','file':'{W}/ui%d.json'%i},{'do':'click','target':'LayerClear'}]
r=Run('dft',steps)
assert not r.failed(),r.failed()
for i,f in enumerate(('EXTERNAL POTENTIAL','COULOMB POTENTIAL')):
    n=r.layers('ui%d'%i)
    assert n>=1,f'{f}: con los ISO por defecto se esperaba una capa, hay {n}; '+'; '.join(l for l in r.lines if l.startswith('NO ISOSURFACE'))[:300]
print('potentials: PASS')
