#!/usr/bin/env python3
"""Recorrido GUI: 'set' sobre un combo debe ser lo que hace el usuario (UKS, orbitales alfa y beta).
Espera: ORBITAL WAVEFUNCTION canal Alpha y luego Beta (orbital 5) dan orbitales distintos en una referencia U de capa abierta (5 alfa, 4 beta).
Hoy: el driver hace setCurrentIndex sin emitir activated(int)/activated(QString), que es lo unico que conecta WinPlot (PlotChannel, PlotParticle, PlotType...);
la capa se llama 'Beta' pero se calcula con alfa (mismos rangos), y PlotType queda en Isosurface aunque el combo diga Contours.
Causa: src/GuiDriver.cpp Set() (combo). Efecto de producto relacionado: la receta de la capa lee el texto del combo, no el estado (WinPlot::Recipe)."""
from recorrido_lib import *
st=[{'do':'select','item':'ORBITAL WAVEFUNCTION'}]
for ch in ('Alpha','Beta'):
    st+=[{'do':'set','target':'PlotChannel','value':ch},{'do':'set','target':'PlotOrbital','value':'5'},{'do':'click','target':'PlotBuild','ms':2000}]
r=Run('uhf',st)
assert not r.failed(),r.failed()
f=r.fields('ORBITAL WAVEFUNCTION')   # una linea por calculo: alfa y luego beta
rng=lambda x:'[%g, %g]'%x
assert len(f)>=2 and f[1]!=f[0],f'Beta 5 deberia diferir de Alpha 5 en UKS; alfa {rng(f[0]) if f else None}, beta {rng(f[1]) if len(f)>1 else "sin calculo nuevo (misma clave de cache: se uso alfa)"}'
print('set activated: PASS')
