#!/usr/bin/env python3
"""Recorrido GUI: la camara tras 'Agregar capa'.
Espera: la superficie recien agregada cabe en el visor (ningun pixel de la superficie toca el borde de la imagen del visor)."""
from recorrido_lib import *
steps=[{'do':'shot','target':'class:Viewer','file':'{W}/empty.png'}]   # fondo del visor sin capas
for f in ('PARTICLE DENSITY','KINETIC ENERGY DENSITY'):
    steps+=[{'do':'select','item':f},{'do':'click','target':'PlotBuild','ms':2000},{'do':'shot','target':'class:Viewer','file':'{W}/'+f.replace(' ','_')+'.png'},{'do':'click','target':'LayerClear'}]
r=Run('hf',steps)
assert not r.failed(),r.failed()
def edge(px,W,H): return [p for i in range(W) for p in (px[0][i],px[H-1][i])]+[p for j in range(H) for p in (px[j][0],px[j][W-1])]
W,H,px=png(r.w/'empty.png');e=edge(px,W,H);bg=max(set(e),key=e.count)   # color de fondo del visor: el mas comun del borde
for f in ('PARTICLE DENSITY','KINETIC ENERGY DENSITY'):
    W,H,px=png(r.w/(f.replace(' ','_')+'.png'))
    hit=sum(1 for p in edge(px,W,H) if max(abs(a-b) for a,b in zip(p,bg))>20)
    assert hit==0,f'{f}: se esperaba la superficie completa dentro del visor; {hit} pixeles del borde son superficie ({W}x{H})'
print('view fit: PASS')
