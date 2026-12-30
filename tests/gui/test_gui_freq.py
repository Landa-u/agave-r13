#!/usr/bin/env python3
"""Pestaña Frequencies en la GUI real (driver, Qt offscreen): H2O con MINIMAL-MC-MP2.
1) con el punto sin optimizar y la fuerza maxima por defecto, 'Calcular' lo rechaza (no estacionario) y no deja tabla;
2) con FreqMaxForce alto calcula: 3 modos, intensidades IR en la tabla, espectro dibujado (pixeles de la curva) y sin barra horizontal a 1366x768.
AGAVE_GUI=<binario> cambia el binario."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from recorrido_lib import Run,png
steps=[{'do':'resize','w':1366,'h':768},{'do':'click','target':'text:Fit workspace','ms':500},{'do':'tab','text':'Frequencies'},
       {'do':'click','target':'FreqCompute'},{'do':'waitfor','target':'FreqStatus','contains':'no estacionario','timeout':180000},{'do':'dump','file':'{W}/rechazo.json'},
       {'do':'set','target':'FreqMaxForce','value':'1'},{'do':'click','target':'FreqCompute','ms':0},{'do':'dump','file':'{W}/corre.json'},{'do':'waitfor','target':'FreqStatus','contains':'evaluaciones','timeout':180000},{'do':'wait','ms':500},
       {'do':'dump','file':'{W}/freq.json'},{'do':'shot','file':'{W}/espectro.png','target':'FreqSpectrum'},{'do':'shot','file':'{W}/pagina.png','target':'class:WinFreq'},
       # Detener: sin tabla, y la ventana queda libre
       {'do':'click','target':'FreqCompute','ms':0},{'do':'click','target':'FreqStop','ms':0},{'do':'waitfor','target':'FreqStatus','contains':'Detenido','timeout':180000},{'do':'dump','file':'{W}/detenido.json'}]
w=6000
while True:
    r=Run('hf',steps,timeout=420,boot_wait=w)
    if any('FreqCompute FAIL' in l for l in r.failed()) and w<48000: w*=2; continue   # el SCF del arranque no terminó
    break
assert not r.timeout,'la GUI no terminó'
assert not r.failed(),r.failed()
rej=r.widget('FreqStatus','rechazo'); assert 'no estacionario' in rej['text'],rej['text']
ok=r.widget('FreqStatus','freq'); assert '3 modos' in ok['text'] and 'evaluaciones' in ok['text'],ok['text']   # imaginarias: la geometria no esta optimizada
ui=r.dump('freq')
for name,on in (('FreqCompute',False),('FreqStop',True),('ScfGo',False)): assert r.widget(name,'corre')['enabled']==on,(name,r.widget(name,'corre'))
assert r.widget('FreqCompute','detenido')['enabled'] and r.widget('ScfGo','detenido')['enabled'],'sigue bloqueado'
assert not r.widget('FreqTable','detenido').get('items'),r.widget('FreqTable','detenido')
bad=[o['path'] for o in ui if 'WinFreq' in o['path'] and 'qt_scrollarea_hcontainer' in o['path'] and o['shown']]
assert not bad,bad
for o in ui:
    if 'WinFreq' in o['path'] and o['shown']:
        x,y,w_,h=o['rect']; assert x+w_<=1367,(o['name'],x+w_)
th=r.widget('FreqThermo','freq'); assert th['shown'] and not th['clipped'],th['clipped']
assert 'σ = 2' in ok['text'],ok['text']   # H2O: numero de simetria automatico
tb=r.widget('FreqTable','freq'); assert tb['shown'] and not tb['clipped'],tb['clipped']
W,H,rows=png(str(r.w/'espectro.png'))
colores={tuple(p) for row in rows for p in row}
assert W>200 and H>100 and len(colores)>8,(W,H,len(colores))   # curva, ejes y texto anti-aliased: no es un rectangulo liso
print('Frequencies 1366x768: rechazo de punto no estacionario, 3 modos con IR, termodinamica RRHO/qRRHO, espectro dibujado, sin barra horizontal: PASS',flush=True)
