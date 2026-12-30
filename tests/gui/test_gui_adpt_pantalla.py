#!/usr/bin/env python3
"""ADPT a 1366x768 con resultados reales: SCF + 'Calcular descriptores' con ΔSCF, orbital y polarizabilidad desde la GUI (driver, Qt offscreen).
Con los tres resultados cargados (columnas ADPT, ΔSCF, Koopmans con números largos, tablas de átomos y especies) la pestaña ADPT no debe
mostrar ninguna barra horizontal ni cortar un número con puntos suspensivos; las ecuaciones deben caber en el ancho del dock.
BLANCO_TABLE=1 imprime anchos; AGAVE_GUI=<binario> cambia el binario."""
import json,os,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from recorrido_lib import Run,SYSTEMS
SYSTEMS['dftu']=SYSTEMS['dft'].replace('REFERENCE R','REFERENCE U')   # ΔSCF necesita capa abierta (N−1 y N+1 no caben en un R)

steps=[{'do':'resize','w':1366,'h':768},{'do':'click','target':'text:Fit workspace','ms':500},{'do':'tab','text':'ADPT'},
       {'do':'set','target':'ConceptualDelta','value':'true'},{'do':'click','target':'ConceptualCompute','ms':0},{'do':'dump','file':'{W}/corre.json'},{'do':'waitfor','target':'ConceptualStatus','contains':'Energías en eV','timeout':180000},{'do':'wait','ms':1000},
       {'do':'set','target':'AdptOrbital','value':'5'},{'do':'click','target':'AdptOrbitalGo'},{'do':'waitfor','target':'AdptOrbitalResult','contains':'ADPT =','timeout':180000},{'do':'click','target':'AdptPolarGo'},{'do':'waitfor','target':'AdptAlphaResult','contains':'Tr(α)','timeout':180000},
       {'do':'dump','file':'{W}/conceptual.json'},{'do':'shot','file':'{W}/conceptual.png','target':'class:WinADPT'},
       {'do':'tab','text':'Energía de enlace de orbital'},{'do':'wait','ms':300},{'do':'dump','file':'{W}/orbital.json'},{'do':'shot','file':'{W}/orbital.png','target':'class:WinADPT'},
       {'do':'tab','text':'Polarizabilidad'},{'do':'wait','ms':300},{'do':'dump','file':'{W}/polar.json'},{'do':'shot','file':'{W}/polar.png','target':'class:WinADPT'},
       {'do':'tab','text':'DFT conceptual'},
       # Detener: descarta el resultado y libera la ventana
       {'do':'click','target':'ConceptualCompute','ms':0},{'do':'click','target':'AdptStop','ms':0},{'do':'waitfor','target':'ConceptualStatus','contains':'Detenido','timeout':180000},{'do':'dump','file':'{W}/detenido.json'}]
w=6000
while True:
    r=Run('dftu',steps,timeout=420,boot_wait=w)
    if any('ConceptualCompute FAIL' in l for l in r.failed()) and w<48000: w*=2; continue   # el SCF del arranque no terminó
    break
assert not r.timeout,'la GUI no terminó'
assert not r.failed(),r.failed()
for name,on in (('ConceptualCompute',False),('AdptStop',True),('ScfGo',False)): assert r.widget(name,'corre')['enabled']==on,(name,r.widget(name,'corre'))
assert r.widget('ConceptualCompute','detenido')['enabled'] and r.widget('ScfGo','detenido')['enabled'],'sigue bloqueado'
bad=[]
for name in ('conceptual','orbital','polar'):
    ui=r.dump(name)
    win=[o for o in ui if 'WinADPT' in o['path']]
    for o in win:
        if 'qt_scrollarea_hcontainer' in o['path'] and o['shown']: bad.append('%s: barra horizontal en %s'%(name,o['path'].split('WinADPT')[1][:90]))
    for o in win:   # ningún widget del panel pasa de su ventana a la derecha
        x,y,w,h=o['rect']
        if o['shown'] and x+w>1366+1: bad.append('%s: %s %s sale de la ventana (x+w=%d)'%(name,o['class'],o['name'],x+w))
    if name=='conceptual':
        for o in ui:
            if o['name'] in ('ConceptualTree','ConceptualAtoms','ConceptualSpecies'):
                assert o['shown'],o['name']+' no se ve'
                if o['clipped']: bad.append('%s: textos cortados por el ancho: %s'%(o['name'],o['clipped'][:6]))
                if o['rect'][0]+o['rect'][2]>1366: bad.append('%s sale de la ventana'%o['name'])
                if os.environ.get('BLANCO_TABLE'): print(o['name'],o['rect'])
if os.environ.get('BLANCO_TABLE'): print(r.w)
assert not bad,'\n'.join(bad)
print('ADPT 1366x768 con resultados (ΔSCF, orbital, polarizabilidad): sin barra horizontal en DFT conceptual, orbital ni polarizabilidad: PASS',flush=True)
