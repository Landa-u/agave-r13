#!/usr/bin/env python3
"""ENERGY vs COORDINATE en un scan: ejes rellenados solos, un punto por punto del barrido; otro scan sin Setup no mezcla."""
import sys; sys.path.insert(0,__file__.rsplit("/",1)[0])
import recorrido_lib as L
L.SYSTEMS['scan']=L.SYSTEMS['hf'].replace('END\n','SCAN_DISTANCE 1 2 0.90 1.05 3\nSCAN_DISTANCE 1 3 0.90 1.00 2\nOPT_MAX_FORCE 0.5\nOPT_RMS_FORCE 0.5\nOPT_MAX_DISPLACEMENT 2\nOPT_RMS_DISPLACEMENT 2\nEND\n')
def go(n): return [{'do':'click','target':'OptStart'},{'do':'waitfor','target':'OptStatus','contains':'completed','timeout':300000},{'do':'wait','ms':500},
                   {'do':'dump','file':'{W}/%s.json'%n},{'do':'shot','target':'OptCoordPlot','file':'{W}/%s.png'%n}]
one=lambda t:dict(do='click',target='OptScan',modal='accept',modal_set=t)
import shutil,tempfile
from pathlib import Path
d=Path(tempfile.mkdtemp(prefix='agave-scan1-'))   # segundo input: un eje, otros atomos
for f in ('BASIS','water.xyz'): shutil.copy(L.MC/f,d/f)
(d/'one.inp').write_text(L.SYSTEMS['scan'].replace('SCAN_DISTANCE 1 2 0.90 1.05 3\nSCAN_DISTANCE 1 3 0.90 1.00 2\n','SCAN_DISTANCE 2 3 1.40 1.60 4\n'))
boot=[{'do':'open','file':str(d/'one.inp')},{'do':'click','target':'text:Setup'},{'do':'click','target':'text:Go'},{'do':'waitfor','target':'SCFStatus','contains':'SCF converged','timeout':180000},{'do':'wait','ms':1000}]
r=L.Run('scan',[*go('two'),{'do':'set','target':'OptCoordY','value':''},{'do':'shot','target':'OptCoordPlot','file':'{W}/cut.png'},*boot,*go('one')],timeout=900)
assert not r.failed(),r.failed()
def text(n,name): return r.widget(name,n)['text']
assert (text('two','OptCoordX'),text('two','OptCoordY'))==('1 2','1 3')
def cells(path):   # cuadros del mapa: manchas de color saturado
    w,h,px=L.png(path)
    on={(x,y) for y in range(h) for x in range(w) if max(px[y][x])-min(px[y][x])>150}
    n=0
    while on:
        todo=[on.pop()]; size=1
        while todo:
            x,y=todo.pop()
            for q in ((x+1,y),(x-1,y),(x,y+1),(x,y-1)):
                if q in on: on.remove(q); todo.append(q); size+=1
        n+=size>60
    return n
assert cells(r.w/'two.png')==6,cells(r.w/'two.png')
assert (text('one','OptCoordX'),text('one','OptCoordY'))==('2 3',''),(text('one','OptCoordX'),text('one','OptCoordY'))
print('scan plot, two axes, six points:',r.w,'PASS')
