#!/usr/bin/env python3
"""ADPT tras un segundo SCF: antes reusaba matrices del anterior y la GUI se cerraba."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from recorrido_lib import Run,SYSTEMS
SYSTEMS['dftu']=SYSTEMS['dft'].replace('REFERENCE R','REFERENCE U')

calc=[{'do':'tab','text':'ADPT'},{'do':'click','target':'ConceptualCompute'},{'do':'waitfor','target':'ConceptualStatus','contains':'Energías en eV','timeout':180000},{'do':'wait','ms':1000}]
steps=[{'do':'resize','w':1366,'h':768}]+calc+[{'do':'tab','text':'SCF'},{'do':'click','target':'ScfSetup','ms':2000},
       {'do':'click','target':'ScfGo'},{'do':'waitfor','target':'SCFStatus','contains':'SCF converged','timeout':120000}]+calc+[
       {'do':'set','target':'AdptOrbital','value':'5'},{'do':'click','target':'AdptOrbitalGo'},{'do':'waitfor','target':'AdptOrbitalResult','contains':'ADPT =','timeout':180000},{'do':'dump','file':'{W}/end.json'}]
w=6000
while True:
    r=Run('dftu',steps,timeout=420,boot_wait=w)
    if any('ConceptualCompute FAIL' in l for l in r.failed()) and w<48000: w*=2; continue
    break
assert not r.timeout,'la GUI no terminó'
assert not r.failed(),r.failed()
text=next(o['text'] for o in r.dump('end') if o['name']=='AdptOrbitalResult')
assert 'ADPT =' in text,text
print('ADPT recalculado tras un segundo SCF, sin cierre:',text,': PASS')
