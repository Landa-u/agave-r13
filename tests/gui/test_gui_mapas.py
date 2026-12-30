#!/usr/bin/env python3
"""Mapas de color: Coloured Plane nace translucido; MIN >= MAX toma el rango del campo; con un potencial (caja grande) los
nucleos del agua no bajan de 0.18 del lado menor del visor (con las esferas, 1/4); ΔSCF con REFERENCE R dice que referencia usar."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
sys.dont_write_bytecode=True
from recorrido_lib import Run
steps=[{'do':'select','item':'PARTICLE DENSITY'},{'do':'set','target':'PlotType','value':'Coloured Plane'},
       {'do':'click','target':'PlotBuild','ms':3000},{'do':'dump','file':'{W}/plane.json'},
       {'do':'set','target':'PlotMin','value':'5'},{'do':'set','target':'PlotMax','value':'1'},
       {'do':'click','target':'PlotBuild','ms':3000},{'do':'dump','file':'{W}/empty.json'},{'do':'click','target':'LayerClear'},
       {'do':'select','item':'EXTERNAL POTENTIAL'},{'do':'click','target':'PlotBuild','ms':3000},{'do':'dump','file':'{W}/pot.json'},
       {'do':'tab','text':'ADPT'},{'do':'set','target':'ConceptualDelta','value':'true'},
       {'do':'click','target':'ConceptualCompute'},{'do':'waitfor','target':'ConceptualStatus','contains':'Energías en eV','timeout':180000},{'do':'dump','file':'{W}/adpt.json'}]
r=Run('dft',steps,timeout=420)
assert not r.timeout and not r.failed(),r.failed()
o=r.widget('LayerOpacity','plane')['value'] if 'value' in r.widget('LayerOpacity','plane') else None
text=r.widget('LayerPercent','plane')['text']
assert text.startswith('42'),(o,text)
print('plano translucido (42 %): PASS')
lo,hi=r.widget('PlotMin','empty')['value'],r.widget('PlotMax','empty')['value']
assert hi>lo and abs(hi-r.widget('PlotMax','plane')['value'])<1e-6 and r.layers('empty')==1,(lo,hi)
print('MIN >= MAX usa el rango del campo: PASS')
v=[w for w in r.dump('pot') if w['class']=='Viewer'][0]
b=v['molecule'];frac=max(b[2]-b[0],b[3]-b[1])/min(v['rect'][2:])   # el encuadre escala por el lado menor
assert frac>=0.18,(frac,b,v['rect'])
print(f'nucleos con potencial: {frac:.2f} del lado menor: PASS')
assert 'REFERENCE U or ROKS' in r.widget('ConceptualStatus','adpt')['text'],r.widget('ConceptualStatus','adpt')['text']
print('ΔSCF con REFERENCE R lo explica: PASS')
