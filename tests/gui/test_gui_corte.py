#!/usr/bin/env python3
"""Corte 2D, rango por percentiles, grupos forma/color, motivos y leyenda del visor, por el driver (Qt offscreen) tras un SCF real."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
sys.dont_write_bytecode=True
from recorrido_lib import Run
def dump(n): return {'do':'dump','file':'{W}/%s.json'%n}
def click(t,ms=500): return {'do':'click','target':t,'ms':ms}
def put(t,v): return {'do':'set','target':t,'value':v}
steps=[{'do':'select','item':'PARTICLE DENSITY'},put('PlotType','Coloured Plane'),click('PlotBuild',3000),
       {'do':'hover','target':'CutCanvas','x':0.4,'y':0.4},dump('plane'),
       click('PlotMinMax'),dump('minmax'),click('CutRange'),click('CutPlane1',1500),dump('xz'),
       click('CutClose'),dump('closed'),click('LayerClear'),
       put('PlotType','Isosurface'),put('PlotIsoPositive','0.05'),dump('linked'),
       {'do':'select','item':'ORBITAL WAVEFUNCTION'},click('PlotBuild',3000),dump('iso')]
r=Run('dft',steps)
assert not r.timeout and not r.failed(),r.failed()
def shown(n,name): return [w for w in r.dump(n) if w['name']==name and w['shown']]
def get(n,name,k='value'): return r.widget(name,n)[k]
title=get('plane','CutTitle','text')
assert shown('plane','CutPanel') and 'XY' in title and 'Coloured' not in title,title
assert get('plane','CutCursor','text').startswith('x ') and 'bohr⁻³' in get('plane','CutCursor','text'),get('plane','CutCursor','text')
lo,hi,top=get('plane','PlotMin'),get('plane','PlotMax'),get('minmax','PlotMax')
assert 0<=lo<hi<0.5*top,(lo,hi,top)
print(f'corte visible con lectura; rango 2-98 {lo:.3g}..{hi:.3g} frente a max {top:.3g}: PASS')
assert 'XZ' in get('xz','CutTitle','text'),get('xz','CutTitle','text')
assert not shown('closed','CutPanel'),'el corte no se cierra'
print('botones de plano y cierre del corte: PASS')
assert get('linked','PlotIsoPositive')==0.05 and not r.dump('linked').count(None) and not [w for w in r.dump('linked') if w['name'] in ('PlotIsoNegative','PlotIsoLink')]
assert '(bohr⁻³)' in ''.join(w.get('text','') for w in r.dump('linked'))
assert 'RESPONSE DENSITY' in get('iso','FieldReasons','text'),get('iso','FieldReasons','text')
assert not shown('iso','CutPanel') and not get('iso','PlotMin','enabled')
print('un solo ISO ±, unidad, motivos y MIN/MAX atenuados en isosuperficie: PASS')
