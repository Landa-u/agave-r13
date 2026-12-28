#!/usr/bin/env python3
"""Campos en la GUI tras un SCF real (worker, Qt offscreen): Final - initial, rango del mapa, camara de Agregar capa y texto de la caja.
Hook AGAVE_SELFTEST_CAMPOS de main.cpp; el .inp es el atomo de oxigeno de test_gui_fields."""
import entorno   # config propia
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
if not GUI.exists(): print('SKIP: binary not built:',GUI); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
INP='''GEOMETRY XYZ oxygen.xyz
BASIS ELECTRON MINIMAL-MC-MP2
SCF Hartree-Fock
TOLERANCE 1e-8
RESIDUAL_TOLERANCE 1e-5
DENSITY_TOLERANCE 1e-4
DIIS ON
DAMPING ON
MIXING 0.15
MAX_CYCLES 120
QUANTUM_HYDROGENS NONE
GAS ELECTRON ALPHA 4
GAS ELECTRON BETA 4
REFERENCE R
MP2 OFF
OUTPUT result
END
'''
def run(locale,lang='en'):
    w=Path(tempfile.mkdtemp(prefix='agave-gui-campos-'))
    for f in ('BASIS','oxygen.xyz'): shutil.copy(MC/f,w/f)
    (w/'job.inp').write_text(INP)
    e=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_LANG=lang,AGAVE_BASIS=str(w/'BASIS'),LC_ALL=locale,QT_QPA_PLATFORM='offscreen',
           AGAVE_SELFTEST_OPEN=str(w/'job.inp'),AGAVE_SELFTEST_CAMPOS=str(w/'campos'))
    r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=600)
    shutil.rmtree(w,ignore_errors=True)
    assert r.returncode==0,r.stderr[-800:]
    return {l.split()[1]:l.split()[2:] for l in r.stderr.splitlines() if l.startswith('CAMPOS ')},[l for l in r.stderr.splitlines() if l.startswith('CAMPOS box')]

C,box=run('C.UTF-8')
assert C['converged']==['1'],C
assert int(C['initial'][0])>0,('el estado inicial se guarda antes del SCF',C['initial'])
f,i=float(C['endpoints'][1]),float(C['endpoints'][3])
assert abs(f-i)>1e-3*abs(f),('inicial y final tienen la misma densidad maxima',f,i)
assert C['difference'][0]=='1' and C['difference'][1].startswith('DIFFERENCE|'),C['difference']
print('Final - initial: el inicial es el de antes del SCF y la diferencia da una capa:',f'final {f:.4g} initial {i:.4g}','PASS',flush=True)

num=lambda k:(float(C[k][1]),float(C[k][3]))
rng=lambda k:(float(C['range-'+k][0]),float(C['range-'+k][1]))
assert num('before')==(-1.0,1.0),C['before']
for k in ('contours','other-built'):
    (lo,hi),(flo,fhi)=num(k),rng(k)
    assert flo-1e-9<=lo<hi<fhi,(k,'el rango del mapa son percentiles 2-98 del corte',(lo,hi),(flo,fhi))
assert rng('contours')!=rng('other-built') and num('contours')!=num('other-built')
assert num('touched')==(-0.5,2.5),('un rango escrito por el usuario se respeta',C['touched'])
print('Rango del mapa: percentiles 2-98 del campo (no -1..1), cambia con el campo y respeta lo que el usuario escribe: PASS',flush=True)

assert C['clipped']==['0'],('la primera capa se sale de la vista: la camara no la abarca',C['clipped'])
assert C['camera'][0]=='1' and C['camera'][2]=='2',('la segunda capa mueve la camara',C['camera'])
print('Agregar capa: la primera capa entra en la vista y las siguientes no mueven la camara: PASS',flush=True)

assert box[0].endswith('8.0 × 8.0 × 8.0 bohr · 27 × 27 × 27 = 19683 points'),box
if subprocess.run('locale -a | grep -qi "^es_ES.utf-\\?8$"',shell=True).returncode==0:
    _,boxes=run('es_ES.UTF-8','en')
    assert boxes[0].endswith('8.0 × 8.0 × 8.0 bohr · 27 × 27 × 27 = 19683 points'),('AGAVE_LANG=en: punto decimal aunque el locale sea es_ES',boxes)
    _,boxes=run('es_ES.UTF-8','es')
    assert boxes[0].endswith('8.0 × 8.0 × 8.0 bohr · 27 × 27 × 27 = 19683 points'),('AGAVE_LANG=es: punto decimal tambien',boxes)
    print('Caja: punto decimal y sin separador de miles en en y es, con es_ES: PASS')
else: print('Caja: SKIP es_ES no instalado; C: PASS')
