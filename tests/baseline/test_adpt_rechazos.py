#!/usr/bin/env python3
"""HYDROGEN: lo que no es fiable se rechaza con motivo (ADPT con Mermin, SLATER_LOCAL en ADFT, ocupacion de prueba
invalida) y ADPT dice que H responde cuando hay varios."""
import csv,os,shutil,subprocess,sys;sys.path.insert(0,os.path.dirname(__file__))
from pathlib import Path
import adpt_util as u
w=Path(u.tmp('agave-rechazos-'))
HF=u.diatomic('H','F',0.917);H2=u.diatomic('H','H',0.74)
AD='ADPT ON\nADPT_SPECIES HYDROGEN\nADPT_ORBITALS HOMO\nADPT_POLARIZABILITY ON\n'
def run(tag,geom,n,quantum,extra='',occ=None,method='Dirac-VWN',stale=False):
    d=w/tag;d.mkdir();(d/'g.xyz').write_text(geom);shutil.copy(u.LIB,d/'BASIS')
    if stale:
        for f in ('','_alpha','_fukui'): (d/f'res_adpt{f}.csv').write_text('viejo')
    aux='' if method=='Hartree-Fock' else 'AUX_BASIS GENERATED\nGRID 75x302\n'
    (d/'job.inp').write_text(f'GEOMETRY XYZ g.xyz\nBASIS ELECTRON DZVP\nBASIS HYDROGEN PB4-D\nQUANTUM_HYDROGENS {quantum}\n{aux}GAS ELECTRON ALPHA {n}\nGAS ELECTRON BETA {n}\nSCF {method}\nREFERENCE U\nTOLERANCE 2e-7\nRESIDUAL_TOLERANCE 1e-7\nMAX_CYCLES 100\n{extra}OUTPUT res\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_BASIS=str(d/'BASIS'),AGAVE_LANG='en',AGAVE_NUCLEAR_BASIS=str(u.ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
    env.pop('AGAVE_HYDROGEN_OCC',None)
    if occ: env['AGAVE_HYDROGEN_OCC']=occ
    r=subprocess.run([str(u.EXE),'job.inp'],cwd=d,env=env,text=True,capture_output=True,timeout=900)
    s=d/'res_summary.txt'
    return r.stdout+r.stderr,s.read_text() if s.exists() else '',d
o,s,d=run('mermin',H2,1,'NONE','MERMIN ON\nADPT ON\nADPT_SPECIES ELECTRON\nADPT_ORBITALS HOMO\nADPT_POLARIZABILITY ON\n',stale=True)
assert 'ADPT ERROR: linear response needs integer occupations' in o and 'ADPT POSTPROCESS: FAILED' in o,o[-900:]
assert not list(d.glob('res_adpt*')) and 'polarizability (a.u.)' not in o
print('ADPT con Mermin: rechazado, sin csv',flush=True)
for tag,q,extra,occ in (('frac_h','1',AD,'0.5'),('frac_e','NONE',AD.replace('HYDROGEN','ELECTRON')+'GAS ELECTRON ALPHA 0.5\nGAS ELECTRON BETA 0.5\n',None)):
    o,s,d=run(tag,H2,1,q,extra,occ=occ,stale=True)
    assert 'Certified final matrices: YES' in s and 'a species has a fractional one' in o and 'ADPT POSTPROCESS: FAILED' in o,(tag,o[-900:])
    assert not list(d.glob('res_adpt*')),tag
o,s,d=run('sin_scf',H2,1,'NONE',AD.replace('HYDROGEN','ELECTRON')+'MAX_CYCLES 2\n',stale=True)
assert 'ADPT NOT STARTED' in o and not list(d.glob('res_adpt*')),o[-900:]
o,s,d=run('rango',H2,1,'NONE',AD.replace('HYDROGEN','ELECTRON').replace('HOMO','9999'))
assert 'out of range' in o and 'ADPT POSTPROCESS: FAILED' in o,o[-900:]
print('ADPT con ocupacion fraccionaria, scf sin converger u orbital inexistente: falla y no deja csv viejos',flush=True)
o,s,_=run('slater',HF,5,'1','HYDROGEN_WAVEFUNCTION SLATER_LOCAL\nGAS HYDROGEN ALPHA 1\nGAS HYDROGEN BETA 0\n')
assert 'SLATER_LOCAL is available with Hartree-Fock only' in o and 'CERTIFIED' not in s,o[-900:]
for q in ('1.5','-0.1','nan','x','0.5x'):
    o,s,_=run('occ'+q,H2,1,'1',occ=q,method='Hartree-Fock')
    assert 'AGAVE_HYDROGEN_OCC must be a number from 0 to 1' in o and 'CERTIFIED' not in s,(q,o[-900:])
o,s,_=run('occ',H2,1,'1',occ='0.5',method='Hartree-Fock')
assert 'WARNING: AGAVE_HYDROGEN_OCC=0.5' in o and 'WARNING: AGAVE_HYDROGEN_OCC=0.5' in s,s[:900]
print('SLATER_LOCAL en ADFT y ocupaciones invalidas: rechazados; ocupacion 0.5: avisada',flush=True)
o,s,d=run('dos',H2,1,'1 2',AD)
t=list(csv.DictReader(open(d/'res_adpt.csv')))
assert 'Certified final matrices: YES' in s and 'only atom 1 (the first) is perturbed' in o,o[-900:]
assert [(x['atom'],x['fukui_atom'],x['response']) for x in t]==[('1',k,'OK') for k in '012'],t
print('H2 con dos H: responde el atomo 1; csv con centros');shutil.rmtree(w);print('test_adpt_rechazos: PASS')
