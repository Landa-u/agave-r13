#!/usr/bin/env python3
"""Fukui condensado (Mulliken) de H2O, base minima: suma 1 por especie y valores de regresion (Dirac-VWN, HOMO/LUMO)."""
import csv,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
w=Path(tempfile.mkdtemp(prefix='agave-fukui-'));DATA=ROOT/'tests/mp2/multicomponent/data'
shutil.copy(DATA/'BASIS',w/'BASIS');shutil.copy(DATA/'water.xyz',w/'water.xyz')
(w/'job.inp').write_text('GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nAUX_BASIS GENERATED\nGRID 75x302\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Dirac-VWN\nREFERENCE U\nTOLERANCE 1e-7\nMAX_CYCLES 150\nADPT ON\nADPT_SPECIES ELECTRON\nADPT_SPIN ALPHA\nADPT_ORBITALS HOMO,LUMO\nOUTPUT res\nEND\n')
r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=600)
assert 'ADPT hardness eta' in r.stdout,r.stdout[-1500:]
rows=list(csv.DictReader((w/'res_adpt_fukui.csv').open()))
f={}
for x in rows: f.setdefault(x['kind'],[]).append((x['element'],float(x['condensed_fukui'])))
GOLD={'f_minus':[('OXYGEN',0.5351),('HYDROGEN',0.2324),('HYDROGEN',0.2324)],'f_plus':[('OXYGEN',0.2878),('HYDROGEN',0.3561),('HYDROGEN',0.3561)]}   # corrida del 2026-12-19
for kind in ('f_minus','f_plus'):
    s=sum(v for _,v in f[kind]);assert abs(s-1.0)<1e-3,(kind,s)
if GOLD:
    for kind in f:
        for (e,v),(e0,v0) in zip(f[kind],GOLD[kind]): assert e==e0 and abs(v-v0)<0.005,(kind,e,v,v0)
print('Fukui condensado H2O: PASS',flush=True)
