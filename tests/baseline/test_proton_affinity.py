#!/usr/bin/env python3
"""Gate P3: unified proton affinity table (Koopmans, DELTA_SCF, DELTA_SCF+MP2, G1PP)."""
import csv,os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-delta-scf-'))
DATA=ROOT/'tests/mp2/multicomponent/data'
ENV=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
BASE=(DATA/'proton_baseline.inp').read_text()   # O + 8 electrons + 1 alpha and 1 beta quantum proton

def run(name,extra,geometry=None,replace=None):
    w=WORK/name;w.mkdir()
    shutil.copy(DATA/'BASIS',w/'BASIS');shutil.copy(DATA/'oxygen.xyz',w/'oxygen.xyz')
    text=BASE if replace is None else replace
    (w/'job.inp').write_text(text.replace('OUTPUT proton_baseline',extra+'\nOUTPUT res'))
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(ENV,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=900)
    return w,r.stdout+r.stderr
def table(w,name='res_delta_scf.csv'): return list(csv.DictReader((w/name).read_text().splitlines()))
def aff(w): return list(csv.DictReader((w/'res_proton_affinity.csv').read_text().splitlines()))

w,out=run('remove','DELTA_SCF ON\nDELTA_SCF_PROCESS REMOVE')
rows=aff(w); d={r['spin']:r for r in table(w)}
k=[r for r in rows if r['method']=='KOOPMANS']
assert {(r['spin'],r['process']) for r in k}=={(s,p) for s in ('ALPHA','BETA') for p in ('ADD','REMOVE')},k
assert all(r['certification'] in ('INFO','NOT RUN') for r in k)
kr=[r for r in k if r['process']=='REMOVE' and r['status']=='OK']
assert kr and all(r['orbital_or_route'].startswith('HOMO=') for r in kr)
ds=[r for r in rows if r['method']=='DELTA_SCF']
assert len(ds)==2 and all(r['certification']=='CERTIFIED' for r in ds)
for r in ds: assert abs(float(r['energy_Eh'])-float(d[r['spin']]['named_energy']))<1e-12
g=[r for r in rows if r['method']=='G1PP']
assert len(g)==1 and g[0]['certification']=='NOT RUN'          # propagator not requested
print('proton affinity: Koopmans rows, DELTA_SCF equals its own table, G1PP NOT RUN: PASS',flush=True)

w,out=run('mp2','DELTA_SCF ON\nDELTA_SCF_PROCESS REMOVE\nDELTA_SCF_SPIN ALPHA',replace=BASE.replace('SCF Hartree-Fock','SCF Hartree-Fock\nREFERENCE U\nMP2 ON\nMP2_CORE ALL_ELECTRONS\nMP2_RUN_AS_DIAGNOSTIC ON'))
m=[r for r in aff(w) if r['method']=='DELTA_SCF_MP2']
assert len(m)==1 and m[0]['certification']=='PARTIAL' and abs(float(m[0]['energy_Eh'])-float(table(w,'res_delta_scf_mp2.csv')[0]['named_energy']))<1e-12
print('proton affinity: DELTA_SCF_MP2 row PARTIAL: PASS',flush=True)

w,out=run('plain','')   # no DELTA_SCF and no propagator: nothing is written
assert not (w/'res_proton_affinity.csv').exists()
print('proton affinity: no file without DELTA_SCF or propagator: PASS',flush=True)

# G1PP diagonal (the GUI "Particle binding / G1PP"): one row, never certified; invalid keys rejected
w,out=run('smear','SMEAR 0.5\nDIAGONAL_G1PP ON\nDIAGONAL_G1PP_METHOD G1PP-2\nDIAGONAL_G1PP_SPIN ALPHA\nDIAGONAL_G1PP_ORBITAL HOMO')
g=[r for r in aff(w) if r['method']=='G1PP_DIAGONAL']
assert len(g)==1 and g[0]['status']=='NOT_RUN' and 'SMEAR' in g[0]['note'],(g,out[-1500:])
print('G1PP diagonal con SMEAR: NOT_RUN: PASS',flush=True)

w,out=run('diag','DIAGONAL_G1PP ON\nDIAGONAL_G1PP_METHOD G1PP-2\nDIAGONAL_G1PP_SPIN ALPHA\nDIAGONAL_G1PP_ORBITAL HOMO')
g=[r for r in aff(w) if r['method']=='G1PP_DIAGONAL']
assert len(g)==1 and g[0]['certification'] in ('NOT CERTIFIED','NOT RUN') and 'no certification' in g[0]['note'] or g[0]['certification']=='NOT RUN',g
if g[0]['status']=='CONVERGED':
    k=[r for r in aff(w) if r['method']=='KOOPMANS' and r['spin']=='ALPHA' and r['process']=='REMOVE'][0]
    assert abs(float(g[0]['energy_Eh'])-float(k['energy_Eh']))<0.05,(g[0],k)   # same order as Koopmans, not equal
print('proton affinity: G1PP diagonal row, never certified: PASS',flush=True)
for bad in ('DIAGONAL_G1PP_METHOD G1PP-9','DIAGONAL_G1PP_SPIN GAMMA','DIAGONAL_G1PP_ORBITAL 0'):
    w,out=run('bad_'+bad.replace(' ','_'),bad)
    assert 'AGAVE INPUT ERROR' in out,bad
print('G1PP diagonal keys out of range rejected: PASS',flush=True)
