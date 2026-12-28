#!/usr/bin/env python3
"""Gate U1a: the GUI opens and saves an .inp through the batch registry.  Headless (Qt offscreen).
For each input: GUI open -> GUI save must give the same batch state (--dump-state) and keep every key and value."""
import entorno   # config propia
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not GUI.exists(): print('SKIP: GUI binary not built:',GUI); sys.exit(0)
DATA=ROOT/'tests/mp2/multicomponent/data'
WORK=Path(tempfile.mkdtemp(prefix='agave-gui-input-'))
def env(w): return dict(os.environ,OMP_NUM_THREADS='1',QT_QPA_PLATFORM='offscreen',AGAVE_BASIS=str(w/'BASIS'),
                        AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
def prepare(name,text):
    w=WORK/name; w.mkdir()
    for f in ('BASIS','oxygen.xyz'): shutil.copy(DATA/f,w/f)
    (w/'in.inp').write_text(text); return w
def gui(w,out='saved.inp',then=None):
    e=dict(env(w),AGAVE_SELFTEST_OPEN=str(w/'in.inp'),AGAVE_SELFTEST_SAVE=str(w/out))
    if then: e['AGAVE_SELFTEST_THEN']=str(w/then)
    return subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=300)
def batch(w,f,flag): 
    p=subprocess.run([str(BATCH),f,flag],cwd=w,env=env(w),text=True,capture_output=True,timeout=120); return p.stdout+p.stderr
def canon(w,f):   # key -> tokens; numbers compared as floats
    d={}
    for line in batch(w,f,'--rewrite-input').splitlines():
        t=line.split()
        if t: d[t[0]]=[float(x) if re.fullmatch(r'[-+0-9.eE]+',x) else x for x in t[1:]]
    return d
def check(name,text):
    w=prepare(name,text); r=gui(w); assert r.returncode==0,(name,r.stderr[-800:])
    a,b=canon(w,'in.inp'),canon(w,'saved.inp')
    for k,v in a.items():
        if k in ('GEOMETRY','OUTPUT'): continue
        assert k in b,(name,'lost key',k)
        if k!='END': assert len(v)==len(b[k]) and all(abs(x-y)<=1e-12*max(1,abs(x)) if isinstance(x,float) and isinstance(y,float) else x==y for x,y in zip(v,b[k])),(name,k,v,b[k])
    da,db=batch(w,'in.inp','--dump-state'),batch(w,'saved.inp','--dump-state')
    assert da==db,(name,'dump-state differs',[l for l in set(da.splitlines())^set(db.splitlines())][:6])
    return w
BASE=(DATA/'proton_baseline.inp').read_text().replace('OUTPUT proton_baseline','OUTPUT res')
LI='GEOMETRY XYZ oxygen.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 4.5\nGAS ELECTRON BETA 3.000001\nSCF Hartree-Fock\nREFERENCE U\nOUTPUT res\nEND\n'
w=check('fraccion',LI); s=(w/'saved.inp').read_text(); assert 'ALPHA 4.5' in s and 'BETA 3.000001' in s,s
print('Fractional occupations survive open and save: PASS',flush=True)
check('plain',BASE); print('GUI open+save keeps the batch state (plain input): PASS',flush=True)

CRIT='''ORTHONORMALITY_TOLERANCE 1e-8
IDEMPOTENCY_TOLERANCE 2e-6
SYMMETRY_TOLERANCE 3e-10
SPIN_CONTAMINATION_TOLERANCE 0.01
REFERENCE U
MP2 ON
MP2_CORE ALL_ELECTRONS
MP2_SECTOR_SUM_TOLERANCE 1e-6
MP2_COUNTING_TOLERANCE 1e-7
MP2_SPIN_TOLERANCE 1e-5
OPT ON
OPT_MAX_FORCE 5e-4
OPT_RMS_FORCE 2e-4
OPT_MAX_DISPLACEMENT 2e-3
OPT_RMS_DISPLACEMENT 1e-3
OPT_ARMIJO 0.001
CONSTRAINT_TOLERANCE 1e-6
'''
w=check('criteria',BASE.replace('OUTPUT res',CRIT+'OUTPUT res'))
saved=(w/'saved.inp').read_text()
for k in re.findall(r'(?m)^([A-Z0-9_]+) ',CRIT): assert re.search(rf'(?m)^{k} ',saved),k
print('GUI keeps every convergence/certification criterion, including those only the session holds:',len(re.findall(r'(?m)^[A-Z0-9_]+ ',CRIT)),'keys: PASS',flush=True)

prop=(ROOT/'tests/propagator/data/h2o_h3o_propagator.inp').read_text().replace('OUTPUT h2o_h3o_propagator','OUTPUT res')
w=check('propagator',prop)
assert 'PROPAGATOR' in (w/'saved.inp').read_text() and 'POLE_TOL' in (w/'saved.inp').read_text()
print('PROPAGATOR block (no GUI control) survives open+save: PASS',flush=True)

w=prepare('radial',BASE.replace('OUTPUT res','GRID_RADIAL EULER-MACLAURIN\nOUTPUT res')); (w/'otro.inp').write_text(BASE); r=gui(w,then='otro.inp')
assert r.returncode==0 and 'GRID_RADIAL TSKGC' in (w/'saved.inp').read_text(),r.stderr[-600:]
print('GRID_RADIAL does not stick to the next input: PASS',flush=True)

RESC=BASE.replace('OUTPUT res','LEVEL_SHIFT 0.2\nSMEAR 1e-7\nSCF_RESCUE OFF\nOUTPUT res')
w=check('rescate',RESC)
w=prepare('rescate2',RESC); (w/'otro.inp').write_text(BASE); r=gui(w,then='otro.inp')
s=(w/'saved.inp').read_text(); assert r.returncode==0 and not any(k in s for k in ('LEVEL_SHIFT','SMEAR','SCF_RESCUE')),(r.stderr[-600:],s)
print('LEVEL_SHIFT, SMEAR and SCF_RESCUE do not stick to the next input: PASS',flush=True)

w=check('kernel',BASE.replace('OUTPUT res','ADPT_KERNEL_RHO_MIN 1e-5\nOUTPUT res'))
w=prepare('kernel2',BASE.replace('OUTPUT res','ADPT_KERNEL_RHO_MIN 1e-5\nOUTPUT res')); (w/'otro.inp').write_text(BASE); r=gui(w,then='otro.inp')
assert r.returncode==0 and 'ADPT_KERNEL_RHO_MIN' not in (w/'saved.inp').read_text(),r.stderr[-600:]
print('ADPT_KERNEL_RHO_MIN is saved and does not stick to the next input: PASS',flush=True)

w=prepare('bad',BASE.replace('OUTPUT res','ORTHONORMALITY_TOLERANCE 5\nOUTPUT res')); r=gui(w)
assert r.returncode==2 and 'OPEN ERROR' in r.stderr and re.search(r'line \d+',r.stderr),r.stderr[-600:]
w=prepare('bad2',BASE.replace('OUTPUT res','NOT_A_KEY 1\nOUTPUT res')); r=gui(w)
assert r.returncode==2 and 'line' in r.stderr,r.stderr[-600:]
print('Invalid input is refused with its line, session untouched: PASS',flush=True)

# Review findings: a second input replaces the first completely; a bad one leaves the session as it was
ELEC=re.sub(r'(?m)^(BASIS PROTON|GAS PROTON).*\n','',BASE)
assert ELEC!=BASE
w=prepare('reset',BASE); (w/'second.inp').write_text(ELEC)
r=gui(w,then='second.inp'); assert r.returncode==0 and 'THEN ok' in r.stderr,r.stderr[-500:]
assert batch(w,'saved.inp','--dump-state')==batch(w,'second.inp','--dump-state'),'old proton session leaked into the new input'
print('Opening a second input leaves nothing of the first: PASS',flush=True)

w=prepare('keep',BASE); (w/'bad.inp').write_text(BASE.replace('OUTPUT res','ORTHONORMALITY_TOLERANCE 5\nOUTPUT res'))
r=gui(w,then='bad.inp'); assert r.returncode==0 and 'THEN error' in r.stderr and 'line' in r.stderr,r.stderr[-500:]
assert batch(w,'saved.inp','--dump-state')==batch(w,'in.inp','--dump-state'),'a refused input changed the session'
print('A refused input leaves the session untouched: PASS',flush=True)

w=prepare('noxyz',BASE.replace('GEOMETRY XYZ oxygen.xyz','GEOMETRY XYZ missing.xyz')); r=gui(w)
assert r.returncode==2 and 'cannot read the geometry' in r.stderr and 'line' in r.stderr,r.stderr[-500:]
assert 'cannot read the geometry' in batch(w,'in.inp','--dump-state')   # batch refuses it too
print('Missing geometry file refused by GUI and batch: PASS',flush=True)

w=prepare('names',BASE); r=gui(w,out='saved name')
assert r.returncode==0 and (w/'saved name.inp').exists(),r.stderr[-400:]
g=[l for l in (w/'saved name.inp').read_text().splitlines() if l.startswith('GEOMETRY')][0]
assert ' ' not in g.split(None,2)[2] and (w/g.split()[2]).exists(),g
print('Save as: .inp added, no blanks in the geometry path: PASS',flush=True)
