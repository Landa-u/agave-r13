#!/usr/bin/env python3
"""Gate U2: every criterion row edits the key batch would read.  Headless (Qt offscreen).
GUI open + SET (the call the rows make) + save must equal the same keys written in an .inp; bad values are refused like batch."""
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
BASE=BASE[:BASE.rfind('\nEND')+1]   # appended keys must come before END
VALUES={'TOLERANCE':'2e-7','RESIDUAL_TOLERANCE':'3e-6','DENSITY_TOLERANCE':'0.05','FIT_TOLERANCE':'2e-6','MINMAX_TOLERANCE':'3e-7','MAX_CYCLES':'321',
 'DIIS':'OFF','DIIS_START':'5','DIIS_SIZE':'6','DAMPING':'OFF','MIXING':'0.25','LEVEL_SHIFT':'0.2','SCREENING_TOLERANCE':'1e-10','SCREENING':'OFF','PARALLEL_INTEGRALS':'OFF',
 'SCF_STREAK':'3','SCF_STAGNATION':'40','ORTHONORMALITY_TOLERANCE':'1e-6','IDEMPOTENCY_TOLERANCE':'2e-6','SYMMETRY_TOLERANCE':'3e-8','SPIN_CONTAMINATION_TOLERANCE':'0.02',
 'SOLVER':'SVD','MATRIX_DIAGNOSTICS':'CYCLE','CERTIFY_SOLVER':'ON','G_THRESHOLD':'1e-10','AUX_METRIC_THRESHOLD':'1e-9',
 'OPT_MAX_FORCE':'5e-4','OPT_RMS_FORCE':'2e-4','OPT_MAX_DISPLACEMENT':'2e-3','OPT_RMS_DISPLACEMENT':'1e-3','OPT_TRUST_MAX':'0.3','OPT_TRUST_RMS':'0.15',
 'OPT_ARMIJO':'0.001','CONSTRAINT_TOLERANCE':'1e-6',
 'MP2_DENOMINATOR_ZERO':'1e-11','MP2_DENOMINATOR_WARNING':'0.002','MP2_AMPLITUDE_WARNING':'0.25','MP2_AMPLITUDE_NONPERTURBATIVE':'0.6',
 'MP2_SECTOR_SUM_TOLERANCE':'1e-9','MP2_COUNTING_TOLERANCE':'1e-11','MP2_SPIN_TOLERANCE':'1e-5','MP2_MEMORY_MB':'256'}
w=prepare('keys',BASE+'REFERENCE U\nMP2 ON\n')   # MP2 criteria are read only when MP2 is requested
e=dict(env(w),AGAVE_SELFTEST_OPEN=str(w/'in.inp'),AGAVE_SELFTEST_SAVE=str(w/'saved.inp'),AGAVE_SELFTEST_SET=';'.join(f'{k}={v}' for k,v in VALUES.items()))
r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=300); assert r.returncode==0,r.stderr[-800:]
assert 'refused' not in r.stderr,[l for l in r.stderr.splitlines() if 'refused' in l]
shown={l.split()[1]:l.split()[2] for l in r.stderr.splitlines() if l.startswith('CRIT ')}
for k,v in VALUES.items():
    if k in shown: assert abs(float(shown[k])-float(v))<=1e-12*abs(float(v)),('panel shows',k,shown[k],v)
print('panel rows show the edited values (%d numeric rows): PASS'%len(shown),flush=True)
(w/'ref.inp').write_text(BASE+'REFERENCE U\nMP2 ON\n'+''.join(f'{k} {v}\n' for k,v in VALUES.items()))
a,b=canon(w,'ref.inp'),canon(w,'saved.inp')
for k in VALUES:
    assert k in b,('saved .inp lost',k)
    assert len(a[k])==len(b[k]) and all(abs(x-y)<=1e-12*max(1,abs(x)) if isinstance(x,float) else x==y for x,y in zip(a[k],b[k])),(k,a[k],b[k])
da,db=batch(w,'ref.inp','--dump-state'),batch(w,'saved.inp','--dump-state')
assert da==db,('dump-state differs',[l for l in set(da.splitlines())^set(db.splitlines())][:6])
print('all %d editable keys reach the saved .inp and give the batch state: PASS'%len(VALUES),flush=True)

# a bad value is refused with batch's own message, and nothing is stored
BAD={'G_THRESHOLD':'-1','OPT_MAX_FORCE':'nan','MP2_MEMORY_MB':'0','OPT_ARMIJO':'2','CONSTRAINT_TOLERANCE':'0.5','MAX_CYCLES':'x','SCF_STAGNATION':'-1','MIXING':'abc','OPT_TRUST_MAX':'9','OPT_RMS_FORCE':'-1'}
w=prepare('bad',BASE)
e=dict(env(w),AGAVE_SELFTEST_OPEN=str(w/'in.inp'),AGAVE_SELFTEST_SAVE=str(w/'saved.inp'),AGAVE_SELFTEST_SET=';'.join(f'{k}={v}' for k,v in BAD.items()))
r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=300); assert r.returncode==0,r.stderr[-800:]
for k in BAD: assert f'SET {k}={BAD[k]} refused' in r.stderr,(k,r.stderr[-600:])
saved=(w/'saved.inp').read_text()
for k in ('OPT_ARMIJO','CONSTRAINT_TOLERANCE','OPT_TRUST_MAX','OPT_MAX_FORCE'): assert k not in saved,k
print('invalid values refused, nothing stored: PASS',flush=True)

# propagator criteria live in the PROPAGATOR block of the session
w=prepare('prop',BASE+'PROPAGATOR {\n  ENABLE NO\n  POLE_TOL 1e-7\n}\n')
e=dict(env(w),AGAVE_SELFTEST_OPEN=str(w/'in.inp'),AGAVE_SELFTEST_SAVE=str(w/'saved.inp'),AGAVE_SELFTEST_SET='POLE_TOL=2e-7;SUM_RULE_ABS_TOL=3e-9;ETA_SHIFT_TOL=1e-3')
r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=300); assert r.returncode==0,r.stderr[-800:]
assert 'CRIT POLE_TOL 2e-07' in r.stderr and 'CRIT SUM_RULE_ABS_TOL 3e-09' in r.stderr,r.stderr[-900:]
saved=(w/'saved.inp').read_text()
assert 'POLE_TOL 2e-7' in saved and 'SUM_RULE_ABS_TOL 3e-9' in saved and 'POLE_TOL 1e-7' not in saved,saved
assert 'ERROR' not in batch(w,'saved.inp','--rewrite-input')
print('propagator criteria edit the PROPAGATOR block: PASS',flush=True)
# opening a second .inp puts what it does not name back to the default, in the live QM (not only in the panel)
w=prepare('reopen',BASE+'OPT_MAX_FORCE 5e-4\nSCF_STREAK 4\nG_THRESHOLD 1e-9\nREFERENCE U\nMP2 ON\nMP2_MEMORY_MB 256\n')
(w/'plain.inp').write_text(BASE)
def live(then):
    e=dict(env(w),AGAVE_SELFTEST_OPEN=str(w/'in.inp'),AGAVE_SELFTEST_SET='TOLERANCE=1e-6')
    if then: e['AGAVE_SELFTEST_THEN']=str(w/'plain.inp')
    r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=300); assert r.returncode==0,r.stderr[-600:]
    return [l for l in r.stderr.splitlines() if l.startswith('LIVE')][0].split()
l=live(False); assert l[2]=='0.0005' and l[6]=='4' and l[8]=='256' and l[10]=='1e-09',l
l=live(True); assert l[2]=='0.0003' and l[6]=='2' and l[8]=='512' and l[10]=='1e-12',l
print('a second .inp resets the live OPT/SCF/MP2 criteria it does not name: PASS',flush=True)
shutil.rmtree(WORK)
