#!/usr/bin/env python3
"""Telemetry: thresholds, the stale notice, and MD launched from its tab in METODO
(another process of the GUI) whose .inp batch reads to the same state.  Headless (Qt offscreen) through the driver."""
import entorno   # config propia
import csv,json,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not GUI.exists(): print('SKIP: GUI binary not built:',GUI); sys.exit(0)
w=Path(tempfile.mkdtemp(prefix='agave-gui-md-'))
shutil.copy(ROOT/'tests/mp2/multicomponent/data/BASIS',w/'BASIS')
(w/'h2.xyz').write_text('2\nh2\nH 0 0 0\nH 0 0 0.9\n')
(w/'h2.inp').write_text('GEOMETRY XYZ h2.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\nSCF Hartree-Fock\nREFERENCE R\nOUTPUT h2\nEND\n')
env=dict(os.environ,OMP_NUM_THREADS='1',QT_QPA_PLATFORM='offscreen',AGAVE_LANG='en',XDG_CONFIG_HOME=str(w/'cfg'),AGAVE_BASIS=str(w/'BASIS'))
def drive(steps):
    (w/'s.json').write_text(json.dumps([{'do':'open','file':'h2.inp'}]+steps))
    r=subprocess.run([str(GUI)],cwd=w,env=dict(env,AGAVE_DRIVER=str(w/'s.json')),text=True,capture_output=True,timeout=600)
    assert r.returncode==0,[l for l in r.stderr.splitlines() if 'FAIL' in l] or r.stderr[-800:]
def dump(name): return json.loads((w/name).read_text())
def put(t,v): return {'do':'set','target':t,'value':v}

drive([{'do':'click','target':'text:Go','ms':1000},{'do':'wait','ms':4000},put('Crit_TOLERANCE','1e-8'),{'do':'wait','ms':1500},{'do':'dump','file':'rows.json'}])
ui=json.dumps(dump('rows.json'))
assert 'CONVERGENCIA · CERTIFICACIÓN' not in ui and 'CriteriaPanel' not in ui,'the builder still edits criteria'
assert 'judged with 1e-06' in ui and 'Recompute' in ui,'no stale notice'
print('criteria live on Telemetry rows; editing after a run says what it was judged with: PASS',flush=True)

drive([put('Md_DISPERSION','D3BJ'),{'do':'dump','file':'missing.json'}])
assert 'Cannot launch. Missing: DISPERSION_S8, DISPERSION_A1, DISPERSION_A2' in json.dumps(dump('missing.json'))
print('D3BJ without its parameters cannot be launched: PASS',flush=True)

drive([put('Md_MD_STEPS','12'),put('Md_MD_TIMESTEP','0.1'),put('Md_MD_THERMOSTAT','NOSE_HOOVER'),put('Crit_MD_DRIFT_MIN_STEPS','10'),put('Crit_MD_DRIFT_MIN_PS','0.001'),
       {'do':'click','target':'MdLaunch','ms':500},{'do':'waitfor','target':'MdBand','contains':'drift','timeout':120000},{'do':'wait','ms':1500},{'do':'dump','file':'run.json'}])
rows=list(csv.DictReader((w/'h2_md/h2_md_steps.csv').read_text().splitlines()))
assert len(rows)==13,len(rows)
inp=(w/'h2_md/h2.inp').read_text()
for k in ('MD ON','MD_STEPS 12','MD_THERMOSTAT NOSE_HOOVER','MD_DRIFT_MIN_STEPS 10','MD_DRIFT_MIN_PS 0.001'): assert k in inp,(k,inp)
assert '12 of 12 steps' in json.dumps(dump('run.json'))
print('MD launched from the tab: 12 steps in the CSV, keys in its .inp, result judged: PASS',flush=True)
if BATCH.exists():
    s=subprocess.run([str(BATCH),'h2.inp','--dump-state'],cwd=w/'h2_md',env=env,text=True,capture_output=True,timeout=200).stdout
    assert 'md_drift = 1.000000 10.000000 10 0.001000' in s,[l for l in s.splitlines() if l.startswith('md')]
    bad=(w/'h2_md/bad.inp'); bad.write_text(inp.replace('MD_DRIFT_MIN_STEPS 10','MD_DRIFT_MIN_STEPS 0'))
    r=subprocess.run([str(BATCH),'bad.inp'],cwd=w/'h2_md',env=env,text=True,capture_output=True,timeout=200)
    assert 'MD_DRIFT_MIN_STEPS must be a positive integer' in r.stdout+r.stderr,r.stderr[-400:]
    print('batch reads the MD_DRIFT keys and refuses a bad one: PASS',flush=True)
