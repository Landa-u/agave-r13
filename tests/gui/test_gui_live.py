#!/usr/bin/env python3
"""Gate U3c-1b: live update of the Rendering layers in the real GUI, headless (Qt offscreen).
Batch writes an .agvchk; the GUI opens it, builds two layers (one hidden) and runs a real SCF on its worker thread:
the shown layer is computed again every 2 cycles while the SCF waits, each update leaves a frame, the slider walks them,
the end of the SCF leaves the last frame, an OPT step adds one, and a geometry edit removes layers and frames."""
import entorno   # config propia
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not GUI.exists() or not BATCH.exists(): print('SKIP: binaries not built:',GUI,BATCH); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
w=Path(tempfile.mkdtemp(prefix='agave-gui-live-'))
for f in ('BASIS','oxygen.xyz'): shutil.copy(MC/f,w/f)
(w/'job.inp').write_text('GEOMETRY XYZ oxygen.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nBASIS PROTON MINIMAL-MC-MP2\nSCF Hartree-Fock\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-5\nDENSITY_TOLERANCE 1e-4\nDIIS ON\nDAMPING ON\nMIXING 0.15\nMAX_CYCLES 120\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nGAS PROTON ALPHA 1\nGAS PROTON BETA 0\nREFERENCE U\nMP2 OFF\nOUTPUT result\nEND\n')
env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_LANG='en',AGAVE_BASIS=str(w/'BASIS'))
b=subprocess.run([str(BATCH),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=600)
assert b.returncode==0 and (w/'result.agvchk').exists(),(b.stdout+b.stderr)[-800:]

e=dict(env,QT_QPA_PLATFORM='offscreen',AGAVE_SELFTEST_OPEN=str(w/'job.inp'),AGAVE_SELFTEST_SAVE=str(w/'saved.inp'),AGAVE_SELFTEST_LIVE=str(w/'result.agvchk'))
r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=900)
assert r.returncode==0,r.stderr[-800:]
lines=[l for l in r.stderr.splitlines() if l.startswith('LIVE ')]
def layer(text):
    d=dict(re.findall(r'(eye|pending|surfaces|shown) (\S+)',text));d['name']=text.split(' / ')[0];return d
S={}
for l in lines:
    if ' | ' not in l: continue
    p=l.split(' | ');f=dict(re.findall(r'(frames|at|slider|every|revision) (\S+)',p[1]));f['label']=p[1].split(' label ',1)[1] if ' label ' in p[1] else ''
    S[p[0].split()[1]]=(f,[layer(x) for x in p[3:]])
runs=[dict(re.findall(r'(cycles|converged|updates) (\d+)',l),held=l.split('[')[1].rstrip(']')) for l in lines if l.startswith('LIVE run ')]
wall={l.split()[1]:l.split('[',1)[1].rstrip(']') for l in lines if l.startswith('LIVE wall-')}
assert len(runs)==3 and all(x['converged']=='1' for x in runs),runs
n=int(runs[0]['cycles']);held=(n-1)//2   # the converging cycle does not hold: the end of the run takes its frame
assert n>=5,runs

f,L=S['built'];assert f['frames']=='0' and f['slider']=='0' and (L[0]['eye'],L[1]['eye'])==('1','0'),S['built']
f,L=S['setup']
assert f['frames']=='0' and (L[0]['eye'],L[0]['pending'],L[0]['surfaces'])==('1','1','0') and (L[1]['eye'],L[1]['pending'])==('0','1'),S['setup']
print('Setup keeps the layers: the shown one waits, still wanted, with nothing drawn from the old SCF: PASS',flush=True)

f,L=S['ran']
assert int(runs[0]['updates'])==held and int(f['frames'])==held+1,(runs,f)
assert runs[0]['held']==''.join(f'{2*k}:' for k in range(held,0,-1)),runs   # the engine was still at the held cycle after each update
assert f['slider']=='1' and f['at']==str(held) and f['label']==f'{held+1} / {held+1} · SCF cycle {n}, final',f
assert (L[0]['eye'],L[0]['pending'],L[0]['surfaces'],L[0]['shown'])==('1','0','1','1'),L
assert (L[1]['eye'],L[1]['pending'],L[1]['surfaces'])==('0','1','0'),L
print(f'SCF of {n} cycles, update every 2: {held} updates in the log while the worker waited, {held+1} frames, hidden layer left pending: PASS',flush=True)

a,La=S['first'];z,Lz=S['last']
assert a['at']=='0' and a['label']==f'1 / {held+1} · SCF cycle 2' and La[0]['surfaces']=='1' and La[0]['shown']=='1',S['first']
assert z['label']==f['label'] and z['revision']==f['revision'] and int(a['revision'])<int(z['revision']),(a,z,f)
print('The slider shows the field sampled at cycle 2 and comes back to the final one: PASS',flush=True)

f,L=S['endonly']
assert runs[1]['updates']=='0' and f['frames']=='1' and f['slider']=='0' and L[0]['surfaces']=='1',(runs,S['endonly'])
print('Update at the end (0): no pause during the SCF, one frame, no slider: PASS',flush=True)

f,L=S['stepped']
assert f['frames']=='1' and f['label']=='1 / 1 · SCF cycle 1' and (L[0]['pending'],L[0]['surfaces'])==('0','1'),S['stepped']
print('Step after Setup: the shown layer is built from that one cycle: PASS',flush=True)

f,L=S['opt']
assert int(f['frames'])>=2 and ' · OPT step ' in f['label'] and L[0]['surfaces']=='1',S['opt']
print('An OPT step adds one frame: PASS',flush=True)

assert wall['wall-far']=='' and 'bohr from the wall' in wall['wall-near'],wall
print('Warning when a nucleus is under 1 bohr from the wall of the field box, none otherwise: PASS',flush=True)

f,L=S['edited'];assert f['frames']=='0' and L==[] and f['slider']=='0',S['edited']
print('Editing the geometry removes layers and frames: PASS',flush=True)
