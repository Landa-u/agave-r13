#!/usr/bin/env python3
"""Gate U3c-1a: the Rendering layer list in the real GUI, headless (Qt offscreen).
Batch writes an .agvchk; the GUI opens it and the list is driven by its own buttons: Build adds or replaces,
eye, opacity, colour, remove, Clear all, and the recipe goes through a second .agvchk and comes back not computed."""
import entorno   # config propia
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not GUI.exists() or not BATCH.exists(): print('SKIP: binaries not built:',GUI,BATCH); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
w=Path(tempfile.mkdtemp(prefix='agave-gui-layers-'))
for f in ('BASIS','oxygen.xyz'): shutil.copy(MC/f,w/f)
(w/'job.inp').write_text('GEOMETRY XYZ oxygen.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nBASIS PROTON MINIMAL-MC-MP2\nSCF Hartree-Fock\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-5\nDENSITY_TOLERANCE 1e-4\nDIIS ON\nDAMPING ON\nMIXING 0.15\nMAX_CYCLES 120\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nGAS PROTON ALPHA 1\nGAS PROTON BETA 0\nREFERENCE U\nMP2 OFF\nOUTPUT result\nEND\n')
env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'))
b=subprocess.run([str(BATCH),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=600)
assert b.returncode==0 and (w/'result.agvchk').exists(),(b.stdout+b.stderr)[-800:]

e=dict(env,QT_QPA_PLATFORM='offscreen',AGAVE_SELFTEST_OPEN=str(w/'job.inp'),AGAVE_SELFTEST_SAVE=str(w/'saved.inp'),AGAVE_SELFTEST_LAYERS=str(w/'result.agvchk'))
if len(sys.argv)>3: e['AGAVE_SELFTEST_LAYERSHOT']=sys.argv[3]
r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=600)
assert r.returncode==0,r.stderr[-800:]
lines=[l for l in r.stderr.splitlines() if l.startswith('LAY ')]
def layer(text):
    d=dict(re.findall(r'(eye|pending|chosen|opacity|swatches|surfaces|shown|alpha|rgb|min) (\S+)',text));d['name']=text.split(' / ')[0];return d
S={}
for l in lines:
    if ' | ' not in l: continue
    p=l.split(' | ');S[p[0].split()[1]]=(dict(re.findall(r'(count|rows|clear) (\S+)',p[1])),[layer(x) for x in p[2:]])
plain={l.split()[1]:l.split(' ',2)[2] for l in lines if ' | ' not in l}
assert plain['read']=='1' and plain['saved']=='1' and plain['reread']=='1',plain
def head(k,n): h=S[k][0]; assert h=={'count':str(n),'rows':str(n),'clear':'1' if n else '0'},(k,h)

head('empty',0)
print('Layer list, nothing built: empty, Clear all disabled: PASS',flush=True)

head('density',1);d=S['density'][1][0]
assert d['name']=='Particle density · Electron · Total' and (d['eye'],d['opacity'],d['swatches'],d['surfaces'],d['shown'],d['alpha'])==('1','100','1','1','1','1'),d
head('again',1);a=S['again'][1][0]
assert (a['opacity'],a['alpha'],a['surfaces'])==('42','0.42','1'),a
print('Build adds a layer; the same combination replaces it; Translucent is 33 %: PASS',flush=True)

head('orbital',2);o=S['orbital'][1][1]
assert o['name']=='Orbital wavefunction · Electron · Alpha · 3' and (o['swatches'],o['surfaces'],o['opacity'],o['chosen'])==('2','2','100','1'),o
assert o['rgb']=='1,0,0/0,0,1' and S['orbital'][1][0]['surfaces']=='1',S['orbital']   # the first layer was not cleared
print('A second field is a second layer; a signed field is one layer with two colours: PASS',flush=True)

h=S['hidden'][1]
assert (h[0]['eye'],h[0]['shown'],h[0]['surfaces'])==('0','0','1') and (h[1]['eye'],h[1]['shown'])==('1','2'),h
s=S['styled'][1][1]
assert (s['opacity'],s['alpha'],s['rgb'])==('60','0.6','0,1,0/0,0,1'),s
assert plain['selectors']=='PARTICLE DENSITY / Translucent / Total' and S['chosen'][1][0]['chosen']=='1' and S['chosen'][1][1]['chosen']=='0',(plain,S['chosen'])
print('Eye hides without removing; opacity and colour reach the surfaces; clicking a layer loads its settings into the selectors: PASS',flush=True)

head('cleared',0);head('reopened',2);R=S['reopened'][1]
for x in R: assert (x['eye'],x['pending'],x['surfaces'])==('0','1','0'),x
assert (R[0]['opacity'],R[1]['opacity'],R[1]['swatches'])==('42','60','2') and [x['name'] for x in R]==[d['name'],o['name']],R
c=S['computed'][1]
assert (c[1]['eye'],c[1]['pending'],c[1]['surfaces'],c[1]['alpha'],c[1]['rgb'])==('1','0','2','0.6','0,1,0/0,0,1') and c[0]['pending']=='1' and c[0]['surfaces']=='0',c
print('The recipe travels in the .agvchk; reopened layers are off and not computed; the eye computes one, with its colour and opacity: PASS',flush=True)

head('removed',1);assert S['removed'][1][0]['name']==o['name'] and S['removed'][1][0]['surfaces']=='2',S['removed']
head('clearall',0)
print('Remove takes one layer; Clear all takes the rest: PASS',flush=True)

assert S['orbital'][1][0]['min']=='-1' and S['orbital'][1][1]['min']=='-0.5' and R[1]['min']=='-0.5',S['orbital']
print('Each layer keeps the colour scale it was built with, through the .agvchk: PASS',flush=True)

B=S['rebuilt'][1]
assert (B[0]['eye'],B[0]['pending'],B[0]['surfaces'])==('0','1','0') and (B[1]['eye'],B[1]['pending'],B[1]['surfaces'],B[1]['opacity'],B[1]['rgb'])==('1','0','2','60','0,1,0/0,0,1'),B
assert B[0]['chosen']=='1' and plain['selectors-after']=='PARTICLE DENSITY',(B,plain)
print('After an SCF the shown layers are built again with their colour and opacity, hidden ones wait, the selectors come back: PASS',flush=True)

head('rebox',1);x=S['rebox'][1][0]
assert (x['eye'],x['pending'],x['surfaces'])==('0','1','0'),x
print('A new box leaves every layer waiting for its eye, never drawn from the old box: PASS',flush=True)

head('decoded',2);D=S['decoded'][1]
assert D[0]['name']==o['name'] and D[1]['name'].endswith('· 5000') and all(x['pending']=='1' for x in D),D
head('refused',2);assert S['refused'][1][1]['pending']=='1' and S['refused'][1][1]['surfaces']=='0',S['refused']
print('Foreign recipes: bad cells refused, lower case accepted, an orbital the selector cannot take stays not computed: PASS',flush=True)
