#!/usr/bin/env python3
"""Gate U3c-4b: the Plane of the Rendering dock in the real GUI, headless (Qt offscreen): XY, XZ or YZ of the box at a grid layer
per layer, the outline in the viewer, the box turned to three atoms, and the plane in the .agvchk. Batch writes a closed-shell
.agvchk of water, which lies in the laboratory YZ plane."""
import entorno   # config propia
import os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not GUI.exists() or not BATCH.exists(): print('SKIP: binaries not built:',GUI,BATCH); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
JOB=('GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nSCF Hartree-Fock\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-5\n'
     'DENSITY_TOLERANCE 1e-4\nDIIS ON\nDAMPING ON\nMIXING 0.15\nMAX_CYCLES 120\nQUANTUM_HYDROGENS NONE\n'
     'GAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nREFERENCE R\nMP2 OFF\nOUTPUT result\nEND\n')

w=Path(tempfile.mkdtemp(prefix='agave-gui-plane-'))
for f in ('BASIS','water.xyz'): shutil.copy(MC/f,w/f)
(w/'job.inp').write_text(JOB)
env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'))
b=subprocess.run([str(BATCH),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=600)
assert b.returncode==0 and (w/'result.agvchk').exists(),(b.stdout+b.stderr)[-800:]
e=dict(env,QT_QPA_PLATFORM='offscreen',AGAVE_SELFTEST_OPEN=str(w/'job.inp'),AGAVE_SELFTEST_PLANE=str(w/'result.agvchk'))
r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=900)
assert r.returncode==0,r.stderr[-800:]
lines=[l for l in r.stderr.splitlines() if l.startswith('PLN ')]
if os.environ.get('PLANE_DUMP'): print('\n'.join(lines))
shutil.rmtree(w,ignore_errors=True)

said={l.split()[1]:l for l in lines if ' frame ' in l}
def get(what,key): v=said[what].split(); return v[v.index(key)+1]
def keys(what): return [p.split(' pending ')[0] for p in said[what].split(' | ')[1:]]
def drawn(what): return [p.split(' drawn')[1].split() for p in said[what].split(' | ')[1:]]
def box(what): return said[what].split(' box ')[1].split(' layers ')[0]
def outlines(what): v=said[what]; return v.split(' outlines',1)[1].split(' box ')[0].split(' origin ')[0].split()
fb=[l.split()[2:] for l in lines if l.startswith('PLN drawn ')]   # axis, vertices, low, high
def at(row,value): return int(fb[row][1])>0 and abs(float(fb[row][2])-value)<1e-4 and abs(float(fb[row][3])-value)<1e-4
D='PARTICLE DENSITY|Electron|Total||'

assert (get('start','frame'),get('start','plane'),get('start','pos'),get('start','layer'))==('lab','XY','0.100','17/33'),said['start']   # the grid layer nearest the centre
assert keys('contour')==[D+'Contours|XY@0.200'] and drawn('contour')==[['2:17']] and outlines('contour')==['2:17'],said['contour']   # 0.2 bohr, set in the box of before: drawn at the nearest layer
assert keys('slid')==[D+'Contours|XY@-2.000'] and drawn('slid')==[['2:10']] and 'PLN same-field 1 surfaces 1' in lines,said['slid']
assert at(0,-2.0) and fb[0][0]=='2' and fb[0][1]=='8' and fb[1][1]=='8' and (float(fb[1][2]),float(fb[1][3]))==(-4.0,3.8) and fb[2][1]=='0',fb[:3]
assert outlines('held')==['2:10','2:10'] and get('held','preview')=='1' and get('released','preview')=='0' and outlines('released')==['2:10'],(said['held'],said['released'])
print('The slider moves the chosen Contours layer from layer to layer without computing its field again; its outline is drawn across the box, also while held, never for an image file: PASS',flush=True)

assert keys('second')==[D+'Contours|XY@-2.000',D+'Contours|XY@1.000'] and drawn('second')==[['2:10'],['2:20']],said['second']   # let go: the next Plot adds a layer
assert get('stale','layer')=='27/46' and [d for d in drawn('stale')]==[[],[]],said['stale']
assert keys('rebuilt')==keys('second') and drawn('rebuilt')==[['2:17'],['2:27']],said['rebuilt']   # in bohr, at the nearest layer of the new box
assert keys('outside')[1]==D+'Contours|XY@6.800' and drawn('outside')[1]==['2:46'] and get('outside','pos')=='6.800',said['outside']   # 50 bohr: the last layer
print('Contours at two heights are two layers; a new box keeps each position in bohr at its nearest grid layer, one beyond the box at its last layer: PASS',flush=True)

assert [r[0] for r in fb[3:7]]==['2','1','0','2'] and at(3,-0.1) and at(4,0.1) and at(5,0.0) and at(6,6.8),fb[3:7]   # read back from GL
assert [k.split('|')[-1] for k in keys('last')]==['XY@-0.100','XZ@0.100','YZ@0.000','XY@6.800'] and drawn('last')==[['2:23'],['1:27'],['0:20'],['2:46']],said['last']
print('XY, XZ and YZ: Coloured Plane draws its grid layer, the last one of the box too: PASS',flush=True)

a=said['atoms']; assert get('atoms','frame')=='atoms' and 'normal 1.000,0.000,0.000' in a and get('atoms','pos')=='0.000',a   # water lies in the laboratory YZ plane
assert all(d==[] for d in drawn('atoms')),a   # the box turned: every layer is computed again
assert keys('atoms-plot')[-1]==D+'Coloured Plane|XY@0.000' and fb[7][0]=='0' and at(7,0.0),(said['atoms-plot'],fb[7])   # through the three atoms
assert 'PLN cells 29 box 18 saved 1' in lines,lines
assert get('collinear','frame')=='lab' and box('collinear')==box('outside'),said['collinear']   # the same atom twice
print('Three atoms turn the box so that its XY plane holds them; the same atom twice goes back to the laboratory: PASS',flush=True)

assert get('restored','frame')=='atoms' and box('restored')==box('atoms'),said['restored']
assert keys('restored')==keys('atoms-plot'),said['restored']
assert keys('older')==[D+'Coloured Plane|XY@0.000'],said['older']   # a recipe of 27 cells: XY through the centre (the atoms)
assert get('bad-plane','layers')=='0' and get('bad-position','layers')=='0',(said['bad-plane'],said['bad-position'])
assert get('bad-atoms','frame')=='lab' and box('bad-atoms')!=box('atoms'),said['bad-atoms']
print('Plane and frame come back from the .agvchk (29 recipe cells, 18 box cells); an older recipe is XY through the centre; a bad plane, position or atom is refused: PASS',flush=True)
