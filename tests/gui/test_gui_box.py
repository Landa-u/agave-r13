#!/usr/bin/env python3
"""The Box of the Rendering dock in the real GUI, headless (Qt offscreen): only Molecule + margin, the points line, the box in the
.agvchk, and older .agvchk with From field or Manual. Batch writes a closed-shell .agvchk of the oxygen atom."""
import entorno   # config propia
import os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not GUI.exists() or not BATCH.exists(): print('SKIP: binaries not built:',GUI,BATCH); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
JOB=('GEOMETRY XYZ oxygen.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nSCF Hartree-Fock\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-5\n'
     'DENSITY_TOLERANCE 1e-4\nDIIS ON\nDAMPING ON\nMIXING 0.15\nMAX_CYCLES 120\nQUANTUM_HYDROGENS NONE\n'
     'GAS ELECTRON ALPHA 4\nGAS ELECTRON BETA 4\nREFERENCE R\nMP2 OFF\nOUTPUT result\nEND\n')

w=Path(tempfile.mkdtemp(prefix='agave-gui-box-'))
for f in ('BASIS','oxygen.xyz'): shutil.copy(MC/f,w/f)
(w/'job.inp').write_text(JOB)
env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_LANG='en',AGAVE_BASIS=str(w/'BASIS'))
b=subprocess.run([str(BATCH),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=600)
assert b.returncode==0 and (w/'result.agvchk').exists(),(b.stdout+b.stderr)[-800:]
e=dict(env,LC_ALL='C.UTF-8',QT_QPA_PLATFORM='offscreen',AGAVE_SELFTEST_OPEN=str(w/'job.inp'),AGAVE_SELFTEST_BOX=str(w/'result.agvchk'))
r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=900)
assert r.returncode==0,r.stderr[-800:]
lines=[l for l in r.stderr.splitlines() if l.startswith('BOX ')]
if os.environ.get('BOX_DUMP'): print('\n'.join(lines))
shutil.rmtree(w,ignore_errors=True)

said={l.split()[1]:l.split() for l in lines if ' margin ' in l}
def margin(what): return float(said[what][3])
def box(what): v=said[what]; i=v.index('box'); return [tuple(float(x) for x in c.split(',')) for c in v[i+1:i+5]]
def info(what): v=' '.join(said[what]); return v.split(' info ',1)[1]

assert 'BOX tabs Fields,Wheredoesitreact?,Wherearetheparticles?,Whatshapeiseachorbital?,Howdotheymove?,Howdotheyrespondtoaperturbation?,Whatpotentialdotheyfeel?,Parameters,Shape,Colour,Dipoleandpolarizability,Light,Appearance,Image,Box old 0' in lines,lines[0]
cube=lambda h:[(-h,-h,-h),(h,-h,-h),(-h,h,-h),(-h,-h,h)]
assert margin('loaded')==4 and box('loaded')==cube(4) and box('plotted')==cube(4),(said['loaded'],said['plotted'])
assert box('margin')==cube(6) and info('margin')=='12.0 × 12.0 × 12.0 bohr · 31 × 31 × 31 = 29791 points',said['margin']
assert box('moved')==[(-4,-6,-6),(8,-6,-6),(-4,6,-6),(-4,-6,6)] and box('back')==box('margin'),(said['moved'],said['back'])
assert said['dense'][said['dense'].index('costly')+1]=='1' and '241 × 241 × 241' in info('dense'),said['dense']
print('Only Molecule + margin: it follows the margin and the geometry; the points line counts, amber over 2 million: PASS',flush=True)

assert 'BOX cells 18 saved 1' in lines,lines
assert box('changed')==cube(3) and box('restored')==cube(6) and 'BOX mesh 0.4' in lines,said['restored']
assert margin('fromfield')==5 and box('fromfield')==cube(5) and box('manual')==cube(5),(said['fromfield'],said['manual'])
assert margin('older')==4 and box('older')==cube(4),said['older']
assert margin('corrupt')==4 and box('corrupt')==cube(4),said['corrupt']
print('Margin and mesh come back from the .agvchk; older From field and Manual boxes open as Molecule + margin; a NaN margin is refused: PASS',flush=True)
