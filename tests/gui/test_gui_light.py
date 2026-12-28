#!/usr/bin/env python3
"""Gate U3c-3b: the Light box of the Rendering dock (gloss, azimuth, elevation, Reset) in the real GUI, headless (Qt offscreen).
Batch writes a closed-shell .agvchk; the GUI draws its density and the viewer's own frame buffer is read for each light."""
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

w=Path(tempfile.mkdtemp(prefix='agave-gui-light-'))
for f in ('BASIS','oxygen.xyz'): shutil.copy(MC/f,w/f)
(w/'job.inp').write_text(JOB)
env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'))
b=subprocess.run([str(BATCH),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=600)
assert b.returncode==0 and (w/'result.agvchk').exists(),(b.stdout+b.stderr)[-800:]
e=dict(env,QT_QPA_PLATFORM='offscreen',AGAVE_SELFTEST_OPEN=str(w/'job.inp'),AGAVE_SELFTEST_LIGHT=str(w/'result.agvchk'))
r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=900)
assert r.returncode==0,r.stderr[-800:]
lines=[l for l in r.stderr.splitlines() if l.startswith('LGT ')]
if os.environ.get('LIGHT_DUMP'): print('\n'.join(lines))
shutil.rmtree(w,ignore_errors=True)

state={l.split()[1]:l.split()[2:] for l in lines if ' knobs ' in l}
shot={l.split()[2]:dict(zip(l.split()[3::2],l.split()[4::2])) for l in lines if l.startswith('LGT shot ')}
assert 'LGT shiny-boxes 0' in lines,lines
assert state['default']==['knobs','0,45,35','gloss','0','light','45,35'],state['default']
assert state['left'][5]=='-90,0' and state['right'][5]=='90,0' and state['glossy'][1:4]==['100,0,0','gloss','1'],state
assert state['reset']==state['default'],state['reset']
print('Gloss 0 %, azimuth 45° and elevation 35° by default; the sliders drive the plotter and the viewer; Reset gives the defaults back; Shiny is gone: PASS',flush=True)

assert all(s['size']!='0x0' for s in shot.values()),shot
L,R=shot['left'],shot['right']
assert float(L['left'])>float(L['right']) and float(R['right'])>float(R['left']),shot   # the lit half follows the azimuth
assert int(shot['glossy']['top'])>int(shot['matte']['top']),shot   # a specular highlight appears
print('The light drawn moves with the azimuth (the lit half changes side) and Gloss raises the brightest pixel: PASS',flush=True)
