#!/usr/bin/env python3
"""Gate U3c-5: the Image box of the Rendering dock in the real GUI, headless (Qt offscreen): a PNG of the scene on white
at x1, x2 and x4 with the dark theme active, legend or not, without the plane outline or the selection. Batch writes a
closed-shell .agvchk; the GUI draws a Coloured Plane of its density and writes it."""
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

w=Path(tempfile.mkdtemp(prefix='agave-gui-image-'))
for f in ('BASIS','oxygen.xyz'): shutil.copy(MC/f,w/f)
(w/'job.inp').write_text(JOB)
env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'))
b=subprocess.run([str(BATCH),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=600)
assert b.returncode==0 and (w/'result.agvchk').exists(),(b.stdout+b.stderr)[-800:]
e=dict(env,QT_QPA_PLATFORM='offscreen',XDG_CONFIG_HOME=str(w/'cfg'),AGAVE_THEME='dark',AGAVE_SELFTEST_OPEN=str(w/'job.inp'),AGAVE_SELFTEST_IMAGE=str(w/'result.agvchk'))
r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=900)
assert r.returncode==0,r.stderr[-800:]
lines=[l for l in r.stderr.splitlines() if l.startswith('IMG ')]
if os.environ.get('IMAGE_DUMP'): print('\n'.join(lines))
shutil.rmtree(w,ignore_errors=True)

def field(line,key): v=line.split(); return v[v.index(key)+1]
one=lambda tag:next(l for l in lines if l.startswith('IMG '+tag))
assert one('default')=='IMG default scale ×2 legend 1 enabled 0',one('default')
view=one('viewer'); W,H=map(int,field(view,'viewer').split('x'))
assert field(view,'light-theme')=='0' and field(view,'outline-flag')=='1' and field(view,'legend-enabled')=='1',view
assert 'Coloured Plane' in view.split(' title ')[1],view
print('×2 with legend by default, legend off without a mapped layer; the dark theme is on, the viewer draws the plane outline, the legend has the layer name: PASS',flush=True)

wrote={field(l,'wrote'):l for l in lines if l.startswith('IMG wrote ')}
for name,s in (('x1.png',1),('x2.png',2),('x2-bare.png',2),('x4.png',4)):
    l=wrote[name]
    assert field(l,'ok')=='1' and field(l,'size')==f'{W*s}x{H*s}' and abs(int(field(l,'dpm'))-96*s/0.0254)<=1,l
    assert field(l,'corners')=='#ffffff,#ffffff' and field(l,'outline')=='0',l
    assert (field(l,'selection'),field(l,'frames'),field(l,'pen'),field(l,'lists'))==('1','1','1','1'),l
base=[int(c) for c in field(wrote['x1.png'],'scene').split(',')]
assert base[2]>base[0]>0,wrote['x1.png']
for name,s in (('x2.png',2),('x4.png',4)):
    box=[int(c) for c in field(wrote[name],'scene').split(',')]
    assert all(abs(b-s*c)<=2*s for b,c in zip(box,base)),(name,box,base)   # the same framing, s times the pixels
print('×1, ×2 and ×4 give the pixels and dots per inch of their scale with the same framing, on white corners with the dark theme, without the plane outline; the viewer gets selection, outline, pen and lists back: PASS',flush=True)

d=one('legend-diff'); assert int(field(d,'in'))>2000 and field(d,'out')=='0',d
assert 'Image written:' in one('status') and 'x4.png' in one('status') and f'{W*4} × {H*4} pixels' in one('status'),one('status')
assert one('hidden')=='IMG hidden legend-enabled 0',one('hidden')
print('Legend draws only in its corner; the status bar says where the file went and its pixels; hiding the only mapped layer disables Legend: PASS',flush=True)
p=one('phase'); assert field(p,'enabled')=='1' and int(field(p,'in'))>500 and field(p,'out')=='0',p
print('An isosurface writes its phases and isovalue in the PNG, top left: PASS',flush=True)
assert one('initial stored')=='IMG initial stored card 0 state 1',one('initial stored')
assert one('initial none')=='IMG initial none card 1 state 0',one('initial none')
print('Without an initial state the State box gives way to a card that says so: PASS',flush=True)
