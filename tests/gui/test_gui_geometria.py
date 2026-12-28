#!/usr/bin/env python3
"""GEOMETRY section: Measurement fixes and scans the selected atoms (driver, offscreen)."""
import entorno   # config propia
import json,os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(os.environ.get('AGAVE_GUI') or ROOT/'src/build-gui/agave').resolve()
if not GUI.exists(): print('SKIP: binary not built:',GUI); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
w=Path(tempfile.mkdtemp(prefix='agave-gui-geo-'))
shutil.copy(MC/'BASIS',w/'BASIS')
(w/'water.xyz').write_text('3\nwater\nO 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692\n')
(w/'job.inp').write_text('GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nOUTPUT res\nEND\n')
env=dict(os.environ,OMP_NUM_THREADS='1',QT_QPA_PLATFORM='offscreen',AGAVE_BASIS=str(w/'BASIS'),AGAVE_DRIVER=str(w/'s.json'))
def run(steps):
    (w/'s.json').write_text(json.dumps([{'do':'open','file':str(w/'job.inp')}]+steps))
    r=subprocess.run([str(GUI)],cwd=w,env=env,text=True,capture_output=True,timeout=180)
    assert r.returncode==0,r.stderr[-1500:]
def dump(n): return json.load(open(w/(n+'.json')))
def of(n,name): return next(o for o in dump(n) if o['name']==name)

measure=lambda v,**kw:dict(do='trigger',target={'Fix selection':'GeoFix','Scan…':'GeoScan'}[v],**kw)
row=lambda i:{'do':'ctrlclick','target':'GeometryTable','row':i}
snap=lambda n:{'do':'dump','file':str(w/(n+'.json'))}
save=lambda n:{'do':'save','file':str(w/(n+'.inp'))}
run([measure('Fix selection'),snap('none'),
     row(1),row(0),measure('Fix selection'),snap('d'),row(2),measure('Fix selection'),snap('a'),save('fixed'),
     measure('Scan…',modal='accept',modal_set={},modal_shot=str(w/'scan.png')),save('scan')])
assert of('none','GeoStatus')['text'].startswith('Select 2, 3 or 4'),of('none','GeoStatus')
assert of('d','GeoStatus')['text'].startswith('d fixed at 0.95'),of('d','GeoStatus')
assert of('a','GeoStatus')['text'].startswith(u'∠ fixed at 104'),of('a','GeoStatus')
fixed=(w/'fixed.inp').read_text()
assert re.search(r'(?m)^SCAN_DISTANCE 2 1 0\.95\d+ 0\.95\d+ 1$',fixed) and re.search(r'(?m)^SCAN_ANGLE 2 1 3 104\.\d+ 104\.\d+ 1$',fixed),fixed
assert (w/'scan.png').stat().st_size>800
assert re.findall(r'(?m)^SCAN_.*$',(w/'scan.inp').read_text())==re.findall(r'(?m)^SCAN_.*$',fixed)   # the dialog opened with the picked atoms in place
print('Measurement: Fix selection and Scan… on atoms picked with Ctrl+click: PASS')

# one row of icons, the removed controls are gone
click=lambda n,**kw:dict(do='click',target=n,**kw)
run([snap('ui'),{'do':'dump','file':str(w/'menu.json'),'only':'QMenu'}])
ui=dump('ui'); names={o['name'] for o in ui}
keys=['DrawAtom','GeoDelete','GeoUndo','GeoRedo','GeoSymmetry','GeoMeasure','GeoShowAtoms','GeoCoords']
x=[of('ui',k)['rect'][0] for k in keys]; y={of('ui',k)['rect'][1] for k in keys}
assert x==sorted(x) and len(y)==1,(x,y)
assert not names&{'SystemBand','BandFile','BandElement','BandFixD','BandFixA','BandFixT','BasisSearchStatus','PeriodicBox0'},names
texts={o['text'] for o in ui}
assert not texts&{'Finish drawing','Delete Last Atom','Atoms / bonds','OCUPACIÓN / ESPÍN'},texts
assert 'GEOMETRY' in texts and 'SYSTEM' not in texts
assert not of('ui','PeriodicBox')['shown']
print('GEOMETRY row and removed controls: PASS')
# insert shows the table, a second click ends; cart/zmat; show/hide; symmetry list
run([click('DrawAtom'),snap('on'),click('DrawAtom'),snap('off'),click('GeoCoords'),snap('z'),click('GeoCoords'),snap('c'),
     click('GeoShowAtoms'),snap('hidden')])
assert of('on','PeriodicBox')['shown'] and of('on','DrawAtom')['checked'] and not of('off','PeriodicBox')['shown']
assert of('z','GeoCoords')['text']=='zmat' and of('c','GeoCoords')['text']=='cart' and not of('hidden','GeoShowAtoms')['checked']
print('Insert toggle, cart/zmat, show/hide: PASS')
# delete: the picked atoms, else the last one; undo restores
xyz=lambda n:(w/(n+'_geometry.xyz')).read_text().split('\n')[2:]
atoms=lambda n:[l.split()[0] for l in xyz(n) if l.strip()]
def left(steps):
    run(steps+[save('g')]); return atoms('g')
assert left([row(0),measure('Fix selection'),click('GeoDelete')])==['H','H']
assert left([click('GeoDelete')])==['O','H']
assert left([row(1),row(2),click('GeoDelete')])==['O']
assert left([row(1),click('GeoDelete'),click('GeoUndo')])==['O','H','H']
assert left([row(1),click('GeoDelete'),click('GeoUndo'),click('GeoRedo')])==['O','H']
run([row(0),row(1),measure('Fix selection'),row(0),row(1),row(2),click('GeoDelete'),save('axis')])   # deleting atom 3 keeps d(1,2)
assert re.search(r'(?m)^SCAN_DISTANCE 1 2 ',(w/'axis.inp').read_text()),(w/'axis.inp').read_text()
print('Delete picked or last, undo/redo, fixed coordinate follows its atoms: PASS')
# species: numbers and multiplet on every page, no note, Count only on ELECTRON
pick=lambda n,v:dict(do='set',target=n,value=v)
run([pick('Multiplet_ELECTRON','3 triplet'),snap('m'),pick('Alpha_POSITRON','1'),snap('p'),save('sp')])
assert of('m','Alpha_ELECTRON')['value']==6 and of('m','Beta_ELECTRON')['value']==4
assert of('p','Multiplet_POSITRON')['items']==['2 doublet']
assert not of('p','Multiplet_HYDROGEN')['enabled']
assert re.search(r'(?m)^GAS ELECTRON ALPHA 6$',(w/'sp.inp').read_text())
print('Numbers and multiplet per species: PASS')
# delete an atom BEFORE the fixed coordinate, undo, redo: the coordinate keeps its atoms
trig=lambda n:dict(do='trigger',target=n)
scans=lambda n:re.findall(r'(?m)^SCAN_DISTANCE (\d+ \d+)',(w/(n+'.inp')).read_text())
run([row(1),row(2),measure('Fix selection'),save('k0'),row(1),row(2),   # ctrl drops the two again
     row(0),click('GeoDelete'),save('k1'),click('GeoUndo'),save('k2'),click('GeoRedo'),save('k3'),
     click('GeoUndo'),row(1),click('GeoDelete'),save('k4'),click('GeoUndo'),save('k5')])
assert [scans(n) for n in ('k0','k1','k2','k3','k4','k5')]==[['2 3'],['1 2'],['2 3'],['1 2'],[],['2 3']],[scans(n) for n in ('k0','k1','k2','k3','k4','k5')]
print('Delete before a fixed coordinate, undo and redo: PASS')
# every key with an atom number follows the atoms, and comes back with undo
(w/'job.inp').write_text('GEOMETRY XYZ water.xyz\nQUANTUM_HYDROGENS 3\nBASIS ELECTRON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nFREQ_FIX 2,3\nSTATIC_ANALYSIS ON\nSTATIC_ORIGIN 3\nMD_VELOCITIES v.txt\nOUTPUT res\nEND\n')
def keys(n):
    t=(w/(n+'.inp')).read_text()
    return tuple((re.findall(r'(?m)^%s (.*)$'%k,t) or [None])[0] for k in ('QUANTUM_HYDROGENS','FREQ_FIX','STATIC_ORIGIN','MD_VELOCITIES'))
run([save('q0'),row(1),click('GeoDelete'),snap('msg'),save('q1'),click('GeoUndo'),save('q2'),row(2),click('GeoDelete'),snap('msg3'),save('q3'),click('GeoUndo'),save('q4')])
assert keys('q0')==keys('q2')==keys('q4')==('3','2,3','3','v.txt'),(keys('q0'),keys('q2'),keys('q4'))
assert keys('q1')==('2','2','2',None),keys('q1')
assert keys('q3')==('NONE','2',None,None),keys('q3')
assert 'FREQ_FIX 2' in of('msg','GeoStatus')['text'] and 'MD_VELOCITIES' in of('msg','GeoStatus')['text'],of('msg','GeoStatus')
assert all(k in of('msg3','GeoStatus')['text'] for k in ('QUANTUM_HYDROGENS 3','STATIC_ORIGIN','FREQ_FIX 3')),of('msg3','GeoStatus')
print('Atom-numbered keys are renumbered or removed with a notice, and undo restores them: PASS')
# a running task: no undo, no Apply; this OPT may end before Stop on a fast machine
(w/'job.inp').write_text('GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nOUTPUT res\nEND\n')
shutil.copy(ROOT/'tests/baseline/data/BASIS_ADPT',w/'BASIS')   # DZVP: la opt tarda lo bastante
(w/'job.inp').write_text((w/'job.inp').read_text().replace('MINIMAL-MC-MP2','DZVP'))
run([click('GeoDelete'),click('text:Setup'),click('text:Go'),{'do':'waitfor','target':'SCFStatus','contains':'SCF converged','timeout':60000},trig('FilePreview'),click('OptSetup'),click('OptStart',ms=1),trig('GeoUndoAction'),click('PreviewApply',ms=1),snap('busy'),click('OptStop',optional=True),save('busy')])
assert atoms('busy')==['O','H'] and 'running' in of('busy','PreviewStatus')['text'],(atoms('busy'),of('busy','PreviewStatus'))
shutil.copy(MC/'BASIS',w/'BASIS')
print('Undo and Apply are refused while a task runs: PASS')
# SLATER_LOCAL from the input reaches the HYDROGEN selector
(w/'job.inp').write_text('GEOMETRY XYZ water.xyz\nQUANTUM_HYDROGENS ALL\nHYDROGEN_WAVEFUNCTION SLATER_LOCAL\nBASIS ELECTRON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nBASIS HYDROGEN PB4-D\nGAS HYDROGEN ALPHA 1\nGAS HYDROGEN BETA 1\nSCF Hartree-Fock\nOUTPUT res\nEND\n')
run([{'do':'wait','ms':1500},snap('sl')])
assert any(o['class']=='QComboBox' and o['text'].startswith('Slater') for o in dump('sl')),'selector'
assert of('sl','Alpha_HYDROGEN')['value']==1 and of('sl','Alpha_HYDROGEN')['enabled']
print('HYDROGEN model and occupations follow the input: PASS')
env['AGAVE_NUCLEAR_BASIS']=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE')
BATCH=ROOT/'src/build-batch/agave_batch'
if not BATCH.exists(): print('SKIP checkpoint: batch not built'); sys.exit(0)
# every saved .inp starts in agave_batch; combinations that cannot run warn
def starts(n):
    r=subprocess.run([str(BATCH),n+'.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=300)
    out=r.stdout+r.stderr
    return r.returncode==0 and not re.search(r'CONFIGURATION ERROR|BASIS ERROR|setup or geometry is incomplete|INPUT ERROR',out),out[-900:]
base='GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nOUTPUT res\nEND\n'
(w/'job.inp').write_text(base)
run([click('text:Select all H as quantum'),save('qh'),snap('qh')])
t=(w/'qh.inp').read_text()
assert 'QUANTUM_HYDROGENS ALL' in t and 'BASIS HYDROGEN PB4-D' in t and 'GAS HYDROGEN' not in t,t
assert starts('qh')[0],starts('qh')[1]
print('Quantum H writes BASIS HYDROGEN and the .inp starts in agave_batch: PASS')
for text,word in ((base.replace('SCF','BASIS PROTON MINIMAL-MC-MP2\nGAS PROTON ALPHA 1\nGAS PROTON BETA 1\nQUANTUM_HYDROGENS ALL\nSCF'),'cannot run together'),
                  (base.replace('SCF','BASIS PROTON NONE\nGAS PROTON ALPHA 1\nGAS PROTON BETA 1\nSCF'),'basis is NONE')):
    (w/'job.inp').write_text(text)
    run([save('bad'),snap('bad')])
    assert word in of('bad','GeoStatus')['text'],(word,of('bad','GeoStatus'))
(w/'job.inp').write_text('GEOMETRY XYZ water.xyz\nSCF Hartree-Fock\nOUTPUT res\nEND\n')
run([{'do':'set','target':'Alpha_ELECTRON','value':0},{'do':'set','target':'Beta_ELECTRON','value':0},save('bad'),snap('bad')])   # no occupations: Count never pressed
assert 'TZVP' in of('bad','GeoStatus')['text'],of('bad','GeoStatus')
print('Saving warns about combinations the engine refuses or completes by itself: PASS')
# fixed coordinates are listed, the .inp says OPT ON, and they can be removed
(w/'job.inp').write_text(base)
run([row(0),row(1),measure('Fix selection'),snap('fx'),save('fx'),click('GeoUnfix0'),{'do':'wait','ms':200},save('unfx')])
assert 'OPT ON' in of('fx','GeoAxesHead')['text'] and of('fx','GeoAxis0')['text'].startswith('d 1-2: ') and 'Å' in of('fx','GeoAxis0')['text']
assert 'SCAN_DISTANCE 1 2' in (w/'fx.inp').read_text() and 'SCAN_' not in (w/'unfx.inp').read_text()
assert starts('fx')[0],starts('fx')[1]
print('Fixed coordinates are listed with units and can be removed: PASS')
# a checkpoint with PROTON 1/1 refreshes every species page
(w/'p.inp').write_text('GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nBASIS PROTON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nGAS PROTON ALPHA 1\nGAS PROTON BETA 1\nSCF Hartree-Fock\nSAVE_ALL ON\nOUTPUT prot\nEND\n')
r=subprocess.run([str(BATCH),'p.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=300)
chk=w/'prot_resultados/prot.agvchk'; assert chk.exists(),(r.stdout+r.stderr)[-800:]
(w/'job.inp').write_text('GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nOUTPUT res\nEND\n')
run([{'do':'open','file':str(chk)},snap('chk')])
assert [of('chk',n)['value'] for n in ('Alpha_PROTON','Beta_PROTON','Alpha_ELECTRON')]==[1,1,5]
assert of('chk','Multiplet_PROTON')['current']>=0 and of('chk','Multiplet_PROTON')['text']=='1 singlet',of('chk','Multiplet_PROTON')
print('A .agvchk with PROTON 1/1 refreshes occupations and multiplet: PASS')
# Apply sobre su propia vista previa, sin calculo: antes pedia un geometry.xyz que no existia
(w/'geometry.xyz').write_text('1\nother\nHe 0 0 0\n')
run([trig('FilePreview'),click('PreviewApply',ms=800),snap('own'),save('mine')])
assert of('own','PreviewStatus')['text']=='Applied' and 'He' in (w/'geometry.xyz').read_text() and len((w/'mine_geometry.xyz').read_text().split('\n')[0].strip()) and (w/'mine_geometry.xyz').read_text().split()[0]=='3',of('own','PreviewStatus')
print('Apply of the unedited preview loads the current molecule and leaves another geometry.xyz alone: PASS')
