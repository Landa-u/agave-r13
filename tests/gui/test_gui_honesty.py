#!/usr/bin/env python3
"""La GUI no engaña: Guardar .inp conserva Mermin y frecuencias, OPT muestra lo que el motor juzgó,
botones de OPT/Angular solo cuando corresponde, y el número y orbital de G1PP."""
import entorno   # config propia
import json,os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
if not GUI.exists(): print('SKIP: GUI binary not built:',GUI); sys.exit(0)
DATA=ROOT/'tests/mp2/multicomponent/data'
W=Path(tempfile.mkdtemp(prefix='agave-honest-'))
for f in ('BASIS','water.xyz'): shutil.copy(DATA/f,W/f)
(W/'w.inp').write_text('GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nOUTPUT w\nEND\n')
env=dict(os.environ,OMP_NUM_THREADS='1',QT_QPA_PLATFORM='offscreen',AGAVE_BASIS=str(W/'BASIS'),
         AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
def run(name,steps):
    (W/(name+'.json')).write_text(json.dumps(steps))
    r=subprocess.run([str(GUI)],cwd=W,env=dict(env,AGAVE_DRIVER=name+'.json'),text=True,capture_output=True,timeout=600)
    bad=[l for l in r.stderr.splitlines() if l.startswith('DRIVER') and ' FAIL' in l]
    assert not bad and r.returncode==0,(name,bad,r.stderr[-600:])
    return r
def dump(f): return json.loads((W/f).read_text())
OPEN={'do':'open','file':str(W/'w.inp')}
SCF=[{'do':'click','target':'text:Setup'},{'do':'click','target':'text:Go'},{'do':'waitfor','target':'SCFStatus','contains':'SCF converged','timeout':200000},{'do':'wait','ms':500}]
bad=[]
def check(what,ok,got=''):
    print(('PASS ' if ok else 'FAIL ')+what+('' if ok else f'  -> {got}'),flush=True)
    if not ok: bad.append(what)

run('mermin',[OPEN,{'do':'set','target':'MerminYes','value':'true'},{'do':'set','target':'MerminTemperature','value':'3000'},
              {'do':'save','file':str(W/'a.inp')},OPEN,{'do':'save','file':str(W/'b.inp')}])
a,b=(W/'a.inp').read_text(),(W/'b.inp').read_text()
check('Mermin set on the SCF tab is saved',bool(re.search(r'(?m)^MERMIN ON$',a) and re.search(r'(?m)^TEMPERATURE 3000',a)),a)
check('opening an input without MERMIN leaves Mermin off',not re.search(r'(?m)^MERMIN ON$',b),b)

run('radial',[OPEN,{'do':'click','target':'text:Theory','modal':'accept','modal_set':{'TheoryGridRadial':'EULER-MACLAURIN'}},{'do':'save','file':str(W/'r.inp')}])
check('radial grid set in Theory is saved',bool(re.search(r'(?m)^GRID_RADIAL EULER-MACLAURIN$',(W/'r.inp').read_text())),(W/'r.inp').read_text())

run('off',[{'do':'open','file':str(W/'a.inp')},{'do':'set','target':'MerminYes','value':'false'},{'do':'save','file':str(W/'d.inp')}])
d=(W/'d.inp').read_text()
check('switching Mermin off leaves no key that turns it back on',not re.search(r'(?m)^(MERMIN ON|MERMIN_ENSEMBLE|SPIN_CONSTRAINT)',d),d)

for epc in ('BN','BN-GGA'):
    (W/'e.inp').write_text((W/'w.inp').read_text().replace('OUTPUT w',f'EPC {epc}\nOUTPUT w'))
    run('epc',[{'do':'open','file':str(W/'e.inp')},{'do':'click','target':'text:Theory','modal':'accept'},{'do':'save','file':str(W/'f.inp')}])
    e=(W/'f.inp').read_text(); check(f'accepting Theory keeps EPC {epc}',f'EPC {epc}\n' in e,e)

run('freq',[OPEN]+SCF+[{'do':'set','target':'FreqStep','value':'0.01'},{'do':'set','target':'FreqTemperature','value':'350'},
    {'do':'click','target':'FreqCompute','ms':2000},{'do':'save','file':str(W/'c.inp')}])
c=(W/'c.inp').read_text()
check('frequency and thermo settings are saved',all(re.search(p,c,re.M) for p in (r'^FREQUENCY ON$',r'^FREQ_STEP 0\.01$',r'^THERMO ON$',r'^THERMO_T 350')),c)

run('buttons',[OPEN,{'do':'wait','ms':600},{'do':'dump','file':str(W/'idle.json')}]+SCF+
    [{'do':'dump','file':str(W/'ready.json')},{'do':'click','target':'PropEvaluate','ms':500},{'do':'dump','file':str(W/'prop.json')}])
def enabled(f,text): return [x['enabled'] for x in dump(f) if x['class'] in ('QPushButton','QToolButton') and x['text']==text]
run_btn=lambda f:[x['enabled'] for x in dump(f) if x['name']=='AngularRun']
check('Angular disabled without SCF',run_btn('idle.json')==[False],run_btn('idle.json'))
# hoja Angular: exactamente un nucleo clasico; agua no, un atomo si
check('Angular stays disabled with three classical nuclei',run_btn('ready.json')==[False],run_btn('ready.json'))
(W/'o.xyz').write_text('1\no\nO 0 0 0\n')
(W/'o.inp').write_text((W/'w.inp').read_text().replace('water.xyz','o.xyz'))
run('atom',[{'do':'open','file':str(W/'o.inp')}]+SCF+[{'do':'dump','file':str(W/'atom.json')}])
check('Angular enabled after SCF with one classical nucleus',run_btn('atom.json')==[True],run_btn('atom.json'))
for name,before,after in (('OptStart',False,True),('OptStep',False,True),('OptStop',False,False)):
    got=[[x['enabled'] for x in dump(f) if x['name']==name] for f in ('idle.json','ready.json')]
    check(f'{name} enabled only when it applies',got==[[before],[after]],got)
p=dump('prop.json')
orb=[x.get('value') for x in p if x['name']=='PropOrbital']
line=[i for x in p if x['name']=='PropResult' for i in x['items'] if 'eV' in i]
check('Properties orbital defaults to the HOMO',orb==[5],orb)
check('binding energy number sits next to the label',bool(line) and bool(re.search(r'= -?\d+\.\d+ eV',line[0])),line)

r=run('opt',[OPEN]+SCF+[{'do':'click','target':'OptStep','ms':1000},{'do':'click','target':'OptStep','ms':1000},{'do':'dump','file':str(W/'opt.json')}])
shown={x['key']:x['text'] for x in dump('opt.json') if x.get('key') and x['class']=='QLabel'}
first=float(re.search(r'OPT: cycle=1 .*maxD=(\S+)',r.stdout).group(1))   # paso de cycle 1: lo que el motor juzga en cycle 2
got=shown.get('max_displacement')
check('OPT telemetry displacement is the one the engine judged',got is not None and abs(float(got)-first)<=0.006*first,(got,first))
shutil.rmtree(W,ignore_errors=True)
sys.exit(1 if bad else 0)
