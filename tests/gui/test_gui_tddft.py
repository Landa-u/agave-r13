#!/usr/bin/env python3
"""TD-DFT en la GUI: calcula en su hilo, Telemetry lo lee, el visor dibuja las densidades y el batch repite las energias.
Con TDDFT_SHOTS=<carpeta> deja capturas."""
import sys; sys.path.insert(0,__file__.rsplit("/",1)[0])
import csv,os,re,shutil,subprocess
from pathlib import Path
import recorrido_lib as L

def st(t,v): return {'do':'set','target':t,'value':v}
def click(t,**kw): return {'do':'click','target':t,**kw}
def dump(n): return {'do':'dump','file':'{W}/%s.json'%n}
def wait(text): return {'do':'waitfor','target':'TdStatus','contains':text,'timeout':120000}
def scroll(t): return {'do':'scroll','target':t}
shots=os.environ.get('TDDFT_SHOTS')
def shot(n,t=''): return [{'do':'shot','target':t,'file':'%s/%s.png'%(shots,n)}] if shots else []

tab=[{'do':'tab','target':'MethodTabs','text':'TD-DFT'}]
r=L.Run('dft',tab+[dump('idle'),st('TdNStates','6'),click('TdStart'),wait('Certified'),{'do':'wait','ms':1000},dump('done'),
  {'do':'resize','w':1600,'h':1000},*shot('method','TdPage'),*shot('telemetry','TdResults'),
  {'do':'select','item':'TRANSITION DENSITY'},st('PlotOrbital','3'),click('PlotBuild',ms=3000,modal_timeout=8000),
  st('ShowTransitionDipole','true'),{'do':'wait','ms':500},dump('rho'),*shot('transition'),
  {'do':'select','item':'DIFFERENCE DENSITY'},click('PlotBuild',ms=3000,modal_timeout=8000),dump('delta'),*shot('difference'),
  st('TdInclude','true'),{'do':'save','file':'{W}/saved.inp'},
  click('TdSave',modal='accept',modal_delay=500),{'do':'wait','ms':500},dump('saved'),
  st('TdTolerance','1e-30'),st('TdApprox','TDA'),click('TdStart'),wait('Not certified'),dump('bad'),*shot('uncertified','TdResults'),
  st('TdTolerance','1e-07'),st('TdSpin','Triplet'),click('TdStart'),wait('Certified'),dump('triplet'),
  st('TdApprox','Casida'),st('TdSpin','Singlet'),st('TdNStates','1000'),click('TdStart'),wait('Certified'),dump('all'),
  # detener: la geometria y el scf quedan bloqueados mientras corre
  st('TdTolerance','1e-30'),click('TdStart',ms=0),dump('running'),click('TdStop',ms=0),wait('Stopped'),dump('stopped')])
assert not r.failed(),r.failed()
assert 'Ready' in r.widget('TdReady','idle')['text'],r.widget('TdReady','idle')
assert r.out.count('TDDFT DAVIDSON iteration')>1
def dumped(n,name): return str(r.widget(name,n))
done=dumped('done','TdStates')
assert 'HOMO→LUMO' in done,done
cert=dumped('done','TdCertification'); assert '✓ met' in cert and '✕' not in cert,cert
assert 'Dirac-VWN' in dumped('done','TdReference')
assert 'of 6 roots' in r.widget('TdProgress','done')['text']
for name in ('TRANSITION DENSITY','DIFFERENCE DENSITY'):
    lo,hi=r.fields(name)[-1]; assert lo<0<hi,(name,lo,hi)
    integral=float(re.findall(r'FIELD \[%s\].*? integral=(\S+)'%name,r.out)[-1]); assert abs(integral)<0.05,(name,integral)
assert 'Transition dipole of state 3' in r.widget('MomentsText','rho')['text']
assert '✕ not converged' in dumped('bad','TdStates') and '✕ not met' in dumped('bad','TdCertification')
assert 'do not absorb' in r.widget('TdSpectrumNote','triplet')['text']
cert=dumped('all','TdCertification'); assert 'missing roots' not in cert and '✕' not in cert and '20 of 20 pairs' in dumped('all','TdReference'),cert
for name,enabled in (('TdStart',False),('TdStop',True),('ScfGo',False)):
    assert r.widget(name,'running')['enabled']==enabled,(name,r.widget(name,'running'))
assert r.widget('ScfGo','stopped')['enabled'] and r.widget('TdStart','stopped')['enabled']
# el .inp guardado repite las energias en batch
inp=(r.w/'saved.inp').read_text()
assert re.search(r'(?m)^TD_NSTATES 6$',inp) and re.search(r'(?m)^TDDFT ON$',inp),inp
saved=sorted(p.name for p in r.w.glob('excitations*'))
assert saved==['excitations_tddft_method.txt','excitations_tddft_spectrum.csv','excitations_tddft_states.csv'],(saved,r.widget('TdStatus','saved'))
BATCH=L.ROOT/'src/build-batch/agave_batch'
if BATCH.exists():
    (r.w/'b.inp').write_text(inp)
    b=subprocess.run([str(BATCH),'b.inp'],cwd=r.w,env=dict(os.environ,AGAVE_BASIS=str(r.w/'BASIS'),OMP_NUM_THREADS='2'),text=True,capture_output=True,timeout=300)
    states=lambda p:[float(x['E_eV']) for x in csv.DictReader(open(p))]
    out=list(r.w.glob('res_tddft_states.csv'))
    assert out,(b.stdout[-1500:],sorted(p.name for p in r.w.iterdir()))
    a,c=states(r.w/'excitations_tddft_states.csv'),states(out[0])
    assert len(a)==len(c)==6 and max(abs(x-y) for x,y in zip(a,c))<1e-4,(a,c)
    print('batch repite las energias')
    # el .agvchk guarda los estados: al reabrirlo se dibuja la misma densidad
    chk=(r.w/'res.agvchk').read_text()
    assert '\nEXCITED ' in chk and '\nENDEXCITED\n' in chk
    again=L.Run('dft',[{'do':'open','file':str(r.w/'res.agvchk')},{'do':'select','item':'TRANSITION DENSITY'},st('PlotOrbital','3'),
      click('PlotBuild',ms=3000,modal_timeout=8000),dump('again'),click('TdSave',modal='accept',modal_delay=500),{'do':'wait','ms':500}],boot=False)
    assert not again.failed(),again.failed()
    peak=lambda run:max(map(abs,run.fields('TRANSITION DENSITY')[-1]))   # el signo del vector propio es libre
    assert abs(peak(again)-peak(r))<1e-3*peak(r),(peak(again),peak(r))
    text=str(again.widget('TdStates','again')); assert 'HOMO→LUMO' in text,text
    text=str(again.widget('TdCertification','again')); assert '✓ met' in text and '✕' not in text,text
    assert 'Dirac-VWN' in str(again.widget('TdReference','again')) and 'Certified' in again.widget('TdRunStatus','again')['text']
    assert (again.w/'excitations_tddft_states.csv').read_bytes()==out[0].read_bytes()
    print('el .agvchk conserva las excitaciones y su tabla')
else: print('SKIP: batch not built')

# rechazo: Hartree-Fock no tiene kernel
h=L.Run('hf',tab+[{'do':'wait','ms':1500},dump('no'),{'do':'open','file':str(r.w/'saved.inp')},{'do':'wait','ms':1500},dump('loaded')])
assert not h.failed(),h.failed()
assert h.widget('TdInclude','loaded')['checked'] and h.widget('TdNStates','loaded')['value']==6,(h.widget('TdInclude','loaded'),h.widget('TdNStates','loaded'))
assert 'ADFT reference' in h.widget('TdReady','no')['text'],h.widget('TdReady','no')
assert not h.widget('TdStart','no')['enabled'],h.widget('TdStart','no')
print('TD-DFT GUI: PASS')
