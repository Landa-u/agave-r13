#!/usr/bin/env python3
"""Gate U3c-3b: alerts of an unreliable state above the Rendering layers, in the real GUI, headless (Qt offscreen).
Batch writes a UHF .agvchk of linear H3, a doublet with real spin contamination; the GUI runs a real SCF cut at two cycles and a converged one with a tight spin
tolerance, then feeds OPT, Angular, MP2 and G1PP through their real signals, and reads the strip after each."""
import entorno   # config propia
import os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not GUI.exists() or not BATCH.exists(): print('SKIP: binaries not built:',GUI,BATCH); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
JOB=('GEOMETRY XYZ h3.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nSCF Hartree-Fock\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-5\n'
     'DENSITY_TOLERANCE 1e-4\nDIIS ON\nDAMPING OFF\nMAX_CYCLES 120\nQUANTUM_HYDROGENS NONE\n'
     'GAS ELECTRON ALPHA 2\nGAS ELECTRON BETA 1\nREFERENCE U\nMP2 OFF\nOUTPUT result\nEND\n')

w=Path(tempfile.mkdtemp(prefix='agave-gui-alerts-'))
shutil.copy(MC/'BASIS',w/'BASIS')
(w/'h3.xyz').write_text('3\nlinear H3\nH 0.0 0.0 0.0\nH 0.0 0.0 1.6\nH 0.0 0.0 3.2\n')
(w/'job.inp').write_text(JOB)
(w/'g1_propagator_summary.txt').write_text('CERTIFICATION: Warning\n')
(w/'g1_propagator_poles.csv').write_text('route,pole,energy_hartree,residue,character,active_space\nKoopmans,1,-0.5,1.0,ionization,4\n')
(w/'g1_propagator_certification.csv').write_text('route,status\nKoopmans,Warning\n')
env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_LANG='en',AGAVE_BASIS=str(w/'BASIS'))
b=subprocess.run([str(BATCH),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=600)
assert b.returncode==0 and (w/'result.agvchk').exists(),(b.stdout+b.stderr)[-800:]
e=dict(env,QT_QPA_PLATFORM='offscreen',AGAVE_SELFTEST_OPEN=str(w/'job.inp'),AGAVE_SELFTEST_ALERTS=str(w/'result.agvchk'),AGAVE_SELFTEST_ALERTS_G1PP=str(w/'g1'))
if len(sys.argv)>3: e['AGAVE_SELFTEST_ALERTSHOT']=sys.argv[3]
r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=900)
assert r.returncode==0,r.stderr[-800:]
lines=[l for l in r.stderr.splitlines() if l.startswith('ALR ')]
if os.environ.get('ALERTS_DUMP'): print('\n'.join(lines))
shutil.rmtree(w,ignore_errors=True)

said={l.split()[1]:l for l in lines if ' shown ' in l}
def strip(what):   # (shown, [(state, text)]) of one moment
    head,*alerts=said[what].split(' | ')
    assert all('[no reason]' not in a for a in alerts),said[what]   # every alert explains itself in its tooltip
    return head.split()[-1],[(int(a.split(' ',1)[0]),a.split(' ',1)[1]) for a in alerts]
runs=[l for l in lines if l.startswith('ALR run ')]

assert strip('idle')==('0',[]) and strip('loaded')==('0',[]),(said['idle'],said['loaded'])
assert runs[0].split()[3:]==['2','converged','0','during','0'],runs   # the real SCF, cut at two cycles; nothing while it ran
assert strip('halted')==('1',[(2,'SCF not converged (2 cycles)')]),said['halted']
print('A real SCF cut at two cycles leaves one red alert, none while it runs, none before: PASS',flush=True)

assert runs[1].split()[5]=='1' and runs[1].split()[-1]=='0',runs
shown,alerts=strip('contaminated')
assert shown=='1' and len(alerts)==1 and alerts[0][0]==1 and alerts[0][1].startswith('Contaminación de espín ') and alerts[0][1].endswith(' (SCF)'),said['contaminated']
assert 'ALR clicked tab 0' in lines,lines
print('A converged UHF over a tight spin tolerance: the red alert goes, an amber spin contamination one comes; a click opens its Telemetry page: PASS',flush=True)

assert strip('opt-running')==('0',[]),said['opt-running']
assert (2,'OPT not converged (geometry of step 1)') in strip('opt')[1],said['opt']
assert strip('angular-running')==('0',[]),said['angular-running']
assert (2,'Angular terms outside the grid (8 / 10 pass)') in strip('angular')[1],said['angular']
m=strip('mp2')[1]
assert (2,'MP2 not certified') in m and any(s==1 and t.endswith('(referencia MP2)') for s,t in m),said['mp2']
assert (2,'OPT not converged (geometry of step 1)') in m,said['mp2']   # a later run of another method leaves it standing
print('OPT halted, Angular terms outside the grid and MP2 not certified are red, MP2 spin contamination amber; a run clears the strip: PASS',flush=True)

assert strip('g1pp-running')==('0',[]),said['g1pp-running']
assert (1,'G1PP not certified (routes 0/1)') in strip('g1pp')[1],said['g1pp']
assert not any(t.startswith('G1PP') for _,t in strip('g1pp-cancelled')[1]),said['g1pp-cancelled']
print('G1PP graded Warning is amber; a cancelled run publishes no table and leaves no G1PP alert: PASS',flush=True)

assert (1,'MP2 not certified') in strip('mp2-partial')[1],said['mp2-partial']
assert strip('restarted')==('0',[]),said['restarted']   # a task started before the deferred read of the one that ended keeps the strip empty
assert strip('ended')[1]==[a for a in strip('mp2')[1] if 'MP2' not in a[1]],said['ended']   # otro calculo borra el aviso de mp2
assert strip('reloaded')==('0',[]),said['reloaded']   # an .agvchk through the notifications Agave::ReadFile sends drops every stale alert
print('A task restarted before the deferred read shows nothing; an .agvchk loaded over OPT, Angular, MP2 and SCF alerts clears them all: PASS',flush=True)
