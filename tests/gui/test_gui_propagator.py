#!/usr/bin/env python3
"""Gate U3b-3d-2: the G1PP page of Properties in the real GUI, headless (Qt offscreen).
Its editors write the PROPAGATOR block, Go runs the propagator on a converged reference, Stop cancels it."""
import entorno   # config propia
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not GUI.exists(): print('SKIP: GUI binary not built:',GUI); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
w=Path(tempfile.mkdtemp(prefix='agave-gui-g1pp-'))
for f in ('BASIS','oxygen.xyz'): shutil.copy(MC/f,w/f)
base=(ROOT/'tests/propagator/data/h2o_h3o_propagator.inp').read_text().replace('OUTPUT h2o_h3o_propagator','OUTPUT res')
(w/'in.inp').write_text(re.sub(r'(?s)PROPAGATOR \{.*?\}\n','',base))          # no block: the page must create it
SET={'ENABLE':'YES','CI_LEVEL':'PROTON_CI','MOLECULE':'H2O','INITIAL_PARTICLES':'2',
     'ETA_SCAN':'YES','ACTIVE_SPACE_SCAN':'YES','POLE_TOL':'2e-8'}
env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_LANG='en',QT_QPA_PLATFORM='offscreen',AGAVE_BASIS=str(w/'BASIS'),AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'),
         AGAVE_SELFTEST_OPEN=str(w/'in.inp'),AGAVE_SELFTEST_SAVE=str(w/'saved.inp'),AGAVE_SELFTEST_G1PANEL=';'.join(f'{k}={v}' for k,v in SET.items()),
         AGAVE_SELFTEST_FOCK='Both')   # PROCESS belongs to the Fock selector (gate U3b-3d-2b)
r=subprocess.run([str(GUI)],cwd=w,env=env,text=True,capture_output=True,timeout=900)
assert r.returncode==0,r.stderr[-800:]
g={l.split(' | ')[0].split()[1]:l.split(' | ')[1:] for l in r.stderr.splitlines() if l.startswith('G1P ') and ' | ' in l}
one={m.group(1):m.group(2) for m in re.finditer(r'(?m)^G1P (editors|bad-kept|scf|fock-locked|telemetry rows) (.+)$',r.stderr)}
assert 'no editor' not in r.stderr and one['editors']=='33',one                    # every key but ENABLE (the toggle), the 7 of the Fock selector and the 9 thresholds of Post-SCF
assert g['idle'][1]=='go 1 stop 0 save 0',g['idle']
print('G1PP page: one editor per PROPAGATOR key that is not a threshold, idle keys: PASS',flush=True)

saved=(w/'saved.inp').read_text()
block=re.search(r'(?s)PROPAGATOR \{(.*?)\}',saved).group(1)
for k,v in dict(SET,PROCESS='BOTH').items(): assert re.search(rf'(?m)^\s*{k} {re.escape(v)}\s*$',block),(k,block)
assert 'must be' in g['bad'][0] or 'ETA' in g['bad'][0],g['bad']               # batch's own message
assert float(one['bad-kept'])==0.02 and 'ETA -1' not in saved,(one,block)
print('Editors write the PROPAGATOR block; a bad value is refused and the editor goes back: PASS',flush=True)
if BATCH.exists():                                                                 # the block the page wrote is one batch accepts
    p=subprocess.run([str(BATCH),'saved.inp','--dump-state'],cwd=w,env=env,text=True,capture_output=True,timeout=300)
    assert p.returncode==0 and 'INPUT ERROR' not in p.stderr,p.stderr[-600:]
    print('Batch reads the saved input: PASS',flush=True)

assert 'Converge' in g['no-scf'][0] and g['no-scf'][1]=='go 1 stop 0 save 0',g['no-scf']
assert one['scf']=='1',one
assert g['running'][1]=='go 0 stop 1 save 0' and one['fock-locked']=='1',(g['running'],one)
assert g['stopped'][0]=='G1PP: CANCELLED' and g['stopped'][1]=='go 1 stop 0 save 0',g['stopped']
assert re.match(r'G1PP: (Certified|Warning)$',g['done'][0]) and g['done'][1]=='go 1 stop 0 save 1',g['done']
assert int(one['telemetry rows'])>0,one
print('Go needs a converged reference; Stop cancels (nothing to save); a finished run can be saved and reaches Telemetry: PASS',flush=True)

# Gate U3b-3d-3: Telemetry follows the run live, empties on Stop and fills from an .agvchk
L={l.split()[1]:l for l in r.stderr.splitlines() if l.startswith('G1L ')}
assert 'G1Open' not in r.stderr and set(L)=={'live','saved','stopped','reopened'},L
m=re.match(r'G1L live rows (\d+) graded (\d+) current (\d) final rows (\d+) \|(.*) \| (.+)$',L['live'])
assert m and int(m.group(1))>0 and m.group(2)=='0' and m.group(3)=='1' and int(m.group(4))==int(one['telemetry rows']),L['live']   # poles before the end, routes graded only at the end
assert m.group(5).split()==['MODEL=done','FCI_SECTOR=done','SUM_RULES=done','ETA_SCAN=done','ACTIVE_SPACE=done'] and m.group(6) in ('CERTIFIED','PARTIAL','NOT CERTIFIED'),L['live']
assert L['saved']=='G1L saved 1',L['saved']
assert L['stopped'].startswith('G1L stopped rows 0 |') and L['stopped'].endswith('| G1PP: CANCELLED') and 'done' not in L['stopped'] and 'current' not in L['stopped'],L['stopped']
assert re.match(r'G1L reopened 1 rows \d+ same 1 \| (CERTIFIED|PARTIAL|NOT CERTIFIED)$',L['reopened']) and L['reopened'].rsplit('| ',1)[1]==m.group(6),L['reopened']
print('Telemetry: stage bar and pole rows while the run goes, routes graded at the end; Stop empties it (CANCELLED); an .agvchk fills it again with the same verdict: PASS',flush=True)
