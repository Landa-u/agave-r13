#!/usr/bin/env python3
"""Gate U3b-3d-2b: the Fock-space selector of the G1PP page in the real GUI, headless (Qt offscreen).
Real clicks on kets and chips choose initial states and exits; the selector writes INITIAL_MULTIPLETS and
PROPAGATOR_ROUTE blocks that batch accepts and Go runs."""
import entorno   # config propia
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not GUI.exists(): print('SKIP: GUI binary not built:',GUI); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
w=Path(tempfile.mkdtemp(prefix='agave-gui-fock-'))
for f in ('BASIS','oxygen.xyz'): shutil.copy(MC/f,w/f)
base=(ROOT/'tests/propagator/data/h2o_h3o_propagator.inp').read_text().replace('OUTPUT h2o_h3o_propagator','OUTPUT res')
base,n=re.subn(r'INITIAL_MS_COMPONENTS\s+ALL','INITIAL_MS_COMPONENTS MAXIMUM',base); assert n==1   # a form the selector does not write
(w/'in.inp').write_text(base)
CLOSED,EXIT='|↑↓0000⟩','|↑↓↑000⟩'                        # 2 protons in orbital 1; the same plus an alpha in orbital 2
STEPS=['Clear','Go',f'press:{EXIT}:',f'press:{CLOSED}:',f'press:{EXIT}:D','Both','Removal','Addition','orbitals:2','orbitals:3']
env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_LANG='en',QT_QPA_PLATFORM='offscreen',AGAVE_BASIS=str(w/'BASIS'),AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'),
         AGAVE_SELFTEST_OPEN=str(w/'in.inp'),AGAVE_SELFTEST_SAVE=str(w/'saved.inp'),AGAVE_SELFTEST_G1PANEL='CI_LEVEL=PROTON_CI',AGAVE_SELFTEST_FOCK=';'.join(STEPS))
r=subprocess.run([str(GUI)],cwd=w,env=env,text=True,capture_output=True,timeout=900)
assert r.returncode==0,r.stderr[-800:]
f={}
for l in r.stderr.splitlines():
    if not l.startswith('FOCK '): continue
    if l.startswith('FOCK Go | '): nothing=l[10:]; continue
    step,shown,status=l[5:].split(' | ')
    f[step]=(dict(re.findall(r'(columns|kets|orbitals|initial|exits|arrows|run) (\S+)',shown)),status)
assert set(f)==set(STEPS)-{'Go'}|{'start'} and 'refused' not in r.stderr,r.stderr[-800:]
num=lambda step,key: int(f[step][0][key])

s=f['start'][0]
assert (s['columns'],s['kets'],s['orbitals'])==('2,3','15,20','3'),s            # C(6,2) and C(6,3) kets of 3 spatial orbitals
assert num('start','initial')==12,s                                           # MAXIMUM: 9 singlet chips at Ms 0, 3 triplet at Ms +1
print('Opens on what the input would run: PASS',flush=True)

assert num('Clear','initial')==0 and num('Clear','arrows')==0 and 'ALL, BOTH, AUTO and AUTO' in f['Clear'][1],f['Clear']
assert 'Nothing is selected' in nothing,nothing                                # Go refuses before asking for a reference
assert 'initial state' in f[f'press:{EXIT}:'][1] and num(f'press:{EXIT}:','exits')==0,f[f'press:{EXIT}:']
a,b=f'press:{CLOSED}:',f'press:{EXIT}:D'
assert num(a,'initial')==9 and num(a,'exits')>0 and num(a,'run')==num(a,'arrows')>0,f[a]   # the ket lights its sector and multiplet
assert num(b,'initial')==9 and 0<num(b,'exits')<num(a,'exits') and num(b,'run')<num(b,'arrows')==num(a,'arrows'),f[b]
print('Clear, Go with nothing chosen is refused, an exit without an initial state is refused, a ket lights its multiplet, a chip drops one exit: PASS',flush=True)

assert f['Both'][0]['columns']=='1,2,3' and f['Removal'][0]['columns']=='2,1' and f['Addition'][0]['columns']=='2,3',f
assert f['orbitals:2'][0]['kets']=='6,4' and f['orbitals:3'][0]['kets']=='15,20',f
assert f['orbitals:3'][0]==f[b][0],(f['orbitals:3'],f[b])                      # the choice survives the round trip
print('Addition / Removal / Both and the orbital count redraw the columns and keep the choice: PASS',flush=True)

saved=(w/'saved.inp').read_text()
block=re.search(r'(?s)PROPAGATOR \{(.*?)\}',saved).group(1)
for k,v in {'INITIAL_MULTIPLETS':'SINGLET','INITIAL_MS_COMPONENTS':'ALL','PROCESS':'ADDITION','ACTIVE_PROTON_ORBITALS':'3'}.items():
    assert re.search(rf'(?m)^\s*{k}\s+{v}\s*(#.*)?$',block),(k,block)
routes=re.findall(r'(?s)PROPAGATOR_ROUTE \{(.*?)\}',saved)
assert len(routes)==1 and 'PARTICLE_SPIN ALPHA' in routes[0] and 'ENABLE NO' in routes[0],routes   # the beta route runs in full: no block
print('The selection is written as INITIAL_MULTIPLETS and one PROPAGATOR_ROUTE block: PASS',flush=True)
if BATCH.exists():
    p=subprocess.run([str(BATCH),'saved.inp','--dump-state'],cwd=w,env=env,text=True,capture_output=True,timeout=300)
    assert p.returncode==0 and 'INPUT ERROR' not in p.stderr,p.stderr[-600:]
    print('Batch reads the saved input: PASS',flush=True)
done=[l for l in r.stderr.splitlines() if l.startswith('G1P done')]
assert done and re.search(r'G1PP: (Certified|Warning) ',done[0]),done
print('Go runs the selection: PASS',flush=True)
