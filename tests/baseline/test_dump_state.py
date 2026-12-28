#!/usr/bin/env python3
"""R0.5: JobManager::DumpState (parsed state, no SCF) pins Load's order-dependent semantics
and the full key list, so the registry/serializer gates (R1, R2) have a real oracle."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-dump-'))
ENV=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))

# 1. Every key literal of Load is known: adding/removing one forces updating load_keys.txt (and the registry).
src=(ROOT/'src/JobManager.cpp').read_text()
keys=sorted(set(re.findall(r'strcasecmp\(key,"([A-Z_0-9]+)"\)',src)))
golden=(ROOT/'tests/baseline/load_keys.txt').read_text().split()
assert keys==golden,f'Load keys changed: +{sorted(set(keys)-set(golden))} -{sorted(set(golden)-set(keys))}'
print(f'Load key list pinned ({len(keys)} literals): PASS')

n=[0]
def dump(body):
    n[0]+=1; w=WORK/str(n[0]); w.mkdir()
    shutil.copy(ROOT/'tests/mp2/multicomponent/data/BASIS',w/'BASIS')
    (w/'mol.xyz').write_text('2\nH2\nH 0 0 0\nH 0 0 0.74\n')
    (w/'job.inp').write_text('BASIS ELECTRON MINIMAL-MC-MP2\nQUANTUM_HYDROGENS NONE\n'+body+'\nEND\n')
    r=subprocess.run([str(EXE),'job.inp','--dump-state'],cwd=w,env=dict(ENV,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=120)
    assert r.returncode==0,r.stderr[-1500:]
    return dict(l.split(' = ',1) for l in r.stdout.splitlines() if ' = ' in l)
G='GEOMETRY XYZ mol.xyz\n'
S='SCAN_DISTANCE 1 2 0.7 0.9 3'

assert dump(G+S+'\nOPT OFF')['opt'].startswith('OFF') and 'scan.0' in dump(G+S+'\nOPT OFF')
assert dump(G+'OPT OFF\n'+S)['opt'].startswith('ON')          # last write wins
assert dump(G+'RTADFT OFF\nRT_STEPS 5')['rt'].startswith('ON 5')
assert dump(G+'RT_STEPS 5\nRTADFT OFF')['rt'].startswith('OFF 5')
assert dump(G+'DAMPING NO')['scf.fock_damping']=='ON'         # only OFF/FALSE/0 switch it off
assert dump(G+'DAMPING OFF')['scf.fock_damping']=='OFF'
assert dump(G+'SCREENING OFF\nSCREENING_TOLERANCE 1e-9')['scf.screening'].startswith('ON')   # tolerance re-enables screening
assert dump(G+'SCREENING_TOLERANCE 1e-9\nSCREENING OFF')['scf.screening'].startswith('OFF')
assert dump(G+'MIXING 5')['scf.mixing']=='1'                  # setter clips silently to [0,1]
assert dump('GAS ELECTRON ALPHA 3\n'+G).get('species.0','').split()[-2:]==['1','1']   # GEOMETRY resets GAS
assert dump(G+'GAS ELECTRON ALPHA 3\nGAS ELECTRON BETA 1').get('species.0','').split()[-2:]==['3','1']
assert dump(G+'MAXCYCLES 7\nMAX_CYCLES 9')['scf.max_cycles']=='9'   # repeated keys: last wins
print('Load order-dependent semantics (OPT/SCAN, RT, DAMPING, SCREENING, GEOMETRY/GAS, clipping, repeats): PASS')

# R2: malformed values invalidate the input (a value cut off at end of file used to be accepted, uninitialized).
def valid(text):
    n[0]+=1; w=WORK/str(n[0]); w.mkdir()
    shutil.copy(ROOT/'tests/mp2/multicomponent/data/BASIS',w/'BASIS'); (w/'mol.xyz').write_text('2\nH2\nH 0 0 0\nH 0 0 0.74\n')
    (w/'job.inp').write_text(text)
    r=subprocess.run([str(EXE),'job.inp','--dump-state'],cwd=w,env=dict(ENV,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=120)
    return 'input_valid = ON' in r.stdout
B='BASIS ELECTRON MINIMAL-MC-MP2\nQUANTUM_HYDROGENS NONE\n'+G
assert valid(B+'MIXING 0.5\n')
assert not valid(B+'MIXING')                 # truncated at end of file, no END
assert not valid(B+'MIXING\nEND\n')          # END read as the value
assert not valid(B+'MIXING abc\n')
assert not valid(B+'MIXING 0.5x\n')          # leftover text
assert not valid(B+'FOO 1\n')
assert valid(B+'OPT\n') and valid(B+'CHEMICAL_POTENTIAL 0.1\n')   # optional values still optional
print('Load rejects truncated, non-numeric and trailing values: PASS')
