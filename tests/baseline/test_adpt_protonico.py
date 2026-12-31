#!/usr/bin/env python3
"""ADPT del protón (O + 1 o 2 protones cuanticos, Dirac-VWN): energia de remocion del HOMO contra DeltaSCF."""
import os,re,shutil,subprocess,sys,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
W=Path(tempfile.mkdtemp(prefix='agave-adpt-proton-'));HA=27.211386
AD='ADPT ON\nADPT_SPECIES PROTON\nADPT_SPIN ALPHA\nADPT_ORBITALS HOMO\n'
def run(name,pa,pb,adpt=False):
    w=W/name;w.mkdir();shutil.copy(ROOT/'tests/baseline/data/BASIS_ADPT',w/'BASIS');(w/'g.xyz').write_text('1\n\nO 0 0 0\n')
    (w/'job.inp').write_text(f'GEOMETRY XYZ g.xyz\nBASIS ELECTRON DZVP\nQUANTUM_HYDROGENS NONE\nBASIS PROTON PROTON-DZVP\nGAS PROTON ALPHA {pa}\nGAS PROTON BETA {pb}\n'
        f'AUX_BASIS GENERATED\nGRID 75x302\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Dirac-VWN\nREFERENCE U\nTOLERANCE 2e-7\nRESIDUAL_TOLERANCE 1e-7\nMAX_CYCLES 150\n{AD if adpt else ""}OUTPUT res\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'),AGAVE_LANG='en',AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
    out=(lambda r:r.stdout+r.stderr)(subprocess.run([str(EXE),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=1500))
    assert 'SCF FAILED' not in out and 'Certified final matrices: YES' in (w/'res_summary.txt').read_text(),(name,out[-800:])
    e=float(re.findall(r'^Energy: \d+ (\S+)',out,re.M)[-1])
    b=float(re.search(r'HOMO orbital \d+: binding = (\S+) eV',out).group(1)) if adpt else None
    return e,b
J={'p2':(1,1,True),'p1':(1,0,True),'q1':(0,1),'q0':(0,0)}
with ThreadPoolExecutor(3) as ex: R=dict(zip(J,ex.map(lambda k:run(k,*J[k]),J)))
for tag,full,rest in (('2 protones','p2','q1'),('1 proton','p1','q0')):
    ds=(R[rest][0]-R[full][0])*HA;ad=R[full][1]
    print(f'{tag}: ADPT {ad:.4f} eV, DeltaSCF {ds:.4f} eV',flush=True)
    assert abs(ad-ds)<0.01*ds,(tag,ad,ds)                  # medido: 0.002 eV
    assert abs(ds-{'p2':8.151,'p1':18.597}[full])<0.05,ds  # valor medido en pc2
shutil.rmtree(W);print('test_adpt_protonico: PASS')
