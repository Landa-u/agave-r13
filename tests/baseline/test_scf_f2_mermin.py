#!/usr/bin/env python3
"""F2 ADFT con Mermin (500 y 1500 K): certifica sin rescate; la energia no depende de los hilos."""
import os,re,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
W=Path(tempfile.mkdtemp(prefix='agave-f2-mermin-'))
def run(T,h):
    w=W/f'T{T}_h{h}';w.mkdir()
    (w/'m.xyz').write_text('2\nF2\nF 0 0 0\nF 0 0 1.412\n')
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 9\nGAS ELECTRON BETA 9\n'
        f'AUX_BASIS GENERATED\nGRID 75x302\nSCF Dirac-VWN\nREFERENCE R\nTOLERANCE 1e-8\nMAX_CYCLES 500\nMERMIN ON\nTEMPERATURE {T}\nOUTPUT res\nEND\n')
    p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS=str(h),AGAVE_BASIS=str(ROOT/'data/BASIS')),text=True,capture_output=True,timeout=900)
    out=p.stdout+p.stderr
    assert 'SCF RETRY' not in out and 'SCF FAILED' not in out,out[-1500:]    # sin rescate
    assert re.findall(r'^Energy: \d+ .*?certify=(\S+)',out,re.M)[-1]=='passed',out[-1500:]
    n=len(re.findall(r'^Energy: ',out,re.M));assert n<=100,n    # medido 9-53 segun los hilos
    return float(re.search(r'Final energy: (-?\d+\.\d+)',(w/'res_summary.txt').read_text()).group(1))
ref={500:-198.30427008,1500:-198.30426931}
for T in (500,1500):
    e=[run(T,h) for h in (1,2,3)]
    assert max(e)-min(e)<1e-6,(T,e)           # igual con 1, 2 y 3 hilos
    assert abs(e[0]-ref[T])<1e-5,(T,e[0])     # valor medido en pc2
    print(f'F2 Mermin {T} K: E={e[0]:.8f}, 1/2/3 hilos coinciden, sin rescate: PASS',flush=True)
