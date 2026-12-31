#!/usr/bin/env python3
"""C2 ADFT con Mermin (500 y 1500 K): certifica sin rescate y no depende de los hilos."""
import os,re,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
W=Path(tempfile.mkdtemp(prefix='agave-c2-mermin-'))
def run(T,h):
    w=W/f'T{T}_h{h}';w.mkdir()
    (w/'m.xyz').write_text('2\nC2\nC 0 0 0\nC 0 0 1.243\n')
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 6\nGAS ELECTRON BETA 6\n'
        f'AUX_BASIS GENERATED\nGRID 75x302\nSCF Dirac-VWN\nREFERENCE R\nTOLERANCE 1e-8\nMAX_CYCLES 500\nMERMIN ON\nTEMPERATURE {T}\nOUTPUT res\nEND\n')
    p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS=str(h),AGAVE_BASIS=str(ROOT/'data/BASIS')),text=True,capture_output=True,timeout=900)
    out=p.stdout+p.stderr
    assert 'SCF RETRY' not in out and 'SCF FAILED' not in out,out[-1500:]    # sin rescate
    assert re.findall(r'^Energy: \d+ .*?certify=(\S+)',out,re.M)[-1]=='passed',out[-1500:]
    return float(re.search(r'Final energy: (-?\d+\.\d+)',(w/'res_summary.txt').read_text()).group(1))
ref={500:-75.18278,1500:-75.18038}
for T in (500,1500):
    a,b=run(T,2),run(T,3)
    assert abs(a-b)<1e-6,(T,a,b)              # igual con 2 y 3 hilos
    assert abs(a-ref[T])<2e-4,(T,a)           # valor medido en pc2
    print(f'C2 Mermin {T} K: E={a:.6f}, 2 y 3 hilos coinciden, sin rescate: PASS',flush=True)
