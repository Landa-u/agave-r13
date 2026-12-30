#!/usr/bin/env python3
"""C2 ADFT: si ningun intento del rescate certifica, el estado final es el de menor Phi, no el del usuario."""
import os,re,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
w=Path(tempfile.mkdtemp(prefix='agave-mejor-'))
(w/'m.xyz').write_text('2\nC2\nC 0 0 0\nC 0 0 1.243\n')
(w/'job.inp').write_text('GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 6\nGAS ELECTRON BETA 6\n'
    'AUX_BASIS GENERATED\nGRID 75x302\nSCF Dirac-VWN\nREFERENCE R\nTOLERANCE 1e-8\nMAX_CYCLES 500\nSCF_RESCUE ON\nOUTPUT res\nEND\n')
p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_BASIS=str(ROOT/'data/BASIS')),text=True,capture_output=True,timeout=900)
out=p.stdout+p.stderr
att=[];skip=False
for l in out.splitlines():
    if 'rejected' in l: skip=True; continue
    m=re.search(r'SCF RETRY: .*(?:not certified|certified)[^E]*E=(-?\d+\.\d+)',l)
    if m:
        if not skip: att.append(float(m.group(1)))
        skip=False
assert len(att)>=2,out[-1500:]
final=float(re.search(r'Final energy: (-?\d+\.\d+)',(w/'res_summary.txt').read_text()).group(1))
assert final<=min(att)+1e-6,(final,att)          # nunca peor que el mejor intento
assert final<att[0]-1e-3,(final,att)             # y no el del usuario
state='certificado' if 'SCF FAILED' not in out else 'no certificado'
print(f'estado final {final:.8f} <= mejor intento {min(att):.8f} ({state}): PASS')
