#!/usr/bin/env python3
"""H6 HF: si el mejor intento sin certificar es intermedio, el estado final es ese y no el del usuario."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
w=Path(tempfile.mkdtemp(prefix='agave-intermedio-'))
shutil.copy(ROOT/'tests/mp2/integration/data/BASIS',w/'BASIS')
(w/'m.xyz').write_text('6\nH6\n'+''.join(f'H 0 0 {2.0*i}\n' for i in range(6)))
(w/'job.inp').write_text('GEOMETRY XYZ m.xyz\nQUANTUM_HYDROGENS NONE\nBASIS ELECTRON REGRESSION-S\nGAS ELECTRON ALPHA 3\nGAS ELECTRON BETA 3\n'
    'SCF Hartree-Fock\nREFERENCE R\nTOLERANCE 1e-30\nRESIDUAL_TOLERANCE 1e-8\nDENSITY_TOLERANCE 1e-8\nMAX_CYCLES 100\nSCF_STAGNATION 30\nMP2 OFF\n'
    'DIIS OFF\nMIXING 1.0\nOUTPUT res\nEND\n')
p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_LANG='en',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=120)
out=p.stdout+p.stderr
att=[float(x) for x in re.findall(r'^SCF RETRY: .*not certified.*, E=(-?\d+\.\d+)',out,re.M)]
final=float(re.search(r'Final energy: (-?\d+\.\d+)',(w/'res_summary.txt').read_text()).group(1))
assert 'SCF FAILED' in out and len(att)>=4,(att,out[-1500:])
best=min(att[:4]);assert best<att[3]-1e-3 and best<att[0]-1e-3,att   # el caso sigue siendo intermedio
assert abs(final-best)<1e-6,(final,att)
shutil.rmtree(w);print(f'estado final {final:.8f} = mejor intento, intermedio: PASS')
