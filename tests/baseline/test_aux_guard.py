#!/usr/bin/env python3
"""AUX_BASIS con un AUXIS en formato deMon2k: error claro, sin NaN."""
import os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
w=Path(tempfile.mkdtemp(prefix='agave-aux-guard-'));DATA=ROOT/'tests/mp2/multicomponent/data'
shutil.copy(DATA/'BASIS',w/'BASIS');shutil.copy(DATA/'water.xyz',w/'water.xyz')
(w/'AUXIS').write_text('#\n# A2-DZVP LDF AUXILIARY FUNCTION SETS\n#\nA-HYDROGEN HYDROGEN H (4) (A2-DZVP) (A2)\n    1\n    4   0\n       45.0\n        7.5\n        1.5\n        0.3\n')
(w/'job.inp').write_text('GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nAUX_BASIS A2\nGRID 75x302\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Dirac-VWN\nMAX_CYCLES 20\nOUTPUT res\nEND\n')
r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'),AGAVE_AUXIS=str(w/'AUXIS')),text=True,capture_output=True,timeout=120)
t=r.stdout+r.stderr
assert 'deMon2k AUXIS format, which is not supported' in t,t[-800:]
assert 'nan' not in t.lower(),'NaN en la salida'
print('AUX_BASIS en formato deMon2k: error claro, sin NaN: PASS',flush=True)
