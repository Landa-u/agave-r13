#!/usr/bin/env python3
"""SCF_STAGNATION: un intento que oscila pasa al rescate sin agotar MAX_CYCLES; 0 lo apaga."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-estancamiento-'))
def run(name,extra):
    w=WORK/name;w.mkdir()
    shutil.copy(ROOT/'tests/mp2/integration/data/BASIS',w/'BASIS')
    (w/'m.xyz').write_text('4\nH4\nH 0 0 0\nH 0 0 1.5\nH 0 0 3.0\nH 0 0 4.5\n')
    (w/'job.inp').write_text('GEOMETRY XYZ m.xyz\nQUANTUM_HYDROGENS NONE\nBASIS ELECTRON REGRESSION-S\nGAS ELECTRON ALPHA 2\nGAS ELECTRON BETA 2\n'
        'SCF Hartree-Fock\nREFERENCE R\nTOLERANCE 1e-10\nRESIDUAL_TOLERANCE 1e-8\nDENSITY_TOLERANCE 1e-8\nMAX_CYCLES 500\nMP2 OFF\n'
        'DIIS OFF\nMIXING 1.0\n'+extra+'OUTPUT res\nEND\n')
    p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=600)
    return p.stdout+p.stderr
def cut(out):
    """ciclo en que el intento del usuario termino (None si no hubo reintento)"""
    i=out.find('SCF RETRY: user options not certified')
    if i<0: return None
    return int(re.findall(r'^Energy: (\d+) ',out[:i],re.M)[-1])
out=run('def','')
c=cut(out);assert c is not None and 99<=c<=150,(c,out[-800:])            # por defecto: ventana de 100 ciclos, no 500
assert 'certified with LEVEL_SHIFT' in out and 'SCF FAILED' not in out,out[-1500:]
print(f'estancamiento por defecto: el intento del usuario corta en el ciclo {c} y el rescate certifica: PASS',flush=True)
out=run('corta','SCF_STAGNATION 40\n')
c=cut(out);assert c is not None and 39<=c<=60,(c,out[-800:])
print(f'SCF_STAGNATION 40: corta en el ciclo {c}: PASS',flush=True)
out=run('apagado','SCF_STAGNATION 0\n')
assert (cut(out) or 0)>=499,(cut(out),out[-800:])                                # sin corte: agota MAX_CYCLES como antes
print('SCF_STAGNATION 0: agota MAX_CYCLES: PASS',flush=True)
out=run('malo','SCF_STAGNATION -3\n')
assert 'INPUT ERROR' in out or 'SCF_STAGNATION' in out,out[-400:]
print('PASS',flush=True)
shutil.rmtree(WORK)
