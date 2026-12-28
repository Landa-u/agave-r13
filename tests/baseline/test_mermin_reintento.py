#!/usr/bin/env python3
"""Mermin sin certificar: reintenta, se queda con el menor Phi certificado y no toca las opciones; sin rescate falla igual."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-mermin-reintento-'))
def run(name,extra):
    w=WORK/name;w.mkdir();shutil.copy(ROOT/'tests/baseline/data/BASIS_ADPT',w/'BASIS')
    (w/'m.xyz').write_text('2\nx\nO 0 0 0\nH 0 0 0.97\n')
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\nAUX_BASIS GENERATED\nGRID 75x302\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 4\nSCF Dirac-VWN\nREFERENCE U\nTOLERANCE 1e-8\n{extra}MERMIN ON\nTEMPERATURE 10\nOUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=900)
    return r.stdout+r.stderr,(w/'res_summary.txt').read_text()
def last(out): m=re.findall(r'^Energy: \d+ .*?\s(?:A|Omega)=(\S+) .*?certify=(\S+)',out,re.M)[-1];return float(m[0]),m[1]
# (a) con las opciones del usuario no certifica en 100 ciclos; un reintento si
out,res=run('rescate','MAX_CYCLES 100\n')
assert 'user options not certified' in out and 'SCF FAILED' not in out,out[-2000:]
assert 'certified with DIIS OFF' in out and 'CONVERGED AND CERTIFIED' in res,res
phi,cert=last(out);assert cert=='passed' and abs(phi+75.1861112)<1e-5,(phi,cert)
assert 'DIIS: enabled start=3' in res and 'SCF retry configuration: DIIS OFF' in res,res
print(f'OH 10 K rescatado con DIIS OFF, Phi={phi:.9f}: PASS',flush=True)
# (b) tope bajo: sin rescate, falla como antes; SMEAR se avisa como ignorado
out,res=run('falla','SMEAR 0.001\nMAX_CYCLES 5\n')
assert 'SCF FAILED: Maximum number of SCF cycles reached' in out and 'SCF RETRY' not in out,out[-2000:]
assert 'SMEAR is ignored' in out and 'SMEAR ignored' in res and 'Status: FAILED' in res,res
print('tope bajo: SCF FAILED sin reintento, SMEAR ignorado: PASS',flush=True)
# (c) si certifica a la primera no hay reintento
out,res=run('directo','DIIS OFF\nMAX_CYCLES 100\n')
assert 'SCF RETRY' not in out and 'SCF retry' not in res and 'CONVERGED AND CERTIFIED' in res,out[-2000:]
print('certificado directo sin reintento: PASS')
shutil.rmtree(WORK)
