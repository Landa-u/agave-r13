#!/usr/bin/env python3
"""Mermin frio con pi a medio llenar (OH): estado bajo, o alto con aviso; el shift llega al bajo; sin rescate falla igual."""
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
BAJO,ALTO,AVISO=-75.1861112,-75.1855280,'SCF WARNING: near-degenerate orbitals'
# (a) certificar a la primera depende del redondeo: vale el estado bajo, o el alto solo con aviso
out,res=run('rescate','MAX_CYCLES 100\n')
assert 'SCF FAILED' not in out and 'CONVERGED AND CERTIFIED' in res and 'DIIS: enabled start=3' in res,out[-2000:]
phi,cert=last(out);assert cert=='passed',cert
if abs(phi-BAJO)<1e-5: assert AVISO not in res,res
else: assert abs(phi-ALTO)<1e-5 and AVISO in out and AVISO in res,(phi,res)
if 'SCF RETRY' in out: assert abs(phi-BAJO)<1e-5 and 'user options unchanged' in out,phi
print(f'OH 10 K, Phi={phi:.9f}, {"rescatado" if "SCF RETRY" in out else "directo"}, {"con" if AVISO in res else "sin"} aviso: PASS',flush=True)
# (a2) lo que recomienda el aviso llega al estado bajo
out,res=run('shift','LEVEL_SHIFT 0.2\nMAX_CYCLES 100\n')
phi,cert=last(out);assert cert=='passed' and abs(phi-BAJO)<1e-5 and AVISO not in res,(phi,cert,res)
print(f'OH 10 K con LEVEL_SHIFT 0.2, Phi={phi:.9f}: PASS',flush=True)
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
