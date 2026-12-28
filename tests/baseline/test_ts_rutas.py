#!/usr/bin/env python3
"""SCAN_TS y DHS llegan al TS de la inversion de NH3 que da P-RFO (test_ts)."""
import os,re,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
BASIS=os.environ.get('AGAVE_BASIS') or str(ROOT.parents[1]/'Nagual/BASIS')
WORK=Path(tempfile.mkdtemp(prefix='agave-ts-rutas-'))
def nh3(z,h): return f'4\nn\nN 0 0 {z}\nH 0 0.95 {h}\nH 0.823 -0.475 {h}\nH -0.823 -0.475 {h}\n'
def run(name,xyz,extra,product=None):
    w=WORK/name;w.mkdir();(w/'m.xyz').write_text(xyz)
    if product: (w/'p.xyz').write_text(product)
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON STO-3G\nAUX_BASIS GENERATED\nGRID 75x302\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Dirac-VWN\nREFERENCE R\nTOLERANCE 1e-8\nOPT ON\n{extra}\nOUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='8',AGAVE_BASIS=BASIS),text=True,capture_output=True,timeout=1800)
    return r.stdout+r.stderr
def last(out):
    assert 'OPT STATUS: CONVERGED' in out,out[-1500:]
    return float(re.findall(r'OPT: cycle=\d+ E=(\S+)',out)[-1])
start=nh3(0.11,-0.26)
start=nh3(0.11,-0.26)
ts=-55.29041645   # P-RFO, test_ts
out=run('scan',start,'SCAN_DIHEDRAL 1 2 3 4 38 -38 3\nSCAN_TS ON')
assert 'SCAN TS: guess point=2' in out and abs(last(out)-ts)<1e-5,out[-1500:]
print('SCAN_TS llega al mismo TS: PASS',flush=True)
out=run('dhs',start,'DHS_PRODUCT p.xyz',nh3(-0.11,0.26))
assert 'DHS: COMPLETED' in out and abs(last(out)-ts)<1e-5,out[-1500:]
print('DHS llega al mismo TS: PASS',flush=True)
