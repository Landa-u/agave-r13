#!/usr/bin/env python3
"""RFO y P-RFO en internas: el minimo RFO coincide con BFGS; la inversion de NH3 da el mismo TS (un autovalor negativo)
desde una geometria casi plana (las otras rutas en test_ts_rutas); PRFO desde un minimo no se acepta."""
import os,re,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
BASIS=os.environ.get('AGAVE_BASIS') or str(ROOT.parents[1]/'Nagual/BASIS')
WORK=Path(tempfile.mkdtemp(prefix='agave-ts-'))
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
a=last(run('bfgs',start,'OPT_METHOD BFGS'));b=last(run('rfo',start,'OPT_METHOD RFO'))
assert abs(a-b)<2e-6,(a,b)
print(f'RFO = BFGS en el minimo de NH3 ({b:.8f}): PASS',flush=True)
ts=last(run('prfo',nh3(0.03,-0.07),'OPT_METHOD PRFO'))
assert ts>a+1e-3,(ts,a)
print(f'P-RFO: TS plano {ts:.8f}, barrera {(ts-a)*1000:.3f} mEh: PASS',flush=True)
# fuerza por debajo del umbral pero curvatura equivocada: no se llama TS
out=run('wrong',start,'OPT_METHOD PRFO\nOPT_HESSIAN FISCHER\nOPT_MAX_FORCE 0.5\nOPT_RMS_FORCE 0.5')
assert 'force_converged_wrong_curvature' in out and 'OPT STATUS: CONVERGED' not in out,out[-1500:]
print('PRFO sin curvatura negativa: rechazado: PASS',flush=True)
