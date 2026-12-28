#!/usr/bin/env python3
"""NH2 (doblete) con ROKS: gradiente contra diferencias finitas de la energia (HF y VWN, STO-3G) y minimo VWN/DZVP/GEN-A2*
contra deMon2k 6.3.5 (SCFTYPE ROKS): N-H 1.04237 A, H-N-H 102.79 grados, E -55.407524 Eh."""
import math,os,re,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
BASIS=os.environ.get('AGAVE_BASIS') or str(ROOT.parents[1]/'Nagual/BASIS')
WORK=Path(tempfile.mkdtemp(prefix='agave-opt-roks-'))
fd=WORK/'engine_fd'
cmd=['g++','-std=gnu++11','-O2','-fopenmp','-DBATCH','-DAGAVE_OPENMP','-I',str(ROOT/'src'),str(ROOT/'tests/baseline/engine_fd.cpp')]
cmd+=[str(o) for o in sorted(EXE.parent.glob('*.o')) if o.name!='main.o']+['-llapacke','-llapack','-lblas','-o',str(fd)]
for _ in range(3):
    if subprocess.run(cmd,capture_output=True).returncode==0: break
def run(name,exe,basis,method,xyz,extra=''):
    w=WORK/name;w.mkdir();(w/'m.xyz').write_text('3\nnh2\n'+xyz)
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON {basis}\nAUX_BASIS GENERATED\nGRID 75x302\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 4\nSCF {method}\nREFERENCE ROKS\nTOLERANCE 1e-8\nMAX_CYCLES 300\n{extra}OUTPUT res\nEND\n')
    r=subprocess.run([str(x) for x in exe],cwd=w,env=dict(os.environ,OMP_NUM_THREADS=os.environ.get('OMP_NUM_THREADS','2'),AGAVE_BASIS=BASIS),text=True,capture_output=True,timeout=1700)
    return w,r.stdout+r.stderr
for method,tol in (('Hartree-Fock',5e-6),('Dirac-VWN',5e-5)):
    _,o=run(method,[fd,'job.inp','4e-3'],'STO-3G',method,'N 0 0 0\nH 0.05 0.757 0.586\nH 0 -0.88 0.55\n')
    dev=re.search(r'MAX_DEVIATION (\S+)',o); assert dev and 'COMPLETE 1' in o,o[-1500:]
    assert float(dev.group(1))<tol,(method,dev.group(1))
    print(f'{method}: gradiente ROKS menos diferencias finitas {dev.group(1)} Eh/bohr: PASS',flush=True)
w,o=run('opt',[EXE,'job.inp'],'DZVP','Dirac-VWN','N 0 0 0\nH 0 0.80 0.62\nH 0 -0.80 0.62\n','OPT ON\n')
assert 'OPT STATUS: CONVERGED' in o,o[-1500:]
e=float(re.findall(r'OPT: cycle=\d+ E=(\S+)',o)[-1])
n,a,b=([float(x) for x in l.split()[1:]] for l in (w/'res_opt_trajectory.xyz').read_text().splitlines()[-3:])
r=[math.dist(n,a),math.dist(n,b)]
ang=math.degrees(math.acos(sum((p-q)*(s-q) for p,q,s in zip(a,n,b))/r[0]/r[1]))
assert max(abs(x-1.04237) for x in r)<5e-4 and abs(ang-102.79)<0.1 and abs(e+55.407524)<2e-4,(r,ang,e)
print(f'minimo ROKS: N-H {r[0]:.5f} A, angulo {ang:.2f}, E {e:.6f} Eh (deMon 1.04237, 102.79, -55.407524): PASS')
