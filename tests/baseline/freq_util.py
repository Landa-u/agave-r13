"""Ayudas de las pruebas de Hessiano y vibraciones: compila los drivers de C++ y lee sus salidas."""
import math,os,re,subprocess,sys,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
BUILD=EXE.parent
WORK=Path(tempfile.mkdtemp(prefix='agave-freq-'))
ANG=1/1.8897261349309467
MP2B=ROOT/'tests/mp2/integration/data/BASIS'; MCB=ROOT/'tests/mp2/multicomponent/data/BASIS'; ADPTB=ROOT/'tests/baseline/data/BASIS_ADPT'
def build(name):
    objs=[str(o) for o in sorted(BUILD.glob('*.o')) if o.name!='main.o']
    cmd=['g++','-std=gnu++11','-O2','-fopenmp','-DBATCH','-DAGAVE_OPENMP','-I',str(ROOT/'src'),str(ROOT/f'tests/baseline/{name}.cpp')]+objs+['-llapacke','-llapack','-lblas','-o',str(WORK/name)]
    for _ in range(3):   # this machine's g++ crashes at random
        p=subprocess.run(cmd,text=True,capture_output=True)
        if p.returncode==0: break
    assert p.returncode==0,p.stderr[-2000:]
    return WORK/name
def xyz(atoms): return f'{len(atoms)}\nx\n'+''.join(f'{a} {x:.10f} {y:.10f} {z:.10f}\n' for a,x,y,z in atoms)
def job(tag,atoms,basis_lib,body):
    w=WORK/tag; w.mkdir(); (w/'BASIS').write_bytes(Path(basis_lib).read_bytes()); (w/'mol.xyz').write_text(xyz(atoms))
    (w/'job.inp').write_text('GEOMETRY XYZ mol.xyz\nQUANTUM_HYDROGENS NONE\n'+body+'OUTPUT result\nEND\n'); return w
def driver(exe,w,step='0.005',fix='-',he='0',pairs='all',scan=None,idx=5,timeout=2400,noh=False):
    env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'),AGAVE_LANG='en')
    if noh: env['HESS_NOH']='1'
    if scan: env['HESS_SCAN']=str(scan); env['HESS_SCAN_I']=str(idx)
    r=subprocess.run([str(exe),'job.inp',step,fix,he,pairs],cwd=w,env=env,text=True,capture_output=True,timeout=timeout)
    return parse(r.stdout+r.stderr,r.returncode)
def parse(out,rc=0):
    d={'rc':rc,'H':{},'HE':{},'SC':{},'W':[],'PE':[],'G':{}}
    for l in out.splitlines():
        k=l.split()
        if not k: continue
        if k[0]=='H': d['H'][int(k[1]),int(k[2])]=float(k[3])
        elif k[0]=='HE': d['HE'][int(k[1]),int(k[2])]=float(k[3])
        elif k[0]=='G': d['G'][int(k[1])]=float(k[2])
        elif k[0] in('SPAREA','SPMAX','SPAT'): d[k[0]]=float(k[1])
        elif k[0]=='IR': d.setdefault('IR',[]).append(float(k[2]))
        elif k[0]=='SC': d['SC'][int(k[1])]=float(k[2])
        elif k[0]=='W': d['W'].append(float(k[2]))
        elif k[0]=='PE': d['PE'].append(float(k[2]))
        elif k[0] in('ENERGY','ASYM','ZPE','TRRES'): d[k[0]]=float(k[1])
        elif k[0] in('N','EVALS','NTR','NIMAG'): d[k[0]]=int(k[1])
        elif k[0] in('FAILURE','VIBFAIL'): d[k[0]]=' '.join(k[1:])
    assert rc==0 and 'FAILURE' not in d,out[-1500:]
    return d
def second(sc,h):
    """f'' en 0 con 7 puntos (error h^6); sc[k]=f(k h)."""
    return (2*sc[3]-27*sc[2]+270*sc[1]-490*sc[0]+270*sc[-1]-27*sc[-2]+2*sc[-3])/(180*h*h)
def sumrule(H,n):
    """max |sum_j H_ij| sobre j de la misma componente cartesiana."""
    return max(abs(sum(H[i,j] for j in range(n) if j%3==c)) for i in range(n) for c in range(3))
def par(fs,workers=4):
    with ThreadPoolExecutor(workers) as ex: return [f.result() for f in [ex.submit(*f) for f in fs]]
