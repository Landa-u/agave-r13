#!/usr/bin/env python3
"""GRID_RADIAL EULER-MACLAURIN: malla radial con escala por elemento (G98RAD de deMon2k, H-Ar). El defecto (TSKGC) no cambia."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-grid-radial-'))
ANG=1/1.8897261349309467
EM='GRID_RADIAL EULER-MACLAURIN\n'
def run(name,xyz,ea,eb,extra='',ref='R',basis='DZVP',flag=None,copy=None):
    w=WORK/name;w.mkdir();shutil.copy(ROOT/'tests/baseline/data/BASIS_ADPT',w/'BASIS')
    if copy: shutil.copy(copy,w/'ck.agvchk')
    (w/'m.xyz').write_text(f'{len(xyz)}\nm\n'+''.join(f'{e} {x:.10f} {y:.10f} {z:.10f}\n' for e,x,y,z in xyz))
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON {basis}\nAUX_BASIS GENERATED\nGRID 75x302\n{extra}QUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA {ea}\nGAS ELECTRON BETA {eb}\nSCF Dirac-VWN\nREFERENCE {ref}\nTOLERANCE 1e-7\nRESIDUAL_TOLERANCE 1e-7\nMAX_CYCLES 150\nOUTPUT res\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_BASIS=str(w/'BASIS'),AGAVE_LANG='en')
    r=subprocess.run([str(EXE),'job.inp']+([flag] if flag else []),cwd=w,env=env,text=True,capture_output=True,timeout=800)
    return r.returncode,r.stdout+r.stderr
def energy(out):
    assert 'SCF FAILED' not in out and 'certify=passed' in out.split('Energy:')[-1],out[-1200:]
    return float(re.findall(r'^Energy: \d+ (\S+)',out,re.M)[-1])
def grad(name): return [tuple(map(float,g)) for g in re.findall(r'^\d+,\w+,(\S+),(\S+),(\S+),ANALYTICAL',(WORK/name/'res.agvchk').read_text(),re.M)]
H2O=[('O',0,0,0),('H',0,0.757,0.586),('H',0,-0.757,0.586)]
G='GRADIENT ANALYTICAL\n'
# 0. nodos por atomo en una misma molecula: r_max=R*75^2, con R de Gill 1993 (bohr) redondeado por deMon a 0.01 A
GILL=[1,.5882,3.0769,2.0513,1.5385,1.2308,1.0256,.8791,.7692,.6838,4.0909,3.1579,2.5714,2.1687,1.8750,1.6514,1.4754,1.3333]
objs=[str(o) for o in sorted(EXE.parent.glob('*.o')) if o.name!='main.o']
subprocess.run(['g++','-std=gnu++11','-O2','-fopenmp','-DBATCH','-DAGAVE_OPENMP','-I',str(ROOT/'src'),str(ROOT/'tests/baseline/grid_radial_run.cpp')]+objs+['-llapacke','-llapack','-lblas','-o',str(WORK/'nodos')],check=True)
rm=[float(x)/75**2 for x in subprocess.run([str(WORK/'nodos')],input=' '.join(map(str,range(1,19))),text=True,capture_output=True,check=True).stdout.split()]
assert len(rm)==18 and all(abs(a-b)<0.03 for a,b in zip(rm,GILL)),rm   # deMon redondea el radio
assert abs(rm[0]-1)<1e-9 and abs(rm[6]-1.0204521)<1e-6 and abs(rm[7]-0.8881713)<1e-6,rm   # H, N 0.54 A, O 0.47 A
print('nodos por elemento H-Ar: PASS',flush=True)
# 1. defecto intacto: sin clave = TSKGC explicito, digito a digito
assert 'grid_radial = TSKGC' in run('d0',H2O,5,5,flag='--dump-state')[1]
assert 'grid_radial = EULER-MACLAURIN' in run('d1',H2O,5,5,EM,flag='--dump-state')[1]
e0,e1=(energy(run(n,H2O,5,5,x)[1]) for n,x in (('def',''),('tskgc','GRID_RADIAL TSKGC\n')))
assert e0==e1,(e0,e1)
print(f'defecto = TSKGC: E={e0:.9f}: PASS',flush=True)
# 2. por atomo: EM da la misma energia que TSKGC y su gradiente es la derivada de E
ee=energy(run('em',H2O,5,5,EM+G)[1])
for n,t in (('def','TSKGC'),('em','EULER-MACLAURIN')):
    assert f'ADFT grid: 75x302 radial={t}' in (WORK/n/'res_summary.txt').read_text() and re.search(rf'ADFT radial grid\s*\| {t}',(WORK/n/'res.out').read_text()),n
assert ee!=e0 and abs(ee-e0)<1e-4,(ee,e0)
def shift(k):
    p=[list(a) for a in H2O];p[0][3]+=k*0.01
    return energy(run(f'em{k}',p,5,5,EM)[1])
v={k:shift(k) for k in (-2,-1,1,2)}
fd=(8*(v[1]-v[-1])-(v[2]-v[-2]))/(12*0.01/ANG);an=grad('em')[0][2]
print(f'H2O EM: E={ee:.9f} (TSKGC {ee-e0:+.1e}) gradiente z(O) {an:.7f} FD {fd:.7f} dif {an-fd:+.1e}',flush=True)
assert abs(an-fd)<1e-4,(an,fd)
# 3. el checkpoint guarda la malla: reinicio con la misma energia y gradiente
rc,out=run('re',H2O,5,5,'RESTART_CHECKPOINT ck.agvchk\n'+G,copy=WORK/'em/res.agvchk')
er=float(re.search(r'Final energy: (\S+)',(WORK/'re/res_summary.txt').read_text()).group(1))
assert rc==0 and 'GRID_RADIAL EULER-MACLAURIN' in (WORK/'re/res.agvchk').read_text() and abs(er-ee)<5e-7,(er,ee,out[-800:])
assert abs(grad('re')[0][2]-an)<1e-7,(grad('re'),an)
assert 'GRID_RADIAL' not in (WORK/'def/res.agvchk').read_text()
assert 'RESTART WARNING' not in out,out[-800:]
rc,out=run('avisa',H2O,5,5,'GRID_RADIAL TSKGC\nRESTART_CHECKPOINT ck.agvchk\n',copy=WORK/'em/res.agvchk')
assert rc==0 and 'AGAVE RESTART WARNING: GRID_RADIAL TSKGC ignored; the checkpoint uses EULER-MACLAURIN' in out,out[-800:]
print('checkpoint: PASS',flush=True)
# 4. alfa(H) con los nodos de deMon2k: 4.86 de la tesis (Tabla 7.2)
rc,out=run('h',[('H',0,0,0)],1,0,EM+'ADPT ON\nADPT_SPECIES ELECTRON\nADPT_POLARIZABILITY ON\n','U','TZVP-FIP1')
al=float(re.search(r'ADPT polarizability.*mean=(\S+)',out).group(1))
print(f'alfa(H) TZVP-FIP1 75x302 EM = {al:.3f} (tesis 4.86)',flush=True)
assert abs(al-4.86)<0.01,al
# 5. sin escala con fuente o palabra desconocida: se rechaza
rc,out=run('k',[('K',0,0,0)],10,9,EM,'U')
assert rc!=0 and 'no radial scale for K' in out and not re.search(r'^Energy: ',out,re.M),out[-600:]
rc,out=run('mal',H2O,5,5,'GRID_RADIAL OTRA\n')
assert rc!=0 and 'GRID_RADIAL must be' in out and not re.search(r'^Energy: ',out,re.M),out[-600:]
# hartree-fock no usa malla: K no se rechaza
w=WORK/'khf';w.mkdir();(w/'BASIS').write_text('O-POTASSIUM POTASSIUM K (DZVP)\n  1\n  1  0   1\n        0.5000000000        1.0000000000\n#\n');(w/'m.xyz').write_text('1\nk\nK 0 0 0\n')
(w/'job.inp').write_text('GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\n'+EM+'QUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\nSCF Hartree-Fock\nREFERENCE R\nOUTPUT res\nEND\n')
r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True)
assert r.returncode==0 and 'CONVERGED AND CERTIFIED' in (w/'res.out').read_text(),(r.stdout+r.stderr)[-600:]
print('rechazos: PASS',flush=True)
shutil.rmtree(WORK)
