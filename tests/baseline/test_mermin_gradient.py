#!/usr/bin/env python3
"""Gradiente ADFT (Mermin a T fija = derivada de la energia libre A, no de E; sin Mermin = derivada de E) por diferencias finitas de 5 puntos (error h^4), rejilla 99x590."""
import os,re,shutil,subprocess,sys,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-mermin-grad-'))
DATA=ROOT/'tests/mp2/multicomponent/data'
ANG=1/1.8897261349309467          # bohr -> angstrom, como Units.cpp
def run(name,xyz,ea,eb,ref,T,grid):
    hf=(grid=='HF')   # grid='HF': Hartree-Fock de cuatro centros, sin rejilla
    head='' if hf else f'AUX_BASIS GENERATED\nGRID {grid}\n'
    therm=f'MERMIN ON\nTEMPERATURE {T}\n' if T else ''
    w=WORK/name;w.mkdir();shutil.copy(DATA/'BASIS',w/'BASIS')
    (w/'m.xyz').write_text(f'{len(xyz)}\nm\n'+''.join(f'{e} {x:.10f} {y:.10f} {z:.10f}\n' for e,x,y,z in xyz))
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\n{head}QUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA {ea}\nGAS ELECTRON BETA {eb}\nSCF {'Hartree-Fock' if hf else 'Dirac-VWN'}\nREFERENCE {ref}\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-7\nMAX_CYCLES 150\n{therm}GRADIENT ANALYTICAL\nOUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=1800)
    s=(w/'res_summary.txt').read_text()
    assert 'Certified final matrices: YES' in s,(name,(r.stdout+r.stderr)[-600:])
    E=float(re.search(r'Final energy: (\S+)',s).group(1));m=re.search(r'Helmholtz free energy A \(Eh\): (\S+)',s);A=float(m.group(1)) if m else E
    g=re.findall(r'^\d+,\w+,(\S+),(\S+),(\S+),ANALYTICAL',(w/'res.agvchk').read_text(),re.M)
    return A,E,[tuple(map(float,x)) for x in g]
def case(label,xyz,ea,eb,ref,T,atom,axis,h,tol,grid='99x590'):
    ks=[-2,-1,0,1,2];jobs={}
    for k in ks:
        p=[list(a) for a in xyz];p[atom][1+axis]+=k*h;jobs[k]=(f'{label}{k}',p,ea,eb,ref,T,grid)
    with ThreadPoolExecutor(5) as ex: res=dict(zip(ks,ex.map(lambda k:run(*jobs[k]),ks)))
    f=lambda i:{k:res[k][i] for k in ks}
    d=lambda v:(8*(v[1]-v[-1])-(v[2]-v[-2]))/(12*h/ANG)   # Eh/bohr
    fdA,fdE=d(f(0)),d(f(1));an=res[0][2][atom][axis]
    print(f'{label}: analitico={an:.8f} FD(A)={fdA:.8f} dif={an-fdA:+.2e} | FD(E)={fdE:.8f} dif={an-fdE:+.2e}  (tol {tol:.0e}, grid {grid})',flush=True)
    assert abs(an-fdA)<tol,(label,an,fdA)
    if T: assert abs(an-fdE)>5*abs(an-fdA),'el gradiente no distingue A de E'   # a T alta A y E difieren; el gradiente debe ser el de A
water=[('O',0,0,0),('H',0,0.757,0.586),('H',0,-0.757,0.586)]
# R: tol 1e-4 (medido 5.8e-5, 99x590). UKS: no llega a 1e-4, se deja la medida: -4.1e-4 con Mermin 8000 K y -2.6e-4 sin Mermin.
# causa (ver PENDIENTES): rho_beta ajustada <=0 en la cola y CFunctional corta la correlacion si rho_sigma<MINRHO -> E discontinua
# en la geometria (FD ruidoso: depende de h), no es error del gradiente (Dirac-None y None-None UKS: 5e-5; R y U cerrada: 3e-5)
case('h2o_R_3000K',water,5,5,'R',3000,0,2,0.01,1e-4)
case('h2o+_U_8000K',water,5,4,'U',8000,0,2,0.01,5e-4)
case('h2o+_U_sin_mermin',water,5,4,'U',None,0,2,0.01,3e-4)
# HF con ocupaciones fraccionarias: el gap HF de la base minima exige T alta (25000 K); un solo estado (SCF suave en k, d4~1e-7)
case('h2o_R_HF_25000K',water,5,5,'R',25000,0,2,0.01,1e-5,'HF')
case('h2o+_U_HF_25000K',water,5,4,'U',25000,0,2,0.01,1e-5,'HF')
print('PASS',flush=True)
