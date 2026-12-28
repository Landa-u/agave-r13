#!/usr/bin/env python3
"""Gradiente multicomponente contra diferencias finitas de 5 puntos de la energia (A con Mermin)."""
import os,re,shutil,subprocess,sys,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-mc-grad-'))
ANG=1/1.8897261349309467          # bohr -> angstrom, como Units.cpp
OH=[('O',0,0,0),('H',0,0,0.97)]
WATER=[('O',0,0,0),('H',0,0.757,0.586),('H',0,-0.757,0.586)]
def run(name,xyz,body):
    w=WORK/name;w.mkdir();(w/'BASIS').write_text((ROOT/'tests/baseline/data/BASIS_ADPT').read_text().rstrip()+'\n\n -POSITRON MINIMAL-MC-MP2\n2\n1 0 1\n1.0 1.0\n2 0 1\n0.25 1.0\n\n')
    (w/'m.xyz').write_text(f'{len(xyz)}\nm\n'+''.join(f'{e} {x:.10f} {y:.10f} {z:.10f}\n' for e,x,y,z in xyz))
    (w/'job.inp').write_text('GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\n'+body+'TOLERANCE 3e-8\nRESIDUAL_TOLERANCE 1e-7\nMAX_CYCLES 200\nGRADIENT ANALYTICAL\nOUTPUT res\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_BASIS=str(w/'BASIS'),AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=1800)
    s=(w/'res_summary.txt').read_text()
    assert 'Certified final matrices: YES' in s,(name,(r.stdout+r.stderr)[-600:])
    E=float(re.search(r'Final energy: (\S+)',s).group(1));m=re.search(r'Helmholtz free energy A \(Eh\): (\S+)',s)
    chk=(w/'res.agvchk').read_text()
    g=re.findall(r'^\d+,\w+,(\S+),(\S+),(\S+),ANALYTICAL',chk,re.M)
    return (float(m.group(1)) if m else E),[tuple(map(float,x)) for x in g],chk
def case(label,body,term,xyz=OH,atom=1,axis=2,h=0.005,tol=5e-5):
    def point(k):
        p=[list(a) for a in xyz];p[atom][1+axis]+=k*h;return run(f'{label}{k}',p,body)
    ks=[-2,-1,0,1,2]
    with ThreadPoolExecutor(2) as ex: res=dict(zip(ks,ex.map(point,ks)))
    v={k:res[k][0] for k in ks}
    fd=(8*(v[1]-v[-1])-(v[2]-v[-2]))/(12*h/ANG)   # Eh/bohr
    an=res[0][1][atom][axis]
    print(f'{label}: analitico={an:.8f} FD={fd:.8f} dif={an-fd:+.2e} (tol {tol:.0e})',flush=True)
    assert abs(an-fd)<tol,(label,an,fd)
    assert re.search(rf'^{term},1,1,1,1,',res[0][2],re.M),(label,'gradiente no marcado completo',term)
def adft(extra,ref='U'):
    return f'AUX_BASIS GENERATED\nGRID 75x302\nSCF Dirac-VWN\nREFERENCE {ref}\n'+extra
def proton(n): return f'BASIS PROTON PROTON-DZVP\nQUANTUM_HYDROGENS NONE\nGAS PROTON ALPHA {n}\nGAS PROTON BETA 0\n'
# intercambio protonico exacto en adft: sin el, el error es 1.2e-1
K='adft_exact_proton_exchange_four_center'
case('adft_1p',adft(proton(1)),K)
case('adft_2p',adft(proton(2)),K)
# mermin con protones: el gradiente es el de la energia libre A
M='mermin_finite_temperature_gradient'
case('adft_mermin_1p',adft(proton(1)+'MERMIN ON\nTEMPERATURE 8000\n'),M)
case('adft_mermin_2p',adft(proton(2)+'MERMIN ON\nTEMPERATURE 8000\n'),M)
hf='SCF Hartree-Fock\nREFERENCE U\nDIIS ON\nDAMPING ON\nMIXING 0.15\n'
case('hf_mermin_1p',hf+proton(1)+'MERMIN ON\nTEMPERATURE 8000\n',M)
# hydrogen: base nuclear esferica (antes el gradiente divergia, ~1e165)
T='one_particle_kinetic_core'
h='SCF Hartree-Fock\nDIIS ON\nBASIS HYDROGEN PB4-D\nQUANTUM_HYDROGENS ALL\nHYDROGEN_WAVEFUNCTION '
# agua asimetrica: la simetrica sin mermin cae en una solucion scf excitada
W2=[WATER[0],WATER[1],('H',0,-0.70,0.62)]
case('hf_hydrogen',h+'HARTREE_PRODUCT\n',T,W2,axis=1)
case('hf_hydrogen_mermin',h+'HARTREE_PRODUCT\nMERMIN ON\nTEMPERATURE 8000\n',M,WATER,axis=1)
# positron en adft sin correlacion e-positron
e='BASIS POSITRON MINIMAL-MC-MP2\nQUANTUM_HYDROGENS NONE\nGAS POSITRON ALPHA 1\nGAS POSITRON BETA 0\n'
case('adft_positron',adft(e),'adft_three_center_density_fitting')
print('PASS',flush=True)
