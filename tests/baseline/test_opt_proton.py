#!/usr/bin/env python3
"""OPT con protones cuanticos (ADFT y HF): converge, no sube y cae en el minimo de la energia (diferencias finitas)."""
import csv,os,re,shutil,subprocess,sys,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-opt-proton-'))
BOHR=1/1.8897261349309467
def run(name,r,body,opt=False):
    w=WORK/name;w.mkdir()
    (w/'BASIS').write_text((ROOT/'tests/baseline/data/BASIS_ADPT').read_text())
    (w/'m.xyz').write_text(f'2\nOH\nO 0 0 0\nH 0 0 {r:.10f}\n')
    (w/'job.inp').write_text('GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\n'+body+
        'TOLERANCE 3e-8\nRESIDUAL_TOLERANCE 1e-7\nMAX_CYCLES 200\n'+('OPT ON\nOPT_MAX_CYCLES 40\n' if opt else '')+'OUTPUT res\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_BASIS=str(w/'BASIS'),AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
    p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=1800)
    return w,p.stdout+p.stderr
def energy(w):
    return float(re.search(r'Final energy: (\S+)',(w/'res_summary.txt').read_text()).group(1))
def bond(w):
    frames=re.findall(r'^O (\S+) (\S+) (\S+)\nH (\S+) (\S+) (\S+)$',(w/'res_opt_trajectory.xyz').read_text(),re.M)
    a=list(map(float,frames[-1]));return sum((a[i+3]-a[i])**2 for i in range(3))**0.5
def adft(extra): return 'AUX_BASIS GENERATED\nGRID 75x302\nSCF Dirac-VWN\nREFERENCE U\n'+extra
def proton(n): return f'BASIS PROTON PROTON-DZVP\nQUANTUM_HYDROGENS NONE\nGAS PROTON ALPHA {n}\nGAS PROTON BETA 0\n'
def case(label,body,r0=1.08,h=0.005):
    w,out=run(label+'_opt',r0,body,True)
    assert 'OPT STATUS: CONVERGED' in out,(label,out[-800:])
    rows=csv.reader((w/'res.certification.csv').read_text().splitlines()[2:])
    steps={}
    for r in rows:
        if len(r)>10 and r[5] in('opt_steps.old_energy','opt_steps.new_energy','opt_steps.accepted'): steps.setdefault(r[5],[]).append(r[6])
    old,new,acc=(steps[k] for k in('opt_steps.old_energy','opt_steps.new_energy','opt_steps.accepted'))
    assert len(old)>=3,(label,len(old))
    for o,n,a in zip(old,new,acc):
        if a=='1': assert float(n)<=float(o)+1e-9,(label,o,n)      # la energia no sube en pasos aceptados
    ropt=bond(w);eopt=energy(w)
    ks=[-2,-1,0,1,2]
    def point(k): return energy(run(f'{label}_sp{k}',ropt+k*h,body)[0])
    with ThreadPoolExecutor(3) as ex: e=dict(zip(ks,ex.map(point,ks)))
    fd=(8*(e[1]-e[-1])-(e[2]-e[-2]))/(12*h/BOHR)                    # Eh/bohr
    far=[energy(run(f'{label}_far{s}',ropt+s*0.03,body)[0]) for s in(-1,1)]
    print(f'{label}: r_opt={ropt:.5f} A, {len(old)} ciclos, E_opt={eopt:.8f}, dE/dr={fd:+.1e} Eh/bohr',flush=True)
    assert abs(e[0]-eopt)<1e-6,(label,e[0],eopt)                   # el punto simple repite la energia final del OPT
    assert abs(fd)<3e-4,(label,fd)                                  # estacionario segun la energia, con el criterio de fuerza del OPT (3e-4)
    assert all(f>eopt for f in far),(label,eopt,far)                # y es un minimo
case('adft_1p',adft(proton(1)))
case('adft_2p',adft(proton(2)))
case('hf_1p','SCF Hartree-Fock\nREFERENCE U\nDIIS ON\nDAMPING ON\nMIXING 0.15\n'+proton(1))
print('PASS',flush=True)
