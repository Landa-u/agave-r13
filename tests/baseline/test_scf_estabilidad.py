#!/usr/bin/env python3
"""SCF_STABILITY CHECK: el hessiano orbital detecta puntos silla y coincide con la segunda diferencia de E."""
import math,os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
E={}
WORK=Path(tempfile.mkdtemp(prefix='agave-stab-'))
def run(name,xyz,body,mode='CHECK'):
    w=WORK/name;w.mkdir();(w/'m.xyz').write_text(xyz)
    (w/'job.inp').write_text('GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\n'+body+'TOLERANCE 1e-8\nSCF_STABILITY '+mode+'\nOUTPUT res\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',AGAVE_BASIS=str(ROOT/'tests/baseline/data/BASIS_ADPT'),AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
    out=subprocess.run([str(EXE),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=1800).stdout
    E[name]=float(re.findall(r'^Energy: \d+ (\S+)',out,re.M)[-1])
    m=re.search(r'SCF STABILITY: (\w+) lowest=(\S+) energy_second_difference=(\S+)',out)
    assert m,out[-2000:]
    low,num=float(m[2]),float(m[3]); assert abs(low-num)<1e-3*max(1,abs(low)),(low,num)
    print(f'{name}: {m[1]} lowest={low}: PASS',flush=True)
    return m[1]
def h2(d): return f'2\nx\nH 0 0 0\nH 0 0 {d}\n'
el='QUANTUM_HYDROGENS NONE\nREFERENCE U\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\n'
assert run('h2_eq',h2(0.74),el+'SCF Hartree-Fock\n')=='STABLE'
assert run('h2_25',h2(2.5),el+'SCF Hartree-Fock\n')=='UNSTABLE'
assert run('h2_25_adft',h2(2.5),el+'AUX_BASIS GENERATED\nSCF Dirac-VWN\n')=='UNSTABLE'
r=0.976; s=2*math.sin(math.radians(111.5)/2)/math.sqrt(3); xy=r*s; z=r*math.sqrt(1-s*s)
h3o='4\nx\nO 0 0 0\n'+''.join(f'H {xy*math.cos(a):.8f} {xy*math.sin(a):.8f} {z:.8f}\n' for a in (0,2*math.pi/3,4*math.pi/3))
assert run('h3o_protones',h3o,'QUANTUM_HYDROGENS ALL\nPROTON_BASIS_PLACEMENT FIXED_PROTON_H\nBASIS PROTON PROTON-DZVP\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nGAS PROTON ALPHA 3\nGAS PROTON BETA 0\nSCF Hartree-Fock\nREFERENCE U\n')=='UNSTABLE'
# follow: el scf baja a la solucion de espin roto, con y sin hessiano periodico
for name,every in (('h2_follow',''),('h2_cada5','SCF_STABILITY_EVERY 5\n')):
    assert run(name,h2(2.5),el+'SCF Hartree-Fock\nDIIS OFF\n'+every,'FOLLOW')=='STABLE'
    assert abs(E[name]+0.997339728)<1e-6,E[name]
# roks en protones: con 3 alfa es igual a U; con 2 alfa 1 beta el doblete es puro
prot='QUANTUM_HYDROGENS ALL\nPROTON_BASIS_PLACEMENT FIXED_PROTON_H\nBASIS PROTON PROTON-DZVP\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nREFERENCE ROKS\nPROTON_REFERENCE ROKS\nDIIS OFF\nMAX_CYCLES 300\nSCF_STABILITY_EVERY 10\n'
assert run('h3o_roks_3a',h3o,prot+'GAS PROTON ALPHA 3\nGAS PROTON BETA 0\n','FOLLOW')=='STABLE'
assert abs(E['h3o_roks_3a']+75.530455657)<1e-6,E
assert run('h3o_roks_2a1b',h3o,prot+'GAS PROTON ALPHA 2\nGAS PROTON BETA 1\n','FOLLOW')=='STABLE'
s2=re.search(r'(?m)^\d+,spin_squared\.PROTON_1,([^,]+),',(WORK/'h3o_roks_2a1b/res.agvchk').read_text(errors='replace'))
assert s2 and abs(float(s2[1])-0.75)<1e-8 and abs(E['h3o_roks_2a1b']+75.393423)<1e-4,(s2 and s2[1],E)
shutil.rmtree(WORK)
