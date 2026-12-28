#!/usr/bin/env python3
"""Gate demon2k-opt2a: pair dispersion D2 (src/DispersionD2.h), equations (18) and (19) of the gradient sheet.
Reference: deMon2k 6.3.5, VWN/STO-3G/GEN-X2, closed shell CH3Cl + H2O + NH3, SCF to 1e-9, GRID FIXED FINE, QUADRATURE NORANDOM, OPTIMIZATION CARTESIAN MAX=1, PRINT OPT, with and without DISPERSION D2 (run 2026-11-16).
Usage: test_d2.py [build dir with the batch objects]"""
import math,os,shutil,subprocess,sys,tempfile
from pathlib import Path
sys.dont_write_bytecode=True
from demon_cluster import CLUSTER,WITHOUT,demon_printed
ROOT=Path(__file__).resolve().parents[2]
BUILD=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-d2-'))
objs=[str(o) for o in sorted(BUILD.glob('*.o')) if o.name!='main.o']
cmd=['g++','-std=gnu++11','-O2','-fopenmp','-DBATCH','-DAGAVE_OPENMP','-I',str(ROOT/'src'),str(ROOT/'tests/demon2k/d2_fd.cpp')]+objs+['-llapacke','-llapack','-lblas','-o',str(WORK/'d2_fd')]
for attempt in range(3):   # this machine's g++ crashes at random
    p=subprocess.run(cmd,text=True,capture_output=True)
    if p.returncode==0: break
assert p.returncode==0,p.stderr[-2000:]
BOHR=1/1.8897261349309467   # src/Units.cpp
count=[0]
def term(atoms,*extra,expect_ok=True):
    count[0]+=1; f=WORK/f'a{count[0]}.txt'; f.write_text(''.join(f'{z} {x!r} {y!r} {w!r}\n' for z,x,y,w in atoms))
    p=subprocess.run([str(WORK/'d2_fd'),'atoms',str(f),*extra],text=True,capture_output=True)
    assert (p.returncode==0)==expect_ok,(p.stdout,p.stderr)
    if not expect_ok: return p.stdout,None,None
    l=p.stdout.splitlines()
    return float(l[0].split()[1]),[list(map(float,r.split()[1:])) for r in l if r.startswith('GRAD')],float(l[-1].split()[1])

# deMon2k: "EMPIRICAL DISPERSION ENERGY" and the difference of the printed Cartesian gradients of the two runs (6 decimals each)
WITH=[(0.004055,-0.009858,0.018340),(-0.009393,0.003595,-0.012794),(-0.019516,-0.005278,0.002398),(0.007470,-0.015371,0.003426),(0.008382,0.007462,0.006882),(-0.041826,0.024408,-0.042862),
      (-0.030235,-0.034134,0.021074),(0.098612,-0.049082,0.028347),(0.054495,0.004260,0.030567),(-0.023812,-0.043340,0.018117),(-0.033103,0.030567,0.028391),(-0.002593,0.008756,-0.039245)]
e,g,fd=term(CLUSTER)
gp=demon_printed(CLUSTER,g)
dev=max(abs(gp[a][k]-(WITH[a][k]-WITHOUT[a][k])) for a in range(12) for k in range(3))
raw=max(abs(g[a][k]-(WITH[a][k]-WITHOUT[a][k])) for a in range(12) for k in range(3))
size=max(abs(v) for r in g for v in r)
assert abs(e+0.002142362)<1e-9 and dev<1.2e-6 and raw>3e-5 and size>5e-4 and fd<1e-10,(e,dev,raw,size,fd)   # raw: the projection is what closes the comparison
print(f'CH3Cl + H2O + NH3: E = {e:.9f} Eh (deMon2k -0.002142362), gradient projected as deMon2k prints it within {dev:.1e} of the difference of the deMon2k gradients (largest component {size:.1e}; {raw:.1e} without the projection), central differences within {fd:.1e}: PASS',flush=True)

# Net force and torque vanish; a compressed cluster, where the damping carries the gradient
force=[sum(r[k] for r in g) for k in range(3)]
x=[[v/BOHR for v in a[1:]] for a in CLUSTER]
torque=[sum(x[a][(k+1)%3]*g[a][(k+2)%3]-x[a][(k+2)%3]*g[a][(k+1)%3] for a in range(12)) for k in range(3)]
e2,g2,fd2=term([(z,0.55*a,0.55*b,0.55*c) for z,a,b,c in CLUSTER])
assert max(map(abs,force))<1e-15 and max(map(abs,torque))<1e-14 and fd2<1e-9 and max(abs(v) for r in g2 for v in r)>5e-4,(force,torque,fd2,max(abs(v) for r in g2 for v in r))
print(f'Net force {max(map(abs,force)):.1e} and torque {max(map(abs,torque)):.1e}; cluster compressed to 55 %: central differences within {fd2:.1e}: PASS',flush=True)

# By hand: two He atoms at 12 bohr are undamped, E = -C6/R^6 with C6 = 1.109; at the sum of radii the damping is one half
far,_,_=term([(2,0,0,0),(2,0,0,12*BOHR)]); half,gh,_=term([(2,0,0,0),(2,0,0,2.8)])
R0=2.8/BOHR
assert abs(far/(-1.109/12**6)-1)<1e-12 and abs(half/(-0.5*1.109/R0**6)-1)<1e-12,(far,half)
assert abs(gh[0][2]/(1.109*(23/R0*0.25-3/R0)/R0**6)-1)<1e-11,gh   # dE/dz of the first atom, at z below the second: -dE/dR
# s6 scales it; an atom with atomic number 0 has no pairs, in the energy and in the gradient; no parameters: refused
es,gs,_=term(CLUSTER,'0.75'); ed,gd,fdd=term(CLUSTER+[(0,0.5,0.5,0.5)])
assert abs(es-0.75*e)<1e-18 and ed==e and gd[:12]==g and gd[12]==[0.0,0.0,0.0],(es,ed)
out,_,_=term([(1,0,0,0),(104,0,0,3)],expect_ok=False)
assert 'FAILURE no_d2_parameters ADD nan' in out,out   # used anyway, the term gives not a number: Engine fails
ez,_,fz=term([(30,0,0,0),(30,0,0,3.0),(8,1.5,1.5,0)])   # deMon2k leaves the radius of Zn unset
assert math.isfinite(ez) and ez<0 and fz<1e-10,(ez,fz)
print('He2 undamped at 12 bohr and half damped at the sum of radii, as by hand; s6 scales; a dummy atom has no pairs; element 104 refused; Zn finite: PASS',flush=True)

# Through the contract: the term enters energy, breakdown and gradient of the SCF of AGAVE
w=WORK/'h2o';w.mkdir();shutil.copy(ROOT/'tests/mp2/multicomponent/data/BASIS',w/'BASIS');(w/'mol.xyz').write_text('3\nwater, distorted\nO 0.0 0.0 0.0\nH 0.05 0.757 0.586\nH 0.0 -0.80 0.55\n')
(w/'job.inp').write_text('GEOMETRY XYZ mol.xyz\nQUANTUM_HYDROGENS NONE\nBASIS ELECTRON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nTOLERANCE 1e-11\nRESIDUAL_TOLERANCE 1e-9\nDENSITY_TOLERANCE 1e-9\nMAX_CYCLES 200\nOUTPUT result\nEND\n')
p=subprocess.run([str(WORK/'d2_fd'),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=1800)
assert p.returncode==0,(p.stdout[-1500:],p.stderr[-1500:])
o={l.split()[0]:l.split()[1:] for l in p.stdout.splitlines() if l.split()}
ew,_,_=term([(8,0,0,0),(1,0.05,0.757,0.586),(1,0,-0.80,0.55)])
assert o['TERM'][0]=='dispersion_d2' and abs(float(o['TERM'][1])-ew)<1e-15 and float(o['ADDITIVE_DEVIATION'][0])<1e-9 and float(o['GRADIENT_SIZE'][0])>1e-8 and o['COMPLETE']==['1'],o
print(f"Water Hartree-Fock through the contract: dispersion_d2 = {ew:.3e} Eh in the breakdown, energy and gradient additive within {o['ADDITIVE_DEVIATION'][0]}, gradient still complete: PASS",flush=True)
shutil.rmtree(WORK)
