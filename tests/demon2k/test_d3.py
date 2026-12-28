#!/usr/bin/env python3
"""Gate demon2k-opt2b: D3 dispersion with Becke-Johnson damping (src/DispersionD3.h), equations (20) to (24) of the gradient sheet.
References: deMon2k 6.3.5 on the cluster of demon_cluster.py with DISPERSION D3 S6=1.0 S8=0.7875 A1=0.4289 A2=4.4407 (run 2026-11-16),
and s-dftd3 1.0.0 with --bj-param 1.0 0.7875 0.4289 4.4407 --grad on the same geometry.
Usage: test_d3.py [build dir with the batch objects]"""
import hashlib,math,shutil,subprocess,sys,tempfile
from pathlib import Path
sys.dont_write_bytecode=True
from demon_cluster import CLUSTER,WITHOUT,demon_printed
ROOT=Path(__file__).resolve().parents[2]
BUILD=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-d3-'))
# The checks below do not see most single entries of the tables: the generated header is pinned whole (regenerate with gen_d3_tables.py)
assert hashlib.sha256((ROOT/'src/DispersionD3Data.h').read_bytes()).hexdigest()=='e199e9668ff6d630fdca12ad9bc7fe15edd5ee201ecd8d89b5916ef98df457b9','src/DispersionD3Data.h changed'
cmd=['g++','-std=gnu++11','-O2','-I',str(ROOT/'src'),str(ROOT/'tests/demon2k/d3_fd.cpp'),str(ROOT/'src/DispersionD3.cpp'),str(BUILD/'Units.o'),'-o',str(WORK/'d3_fd')]
for attempt in range(3):   # this machine's g++ crashes at random
    p=subprocess.run(cmd,text=True,capture_output=True)
    if p.returncode==0: break
assert p.returncode==0,p.stderr[-2000:]
BOHR=1/1.8897261349309467   # src/Units.cpp
PBE=('1.0','0.7875','0.4289','4.4407')
count=[0]
def term(atoms,*par,expect_ok=True):
    count[0]+=1; f=WORK/f'a{count[0]}.txt'; f.write_text(''.join(f'{z} {x!r} {y!r} {w!r}\n' for z,x,y,w in atoms))
    p=subprocess.run([str(WORK/'d3_fd'),str(f),*par],text=True,capture_output=True)
    assert (p.returncode==0)==expect_ok,(p.stdout,p.stderr)
    if not expect_ok: return p.stdout,None,None,None
    l=p.stdout.splitlines()
    return float(l[0].split()[1]),[list(map(float,r.split()[1:])) for r in l if r.startswith('GRAD')],float(l[-1].split()[1]),[float(r.split()[1]) for r in l if r.startswith('CN')]

# deMon2k: "EMPIRICAL DISPERSION ENERGY" -0.005674448 and the printed Cartesian gradient of the run with D3 (6 decimals)
WITH=[(0.003829,-0.009896,0.018402),(-0.009810,0.003540,-0.012582),(-0.019399,-0.005269,0.002296),(0.007471,-0.015339,0.003267),(0.008376,0.007440,0.006759),(-0.041820,0.024419,-0.043028),
      (-0.030236,-0.034139,0.021069),(0.098615,-0.049087,0.028391),(0.055343,0.004373,0.030492),(-0.023824,-0.043345,0.018054),(-0.033156,0.030565,0.028314),(-0.002577,0.008754,-0.039290)]
# s-dftd3: energy, gradient and coordination numbers
S_E=-5.6744479363367E-03
S_G=[(-1.6791872364983632E-04,-3.5873237175380559E-05,6.4214811547357438E-05),(-3.2544098267573964E-04,-4.3849487864230554E-05,2.1211798320675215E-04),
     (-5.1578081338119603E-05,-2.5260900014527121E-05,-3.3772083947465598E-06),(-6.8989008877832388E-05,2.8840015390830485E-05,3.0784372460955519E-05),
     (-5.5640183772941589E-05,-5.0198111997148978E-05,2.0121554064448113E-05),(5.5142793942444117E-06,1.4463544806938204E-05,-2.1429752644540207E-04),
     (1.0782100543261538E-05,1.3994773029986640E-05,-8.6063458856447473E-05),(-1.6711122581599405E-05,1.5909555669753062E-05,-1.0808402428895377E-04),
     (2.8468302453796962E-04,3.4298023829553351E-05,3.1926583706846081E-05),(1.1969770603805998E-04,4.8356631828660418E-05,5.5942155707694397E-06),
     (1.2737422322317037E-04,-1.3646146225519124E-05,-6.6627686084527662E-07),(1.3822676915936299E-04,1.2965338721084159E-05,4.7728974289266419E-05)]
S_CN=[3.9735,1.0442,1.0086,1.0077,1.0076,1.9872,0.9915,0.9976,3.0017,0.9985,0.9984,0.9987]
e,g,fd,cn=term(CLUSTER,*PBE)
gp=demon_printed(CLUSTER,g)
dev=max(abs(gp[a][k]-(WITH[a][k]-WITHOUT[a][k])) for a in range(12) for k in range(3))
sdev=max(abs(g[a][k]-S_G[a][k]) for a in range(12) for k in range(3))
size=max(abs(v) for r in g for v in r)
assert abs(e+0.005674448)<1e-9 and dev<1.2e-6 and size>2e-4 and fd<1e-10,(e,dev,size,fd)
assert abs(e-S_E)<1e-10 and sdev<1e-10 and max(abs(a-b) for a,b in zip(cn,S_CN))<6e-5,(e-S_E,sdev,cn)
print(f'CH3Cl + H2O + NH3: E = {e:.9f} Eh (deMon2k -0.005674448; s-dftd3 within {abs(e-S_E):.1e}), gradient within {sdev:.1e} of s-dftd3 and, projected as deMon2k prints it, within {dev:.1e} of the difference of the deMon2k gradients (largest component {size:.1e}), central differences within {fd:.1e}: PASS',flush=True)

# Net force and torque vanish; a compressed cluster, where the coordination numbers move and dC6/dCN carries part of the gradient
force=[sum(r[k] for r in g) for k in range(3)]
x=[[v/BOHR for v in a[1:]] for a in CLUSTER]
torque=[sum(x[a][(k+1)%3]*g[a][(k+2)%3]-x[a][(k+2)%3]*g[a][(k+1)%3] for a in range(12)) for k in range(3)]
e2,g2,fd2,cn2=term([(z,0.8*a,0.8*b,0.8*c) for z,a,b,c in CLUSTER],*PBE)
assert max(map(abs,force))<1e-15 and max(map(abs,torque))<1e-14 and fd2<1e-9 and max(abs(a-b) for a,b in zip(cn,cn2))>0.3,(force,torque,fd2,cn2)
print(f'Net force {max(map(abs,force)):.1e} and torque {max(map(abs,torque)):.1e}; cluster compressed to 80 % (coordination numbers move up to {max(abs(a-b) for a,b in zip(cn,cn2)):.2f}): central differences within {fd2:.1e}: PASS',flush=True)

# By hand: He has one reference system, C6 = 1.5583 whatever the coordination; Q = sqrt(2) 3.4698
he,_,_,_=term([(2,0,0,0),(2,0,0,3.0)],'0.9','0.6','0.4','4.0')
R=3.0/BOHR;q=1.5*math.sqrt(2)*3.4698;f=0.4*math.sqrt(q)+4.0
assert abs(he/(-1.5583*(0.9/(R**6+f**6)+0.6*q/(R**8+f**8)))-1)<1e-12,he
# H2 at 0.74 angstrom: each atom counts the other, covalent radius 0.32 angstrom
_,_,_,ch=term([(1,0,0,0),(1,0,0,0.74)],*PBE)
assert abs(ch[0]-1/(1+math.exp(-16*(4/3*0.64/0.74-1))))<1e-12 and ch[0]==ch[1],ch
# Linear in s6 and s8; a dummy atom has no pairs and coordinates nobody; no parameters or element 95: refused
e6,_,_,_=term(CLUSTER,'1.0','0.0','0.4289','4.4407'); e8,_,_,_=term(CLUSTER,'0.0','1.0','0.4289','4.4407')
ed,gd,_,cd=term(CLUSTER+[(0,0.5,0.5,0.5)],*PBE)
assert abs(e-e6-0.7875*e8)<1e-17 and e6<0 and e8<0 and ed==e and gd[:12]==g and gd[12]==[0.0,0.0,0.0] and cd[:12]==cn and cd[12]==0.0,(e,e6,e8,ed)
out,_,_,_=term(CLUSTER,expect_ok=False); assert 'FAILURE  ADD nan' in out,out
out,_,_,_=term([(1,0,0,0),(95,0,0,3)],*PBE,expect_ok=False); assert 'FAILURE no_d3_parameters ADD nan' in out,out
out,_,_,_=term([(1,0,0,0),(1,0,0,0)],*PBE,expect_ok=False); assert 'ADD nan' in out,out
# Every element with parameters on a 2.3 angstrom grid, heavier before lighter and the reverse, coordination numbers up to 17
# (past every reference).  s-dftd3 on the same geometry: energy, and the gradient summed with weights sin(1), sin(2), ...
ea,ga,fa,ca=term([(z,2.3*(z%7),2.3*((z//7)%7),2.3*(z//49)) for z in list(range(94,47,-1))+list(range(1,48))],*PBE)
mark=sum(v*math.sin(k+1) for k,v in enumerate(v for r in ga for v in r))
assert abs(ea+0.9061621168339946)<2e-8 and abs(mark-0.00475224155031063)<1e-10 and fa<1e-9 and max(ca)>17,(ea,mark,fa,max(ca))   # 1e-8 of the energy is the bohr of src/Units.cpp
print(f'He2 and the coordination number of H2 as by hand; linear in s6 and s8; a dummy atom has no pairs; unset parameters, element 95 and two atoms at one point refused; the 94 elements together: energy within {abs(ea+0.9061621168339946):.1e} and weighted gradient within {abs(mark-0.00475224155031063):.1e} of s-dftd3, central differences within {fa:.1e}: PASS',flush=True)
shutil.rmtree(WORK)
