#!/usr/bin/env python3
"""Termostatos de MD contra la teoria y contra otro integrador, con un potencial de Morse (md_modelo.cpp):
Nose-Hoover da <T>=T0 y <K^2>/<K>^2=1+2/g (g=3N-5 en H2, 3N-6 en H2O), sigue las ecuaciones de Martyna (JCP 97, 2635, 1992)
integradas aqui con RK4; Berendsen sin fuerzas da T0+(T-T0)(1-dt/tau)^n; P y L no crecen."""
import math,os,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
BUILD=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve().parent
WORK=Path(tempfile.mkdtemp(prefix='agave-md-termostatos-'))
objs=[str(o) for o in sorted(BUILD.glob('*.o')) if o.name!='main.o']
cmd=['g++','-std=gnu++11','-O2','-fopenmp','-DBATCH','-DAGAVE_OPENMP','-I',str(ROOT/'src'),str(ROOT/'tests/baseline/md_modelo.cpp')]+objs+['-llapacke','-llapack','-lblas','-o',str(WORK/'md')]
p=subprocess.run(cmd,text=True,capture_output=True); assert p.returncode==0,p.stderr[-2000:]
def run(*a):
    r=subprocess.run([str(WORK/'md'),*map(str,a)],env=dict(os.environ,OMP_NUM_THREADS='1'),text=True,capture_output=True,timeout=600); assert r.returncode==0,(a,r.stdout[-300:])
    l=[x.split() for x in r.stdout.splitlines()]
    return {x[0]:float(x[1]) for x in l if len(x)==2},[list(map(float,x[1:])) for x in l if x[0]=='X'],[list(map(float,x[1:])) for x in l if x[0]=='R']
# 100 ps; error estadistico medido con dos semillas: T 0.8 %, cociente 1 %
for s,g in (('h2',1),('h2o',3)):
    o,_,_=run(s,0.5,200000,300,'nhc',3,3000,7,'stat',300)
    want=1+2/g
    assert o['DOF']==g and abs(o['MEAN']/300-1)<0.03 and abs(o['RATIO']/want-1)<0.04 and o['RANGE']<3e-3,(s,o)
    assert max(o['P'],o['L'])<1e-10,(s,o)
    print(f"Nose-Hoover {s}: {g} grados, <T>={o['MEAN']:.1f} K (300), <K2>/<K>2={o['RATIO']:.3f} ({want:.3f}), P y L <= {max(o['P'],o['L']):.0e}: PASS",flush=True)
# sin quitar P y L en cada paso, el hidrogeno acaba solo trasladandose y rotando
for s,tau in (('h2',100),('h2o',20)):
    o,_,_=run(s,0.5,40000,300,'ber',tau,0,7,'stat',300)
    assert abs(o['MEAN']-300)<1 and max(o['P'],o['L'])<1e-10,(s,o)
    print(f"Berendsen {s}: 20 ps, <T>={o['MEAN']:.2f} K, P y L <= {max(o['P'],o['L']):.0e}: PASS",flush=True)
o,_,_=run('h2',0.5,80000,300,'nhc',3,3000,7,'stat',300,'leidas')
assert o['DOF']==1 and abs(o['MEAN']/300-1)<0.05 and max(o['P'],o['L'])<1e-10,o
print(f"velocidades leidas sin P ni L: {o['DOF']:.0f} grado, 40 ps, <T>={o['MEAN']:.1f} K: PASS",flush=True)
_,_,r=run('libre',0.5,20,900,'ber',5,0,7,'traj',300)
dev=max(abs(x[1]-(300+600*0.9**i)) for i,x in enumerate(r)); assert dev<1e-6,dev
print(f'Berendsen sin fuerzas: decaimiento exacto dentro de {dev:.0e} K: PASS',flush=True)
# cadena de 3 en H2: rk4 de las ecuaciones de movimiento contra verlet
FS,KB,ME=41.341373335,3.166811563e-6,1822.888486209*1.00794
def reference(z,v,T,freq,t_fs,h_fs):
    kT=KB*T; w=freq/219474.6313632; Q=[kT/w**2]*3
    def f(y):
        r,u,a,b,c,*_=y; e=math.exp(-(r-1.4)); F=2*0.17*e*(1-e)   # r relativa, masa reducida m/2
        k2=ME/2*u*u
        return [u,-F/(ME/2)-a*u,(k2-kT)/Q[0]-a*b,(Q[0]*a*a-kT)/Q[1]-b*c,(Q[1]*b*b-kT)/Q[2],a,b,c]
    y=[z,v,0,0,0,0,0,0]; h=h_fs*FS
    for _ in range(round(t_fs/h_fs)):
        k1=f(y);k2=f([a+h/2*b for a,b in zip(y,k1)]);k3=f([a+h/2*b for a,b in zip(y,k2)]);k4=f([a+h*b for a,b in zip(y,k3)])
        y=[a+h/6*(b+2*c+2*d+e) for a,b,c,d,e in zip(y,k1,k2,k3,k4)]
    return ME/2*y[1]**2/KB,0.5*ME/2*y[1]**2+0.17*(1-math.exp(-(y[0]-1.4)))**2+sum(q*a*a/2 for q,a in zip(Q,y[2:5]))+kT*sum(y[5:8])
err=[]
for dt in (0.1,0.05):
    _,x,r=run('h2',dt,round(20/dt),300,'nhc',3,3000,7,'traj',300)
    T,c=reference(x[5][0]-x[2][0],x[5][1]-x[2][1],300,3000,20,0.01)
    err.append((abs(r[-1][1]-T),abs(r[-1][3]-c)))
assert err[1][0]<0.01*T and 3.5<err[0][0]/err[1][0]<4.5,(T,err)
print(f'Nose-Hoover frente a RK4 a 20 fs: T={T:.3f} K, error {err[0][0]:.3f} y {err[1][0]:.3f} K con 0.1 y 0.05 fs (orden 2): PASS',flush=True)
