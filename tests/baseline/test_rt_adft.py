#!/usr/bin/env python3
"""RT-ADFT (src/RTADFT.cpp, Magnus de punto medio), H2 y H2O, DZVP, Dirac-VWN, 75x302.
(a) impulso y evolucion sin campo: norma, energia, idempotencia; sin impulso no se mueve nada
(b) orden 2 en el paso con un pulso gaussiano (10, 5 y 2.5 as)
(c) alfa estatica = suma de c_n/w_n del dipolo tras el impulso, contra ADPT (H2 singlete zz y xx; triplete UKS xx)
(d) primeras excitaciones contra TDLDA de pyscf 2.15.1 (misma base cartesiana y geometria, Coulomb sin ajuste auxiliar)
(e) H2O con las tolerancias por defecto: no se detiene."""
import sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import re
from concurrent.futures import ThreadPoolExecutor
from math import sin,cos
from pathlib import Path
import adpt_util as u
W=u.tmp('agave-rt-'); H2=u.diatomic('H','H',0.7414)
PYSCF=dict(z=(0.516557,1.313091,3.637716),x=(1.513094,),t=(1.440687,1.653133))   # Eh; t: triplete, eje x
TIGHT='RESIDUAL_TOLERANCE 1e-8\nDENSITY_TOLERANCE 1e-8\n'
def rt(tag,steps,dt,field,geom=H2,ref='R',na=1,nb=1,tol='1e-9',extra='RT_ENERGY_TOLERANCE 1e-9\n'):
    _,out=u.run(tag,geom,'DZVP','Dirac-VWN',ref,na,nb,W,tol=tol,adpt=f'{TIGHT}RTADFT ON\nRT_STEPS {steps}\nRT_TIMESTEP_AS {dt}\nRT_FIELD {field}\n{extra}')
    assert 'RT-ADFT STATUS: COMPLETED' in out,(tag,out[-800:])
    L=(Path(W)/tag/'res.agvchk').read_text(errors='replace').splitlines()
    r=[dict(zip(l.split(','),map(float,v.split(',')))) for l,v in zip(L,L[1:]) if l.startswith('step,time_au,')]
    assert len(r)==steps,(tag,len(r))
    return r
def solve(A,b):
    n=len(b); M=[r[:]+[v] for r,v in zip(A,b)]
    for i in range(n):
        p=max(range(i,n),key=lambda k:abs(M[k][i])); M[i],M[p]=M[p],M[i]
        for k in range(n):
            if k!=i: f=M[k][i]/M[i][i]; M[k]=[x-f*y for x,y in zip(M[k],M[i])]
    return [M[i][n]/M[i][i] for i in range(n)]
def lsq(J,y):
    n=len(J[0]); return solve([[sum(r[i]*r[j] for r in J) for j in range(n)] for i in range(n)],[sum(r[i]*v for r,v in zip(J,y)) for i in range(n)])
def response(rows,ax,F,w):
    """dipolo = suma a_n sin(w_n(t-dt/2)) (Gauss-Newton desde w); devuelve (w, alfa(0), residuo)."""
    dt=rows[0]['time_au']; t=[r['time_au']-dt/2 for r in rows]; y=[r['delta_dipole_'+ax] for r in rows]; w=list(w); n=len(w)
    a=lsq([[sin(x*s) for x in w] for s in t],y)
    for _ in range(30):
        R=[v-sum(p*sin(q*s) for p,q in zip(a,w)) for s,v in zip(t,y)]
        d=lsq([[sin(q*s) for q in w]+[p*s*cos(q*s) for p,q in zip(a,w)] for s in t],R)
        a=[p+e for p,e in zip(a,d)]; w=[q+e for q,e in zip(w,d[n:])]
    # el campo dura un paso: factor sinc(w dt/2) de cada modo
    return w,sum(p/(F*dt)*(q*dt/2)/sin(q*dt/2)/q for p,q in zip(a,w)),max(map(abs,R))
bad=[]
def rep(name,v,ref,tol):
    ok=abs(v-ref)<=tol; print(f'{name} | {v:.6g} | {ref:.6g} | {v-ref:+.2e} | {"PASS" if ok else "FAIL"}',flush=True)
    if not ok: bad.append(name)
F=0.005; G='GAUSSIAN 0.05 0 0.1 40 12 0.5'; T=dict(ref='U',na=2,nb=0)
JOBS={'none':(3,10,'NONE'),'kz':(30,10,f'KICK 0 0 {F}'),'kx':(14,10,f'KICK {F} 0 0'),'strong':(12,5,'KICK 0 0 0.5'),
      'g10':(8,10,G),'g5':(16,5,G),'g2.5':(32,2.5,G)}
with ThreadPoolExecutor(2) as ex:
    fs={k:ex.submit(rt,k,*a) for k,a in JOBS.items()}
    fs['trip']=ex.submit(rt,'trip',30,10,f'KICK {F} 0 0',**T)
    fs['h2o']=ex.submit(rt,'h2o',3,5,'KICK 0 0 0.01',geom=u.H2O,na=5,nb=5,tol='1e-7',extra='')
    ad={'s':ex.submit(u.run,'adpt_s',H2,'DZVP','Dirac-VWN','R',1,1,W,adpt=TIGHT+u.ADPOL),'t':ex.submit(u.run,'adpt_t',H2,'DZVP','Dirac-VWN','U',2,0,W,adpt=TIGHT+u.ADPOL)}
    r={k:f.result() for k,f in fs.items()}; al={k:u.alpha(f.result()[1]) for k,f in ad.items()}
print('caso | AGAVE | ref | dif | resultado')
rep('norma, peor paso',max(abs(x['particle_number']-(10 if k=='h2o' else 2)) for k,v in r.items() for x in v),0,1e-10)
rep('idempotencia, peor paso',max(x['idempotency_max'] for v in r.values() for x in v),0,1e-10)
spread=lambda v:max(x['total_energy'] for x in v)-min(x['total_energy'] for x in v)
rep('sin campo: dipolo inducido',max(abs(x['delta_dipole_z']) for x in r['none']),0,1e-8)
rep('sin campo: deriva de E (Eh)',spread(r['none']),0,1e-8)
gain=r['strong'][0]['total_energy']-r['none'][0]['total_energy']
print(f'impulso fuerte: energia absorbida {gain:.5f} Eh'); assert gain>1e-3,gain
rep('tras el impulso fuerte: deriva de E / absorbida',spread(r['strong'])/gain,0,1e-3)
for k in ('delta_dipole_x','delta_dipole_z','field_free_energy'):
    a,b,c=(r[g][-1][k] for g in ('g10','g5','g2.5')); rep(f'orden: (10-5)/(5-2.5) en {k}',(a-b)/(b-c),4,1)
for tag,ax,ref,a,w0 in (('kz','z','s',2,PYSCF['z']),('kx','x','s',0,PYSCF['x']),('trip','x','t',0,PYSCF['t'])):
    w,alfa,res=response(r[tag],ax,F,w0); print(f'{tag}: w = {" ".join("%.5f"%x for x in w)} Eh, residuo {res:.1e}')
    rep(f'{tag}: alfa_{ax}{ax} contra ADPT',alfa,al[ref][a],0.005*al[ref][a])
    rep(f'{tag}: primera excitacion contra pyscf (Eh)',w[0],w0[0],0.01*w0[0])
print('H2O con tolerancias por defecto:',' '.join('%d'%x['inner_iterations'] for x in r['h2o']),'iteraciones')
assert not bad,bad
print('RT-ADFT: PASS')
