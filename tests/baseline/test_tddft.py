#!/usr/bin/env python3
"""TD-DFT de respuesta lineal (src/TDDFT.cpp), DZVP, Dirac-VWN, 75x302.
(a) Davidson contra la diagonalizacion densa de la misma matriz (H2O: Casida, TDA, triplete)
(b) alfa por suma sobre todos los estados contra ADPT (H2 y H2O)
(c) picos contra un impulso RT-ADFT de H2, pasos 2.5 y 1.25 as extrapolados a paso cero
(d) casos fuera de alcance: se rechazan y no escriben archivos"""
import sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import csv,os,re
from concurrent.futures import ThreadPoolExecutor
from math import sin,cos
from pathlib import Path
import adpt_util as u
W=u.tmp('agave-tddft-'); H2=u.diatomic('H','H',0.7414)
TIGHT='RESIDUAL_TOLERANCE 1e-8\nDENSITY_TOLERANCE 1e-8\n'
os.environ['AGAVE_TDDFT_DENSE']=os.environ['AGAVE_TDDFT_DENSITY']='1'
def job(tag,extra,geom=u.H2O,n=5,ref='R',method='Dirac-VWN',na=None,nb=None):
    na=na or (1 if geom==H2 else 5); nb=na if nb is None else nb
    _,out=u.run(tag,geom,'DZVP',method,ref,na,nb,W,adpt=TIGHT+extra)
    return out,Path(W)/tag
def states(d):
    return list(csv.DictReader(open(d/'res_tddft_states.csv')))
TD='TDDFT ON\nTD_TOLERANCE 1e-7\n'
def rt(tag,ax,dt,time):
    F=' '.join('0.005' if c==ax else '0' for c in 'xyz')
    out,d=job(tag,f'RTADFT ON\nRT_STEPS {int(time/dt)}\nRT_TIMESTEP_AS {dt}\nRT_FIELD KICK {F}\nRT_ENERGY_TOLERANCE 1e-9\n',geom=H2)
    assert 'RT-ADFT STATUS: COMPLETED' in out,(tag,out[-800:])
    L=(d/'res.agvchk').read_text(errors='replace').splitlines()
    return [dict(zip(l.split(','),map(float,v.split(',')))) for l,v in zip(L,L[1:]) if l.startswith('step,time_au,')]
# ajuste de frecuencias, el mismo de test_rt_adft
src=(Path(__file__).parent/'test_rt_adft.py').read_text()
exec(src[src.index('def solve'):src.index('bad=[]')])
bad=[]
def rep(name,v,ref,tol):
    ok=abs(v-ref)<=tol; print(f'{name} | {v:.8g} | {ref:.8g} | {v-ref:+.2e} | {"PASS" if ok else "FAIL"}',flush=True)
    if not ok: bad.append(name)
with ThreadPoolExecutor(4) as ex:
    dv={k:ex.submit(job,k,TD+'TD_NSTATES 5\n'+x) for k,x in (('casida',''),('tda','TD_APPROX TDA\n'),('triplete','TD_SPIN TRIPLET\n'))}
    full={k:ex.submit(job,'alfa_'+k,TD+'TD_NSTATES 1000\n',geom=g) for k,g in (('H2',H2),('H2O',u.H2O))}
    R={(ax,dt):ex.submit(rt,f'rt_{ax}{dt}',ax,dt,t) for ax,t in (('z',300),('x',140)) for dt in (2.5,1.25)}
    no={'HF':ex.submit(job,'no_hf','TDDFT ON\n',method='Hartree-Fock'),
        'capa abierta':ex.submit(job,'no_uks','TDDFT ON\n',geom=H2,ref='U',na=2,nb=0),
        'mermin':ex.submit(job,'no_mermin','TDDFT ON\nMERMIN ON\nTEMPERATURE 5000\n',geom=H2),
        'OPT':ex.submit(job,'no_opt','TDDFT ON\nOPT ON\n',geom=H2)}
    print('caso | AGAVE | ref | dif | resultado')
    for k,f in dv.items():
        out,d=f.result(); dense=[float(x) for x in re.findall(r'TDDFT DENSE ROOT \d+ (\S+)',out)]
        v=[float(s['E_Eh'])**(1 if k=='tda' else 2) for s in states(d)]
        assert len(v)==len(dense)==5 and 'TDDFT POSTPROCESS: COMPLETED' in out,(k,out[-1500:])
        assert int(re.findall(r'DAVIDSON iteration (\d+)',out)[-1])>1,k
        rep(f'{k}: davidson - densa, peor raiz',max(abs(a-b) for a,b in zip(v,dense)),0,1e-9)
        rows=[list(map(float,x)) for x in re.findall(r'TDDFT DENSITY \d+ (\S+) (\S+) (\S+)',out)]
        assert len(rows)==5,(k,rows)
        for i,name in enumerate(('traza de la densidad de transicion','traza de la densidad diferencia','dipolo de la densidad - d_n')):
            rep(f'{k}: {name}, peor estado',max(r[i] for r in rows),0,1e-6)
    for k,f in full.items():
        out,d=f.result()
        a,b=(tuple(map(float,re.search(r'alpha %s \(xx yy zz\): (\S+) (\S+) (\S+)'%w,out).groups())) for w in ('sum over states','ADPT'))
        for c,x,y in zip('xyz',a,b): rep(f'{k}: alfa_{c}{c} suma sobre estados contra ADPT',x,y,1e-4*y)
    s=states(full['H2'].result()[1])
    bright={ax:[float(x['E_Eh']) for x in s if abs(float(x['d'+ax]))>1e-3] for ax in 'xz'}
    for ax,w0 in (('z',(0.517,1.313,3.64)),('x',(1.507,))):
        a,b=(response(R[ax,dt].result(),ax,0.005,w0)[0] for dt in (2.5,1.25))
        td=bright[ax][:len(w0)]
        assert len(td)==len(w0),(ax,bright[ax])
        for i,(p,q,t) in enumerate(zip(a,b,td)):
            rep(f'H2 pico {ax}{i+1} (Eh): TD-DFT contra RT a paso cero',t,q+(q-p)/3,2e-4)
    for k,f in no.items():
        out,d=f.result()
        assert 'TDDFT: NOT STARTED' in out and not list(d.glob('*_tddft_*')),(k,out[-800:])
        print(f'{k}: rechazado')
assert not bad,bad
print('TD-DFT: PASS')
