#!/usr/bin/env python3
"""ruido de energia ADFT: H2O, NH3 y CO (DZVP) certifican a 1e-12 en pocos ciclos; E contra deMon 6.3.5 sin modos cortados (MATINV TOL=1e-9)."""
import re
import adpt_util as u
W=u.tmp('agave-scf-ruido-')
G={'H2O':(u.H2O,5,-75.887850008),'NH3':(u.pyramid('N','H',1.0116,106.7),5,-56.091306246),'CO':(u.diatomic('C','O',1.128),7,-112.439753322)}
r=u.par({k:((g,'DZVP','Dirac-VWN','R',n,n,W),dict(tol='1e-12',cycles=30,adpt='RESIDUAL_TOLERANCE 1e-11\n')) for k,(g,n,_) in G.items()},3)
for k,(E,out) in r.items():
    c=len(re.findall(r'^Energy: \d+ ',out,re.M))
    print(f'{k} E {E:.9f} deMon {G[k][2]:.9f} dif {1e6*(E-G[k][2]):+.1f} uEh ciclos {c}',flush=True)
    assert c<=25 and abs(E-G[k][2])<1.2e-5,(k,c)
print('test_scf_ruido: PASS')
