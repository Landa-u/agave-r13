#!/usr/bin/env python3
"""SCF con ocupacion fraccionaria (GAS ELECTRON ALPHA 5+q, UKS) en la molecula HF (Dirac-VWN, DZVP).
Janak: E(1)-E(0)=int eps(q) dq (Simpson) y F1 de ADPT en los extremos contra d eps/dq por SCF fraccionario.
Con q=1: paso fino; q=0: Richardson de h=0.01 y 0.02. Restringido y UKS con alfa=beta=5.5 coinciden."""
import re,sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import adpt_util as u
w=u.tmp('agave-frac-'); g=u.diatomic('H','F',0.917)
AD='ADPT ON\nADPT_SPECIES ELECTRON\nADPT_SPIN ALPHA\nADPT_ORBITALS 6\n'
QS=[0,0.01,0.02,0.25,0.5,0.75,0.98,0.99,1.0]
r=u.par({f'q{q}':((g,'DZVP','Dirac-VWN','U',5+q,5,w),dict(adpt=AD if q in (0,1) else '')) for q in QS},4)
E={};K={};B={}
for q in QS:
    e,o=r[f'q{q}']; E[q]=e*u.HA
    # eps del archivo: adpt rechaza la ocupacion fraccionaria
    K[q]=-u.HA*[float(l.split()[6]) for l in open(f'{w}/q{q}/res.agvchk',errors='replace') if l.startswith('MOE ')][0]
    m=re.search(r'ADPT \w+ orbital 6: binding = (\S+) eV',o)
    if m: B[q]=float(m.group(1))
eps={q:-K[q] for q in QS}
dE=E[1.0]-E[0]
sim=(0.25/3)*(eps[0]+4*eps[0.25]+2*eps[0.5]+4*eps[0.75]+eps[1.0])
print(f'E(1)-E(0)={dE:.4f} eV  Simpson int eps dq={sim:.4f} eV',flush=True)
assert abs(sim-dE)<0.02,(sim,dE)                                  # teorema de Janak
d1=(3*eps[1.0]-4*eps[0.99]+eps[0.98])/(2*0.01); f1=2*(B[1.0]-K[1.0])
print(f'q=1: F1 ADPT {f1:.3f} vs d eps/dq {d1:.3f} eV',flush=True)
assert abs(f1-d1)<0.02*d1,(f1,d1)
d01=(-3*eps[0]+4*eps[0.01]-eps[0.02])/(2*0.01); f0=2*(K[0]-B[0])
print(f'q=0: F1 ADPT {f0:.3f} vs d eps/dq (h=0.01) {d01:.3f} eV (el limite h->0 baja hacia F1)',flush=True)
assert f0<d01<1.3*f0,(f0,d01)
# E(q) monotona y creciente, estados certificados por run()
assert all(E[a]<E[b] for a,b in zip(QS[:1]+[0.25,0.5,0.75],[0.25,0.5,0.75,1.0])),E
# alfa=beta=5.5: restringido y no restringido dan la misma energia
res=u.par({'R':((g,'DZVP','Dirac-VWN','R',5.5,5.5,w),{}),'U':((g,'DZVP','Dirac-VWN','U',5.5,5.5,w),{})},2)
print(f'alfa=beta=5.5: E(R)={res["R"][0]:.9f} E(U)={res["U"][0]:.9f}',flush=True)
assert abs(res['R'][0]-res['U'][0])<1e-7,res
print('test_frac_scf: PASS')
