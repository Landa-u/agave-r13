#!/usr/bin/env python3
"""alfa de ADPT continua con la geometria (H2 DZVP, paso 0.0025 A) con ADPT_KERNEL_RHO_MIN 1e-5; valor contra deMon 6.3.5, malla (200,1202)."""
import adpt_util as u
W=u.tmp('agave-alfa-cont-');D=[0.75+0.0025*k for k in range(9)]
def job(d,extra=''): return ((u.diatomic('H','H',d),'DZVP','Dirac-VWN','R',1,1,W),dict(adpt=u.ADPOL+extra,tol='1e-9'))
r=u.par({f'{d:.4f}':job(d,'ADPT_KERNEL_RHO_MIN 1e-5\n') for d in D})
zz=[u.alpha(r[f'{d:.4f}'][1])[2] for d in D]
d2=[abs(zz[k-1]-2*zz[k]+zz[k+1]) for k in range(1,len(D)-1)]
print('alfa_zz',*zz,'| segunda diferencia maxima %.5f'%max(d2),flush=True)
assert max(d2)<0.001,d2   # sin suavizar llega a 0.04
ref=6.895892;v=zz[6]      # 0.765 A
print(f'alfa_zz(0.765 A) {v:.4f} deMon {ref:.4f}',flush=True)
assert abs(v-ref)<0.003*ref,(v,ref)
print('test_adpt_alfa_continua: PASS')
