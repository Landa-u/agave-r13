#!/usr/bin/env python3
"""Vibraciones de NH3 (DZVP, Dirac-VWN, AUX_BASIS GENERATED, rejilla 75x302): seis modos, seis traslaciones y rotaciones
proyectadas, invariancia ante rotar. Referencia: deMon 6.3.5 serie (gfortran), DZVP, AUXIS GEN-A2*, FREQUENCY NUMERIC en la misma
geometria (minimo de AGAVE, OPT): 962.4, 1587.9, 1596.4, 3426.5, 3568.2, 3571.0 cm-1. GENERATED == GEN-A2*: tolerancia
15 cm-1 por modo (rejilla adaptativa de deMon contra 75x302; ver test_vibrations.py)."""
import os,sys
sys.path.insert(0,os.path.dirname(__file__))
import freq_util as u
from rot_util import Rax,rotz
D=u.build('hessian_run')
NH3=[('N',-0.1401758637,0.2218616974,-0.1022224666),('H',-0.1370620813,0.2193870927,0.9224104727),
     ('H',0.8367973398,0.2200233104,-0.4111850629),('H',-0.5595593948,-0.6612721005,-0.4090029432)]
DEMON=[962.4,1587.9,1596.4,3426.5,3568.2,3571.0]
BODY='BASIS ELECTRON DZVP\nAUX_BASIS GENERATED\nGRID 75x302\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Dirac-VWN\nTOLERANCE 1e-8\nMAX_CYCLES 200\n'
w1=u.job('nh3',NH3,u.ADPTB,BODY); w2=u.job('nh3_rot',rotz(Rax([2,-1,1],1.1),NH3),u.ADPTB,BODY)
d1,d2=u.par([(u.driver,D,w1),(u.driver,D,w2)],2)
print('prueba | valor AGAVE | referencia | diferencia | resultado')
bad=[]
def rep(name,v,ref,tol):
    ok=abs(v-ref)<=tol; print(f'{name} | {v:.4f} | {ref:.4f} | {v-ref:+.4f} | {"PASS" if ok else "FAIL"}',flush=True)
    if not ok: bad.append(name)
for k,(a,b) in enumerate(zip(d1['W'],DEMON)): rep(f'NH3 omega{k+1} AGAVE vs deMon GEN-A2* (cm-1)',a,b,15.0)
rep('NH3 modos vibracionales',len(d1['W']),6,0); rep('NH3 NTR (no lineal)',d1['NTR'],6,0)
rep('NH3 autovalores proyectados nulos (|e|<1e-12)',sum(1 for e in d1['PE'] if abs(e)<1e-12),6,0)
rep('NH3 autovalores vibracionales positivos',sum(1 for e in d1['PE'] if e>1e-3),6,0); rep('NH3 imaginarias',d1['NIMAG'],0,0)
for k,(a,b) in enumerate(zip(d1['W'],d2['W'])): rep(f'NH3 rotada: omega{k+1} (cm-1)',b,a,3.0)
assert not bad,bad
print('test_vibrations_nh3: PASS')
