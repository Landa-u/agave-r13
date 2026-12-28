#!/usr/bin/env python3
"""ADPT-ROKS polarizabilidad de O2 (triplete 1.208 A, Dirac-VWN, TZVP-FIP1) vs campo finito ROKS (zz) y vs tesis Tabla 7.2 (10.44).
Sin Hessiano ROKS el residuo conocido (~-1.5 % en zz) se acota a 3 %, no se corrige."""
import sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import adpt_util as u
w=u.tmp('agave-tesis-o2roks-')
O2=u.diatomic('O','O',1.208); B='TZVP-FIP1'
jobs={'O2_ROKS':((O2,B,'Dirac-VWN','ROKS',9,7,w),dict(adpt=u.ADPOL))}
jobs.update(u.ff_mean('O2ff',O2,B,'ROKS',9,7,w,(('z',1),)))
r=u.par(jobs,3)
x,y,z,m=u.alpha(r['O2_ROKS'][1]); ff=u.ff_alpha(r,'O2ff',(('z',1),)); t=u.refs('O2','ROKS ADPT iterativo')
print('O2 ROKS | ADPT zz | FF zz | ADPT media | tesis ROKS ADPT')
print(f'O2 ROKS | {z:.3f} | {ff:.3f} ({100*(z-ff)/ff:+.2f} %) | {m:.3f} | {t} ({100*(m-t)/t:+.2f} %)',flush=True)
assert -0.03*ff<z-ff<0.005*ff,(z,ff)
assert abs(m-t)<0.025*t,(m,t)      # geometria de la tesis no dada
print('ADPT-ROKS polarizabilidad O2 vs FF y tesis: PASS',flush=True)
