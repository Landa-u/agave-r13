#!/usr/bin/env python3
"""ADPT polarizabilidad (Dirac-VWN, TZVP-FIP1, aux GENERATED) de H y O2 (triplete, 1.208 A), UKS, vs campo finito del mismo programa
y vs tesis Flores-Moreno Tabla 7.2 (tests/referencias/roks_adpt_tesis.csv). H: ROKS = UKS (un dominio); desviacion conocida
+7 % contra la tesis (no es el auxiliar: GENERATED == GEN-A2*; la tesis pudo usar GEN-A2 sin estrella), se acota, no se corrige. O2 ROKS: test_adpt_tesis_o2roks.py."""
import sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import adpt_util as u
w=u.tmp('agave-tesis-')
B='TZVP-FIP1'
H=u.xyz([('H',0,0,0)]); O2=u.diatomic('O','O',1.208)
jobs={'H_U':((H,B,'Dirac-VWN','U',1,0,w),dict(adpt=u.ADPOL)),'H_ROKS':((H,B,'Dirac-VWN','ROKS',1,0,w),dict(adpt=u.ADPOL)),
      'O2_U':((O2,B,'Dirac-VWN','U',9,7,w),dict(adpt=u.ADPOL))}
jobs.update(u.ff_mean('Hff',H,B,'U',1,0,w,(('z',1),),F=0.0003))   # H es muy polarizable: con 0.002 la hiperpolarizabilidad da 5.30
ax=(('z',1/3),('x',2/3)); jobs.update(u.ff_mean('O2ff',O2,B,'U',9,7,w,ax))
r=u.par(jobs,4)
print('sistema | ADPT UKS | ADPT ROKS | FF UKS | tesis ROKS ADPT | tesis UKS ADPT')
hu,hr=u.alpha(r['H_U'][1])[3],u.alpha(r['H_ROKS'][1])[3]; ffh=u.ff_alpha(r,'Hff',(('z',1),),F=0.0003)
t=u.refs('H','ROKS ADPT iterativo')
print(f'H | {hu:.3f} | {hr:.3f} | {ffh:.3f} | {t} | {u.refs("H","UKS ADPT analitico (6.67)")} ({100*(hr-t)/t:+.1f} %)',flush=True)
assert abs(hr-hu)<0.005*hu and abs(hu-ffh)<0.005*ffh,(hu,hr,ffh)
assert abs(hr-t)<0.10*t,(hr,t)
au=u.alpha(r['O2_U'][1])[3]; ffu=u.ff_alpha(r,'O2ff',ax); tu=u.refs('O2','UKS ADPT analitico')
print(f'O2 | {au:.3f} | - | {ffu:.3f} | - | {tu} ({100*(au-tu)/tu:+.1f} %)',flush=True)
assert abs(au-ffu)<0.005*ffu,(au,ffu)     # UKS: ADPT analitico = campo finito
assert abs(au-tu)<0.02*tu,(au,tu)         # geometria de la tesis no dada: 2 %
print('ADPT polarizabilidad H y O2 (UKS) vs FF y tesis: PASS',flush=True)
