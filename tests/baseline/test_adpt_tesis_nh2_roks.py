"""ADPT polarizabilidad de NH2, ROKS vs campo finito (ver test_adpt_tesis_nh2).
Tesis Tabla 7.2 da 15.11 (geometria no dada); AGAVE da ~13.1 con la geometria optimizada: se imprime, no se afirma (decision 2026-12-20).
Sin Hessiano ROKS completo queda un residuo ROKS (-0.4 % aqui, -2 % en otras medidas): se acota a 1 %, no se corrige."""
import sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import adpt_util as u
w=u.tmp('agave-tesis-nh2-roks-')
B='TZVP-FIP1'; G=u.bent('N','H',1.041,102.7)   # optimizada con AGAVE (LSDA-VWN, TZVP-FIP1)
ax=(('x',1/3),('y',1/3),('z',1/3))
jobs={'N':((G,B,'Dirac-VWN','ROKS',5,4,w),dict(adpt=u.ADPOL))}
jobs.update(u.ff_mean('Nff',G,B,'ROKS',5,4,w,ax))
r=u.par(jobs,4)
a=u.alpha(r['N'][1])[3]; f=u.ff_alpha(r,'Nff',ax)
print(f'NH2 ROKS | ADPT {a:.3f} | FF {f:.3f} | tesis {u.refs("NH2","ROKS ADPT iterativo")}',flush=True)
assert -0.01*f<a-f<0.005*f,(a,f)   # tras rediagonalizar F por dominio: -0.4 %
print('ADPT polarizabilidad NH2 ROKS vs FF: PASS',flush=True)
