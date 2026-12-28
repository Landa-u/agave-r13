"""ADPT polarizabilidad de NH2 (doblete, Dirac-VWN, TZVP-FIP1), UKS vs campo finito del mismo programa (3 ejes).
ROKS en test_adpt_tesis_nh2_roks."""
import sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import adpt_util as u
w=u.tmp('agave-tesis-nh2-uks-')
B='TZVP-FIP1'; G=u.bent('N','H',1.041,102.7)   # optimizada con AGAVE (LSDA-VWN, TZVP-FIP1)
ax=(('x',1/3),('y',1/3),('z',1/3))
jobs={'N':((G,B,'Dirac-VWN','U',5,4,w),dict(adpt=u.ADPOL))}
jobs.update(u.ff_mean('Nff',G,B,'U',5,4,w,ax))
r=u.par(jobs,4)
a=u.alpha(r['N'][1])[3]; f=u.ff_alpha(r,'Nff',ax)
print(f'NH2 UKS | ADPT {a:.3f} | FF {f:.3f}',flush=True)
assert abs(a-f)<0.005*f,(a,f)
print('ADPT polarizabilidad NH2 UKS vs FF: PASS',flush=True)
