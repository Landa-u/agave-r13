#!/usr/bin/env python3
"""alpha(H) (Dirac-VWN, TZVP-FIP1, UKS) contra la malla: el +7 % contra la tesis (4.86) de 75x302 es error de cuadratura, no de ADPT.
ADPT = campo finito en cada malla; 99x590 y 150x974 caen a ~1 % de la tesis. Medido: 5.202, 4.838, 4.915 (ADPT)."""
import sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import adpt_util as u
w=u.tmp('agave-malla-h-')
B='TZVP-FIP1';H=u.xyz([('H',0,0,0)]);F=0.0003;G=('75x302','99x590','150x974');TESIS=u.refs('H','ROKS ADPT iterativo')
jobs={}
for g in G:
    jobs[f'a_{g}']=((H,B,'Dirac-VWN','U',1,0,w),dict(adpt=u.ADPOL,grid=g))
    for s,v in (('p',F),('m',-F)): jobs[f'f_{g}_{s}']=((H,B,'Dirac-VWN','U',1,0,w),dict(adpt=u.ADFF,grid=g,field=f'0 0 {v}'))
r=u.par(jobs,3);al={}
for g in G:
    a=u.alpha(r[f'a_{g}'][1])[3];ff=u.ff_alpha({f'x_z{s}':r[f'f_{g}_{s}'] for s in 'pm'},'x',(('z',1),),F=F)
    al[g]=a;print(f'{g}: ADPT {a:.4f}  FF {ff:.4f}  ({100*(a-TESIS)/TESIS:+.1f} % vs tesis {TESIS})',flush=True)
    assert abs(a-ff)<0.005*ff,(g,a,ff)                 # ADPT = campo finito en la misma malla
assert al['75x302']>1.05*TESIS and al['75x302']>1.05*al['99x590'],al        # la malla por defecto sobreestima 5-8 %
assert all(abs(al[g]-TESIS)<0.03*TESIS for g in G[1:]),al                   # mallas finas: a 3 % de la tesis
print('test_adpt_malla_h: PASS')
