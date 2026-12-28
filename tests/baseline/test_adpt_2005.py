#!/usr/bin/env python3
"""ADPT polarizabilidad media (Dirac-VWN, TZVP-FIP1, aux GENERATED, geometria experimental) vs Flores-Moreno y Koster 2005
(tests/referencias/polarizabilidad_2005.csv, ADP analitico; el auxiliar de aquel trabajo no esta confirmado). Y NH3 y H2O contra campo finito del mismo programa."""
import csv,sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import adpt_util as u
w=u.tmp('agave-adpt-2005-')
G={'H2O':u.H2O,'NH3':u.pyramid('N','H',1.012,106.7),'HF':u.diatomic('H','F',0.917),'CO':u.diatomic('C','O',1.128)}
N={'H2O':5,'NH3':5,'HF':5,'CO':7}
rows=[x for x in csv.DictReader(l for l in open(u.ROOT/'tests/referencias/polarizabilidad_2005.csv') if not l.startswith('#'))]
r=u.par({m:((G[m],'TZVP-FIP1','Dirac-VWN','R',N[m],N[m],w),dict(adpt=u.ADPOL)) for m in G},4)
print('molecula | ADPT | ref 2005 | error % | AGAVE previo')
for x in rows:
    m=x['molecula']; a=u.alpha(r[m][1])[3]; ref=float(x['alpha_media_ref']); prev=float(x['alpha_media_agave'])
    print(f'{m} | {a:.3f} | {ref} | {100*(a-ref)/ref:+.2f} | {prev}',flush=True)
    assert abs(a-ref)<0.02*ref,(m,a,ref)      # geometria aproximada y auxiliar de la referencia no confirmado: 2 %
    assert abs(a-prev)<0.01*prev,(m,a,prev)   # sin regresion respecto al valor registrado de AGAVE
print('ADPT polarizabilidad vs Flores-Moreno 2005: PASS',flush=True)
