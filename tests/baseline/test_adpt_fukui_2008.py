#!/usr/bin/env python3
"""Fukui condensado (Mulliken) de H2O y NH3 (Dirac-VWN, DZVP, aux GENERATED, geometria optimizada con AGAVE al mismo nivel)
vs Flores-Moreno et al. JCP 129, 224105 (2008) Tabla I (tests/referencias/fukui_condensado_2008.csv, columna analitica).
f-: 0.01 por atomo. f+: residuo conocido de O/N (hasta 0.06) por la base auxiliar; se acota, no se corrige."""
import csv,sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import adpt_util as u
w=u.tmp('agave-fukui-')
S={'H2O':u.H2O,'NH3':u.pyramid('N','H',1.012,106.7)}
OPT='OPT ON\nOPT_MAX_CYCLES 60\n'
r=u.par({m+'_opt':((S[m],'DZVP','Dirac-VWN','R',5,5,w),dict(adpt=OPT)) for m in S},2)
sym={'H2O':{'OXYGEN':'O','HYDROGEN':'H'},'NH3':{'NITROGEN':'N','HYDROGEN':'H'}}
geo={}
for m in S:
    assert 'OPT STATUS: CONVERGED' in r[m+'_opt'][1],m
    L=(w+'/'+m+'_opt/res_opt_trajectory.xyz');L=open(L).read().strip().split('\n');n=int(L[0])
    geo[m]=f'{n}\n\n'+'\n'.join(L[-n:])+'\n'
AD='ADPT ON\nADPT_SPECIES ELECTRON\nADPT_SPIN ALPHA\nADPT_ORBITALS HOMO,LUMO\n'
q=u.par({m:((geo[m],'DZVP','Dirac-VWN','R',5,5,w),dict(adpt=AD)) for m in S},2)
ref=[x for x in csv.DictReader(l for l in open(u.ROOT/'tests/referencias/fukui_condensado_2008.csv') if not l.startswith('#'))]
print('molecula atomo | f- AGAVE | f- ref | f+ AGAVE | f+ ref')
for m in S:
    F={}
    for x in csv.DictReader(open(w+'/'+m+'/res_adpt_fukui.csv')): F.setdefault((x['kind'],sym[m][x['element']]),[]).append(float(x['condensed_fukui']))
    for x in (y for y in ref if y['molecula']==m):
        a=x['atomo']; fm,fp=F['f_minus',a],F['f_plus',a]
        print(f"{m} {a} | {fm[0]:.4f} | {x['f_minus_ref']} | {fp[0]:.4f} | {x['f_plus_ref']}",flush=True)
        assert all(abs(v-float(x['f_minus_ref']))<0.01 for v in fm),(m,a,fm,x['f_minus_ref'])
        assert all(abs(v-float(x['f_plus_ref']))<0.06 for v in fp),(m,a,fp,x['f_plus_ref'])
print('ADPT Fukui condensado vs Flores-Moreno 2008: PASS',flush=True)
