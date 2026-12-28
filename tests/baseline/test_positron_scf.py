#!/usr/bin/env python3
"""LiH + e+: HF congelado contra Hofierka 2022, autorrepulsion, ocupacion fraccionaria y reinicio."""
import shutil
from positron_util import HA,KS,WORK,build,run
try:
    # positron casi vacio = blanco congelado, la definicion de Hofierka; las bases ET salen de data/
    for pos in ('ET-STANDARD','ET-DIFFUSE'):
        e=-run(pos,'ADZ','SCF Hartree-Fock\n',1e-6,pos=pos)[1]*HA
        print(f'HF congelado, {pos}: {e:.1f} meV (Hofierka 130)',flush=True); assert abs(e-130)<3
        assert 'WARNING' not in (WORK/pos/'res_summary.txt').read_text()
    # un positron no se repele a si mismo: solo, dft = hf; con lih, valor fijo
    a,b=run('solo_ks','DZV',KS,1,ea=0,eb=0)[0],run('solo_hf','DZV','SCF Hartree-Fock\n',1,ea=0,eb=0)[0]
    print(f'N=1 sin electrones: DFT-HF={a-b:+.1e} Eh',flush=True); assert abs(a-b)<1e-8
    n1=run('n1','DZV',KS,1)[0]
    for x in ('_summary.txt','.scf.tex','.out'): assert 'smallest exponent' in (WORK/'n1'/f'res{x}').read_text(),x
    print(f'LiH+e+ DFT: {n1:.8f} Eh',flush=True); assert abs(n1+7.91234165)<1e-6
    # ocupacion fraccionaria: AUTO no puede restringir
    for tag,q in (('e+ 0.5',dict(npos=0.5)),('e- 2.5/2',dict(npos=0,ea=2.5))):
        a,b=(run(tag.replace('/','_')+r,'DZV','SCF Hartree-Fock\n',ref=r,**q)[0] for r in ('AUTO','U'))
        print(f'{tag}: AUTO-U={a-b:+.1e} Eh',flush=True); assert abs(a-b)<1e-7
    s=(WORK/'e+ 0.5U'/'res_summary.txt').read_text(); assert 'particles alpha/beta: 0.5/0' in s,s   # se informa la fraccion
    e=run('restart','DZV',KS+'EPC BN\n',0.05,build('positron_restart'))
    print('BN entero, desde el inicio y desde el ciclo 3:',*e,flush=True); assert min(e)<-7 and max(e)-min(e)<1e-7
    print('PASS')
finally: shutil.rmtree(WORK,ignore_errors=True)
