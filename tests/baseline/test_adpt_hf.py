#!/usr/bin/env python3
"""ADPT con SCF Hartree-Fock: no definido (la respuesta usa el ajuste auxiliar del funcional), debe rechazarse con aviso.
Ademas, I y A de la molecula HF (fluoruro de hidrogeno, Dirac-VWN, DZVP, UKS) vs DeltaSCF y cuadratura de Hermite."""
import re,subprocess,sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import adpt_util as u
w=u.tmp('agave-adpt-hf-')
AD='ADPT ON\nADPT_SPECIES ELECTRON\nADPT_SPIN ALPHA\nADPT_ORBITALS HOMO,LUMO\n'
e,out=u.run('hf_scf',u.H2O,'DZVP','Hartree-Fock','R',5,5,w)   # el SCF HF solo converge
assert e<-75.9,e
_,o=u.run('hf_adpt',u.H2O,'DZVP','Hartree-Fock','R',5,5,w,adpt=AD)
assert 'ADPT needs an ADFT reference' in o and 'ADPT HOMO' not in o,o[-400:]
print('ADPT con SCF Hartree-Fock rechazado con aviso: PASS',flush=True)
g=u.diatomic('H','F',0.917)
BAS=('DZVP','AUG-CC-PVDZ')
r=u.par({f'{b}_{k}':((g,b,'Dirac-VWN','U',na,nb,w),dict(adpt=AD)) for b in BAS for k,(na,nb) in (('n',(5,5)),('c',(4,5)),('a',(6,5)))},4)
for b in BAS:
    E={k:r[f'{b}_{k}'][0] for k in 'nca'}; o={k:{x:u.orbk(r[f'{b}_{k}'][1],x) for x in ('HOMO','LUMO')} for k in 'nca'}
    I=(E['c']-E['n'])*u.HA; A=(E['n']-E['a'])*u.HA
    Ih=-u.hermite(o['c']['LUMO'],o['n']['HOMO']); Ah=-u.hermite(o['n']['LUMO'],o['a']['HOMO'])
    ai,aa=o['n']['HOMO'][0],o['n']['LUMO'][0]
    print(f'molecula HF {b}: I dSCF {I:.3f} ADPT {ai:.3f} ({100*(ai-I)/I:+.1f} %) Hermite {Ih:.3f} | A dSCF {A:.3f} ADPT {aa:.3f} ({aa-A:+.2f} eV) Hermite {Ah:.3f}',flush=True)
    # I: 3.er orden <3 %; A: anion no ligado, ADPT 2.o orden falla (dif. >2 eV), Hermite a 0.4 eV (4.o orden residual)
    assert abs(ai-I)<0.03*I and abs(Ih-I)<0.05,(b,ai,Ih,I)
    assert abs(Ah-A)<0.4,(b,Ah,A)
print('ADPT I/A molecula HF vs DeltaSCF: PASS',flush=True)
