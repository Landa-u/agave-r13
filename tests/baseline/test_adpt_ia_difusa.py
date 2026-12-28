#!/usr/bin/env python3
"""ADPT I y A de H2O (Dirac-VWN, UKS) vs DeltaSCF en DZVP, TZVP-FIP1 y AUG-CC-PVDZ.
ADPT es Taylor de 2.o orden en la ocupacion: difiere de DeltaSCF por terminos de 3.er orden.
Control independiente: cuadratura de Euler-Maclaurin con (eps, F1) de ADPT en los dos extremos (error 4.o orden)."""
import sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import adpt_util as u
w=u.tmp('agave-ia-difusa-')
AD='ADPT ON\nADPT_SPECIES ELECTRON\nADPT_SPIN ALPHA\nADPT_ORBITALS HOMO,LUMO\n'
BAS=('DZVP','TZVP-FIP1','AUG-CC-PVDZ')
jobs={f'{b}_{k}':((u.H2O,b,'Dirac-VWN','U',na,nb,w),dict(adpt=AD)) for b in BAS for k,(na,nb) in (('n',(5,5)),('c',(4,5)),('a',(6,5)))}
r=u.par(jobs,4)
err={}
print('base | I dSCF | I ADPT | I Hermite | A dSCF | A ADPT | A Hermite (eV)')
for b in BAS:
    E={k:r[f'{b}_{k}'][0] for k in 'nca'}; o={k:{x:u.orbk(r[f'{b}_{k}'][1],x) for x in ('HOMO','LUMO')} for k in 'nca'}
    I=(E['c']-E['n'])*u.HA; A=(E['n']-E['a'])*u.HA
    Ih=-u.hermite(o['c']['LUMO'],o['n']['HOMO']); Ah=-u.hermite(o['n']['LUMO'],o['a']['HOMO'])
    ai,aa=o['n']['HOMO'][0],o['n']['LUMO'][0]
    print(f'{b} | {I:.3f} | {ai:.3f} ({100*(ai-I)/I:+.1f} %) | {Ih:.3f} | {A:.3f} | {aa:.3f} ({aa-A:+.2f} eV) | {Ah:.3f}',flush=True)
    # I: ADPT dentro de 3 % de DeltaSCF (3.er orden); Hermite a 0.05 eV
    assert abs(ai-I)<0.03*I,(b,ai,I)
    assert abs(Ih-I)<0.05,(b,Ih,I)
    # A (anion no ligado, base finita): Hermite a 0.25 eV
    assert abs(Ah-A)<0.25,(b,Ah,A)
    err[b]=abs(aa-A)
# con difusas la A de ADPT mejora: el error cae a menos de la mitad del de DZVP y de TZVP-FIP1
assert err['AUG-CC-PVDZ']<0.3 and err['AUG-CC-PVDZ']<0.5*min(err['DZVP'],err['TZVP-FIP1']),err
print('ADPT I/A H2O vs DeltaSCF (bases sin y con difusas): PASS',flush=True)
