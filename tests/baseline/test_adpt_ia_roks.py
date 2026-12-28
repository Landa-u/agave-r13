#!/usr/bin/env python3
"""ADPT I y A (espin beta, DZVP, Dirac-VWN) de capa abierta: H2O+ y NH2, REFERENCE ROKS vs UKS, contra DeltaSCF.
I = E(N-1)-E(N) (H2O2+ triplete, NH2+ triplete); A = E(N)-E(N+1) (H2O neutra, NH2- cerrada), ambos del mismo SCF.
Hermite: cuadratura de Euler-Maclaurin con (eps, F1) de ADPT en los extremos (quita el 3.er orden del Taylor).
ROKS sin Hessiano completo: el residuo conocido (~-2 %) se acota, no se corrige (PLAN_ROKS.md)."""
import sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import adpt_util as u
w=u.tmp('agave-ia-roks-')
AD='ADPT ON\nADPT_SPECIES ELECTRON\nADPT_SPIN BETA\nADPT_ORBITALS HOMO,LUMO\n'
NH2=u.bent('N','H',1.041,102.7)   # optimizada con AGAVE (LSDA-VWN, TZVP-FIP1)
jobs={}
for m,g in (('w',u.H2O),('n',NH2)):
    jobs[f'{m}_n']=((g,'DZVP','Dirac-VWN','R',5,5,w),dict(adpt=AD))   # cerrada: ROKS=UKS=RKS
    for ref in ('ROKS','U'):
        for k,(na,nb) in (('d',(5,4)),('c',(5,3))): jobs[f'{m}_{ref}_{k}']=((g,'DZVP','Dirac-VWN',ref,na,nb,w),dict(adpt=AD))
r=u.par(jobs,4)
print('sistema ref | I dSCF | I ADPT | I Herm | A dSCF | A ADPT | A Herm (eV)')
for m,name in (('w','H2O+'),('n','NH2')):
    for ref,(rt,at,ht) in (('U',(0.005,0.1,0.05)),('ROKS',(0.02,0.15,0.08))):
        d,c,n=r[f'{m}_{ref}_d'],r[f'{m}_{ref}_c'],r[f'{m}_n']
        I=(c[0]-d[0])*u.HA; A=(d[0]-n[0])*u.HA
        o=lambda x,k: u.orbk(x[1],k)
        ai,aa=o(d,'HOMO')[0],o(d,'LUMO')[0]
        Ih=-u.hermite(o(c,'LUMO'),o(d,'HOMO')); Ah=-u.hermite(o(d,'LUMO'),o(n,'HOMO'))
        print(f'{name} {ref} | {I:.3f} | {ai:.3f} ({100*(ai-I)/abs(I):+.2f} %) | {Ih:.3f} | {A:.3f} | {aa:.3f} ({aa-A:+.3f} eV) | {Ah:.3f}',flush=True)
        assert abs(ai-I)<rt*abs(I)+(0.02 if ref=='U' else 0.05),(name,ref,'I',ai,I)
        assert abs(aa-A)<rt*abs(A)+at,(name,ref,'A',aa,A)
        assert abs(Ih-I)<ht and abs(Ah-A)<ht,(name,ref,'Hermite',Ih,I,Ah,A)
print('ADPT I/A de capa abierta (UKS y ROKS) vs DeltaSCF: PASS',flush=True)
