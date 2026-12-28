#!/usr/bin/env python3
"""Vibraciones de H2O y H2 (DZVP, Dirac-VWN, AUX_BASIS GENERATED, rejilla 75x302) con el Hessiano FD del gradiente.
Referencia: deMon 6.3.5 serie (gfortran), DZVP, AUXIS GEN-A2*, FREQUENCY NUMERIC, en la misma geometria (minimos de AGAVE):
H2O 1559.8, 3742.8, 3871.6 cm-1 (IR 86.9/8.9/59.1 km/mol: DIPOLE de deMon en H1 +-0.005 A, ORBITALS CARTESIAN, modos de AGAVE;
el INTENSITY de FREQUENCY NUMERIC de deMon imprime 81.0/6.7/50.7: pondera dos veces por 1/sqrt(m)
(freq/tools/intensity.f:60 tras MODES con WEIGHT), no se usa); H2 E=-1.137402 Eh, 4210.7 cm-1. GENERATED de AGAVE == GEN-A2* (genaux.f: mismos
exponentes y capas; H2O 15 conjuntos, 35 capas, 137 funciones). Contra GEN-A2 de deMon habria -28/+8/+6 cm-1 en H2O
y +110 en H2: era otro auxiliar, no un error de AGAVE. Rejilla adaptativa de deMon contra 75x302: tolerancia 8 cm-1.
Geometrias: minimos de AGAVE con este mismo modelo (OPT, fuerza maxima < 3e-5 Eh/bohr)."""
import math,os,subprocess,sys
sys.path.insert(0,os.path.dirname(__file__))
import freq_util as u
D=u.build('hessian_run')
H2O=[('O',0.0,0.0,-0.3945564308),('H',0.0,0.7735055137,0.1972793266),('H',0.0,-0.7735060884,0.1972771042)]
H2=[('H',0,0,-0.3825181949),('H',0,0,0.3825181949)]
DEMON_H2O=[1559.8,3742.8,3871.6]; DEMON_H2=4210.7; IR_H2O=[86.9,8.9,59.1]
from rot_util import Rax,rotz
BODY='BASIS ELECTRON DZVP\nAUX_BASIS GENERATED\nGRID 75x302\nGAS ELECTRON ALPHA {n}\nGAS ELECTRON BETA {n}\nSCF Dirac-VWN\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-7\nMAX_CYCLES 200\n'   # el residuo que usa FREQUENCY; con el de defecto el driver suelto se aparta 0.46 cm-1
w1=u.job('h2o',H2O,u.ADPTB,BODY.format(n=5)); w2=u.job('h2o_rot',rotz(Rax([1,2,3],0.9),H2O),u.ADPTB,BODY.format(n=5))
w3=u.job('h2o_batch',H2O,u.ADPTB,BODY.format(n=5)+'FREQUENCY ON\nTHERMO ON\nTHERMO_TMIN 100\nTHERMO_TMAX 2000\nTHERMO_TSTEP 100\n'); w4=u.job('h2',H2,u.ADPTB,BODY.format(n=1))
def batch(w):
    p=subprocess.run([str(u.EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'),AGAVE_LANG='en'),text=True,capture_output=True,timeout=1800)
    return p.stdout+p.stderr
d1,d2,out3,d4=u.par([(u.driver,D,w1),(u.driver,D,w2),(batch,w3),(u.driver,D,w4,'0.005','-','0','all',0.05,5)],4)
print('prueba | valor AGAVE | referencia | diferencia | resultado')
bad=[]
def rep(name,v,ref,tol,info=False):
    ok=abs(v-ref)<=tol; res='INFO' if info else ('PASS' if ok else 'FAIL')
    print(f'{name} | {v:.4f} | {ref:.4f} | {v-ref:+.4f} | {res}',flush=True)
    if not ok and not info: bad.append(name)
for k,(a,b) in enumerate(zip(d1['W'],DEMON_H2O)): rep(f'H2O omega{k+1} AGAVE vs deMon GEN-A2* (cm-1)',a,b,8.0)
rep('H2O modos vibracionales',len(d1['W']),3,0); rep('H2O NTR (no lineal)',d1['NTR'],6,0)
rep('H2O autovalores proyectados nulos (|e|<1e-12)',sum(1 for e in d1['PE'] if abs(e)<1e-12),6,0)
rep('H2O autovalores vibracionales positivos',sum(1 for e in d1['PE'] if e>1e-3),3,0); rep('H2O imaginarias',d1['NIMAG'],0,0)
rep('H2O ZPE (Eh) vs 1/2 sum omega',d1['ZPE'],0.5*sum(d1['W'])/219474.6313632,1e-9)
for k,(a,b) in enumerate(zip(d1['W'],d2['W'])): rep(f'H2O rotada: omega{k+1} (cm-1)',b,a,3.0)
fr=[float(l.split()[0]) for l in out3.split('FREQUENCIES (cm-1):')[1].splitlines()[0].split()] if 'FREQUENCIES (cm-1):' in out3 else []
rep('FREQUENCY ON (agave_batch): numero de frecuencias',len(fr),3,0)
for k,(a,b) in enumerate(zip(fr,d1['W'])): rep(f'FREQUENCY ON: omega{k+1} contra driver',a,b,0.05)
csvf=[float(l.split(',')[1]) for l in open(u.WORK/'h2o_batch/result_frequencies.csv').read().splitlines()[1:4]]
rep('result_frequencies.csv contra salida',max(abs(a-b) for a,b in zip(csvf,fr)),0.0,0.01)
ir=[float(l.split(',')[2]) for l in open(u.WORK/'h2o_batch/result_frequencies.csv').read().splitlines()[1:4]]
for k,(a,b) in enumerate(zip(ir,IR_H2O)): rep(f'H2O IR{k+1} AGAVE vs dipolos de deMon (km/mol)',a,b,2.0)
rep('IR impresa en salida',len(out3.split('IR INTENSITIES (km/mol):')[1].splitlines()[0].split()) if 'IR INTENSITIES' in out3 else 0,3,0)
import re
tm=re.search(r'THERMO RRHO: ZPE=(\S+) kJ/mol H=(\S+) kJ/mol S=(\S+) J/\(K mol\) G=(\S+) kJ/mol Cp=(\S+)',out3)
assert tm and 'THERMO: T=298.15 K P=1.0000 bar sigma=2 multiplicity=1 imaginary_neglected=0' in out3,out3[-1500:]
zpe,hh,ss,gg,cp=map(float,tm.groups())   # deMon 6.3.5 (298.15 K, 1 bar, sus frecuencias): H 9.93 kJ/mol, S 189.07, Cp 33.51 J/K/mol
rep('THERMO H2O 298 K: H vs deMon (kJ/mol)',hh,9.93,0.06); rep('THERMO H2O 298 K: S vs deMon (J/K/mol)',ss,189.07,0.1); rep('THERMO H2O 298 K: Cp vs deMon (J/K/mol)',cp,33.51,0.05)
rep('THERMO H2O: ZPE = Vibrations.zpe',zpe,d1['ZPE']*2625.4996394799,0.01); rep('THERMO H2O: G = H - TS',gg,hh-298.15*ss/1000,0.002)
sc=[l.split(',') for l in open(u.WORK/'h2o_batch/result_thermo.csv').read().splitlines()[2:]]
rep('result_thermo.csv: 20 temperaturas (100-2000 K)',len(sc),20,0); rep('result_thermo.csv: S(100 K) vs deMon',float(sc[0][2]),152.70,0.1)
# H2 lineal: omega de Vibrations contra la segunda derivada independiente de E(r)
k=u.second(d4['SC'],0.05); mu=1.007940/2
wfit=math.sqrt(k*4.3597447222071e-18/(0.529177210903e-10**2*mu*1.66053906660e-27))/(2*math.pi*2.99792458e10)
rep('H2 NTR (lineal)',d4['NTR'],5,0); rep('H2 modos vibracionales',len(d4['W']),1,0)
rep('H2 omega Vibrations vs ajuste E(r) de 7 puntos (cm-1)',d4['W'][0],wfit,1.5)
rep('H2 autovalores proyectados nulos',sum(1 for e in d4['PE'] if abs(e)<1e-12),5,0)
rep('H2 omega AGAVE vs deMon GEN-A2* (cm-1)',d4['W'][0],DEMON_H2,8.0)
assert not bad,bad
print('test_vibrations: PASS')
