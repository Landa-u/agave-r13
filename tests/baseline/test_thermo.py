#!/usr/bin/env python3
"""Termoquimica (src/Thermo.cpp): RRHO como deMon freq/thermo y quasi-RRHO (Grimme 2012 S, Head-Gordon 2014 H).
(a) H2O y NH3 contra la tabla THERMO de deMon 6.3.5 (misma geometria y frecuencias, 100-2000 K, 1 bar, redondeo de 2 cifras)
(b) S, U, Cp por derivadas numericas de ln q (independiente de las formulas cerradas)
(c) numero de simetria: H2O 2, NH3 3, CH4 12, C6H6 12, SF6 24, C2H6 6, BF3 6, C2H4 4, N2 2, CO 1, CO2 2, H2O desformada 1
(d) quasi-RRHO: tiende a RRHO con w alto, S baja y se mantiene positiva con w bajo."""
import math,os,subprocess,sys
sys.path.insert(0,os.path.dirname(__file__))
import freq_util as u
EXE=u.build('thermo_run')
B=1/0.529177210903
def run(atoms,freqs,mult=1,sigma=0,T=298.15,P=1.0,w0=100.0):
    s=f'{len(atoms)}\n'+''.join(f'{z} {x*B:.12f} {y*B:.12f} {zz*B:.12f}\n' for z,x,y,zz in atoms)+f'{len(freqs)} '+' '.join(map(str,freqs))+f'\n{mult} {sigma} {T} {P} {w0}\n'
    p=subprocess.run([str(EXE)],input=s,text=True,capture_output=True); assert p.returncode==0,p.stdout+p.stderr
    return {l.split()[0]:[float(v) for v in l.split()[1:]] for l in p.stdout.splitlines()}
bad=[]
def rep(name,v,ref,tol):
    ok=abs(v-ref)<=tol; print(f'{name} | {v:.4f} | {ref:.4f} | {v-ref:+.2e} | {"PASS" if ok else "FAIL"}',flush=True)
    if not ok: bad.append(name)
H2O=[(8,0,0,-0.3945564308),(1,0,0.7735055137,0.1972793266),(1,0,-0.7735060884,0.1972771042)]
NH3=[(7,-0.1401758637,0.2218616974,-0.1022224666),(1,-0.1370620813,0.2193870927,0.9224104727),(1,0.8367973398,0.2200233104,-0.4111850629),(1,-0.5595593948,-0.6612721005,-0.4090029432)]
FH2O=[1556.3,3744.1,3871.6]; FNH3=[960.7,1587.5,1596.0,3425.7,3568.3,3571.1]
# deMon 6.3.5: T, Cp, S, H, U (kJ/mol), 1 bar, sigma automatico
DM={'H2O':(H2O,FH2O,2,[[100,33.26,152.7,3.33,2.49],[200,33.27,175.75,6.65,4.99],[300,33.52,189.28,9.99,7.49],[400,34.23,199.01,13.37,10.05],[500,35.23,206.75,16.84,12.69],[600,36.32,213.27,20.42,15.43],[700,37.44,218.95,24.11,18.29],[800,38.59,224.03,27.91,21.26],[900,39.75,228.64,31.83,24.34],[1000,40.93,232.89,35.86,27.55],[1100,42.09,236.84,40.01,30.87],[1200,43.21,240.55,44.28,34.3],[1300,44.29,244.06,48.65,37.84],[1400,45.3,247.38,53.13,41.49],[1500,46.25,250.53,57.71,45.24],[1600,47.13,253.55,62.38,49.08],[1700,47.93,256.43,67.13,53.0],[1800,48.67,259.19,71.97,57.0],[1900,49.35,261.84,76.87,61.07],[2000,49.97,264.39,81.83,65.2]]),
    'NH3':(NH3,FNH3,3,[[100,33.26,156.0,3.33,2.49],[200,33.68,179.12,6.66,5.0],[300,35.52,193.08,10.11,7.62],[400,38.4,203.68,13.8,10.48],[500,41.57,212.59,17.8,13.64],[600,44.65,220.44,22.11,17.13],[700,47.57,227.55,26.73,20.91],[800,50.32,234.08,31.62,24.97],[900,52.93,240.16,36.79,29.3],[1000,55.39,245.87,42.2,33.89],[1100,57.69,251.25,47.86,38.71],[1200,59.82,256.37,53.74,43.76],[1300,61.77,261.23,59.82,49.01],[1400,63.55,265.88,66.08,54.44],[1500,65.16,270.32,72.52,60.05],[1600,66.62,274.57,79.11,65.81],[1700,67.94,278.65,85.84,71.71],[1800,69.13,282.57,92.69,77.73],[1900,70.2,286.33,99.66,83.86],[2000,71.17,289.96,106.73,90.1]])}
for name,(at,fr,sg,rows) in DM.items():
    assert run(at,fr)['SIGMA'][0]==sg,name
    worst=[0,0,0,0]
    for T,cp,s,h,uu in rows:
        r=run(at,fr,T=T)
        for k,(a,b) in enumerate(((r['CP'][0],cp),(r['S'][0],s),(r['H'][0],h),(r['U'][0],uu))): worst[k]=max(worst[k],abs(a-b))
    # la tabla de deMon se imprime con 2 cifras; sus constantes y masas difieren en ~1e-5
    for lab,w,tol in zip(('Cp','S','H','U'),worst,(0.011,0.011,0.011,0.011)): rep(f'{name} vs deMon (100-2000 K): max |d{lab}|',w,0.0,tol)
# (b) derivadas numericas de ln q (una molecula no lineal con uno ligero: H2O a 2 T)
kB=1.380649e-23;h=6.62607015e-34;c=2.99792458e10;NA=6.02214076e23;R=kB*NA;amu=1.66053906660e-27;a0=0.529177210903e-10
r1=run(H2O,FH2O); I=[r1['I'][i]*amu*a0*a0 for i in range(3)]; m=(15.9994+2*1.00794)*amu; sg=2; P=1e5
V0=kB*298.15/P   # volumen por molecula fijo: U=kT^2 d ln q/dT|V, S=R(ln q+1)+U/T, H=U+RT, Cp=dH/dT
def lnq(T):
    q=(2*math.pi*m*kB*T/h**2)**1.5*V0
    q*=math.sqrt(math.pi)/sg*math.sqrt(math.prod(8*math.pi**2*kB*T*i/h**2 for i in I))
    for w in FH2O: x=h*c*w/(kB*T); q*=1/(1-math.exp(-x))
    return math.log(q)
def U(T,d=1e-3): return R*T*T*(lnq(T*(1+d))-lnq(T*(1-d)))/(2*T*d)
T=298.15; d=1e-3
Un=U(T); Sn=R*(lnq(T)+1)+Un/T; Hn=Un+R*T; Cpn=(U(T*(1+d))+R*T*(1+d)-U(T*(1-d))-R*T*(1-d))/(2*T*d)
rep('H2O S: derivada de ln q (J/K/mol)',r1['S'][0],Sn,0.01); rep('H2O U (kJ/mol)',r1['U'][0],Un/1000,1e-4)
rep('H2O H (kJ/mol)',r1['H'][0],Hn/1000,1e-4); rep('H2O Cp (J/K/mol)',r1['CP'][0],Cpn,2e-3)
rep('H2O G = H - TS',r1['G'][0],r1['H'][0]-T*r1['S'][0]/1000,1e-6)
rep('H2O ZPE = h c sum(w)/2 (kJ/mol)',r1['ZPE'][0],0.5*h*c*sum(FH2O)*NA/1000,1e-6)
# (c) numeros de simetria
ben=[(6,1.397*math.cos(k*math.pi/3),1.397*math.sin(k*math.pi/3),0) for k in range(6)]+[(1,2.481*math.cos(k*math.pi/3),2.481*math.sin(k*math.pi/3),0) for k in range(6)]
a=1.09/math.sqrt(3); ch4=[(6,0,0,0)]+[(1,sx*a,sy*a,sx*sy*a) for sx,sy in ((1,1),(1,-1),(-1,1),(-1,-1))]
sf6=[(16,0,0,0)]+[(9,*v) for v in ((1.56,0,0),(-1.56,0,0),(0,1.56,0),(0,-1.56,0),(0,0,1.56),(0,0,-1.56))]
cc=1.53;ch=1.09;ang=math.radians(109.5);rho=ch*math.sin(ang);dz=ch*math.cos(math.pi-ang)
eth=[(6,0,0,cc/2),(6,0,0,-cc/2)]+[(1,rho*math.cos(k*2*math.pi/3),rho*math.sin(k*2*math.pi/3),cc/2+dz) for k in range(3)]+[(1,rho*math.cos(k*2*math.pi/3+math.pi),rho*math.sin(k*2*math.pi/3+math.pi),-cc/2-dz) for k in range(3)]
bf3=[(5,0,0,0)]+[(9,1.31*math.cos(k*2*math.pi/3),1.31*math.sin(k*2*math.pi/3),0) for k in range(3)]
c2h4=[(6,0.667,0,0),(6,-0.667,0,0)]+[(1,sx*1.2325,sy*0.923,0) for sx in (1,-1) for sy in (1,-1)]
CASES=[('H2O',H2O,2),('NH3',NH3,3),('CH4',ch4,12),('C6H6',ben,12),('SF6',sf6,24),('C2H6 alternado',eth,6),('BF3',bf3,6),('C2H4',c2h4,4),
       ('N2',[(7,0,0,0),(7,0,0,1.1)],2),('CO',[(6,0,0,0),(8,0,0,1.13)],1),('CO2',[(8,0,0,-1.16),(6,0,0,0),(8,0,0,1.16)],2),
       ('H2O desformada',[(8,0,0,0),(1,0,0.76,0.59),(1,0,-0.3,0.95)],1)]
for nm,at,sg in CASES:
    n=3*len(at)-(5 if nm in('N2','CO','CO2') else 6); r=run(at,[1000.0+i for i in range(n)])
    rep(f'sigma {nm}',r['SIGMA'][0],sg,0)
# (d) quasi-RRHO
rr=run(H2O,FH2O); rep('qRRHO ~ RRHO con modos altos: |dS| (J/K/mol)',abs(rr['SQ'][0]-rr['S'][0]),0.0,5e-3)
rep('qRRHO ~ RRHO con modos altos: |dG| (kJ/mol)',abs(rr['GQ'][0]-rr['G'][0]),0.0,1e-3)
lo=run(NH3,[20.0,30.0,1587.5,1596.0,3425.7,3568.3])
assert lo['SQ'][0]<lo['S'][0] and lo['SQ'][0]>0 and lo['GQ'][0]>lo['G'][0],lo
print(f"modos bajos (20, 30 cm-1): S {lo['S'][0]:.2f} -> {lo['SQ'][0]:.2f}, G {lo['G'][0]:.2f} -> {lo['GQ'][0]:.2f}: PASS")
# S de Grimme: w=1/(1+(w0/w)^4), S_r = R(1/2+ln sqrt(8 pi^3 mu' kT/h^2)), mu'=mu B/(mu+B), B=1e-44 kg m^2
def sq1(w,T=298.15):
    th=h*c*w/kB;x=th/T;si=R*(x/(math.exp(x)-1)-math.log(1-math.exp(-x)))
    mu=h/(8*math.pi**2*c*w);mp=mu*1e-44/(mu+1e-44);sr=R*(0.5+math.log(math.sqrt(8*math.pi**3*mp*kB*T/h**2)));wt=1/(1+(100/w)**4)
    return wt*si+(1-wt)*sr
for w in (25.0,60.0,100.0,300.0):   # la diferencia S_q - S es (1-w)(S_libre - S_vib): lo demas se cancela
    at=[(1,0,0,0),(1,0,0,1.0)]; a=run(at,[w])
    th=h*c*w/kB;x=th/298.15;si=R*(x/(math.exp(x)-1)-math.log(1-math.exp(-x)))
    mu=h/(8*math.pi**2*c*w);mp=mu*1e-44/(mu+1e-44);sr=R*(0.5+math.log(math.sqrt(8*math.pi**3*mp*kB*298.15/h**2)));wt=1/(1+(100/w)**4)
    rep(f'qRRHO dS(w={w:.0f} cm-1) contra (1-w)(S_libre-S_vib)',a['SQ'][0]-a['S'][0],(1-wt)*(sr-si),1e-6)
assert not bad,bad
print('test_thermo: PASS')
